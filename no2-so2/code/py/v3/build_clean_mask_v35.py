"""Маска чистых ячеек для слоёв 3.5.0 на всей поддержке расчёта фона (решения архитектора 2026-09-30).

Зачем новая маска. Ассет `clean_mask_v3` определён только в рамке 60-95° в. д., 50-75° с. ш. ассета
инфраструктуры метановой линии: `build_clean_mask.py` вызывал `unmask(1)` с сохранением охвата, и вне
рамки маска оставалась неопределённой; в кольце такие ячейки считались нулём. Кольцо было обрезано у
26-35 % годных ячеек, три краевые полосы буфера опустели (`docs/v3/catalog_v340/buffer_edge_probe.md`).

Что считается (DNA v3 §3.3: фон вне инфраструктуры и города; неизвестный охват не считается чистым):
    поддержка    = область расчёта (равнина + буфер 300 км) + CLEAN_MASK_SUPPORT_KM в метрах проекции
                   EPSG:6931 (260 км; замер `docs/v3/catalog_v340/mask_radius_probe.md`)
    источники    = ассет метановой линии `industrial/source_points` (не меняется) + GPPD всех стран в
                   поддержке с запасом на буфер + яркие огни VIIRS DNB вне прежней рамки (тот же способ,
                   что у `setup/build_viirs_proxy.py`) + ручной список за рамкой
                   `data/industrial_sources/beyond_frame_v35.geojson`
    буферы       = по типу объекта, как у `proxy_mask_buffered_per_type` (месторождение 50 км, факел
                   VIIRS 30/15 км по яркости, электростанции на угле, газе и нефти 30 км, шахта 30,
                   металлургия и переработка 30; атом, гидро, ветер, солнце 0)
    город        = GHSL SMOD 2020 код ≥ 21 с буфером 10 км
    clean        = не в буфере инфраструктуры и не город; определена (0 или 1) на всей поддержке,
                   вне поддержки замаскирована (неизвестно)
Ассеты метановой линии не перезаписываются: источники и маска пишутся в новые ассеты
`RuPlumeScan/v3/industrial/source_points_v35` и `RuPlumeScan/industrial/clean_mask_v35`.

Режимы:
    --probe      счёт источников по классам, определённость маски на поддержке, контрольные точки
                 (ничего не пишется)
    --export     экспорт обоих ассетов и ожидание задач, затем те же проверки по ассету
    --check      проверки по готовому ассету (после экспорта)

Использование:
    python src/py/v3/build_clean_mask_v35.py --probe
    python src/py/v3/build_clean_mask_v35.py --export
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
from coverage_census import CRS, study_area  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
PID = v3lib.PID
SOURCE_POINTS_CH4 = f"projects/{PID}/assets/RuPlumeScan/industrial/source_points"  # заморожен, только чтение
SOURCE_POINTS_OUT = f"projects/{PID}/assets/RuPlumeScan/v3/industrial/source_points_v35"
ASSET_OUT = v3lib.CLEAN_MASK_ASSETS["3.5.0"]
MANUAL_BEYOND = _REPO_ROOT / "data" / "industrial_sources" / "beyond_frame_v35.geojson"
OLD_FRAME = (60.0, 50.0, 95.0, 75.0)   # рамка ассета инфраструктуры метановой линии
SUPPORT_KM = v3lib.CLEAN_MASK_SUPPORT_KM
SOURCE_MARGIN_KM = 50                   # объекты за поддержкой с буферами, которые её задевают
SCALE_M = v3lib.RING_SCALE_M
SMOD = "JRC/GHSL/P2023A/GHS_SMOD/2020"
SMOD_URBAN_MIN = 21
URBAN_BUFFER_M = 10_000
VIIRS = "NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG"
VIIRS_PERIOD = ("2022-01-01", "2024-12-31")
VIIRS_THRESHOLD = 50.0                  # нВт/см²/ср, как у setup/build_viirs_proxy.py
VIIRS_HIGH = 100.0                      # факел высокой яркости: буфер 30 км, иначе 15
MODIS_LC, URBAN_LC_VALUE = "MODIS/061/MCD12Q1", 13
# буферы по типу, км (решение 2026-09-30, п. 4: электростанции на нефти как угольные и газовые)
BUFFER_RULES = {"gas_field": 50, "viirs_flare_high": 30, "viirs_flare_low": 15, "power_thermal": 30,
                "coal_mine": 30, "metallurgy": 30, "refining": 30, "other": 0}
THERMAL_FUELS = ("coal", "gas", "oil", "tpp_gas", "petcoke", "cogeneration", "biomass", "waste")
CHECKPOINTS = {  # ожидаемое значение маски (0 в буфере инфраструктуры или городе, 1 чисто)
    "Омск": ((73.37, 54.99), 0), "Сургут": ((73.42, 61.25), 0), "Экибастуз": ((75.32, 51.72), 0),
    "Орск": ((58.59, 51.20), 0), "Медногорск": ((57.62, 51.46), 0), "Магнитогорск": ((59.05, 53.42), 0),
    "Печора": ((57.20, 65.12), 0), "Усинск": ((57.55, 65.99), 0),
    "Юганский зап. (центроид)": ((74.64, 59.74), 1), "Верхне-Тазовский зап.": ((84.07, 62.82), 1),
    "Васюганье, центр": ((77.00, 58.00), 1), "Тургайская степь": ((63.50, 49.20), 1),
    "Нижняя Тунгуска, тайга": ((96.50, 64.50), 1),
}


def support_geometry() -> ee.Geometry:
    """Поддержка маски: область расчёта плюс SUPPORT_KM в метрах проекции (не геодезически: на юге
    геодезический буфер 260 км не вмещает расширенное кольцо SO₂, замер 2026-09-30)."""
    return study_area().buffer(SUPPORT_KM * 1000, ee.ErrorMargin(1000, "projected"), ee.Projection(CRS))


def sources_geometry() -> ee.Geometry:
    return support_geometry().buffer(SOURCE_MARGIN_KM * 1000, ee.ErrorMargin(1000, "projected"), ee.Projection(CRS))


def buffer_km_image(fc: ee.FeatureCollection) -> ee.FeatureCollection:
    """buffer_km по типу и подтипу объекта (серверно, вложенные If как у setup-сборщика)."""
    def tag(feat: ee.Feature) -> ee.Feature:
        st = ee.String(ee.Algorithms.If(feat.get("source_type"), feat.get("source_type"), "other"))
        sst = ee.String(ee.Algorithms.If(feat.get("source_subtype"), feat.get("source_subtype"), ""))
        rad = ee.Number(ee.Algorithms.If(feat.get("viirs_radiance_mean"), feat.get("viirs_radiance_mean"), 0))
        is_oil_gas = st.compareTo("oil_gas").eq(0)
        is_field = sst.compareTo("production_field").eq(0).Or(sst.compareTo("gas_processing").eq(0))
        is_viirs = sst.compareTo("viirs_flare_proxy").eq(0)
        is_power = st.compareTo("power_plant").eq(0)
        is_thermal = ee.List(list(THERMAL_FUELS)).indexOf(sst).gte(0)  # Number, не Boolean: And требует Number
        is_coal_mine = st.compareTo("coal_mine").eq(0)
        is_metal = st.compareTo("metallurgy").eq(0)
        # переработка и химия (НПЗ, нефтехимия, калий) любого типа: 30 км; проверяется раньше ветви oil_gas,
        # иначе НПЗ с типом oil_gas получил бы буфер месторождения
        is_refining = ee.List(["refinery", "petrochemical", "potash", "chemical", "cement"]).indexOf(sst).gte(0)
        km = ee.Number(ee.Algorithms.If(
            is_refining, BUFFER_RULES["refining"], ee.Algorithms.If(
                is_oil_gas.And(is_field), BUFFER_RULES["gas_field"], ee.Algorithms.If(
                    is_oil_gas.And(is_viirs).And(rad.gte(VIIRS_HIGH)), BUFFER_RULES["viirs_flare_high"], ee.Algorithms.If(
                        is_oil_gas.And(is_viirs), BUFFER_RULES["viirs_flare_low"], ee.Algorithms.If(
                            is_oil_gas, BUFFER_RULES["gas_field"], ee.Algorithms.If(  # прочие нефтегазовые объекты как поле
                                is_power.And(is_thermal), BUFFER_RULES["power_thermal"], ee.Algorithms.If(
                                    is_coal_mine, BUFFER_RULES["coal_mine"], ee.Algorithms.If(
                                        is_metal, BUFFER_RULES["metallurgy"], BUFFER_RULES["other"])))))))))
        return feat.set({"buffer_km": km})
    return fc.map(tag)


def gppd_sources() -> ee.FeatureCollection:
    """GPPD всех стран в поддержке с запасом; страна из данных; без станций, уже взятых в source_points."""
    have = ee.FeatureCollection(SOURCE_POINTS_CH4).aggregate_array("source_id")
    fc = ee.FeatureCollection("WRI/GPPD/power_plants").filterBounds(sources_geometry())

    def conv(f: ee.Feature) -> ee.Feature:
        fuel = ee.String(ee.Algorithms.If(f.get("fuel1"), f.get("fuel1"), "")).toLowerCase()
        return ee.Feature(f.geometry(), {
            "source_id": ee.String("gppd_").cat(ee.String(f.get("gppd_idnr"))), "source_type": "power_plant",
            "source_subtype": fuel, "source_name": f.get("name"), "country": f.get("country"),
            "capacity_mw": f.get("capacitymw"), "source_dataset": "gppd_all_countries_v35",
            "data_license": "GPPD-CCBY-4.0"})
    conv_fc = fc.map(conv)
    return conv_fc.filter(ee.Filter.inList("source_id", have).Not())


def viirs_bright_beyond_frame() -> ee.FeatureCollection:
    """Яркие огни VIIRS DNB вне прежней рамки (внутри рамки прокси уже есть в source_points):
    медианный композит 2022-2024, порог VIIRS_THRESHOLD, вне городов MODIS LC (+5 км), центроиды
    связных областей на 500 м со средней яркостью, как в setup/build_viirs_proxy.py."""
    viirs = ee.ImageCollection(VIIRS).filterDate(*VIIRS_PERIOD).select("avg_rad").median().rename("avg_rad")
    lc = ee.ImageCollection(MODIS_LC).filter(ee.Filter.calendarRange(2022, 2022, "year")).first().select("LC_Type1")
    urban = lc.eq(URBAN_LC_VALUE).focal_max(radius=5000, units="meters")
    bright = viirs.gte(VIIRS_THRESHOLD).And(urban.Not()).rename("bright").selfMask()
    ring = sources_geometry().difference(ee.Geometry.Rectangle(list(OLD_FRAME), "EPSG:4326", False), 1000)
    objects = bright.connectedComponents(connectedness=ee.Kernel.plus(1), maxSize=128)
    vectors = objects.select("labels").reduceToVectors(geometry=ring, scale=500, geometryType="centroid",
                                                       labelProperty="cluster_label", maxPixels=int(1e10), bestEffort=False)

    def attach(f: ee.Feature) -> ee.Feature:
        rad = viirs.reduceRegion(ee.Reducer.mean(), f.geometry().buffer(500), 500).get("avg_rad")
        return f.set({"source_id": ee.String("viirs35_").cat(ee.Number(f.get("cluster_label")).format("%d")),
                      "source_type": "oil_gas", "source_subtype": "viirs_flare_proxy", "viirs_radiance_mean": rad,
                      "source_dataset": "viirs_bright_beyond_frame_v35", "data_license": "viirs_proxy_unverified"})
    return vectors.map(attach)


def manual_sources() -> tuple[ee.FeatureCollection, str]:
    """Ручной список за рамкой из репозитория; возвращает коллекцию и sha256 файла."""
    if not MANUAL_BEYOND.exists():
        raise SystemExit(f"нет ручного списка {MANUAL_BEYOND.name}: маска без него не собирается (решение 2026-09-30, п. 4)")
    raw = MANUAL_BEYOND.read_bytes()
    doc = json.loads(raw.decode("utf-8"))
    feats = []
    for f in doc["features"]:
        if f["geometry"]["type"] != "Point":
            raise SystemExit(f"{MANUAL_BEYOND.name}: объект {f['properties'].get('source_id')} не точка")
        props = {k: v for k, v in f["properties"].items() if not k.startswith("_") and v is not None}
        props.setdefault("source_dataset", MANUAL_BEYOND.stem)
        feats.append(ee.Feature(ee.Geometry.Point(f["geometry"]["coordinates"]), props))
    return ee.FeatureCollection(feats), hashlib.sha256(raw).hexdigest()


def all_sources() -> tuple[ee.FeatureCollection, str]:
    manual, sha = manual_sources()
    fc = (ee.FeatureCollection(SOURCE_POINTS_CH4).merge(gppd_sources()).merge(viirs_bright_beyond_frame()).merge(manual))
    return buffer_km_image(fc), sha


def urban_mask() -> ee.Image:
    """1 там, где в 10 км есть застройка GHSL SMOD ≥ 21; определена везде (0 иначе)."""
    smod = ee.Image(SMOD).select("smod_code")
    return smod.gte(SMOD_URBAN_MIN).focalMax(radius=URBAN_BUFFER_M, units="meters").unmask(0).rename("urban")


def clean_mask_image(sources: ee.FeatureCollection) -> ee.Image:
    """Полосы clean, industrial, urban на поддержке; вне поддержки маска не определена."""
    buffered = sources.filter(ee.Filter.gt("buffer_km", 0)).map(
        lambda f: f.setGeometry(f.geometry().buffer(ee.Number(f.get("buffer_km")).multiply(1000))))
    industrial = ee.Image(0).paint(buffered, 1).rename("industrial")  # определена везде: база 0
    urban = urban_mask()
    clean = industrial.eq(0).And(urban.eq(0)).rename("clean")
    img = clean.addBands(industrial).addBands(urban).toByte()
    return img.clip(support_geometry()).reproject(crs=CRS, scale=SCALE_M)


def definedness(img: ee.Image) -> dict:
    """Число ячеек поддержки, где маска не определена или не 0/1 (должно быть 0), и доля чистых."""
    support = support_geometry()
    clean = img.select("clean")
    unknown = clean.mask().Not().unmask(1).rename("unknown")
    bad = clean.neq(0).And(clean.neq(1)).unmask(0).rename("bad")
    d = (unknown.addBands(bad).addBands(ee.Image.constant(1).rename("cells")).addBands(clean.unmask(0).rename("clean_sum"))
         .reduceRegion(ee.Reducer.sum().unweighted(), support, SCALE_M, CRS, maxPixels=int(1e10), tileScale=4).getInfo())
    cells = int(d.get("cells") or 0)
    return {"cells": cells, "unknown": int(d.get("unknown") or 0), "bad_values": int(d.get("bad") or 0),
            "clean_share": round((d.get("clean_sum") or 0) / max(1, cells), 4)}


def checkpoints(img: ee.Image) -> bool:
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(list(xy)), {"n": n, "expect": e})
                                for n, (xy, e) in CHECKPOINTS.items()])
    got = img.select("clean").reduceRegions(pts, ee.Reducer.first(), SCALE_M, crs=CRS).getInfo()["features"]
    ok = True
    for f in got:
        p = f["properties"]
        v = p.get("first")
        ok &= v == p["expect"]
        print(f"  {'OK ' if v == p['expect'] else 'НЕТ'} {p['n']:26s} маска={v} ожидалось {p['expect']}", flush=True)
    return ok


def source_counts(sources: ee.FeatureCollection) -> dict:
    out = {}
    for ds in ("gppd_all_countries_v35", "viirs_bright_beyond_frame_v35", MANUAL_BEYOND.stem):
        out[ds] = sources.filter(ee.Filter.eq("source_dataset", ds)).size().getInfo()
    out["source_points_ch4"] = ee.FeatureCollection(SOURCE_POINTS_CH4).size().getInfo()
    out["by_buffer_km"] = {str(k): sources.filter(ee.Filter.eq("buffer_km", k)).size().getInfo()
                           for k in sorted({*BUFFER_RULES.values()})}
    return out


def metadata(sha: str, counts: dict) -> dict:
    return {"value_1_meaning": "clean", "value_0_meaning": "masked (industrial buffer or urban)",
            "outside_support": "masked (unknown), not clean",
            "support": f"study_area buffered {SUPPORT_KM} km in projection {CRS}",
            "support_km": SUPPORT_KM, "sources_margin_km": SOURCE_MARGIN_KM,
            "sources": json.dumps({"ch4_source_points": SOURCE_POINTS_CH4, "gppd": "WRI/GPPD/power_plants all countries",
                                   "viirs": f"{VIIRS} {VIIRS_PERIOD[0]}..{VIIRS_PERIOD[1]} >= {VIIRS_THRESHOLD} beyond frame",
                                   "manual": MANUAL_BEYOND.name, "manual_sha256": sha, "counts": counts}),
            "buffer_rules_km": json.dumps(BUFFER_RULES), "thermal_fuels": ",".join(THERMAL_FUELS),
            "urban_source": SMOD, "urban_min_code": SMOD_URBAN_MIN, "urban_buffer_m": URBAN_BUFFER_M,
            "scale_m": SCALE_M, "crs": CRS, "layers_version": "3.5.0",
            "decision": "DNA v3 K3 2026-09-06; architect 2026-09-30 items 1 and 4", "built": time.strftime("%Y-%m-%d")}


def wait(task: ee.batch.Task, label: str) -> str:
    while True:
        st = task.status().get("state")
        if st in ("COMPLETED", "FAILED", "CANCELLED"):
            print(f"  {label}: {st}", flush=True)
            if st != "COMPLETED":
                print("   ", task.status().get("error_message"), flush=True)
            return st
        time.sleep(30)


def probe() -> int:
    sources, sha = all_sources()
    counts = source_counts(sources)
    print("источники:", json.dumps(counts, ensure_ascii=False), flush=True)
    img = clean_mask_image(sources)
    d = definedness(img)
    print(f"определённость на поддержке: ячеек {d['cells']}, не определено {d['unknown']}, не 0/1 {d['bad_values']}, "
          f"доля чистых {d['clean_share']}", flush=True)
    ok = checkpoints(img) and d["unknown"] == 0 and d["bad_values"] == 0
    print("итог пробы:", "годно" if ok else "ЕСТЬ РАСХОЖДЕНИЯ", flush=True)
    return 0 if ok else 1


def check_asset() -> int:
    img = ee.Image(ASSET_OUT)
    d = definedness(img)
    print(f"ассет {ASSET_OUT}: ячеек {d['cells']}, не определено {d['unknown']}, не 0/1 {d['bad_values']}, "
          f"доля чистых {d['clean_share']}", flush=True)
    ok = checkpoints(img) and d["unknown"] == 0 and d["bad_values"] == 0
    print("итог проверки ассета:", "годно" if ok else "ЕСТЬ РАСХОЖДЕНИЯ", flush=True)
    return 0 if ok else 1


def export() -> int:
    for aid in (SOURCE_POINTS_OUT, ASSET_OUT):
        try:
            ee.data.getAsset(aid)
            raise SystemExit(f"ассет {aid} уже есть: новые ассеты не перезаписываются, удалите вручную после проверки")
        except ee.EEException:
            pass
    sources, sha = all_sources()
    counts = source_counts(sources)
    print("источники:", json.dumps(counts, ensure_ascii=False), flush=True)
    folder = SOURCE_POINTS_OUT.rsplit("/", 1)[0]
    try:
        ee.data.getAsset(folder)
    except ee.EEException:
        ee.data.createAsset({"type": "Folder"}, folder)
    t1 = ee.batch.Export.table.toAsset(collection=sources.set({"manual_sha256": sha, "built": time.strftime("%Y-%m-%d")}),
                                       description="source_points_v35", assetId=SOURCE_POINTS_OUT)
    t1.start()
    print("экспорт источников:", t1.id, flush=True)
    if wait(t1, "source_points_v35") != "COMPLETED":
        return 1
    # маска строится по сохранённому ассету источников, чтобы происхождение было воспроизводимым
    img = clean_mask_image(buffer_km_image(ee.FeatureCollection(SOURCE_POINTS_OUT))).set(metadata(sha, counts))
    region = support_geometry().bounds(1000)
    t2 = ee.batch.Export.image.toAsset(image=img, description="clean_mask_v35", assetId=ASSET_OUT, region=region,
                                       scale=SCALE_M, crs=CRS, maxPixels=int(1e9))
    t2.start()
    print("экспорт маски:", t2.id, flush=True)
    if wait(t2, "clean_mask_v35") != "COMPLETED":
        return 1
    return check_asset()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--probe", action="store_true")
    ap.add_argument("--export", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.probe:
        return probe()
    if args.export:
        return export()
    if args.check:
        return check_asset()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
