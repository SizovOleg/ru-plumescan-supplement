"""Чистая маска фона для линии NO₂/SO₂ — решение К3 (DNA v3 §3.3, calibration §4).

    clean = (маска инфраструктуры метановой линии == 1)  ∧  не (город)
    город = GHSL SMOD 2020 код ≥ 21 (город, пригород, малый город), буфер 10 км

Полярность объявляется в метаданных ассета и проверяется тестом контракта:
    value_1_meaning = clean, value_0_meaning = masked (инфраструктура или город).

Режимы:
    --probe   доля чистых ячеек по области расчёта и значения в контрольных точках
              (ничего не пишется)
    --export  экспорт ассета RuPlumeScan/industrial/clean_mask_v3 (5500 м, EPSG:6931)

Использование:
    python src/py/v3/build_clean_mask.py --probe
    python src/py/v3/build_clean_mask.py --export
"""

from __future__ import annotations

import argparse
import sys
import time

import ee

from coverage_census import CRS, study_area

ee.Initialize(project="nodal-thunder-481307-u1")

PID = "nodal-thunder-481307-u1"
INDUSTRIAL_MASK = f"projects/{PID}/assets/RuPlumeScan/industrial/proxy_mask_buffered_per_type"  # 1 = чисто
SMOD = "JRC/GHSL/P2023A/GHS_SMOD/2020"
SMOD_URBAN_MIN = 21          # 21–23 пригород/малый город, 30 город
URBAN_BUFFER_M = 10_000
SCALE_M = 5500
ASSET_OUT = f"projects/{PID}/assets/RuPlumeScan/industrial/clean_mask_v3"

CHECKPOINTS = {  # ожидаемое значение маски
    "Омск": ((73.37, 54.99), 0), "Сургут": ((73.42, 61.25), 0), "Экибастуз": ((75.32, 51.72), 0),
    "Нефтеюганск": ((72.60, 61.10), 0), "Павлодар": ((76.95, 52.30), 0),
    "Юганский зап. (центроид)": ((74.64, 59.74), 1), "Верхне-Тазовский зап.": ((84.07, 62.82), 1),
    "Васюганье, центр": ((77.00, 58.00), 1),
}
# Точка 74.5E 60.5N из DNA v2.4 лежит СЕВЕРНЕЕ Юганского заповедника, в буфере факелов — не контрольная.
PROTECTED = f"projects/{PID}/assets/RuPlumeScan/reference/protected_areas"
RESERVE_MIN_CLEAN = {"yugansky": 0.8, "verkhnetazovsky": 0.95}  # доля чистых ячеек по полигону


def urban_mask() -> ee.Image:
    """1 там, где в 10 км есть застройка с кодом ≥ 21; 0 иначе (плотно, без дыр)."""
    smod = ee.Image(SMOD).select("smod_code")
    urban = smod.gte(SMOD_URBAN_MIN)
    # буфер через максимум в круговой окрестности на сетке 1 км
    near = urban.focalMax(radius=URBAN_BUFFER_M, units="meters").unmask(0)
    return near.rename("urban")


def clean_mask() -> ee.Image:
    ind = ee.Image(INDUSTRIAL_MASK).unmask(0)  # вне охвата ассета — считаем не чистым? нет: см. ниже
    # Ассет инфраструктуры покрывает bbox 60–95° в.д., 50–75° с.ш.; область расчёта с буфером шире.
    # Вне охвата ассета инфраструктура неизвестна → ячейка считается чистой (unmask(1)),
    # но помечается флагом coverage в метаданных; для буфера 300 км это допустимо на этапе прототипа.
    ind = ee.Image(INDUSTRIAL_MASK).unmask(1)
    clean = ind.eq(1).And(urban_mask().Not())
    return clean.rename("clean").toByte()


def probe() -> int:
    area = study_area()
    cm = clean_mask()
    stats = cm.addBands(urban_mask()).reduceRegion(
        ee.Reducer.mean().unweighted(), area, SCALE_M, crs=CRS, maxPixels=int(1e9), tileScale=4).getInfo()
    print(f"доля чистых ячеек в области: {stats['clean']:.3f}; доля городского буфера: {stats['urban']:.3f}")
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(list(xy)), {"n": n, "expect": e})
                                for n, (xy, e) in CHECKPOINTS.items()])
    got = cm.reduceRegions(pts, ee.Reducer.first(), SCALE_M, crs=CRS).getInfo()["features"]
    ok = True
    for f in got:
        p = f["properties"]; v = p.get("first")
        flag = "OK " if v == p["expect"] else "НЕТ"
        ok &= v == p["expect"]
        print(f"  {flag} {p['n']:24s} маска={v} ожидалось {p['expect']}")
    pa = ee.FeatureCollection(PROTECTED)
    for zid, thr in RESERVE_MIN_CLEAN.items():
        g = ee.Feature(pa.filter(ee.Filter.eq("zone_id", zid)).first()).geometry()
        frac = cm.reduceRegion(ee.Reducer.mean().unweighted(), g, SCALE_M, crs=CRS, maxPixels=int(1e8)).getInfo()["clean"]
        good = frac >= thr; ok &= good
        print(f"  {'OK ' if good else 'НЕТ'} заповедник {zid:16s} доля чистых {frac:.2f} (порог {thr})")
    print("контрольные точки и заповедники:", "все верны" if ok else "ЕСТЬ РАСХОЖДЕНИЯ")
    return 0 if ok else 1


def export() -> int:
    area = study_area()
    cm = clean_mask().set({
        "value_1_meaning": "clean", "value_0_meaning": "masked",
        "masked_definition": "industrial buffers (proxy_mask_buffered_per_type == 0) OR urban (GHSL SMOD 2020 >= 21, buffer 10 km)",
        "industrial_mask": INDUSTRIAL_MASK, "urban_source": SMOD, "urban_min_code": SMOD_URBAN_MIN,
        "urban_buffer_m": URBAN_BUFFER_M, "scale_m": SCALE_M, "crs": CRS,
        "outside_industrial_asset": "treated as clean (asset bbox 60-95E 50-75N)",
        "decision": "DNA v3 K3 2026-09-06", "built": time.strftime("%Y-%m-%d"),
    })
    task = ee.batch.Export.image.toAsset(
        image=cm, description="clean_mask_v3", assetId=ASSET_OUT, region=area.bounds(1000),
        scale=SCALE_M, crs=CRS, maxPixels=int(1e9))
    task.start()
    print("экспорт запущен:", task.id, "->", ASSET_OUT)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", action="store_true")
    ap.add_argument("--export", action="store_true")
    args = ap.parse_args()
    if args.probe:
        return probe()
    if args.export:
        return export()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
