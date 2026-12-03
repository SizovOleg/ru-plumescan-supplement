"""Сборка каталога устойчивых источников (продукт A) из помесячных ассетов.

Вход: коллекции месячных слоёв v3lib.monthly_collection(gas) (export_monthly.py), рабочая сетка 2750 м.
Шаги (--steps):
  pers     растр устойчивости по всей области; скачивается плитками (лимит одного запроса)
           и сшивается → docs/v3/catalog/pers_{gas}_{y0}-{y1}.tif; с --negate — нулевой
           контроль (для правила «≤ 5 % ложных»). Режим --mode:
             yearly (принят 2026-09-08) — окно K = 3 наблюдённых месяца внутри года,
               источник активен не менее чем в --min-years годах; полоса wmax хранит
               N-й по величине годовой максимум окна, n_obs — число лет, n_active_* — числа
               лет с превышением уровня. Строгость не зависит от длины периода
             period — прежний максимум по окнам всего периода (пишется с пометкой _permode)
  segment  поля и подъядра (segment.py) с положением относительно района → sources geojson
  monthly  месячные записи по каждому полю/подъядру: средние exc, z, v, фон, пролёты,
           угол Солнца, доли наблюдённых/флагов — один запрос на месяц → monthly_{gas}.json/csv
  sources  атрибуты источников из рядов: медиана z за период, активные месяцы, периоды
           активности (серии ≥ 3 наблюдённых месяцев подряд с медианой z ≥ z_min), годы

Происхождение: params_hash/config_id/algorithm_version/run_id читаются из свойств ассетов
и записываются в каждую запись; пороги и параметры водораздела — в config.

Использование:
    python src/py/v3/catalog_build.py --gas NO2 --years 2021 --steps pers,segment,monthly,sources
    python src/py/v3/catalog_build.py --gas NO2 --years 2019-2025 --steps pers --negate
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import rasterio
from rasterio.merge import merge as rio_merge
from shapely.geometry import shape, Point

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
import segment as seg  # noqa: E402
import series_rules  # noqa: E402  правила рядов без ee: тип пропуска по SPA, диагностики
from coverage_census import study_area  # noqa: E402
from persistence_yearly import MIN_YEARS, build_yearly_raster  # noqa: E402
from proto_persistence import BANDS, persistence_image  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
K = 3
MONTHLY_BANDS = ["exc", "z", "v", "med", "mad", "n", "sza_med", "observed", "high_sza", "ring_extended"]
NORILSK = (88.20, 69.35)
# Версия критерия каталога. Отдельно от v3lib.ALGORITHM_VERSION: месячные слои не меняются,
# меняется правило устойчивости поверх них (иначе поплыл бы params_hash уже выгруженных слоёв).
CRITERION_VERSION = "yearly-2of7-2026-09-08"
CANDIDATE_MIN_CELLS = 8  # поля меньше этого размера — ярус «кандидат»


def collection(gas: str, years: tuple[int, int]) -> ee.ImageCollection:
    return (ee.ImageCollection(v3lib.monthly_collection(gas))
            .filter(ee.Filter.rangeContains("year", years[0], years[1])).sort("system:time_start"))


def provenance(coll: ee.ImageCollection) -> dict:
    """Происхождение коллекции. Все слои обязаны нести один params_hash и одну версию алгоритма:
    штамповать свойства первого слоя на весь каталог (как было) нарушало CLAUDE.md §3.3."""
    keys = ("params_hash", "config_id", "algorithm_version", "scale_m", "crs", "clean_mask")
    distinct = {k: coll.aggregate_array(k).distinct() for k in ("params_hash", "algorithm_version")}
    counts = ee.Dictionary({k: v.size() for k, v in distinct.items()}).getInfo()
    bad = {k: n for k, n in counts.items() if n != 1}
    if bad:
        raise SystemExit(f"слои коллекции разнородны по происхождению: {bad} — каталог не собирается")
    first = coll.first().getInfo()["properties"]
    return {k: first.get(k) for k in keys}


def tiles(area_bounds: list, n: int) -> list:
    """Прямоугольники EPSG:4326 n×n по границам области."""
    lon0, lat0, lon1, lat1 = area_bounds
    out = []
    for i in range(n):
        for j in range(n):
            out.append([lon0 + (lon1 - lon0) * i / n, lat0 + (lat1 - lat0) * j / n,
                        lon0 + (lon1 - lon0) * (i + 1) / n, lat0 + (lat1 - lat0) * (j + 1) / n])
    return out


def pers_manifest(gas: str, years: tuple[int, int], prov: dict, negate: bool, mode: str, min_years: int) -> dict:
    """Что должно стоять в манифесте растра устойчивости (ревью Н6)."""
    return {"gas": gas, "years": list(years), "params_hash": prov.get("params_hash"),
            "config_id": prov.get("config_id"), "algorithm_version": prov.get("algorithm_version"),
            "negate": negate, "mode": mode, "min_years": min_years if mode == "yearly" else None}


def step_pers(gas: str, years: tuple[int, int], n_tiles: int, negate: bool, prov: dict,
              mode: str = "yearly", min_years: int = MIN_YEARS) -> Path:
    """Растр устойчивости. mode=yearly — окно внутри года, активность в ≥ min_years годах
    (решение архитектора 2026-09-08); mode=period: прежний максимум по окнам всего периода.
    Рядом пишется манифест происхождения (версия и params_hash слоёв, газ, годы, знак, режим)."""
    clean = v3lib.clean_mask(from_asset=True)
    if mode == "yearly":
        # годы качаются по одному и сшиваются локально: единый серверный конвейер на семь лет
        # не проходит по памяти GEE даже на сетке 5×5
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        out = build_yearly_raster(gas, years, OUT_DIR, study_area(), min_years=min_years, negate=negate)
        v3lib.write_manifest(out, {**pers_manifest(gas, years, prov, negate, mode, min_years),
                                   "build_date": time.strftime("%Y-%m-%d")})
        return out
    else:
        coll = collection(gas, years)
        n_img = coll.size().getInfo()
        arr = coll.map(lambda im: im.select("z").updateMask(im.select("observed"))).toArray()
        img = persistence_image(arr, clean, max(1, n_img - K + 1), negate=negate)
    area = study_area()
    img = img.clip(area)  # выгрузка идёт по прямоугольнику региона, полигон надо накладывать явно
    b = area.bounds(1000).coordinates().get(0).getInfo()
    lons = [p[0] for p in b]; lats = [p[1] for p in b]
    parts = []
    # принятый режим (годовой) пишется под основным именем, прежний — с пометкой _permode
    tag = f"{gas}_{years[0]}-{years[1]}" + ("" if mode == "yearly" else "_permode") + ("_neg" if negate else "")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for t, rect in enumerate(tiles([min(lons), min(lats), max(lons), max(lats)], n_tiles), 1):
        geom = ee.Geometry.Rectangle(rect, "EPSG:4326", False).intersection(area, 1000)
        path = OUT_DIR / f"_tile_{tag}_{t:02d}.tif"
        t0 = time.time()
        url = img.getDownloadURL({"region": geom, "scale": v3lib.WORK_SCALE_M, "crs": v3lib.CRS, "format": "GEO_TIFF", "bands": BANDS})
        urllib.request.urlretrieve(url, path)
        parts.append(path)
        print(f"  плитка {t}/{n_tiles**2}: {path.stat().st_size/1e6:.1f} МБ, {time.time()-t0:.0f} с", flush=True)
    srcs = [rasterio.open(p) for p in parts]
    mosaic, tr = rio_merge(srcs)
    meta = srcs[0].meta.copy(); meta.update({"height": mosaic.shape[1], "width": mosaic.shape[2], "transform": tr})
    out = OUT_DIR / f"pers_{tag}.tif"
    with rasterio.open(out, "w", **meta) as dst:
        dst.write(mosaic)
    for s in srcs:
        s.close()
    for p in parts:
        p.unlink()
    v3lib.write_manifest(out, {**pers_manifest(gas, years, prov, negate, mode, min_years),
                               "build_date": time.strftime("%Y-%m-%d")})
    src_note = f"месяцев в коллекции {n_img}" if n_img is not None else f"режим годовой, лет не менее {min_years}"
    print(f"растр устойчивости: {out.name}, {mosaic.shape[1]}×{mosaic.shape[2]} px, {src_note}", flush=True)
    return out


def position(lon: float, lat: float, zapsib) -> str:
    if zapsib.contains(Point(lon, lat)):
        return "inside_region"
    if abs(lon - NORILSK[0]) < 1.5 and abs(lat - NORILSK[1]) < 0.8:
        return "external_reference"
    return "buffer"


def position_mismatches(feats: list[dict], path: Path | None = None) -> list[str]:
    """id записей, у которых положение (position) не равно положению по границе из файла path (по умолчанию текущий
    файл границы): то же правило position, что при шаге segment. Без файла границы проверка невозможна (отказ)."""
    path = ZAPSIB_GEOJSON if path is None else Path(path)
    if not path.exists():
        raise SystemExit(f"нет файла границы {path}: положение полей не проверяется")
    zapsib = shape(json.loads(path.read_text(encoding="utf-8"))["features"][0]["geometry"])
    return [f["properties"]["id"] for f in feats
            if f["properties"].get("position") != position(f["properties"]["lon"], f["properties"]["lat"], zapsib)]


def region_signature(path: Path | None = None) -> str | None:
    """Подпись границы равнины: sha256 файла, та же функция, что пишет null_control_position в снимок контроля
    (region_sha256). Файл в одну строку без переводов строк, поэтому core.autocrlf его байты не меняет."""
    path = ZAPSIB_GEOJSON if path is None else Path(path)
    return v3lib.file_sha256(path) if path.exists() else None


def catalog_config(gas: str, mode: str, min_years: int) -> dict:
    """Параметры уровня каталога (поверх месячных слоёв): пороги сегментации и критерий устойчивости.

    С 2026-10-11 (ревью Астры 2026-10-10, P1 №6) в config и catalog_hash входит подпись границы равнины
    region_sha256: отдельный ключ положения полей, не в части сегментации (поля от границы не зависят) и не в блоке
    уверенности и флагов (flag_artefacts.confidence_block). Граница задаёт свойство position записей (равнина, буфер)
    при шаге segment, а через него базовую уверенность и счёт заключительного нулевого контроля по положению;
    flag_artefacts положение не пересчитывает, а берёт из записей. Поэтому смена границы проходит только
    пересборкой каталога после нового null_control_position --check, а patch_catalog_provenance --rule-update
    её не принимает."""
    seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
    cfg = {**seg.THRESHOLDS[gas], "thresholds_layers": v3lib.ALGORITHM_VERSION, "K": K, "min_dist_km": seg.MIN_DIST_KM, "h_depth": seg.H_DEPTH,
           "persistence_mode": mode, "min_years": min_years if mode == "yearly" else None,
           "criterion_version": CRITERION_VERSION if mode == "yearly" else "period-max-2026-09-06"}
    if v3lib.ALGORITHM_VERSION >= "3.5.0":
        # правило уверенности и флагов входит в хэш каталога с 3.5.0 (у архивов 3.3.0 и 3.4.0 хэш прежний)
        import flag_artefacts  # noqa: PLC0415  ленивый импорт: модуль инициализирует ee
        cfg.update(flag_artefacts.confidence_block(gas))
        cfg["region_sha256"] = region_signature()
    return cfg


def catalog_hash(cfg: dict) -> str:
    """Хэш параметров каталога. params_hash слоёв не видит порогов сегментации: сборки SO₂ с z_min 2,0
    и 2,2 несли одинаковый run_id (CLAUDE.md §3.3, замечание при сверке с внешними каталогами).
    Реализация общая с проверками истории хэшей (v3lib.catalog_hash: производные члены config не входят)."""
    return v3lib.catalog_hash(cfg)


def null_check_inputs(doc: dict, gas: str, years: tuple[int, int], mode: str, min_years: int | None,
                      region_sha256: str | None) -> list[str]:
    """Расхождения входов отчёта заключительного контроля с текущими (чистая функция; пустой список: совпадают).

    Ревью Астры 2026-10-10, P1 №6: положительного вердикта, порога и растров мало, отчёт с другой границей
    равнины или другим правилом доли (false_max) иначе принимался, а положение полей затем считалось по текущей
    границе. Сверяются: режим --check, газ, годы периода, режим устойчивости и число лет активности (mode,
    min_years), граница равнины (region_sha256 снимка контроля и текущего файла), правило 5 % (false_max отчёта и
    снимка), классы размера, расстояние между пиками и седловина водораздела."""
    import null_control_position as ncp  # noqa: PLC0415  те же константы, что у отчёта
    prov = doc.get("provenance") or {}
    ctl = prov.get("control") or {}
    want = {"check": True, "gas": gas, "years": [int(years[0]), int(years[1])], "mode": mode,
            "min_years": min_years if mode == "yearly" else None, "region_sha256": region_sha256,
            "false_max": ncp.FALSE_MAX, "size_classes": [list(c) for c in ncp.SIZE_CLASSES],
            "min_dist_km": seg.MIN_DIST_KM, "h_depth": seg.H_DEPTH}
    got = {"check": bool(doc.get("check")) and bool(ctl.get("check")), "gas": doc.get("gas"),
           "years": [int(y) for y in (prov.get("years") or [])], "mode": prov.get("mode"),
           "min_years": prov.get("min_years"), "region_sha256": ctl.get("region_sha256"),
           "false_max": doc.get("false_max"), "size_classes": doc.get("size_classes"),
           "min_dist_km": ctl.get("min_dist_km"), "h_depth": ctl.get("h_depth")}
    bad = [f"{k}: в отчёте {got[k]!r}, ожидается {v!r}" for k, v in want.items() if got[k] != v]
    if ctl.get("false_max") != doc.get("false_max"):
        bad.append(f"false_max снимка {ctl.get('false_max')!r} и отчёта {doc.get('false_max')!r} различаются")
    if ctl.get("size_classes") is not None and ctl.get("size_classes") != doc.get("size_classes"):
        bad.append("size_classes снимка и отчёта различаются")
    if region_sha256 is None:
        bad.append("граница равнины не прочитана: положение полей не определяется")
    return bad


def required_null_check(gas: str, years: tuple[int, int], tif: Path, mode: str = "yearly",
                        min_years: int | None = MIN_YEARS, region_sha256: str | None = None) -> dict:
    """Каталог слоёв новее 3.3.0 собирается только после успешного заключительного нулевого контроля той
    же пары растров при том же пороге (`null_control_position --check`). Иначе прямой запуск
    `--steps segment` обошёл бы контроль, который держится на порядке шагов каскада (проверка Астры
    2026-09-30). С 2026-10-11 сверяются и входы контроля (null_check_inputs: граница равнины, правило 5 %,
    режим и число лет, классы размера); region_sha256 по умолчанию подпись текущего файла границы.
    Возвращает ссылку на отчёт для записи в файл источников (вне catalog_hash) с границей и правилом контроля."""
    rep = v3lib.report_dir() / f"null_control_{gas}_{years[0]}-{years[1]}_check.json"
    if not rep.exists():
        raise SystemExit(f"нет {rep.name}: сначала null_control_position --check при принятом пороге")
    doc = json.loads(rep.read_text(encoding="utf-8"))
    if doc.get("verdict") != "ok":
        raise SystemExit(f"{rep.name}: заключительный контроль не пройден ({doc.get('verdict')}), каталог не собирается")
    got, thr = doc["rows"][0]["threshold"], seg.THRESHOLDS[gas]
    if (float(got["z_min"]), int(got["min_cells"]), got["zmed_min"]) != \
            (float(thr["z_min"]), int(thr["min_cells"]), thr["zmed_min"]):
        raise SystemExit(f"{rep.name}: контроль сделан при пороге {got}, принят {thr}")
    region_sha256 = region_signature() if region_sha256 is None else region_sha256
    bad = null_check_inputs(doc, gas, years, mode, min_years, region_sha256)
    if bad:
        raise SystemExit(f"{rep.name}: входы контроля не совпадают с текущими: {'; '.join(bad)}; нужен новый "
                         "null_control_position --check")
    rasters = doc["provenance"]["rasters"]
    for path in (tif, tif.with_name(tif.stem + "_neg.tif")):
        if (rasters.get(path.name) or {}).get("sha256") != v3lib.file_sha256(path):
            raise SystemExit(f"{rep.name}: контроль сделан по другому {path.name}")
    return {"file": rep.name, "sha256": v3lib.file_sha256(rep), "verdict": "ok",
            "run_id": doc["provenance"].get("run_id"), "region_sha256": region_sha256,
            "false_max": doc.get("false_max"), "mode": mode, "min_years": min_years if mode == "yearly" else None}


def step_segment(gas: str, years: tuple[int, int], prov: dict, mode: str = "yearly",
                 min_years: int = MIN_YEARS) -> Path:
    cfg = catalog_config(gas, mode, min_years)
    chash = catalog_hash(cfg)
    tif = OUT_DIR / f"pers_{gas}_{years[0]}-{years[1]}.tif"
    # растр должен быть построен по тем же слоям, чьё происхождение получат поля (ревью Н6)
    v3lib.check_manifest(tif, {"layers_version": v3lib.ALGORITHM_VERSION,
                               **pers_manifest(gas, years, prov, False, mode, min_years)})
    # граница, по которой считается положение полей, та же, что в config (region_sha256) и в снимке контроля
    null_check = None if v3lib.ALGORITHM_VERSION == "3.3.0" else \
        required_null_check(gas, years, tif, mode, min_years, cfg.get("region_sha256"))
    b, tr, crs = seg.load(tif)
    res = seg.segment(b, tr, crs, gas)
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"]) \
        if ZAPSIB_GEOJSON.exists() else None
    if v3lib.ALGORITHM_VERSION >= "3.5.0" and region_signature() != cfg.get("region_sha256"):
        raise SystemExit("граница равнины изменилась между расчётом config и чтением файла")
    feats = []
    for rec in res["fields"] + res["subcores"]:
        geom = rec.pop("geometry")
        if zapsib is not None:
            rec["position"] = position(rec["lon"], rec["lat"], zapsib)
            # Решение архитектора 2026-09-06: равнина — основной каталог; буфер — флаг рельефа
            # и уровень уверенности (z ≥ 4 в ядре ≥ 4 ячеек → «уверенный», иначе «вероятный»)
            rec["terrain_caveat"] = rec["position"] == "buffer"
            # Ярус (решение архитектора 2026-09-14): поля из 4–7 ячеек — «кандидат», у этого класса доля
            # ложных по нулевому контролю в разы выше средней (NO₂ 2019–2025: 24 % против 4 %). Атрибут, не удаление.
            rec["tier"] = "candidate" if rec["cells"] < CANDIDATE_MIN_CELLS else "catalogue"
            rec["confidence"] = seg.base_confidence(rec, seg.CONFIDENCE[gas])  # одно правило с flag_artefacts
        rec.update({"gas": gas, "period": f"{years[0]}-{years[1]}", **prov,
                    "criterion_version": cfg["criterion_version"], "catalog_hash": chash,
                    "z_min": cfg["z_min"], "min_cells": cfg["min_cells"], "min_years": cfg["min_years"],
                    "run_id": f"{prov.get('config_id')}_{gas}_{years[0]}-{years[1]}_{(prov.get('params_hash') or '')[:8]}_{chash[:6]}",
                    "build_date": time.strftime("%Y-%m-%d")})
        feats.append({"type": "Feature", "geometry": geom, "properties": rec})
    out = OUT_DIR / f"sources_{gas}_{years[0]}-{years[1]}.geojson"
    # segmentation_hash: часть config, определяющая поля; по ней сверяются таблицы эпизодов (2026-10-09)
    new_src = {"type": "FeatureCollection", "features": feats,
               "config": {**cfg, "catalog_hash": chash, "segmentation_hash": v3lib.segmentation_hash(cfg)}}
    if null_check is not None:
        new_src["null_check"] = null_check  # ссылка на заключительный контроль, вне catalog_hash
    # история catalog_hash переносится, только если поля и сегментация те же (v3lib.carried_history)
    old_src = json.loads(out.read_text(encoding="utf-8")) if out.exists() else {}
    new_src["config"]["catalog_hash_history"] = v3lib.carried_history(old_src, new_src, time.strftime("%Y-%m-%d"),
                                                                      "пересборка каталога (segment)")
    # ряды прежнего набора полей откладываются до записи новых источников, чтобы после отказа шага
    # monthly не остался комплект «новые источники + старые ряды» (ревью Астры 2026-09-27, Р4); ряды тех же
    # полей при catalog_hash из истории (правка флагов) остаются
    series = OUT_DIR / f"monthly_{gas}_{years[0]}-{years[1]}.json"
    if series.exists():
        old = json.loads(series.read_text(encoding="utf-8"))
        if not v3lib.stamp_accepts({k: old.get(k) for k in ("sources_hash", "catalog_hash", "params_hash")},
                                   {k: v3lib.series_stamp(new_src)[k] for k in ("sources_hash", "catalog_hash", "params_hash")},
                                   v3lib.accepted_catalog_hashes(new_src["config"])):
            stale = series.with_name(f"{series.stem}.stale-{time.strftime('%Y%m%d-%H%M%S')}.json")
            series.rename(stale)
            print(f"ряды прежнего набора полей отложены: {stale.name}", flush=True)
    out.write_text(json.dumps(new_src, ensure_ascii=False), encoding="utf-8")
    pos = {}
    for f in feats:
        pos[f["properties"].get("position", "?")] = pos.get(f["properties"].get("position", "?"), 0) + 1
    print(f"источники: полей {len(res['fields'])}, подъядер {len(res['subcores'])}; положение {pos} -> {out.name}", flush=True)
    return out


VALUE_BANDS = [b for b in MONTHLY_BANDS if b != "observed"]
COVERED_MIN = v3lib.COVERED_MIN  # правило рядов и их проверка живут в v3lib (общие для потребителей)
SERIES_RULE = v3lib.SERIES_RULE


def month_field_image(im: ee.Image) -> ee.Image:
    """Полосы для рядов поля: значения только по годным ячейкам плюс доли `covered` и `observed` и
    диагностики по ячейкам с пролётами.

    Годная ячейка: наблюдена (`observed` = 1) и у неё есть z. Так ряды согласованы с растром
    устойчивости, где z тоже маскируется наблюдением поячеечно (change no2-so2-monthly-layers-v340,
    Р3). `covered` без маски (0 вне годных ячеек), его среднее по полю есть доля годных ячеек поля;
    `observed` в маске слоя, его среднее даёт прежнюю долю наблюдённых ячеек, для сравнения.
    Диагностики (решение архитектора 2026-09-30, п. 6): `n_pos` и `sza_pos` только в ячейках с хотя бы
    одним пролётом (n > 0), их средние по полю дают n_orbits и sza_med и у месяца-пропуска; `npos`
    (0/1 без маски) даёт долю таких ячеек. На слоях до 3.5.0 полоса n замаскирована вместе с z, и
    диагностика там неполна (см. v3lib.DIAGNOSTICS_UNMASKED).
    """
    ok = im.select("observed").unmask(0).eq(1).And(im.select("z").mask().gt(0))
    n = im.select("n")
    pos = n.unmask(0).gt(0)
    return (im.select(VALUE_BANDS).updateMask(ok)
            .addBands(ok.rename("covered")).addBands(im.select("observed"))
            .addBands(n.updateMask(pos).rename("n_pos"))
            .addBands(im.select("sza_med").updateMask(pos).rename("sza_pos"))
            .addBands(pos.rename("npos")))


def month_field_row(p: dict, gas: str, year: int, month: int, lat: float | None = None,
                    lon: float | None = None, diagnostics: bool = True) -> dict:
    """Запись поля за месяц: значения превышения пишутся только для наблюдённого месяца (covered_share ≥ 0,5).

    Число пролётов и угол Солнца берутся по ячейкам поля с пролётами и пишутся и у пропуска; тип пропуска
    выводится правилом `series_rules.gap_reason` по центру поля (lat, lon) и наличию пролётов (решения
    архитектора 2026-09-30, п. 5 и 6). diagnostics=False: слои, где n замаскирована годностью кольца
    (до 3.5.0); тогда диагностики пусты и «вне окна освещённости» не утверждается.
    """
    cov = p.get("covered_mean")
    observed = None if cov is None else cov >= COVERED_MIN
    val = (lambda k: p.get(k)) if observed else (lambda k: None)
    diag = series_rules.gap_diagnostics(p.get("n_pos_mean"), p.get("sza_pos_mean"),
                                        p.get("npos_mean") if diagnostics else None)
    n_pos = None if diag["n_pos_share"] is None else diag["n_pos_share"]
    return {"id": p["id"], "level": p["level"], "gas": gas, "year": year, "month": month,
            "observed": observed, "covered_share": cov, "observed_share": p.get("observed_mean"),
            "gap_reason": series_rules.gap_reason(gas, lat, lon, year, month, observed, n_pos),
            "exc": val("exc_mean"), "z": val("z_mean"), "z_max": val("z_max"),
            "v": val("v_mean"), "bg": val("med_mean"), "bg_mad": val("mad_mean"),
            "n_orbits": diag["n_orbits"], "sza_med": diag["sza_med"], "n_pos_share": diag["n_pos_share"],
            "high_sza_share": val("high_sza_mean"), "ring_extended_share": val("ring_extended_mean")}


sources_hash = v3lib.sources_hash
series_stamp = v3lib.series_stamp
load_series = v3lib.load_series


def step_monthly(gas: str, years: tuple[int, int]) -> Path:
    src = json.loads((OUT_DIR / f"sources_{gas}_{years[0]}-{years[1]}.geojson").read_text(encoding="utf-8"))
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry(f["geometry"]), {"id": f["properties"]["id"], "level": f["properties"]["level"]})
                               for f in src["features"]])
    coll = collection(gas, years)
    months = coll.aggregate_array("system:index").getInfo()
    out = OUT_DIR / f"monthly_{gas}_{years[0]}-{years[1]}.json"
    stamp = series_stamp(src)
    accept = v3lib.accepted_catalog_hashes(src["config"])  # ряды тех же полей при прежнем catalog_hash
    rows = load_series(out, stamp, accept_catalog_hashes=accept)
    done = {(r["id"], r["year"], r["month"]) for r in rows}
    centre = {f["properties"]["id"]: (f["properties"].get("lat"), f["properties"].get("lon")) for f in src["features"]}
    diagnostics = v3lib.DIAGNOSTICS_UNMASKED and v3lib.ALGORITHM_VERSION >= "3.5.0"  # n вне маски годности
    for idx in months:
        im = ee.Image(f"{v3lib.monthly_collection(gas)}/{idx}")
        g, y, m = idx.split("_"); y, m = int(y), int(m)
        if all((f["properties"]["id"], y, m) in done for f in src["features"]):
            continue
        t0 = time.time()
        # среднее по полю и максимум одним запросом: членство в каталоге определяется по ячейке,
        # поэтому активность месяца считается по z_max, а не по среднему (иначе две реализации
        # одного критерия расходятся — за семь лет 29 % полей оставались без периодов активности)
        red = ee.Reducer.mean().combine(ee.Reducer.max(), sharedInputs=True)
        res = month_field_image(im).reduceRegions(fc, red, v3lib.WORK_SCALE_M, crs=v3lib.CRS).getInfo()
        # недосчитанный месяц пересчитывается целиком и заменяет свои прежние записи (без повторов)
        rows = [r for r in rows if (r["year"], r["month"]) != (y, m)]
        for f in res["features"]:
            lat, lon = centre.get(f["properties"]["id"], (None, None))
            rows.append(month_field_row(f["properties"], gas, y, m, lat, lon, diagnostics))
        out.write_text(json.dumps({**stamp, "rows": rows}, ensure_ascii=False), encoding="utf-8")
        print(f"  {idx}: записей {len(res['features'])}, {time.time()-t0:.0f} с", flush=True)
    # после сборки ряды обязаны быть полными: каждое поле за каждый месяц коллекции (Р4)
    want_months = [(int(i.split("_")[1]), int(i.split("_")[2])) for i in months]
    rows = load_series(out, stamp, expect_ids={f["properties"]["id"] for f in src["features"]}, expect_months=want_months,
                       accept_catalog_hashes=accept)
    csv_path = OUT_DIR / f"monthly_{gas}_{years[0]}-{years[1]}.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        fields = list(dict.fromkeys(k for r in rows for k in r))  # объединение ключей, порядок первого появления
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)
    v3lib.write_manifest(csv_path, stamp)  # у CSV нет верхней метки JSON, происхождение рядом
    print(f"месячные записи: {len(rows)} -> {out.name}", flush=True)
    return out


def runs_of_activity(series: list, z_min: float, field: str = "z_max") -> list:
    """Периоды активности: серии подряд идущих наблюдённых месяцев (пропуски перепрыгиваются), в которых
    любое окно из K содержит медиану z ≥ z_min. Возвращает [(год-месяц начала, конца, число месяцев)].

    Считается по максимуму z в поле (`field`), а не по среднему: в каталог поле попадает по
    ячейке, и среднее по полигону систематически ниже поячеечного порога."""
    obs = [(r["year"], r["month"], r.get(field, r.get("z")))
           for r in series if r.get("observed") and r.get(field, r.get("z")) is not None]
    active = [False] * len(obs)
    for i in range(len(obs) - K + 1):
        if float(np.median([o[2] for o in obs[i:i + K]])) >= z_min:
            for j in range(i, i + K):
                active[j] = True
    runs, start = [], None
    for i, a in enumerate(active + [False]):
        if a and start is None:
            start = i
        elif not a and start is not None:
            runs.append((f"{obs[start][0]}-{obs[start][1]:02d}", f"{obs[i-1][0]}-{obs[i-1][1]:02d}", i - start)); start = None
    return runs


def years_active_within_year(series: list, z_min: float, field: str = "z_max") -> list[int]:
    """Годы активности тем же правилом, что растр устойчивости (ревью Астры Н9, задача 4.6): внутри
    календарного года окна из K подряд наблюдённых месяцев этого года (пропуски перепрыгиваются), год
    активен, если медиана z хотя бы одного окна не ниже z_min. Окна через границу года не строятся,
    поэтому ненаблюдённый год между двумя активными зимами активным не становится."""
    by_year: dict[int, list[float]] = {}
    for r in sorted(series, key=lambda r: (r["year"], r["month"])):
        v = r.get(field, r.get("z"))
        if r.get("observed") and v is not None:
            by_year.setdefault(int(r["year"]), []).append(float(v))
    return sorted(y for y, zs in by_year.items()
                  if any(float(np.median(zs[i:i + K])) >= z_min for i in range(len(zs) - K + 1)))


def step_sources(gas: str, years: tuple[int, int]) -> Path:
    path = OUT_DIR / f"sources_{gas}_{years[0]}-{years[1]}.geojson"
    src = json.loads(path.read_text(encoding="utf-8"))
    rows = load_series(OUT_DIR / f"monthly_{gas}_{years[0]}-{years[1]}.json", series_stamp(src), must_exist=True,
                       allow_legacy=True, expect_ids={f["properties"]["id"] for f in src["features"]},
                       expect_months=v3lib.period_months(years),
                       accept_catalog_hashes=v3lib.accepted_catalog_hashes(src.get("config") or {}))
    seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
    z_min = seg.THRESHOLDS[gas]["z_min"]
    by = {}
    for r in rows:
        by.setdefault(r["id"], []).append(r)
    for f in src["features"]:
        p = f["properties"]; s = sorted(by.get(p["id"], []), key=lambda r: (r["year"], r["month"]))
        obs = [r for r in s if r.get("observed") and r.get("z") is not None]
        zs = [r["z"] for r in obs]                                   # среднее по полю
        zx = [r["z_max"] for r in obs if r.get("z_max") is not None]  # максимум по полю
        runs = runs_of_activity(s, z_min)  # описательные периоды, могут переходить через границу года
        yrs = years_active_within_year(s, z_min)
        p.update({"n_months_observed": len(obs), "n_months_active": int(sum(1 for z in zx if z >= z_min)),
                  "z_period_median": None if not zs else round(float(np.median(zs)), 2),
                  "z_max_period_median": None if not zx else round(float(np.median(zx)), 2),
                  "exc_period_median": None if not obs else round(float(np.median([r["exc"] for r in obs])), 1),
                  "persistent_whole_period": bool(zx) and float(np.median(zx)) >= z_min,
                  "activity_runs": [{"start": a, "end": b, "months": n} for a, b, n in runs],
                  "years_active": yrs, "n_years_active": len(yrs)})
    path.write_text(json.dumps(src, ensure_ascii=False), encoding="utf-8")
    n_f = sum(1 for f in src["features"] if f["properties"]["level"] == "field")
    print(f"атрибуты источников обновлены: полей {n_f}, всего записей {len(src['features'])} -> {path.name}", flush=True)
    return path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2", choices=list(v3lib.GAS))
    ap.add_argument("--years", default="2021")
    ap.add_argument("--steps", default="pers,segment,monthly,sources")
    ap.add_argument("--tiles", type=int, default=3)
    ap.add_argument("--negate", action="store_true")
    ap.add_argument("--mode", default="yearly", choices=["yearly", "period"],
                    help="yearly — окно внутри года, активность в ≥ min-years годах (принято 2026-09-08)")
    ap.add_argument("--min-years", type=int, default=MIN_YEARS)
    args = ap.parse_args()
    years = tuple(int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    steps = args.steps.split(",")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prov = provenance(collection(args.gas, years))
    print("происхождение:", prov, flush=True)
    if "pers" in steps:
        step_pers(args.gas, years, args.tiles, args.negate, prov, args.mode, args.min_years)
    if "segment" in steps and not args.negate:
        step_segment(args.gas, years, prov, args.mode, args.min_years)
    if "monthly" in steps and not args.negate:
        step_monthly(args.gas, years)
    if "sources" in steps and not args.negate:
        step_sources(args.gas, years)
    print("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
