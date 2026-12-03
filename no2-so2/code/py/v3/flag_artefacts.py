"""Ковариаты поверхности/атмосферы и флаги артефактов по записям каталога (change no2-so2-artefact-flags).

Ковариаты (по полигону записи, если не сказано иное):
  terrain_std_ring_m: разброс высот (MERIT DEM) в кольце 50-150 км вокруг центроида, 1 км;
  elev_mean_m, terrain_std_m: высота и её разброс в полигоне;
  water_share: доля пикселей с встречаемостью поверхностной воды ≥ 50 % (JRC GSW), 500 м;
  sea_share: доля полигона без данных рельефа (море, морской лёд);
  snow_active_share: средний снежный покров (ERA5-Land, %) по активным месяцам записи;
  aai_active_mean, aai_active_max: индекс поглощающего аэрозоля (полоса продукта) по активным месяцам
    (справочно: флаг по максимуму снят 2026-10-09);
  aai_active_share: доля активных месяцев с индексом аэрозоля не ниже AAI_MONTH_LEVEL (1,0) среди
    активных месяцев с известным индексом (флаг aerosol с 2026-10-09);
  high_sza_active_share: доля активных месяцев с углом Солнца sza_med не ниже порога HIGH_SZA_FLAG_FROM
    (SO₂ 50°, NO₂ 45°; из месячных записей, без перевыгрузки слоёв).

Флаги (пороги в FLAG_THRESHOLDS, по газам; версия FLAGS_VERSION с датой):
  terrain, water_ice (вода + море), snow, aerosol (доля активных месяцев с аэрозолем), high_sza (только SO₂),
  regional_bias (только SO₂: список полей из файла данных REGIONAL_BIAS_FILES, разбор скоплений 2026-10-07).
Флаги не удаляют записи. Понижение `confidence` до «probable» (DNA v3 §3.9): флаги у записи без объекта
(тип unattributed или city) или с основанием атрибуции «смежное поле» (adjacent_field, с 2026-10-09);
regional_bias понижает независимо от атрибуции (одно определение в confidence_rules, его же применяют
confidence_calibrate и sensitivity_v350, с 2026-10-11). Базовый уровень уверенности пересчитывается заново по
правилу каталога (segment.base_confidence: равнина «уверенный», буфер по связному ядру).

Месячные ковариаты сохраняются в <папка каталога>/monthly_covariates_{gas}_{period}.json,
поэтому пороги можно менять без обращения к GEE (--skip-gee). Кэш и ряды, собранные при прежнем
catalog_hash тех же полей (catalog_hash_history каталога), принимаются с предупреждением.

Блок config каталога (confidence_block) с 2026-10-10 включает и правило атрибуции с подписями реестра
(attribute.attribution_block, решение архитектора 2026-10-10, п. 4). Правка блока уверенности, флагов и
атрибуции при прежних полях (новый FLAGS_VERSION, правка реестра или правила атрибуции): сначала
`patch_catalog_provenance.py --rule-update` (прежнее имя режима --flags-update; config, catalog_hash, история
хэшей), затем attribute.py (если менялась атрибуция) и этот скрипт.

Использование: python src/py/v3/flag_artefacts.py --gas NO2 --years 2021 [--skip-gee]
"""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely.geometry import shape, mapping
from shapely.ops import transform as shp_transform

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
import segment as seg  # noqa: E402
import attribute  # noqa: E402  правило атрибуции и подписи реестра в том же блоке config
import confidence_rules  # noqa: E402  правило понижения по флагам без GEE, общее с калибровкой и чувствительностью

_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
DEM = "MERIT/DEM/v1_0_3"
GSW = "JRC/GSW1_4/GlobalSurfaceWater"
SNOW = "ECMWF/ERA5_LAND/MONTHLY_AGGR"
RING_KM = (50, 150)
# 2026-10-09 (решения архитектора 2026-10-07, п. 4, и 2026-10-08, п. 4; docs/v3/catalog_v350/flags_update_2026-10-09.md):
# аэрозоль по доле активных месяцев, понижение и у основания «смежное поле», признак regional_bias у SO₂.
# Прежняя версия 2026-09-26 (аэрозоль по максимуму за активные месяцы) записана в catalog_hash_history каталога.
FLAGS_VERSION = "2026-10-09"
# Порог угла Солнца для флага high_sza. Флаг считается по непрерывному sza_med и от полосы high_sza
# месячных слоёв не зависит; в слоях 3.3.0 полоса по 45° у обоих газов, в слоях 3.4.0 её порог
# совпадает с этим (v3lib.GAS[gas]["high_sza_from"]).
# SO₂ 50° (архитектор 2026-09-26): при 45° флаг метил широту (75 полей из 211, все севернее 64°,
# включая Воркуту, Усинск, Печору), при 55° почти никого (3 поля), при 50° 26 полей с активными
# месяцами в верхней четверти углов у ворот 60°. Разделения атрибутированных и неатрибутированных
# полей нет ни при каком пороге (Фишер, p ≥ 0,2), поэтому порог обоснован положением у ворот.
HIGH_SZA_FLAG_FROM = {"NO2": 45.0, "SO2": 50.0}
TERRAIN_FIELD_MIN_M = 60.0  # флаг рельефа только при разбросе высот внутри самого поля не ниже этого
# Снежный флаг снят для NO₂ (решение архитектора 2026-09-08): NO₂ над Сибирью виден прежде всего
# зимой, поэтому снег в активные месяцы есть у всех реальных источников и признак не различает.
# Замер на семилетнем каталоге: медиана доли снежных активных месяцев у полей с объектом 90 %,
# у полей без объекта 73 % — признак работал в обратную сторону, помечая города.
# Для SO₂ снег остаётся: там окно наблюдений летнее и снег — действительно признак артефакта.
# Аэрозоль (решение архитектора 2026-10-07, п. 4): флаг по доле активных месяцев с индексом не ниже
# AAI_MONTH_LEVEL, а не по одному месяцу. При прежнем правиле (максимум за активные месяцы ≥ 1,0) у всех семи
# полей SO₂ с флагом это был ровно один месяц из 7-21 активных; у NO₂ ни одного активного месяца с индексом
# ≥ 1,0 нет. Распределение доли на каталоге 3.5.0 (flags_update_2026-10-09.md §1): у полей с объектом,
# городских и смежных не больше 0,083, у полей без объекта не больше 0,143 (оба максимума: один месяц).
# Порог 0,3: при наименьшем в каталоге числе активных месяцев с известным индексом (4) один месяц даёт 0,25
# и флага не ставит; флаг требует аэрозоля не меньше чем в 30 % активных месяцев (при 4-6 месяцах это два).
AAI_MONTH_LEVEL = 1.0
FLAG_THRESHOLDS = {
    "NO2": {"terrain_std_ring_m": 250.0, "water_ice_share": 0.5, "snow_active_share": None, "aai_active_share": 0.3},
    "SO2": {"terrain_std_ring_m": 250.0, "water_ice_share": 0.5, "snow_active_share": 30.0, "aai_active_share": 0.3, "high_sza_active_share": 0.5},
}
FLAG_NAMES = {"terrain_std_ring_m": "terrain", "water_ice_share": "water_ice", "snow_active_share": "snow",
              "aai_active_share": "aerosol", "high_sza_active_share": "high_sza"}
# Понижение по флагам (DNA v3 §3.9; смежное поле с 2026-10-09, regional_bias независимо от атрибуции) и его
# константы определены один раз в confidence_rules (без GEE): тем же правилом пользуются калибровка уровня и
# пакет чувствительности (ревью Астры 2026-10-10, P1 №9). Имена ниже оставлены для прежних вызовов.
DOWNGRADE_SOURCE_TYPES = confidence_rules.DOWNGRADE_SOURCE_TYPES
DOWNGRADE_BASES = confidence_rules.DOWNGRADE_BASES
REGIONAL_BIAS_FLAG = confidence_rules.REGIONAL_BIAS_FLAG
downgraded = confidence_rules.downgraded
REGIONAL_BIAS_FILES = {"SO2": _REPO_ROOT / "data" / "catalog_flags" / "regional_bias_SO2_2026-10-09.json"}


def to_ee_fc(features: list) -> ee.FeatureCollection:
    return ee.FeatureCollection([ee.Feature(ee.Geometry(f["geometry"]), {"id": f["properties"]["id"]}) for f in features])


def ring_fc(features: list) -> ee.FeatureCollection:
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    inv = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True).transform
    out = []
    for f in features:
        p = f["properties"]
        c = shp_transform(fwd, shape({"type": "Point", "coordinates": [p["lon"], p["lat"]]}))
        ring = c.buffer(RING_KM[1] * 1000).difference(c.buffer(RING_KM[0] * 1000))
        out.append(ee.Feature(ee.Geometry(mapping(shp_transform(inv, ring))), {"id": p["id"]}))
    return ee.FeatureCollection(out)


def static_covariates(features: list) -> dict:
    fc = to_ee_fc(features)
    dem = ee.Image(DEM).select("dem")
    r1 = dem.reduceRegions(fc, ee.Reducer.mean().combine(ee.Reducer.stdDev(), sharedInputs=True), 1000, crs=v3lib.CRS).getInfo()
    sea = dem.mask().Not().unmask(1).rename("sea")  # нет рельефа → море/лёд
    water = ee.Image(GSW).select("occurrence").unmask(0).gte(50).rename("w")
    r2 = water.addBands(sea).reduceRegions(fc, ee.Reducer.mean(), 500, crs=v3lib.CRS).getInfo()
    r3 = dem.reduceRegions(ring_fc(features), ee.Reducer.stdDev(), 1000, crs=v3lib.CRS).getInfo()
    out = defaultdict(dict)
    for f in r1["features"]:
        out[f["properties"]["id"]].update({"elev_mean_m": f["properties"].get("mean"), "terrain_std_m": f["properties"].get("stdDev")})
    for f in r2["features"]:
        out[f["properties"]["id"]].update({"water_share": f["properties"].get("w"), "sea_share": f["properties"].get("sea")})
    for f in r3["features"]:
        out[f["properties"]["id"]]["terrain_std_ring_m"] = f["properties"].get("stdDev")
    return out


def monthly_covariates(features: list, gas: str, years: tuple[int, int]) -> dict:
    fc = to_ee_fc(features)
    cid = v3lib.GAS[gas]["collection"]
    out = {}
    for y in range(years[0], years[1] + 1):
        for m in range(1, 13):
            d0, d1 = v3lib.month_range(y, m)
            snow = ee.Image(ee.ImageCollection(SNOW).filterDate(d0, d1).first()).select("snow_cover").rename("snow")
            aai = ee.ImageCollection(cid).filterDate(d0, d1).select("absorbing_aerosol_index").mean().rename("aai")
            res = snow.addBands(aai).reduceRegions(fc, ee.Reducer.mean(), 5500, crs=v3lib.CRS).getInfo()
            for f in res["features"]:
                p = f["properties"]
                out[f"{p['id']}|{y}|{m}"] = {"snow": p.get("snow"), "aai": p.get("aai")}
            print(f"  ковариаты {y}-{m:02d}", flush=True)
    return out


def ids_sha256(ids) -> str:
    """Подпись списка id: sha256 канонического JSON отсортированного списка (не зависит от переводов строк файла)."""
    import hashlib  # noqa: PLC0415
    return hashlib.sha256(json.dumps(sorted(ids), ensure_ascii=False).encode("utf-8")).hexdigest()


def load_regional_bias(gas: str, path: Path | None = None) -> dict | None:
    """Файл данных признака regional_bias газа (None, если для газа признака нет) с проверкой формы:
    газ и версия слоёв те же, id уникальны, состав групп совпадает со списком, у каждой группы затравки."""
    path = REGIONAL_BIAS_FILES.get(gas) if path is None else path
    if path is None:
        return None
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    if doc.get("flag") != REGIONAL_BIAS_FLAG or doc.get("gas") != gas:
        raise SystemExit(f"{Path(path).name}: файл признака {doc.get('flag')} для {doc.get('gas')}, ожидается {REGIONAL_BIAS_FLAG} для {gas}")
    if doc.get("layers_version") != v3lib.ALGORITHM_VERSION:
        raise SystemExit(f"{Path(path).name}: список составлен на слоях {doc.get('layers_version')}, читаются {v3lib.ALGORITHM_VERSION}")
    ids = list(doc.get("ids") or [])
    by_groups = sorted(i for g in (doc.get("groups") or {}).values() for i in g["ids"])
    if not ids or len(set(ids)) != len(ids) or sorted(ids) != by_groups:
        raise SystemExit(f"{Path(path).name}: список id пуст, с повторами или не совпадает с составом групп")
    if not all(g.get("seeds") and set(g["seeds"]) <= set(g["ids"]) for g in doc["groups"].values()):
        raise SystemExit(f"{Path(path).name}: у группы нет затравок или они вне её состава")
    return doc


def regional_bias_source(gas: str) -> dict | None:
    """Ссылка на список полей regional_bias для config каталога (входит в catalog_hash): файл, дата, разбор,
    правило отбора, число и подпись id. Правка списка меняет catalog_hash."""
    doc = load_regional_bias(gas)
    if doc is None:
        return None
    path = REGIONAL_BIAS_FILES[gas]
    return {"file": path.relative_to(_REPO_ROOT).as_posix(), "date": doc["date"], "review": doc["source"]["review"],
            "rule": {k: doc["rule"][k] for k in ("level", "linkage", "gap_km", "seeds")},
            "n_ids": len(doc["ids"]), "ids_sha256": ids_sha256(doc["ids"])}


def chain_members(polys: dict, seeds: list, gap_m: float) -> set:
    """Поля, связанные с затравками цепочкой полигонов с зазором не больше gap_m (одиночная связь; polys: id ->
    полигон в метрах EPSG:6931). Та же процедура, что review_so2_clusters.single_linkage."""
    out, frontier = set(seeds), list(seeds)
    while frontier:
        a = frontier.pop()
        for b, g in polys.items():
            if b not in out and polys[a].distance(g) <= gap_m:
                out.add(b)
                frontier.append(b)
    return out


def check_regional_bias(doc: dict, src: dict) -> set:
    """Список regional_bias годится для этого каталога: составлен на тех же полях (подпись набора полей),
    все id есть среди полей, и правило отбора (затравки, зазор) на текущих полигонах даёт тот же состав
    групп. Возвращает множество id полей."""
    have = v3lib.sources_hash(src)
    want = (doc.get("catalog") or {}).get("sources_hash")
    if want != have:
        raise SystemExit(f"список {REGIONAL_BIAS_FLAG} составлен на другом наборе полей (sources_hash {str(want)[:8]}, "
                         f"каталог {have[:8]}): номера полей не те, пересчитайте состав по правилу и пересмотрите список")
    fields = {f["properties"]["id"]: f for f in src["features"] if f["properties"].get("level") == "field"}
    missing = sorted(set(doc["ids"]) - set(fields))
    if missing:
        raise SystemExit(f"список {REGIONAL_BIAS_FLAG}: нет таких полей в каталоге: {missing}")
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    polys = {fid: shp_transform(fwd, shape(f["geometry"])) for fid, f in fields.items()}
    gap_m = float(doc["rule"]["gap_km"]) * 1000.0
    for key, g in doc["groups"].items():
        got = chain_members(polys, list(g["seeds"]), gap_m)
        if got != set(g["ids"]):
            raise SystemExit(f"список {REGIONAL_BIAS_FLAG}, группа {key}: правило даёт другой состав "
                             f"(лишние {sorted(got - set(g['ids']))}, нет {sorted(set(g['ids']) - got)})")
    return set(doc["ids"])


def confidence_block(gas: str) -> dict:
    """Правило уверенности, флагов и атрибуции целиком, для config каталога (входит в catalog_hash: ревью Астры
    2026-09-30, раздел 3; флаги понижают уверенность, поэтому их версия и пороги тоже здесь). Понижение зависит
    от типа и основания атрибуции, поэтому в блоке и правило атрибуции с подписями реестра
    (attribute.attribution_block, решение архитектора 2026-10-10, п. 4). Часть сегментации блок не затрагивает."""
    seg.assert_confidence_for(v3lib.ALGORITHM_VERSION)
    c = seg.CONFIDENCE[gas]
    # метка версии правила хранится в наборе (3.5.0: core-2026-10-06); у прежних версий прежняя метка
    return {"confidence_rule_version": c.get("rule_version", "confidence-2026-09-30"), "confidence_z_min": c["z"],
            "confidence_min_cells": c["min_cells"],
            "confidence_connectivity": 8 if c["rule"] == "core" else None,
            "confidence_downgrade": confidence_rules.DOWNGRADE_TEXT,  # из тех же констант, что downgraded
            "downgrade_source_types": list(DOWNGRADE_SOURCE_TYPES), "downgrade_bases": list(DOWNGRADE_BASES),
            "flags_version": FLAGS_VERSION, "flag_thresholds": FLAG_THRESHOLDS[gas], "aai_month_level": AAI_MONTH_LEVEL,
            "high_sza_flag_from": HIGH_SZA_FLAG_FROM[gas], "terrain_field_min_m": TERRAIN_FIELD_MIN_M,
            "regional_bias_source": regional_bias_source(gas), **attribute.attribution_block()}


def base_confidence(p: dict, gas: str) -> str:
    """Уверенность до флагов по правилу читаемой версии (segment.base_confidence)."""
    return seg.base_confidence(p, seg.CONFIDENCE[gas])


def flag_record(p: dict, act: list, mon: dict, gas: str, regional: bool = False) -> None:
    """Ковариаты активных месяцев, флаги и уверенность одной записи (поля или подъядра), на месте.

    p: свойства записи со статическими ковариатами; act: активные месяцы [(год, месяц, sza_med)];
    mon: месячные ковариаты кэша {"id|год|месяц": {"snow", "aai"}}; regional: запись входит в список
    regional_bias (поле списка или его подъядро)."""
    def month_vals(name: str) -> list:
        out = []
        for y, m, _ in act:
            v = (mon.get(f"{p['id']}|{y}|{m}") or {}).get(name)
            if v is not None:
                out.append(v)
        return out

    snows, aais = month_vals("snow"), month_vals("aai")
    szas = [s for _, _, s in act if s is not None]
    p["water_ice_share"] = None if p.get("water_share") is None else round(float(p["water_share"]) + float(p.get("sea_share") or 0), 3)
    p["snow_active_share"] = None if not snows else round(float(np.mean(snows)), 1)
    p["aai_active_mean"] = None if not aais else round(float(np.mean(aais)), 2)
    p["aai_active_max"] = None if not aais else round(float(np.max(aais)), 2)  # справочно, флаг по доле
    p["aai_active_n"] = len(aais)  # активных месяцев с известным индексом (знаменатель доли)
    p["aai_active_share"] = None if not aais else round(float(np.mean([a >= AAI_MONTH_LEVEL for a in aais])), 3)
    sza_from = HIGH_SZA_FLAG_FROM[gas]
    p["high_sza_active_share"] = None if not szas else round(float(np.mean([s >= sza_from for s in szas])), 2)
    p["high_sza_from_deg"] = sza_from
    p["n_months_active_cov"] = len(act)
    thr = FLAG_THRESHOLDS[gas]
    flags = [FLAG_NAMES[k] for k, t in thr.items() if t is not None and p.get(k) is not None and p[k] >= t]
    # Рельеф кольца сам по себе не делает поле артефактом: у Бийска (собственный разброс высот
    # 26 м) кольцо 50-150 км дотягивается до предгорий Алтая, и город терял уверенность
    # (ревью каталога, §11). Флаг оставляем только там, где само поле не плоское.
    if "terrain" in flags and (p.get("terrain_std_m") or 0.0) < TERRAIN_FIELD_MIN_M:
        flags.remove("terrain")
    if regional:
        flags.append(REGIONAL_BIAS_FLAG)
    p["artefact_flags"] = flags
    p["flag_thresholds_version"] = FLAGS_VERSION
    p["confidence"] = base_confidence(p, gas)
    if downgraded(p):
        p["confidence"] = "probable"


def change_reasons(before: dict, after: dict) -> list[str]:
    """Причины смены уверенности записи между входным и выходным файлом (для отчёта): по флагам и правилу."""
    fb, fa = set(before.get("artefact_flags") or []), set(after.get("artefact_flags") or [])
    out = []
    if "aerosol" in fb and "aerosol" not in fa:
        out.append("aerosol снят (доля месяцев)")
    if "aerosol" in fa and "aerosol" not in fb:
        out.append("aerosol поставлен (доля месяцев)")
    if REGIONAL_BIAS_FLAG in fa and REGIONAL_BIAS_FLAG not in fb:
        out.append("regional_bias")
    if fa - {REGIONAL_BIAS_FLAG} and after.get("attribution_basis") in DOWNGRADE_BASES \
            and after.get("source_type") not in DOWNGRADE_SOURCE_TYPES:
        out.append("смежное поле с флагами")
    other = (fa ^ fb) - {"aerosol", REGIONAL_BIAS_FLAG}
    if other:
        out.append("прочие флаги: " + ", ".join(sorted(other)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--skip-gee", action="store_true")
    args = ap.parse_args()
    years = tuple(int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    period = f"{years[0]}-{years[1]}"
    path = CAT / f"sources_{args.gas}_{period}.geojson"
    cov_path = CAT / f"monthly_covariates_{args.gas}_{period}.json"
    src = json.loads(path.read_text(encoding="utf-8"))
    feats = src["features"]
    # флаги меняют уверенность, поэтому правило и пороги должны быть теми, что вошли в хэш каталога;
    # каталог с другим или отсутствующим блоком не перезаписывается (ревью Астры 2026-09-30, раздел 3)
    want = confidence_block(args.gas)
    cfg = src.get("config") or {}
    diff = {k: (cfg.get(k), v) for k, v in want.items() if cfg.get(k) != v}
    if diff and v3lib.ALGORITHM_VERSION >= "3.5.0":
        raise SystemExit(f"config каталога не содержит текущего правила уверенности, флагов и атрибуции: {sorted(diff)}; "
                         "при прежних полях: patch_catalog_provenance.py --rule-update (история catalog_hash), "
                         "иначе пересоберите каталог (segment) тем же кодом, что считает флаги")
    # список regional_bias сверяется с полями каталога и с правилом отбора до расчёта
    rb_doc = load_regional_bias(args.gas)
    rb_ids = set() if rb_doc is None else check_regional_bias(rb_doc, src)
    # ряды только той же версии слоёв, того же правила и того же набора полей (ревью Н5); при прежнем
    # catalog_hash тех же полей (история каталога) с предупреждением
    stamp = v3lib.series_stamp(src)
    accept = v3lib.accepted_catalog_hashes(cfg)
    monthly = v3lib.load_series(CAT / f"monthly_{args.gas}_{period}.json", stamp, must_exist=True, allow_legacy=True,
                                expect_ids={f["properties"]["id"] for f in src["features"]},
                                expect_months=v3lib.period_months(years), accept_catalog_hashes=accept)
    seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
    z_min = seg.THRESHOLDS[args.gas]["z_min"]
    active = defaultdict(list)
    for r in monthly:
        # активность месяца — по максимуму z в поле, как в периодах активности (catalog_build):
        # по среднему у крупных полей (Усть-Каменогорск, Экибастуз) не набиралось ни одного
        # активного месяца, и флаги не могли сработать по построению (ревью каталога, §3)
        zr = r.get("z_max", r.get("z"))
        if r.get("observed") and zr is not None and zr >= z_min:
            active[r["id"]].append((r["year"], r["month"], r.get("sza_med")))

    if args.skip_gee and cov_path.exists():
        store = json.loads(cov_path.read_text(encoding="utf-8"))
        got = {k: store.get(k) for k in stamp}
        # кэш ковариат другого набора полей или другой версии слоёв не принимается (ревью Н6); кэш тех же полей
        # при прежнем catalog_hash из истории каталога (правка флагов) принимается с предупреждением
        if not v3lib.stamp_accepts(got, stamp, accept) and not v3lib.legacy_ok(store, stamp):
            raise SystemExit(f"{cov_path.name}: кэш построен для {got}, текущие {stamp}; нужен расчёт без --skip-gee")
        if got != stamp and v3lib.stamp_accepts(got, stamp, accept):
            print(f"предупреждение: {cov_path.name} построен при catalog_hash {str(got['catalog_hash'])[:8]} (история "
                  f"каталога: те же поля и сегментация), текущий {str(stamp['catalog_hash'])[:8]}", flush=True)
        stat, mon = store["static"], store["monthly"]
    else:
        t0 = time.time()
        stat = static_covariates(feats)
        print(f"статические ковариаты: {time.time()-t0:.0f} с", flush=True)
        mon = monthly_covariates(feats, args.gas, years)
        cov_path.write_text(json.dumps({**stamp, "static": stat, "monthly": mon, "built": time.strftime("%Y-%m-%d")},
                                       ensure_ascii=False), encoding="utf-8")

    thr = FLAG_THRESHOLDS[args.gas]
    # прежние флаги и уверенность записей: только для раздела «изменения» отчёта
    before = {f["properties"]["id"]: {"artefact_flags": list(f["properties"].get("artefact_flags") or []),
                                      "confidence": f["properties"].get("confidence")} for f in feats}
    for f in feats:
        p = f["properties"]; p.update(stat.get(p["id"], {}))
        # поле списка regional_bias и его подъядра (части того же поля)
        regional = p["id"] in rb_ids or p.get("parent") in rb_ids
        flag_record(p, active.get(p["id"], []), mon, args.gas, regional)
    path.write_text(json.dumps(src, ensure_ascii=False), encoding="utf-8")

    fields = [f["properties"] for f in feats if f["properties"]["level"] == "field"]
    groups = {"атрибутированные, равнина": [p for p in fields if p.get("source_type") != "unattributed" and p.get("position") == "inside_region"],
              "неатрибутированные, равнина": [p for p in fields if p.get("source_type") == "unattributed" and p.get("position") == "inside_region"],
              "атрибутированные, буфер": [p for p in fields if p.get("source_type") != "unattributed" and p.get("position") == "buffer"],
              "неатрибутированные, буфер": [p for p in fields if p.get("source_type") == "unattributed" and p.get("position") == "buffer"]}
    sza_from = HIGH_SZA_FLAG_FROM[args.gas]
    lines = [f"# Флаги артефактов: {args.gas} {period}", "",
             f"Пороги (версия {FLAGS_VERSION}): {thr}; аэрозоль: доля активных месяцев с индексом не ниже "
             f"{AAI_MONTH_LEVEL:g}; угол Солнца для high_sza: {sza_from:g}°.", "",
             f"Понижение до «вероятный»: {want['confidence_downgrade']}.", "",
             "## Ковариаты по группам (медиана / p90)", "",
             f"| группа | n | рельеф в кольце, м | рельеф в полигоне, м | вода+море | снег в активные мес., % | аэрозоль макс. в активные | доля мес. с аэрозолем ≥ {AAI_MONTH_LEVEL:g} | доля мес. с углом ≥ {sza_from:g}° |",
             "|---|---|---|---|---|---|---|---|---|"]
    def q(vals, d=1):
        vals = [v for v in vals if v is not None]
        return "-" if not vals else f"{np.median(vals):.{d}f} / {np.percentile(vals, 90):.{d}f}"
    for name, g in groups.items():
        lines.append(f"| {name} | {len(g)} | {q([p.get('terrain_std_ring_m') for p in g])} | {q([p.get('terrain_std_m') for p in g])} | "
                     f"{q([p.get('water_ice_share') for p in g])} | {q([p.get('snow_active_share') for p in g])} | {q([p.get('aai_active_max') for p in g])} | "
                     f"{q([p.get('aai_active_share') for p in g], 2)} | {q([p.get('high_sza_active_share') for p in g])} |")
    cnt = Counter(fl for p in fields for fl in p["artefact_flags"])
    lines += ["", "## Флаги", "", "| флаг | полей | внутри равнины | из них неатрибутированных |", "|---|---|---|---|"]
    for fl, n in cnt.most_common():
        lines.append(f"| {fl} | {n} | {sum(1 for p in fields if fl in p['artefact_flags'] and p.get('position') == 'inside_region')} | "
                     f"{sum(1 for p in fields if fl in p['artefact_flags'] and p.get('source_type') == 'unattributed')} |")
    if rb_doc is not None:
        rb = want["regional_bias_source"]
        lines += ["", f"Признак {REGIONAL_BIAS_FLAG}: список {rb['n_ids']} полей из `{rb['file']}` ({rb['date']}; разбор "
                  f"`{rb['review']}`; правило отбора: одиночная связь полигонов с зазором не больше {rb['rule']['gap_km']:g} км "
                  f"от затравок {', '.join(i for s in rb['rule']['seeds'].values() for i in s)}; состав сверен с правилом на "
                  "текущих полигонах). Признак получают поля списка и их подъядра."]
    lines += ["", f"Уровень уверенности после флагов: {dict(Counter(p['confidence'] for p in fields))}", "",
              "## Поля с флагами (крупнейшие)", "", "| поле | имя | тип | основание | ячеек | флаги | рельеф кольца | вода+море | снег | аэрозоль макс. | доля мес. с аэрозолем | положение | уверенность |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    def f2(v, d=0):
        return "-" if v is None else f"{v:.{d}f}"
    for p in sorted([p for p in fields if p["artefact_flags"]], key=lambda p: -p["cells"])[:30]:
        lines.append(f"| {p['id']} | {p.get('object_name')} | {p.get('source_type_ru')} | {p.get('attribution_basis')} | {p['cells']} | {', '.join(p['artefact_flags'])} | {f2(p.get('terrain_std_ring_m'))} | {f2(p.get('water_ice_share'),2)} | {f2(p.get('snow_active_share'))} | {f2(p.get('aai_active_max'),2)} | {f2(p.get('aai_active_share'),2)} | {p.get('position')} | {p['confidence']} |")
    # что изменилось относительно входного файла: уверенность и флаги полей, с причиной
    changed = [p for p in fields if (p["confidence"], sorted(p["artefact_flags"])) !=
               (before[p["id"]]["confidence"], sorted(before[p["id"]]["artefact_flags"]))]
    lines += ["", "## Изменения относительно входного файла (поля: уверенность или флаги)", ""]
    if changed:
        lines += ["| поле | имя | основание | ячеек | положение | флаги было | флаги стало | уверенность | причина |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for p in sorted(changed, key=lambda p: p["id"]):
            b = before[p["id"]]
            conf = p["confidence"] if b["confidence"] == p["confidence"] else f"{b['confidence']} -> **{p['confidence']}**"
            lines.append(f"| {p['id']} | {p.get('object_name')} | {p.get('attribution_basis')} | {p['cells']} | {p.get('position')} | "
                         f"{', '.join(b['artefact_flags']) or '-'} | {', '.join(p['artefact_flags']) or '-'} | {conf} | "
                         f"{'; '.join(change_reasons(b, p)) or '-'} |")
        moved = Counter((before[p["id"]]["confidence"], p["confidence"]) for p in changed if before[p["id"]]["confidence"] != p["confidence"])
        lines += ["", "Смена уверенности: " + (", ".join(f"{a} -> {b}: {n}" for (a, b), n in sorted(moved.items())) or "нет") + "."]
    else:
        lines.append("Уверенность и флаги у всех полей прежние.")
    out = v3lib.report_dir() / f"artefact_flags_{args.gas}_{period}.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("флаги:", dict(cnt), "| уверенность:", dict(Counter(p["confidence"] for p in fields)),
          "| изменилось полей:", len(changed), "->", out.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
