"""Обогащение кандидатов в эпизоды (change no2-so2-episodes, задачи 3.1 и 3.2).

Вход — уже отобранные строки «источник × пролёт» (таблица `episodes_export.py` или проба
`episodes_probe.py`): газ, источник, время пролёта, масштаб `s` и сдвиг `c` этого пролёта.
Для каждой строки аномалия пролёта строится заново внутри окна источника (полигон поля
каталога + буфер 25 км, как в пробе) и описывается как объект:

    d = v_пролёта − v_месяца                 (µmol/м², design.md §1)
    a = (d − c) / s                          (s и c берутся из строки — тот же пролёт)

Считается (design.md §§2–4):

1. Группа — крупнейшая связная (8-связность) область пикселей продукта с `a ≥ T` внутри окна:
   число пикселей, центроид, сумма `d` (µmol/м² × пиксель и моли через `ee.Image.pixelArea`),
   максимум `a`, площадь.
2. Вытянутость — ковариационный эллипс координат пикселей группы в метрах (EPSG:6931):
   отношение осей и азимут большой оси (° от севера по часовой). Считается локально.
3. Ветер — ERA5-Land на ближайший час к пролёту в центроиде группы: направление «откуда»
   (метеорологическая конвенция), скорость и угол между осью группы и направлением «куда дует».
4. Флаги (ничего не удаляется): `aerosol` (индекс поглощающего аэрозоля той же гранулы ≥ 1,0),
   `fire` (очаг FIRMS в 50 км за день пролёта и накануне), `low_coverage` (валидных пикселей
   в окне меньше половины), `edge` (группа касается границы валидных данных пролёта). Край
   разложен на две причины: `edge_swath` — соседняя область вне следа гранулы, `gap` — маска
   внутри следа (облака, qa, снег после ворот, месяц без уровня); `edge` = `edge_swath or gap`.
5. Градуированный признак пожара при неизменном флаге `fire`: `fire_dist_km` до ближайшего
   очага FIRMS в 100 км, `fire_n_10km` / `fire_n_25km`, `fire_upwind_n25` (очаги в 25 км с
   наветренной стороны) и флаг-кандидат `fire_near`. Кандидат вычисляется, но ничего не
   отбирает: рабочий флаг пожара остаётся прежним (решение архитектора).

Выход: docs/v3/episodes/enriched_{gas}_{tag}.json — исходные поля строки плюс вычисленные;
единицы в именах полей и в `FIELD_UNITS`. Экспортов нет: на пролёт несколько мелких getInfo.

Использование:
    python src/py/v3/episodes_enrich.py --gas NO2 --rows docs/v3/episodes/top_NO2_2021-07.json
    python src/py/v3/episodes_enrich.py --gas NO2 --rows rows.csv --t 4 --out out.json
"""

from __future__ import annotations

import argparse
import calendar
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely.geometry import mapping, shape
from shapely.ops import transform as shp_transform

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
OUT = v3lib.episodes_dir()  # папка эпизодов читаемой версии слоёв

WINDOW_KM = 25.0            # буфер поля каталога, как в episodes_probe
T_DEFAULT = 4.0             # порог аномалии для группы; калибруется задачей 2.2
AAI_FLAG = 1.0              # флаг aerosol: индекс поглощающего аэрозоля в группе (design.md §3)
FIRE_RADIUS_KM = 50.0
FIRE_DAYS_BEFORE = 1        # день пролёта и накануне
COVERAGE_MIN_SHARE = 0.5    # флаг low_coverage
ERA5L = "ECMWF/ERA5_LAND/HOURLY"
ERA5L_SCALE_M = 11132       # сетка ERA5-Land 0,1°
FIRMS = "FIRMS"
FIRMS_SCALE_M = 1000
# градуированный признак пожара (флаг `fire` не меняется): радиус поиска ближайшего очага,
# два кольца счёта и полуширина сектора «с наветренной стороны» вокруг wind_from_deg
FIRE_GRADED_RADIUS_KM = 100.0
FIRE_NEAR_KM = 10.0
FIRE_MID_KM = 25.0
FIRE_UPWIND_HALF_DEG = 60.0
EARTH_R_KM = 6371.0088      # средний радиус, гаверсинус на сфере
# след гранулы берётся по маске вспомогательной полосы: `system:footprint` у L3-продукта S5P
# равен всему миру, а полосы геометрии наблюдения (в отличие от концентрации) не режутся qa —
# проверено на трёх гранулах: валидных пикселей `a` вне этой маски нет
SWATH_BAND = "solar_zenith_angle"
MAX_PIXELS = int(1e8)
ENRICH_VERSION = "episodes-enrich-2026-09-26"  # unmask без обрезки по следу гранулы (флаг gap)

FIELD_UNITS = {
    "n_px": "пикселей продукта 0,01° в группе",
    "n_groups": "связных групп с a ≥ T в окне",
    "group_lon_deg": "долгота центроида группы, ° в.д.",
    "group_lat_deg": "широта центроида группы, ° с.ш.",
    "group_area_km2": "площадь группы, км²",
    "d_sum_umol_m2_px": "сумма d по группе, µmol/м² × пиксель",
    "d_sum_mol": "та же сумма через площадь пикселя, моль",
    "a_max_group": "максимум a в группе, безразмерный",
    "elong_ratio": "отношение большой оси эллипса к малой, безразмерное",
    "axis_deg": "азимут большой оси, ° от севера по часовой (ось 180°-симметрична)",
    "ellipse_sigma_major_km": "σ вдоль большой оси, км",
    "ellipse_sigma_minor_km": "σ вдоль малой оси, км",
    "wind_u_ms": "восточная составляющая ветра 10 м, м/с",
    "wind_v_ms": "северная составляющая ветра 10 м, м/с",
    "wind_speed_ms": "скорость ветра 10 м, м/с",
    "wind_from_deg": "направление «откуда» (метеорологическое), ° от севера по часовой",
    "wind_to_deg": "направление «куда дует», ° от севера по часовой",
    "wind_time_utc": "час ERA5-Land, взятый для пролёта, UTC",
    "angle_axis_wind_deg": "угол между осью группы и направлением «куда дует», 0–90°",
    "aai_max": "максимум absorbing_aerosol_index гранулы по группе, безразмерный",
    "edge_swath": "группа соседствует с областью вне следа гранулы пролёта",
    "gap": "группа соседствует с замаскированным пикселем внутри следа (облака, qa, снег, "
           "месяц без наблюдённого уровня v_m)",
    "edge": "edge_swath или gap — прежний флаг края, оставлен для совместимости",
    "fire_n_px": "пикселей FIRMS в радиусе 50 км за два дня",
    "fire_t21_max_k": "максимум T21 FIRMS, К",
    "fire_dist_km": "расстояние от центроида группы до ближайшего очага FIRMS в 100 км, км",
    "fire_n_10km": "пикселей FIRMS в 10 км от центроида за два дня",
    "fire_n_25km": "пикселей FIRMS в 25 км от центроида за два дня",
    "fire_upwind_n25": "из них с наветренной стороны: азимут на очаг в ±60° от wind_from_deg",
    "fire_near": "флаг-кандидат: очаг ближе 10 км или наветренный очаг в 25 км (не применяется)",
    "n_valid_px": "валидных пикселей аномалии в окне",
    "n_window_px": "всего пикселей продукта в окне",
    "coverage_share": "доля валидных пикселей окна, 0–1",
}


# --- окно источника ---------------------------------------------------------

_WINDOWS: dict[str, dict[str, ee.Geometry]] = {}
_WINDOWS_HASH: dict[str, str] = {}  # подпись окон каталога газа (v3lib.windows_hash)


def _load_windows(gas: str) -> dict[str, ee.Geometry]:
    """Окна всех полей каталога газа: полигон поля + WINDOW_KM (буфер в EPSG:6931)."""
    if gas in _WINDOWS:
        return _WINDOWS[gas]
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    inv = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True).transform
    out: dict[str, ee.Geometry] = {}
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        ring = shp_transform(inv, shp_transform(fwd, shape(f["geometry"])).buffer(WINDOW_KM * 1000))
        geom = ee.Geometry(mapping(ring))
        out[p["id"]] = geom
        if p.get("object_name"):  # строки таблицы могут ссылаться и по имени
            out.setdefault(p["object_name"], geom)
    _WINDOWS[gas] = out
    _WINDOWS_HASH[gas] = v3lib.windows_hash(src, WINDOW_KM)
    return out


def row_provenance(row: dict, gas: str) -> dict:
    """Версия слоёв и подпись окон строки берутся из входа и сверяются с тем, по чему считается
    обогащение (ревью Астры 2026-09-27, Н7, Р5).

    s и c строки посчитаны по слоям и окнам таблицы кандидатов, а аномалию обогащение строит по
    читаемым слоям и окнам текущего каталога; строка других слоёв или окон дала бы смешанную запись.
    Для слоёв не 3.3.0 версия и подпись окон в строке обязательны (подпись приходит из проверенной
    таблицы: сборка передаёт её с каждой строкой, ревью 2026-09-30, A-P0-4); строки без них (пробы)
    принимаются только у 3.3.0.
    """
    _load_windows(gas)
    want = _WINDOWS_HASH[gas]
    ver = row.get("algorithm_version") or None
    wh = row.get("windows_hash") or None
    if ver is None and v3lib.ALGORITHM_VERSION != "3.3.0":
        raise ValueError("у строки нет algorithm_version: для слоёв новее 3.3.0 версия берётся из таблицы")
    if wh is None and v3lib.ALGORITHM_VERSION != "3.3.0":
        raise ValueError("у строки нет windows_hash: для слоёв новее 3.3.0 подпись окон берётся из таблицы")
    if ver is not None and ver != v3lib.ALGORITHM_VERSION:
        raise ValueError(f"строка по слоям {ver}, читаются слои {v3lib.ALGORITHM_VERSION}")
    if wh is not None and wh != want:
        raise ValueError(f"строка для окон {wh[:8]}, текущий каталог {want[:8]}")
    return {"algorithm_version": ver or v3lib.ALGORITHM_VERSION, "windows_hash": want}


def source_window(gas: str, source_id: str, source_name: str | None = None) -> ee.Geometry:
    w = _load_windows(gas)
    for key in (source_id, source_name):
        if key and key in w:
            return w[key]
    raise KeyError(f"источник {source_id!r}/{source_name!r} не найден среди полей {gas}")


# --- время и гранула --------------------------------------------------------

_TIME_FORMATS = ("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%dT%H:%M")


def parse_time_ms(row: dict) -> int:
    """Время пролёта в мс UTC: поле `t` (мс) или строка `time` (проба пишет с точностью до минуты)."""
    t = row.get("t")
    if t not in (None, ""):
        return int(float(t))
    s = str(row.get("time") or row.get("time_utc") or "").strip().rstrip("Z")
    for fmt in _TIME_FORMATS:
        try:
            return calendar.timegm(time.strptime(s, fmt)) * 1000
        except ValueError:
            continue
    raise ValueError(f"не разобрано время строки: t={row.get('t')!r} time={row.get('time')!r}")


def find_orbit(gas: str, t_ms: int, orbit: str | None) -> tuple[int, str]:
    """Гранула L3-продукта: по `system:index`, иначе по времени ±1 мин. Возвращает (t гранулы, id).

    Строка пробы хранит время с точностью до минуты, поэтому истинное t лежит в [t, t+60 с) —
    окно ±1 мин его покрывает. Один getInfo на оба варианта поиска.
    """
    cid = v3lib.GAS[gas]["collection"]
    tm = time.gmtime(t_ms / 1000)
    d0, d1 = v3lib.month_range(tm.tm_year, tm.tm_mon)
    raw = ee.ImageCollection(cid)
    by_time = raw.filterDate(t_ms - 60_000, t_ms + 60_000)
    by_idx = (raw.filterDate(d0, d1).filter(ee.Filter.eq("system:index", orbit)) if orbit
              else raw.filterDate(0, 1))
    info = ee.Dictionary({
        "idx_t": by_idx.aggregate_array("system:time_start"),
        "time_t": by_time.aggregate_array("system:time_start"),
        "time_id": by_time.aggregate_array("system:index"),
    }).getInfo()
    if orbit and info["idx_t"]:
        return int(info["idx_t"][0]), orbit
    if orbit:  # id из таблицы не нашёлся в коллекции — не молча, иначе шов таблица↔продукт слепой
        print(f"    orbit {orbit!r} не найден в {cid} за месяц, гранула ищется по времени", flush=True)
    if not info["time_t"]:
        raise LookupError(f"гранула {gas} на {t_ms} (±1 мин) не найдена, orbit={orbit!r}")
    k = int(np.argmin([abs(x - t_ms) for x in info["time_t"]]))  # при нескольких — ближайшая
    return int(info["time_t"][k]), info["time_id"][k]


# --- аномалия пролёта -------------------------------------------------------

def _grid(img: ee.Image) -> ee.Image:
    """Сетка L3-продукта 0,01°: связность и соседство считаются только на явной сетке."""
    return img.reproject(crs="EPSG:4326", scale=v3lib.PRODUCT_SCALE_M)


def anomaly(gas: str, t_orbit_ms: int, s: float, c: float) -> tuple[ee.Image, ee.Image, ee.Image]:
    """(a, d, гранула) для одного пролёта: d = v_пролёта − v_месяца, a = (d − c)/s."""
    tm = time.gmtime(t_orbit_ms / 1000)
    comp = v3lib.monthly_composite(gas, tm.tm_year, tm.tm_mon)
    v_m = comp.select("v").updateMask(comp.select("observed"))
    gated = (v3lib.gated_collection(gas, tm.tm_year, tm.tm_mon)
             .filterDate(t_orbit_ms, t_orbit_ms + 1).first())
    d = _grid(ee.Image(gated).select("v").subtract(v_m).rename("d"))
    a = d.subtract(c).divide(s).rename("a")
    return a, d, ee.Image(gated)


def group_stats(gas: str, a: ee.Image, d: ee.Image, t_orbit_ms: int, window: ee.Geometry,
                t_thresh: float) -> tuple[dict, ee.Geometry | None, int]:
    """Крупнейшая связная группа `a ≥ T` в окне и её атрибуты; 8-связность на сетке продукта."""
    over = a.gte(t_thresh)
    # индекс аэрозоля берётся из той же гранулы продукта; v3lib.gated_collection с 2026-09-17
    # отдаёт ту же полосу как `aai` — величина одна и та же, расходиться они не должны
    cid = v3lib.GAS[gas]["collection"]
    granule = ee.Image(ee.ImageCollection(cid).filterDate(t_orbit_ms, t_orbit_ms + 1).first())
    aai = _grid(granule.select("absorbing_aerosol_index"))
    # маска валидных данных пролёта; unmask(0) здесь — над булевой маской, не над концентрацией
    # (запрет CLAUDE.md §3.2 касается XCH4), край = соседство с невалидным пикселем. Причины
    # края разделены: вне следа гранулы (`edge_swath`) и маска внутри следа (`gap`). Их
    # объединение равно прежнему `edge`: focal_max(A или B) = focal_max(A) или focal_max(B).
    outside = _grid(granule.select(SWATH_BAND).mask().eq(0))
    # sameFootprint=False: при «полярном» следе гранулы (WP8) unmask по умолчанию обрезал маску
    # целиком, и флаг gap получался пустым у всех записей таких пролётов
    invalid = _grid(a.mask().unmask(0, False).eq(0))
    focal = {"radius": 1, "units": "pixels", "kernelType": "square"}
    near_outside = outside.focal_max(**focal)
    near_gap = _grid(invalid.And(outside.Not())).focal_max(**focal)
    px_area = _grid(ee.Image.pixelArea())

    groups = (over.selfMask().toInt().rename("g")
              .reduceToVectors(geometry=window, crs="EPSG:4326", scale=v3lib.PRODUCT_SCALE_M,
                               geometryType="polygon", eightConnected=True, labelProperty="g",
                               maxPixels=MAX_PIXELS))
    # порядок полос = порядок редьюсеров (sharedInputs=False), как в пробе; все без весов
    stack = (a.updateMask(over).rename("a_cnt")
             .addBands(a.updateMask(over).rename("a_val"))
             .addBands(d.updateMask(over).rename("d_um"))
             .addBands(d.multiply(px_area).multiply(1e-6).updateMask(over).rename("d_mol"))
             .addBands(px_area.updateMask(over).rename("area"))
             .addBands(aai.updateMask(over).rename("aai"))
             .addBands(near_outside.updateMask(over).rename("edge_swath"))
             .addBands(near_gap.updateMask(over).rename("gap")))
    red = (ee.Reducer.count().unweighted().setOutputs(["n_px"])
           .combine(ee.Reducer.max().unweighted().setOutputs(["a_max_group"]), sharedInputs=False)
           .combine(ee.Reducer.sum().unweighted().setOutputs(["d_sum_umol_m2_px"]), sharedInputs=False)
           .combine(ee.Reducer.sum().unweighted().setOutputs(["d_sum_mol"]), sharedInputs=False)
           .combine(ee.Reducer.sum().unweighted().setOutputs(["area_m2"]), sharedInputs=False)
           .combine(ee.Reducer.max().unweighted().setOutputs(["aai_max"]), sharedInputs=False)
           .combine(ee.Reducer.max().unweighted().setOutputs(["edge_swath_max"]), sharedInputs=False)
           .combine(ee.Reducer.max().unweighted().setOutputs(["gap_max"]), sharedInputs=False))
    stats = stack.reduceRegions(groups, red, v3lib.PRODUCT_SCALE_M, crs="EPSG:4326", tileScale=4)
    # число групп навешивается на саму запись: внутри ee.Dictionary коллекция приходит без features
    top_fc = stats.limit(1, "n_px", False).map(lambda f: f.set("n_groups", stats.size()))
    feats = top_fc.getInfo()["features"]
    if not feats:
        return {}, None, 0
    top = feats[0]
    props = dict(top["properties"])
    return props, ee.Geometry(top["geometry"]), int(props.pop("n_groups", 0))


def group_pixels(a: ee.Image, geom: ee.Geometry, t_thresh: float) -> tuple[list[float], list[float]]:
    """Долготы и широты центров пикселей группы (для локального эллипса)."""
    coords = (ee.Image.pixelLonLat().updateMask(a.gte(t_thresh))
              .reduceRegion(ee.Reducer.toList(2), geom, v3lib.PRODUCT_SCALE_M, crs="EPSG:4326",
                            maxPixels=MAX_PIXELS, tileScale=4).getInfo())
    pairs = coords.get("list") or []
    return [p[0] for p in pairs], [p[1] for p in pairs]


def window_coverage(a: ee.Image, window: ee.Geometry) -> dict:
    """Валидные и всего пиксели окна на сетке продукта (флаг low_coverage)."""
    ones = _grid(ee.Image.constant(1)).rename("ones")
    red = (ee.Reducer.sum().unweighted().setOutputs(["n_valid_px"])
           .combine(ee.Reducer.count().unweighted().setOutputs(["n_window_px"]), sharedInputs=False))
    got = (a.mask().rename("valid").addBands(ones)
           .reduceRegion(red, window, v3lib.PRODUCT_SCALE_M, crs="EPSG:4326",
                         maxPixels=MAX_PIXELS, tileScale=4).getInfo())
    return got


# --- локальная геометрия группы ---------------------------------------------

def ellipse(lons: list[float], lats: list[float]) -> dict:
    """Ковариационный эллипс пикселей группы в метрах EPSG:6931.

    Азимут большой оси приводится к истинному северу через численно взятые направления
    севера и востока в точке центроида (в EPSG:6931 сетка повёрнута относительно меридиана).
    Ковариация берётся по центрам пикселей, к ней добавляется собственная дисперсия пикселя
    (равномерное распределение точки внутри пикселя): без неё группа из одного ряда давала
    σ_min = 0 и бесконечное отношение осей. Пиксель сетки продукта 0,01° в метрах вытянут —
    PRODUCT_SCALE_M по меридиану и PRODUCT_SCALE_M·cos φ по параллели, — поэтому добавка
    анизотропна: diag((PRODUCT_SCALE_M·cos φ)²/12, PRODUCT_SCALE_M²/12) в осях «восток, север»
    поворачивается в оси проекции матрицей из тех же единичных векторов, по которым считается
    азимут. Добавка мала против размера группы, но оси слегка поворачивает — `axis_deg` теперь
    от неё зависит (на кандидатах T = 4 сдвиг ниже 0,1°).
    """
    if len(lons) < 3:
        return {"elong_ratio": None, "axis_deg": None,
                "ellipse_sigma_major_km": None, "ellipse_sigma_minor_km": None}
    tr = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True)
    x, y = tr.transform(np.asarray(lons, dtype=float), np.asarray(lats, dtype=float))
    lon0, lat0 = float(np.mean(lons)), float(np.mean(lats))
    x0, y0 = tr.transform(lon0, lat0)
    xn, yn = tr.transform(lon0, lat0 + 0.01)
    xe, ye = tr.transform(lon0 + 0.01 / max(math.cos(math.radians(lat0)), 1e-6), lat0)
    north = np.array([xn - x0, yn - y0]); north /= np.linalg.norm(north)
    east = np.array([xe - x0, ye - y0]); east /= np.linalg.norm(east)
    rot = np.column_stack([east, north])  # столбцы — оси пикселя в координатах проекции
    px_var = np.diag([(v3lib.PRODUCT_SCALE_M * math.cos(math.radians(lat0))) ** 2 / 12.0,
                      v3lib.PRODUCT_SCALE_M ** 2 / 12.0])
    cov = np.cov(np.vstack([x, y])) + rot @ px_var @ rot.T
    lam, vec = np.linalg.eigh(cov)
    major = vec[:, 1]
    az = math.degrees(math.atan2(float(major @ east), float(major @ north))) % 180.0
    s_maj, s_min = math.sqrt(max(lam[1], 0.0)), math.sqrt(max(lam[0], 0.0))
    # с добавкой пикселя σ_min ≥ PRODUCT_SCALE_M·cos φ/√12 (≈ 180 м на 56° с.ш.), сторож страховкой
    return {"elong_ratio": None if s_min < 1.0 else round(s_maj / s_min, 2),
            "axis_deg": round(az, 1),
            "ellipse_sigma_major_km": round(s_maj / 1000, 2),
            "ellipse_sigma_minor_km": round(s_min / 1000, 2)}


def axis_wind_angle(axis_deg: float | None, wind_to_deg: float | None) -> float | None:
    """Угол между осью группы (180°-симметрична) и направлением «куда дует», 0–90°."""
    if axis_deg is None or wind_to_deg is None:
        return None
    diff = abs(axis_deg - wind_to_deg) % 180.0
    return round(min(diff, 180.0 - diff), 1)


# --- ветер и пожары ---------------------------------------------------------

def wind_at(lon: float, lat: float, t_ms: int) -> dict:
    """Ветер ERA5-Land 10 м в точке на ближайший к пролёту час; направление «откуда»."""
    hour = int(round(t_ms / 3_600_000.0) * 3_600_000)
    im = ee.ImageCollection(ERA5L).filterDate(hour, hour + 3_600_000).first()
    got = (ee.Image(im).select(["u_component_of_wind_10m", "v_component_of_wind_10m"])
           .reduceRegion(ee.Reducer.first(), ee.Geometry.Point([lon, lat]), ERA5L_SCALE_M).getInfo())
    u, v = got.get("u_component_of_wind_10m"), got.get("v_component_of_wind_10m")
    out = {"wind_time_utc": time.strftime("%Y-%m-%d %H:%M", time.gmtime(hour / 1000)),
           "wind_u_ms": None, "wind_v_ms": None, "wind_speed_ms": None,
           "wind_from_deg": None, "wind_to_deg": None}
    if u is None or v is None:  # ERA5-Land пуст над крупной водой
        return out
    frm = (270.0 - math.degrees(math.atan2(v, u))) % 360.0
    out.update({"wind_u_ms": round(u, 2), "wind_v_ms": round(v, 2),
                "wind_speed_ms": round(math.hypot(u, v), 2),
                "wind_from_deg": round(frm, 1), "wind_to_deg": round((frm + 180.0) % 360.0, 1)})
    return out


def _fire_image(t_ms: int) -> ee.Image:
    """Очаги FIRMS за день пролёта и предыдущий день; пустой день коллекции — изображение без данных."""
    day = ee.Date(t_ms).update(hour=0, minute=0, second=0)
    coll = ee.ImageCollection(FIRMS).filterDate(day.advance(-FIRE_DAYS_BEFORE, "day"),
                                                day.advance(1, "day")).select("T21")
    empty = ee.Image.constant(0).rename("T21").selfMask()  # пустой день коллекции — 0 очагов
    return ee.Image(ee.Algorithms.If(coll.size().gt(0), coll.max(), empty)).rename("T21")


def fire_near(lon: float, lat: float, t_ms: int) -> dict:
    """Очаги FIRMS в радиусе FIRE_RADIUS_KM за день пролёта и предыдущий день."""
    buf = ee.Geometry.Point([lon, lat]).buffer(FIRE_RADIUS_KM * 1000, 1000)
    img = _fire_image(t_ms)
    red = ee.Reducer.count().unweighted().combine(ee.Reducer.max().unweighted(), sharedInputs=True)
    got = img.reduceRegion(red, buf, FIRMS_SCALE_M, maxPixels=MAX_PIXELS, tileScale=4).getInfo()
    n = int(got.get("T21_count") or 0)
    return {"fire": n > 0, "fire_n_px": n, "fire_t21_max_k": got.get("T21_max")}


def fire_graded(lon: float, lat: float, t_ms: int, wind_from_deg: float | None = None) -> dict:
    """Расстояние до очагов FIRMS и их наветренность — один вызов GEE, флаг `fire` не меняется.

    Те же два дня, что и у флага: расстояние до ближайшего очага в FIRE_GRADED_RADIUS_KM
    (None, если очагов нет), число очагов в FIRE_NEAR_KM и FIRE_MID_KM и число очагов в
    FIRE_MID_KM с наветренной стороны — азимут на очаг в пределах ±FIRE_UPWIND_HALF_DEG от
    направления «откуда» дует ветер. Без ветра наветренность не определена (None).

    Расстояние и азимут считаются гаверсинусом от точки на сетке очагов; поля `fire_near`
    (ближе FIRE_NEAR_KM или наветренный очаг в FIRE_MID_KM) — флаг-кандидат для решения
    архитектора, отбор по нему не ведётся.
    """
    img = _fire_image(t_ms)
    buf = ee.Geometry.Point([lon, lat]).buffer(FIRE_GRADED_RADIUS_KM * 1000, 1000)
    # координаты берутся на сетке очагов, иначе pixelLonLat остаётся в своей проекции 1°
    ll = ee.Image.pixelLonLat().reproject(ee.ImageCollection(FIRMS).first().projection())
    lon_r = ll.select("longitude").multiply(math.pi / 180.0)
    lat_r = ll.select("latitude").multiply(math.pi / 180.0)
    lon0, lat0 = math.radians(lon), math.radians(lat)
    dlon = lon_r.subtract(lon0)
    hav = (lat_r.subtract(lat0).divide(2).sin().pow(2)
           .add(lat_r.cos().multiply(math.cos(lat0)).multiply(dlon.divide(2).sin().pow(2))))
    dist = hav.sqrt().asin().multiply(2 * EARTH_R_KM)
    # начальный азимут из точки на очаг; ee.Image.atan2(b) — это atan2(b, a), проверено на константах
    y_b = dlon.sin().multiply(lat_r.cos())
    x_b = (lat_r.sin().multiply(math.cos(lat0))
           .subtract(lat_r.cos().multiply(math.sin(lat0)).multiply(dlon.cos())))
    az = x_b.atan2(y_b).multiply(180.0 / math.pi).add(360.0).mod(360.0)

    base = dist.updateMask(img.mask()).updateMask(dist.lte(FIRE_GRADED_RADIUS_KM))
    in_mid = base.lte(FIRE_MID_KM)
    if wind_from_deg is None:
        upwind = in_mid.multiply(0)  # ветра нет — сектор не определён, поле вернётся как None
    else:
        off = az.subtract(wind_from_deg).add(540.0).mod(360.0).subtract(180.0).abs()
        upwind = in_mid.And(off.lte(FIRE_UPWIND_HALF_DEG))
    stack = (base.rename("dist").addBands(base.lte(FIRE_NEAR_KM).rename("n10"))
             .addBands(in_mid.rename("n25")).addBands(upwind.rename("up25")))
    red = (ee.Reducer.min().unweighted().setOutputs(["dist_km"])
           .combine(ee.Reducer.sum().unweighted().setOutputs(["n_10km"]), sharedInputs=False)
           .combine(ee.Reducer.sum().unweighted().setOutputs(["n_25km"]), sharedInputs=False)
           .combine(ee.Reducer.sum().unweighted().setOutputs(["upwind_n25"]), sharedInputs=False))
    got = stack.reduceRegion(red, buf, FIRMS_SCALE_M, maxPixels=MAX_PIXELS, tileScale=4).getInfo()
    d_min = got.get("dist_km")
    up = None if wind_from_deg is None else int(got.get("upwind_n25") or 0)
    return {"fire_dist_km": None if d_min is None else round(d_min, 2),
            "fire_n_10km": int(got.get("n_10km") or 0),
            "fire_n_25km": int(got.get("n_25km") or 0),
            "fire_upwind_n25": up,
            "fire_near": bool((d_min is not None and d_min <= FIRE_NEAR_KM) or (up or 0) > 0)}


# --- одна строка ------------------------------------------------------------

_EMPTY_GROUP = {k: None for k in (
    "n_px", "group_lon_deg", "group_lat_deg", "group_area_km2", "d_sum_umol_m2_px", "d_sum_mol",
    "a_max_group", "aai_max", "aerosol", "edge", "edge_swath", "gap", "elong_ratio", "axis_deg",
    "ellipse_sigma_major_km", "ellipse_sigma_minor_km", "wind_time_utc", "wind_u_ms", "wind_v_ms",
    "wind_speed_ms", "wind_from_deg", "wind_to_deg", "angle_axis_wind_deg",
    "fire", "fire_n_px", "fire_t21_max_k", "fire_dist_km", "fire_n_10km", "fire_n_25km",
    "fire_upwind_n25", "fire_near")}


def enrich_row(row: dict, t_thresh: float = T_DEFAULT) -> dict:
    """Обогащает одну строку-кандидата «источник × пролёт».

    Вход (поля строки): gas, source_id (или id), source_name (или name), t (мс UTC) либо
    time (строка UTC), orbit (system:index гранулы, необязателен), s и c — масштаб и сдвиг
    аномалии этого пролёта (обязательны: пересчёт их здесь дал бы иную величину, чем в таблице).

    Выход: исходные поля плюс группа, эллипс, ветер и флаги; единицы — в `FIELD_UNITS`.
    """
    gas = row.get("gas") or row.get("Gas")
    sid = str(row.get("source_id") or row.get("id") or "")
    sname = row.get("source_name") or row.get("name")
    if row.get("s") in (None, "") or row.get("c") in (None, ""):
        raise ValueError(f"строка {sid}: нет s/c пролёта — они берутся из таблицы кандидатов")
    s, c = float(row["s"]), float(row["c"])
    t_ms = parse_time_ms(row)
    orbit = row.get("orbit") or None
    prov = row_provenance(row, gas)

    t_orbit, orbit_id = find_orbit(gas, t_ms, orbit)
    window = source_window(gas, sid, sname)
    a, d, _ = anomaly(gas, t_orbit, s, c)

    out = dict(row)
    out.update({"gas": gas, "source_id": sid, "source_name": sname, "orbit": orbit_id,
                "t_ms": t_orbit, "time_utc": time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime(t_orbit / 1000)),
                "t_thresh": t_thresh, "window_km": WINDOW_KM, "s": s, "c": c,
                "algorithm_version": prov["algorithm_version"], "windows_hash": prov["windows_hash"],
                "enrich_version": ENRICH_VERSION})

    cov = window_coverage(a, window)
    n_valid, n_win = cov.get("n_valid_px"), cov.get("n_window_px")
    share = None if not n_win else (n_valid or 0) / n_win
    out.update({"n_valid_px": n_valid, "n_window_px": n_win,
                "coverage_share": None if share is None else round(share, 3),
                "low_coverage": None if share is None else bool(share < COVERAGE_MIN_SHARE)})

    props, geom, n_groups = group_stats(gas, a, d, t_orbit, window, t_thresh)
    out["n_groups"] = n_groups
    out.update(_EMPTY_GROUP)  # набор полей записи одинаков и когда группы нет
    if not props or not props.get("n_px"):
        out["n_px"] = 0
        return out

    lons, lats = group_pixels(a, geom, t_thresh)
    lon0 = float(np.mean(lons)) if lons else None
    lat0 = float(np.mean(lats)) if lats else None
    aai_max = props.get("aai_max")
    sw_max, gap_max = props.get("edge_swath_max"), props.get("gap_max")
    out.update({"n_px": int(props["n_px"]),
                "group_lon_deg": None if lon0 is None else round(lon0, 4),
                "group_lat_deg": None if lat0 is None else round(lat0, 4),
                "group_area_km2": None if props.get("area_m2") is None else round(props["area_m2"] / 1e6, 1),
                "d_sum_umol_m2_px": props.get("d_sum_umol_m2_px"),
                "d_sum_mol": props.get("d_sum_mol"),
                "a_max_group": props.get("a_max_group"),
                "aai_max": aai_max,
                "aerosol": None if aai_max is None else bool(aai_max >= AAI_FLAG),
                "edge_swath": None if sw_max is None else bool(sw_max >= 0.5),
                "gap": None if gap_max is None else bool(gap_max >= 0.5),
                "edge": None if (sw_max is None and gap_max is None) else
                        bool((sw_max or 0) >= 0.5 or (gap_max or 0) >= 0.5)})
    out.update(ellipse(lons, lats))
    if lon0 is not None:
        out.update(wind_at(lon0, lat0, t_orbit))
        out.update(fire_near(lon0, lat0, t_orbit))
        out.update(fire_graded(lon0, lat0, t_orbit, out.get("wind_from_deg")))
    out["angle_axis_wind_deg"] = axis_wind_angle(out.get("axis_deg"), out.get("wind_to_deg"))
    return out


# --- CLI --------------------------------------------------------------------

_NUM_FIELDS = ("s", "c", "t", "a_max", "n_over", "d_sum", "d_over_sum", "n_valid", "d_mean", "n_clean")


def read_rows(path: Path) -> list[dict]:
    """Строки-кандидаты из JSON (список или {"rows": [...]}) либо из CSV."""
    if path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as fh:
            rows = [dict(r) for r in csv.DictReader(fh)]
        for r in rows:
            for k in _NUM_FIELDS:
                if r.get(k) not in (None, ""):
                    r[k] = float(r[k])
        return rows
    data = json.loads(path.read_text(encoding="utf-8"))
    return data["rows"] if isinstance(data, dict) else data


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--rows", required=True, help="CSV или JSON со строками-кандидатами")
    ap.add_argument("--t", type=float, default=T_DEFAULT, help="порог аномалии для группы")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    rows = [r for r in read_rows(Path(args.rows)) if (r.get("gas") or args.gas) == args.gas]
    # версия слоёв и подпись окон строк берутся из манифеста скачанной таблицы, а не из переключателя
    # (проверка Астры 2026-09-30, п. 7); без манифеста строки новых версий отвергнет row_provenance
    side = v3lib.manifest_path(Path(args.rows))
    if side.exists():
        man = json.loads(side.read_text(encoding="utf-8"))
        for r in rows:
            for k in ("algorithm_version", "windows_hash"):
                if not r.get(k) and man.get(k):
                    r[k] = man[k]
    tag = Path(args.rows).stem
    for prefix in ("rows_", "probe_", "top_", f"{args.gas}_"):
        if tag.startswith(prefix):
            tag = tag[len(prefix):]
    out_path = Path(args.out) if args.out else OUT / f"enriched_{args.gas}_{tag}.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    done, failed = [], []
    for i, r in enumerate(rows, 1):
        r.setdefault("gas", args.gas)
        t0 = time.time()
        try:
            rec = enrich_row(r, args.t)
        except Exception as e:  # строка без гранулы или без s/c не должна ронять пакет
            print(f"  [{i}/{len(rows)}] {r.get('name') or r.get('source_name')} {r.get('time')}: "
                  f"ошибка {str(e)[:160]}", flush=True)
            failed.append({"row": r, "error": str(e)[:400]})
            continue
        done.append(rec)
        print(f"  [{i}/{len(rows)}] {rec.get('source_name')} {rec['time_utc']}: "
              f"пикселей {rec.get('n_px')}, a_max {rec.get('a_max_group')}, {time.time() - t0:.0f} с",
              flush=True)

    out_path.write_text(json.dumps(
        {"config": {"gas": args.gas, "t": args.t, "window_km": WINDOW_KM, "aai_flag": AAI_FLAG,
                    "fire_radius_km": FIRE_RADIUS_KM, "coverage_min_share": COVERAGE_MIN_SHARE,
                    "fire_graded_radius_km": FIRE_GRADED_RADIUS_KM, "fire_near_km": FIRE_NEAR_KM,
                    "fire_mid_km": FIRE_MID_KM, "fire_upwind_half_deg": FIRE_UPWIND_HALF_DEG,
                    "swath_band": SWATH_BAND,
                    "product_scale_m": v3lib.PRODUCT_SCALE_M, "crs_metric": v3lib.CRS,
                    "algorithm_version": v3lib.ALGORITHM_VERSION, "enrich_version": ENRICH_VERSION,
                    "windows_hash": _WINDOWS_HASH.get(args.gas), "rows_source": str(args.rows), "run_date": time.strftime("%Y-%m-%d")},
         "field_units": FIELD_UNITS, "rows": done, "failed": failed},
        ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nобогащено {len(done)} из {len(rows)} -> {out_path}")
    return 1 if failed else 0  # отказ строки (происхождение, гранула) не выдаётся за успех


if __name__ == "__main__":
    raise SystemExit(main())
