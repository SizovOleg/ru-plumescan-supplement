"""Карты и сводка эпизодов NO₂ и SO₂ за 2019-2025 (задача 5.2 change `no2-so2-episodes`).

Карта на газ (PNG 300 dpi и SVG, `docs/v3/episodes/fig_episodes_{gas}_2019-2025.*`): поля
каталога источников контуром, эпизоды точками в центроиде группы пикселей. Цвет точки:
в квоте; вне квоты по пожару рядом (`fire_near`); вне квоты по аэрозолю в группе
(`aerosol_group`); оба флага (половинки круга); квота не определена (серый). Норильск
(ярус `external_reference`) отдельным знаком. Размер: класс интеграла аномалии `d_sum_mol`
(моль, не эмиссия; CLAUDE.md §3.1). Заголовка на растре нет, газ назван в легенде.

Подложка только из локальных файлов, без тайлов из сети: границы субъектов и реки из
`data/map_layers/` (готовит `src/py/figures/prep_map_layers.py`; Таймырский и Эвенкийский
округа GAUL 2015 слиты с Красноярским краем по нынешним границам), граница равнины
`supplement/data/zapsib_boundary.geojson`. Область расчёта: та же граница с буфером 300 км,
как в `coverage_census.study_area`; здесь буфер строится локально в азимутальной
равнопромежуточной проекции с центром в середине района (отличие от геодезического буфера
GEE порядка процента). Проекция карты: равновеликая коническая Альберса, осевой меридиан
76° в. д., стандартные параллели 52° и 70° с. ш.

Сводка `docs/v3/episodes/episodes_summary_2019-2025.md`: числа только из файлов: каталог
эпизодов (CSV и блоки `config`, в том числе `events`, `downwind`, `min_clean_dropped`,
`aai_patch`, а также `null_control`, `expected_events` GeoJSON), каталог источников (поля и
пометка шва продукта SO₂ `product_break`), месячные таблицы `rows_{gas}_{yyyy}_{mm}.csv` (счёт
неизвестного индекса аэрозоля той же функцией `episodes_calibrate.aerosol_from_table`, что и в
сборке, и повтор правила без порога `n_clean` теми же функциями `episodes_calibrate`), итог
заплатки `aai_patch_summary.json`, проба `so2_aai_probe.json`, журнал
`backfill_tile_scale.log` и черновик задачи 4.1 `top_episodes_known_events.json`. Таблицы
читаются тем же путём, что в сборке (`episodes_calibrate.rule_rows`): с заплатками индекса
аэрозоля и порогом `n_clean` из `config.min_clean` каталога (у каталога без ключа 1000). События
и положение по ветру считаются функциями сборки (`episodes_build.events_by_year`,
`episodes_build.downwind_summary`). Перед выпуском сверяются швы: записи CSV и GeoJSON
совпадают, счёт по записям равен счёту в `config`, счёт событий равен `config.events`, записи
со смещением по ветру равны `config.downwind`, те же таблицы, заплатки и число строк, что у
сборки, заплатки в `config` равны итогу досчёта, повтор правила при пороге `n_clean` равен
каталогу в затронутых порогом группах нормировки, центроиды групп лежат в окне своего поля
(полигон + `window_km`), категория квоты согласована с флагами, ярус приёмки записей (`acceptance_tier`, правило
сборки tiers-2026-10-11) равен счёту `config.acceptance.catalog`. На карте записи яруса «надёжные» обведены чёрным,
если в каталоге есть и только кандидаты; в сводке ярусы в итоге, в разбивке по годам, по полям и в крупнейших
записях. Без обращения к GEE; повтор на
тех же файлах даёт те же карты побитно (дата в SVG не пишется).

Использование:
    python src/py/v3/episodes_map.py [--gases NO2,SO2] [--no-maps] [--no-summary]
"""

from __future__ import annotations

import argparse
import json
import math
import re
import warnings
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import geopandas as gpd
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import Bbox
from pyproj import Transformer
import shapely
from shapely.geometry import Point, box
from shapely.geometry.base import BaseGeometry

import episodes_calibrate as cal

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

EP = v3lib.episodes_dir()  # папка эпизодов читаемой версии слоёв
CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
LAYERS = _REPO_ROOT / "data" / "map_layers"
ZAPSIB = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
PERIOD = "2019-2025"
YEARS = tuple(range(2019, 2026))
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}

BUFFER_KM = 300.0        # буфер области расчёта (coverage_census.BUFFER_M)
SAME_GROUP_KM = 25.0     # записи одного дня с центроидами групп ближе этого считаются одной группой
UNIFORM_N, UNIFORM_SEED = 400, 20260926   # равномерные точки окна на запись (сравнение положения центроидов)
CRS_MAP = "+proj=aea +lat_0=62 +lon_0=76 +lat_1=52 +lat_2=70 +datum=WGS84 +units=m +no_defs"
KRASNOYARSK = ("Krasnoyarskiy Kray", "Taymyrskiy Okrug", "Evenkiyskiy Okrug")

# классы интеграла аномалии, моль: границы и диаметр знака, пт (круг; звезда крупнее)
SIZE_BOUNDS = {"NO2": (10_000, 25_000, 50_000), "SO2": (100_000, 300_000, 1_000_000)}
SIZE_PT = (5.0, 8.0, 11.5, 15.5)
STAR_FACTOR = 1.3
SMALL_FIELD_KM = 12.0    # поле меньше этого по обеим осям дополнительно отмечается кружком

# категории точек (порядок легенды); три цвета проверены валидатором палитры (все пары, CVD)
CATS = ("quota", "fire", "aerosol", "fire_aerosol", "undetermined", "norilsk")
C_QUOTA, C_FIRE, C_AER = "#2a78d6", "#eb6834", "#1baf7a"
C_UNDET, C_NORILSK, C_EDGE = "#a3a3a3", "#1a1a1a", "#262626"
C_FIELD_FILL, C_FIELD_EDGE = "#e0dbd0", "#5c5c5c"
C_AREA_FILL, C_AREA_EDGE = "#f6f5f1", "#3c3c3c"
C_PLAIN, C_ADMIN, C_RIVER, C_GRID, C_TEXT = "#8a8a8a", "#bdbdbd", "#a3c9e0", "#e1e1e1", "#262626"
FILL_ALPHA = 0.9
CAT_COLOR = {"quota": C_QUOTA, "fire": C_FIRE, "aerosol": C_AER, "undetermined": C_UNDET}
CAT_LABEL = {
    "quota": "в квоте",
    "fire": "вне квоты: пожар рядом",
    "aerosol": "вне квоты: аэрозоль в группе",
    "fire_aerosol": "вне квоты: пожар и аэрозоль",
    "undetermined": "квота не определена",
    "norilsk": "Норильск, эталон вне квоты",
}
CAT_SHORT = {"quota": "в квоте", "fire": "вне: пожар", "aerosol": "вне: аэрозоль",
             "fire_aerosol": "вне: пожар и аэрозоль", "undetermined": "не опр.",
             "norilsk": "эталон"}

# города для ориентировки (долгота, широта)
CITIES = {
    "Екатеринбург": (60.60, 56.84), "Челябинск": (61.40, 55.16), "Орск": (58.57, 51.23),
    "Тюмень": (65.53, 57.15), "Омск": (73.37, 54.99), "Астана": (71.43, 51.17),
    "Павлодар": (76.95, 52.28), "Новосибирск": (82.92, 55.03), "Красноярск": (92.87, 56.01),
    "Сургут": (73.42, 61.25), "Салехард": (66.53, 66.53), "Новый Уренгой": (76.63, 66.08),
    "Воркута": (64.03, 67.50), "Норильск": (88.20, 69.35),
}

BOOL_COLS = ("in_quota", "aerosol", "aerosol_group", "edge", "edge_swath", "gap", "low_coverage",
             "fire", "fire_near", "fire_near_field", "centroid_in_window", "enriched")
POSITION_RU = {"inside_region": "в районе", "buffer": "буфер 300 км",
               "external_reference": "внешний эталон"}
TIER_RU = {"catalogue": "каталог", "candidate": "кандидат"}
# ярус приёмки эпизода (правило сборки tiers-2026-10-11, поле acceptance_tier): не путать с ярусом поля TIER_RU
TIERS_ACC = ("reliable", "candidate")
ACC_RU = {"reliable": "надёжные", "candidate": "кандидаты"}
ACC_SHORT = {"reliable": "надёжн.", "candidate": "канд."}
C_RELIABLE_EDGE = "#000000"   # обводка знака записи яруса «надёжные», если в каталоге есть и кандидаты
ARTEFACT_RU = {"water_ice": "вода и лёд", "high_sza": "большой угол Солнца", "terrain": "рельеф"}
MONTHS_RU = ("янв", "фев", "мар", "апр", "май", "июн", "июл", "авг", "сен", "окт", "ноя", "дек")
MONTHS_FULL = ("январь", "февраль", "март", "апрель", "май", "июнь", "июль", "август", "сентябрь", "октябрь",
               "ноябрь", "декабрь")
# код месяца без таблицы: NO₂ не прошёл экспорт по памяти GEE, SO₂ пуст по построению
# (после ворот снега и угла Солнца ни одного пролёта; rule_final_2019-2025.md §1)
NO_TABLE_CODE = {"NO2": "×", "SO2": "п"}
DASHES = (chr(0x2014), chr(0x2013))   # длинное и среднее тире


# ---------------------------------------------------------------- мелкие помощники

def tri(v: object) -> bool | None:
    """Логическое поле CSV: True, False или None (пустая ячейка)."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    s = str(v).strip().lower()
    if s in ("true", "1", "1.0"):
        return True
    if s in ("false", "0", "0.0"):
        return False
    raise ValueError(f"не логическое значение: {v!r}")


def clean(s: object) -> str:
    """Текст из данных без длинного и среднего тире (среднее встречается в именах полей)."""
    for d in DASHES:
        s = str(s).replace(d, "-")
    return str(s)


def fint(v: float) -> str:
    """Целое; от 10 000 с пробелом между разрядами."""
    n = int(round(float(v)))
    return f"{n:,}".replace(",", " ") if abs(n) >= 10_000 else str(n)


def fnum(v: float, nd: int = 1) -> str:
    return f"{float(v):.{nd}f}".replace(".", ",")


def fpct(p: float | None) -> str:
    if p is None:
        return "нет"
    if p == 0:
        return "0 %"
    return "меньше 0,1 %" if 100 * p < 0.05 else f"{fnum(100 * p)} %"


def fci(lo: float, hi: float) -> str:
    """Интервал долей через дефис: 0,3-8,3 %."""
    a = "0" if lo == 0 else fnum(100 * lo)
    return f"{a}-{fnum(100 * hi)} %"


def km_between(lon1: float, lat1: float, lon2: float, lat2: float) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371.0 * math.asin(math.sqrt(a))


def month_of(fname: str) -> str:
    m = re.search(r"_(\d{4})_(\d{2})\.csv$", fname)
    if not m:
        raise ValueError(f"имя месячной таблицы не распознано: {fname}")
    return f"{m.group(1)}-{m.group(2)}"


def md_table(header: list[str], rows: list[list[object]]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(clean(c) for c in r) + " |" for r in rows]
    return out


# ---------------------------------------------------------------- загрузка и швы

def load_episodes(gas: str) -> tuple[pd.DataFrame, dict]:
    """Записи эпизодов газа с категорией, классом размера и проверкой швов CSV/GeoJSON/config."""
    df = pd.read_csv(EP / f"episodes_{gas}_{PERIOD}.csv")
    gj = json.loads((EP / f"episodes_{gas}_{PERIOD}.geojson").read_text(encoding="utf-8"))
    v3lib.check_episode_windows(gj["config"], gas)  # поля и окна карты берутся из текущего каталога
    v3lib.check_episode_files(EP / f"episodes_{gas}_{PERIOD}.geojson", EP / f"episodes_{gas}_{PERIOD}.csv", gj)  # A-P0-5
    for c in BOOL_COLS:
        df[c] = [tri(v) for v in df[c]]
    # шов 1: те же записи и те же точки в CSV и GeoJSON
    geo = {f["properties"]["episode_id"]: f["geometry"]["coordinates"] for f in gj["features"]}
    if set(geo) != set(df.episode_id) or len(geo) != len(df):
        raise RuntimeError(f"{gas}: записи CSV и GeoJSON не совпадают")
    for eid, lon, lat in zip(df.episode_id, df.group_lon_deg, df.group_lat_deg):
        glon, glat = geo[eid]
        if abs(glon - lon) > 1e-4 or abs(glat - lat) > 1e-4:
            raise RuntimeError(f"{gas}: точка {eid} в GeoJSON ({glon}, {glat}) не равна CSV ({lon}, {lat})")
    df["year"] = df.date.str[:4].astype(int)
    df["month"] = df.date.str[5:7].astype(int)
    df["category"] = [category(r) for r in df.to_dict("records")]
    df["size_class"] = np.searchsorted(np.array(SIZE_BOUNDS[gas], float), df.d_sum_mol.to_numpy(float),
                                       side="right")
    cfg = gj["config"]
    src = df[df.tier == "source"]
    # шов 2: счёт по записям равен счёту сборки в config
    checks = {
        "episodes": len(src),
        "episodes_quota": int((src.in_quota == True).sum()),  # noqa: E712 (тройная логика)
        "episodes_not_quota": int((src.in_quota == False).sum()),  # noqa: E712
        "episodes_quota_undetermined": int(src.in_quota.isna().sum()),
        "episodes_sources": src.source_id.nunique(),
        "episodes_days": src.date.nunique(),
        "episodes_max_per_day": int(src.groupby("date").size().max()) if len(src) else 0,
        "external_reference": int((df.tier == "external_reference").sum()),
    }
    bad = {k: (v, cfg[k]) for k, v in checks.items() if v != cfg[k]}
    if bad:
        raise RuntimeError(f"{gas}: счёт по записям расходится с config (запись, config): {bad}")
    # шов 3: ярус приёмки записей (правило tiers-2026-10-11) равен счёту сборки в config.acceptance.catalog
    df["acceptance_tier"] = [None if (isinstance(v, float) and math.isnan(v)) else v for v in df.acceptance_tier] \
        if "acceptance_tier" in df.columns else None
    acc = cfg.get("acceptance")
    if acc:
        for part, sub in (("episodes", src), ("external", df[df.tier == "external_reference"])):
            got = {t: int((sub.acceptance_tier == t).sum()) for t in TIERS_ACC}
            want = acc["catalog"][part]["records"]
            if got != want:
                raise RuntimeError(f"{gas}: ярус приёмки записей ({part}) {got} против config.acceptance {want}")
    return df, gj


def category(r: dict) -> str:
    """Категория точки на карте; согласованность с флагами квоты проверяется здесь же."""
    if r["tier"] == "external_reference":
        return "norilsk"
    q, fire, aer = r["in_quota"], r["fire_near"], r["aerosol_group"]
    if q is None:
        return "undetermined"
    if q:
        if fire or aer:
            raise RuntimeError(f"{r['episode_id']}: в квоте, но стоит флаг квоты")
        return "quota"
    if fire and aer:
        return "fire_aerosol"
    if fire:
        return "fire"
    if aer:
        return "aerosol"
    raise RuntimeError(f"{r['episode_id']}: вне квоты без флага квоты")


def load_fields(gas: str) -> gpd.GeoDataFrame:
    """Поля каталога источников (уровень field, без подъядер).

    Читается через json, а не драйвером GDAL: списки `objects` и `artefact_flags` должны
    остаться списками, а не строками.
    """
    src = json.loads((CAT / f"sources_{gas}_{PERIOD}.geojson").read_text(encoding="utf-8"))
    feats = [f for f in src["features"] if f["properties"]["level"] == "field"]
    g = gpd.GeoDataFrame.from_features(feats, crs="EPSG:4326")
    return g.set_index("id", drop=False)


def study_area() -> tuple[BaseGeometry, BaseGeometry]:
    """Граница равнины и область расчёта (равнина + 300 км) в EPSG:4326."""
    plain = gpd.read_file(ZAPSIB).to_crs("EPSG:4326")
    x0, y0, x1, y1 = plain.total_bounds
    aeqd = (f"+proj=aeqd +lat_0={(y0 + y1) / 2:.2f} +lon_0={(x0 + x1) / 2:.2f} "
            "+datum=WGS84 +units=m +no_defs")
    buf = plain.to_crs(aeqd).union_all().buffer(BUFFER_KM * 1000.0, resolution=32)
    area = gpd.GeoSeries([buf], crs=aeqd).to_crs("EPSG:4326").iloc[0]
    return plain.union_all(), area


def same_day_groups(df: pd.DataFrame) -> tuple[list[list[int]], float, float]:
    """Кластеры записей одного дня с центроидами групп ближе SAME_GROUP_KM (одиночная связь).

    Возвращает кластеры (индексы строк df), наибольшее расстояние внутри связей кластеров и
    наименьшее расстояние между записями одного дня из разных кластеров (запас порога).
    """
    clusters: list[list[int]] = []
    link_max, gap_min = 0.0, math.inf
    for _, sub in df.groupby("date"):
        idx = list(sub.index)
        parent = {i: i for i in idx}

        def root(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        dist = {}
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                i, j = idx[a], idx[b]
                d = km_between(df.at[i, "group_lon_deg"], df.at[i, "group_lat_deg"],
                               df.at[j, "group_lon_deg"], df.at[j, "group_lat_deg"])
                dist[(i, j)] = d
                if d <= SAME_GROUP_KM:
                    parent[root(i)] = root(j)
        groups: dict[int, list[int]] = {}
        for i in idx:
            groups.setdefault(root(i), []).append(i)
        for (i, j), d in dist.items():
            if root(i) == root(j):
                link_max = max(link_max, d) if d <= SAME_GROUP_KM else link_max
            else:
                gap_min = min(gap_min, d)
        clusters += sorted(groups.values())
    return clusters, link_max, gap_min


def window_check(df: pd.DataFrame, fields: gpd.GeoDataFrame, crs_metric: str) -> pd.Series:
    """Расстояние от центроида группы до полигона своего поля, км (0 внутри поля)."""
    fm = fields.to_crs(crs_metric)
    pts = gpd.GeoSeries([Point(x, y) for x, y in zip(df.group_lon_deg, df.group_lat_deg)],
                        crs="EPSG:4326", index=df.index).to_crs(crs_metric)
    return pd.Series([fm.loc[s].geometry.distance(p) / 1000.0 for s, p in zip(df.source_id, pts)],
                     index=df.index)


def uniform_window(df: pd.DataFrame, fields: gpd.GeoDataFrame, crs_metric: str, window_km: float) -> dict:
    """Та же мера для равномерной точки окна: с чем сравнивать положение центроидов групп.

    Для каждой записи берутся UNIFORM_N равномерных точек в окне её поля (полигон + window_km),
    считается расстояние до полигона; по всем записям вместе даются медиана и доля точек внутри
    поля. Генератор с постоянным зерном, повтор даёт те же числа.
    """
    rng = np.random.default_rng(UNIFORM_SEED)
    fm = fields.to_crs(crs_metric)
    d_all = []
    for sid in df.source_id:
        geom = fm.loc[sid].geometry
        win = geom.buffer(window_km * 1000.0, resolution=16)
        x0, y0, x1, y1 = win.bounds
        got: list[np.ndarray] = []
        n = 0
        while n < UNIFORM_N:
            xs, ys = rng.uniform(x0, x1, 4 * UNIFORM_N), rng.uniform(y0, y1, 4 * UNIFORM_N)
            ok = shapely.contains_xy(win, xs, ys)
            pts = shapely.points(xs[ok], ys[ok])[: UNIFORM_N - n]
            got.append(shapely.distance(geom, pts) / 1000.0)
            n += len(pts)
        d_all.append(np.concatenate(got))
    d = np.concatenate(d_all)
    return {"median_km": float(np.median(d)), "inside_share": float((d == 0).mean())}


def rows_stats(gas: str, cfg: dict, rows_dir: Path | None = None, keep: dict | None = None) -> dict:
    """Месячные таблицы: строки правила по месяцам и неизвестный табличный индекс аэрозоля.

    Строки читает `cal.rule_rows`, та же функция, что в сборке: заплатки индекса аэрозоля
    приложены, строки с покрытием ниже `config.coverage` и с `n_clean` ниже порога сборки сняты
    (порог `cal.catalog_min_clean(config)`). Швы со сборкой проверяются здесь: те же таблицы
    (`config.files`), те же заплатки (файл и sha256 из `config.aai_patch`), то же число строк
    таблицы (`config.rows_total`); число строк правила и месяцы сверяет `prepare`. Таблицы
    ищутся рядом с каталогом (`EP`), `rows_dir` меняет каталог (проверки). Если передан `keep`,
    в него кладётся вся таблица с мерами (`keep["full"]`) для повтора правила без порога
    (`min_clean_effect`), чтобы не читать таблицы второй раз.
    """
    base = EP if rows_dir is None else Path(rows_dir)
    min_clean = cal.catalog_min_clean(cfg)
    patches: list[dict] = []
    full, el, files = cal.rule_rows(gas, [int(y) for y in cfg["years"]], cfg["coverage"],
                                    min_clean, base, patches)
    if keep is not None:
        keep["full"] = full
    if files != list(cfg["files"]):
        raise RuntimeError(f"{gas}: таблицы строк расходятся со сборкой: лишние "
                           f"{sorted(set(files) - set(cfg['files']))}, нет "
                           f"{sorted(set(cfg['files']) - set(files))}")
    got = sorted((p["file"], p["sha256"]) for p in patches)
    want = sorted((p["file"], p["sha256"]) for p in cfg.get("aai_patch") or [])
    if got != want:
        raise RuntimeError(f"{gas}: заплатки индекса аэрозоля расходятся со сборкой (файл, sha256): "
                           f"здесь {got}, в config {want}; каталог собран с другими заплатками")
    if len(full) != cfg["rows_total"]:
        raise RuntimeError(f"{gas}: строк таблицы {len(full)} против config {cfg['rows_total']}")
    # флаг «aerosol» ставит add_measures функцией aerosol_from_table, как в сборке
    unknown = np.array([v is None for v in el["aerosol"]], bool)
    empty = el["aai_max_over"].isna().to_numpy()
    month_key = (el["year"].astype(int) * 100 + el["month"].astype(int)).to_numpy()
    per: dict[str, dict] = {}
    for f in cfg["files"]:
        key = month_of(f)
        sel = month_key == int(key[:4]) * 100 + int(key[5:])
        per[key] = {"eligible": int(sel.sum()), "unknown": int((unknown & sel).sum()),
                    "unknown_empty": int((unknown & empty & sel).sum()),
                    "unknown_masked": int((unknown & ~empty & sel).sum())}
    return per


def rows_seam(gas: str, cfg: dict, rs: dict) -> int:
    """Сверка строк правила сводки (`rows_stats`) со сборкой: месяцы и число строк.

    Возвращает число строк правила. Каталог, собранный до порога `n_clean`, в config порога не
    несёт: сверка тогда идёт при пороге по умолчанию и расходится, если он снимает строки;
    сообщение об этом говорит прямо.
    """
    hint = ("" if cfg.get("min_clean") is not None else
            f"; в config нет min_clean, взят порог по умолчанию n_clean ≥ {cal.MIN_CLEAN_DEFAULT}: "
            "каталог собран до решения 2026-09-26 (без порога), его нужно пересобрать")
    obs_rows = {k for k, v in rs.items() if v["eligible"]}
    if obs_rows != set(cfg["months"]):
        raise RuntimeError(f"{gas}: месяцы со строками {sorted(obs_rows ^ set(cfg['months']))} "
                           f"расходятся с config.months{hint}")
    elig = sum(v["eligible"] for v in rs.values())
    if elig != cfg["rows_eligible"]:
        raise RuntimeError(f"{gas}: строк с покрытием {elig} против config {cfg['rows_eligible']}{hint}")
    return elig


# ---------------------------------------------------------------- карта

def read_layers(frame_ll: BaseGeometry) -> dict:
    """Подложка в проекции карты, обрезанная рамкой кадра."""
    admin = gpd.read_file(LAYERS / "admin1.geojson").to_crs("EPSG:4326")
    admin["unit"] = [("Krasnoyarskiy Kray" if n in KRASNOYARSK else n) for n in admin["ADM1_NAME"]]
    admin = admin.dissolve(by="unit")
    rivers = gpd.read_file(LAYERS / "rivers.geojson").to_crs("EPSG:4326")
    clip_ll = frame_ll.buffer(2.0)
    return {
        "admin": admin.clip(clip_ll).to_crs(CRS_MAP).boundary.simplify(300),
        "rivers": rivers.clip(clip_ll).to_crs(CRS_MAP).simplify(300),
    }


def crossing(xs: np.ndarray, ys: np.ndarray, level: float, along_y: bool) -> float | None:
    """Первое пересечение линии с уровнем: x при y = level (along_y) или y при x = level."""
    a, b = (ys, xs) if along_y else (xs, ys)
    s = a - level
    for i in range(len(s) - 1):
        if s[i] == 0:
            return float(b[i])
        if s[i] * s[i + 1] < 0:
            t = s[i] / (s[i] - s[i + 1])
            return float(b[i] + t * (b[i + 1] - b[i]))
    return None


def draw_graticule(ax: plt.Axes, to_map: Transformer, frame: tuple[float, float, float, float]) -> None:
    """Меридианы через 5°, параллели через 5°; подписи меридианов снизу, параллелей слева."""
    x0, x1, y0, y1 = frame
    halo = [pe.withStroke(linewidth=2.0, foreground="white")]
    lats = np.arange(30.0, 85.01, 0.2)
    for lon in range(40, 116, 5):
        xs, ys = to_map.transform(np.full_like(lats, lon), lats)
        ax.plot(xs, ys, color=C_GRID, lw=0.4, zorder=1.2)
        xb = crossing(np.asarray(xs), np.asarray(ys), y0, along_y=True)
        if xb is not None and x0 + 0.02 * (x1 - x0) < xb < x1 - 0.02 * (x1 - x0) and lon % 10 == 0:
            ax.annotate(f"{lon}° в. д.", (xb, y0), xytext=(0, -3), textcoords="offset points",
                        ha="center", va="top", fontsize=7, color=C_TEXT, annotation_clip=False)
    lons = np.arange(20.0, 130.01, 0.2)
    for lat in range(40, 81, 5):
        xs, ys = to_map.transform(lons, np.full_like(lons, lat))
        ax.plot(xs, ys, color=C_GRID, lw=0.4, zorder=1.2)
        yl = crossing(np.asarray(xs), np.asarray(ys), x0, along_y=False)
        if yl is not None and y0 + 0.02 * (y1 - y0) < yl < y1 - 0.02 * (y1 - y0):
            ax.annotate(f"{lat}° с. ш.", (x0, yl), xytext=(-3, 0), textcoords="offset points",
                        ha="right", va="center", fontsize=7, color=C_TEXT, annotation_clip=False,
                        path_effects=halo)


def draw_scalebar(ax: plt.Axes, frame: tuple[float, float, float, float], km: int = 500) -> Bbox:
    """Масштабная линейка в правом нижнем углу; масштаб проекции точен на 52° и 70° с. ш."""
    x0, x1, y0, y1 = frame
    length = km * 1000.0
    xs = x1 - 0.04 * (x1 - x0) - length
    ys = y0 + 0.03 * (y1 - y0)
    h = 0.006 * (y1 - y0)
    ax.add_patch(Rectangle((xs, ys), length, h, facecolor="white", edgecolor=C_TEXT, lw=0.6, zorder=11))
    ax.add_patch(Rectangle((xs, ys), length / 2, h, facecolor=C_TEXT, edgecolor=C_TEXT, lw=0.6, zorder=11))
    texts = []
    for frac, lab in ((0.0, "0"), (0.5, str(km // 2)), (1.0, f"{km} км")):
        texts.append(ax.text(xs + length * frac, ys + h * 1.8, lab, ha="center", va="bottom",
                             fontsize=7, color=C_TEXT, zorder=11))
    fig = ax.figure
    r = fig.canvas.get_renderer()
    bb = [ax.transData.transform([(xs, ys), (xs + length, ys + h)])]
    ext = Bbox.union([Bbox(bb[0])] + [t.get_window_extent(r) for t in texts])
    return ext.expanded(1.05, 1.2)


def marker_extent(ax: plt.Axes, x: float, y: float, diam_pt: float) -> Bbox:
    px, py = ax.transData.transform((x, y))
    rad = diam_pt / 2 * ax.figure.dpi / 72.0
    return Bbox([[px - rad, py - rad], [px + rad, py + rad]])


def place_city_labels(ax: plt.Axes, cities: list[tuple[str, float, float]],
                      obstacles: list[Bbox]) -> list[str]:
    """Подписи городов без наложений: перебор положений вокруг точки, первое свободное.

    Препятствия: знаки эпизодов, точки городов, линейка, уже поставленные подписи; подпись
    должна целиком лежать в кадре. Возвращает названия, для которых свободного места не
    нашлось (они ставятся в положение с наименьшим перекрытием и выводятся в журнал).
    """
    fig = ax.figure
    r = fig.canvas.get_renderer()
    frame_bb = ax.get_window_extent(r)
    halo = [pe.withStroke(linewidth=2.2, foreground="white")]
    cands = [(4, 2, "left", "bottom"), (4, -2, "left", "top"), (-4, 2, "right", "bottom"),
             (-4, -2, "right", "top"), (6, 0, "left", "center"), (-6, 0, "right", "center"),
             (0, 5, "center", "bottom"), (0, -5, "center", "top"), (9, 7, "left", "bottom"),
             (-9, 7, "right", "bottom"), (9, -7, "left", "top"), (-9, -7, "right", "top"),
             (15, 11, "left", "bottom"), (15, -11, "left", "top"), (-15, 11, "right", "bottom"),
             (-15, -11, "right", "top"), (0, 15, "center", "bottom"), (0, -15, "center", "top")]
    crowded: list[str] = []
    placed: list[Bbox] = []
    dots = [ax.transData.transform((x, y)) for _, x, y in cities]

    def gap(bb: Bbox, p: np.ndarray) -> float:
        """Расстояние от точки до прямоугольника подписи, пиксели."""
        return math.hypot(max(bb.x0 - p[0], 0, p[0] - bb.x1), max(bb.y0 - p[1], 0, p[1] - bb.y1))

    for k, (name, x, y) in enumerate(cities):
        best, best_cost = None, math.inf
        for dx, dy, ha, va in cands:
            t = ax.annotate(name, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                            fontsize=7, color=C_TEXT, zorder=10, path_effects=halo)
            bb = t.get_window_extent(r).expanded(1.04, 1.1)
            inside = (bb.x0 >= frame_bb.x0 and bb.x1 <= frame_bb.x1
                      and bb.y0 >= frame_bb.y0 and bb.y1 <= frame_bb.y1)
            cost = 0.0 if inside else 1e9
            # подпись не должна стоять к чужому городу ближе, чем к своему
            own = gap(bb, dots[k])
            if any(gap(bb, p) <= own for j, p in enumerate(dots) if j != k):
                cost += 1e6
            for o in obstacles + placed:
                if bb.overlaps(o):
                    ix = min(bb.x1, o.x1) - max(bb.x0, o.x0)
                    iy = min(bb.y1, o.y1) - max(bb.y0, o.y0)
                    cost += max(ix, 0) * max(iy, 0) + 1.0
            if cost < best_cost:
                if best is not None:
                    best[0].remove()
                best, best_cost = (t, bb), cost
                if cost == 0:
                    break
            else:
                t.remove()
        placed.append(best[1])
        if best_cost > 0:
            crowded.append(name)
    return crowded


def draw_map(gas: str, df: pd.DataFrame, gj: dict, fields: gpd.GeoDataFrame, plain: BaseGeometry,
             area: BaseGeometry, n_groups: dict, out_stem: Path) -> dict:
    """Карта эпизодов газа; возвращает сведения для журнала и сводки."""
    to_map = Transformer.from_crs("EPSG:4326", CRS_MAP, always_xy=True)
    area_m = gpd.GeoSeries([area], crs="EPSG:4326").to_crs(CRS_MAP)
    plain_m = gpd.GeoSeries([plain], crs="EPSG:4326").to_crs(CRS_MAP)
    ax0, ay0, ax1, ay1 = area_m.total_bounds
    pad = 0.015 * max(ax1 - ax0, ay1 - ay0)
    frame = (ax0 - pad, ax1 + pad, ay0 - pad, ay1 + pad)
    # рамка сгущается перед переводом в градусы: прямая в проекции Альберса в градусах кривая
    frame_ll = gpd.GeoSeries([box(frame[0], frame[2], frame[1], frame[3]).segmentize(20_000)],
                             crs=CRS_MAP).to_crs("EPSG:4326").iloc[0]
    layers = read_layers(frame_ll)
    fields_m = fields.to_crs(CRS_MAP)

    map_w = 6.6
    map_h = map_w * (frame[3] - frame[2]) / (frame[1] - frame[0])
    leg_w, left, bottom, gap = 3.1, 0.62, 0.30, 0.22
    fig_w, fig_h = left + map_w + gap + leg_w + 0.05, bottom + map_h + 0.08
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=300)
    ax = fig.add_axes([left / fig_w, bottom / fig_h, map_w / fig_w, map_h / fig_h])
    ax.set_xlim(frame[0], frame[1])
    ax.set_ylim(frame[2], frame[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.7)
        s.set_color(C_TEXT)

    area_m.plot(ax=ax, facecolor=C_AREA_FILL, edgecolor="none", zorder=0.5)
    draw_graticule(ax, to_map, frame)
    layers["admin"].plot(ax=ax, color=C_ADMIN, linewidth=0.45, zorder=2)
    layers["rivers"].plot(ax=ax, color=C_RIVER, linewidth=0.6, zorder=2.5)
    plain_m.boundary.plot(ax=ax, color=C_PLAIN, linewidth=0.9, zorder=3)
    area_m.boundary.plot(ax=ax, color=C_AREA_EDGE, linewidth=0.8, linestyle=(0, (5, 2.5)), zorder=3.5)
    fields_m.plot(ax=ax, facecolor=C_FIELD_FILL, edgecolor=C_FIELD_EDGE, linewidth=0.35, zorder=4)
    # мелкое поле (4-5 ячеек, около 6 км) на карте занимает 2-3 пикселя: отмечается кружком
    small = [(g.centroid.x, g.centroid.y) for g in fields_m.geometry
             if max(g.bounds[2] - g.bounds[0], g.bounds[3] - g.bounds[1]) < SMALL_FIELD_KM * 1000.0]
    if small:
        ax.plot([p[0] for p in small], [p[1] for p in small], marker="o", ms=2.6, mfc=C_FIELD_FILL,
                mec=C_FIELD_EDGE, mew=0.5, linestyle="none", zorder=4.1)

    fig.canvas.draw()
    obstacles = [draw_scalebar(ax, frame)]

    # ярусы приёмки на карте различаются, только если в каталоге есть и надёжные, и только кандидаты (у NO₂ при
    # совпадении ярусов все записи надёжные, знаки прежние): надёжные с чёрной обводкой
    tiers = set(df.acceptance_tier.dropna()) if "acceptance_tier" in df.columns else set()
    split = tiers == set(TIERS_ACC)
    # эпизоды и звёзды Норильска в одном порядке: крупные раньше, мелкие поверх
    order = df.sort_values(["size_class", "d_sum_mol"], ascending=False)
    for r in order.to_dict("records"):
        x, y = to_map.transform(r["group_lon_deg"], r["group_lat_deg"])
        d = SIZE_PT[int(r["size_class"])]
        cat = r["category"]
        rel = split and r.get("acceptance_tier") == "reliable"
        if cat == "norilsk":
            ax.plot(x, y, marker="*", ms=d * STAR_FACTOR, mfc=C_NORILSK, mec="white", mew=0.6,
                    linestyle="none", zorder=7)
            obstacles.append(marker_extent(ax, x, y, d * STAR_FACTOR))
            continue
        mec, mew = (C_RELIABLE_EDGE, 1.3) if rel else (C_EDGE, 0.45)
        if cat == "fire_aerosol":
            ax.plot(x, y, marker="o", ms=d, fillstyle="left", mfc=to_rgba(C_FIRE, FILL_ALPHA),
                    mfcalt=to_rgba(C_AER, FILL_ALPHA), mec=mec, mew=mew, linestyle="none", zorder=7.5 if rel else 7)
        else:
            ax.plot(x, y, marker="o", ms=d, mfc=to_rgba(CAT_COLOR[cat], FILL_ALPHA), mec=mec,
                    mew=mew, linestyle="none", zorder=7.5 if rel else 7)
        obstacles.append(marker_extent(ax, x, y, d))

    cities = []
    for name, (lon, lat) in CITIES.items():
        x, y = to_map.transform(lon, lat)
        if frame[0] < x < frame[1] and frame[2] < y < frame[3]:
            ax.plot(x, y, marker="o", ms=2.8, mfc=C_TEXT, mec="white", mew=0.5, linestyle="none", zorder=8)
            obstacles.append(marker_extent(ax, x, y, 3.4))
            cities.append((name, x, y))
    fig.canvas.draw()
    crowded = place_city_labels(ax, cities, obstacles)

    # легенды справа от карты: эпизоды, классы размера, подложка; ниже примечание
    lax = fig.add_axes([(left + map_w + gap) / fig_w, bottom / fig_h, leg_w / fig_w, map_h / fig_h])
    lax.axis("off")
    counts = df.category.value_counts().to_dict()
    h_cat = []
    for cat in CATS:
        n = counts.get(cat, 0)
        if not n:
            continue
        lab = f"{CAT_LABEL[cat]}: {n}"
        if cat == "undetermined":
            lab += "\n(индекс аэрозоля неизвестен)"
        if cat == "norilsk":
            h_cat.append(Line2D([], [], marker="*", ms=11, mfc=C_NORILSK, mec="white", mew=0.6,
                                linestyle="none", label=lab))
        elif cat == "fire_aerosol":
            h_cat.append(Line2D([], [], marker="o", ms=8.5, fillstyle="left", mfc=to_rgba(C_FIRE, FILL_ALPHA),
                                mfcalt=to_rgba(C_AER, FILL_ALPHA), mec=C_EDGE, mew=0.45,
                                linestyle="none", label=lab))
        else:
            h_cat.append(Line2D([], [], marker="o", ms=8.5, mfc=to_rgba(CAT_COLOR[cat], FILL_ALPHA),
                                mec=C_EDGE, mew=0.45, linestyle="none", label=lab))
    if split:
        acc = gj["config"].get("acceptance") or {}
        n_rel = int(((df.acceptance_tier == "reliable") & (df.category != "norilsk")).sum())
        h_cat.append(Line2D([], [], marker="o", ms=8.5, mfc="white", mec=C_RELIABLE_EDGE, mew=1.3, linestyle="none",
                            label=f"обводка: ярус «надёжные», Z {fnum(acc.get('z_reliable'), 0)}: {n_rel}\n"
                                  f"(без обводки «кандидаты», Z {fnum(acc.get('z_candidate'), 0)})"))
    b = SIZE_BOUNDS[gas]
    size_labels = [f"< {fint(b[0])}", f"{fint(b[0])}-{fint(b[1])}", f"{fint(b[1])}-{fint(b[2])}",
                   f"≥ {fint(b[2])}"]
    size_n = df.size_class.value_counts().to_dict()
    h_size = [Line2D([], [], marker="o", ms=SIZE_PT[i], mfc="#d6d6d6", mec=C_EDGE, mew=0.45,
                     linestyle="none", label=f"{size_labels[i]}  ({size_n.get(i, 0)})") for i in range(4)]
    n_fields = len(fields)
    h_base = [
        Patch(facecolor=C_FIELD_FILL, edgecolor=C_FIELD_EDGE, lw=0.5,
              label=f"поле каталога источников: {n_fields}"),
        Line2D([], [], marker="o", ms=2.6, mfc=C_FIELD_FILL, mec=C_FIELD_EDGE, mew=0.5, linestyle="none",
               label=f"из них мельче {fint(SMALL_FIELD_KM)} км, кружком: {len(small)}"),
        Line2D([], [], color=C_PLAIN, lw=1.0, label="граница Западно-Сибирской равнины"),
        Line2D([], [], color=C_AREA_EDGE, lw=0.9, linestyle=(0, (5, 2.5)),
               label="область расчёта: равнина и 300 км"),
        Line2D([], [], color=C_ADMIN, lw=0.8, label="границы субъектов (GAUL 2015)"),
        Line2D([], [], color=C_RIVER, lw=1.0, label="крупные реки"),
        Line2D([], [], marker="o", ms=3.2, mfc=C_TEXT, mec="white", mew=0.5, linestyle="none",
               label="город"),
    ]
    common = dict(frameon=False, fontsize=7.5, title_fontsize=8, alignment="left",
                  handletextpad=0.6, borderaxespad=0.0, labelspacing=0.55, loc="upper left")
    legs = []
    y_top = 1.0
    for handles, title in ((h_cat, f"Эпизоды {GAS_RU[gas]} 2019-2025, записей"),
                           (h_size, "Интеграл аномалии по группе, моль\n(не эмиссия), записей в классе"),
                           (h_base, "Подложка")):
        leg = lax.legend(handles=handles, title=title, bbox_to_anchor=(0.0, y_top), **common)
        leg.get_title().set_fontweight("bold")
        lax.add_artist(leg)
        legs.append(leg)
        fig.canvas.draw()
        bb = leg.get_window_extent(fig.canvas.get_renderer()).transformed(lax.transAxes.inverted())
        y_top = bb.y0 - 0.035
    src = df[df.tier == "source"]
    note = (f"Записи соседних полей с общей группой пикселей\n"
            f"в один день на карте совпадают. У источников\n"
            f"каталога записей {len(src)}, различных групп {n_groups['all']};\n"
            f"в квоте записей {int((src.in_quota == True).sum())}, групп {n_groups['quota']}.\n"  # noqa: E712
            f"Проекция: коническая Альберса, 76° в. д.")
    note_t = lax.text(0.0, y_top, note, transform=lax.transAxes, ha="left", va="top", fontsize=6.8,
                      color="#4a4a4a", linespacing=1.35)
    fig.canvas.draw()
    note_bb = note_t.get_window_extent(fig.canvas.get_renderer()).transformed(lax.transAxes.inverted())
    if note_bb.y0 < 0:
        raise RuntimeError(f"{gas}: легенда не помещается в высоту карты ({note_bb.y0:.3f})")

    texts = [t.get_text() for t in fig.findobj(plt.Text)]
    bad = [t for t in texts if any(d in t for d in DASHES)]
    if bad:
        raise RuntimeError(f"{gas}: тире в подписях карты: {bad}")

    c = gj["config"]
    desc = (f"Episodes {gas} {PERIOD}; rule {c['rule']}; run_id {c['run_id']}; params_hash {c['params_hash']}; "
            f"config_id {c['config_id']}; algorithm_version {c['algorithm_version']}; "
            f"catalog_hash {c['catalog_hash']}; d_sum_mol is an anomaly integral, not an emission")
    plt.rcParams["svg.hashsalt"] = "ru-plumescan-episodes-map"
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, facecolor="white",
                metadata={"Title": f"Episodes {gas} {PERIOD}", "Description": desc,
                          "Software": "src/py/v3/episodes_map.py"})
    fig.savefig(out_stem.with_suffix(".svg"), facecolor="white",
                metadata={"Title": f"Episodes {gas} {PERIOD}", "Description": desc, "Date": None,
                          "Creator": "src/py/v3/episodes_map.py"})
    plt.close(fig)
    return {"crowded": crowded, "fields": n_fields, "size_n": size_n, "size_labels": size_labels}


# ---------------------------------------------------------------- сводка

def flags_text(r: dict) -> str:
    parts = []
    if r["fire_near"]:
        parts.append("пожар рядом")
    elif r["fire"]:
        parts.append("пожар 50 км")
    if r["aerosol_group"] is True:
        parts.append("аэрозоль (гр.)")
    elif r["aerosol_group"] is None:
        parts.append("аэрозоль (гр.) неизв.")
    elif r["aerosol"] is True:
        parts.append("аэрозоль (табл.)")
    if r["edge"]:
        parts.append("край")
    return ", ".join(parts) if parts else "нет"


def registry_text(p: dict, limit: int = 3) -> str:
    objs = [clean(o["name"]) for o in p.get("objects") or []]
    if not objs:
        return "нет"
    s = "; ".join(objs[:limit])
    return s + (f"; ещё {len(objs) - limit}" if len(objs) > limit else "")


def top_table(df: pd.DataFrame, fields: gpd.GeoDataFrame, key: str, shared: dict) -> list[str]:
    rows = []
    for i, r in enumerate(df.sort_values(key, ascending=False).head(10).to_dict("records"), 1):
        p = fields.loc[r["source_id"]]
        fl = flags_text(r)
        if r["episode_id"] in shared:
            fl += f"; общая группа с {', '.join(shared[r['episode_id']])}"
        rows.append([i, r["date"], r["source_id"], clean(p["object_name"]), p["source_type_ru"],
                     fnum(r["z_rule"]), fint(r["d_sum_mol"]), fint(r["n_px"]),
                     CAT_SHORT[r["category"]], ACC_SHORT.get(r.get("acceptance_tier") or "", "нет"), fl])
    return md_table(["№", "дата", "источник", "объект", "тип", "z", "моль", "пикс.", "квота", "ярус приёмки", "флаги"],
                    rows)


def gas_section(n: int, gas: str, d: dict) -> list[str]:
    """Раздел сводки по газу: годы и месяцы, типы источников, флаги, крупнейшие, окна."""
    df, gj, fields = d["df"], d["gj"], d["fields"]
    cfg, nc = gj["config"], gj["null_control"]
    src = df[df.tier == "source"].copy()
    g = GAS_RU[gas]
    L = [f"## {n}. {g}", ""]

    # --- годы и месяцы
    months_tab = {month_of(f) for f in cfg["files"]}
    months_obs = set(cfg["months"])
    neg = pd.DataFrame(nc.get("rows") or [])
    neg_m = neg.date.str[:7].value_counts().to_dict() if len(neg) else {}
    L += [f"### {n}.1. По годам", ""]
    rows = []

    def rel(s: pd.DataFrame) -> str:
        r_ = s[s.acceptance_tier == "reliable"]
        return f"{len(r_)} ({int((r_.in_quota == True).sum())})"  # noqa: E712 (тройная логика)

    for y in YEARS:
        s = src[src.year == y]
        ym = [f"{y}-{m:02d}" for m in range(1, 13)]
        rows.append([y, sum(m in months_tab for m in ym), sum(m in months_obs for m in ym), len(s),
                     int((s.in_quota == True).sum()), int((s.in_quota == False).sum()),  # noqa: E712
                     int(s.in_quota.isna().sum()), rel(s), sum(v for k, v in neg_m.items() if k.startswith(str(y))),
                     s.source_id.nunique()])
    rows.append(["итого", len(months_tab), len(months_obs), len(src), int((src.in_quota == True).sum()),  # noqa: E712
                 int((src.in_quota == False).sum()), int(src.in_quota.isna().sum()), rel(src),  # noqa: E712
                 len(neg), src.source_id.nunique()])
    L += md_table(["год", "мес. с таблицей", "наблюдённых", "записей", "в квоте", "вне квоты", "не опр.",
                   "яруса «надёжные» (в квоте)", "отрицательных", "источников"], rows)
    acc = cfg.get("acceptance") or {}
    L += ["", f"Записи у источников каталога (ярус `source`); Норильск в таблицу не входит. "
          f"«Наблюдённый» месяц: есть строки с покрытием окна ≥ {fnum(cfg['coverage'])} (список `config.months`). "
          + (f"Каталог записан при Z = {fnum(cfg['z'], 0)} (ярус «кандидаты»); записи яруса «надёжные» прошли и Z = "
             f"{fnum(acc['z_reliable'], 0)} (поле `acceptance_tier`)." if acc.get("z_reliable") is not None else
             "Ярус «надёжные» не определён."), ""]

    L += [f"### {n}.2. По месяцам", ""]
    code = NO_TABLE_CODE[gas]
    rows = []
    for y in YEARS:
        row = [y]
        for m in range(1, 13):
            k = f"{y}-{m:02d}"
            s = src[(src.year == y) & (src.month == m)]
            if k not in months_tab:
                cell = code
            elif k not in months_obs:
                cell = "н"
            else:
                q = int((s.in_quota == True).sum())  # noqa: E712
                cell = f"{len(s)} ({q})" if len(s) else "0"
            if neg_m.get(k):
                cell += "*" * neg_m[k]
            row.append(cell)
        rows.append(row)
    tot = ["всего"]
    for m in range(1, 13):
        s = src[src.month == m]
        tot.append(f"{len(s)} ({int((s.in_quota == True).sum())})")  # noqa: E712
    rows.append(tot)
    L += md_table(["год"] + list(MONTHS_RU), rows)
    no_tab = [k for y in YEARS for k in (f"{y}-{m:02d}" for m in range(1, 13)) if k not in months_tab]
    not_obs = sorted(months_tab - months_obs)
    legend = (f"В ячейке: записей (в квоте); «0» наблюдённый месяц без эпизодов; «н» таблица есть, строк с "
              f"покрытием нет ({', '.join(not_obs) if not_obs else 'таких месяцев нет'}); ")
    if gas == "NO2" and v3lib.ALGORITHM_VERSION == "3.3.0":
        legend += f"«×» таблица не получена, экспорт не прошёл по памяти GEE ({len(no_tab)}: {', '.join(no_tab)})"
    elif gas == "NO2":
        # причина отказа у новых слоёв своя (журнал очереди экспорта), раздел 5 сводки
        legend += (f"«×» таблица не получена, задание экспорта отказало ({len(no_tab)}: "
                   f"{', '.join(no_tab) or 'нет'}; причины в разделе 5)")
    else:
        legend += (f"«п» таблица пуста по построению: после ворот снега и угла Солнца ни одного пролёта "
                   f"({len(no_tab)} мес.)")
    if len(neg):
        legend += "; «*» отрицательное срабатывание нулевого контроля в этом месяце"
    L += ["", legend + ".", ""]

    # --- типы источников
    L += [f"### {n}.3. По типам источников", "",
          "Тип и объекты реестра берутся из каталога источников (`source_type_ru`, `object_name`, `objects`) "
          "по `source_id` записи; у неатрибутированного поля объекта реестра нет, имя поля это его координаты.", ""]
    fl = fields.copy()
    rows = []
    for t, cnt in fl.source_type_ru.value_counts().items():
        ids = set(fl.index[fl.source_type_ru == t])
        s = df[df.source_id.isin(ids)]
        rows.append([t, cnt, s.source_id.nunique(), len(s), int((s.category == "quota").sum()),
                     int((s.category == "undetermined").sum()), int((s.category == "norilsk").sum())])
    L += md_table(["тип поля", "полей в каталоге", "полей с эпизодами", "записей", "в квоте", "не опр.",
                   "Норильск"], rows)
    L += ["", "По положению и ярусу поля:", ""]
    rows = []
    for pos in ("inside_region", "buffer", "external_reference"):
        for tier in ("catalogue", "candidate"):
            ids = set(fl.index[(fl.position == pos) & (fl.tier == tier)])
            if not ids:
                continue
            s = df[df.source_id.isin(ids)]
            rows.append([POSITION_RU[pos], TIER_RU[tier], len(ids), s.source_id.nunique(), len(s),
                         int((s.category == "quota").sum())])
    L += md_table(["положение", "ярус", "полей", "с эпизодами", "записей", "в квоте"], rows)
    L += ["", "По признакам артефакта поля (`artefact_flags` каталога; у поля может быть несколько):", ""]
    rows = []
    for flag in ("water_ice", "high_sza", "terrain", None):
        if flag is None:
            ids = set(fl.index[[len(v or []) == 0 for v in fl.artefact_flags]])
            name = "без признаков"
        else:
            ids = set(fl.index[[flag in (v or []) for v in fl.artefact_flags]])
            name = ARTEFACT_RU[flag]
        s = df[df.source_id.isin(ids)]
        rows.append([name, len(ids), s.source_id.nunique(), len(s), int((s.category == "quota").sum())])
    L += md_table(["признак поля", "полей", "с эпизодами", "записей", "в квоте"], rows)

    per_src = df.groupby("source_id")
    lst = [(sid, sub) for sid, sub in per_src]
    lst.sort(key=lambda t: (-len(t[1]), t[0]))
    min_n = 2 if gas == "NO2" else 1
    sel = [(sid, sub) for sid, sub in lst if len(sub) >= min_n]
    L += ["", (f"Поля с двумя и более записями ({len(sel)} из {len(lst)}):" if min_n == 2
               else f"Все поля с записями ({len(sel)}):"), ""]
    rows = []
    for sid, sub in sel:
        p = fields.loc[sid]
        rows.append([sid, clean(p["object_name"]), p["source_type_ru"], POSITION_RU[p["position"]],
                     TIER_RU.get(p["tier"], p["tier"]), fint(p["area_km2"]), registry_text(p),
                     len(sub), int((sub.category == "quota").sum()), int((sub.acceptance_tier == "reliable").sum()),
                     ", ".join(sorted(sub.date))])
    L += md_table(["поле", "объект", "тип", "положение", "ярус поля", "площадь, км²", "объекты реестра", "записей",
                   "в квоте", "яруса «надёжные»", "даты"], rows)
    L += [""]

    # --- флаги
    L += [f"### {n}.4. По флагам", ""]
    parts = [("ярус источников", src)]
    ext = df[df.tier == "external_reference"]
    if len(ext):
        parts.append(("Норильск", ext))
    spec = [("fire_near", "пожар рядом: очаг FIRMS ближе 10 км от центроида группы или наветренный в 25 км; исключает из квоты"),
            ("aerosol_group", "аэрозоль в группе: индекс ≥ 1 по группе; исключает из квоты"),
            ("fire", "очаг FIRMS в 50 км в день пролёта или накануне; атрибут"),
            ("fire_near_field", "пожар рядом в центроиде поля; только для симметричного контроля"),
            ("aerosol", "аэрозоль по таблице (`aai_max_over` ≥ 1); атрибут"),
            ("edge", "край: группа у края полосы или у маски"),
            ("edge_swath", "у края полосы пролёта"),
            ("gap", "у маски внутри полосы"),
            ("low_coverage", "покрытие окна меньше половины")]
    rows = []
    for col, text in spec:
        row = [f"`{col}`", text]
        for _, s in parts:
            v = s[col]
            row.append(f"{int((v == True).sum())} / {int((v == False).sum())} / {int(v.isna().sum())}")  # noqa: E712
        rows.append(row)
    L += md_table(["флаг", "смысл"] + [f"{name} ({len(s)}): да / нет / не опр." for name, s in parts], rows)
    L += ["", "Категории карты:", ""]
    rows = []
    for cat in CATS:
        k = int((df.category == cat).sum())
        if k or cat != "fire_aerosol":
            if cat == "norilsk" and not k:
                continue
            share = "вне счёта" if cat == "norilsk" else fpct(k / len(src))
            rows.append([CAT_LABEL[cat], k, share])
    L += md_table(["категория", "записей", "доля"], rows)
    L += ["", f"Доля: от {len(src)} записей яруса источников; Норильск в долю не входит.", ""]

    # --- крупнейшие
    shared = d["shared"]
    L += [f"### {n}.5. Десять крупнейших по `z_rule`", ""]
    L += top_table(src, fields, "z_rule", shared)
    L += ["", f"### {n}.6. Десять крупнейших по `d_sum_mol` (интеграл аномалии, моль, не эмиссия)", ""]
    L += top_table(src, fields, "d_sum_mol", shared)
    if len(ext):
        L += ["", "Норильск (вне квоты, в таблицы выше не входит):", ""]
        rows = []
        for r in ext.sort_values("date").to_dict("records"):
            p = fields.loc[r["source_id"]]
            rows.append([r["date"], r["source_id"], clean(p["object_name"]), fnum(r["z_rule"]),
                         fint(r["d_sum_mol"]), fint(r["n_px"]), flags_text(r)])
        L += md_table(["дата", "поле", "объект", "z", "моль", "пикс.", "флаги"], rows)
    L += [""]

    # --- центроиды и общие группы
    dist = d["dist_km"]
    L += [f"### {n}.7. Центроиды в окнах и общие группы", "",
          f"- флаг `centroid_in_window`: {int((df.centroid_in_window == True).sum())} из {len(df)};"  # noqa: E712
          f" независимая проверка по полигонам каталога ({cfg['crs_metric']}): центроид группы в "
          f"{fint(cfg['window_km'])} км от своего поля у {int((dist <= cfg['window_km']).sum())} из {len(df)}, "
          f"наибольшее расстояние {fnum(dist.max())} км, медиана {fnum(dist.median())} км; внутри самого "
          f"полигона поля {int((dist == 0).sum())} из {len(df)}",
          f"- для сравнения, равномерная точка того же окна ({UNIFORM_N} точек на запись): медиана расстояния до "
          f"поля {fnum(d['uniform']['median_km'])} км, внутри полигона поля {fpct(d['uniform']['inside_share'])}; "
          f"медиана по категориям: "
          + ", ".join(f"{CAT_SHORT[k]} {fnum(v)} км" for k, v in dist.groupby(df.category).median().items()),
          f"- записи одного дня с центроидами групп ближе {fint(SAME_GROUP_KM)} км объединены в одну группу "
          f"(одиночная связь): наибольшее расстояние внутри объединённых {fnum(d['link_max'])} км, наименьшее "
          + (f"между разными группами одного дня {fnum(d['gap_min'])} км, поэтому счёт не зависит от порога "
             f"в этом промежутке" if math.isfinite(d['gap_min'])
             else "расстояние между разными группами одного дня не определено (таких пар нет), "
                  "поэтому порог разбиения на счёт не влияет"),
          f"- у источников каталога записей {len(src)}, различных групп {d['n_groups']['all']}; "
          f"в квоте записей {int((src.in_quota == True).sum())}, групп {d['n_groups']['quota']}", ""]  # noqa: E712
    multi = [c for c in d["clusters"] if len(c) > 1]
    if multi:
        rows = []
        for c in multi:
            sub = df.loc[c]
            dmax = max((km_between(a.group_lon_deg, a.group_lat_deg, b.group_lon_deg, b.group_lat_deg)
                        for a in sub.itertuples() for b in sub.itertuples()), default=0.0)
            rows.append([sub.date.iloc[0], ", ".join(f"{s} ({CAT_SHORT[k]})" for s, k in zip(sub.source_id, sub.category)),
                         ", ".join(fint(v) for v in sub.n_px), fnum(dmax)])
        L += md_table(["дата", "записи (квота)", "пикс. в группе", "расстояние между центроидами, км"], rows)
        note = ("Одна группа пикселей попадает в окна соседних полей (окно: поле и "
                f"{fint(cfg['window_km'])} км), и каждое поле получает свою запись; размер группы различается, "
                "потому что группа ищется внутри окна.")
        if any(df.loc[c].source_id.duplicated().any() for c in multi):
            note += " Две записи одного поля в один день: два соседних пролёта."
        L += ["", note, ""]
    return L


# ---------------------------------------------------------------- числа сводки после пересборки 2026-09-26

def z_text_of(c: dict) -> str:
    """Z ярусов приёмки для таблицы итога (правило сборки tiers-2026-10-11, `config.acceptance`)."""
    acc = c.get("acceptance")
    if not acc:
        return f"{fnum(c['z'], 0)}: ярусы не определялись (сборка без перебора Z)"

    def z(v: float | None) -> str:
        return "нет" if v is None else fnum(v, 0)

    if acc.get("coincide"):
        return f"надёжные и кандидаты {z(acc['z_reliable'])} (ярусы совпадают)"
    return (f"надёжные {z(acc['z_reliable'])}, кандидаты {z(acc['z_candidate'])}, каталог при {fnum(c['z'], 0)}"
            + ("; единого порога нет" if not acc.get("single_threshold") else ""))


def tiers_cell(c: dict, df: pd.DataFrame) -> str:
    """Записи у источников каталога по ярусам приёмки: «надёжные (события, в квоте) / только кандидаты (...)».
    Счёт по полю `acceptance_tier` записей (шов с `config.acceptance.catalog` проверен в load_episodes)."""
    acc = c.get("acceptance")
    if not acc:
        return "нет"
    p = acc["catalog"]["episodes"]
    return (f"{p['records']['reliable']} ({p['events']['reliable']}, {p['events_quota']['reliable']}) / "
            f"{p['records']['candidate']} ({p['events']['candidate']}, {p['events_quota']['candidate']})")


def tier_share_cell(c: dict) -> str:
    """Доля ложных в квоте по строке допуска у обоих ярусов с интервалом."""
    acc = c.get("acceptance")
    if not acc:
        return "нет"
    key = acc["gate_share"]
    out = []
    for t in ("reliable", "candidate"):
        b = acc.get(t)
        if b is None:
            out.append(f"{ACC_RU[t]}: нет яруса")
            continue
        out.append(f"{ACC_RU[t]} (Z {fnum(b['z'], 0)}): {b['negatives_quota'] if acc['gate'] == 'group' else b['negatives_quota_field']}"
                   f" / {b['positives_quota'] if acc['gate'] == 'group' else b['positives_quota_field']}; "
                   f"{fpct(b[key])} ({fci_opt(b[key + '_lo'], b[key + '_hi'])})")
    return "; ".join(out) + f" (строка `{acc['gate']}`)"


def fci_opt(lo: float | None, hi: float | None) -> str:
    """Интервал долей или «нет», если доля не определена (квота не определена ни у одного события)."""
    return "нет" if lo is None or hi is None else fci(lo, hi)


def fnum_opt(v: float | None, nd: int = 1) -> str:
    return "нет" if v is None else fnum(v, nd)


def fshare(k: int, n: int, nd: int = 2) -> str:
    """Доля k из n в процентах с nd знаками; при n = 0 «нет»."""
    return "нет" if not n else f"{fnum(100 * k / n, nd)} %"


def span(values: list[float], nd: int = 0) -> str:
    """Диапазон «a-b» по списку значений; пустой список даёт «нет», равные концы одно число."""
    if not values:
        return "нет"
    fmt = fint if nd == 0 else (lambda v: fnum(v, nd))
    lo, hi = min(values), max(values)
    return fmt(lo) if lo == hi else f"{fmt(lo)}-{fmt(hi)}"


def fmedian(s: pd.Series) -> str:
    """Медиана ряда или «нет», если значений нет (пустая категория)."""
    s = s.dropna()
    return "нет" if s.empty else fnum(s.median())


def min_clean_effect(gas: str, cfg: dict, df: pd.DataFrame, full: pd.DataFrame) -> dict:
    """Какие записи правила снял порог `n_clean`: повтор правила сборки с порогом и без него.

    Те же функции, что у сборки (`cal.eligible`, `cal.drop_low_clean`, `cal.add_z`,
    `cal.candidate_mask`), на тех же строках (`rows_stats`, заплатки приложены). Нормировка идёт
    внутри групп `config.norm_keys`, поэтому порог меняет z только в группах, где он снял хоть
    одну строку, и правило повторяется только в них. Шов: в этих группах кандидаты при пороге
    сборки обязаны совпасть с записями каталога (пара источник и пролёт), иначе повтор не тот,
    что у сборки, и сводка останавливается. Возвращает записи, которые порог снял (`gone`) и
    добавил сдвигом z соседних строк (`new`), месяцы, где он снял все строки с покрытием
    (из `config.min_clean_dropped`), и наименьшее `n_clean` у записей каталога.
    """
    mc = cal.catalog_min_clean(cfg)
    by_month = (cfg.get("min_clean_dropped") or {}).get("by_month") or []
    out = {"min_clean": mc, "gone": [], "new": [],
           "months_emptied": [r for r in by_month
                              if r["rows_eligible"] and r["dropped_eligible"] == r["rows_eligible"]],
           "catalog_min_n_clean": int(df.n_clean.min()) if len(df) else None}
    if mc <= 0:
        return out
    keys = tuple(cfg["norm_keys"])
    base = cal.eligible(full, cfg["coverage"])
    low = ~(base["n_clean"] >= mc)
    hit = low.groupby([base[k] for k in keys]).transform("any").to_numpy(bool)
    sub = base[hit].reset_index(drop=True)
    if not len(sub):
        return out

    def cands(rows: pd.DataFrame) -> dict[tuple[str, str], dict]:
        with warnings.catch_warnings():
            # медиана меры без значений во всей группе (m4 при n_over = 0 весь месяц источника):
            # z такая группа не получает, как и у сборки; предупреждение numpy здесь ожидаемо
            warnings.filterwarnings("ignore", message="Mean of empty slice", category=RuntimeWarning)
            z = cal.add_z(rows, cfg["min_rows"], keys=keys)
        m = cal.candidate_mask(z, cfg["rule_measure"], cfg["z"], cfg["c"], cfg["a"])
        return {(str(r["source_id"]), str(r["orbit"])): r for r in z[m].to_dict("records")}

    at_zero = cands(sub)
    at_thr = cands(cal.drop_low_clean(sub, mc))
    groups = set(sub[list(keys)].itertuples(index=False, name=None))
    in_groups = [tuple(v) in groups for v in df[list(keys)].itertuples(index=False, name=None)]
    cat = {(str(s), str(o)) for s, o in zip(df.source_id[in_groups], df.orbit[in_groups])}
    if set(at_thr) != cat:
        raise RuntimeError(f"{gas}: повтор правила при пороге n_clean ≥ {mc} в затронутых группах не равен "
                           f"каталогу: лишние {sorted(set(at_thr) - cat)[:3]}, нет {sorted(cat - set(at_thr))[:3]}")

    def rec(r: dict) -> dict:
        return {"source_id": str(r["source_id"]), "orbit": str(r["orbit"]), "date": str(r["date"])[:10],
                "n_clean": int(r["n_clean"]), "external": bool(r["norilsk"])}

    out["gone"] = sorted((rec(at_zero[k]) for k in set(at_zero) - set(at_thr)),
                         key=lambda r: (r["date"], r["orbit"], r["source_id"]))
    out["new"] = sorted((rec(at_thr[k]) for k in set(at_thr) - set(at_zero)),
                        key=lambda r: (r["date"], r["orbit"], r["source_id"]))
    return out


def events_summary(gas: str, df: pd.DataFrame, cfg: dict) -> dict:
    """События по годам и в сумме той же функцией, что у сборки (`episodes_build.events_by_year`).

    Шов: счёт по `event_id` записей каталога обязан совпасть с `config.events` сборки (событий,
    в квоте, вне квоты, не определено; события эталона отдельно). Сборка подключается лениво:
    она сама лениво подключает `episodes_downwind`, а тот импортирует этот модуль.
    """
    import episodes_build as build  # noqa: PLC0415

    ev = cfg.get("events")
    if not ev:
        raise RuntimeError(f"{gas}: в config нет блока events: каталог собран до решения архитектора "
                           "2026-09-26 (квота по событиям), его нужно пересобрать")
    by_year = build.events_by_year(df[df.tier == "source"].to_dict("records"), list(YEARS))
    n = sum(v[0] for v in by_year.values())
    q = sum(v[1] for v in by_year.values())
    u = sum(v[2] for v in by_year.values())
    got = {"events": n, "events_quota": q, "events_not_quota": n - q - u, "events_quota_undetermined": u,
           "events_external_reference": int(df.loc[df.tier == "external_reference", "event_id"].nunique())}
    bad = {k: (v, ev.get(k)) for k, v in got.items() if v != ev.get(k)}
    if bad:
        raise RuntimeError(f"{gas}: счёт событий по записям расходится с config.events (записи, config): {bad}")
    return {"by_year": by_year, **got}


def downwind_kinds(gas: str, df: pd.DataFrame, fields: gpd.GeoDataFrame, cfg: dict) -> dict:
    """Положение по ветру по видам записи функцией сборки (`episodes_build.downwind_summary`).

    Вид записи: «эпизод источника» у поля с объектом (`source_type` каталога источников не
    `unattributed`), «кратковременный шлейф в окне поля» у поля без объекта, эталон Норильск
    отдельно (`episodes_build.record_kind`). Шов: записей с посчитанным смещением и из них без
    ветра столько же, сколько в `config.downwind` сборки.
    """
    import episodes_build as build  # noqa: PLC0415  лениво, см. events_summary

    dw = cfg.get("downwind")
    if not dw:
        raise RuntimeError(f"{gas}: в config нет блока downwind: каталог собран до решения архитектора "
                           "2026-09-26 (положение по ветру), его нужно пересобрать")
    recs = []
    for r in df.to_dict("records"):
        # пустые ячейки CSV приходят как NaN, а функция сборки отличает «нет значения» по None
        r = {k: (None if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()}
        r["_source_type"] = fields.at[r["source_id"], "source_type"]
        recs.append(r)
    done = sum(r["downwind_offset_km"] is not None for r in recs)
    no_wind = sum(r["downwind_offset_km"] is not None and r["downwind_cos"] is None for r in recs)
    if (done, no_wind) != (dw["done"], dw["no_wind"]):
        raise RuntimeError(f"{gas}: положение по ветру: записей со смещением {done}, без ветра {no_wind}, "
                           f"а в config.downwind {dw['done']} и {dw['no_wind']}")
    rows = {r["kind"]: r for r in build.downwind_summary(recs)}
    return {"source": rows[build.KIND_SOURCE], "plume": rows[build.KIND_PLUME],
            "reference": rows[build.KIND_REFERENCE], "kind_source": build.KIND_SOURCE,
            "kind_plume": build.KIND_PLUME, "unattributed": build.UNATTRIBUTED}


def aai_patch_info(data: dict) -> dict:
    """Заплатки индекса аэрозоля: `config.aai_patch` каталогов против `aai_patch_summary.json`.

    Шов: месяцы и число заполненных ячеек у сборки и в итоге досчёта совпадают, у каждого месяца
    досчёта статус `ok`. Из итога берутся расхождения `n_over` по строкам (`n_over_mismatch`),
    пустые ячейки после склейки (`empty_after`) и ячейки, где и досчёт дал метку −999
    (`filled_none`: индекс замаскирован в самом продукте).
    """
    per = {g: sorted((p["month"], int(p["filled"])) for p in data[g]["gj"]["config"].get("aai_patch") or [])
           for g in GASES}
    out = {"per_gas": per, "summary": False}
    if not any(per.values()):
        return out
    months = json.loads((EP / "aai_patch_summary.json").read_text(encoding="utf-8"))["months"]
    got = {g: sorted((k.split()[1], int(v["filled"])) for k, v in months.items() if k.split()[0] == g)
           for g in GASES}
    if got != per:
        raise RuntimeError(f"заплатки индекса аэрозоля: config каталогов {per} расходится с "
                           f"aai_patch_summary.json {got}")
    bad = sorted(k for k, v in months.items() if v.get("status") != "ok")
    if bad:
        raise RuntimeError(f"aai_patch_summary.json: месяцы досчёта не в статусе ok: {bad}")
    out.update(summary=True,
               mismatch=sum(int(v["n_over_mismatch"]) for v in months.values()),
               empty_after=sum(int(v["empty_after"]) for v in months.values()),
               filled_none={g: sum(int(v["filled_none"]) for k, v in months.items() if k.split()[0] == g)
                            for g in GASES})
    return out


def product_break_info() -> dict:
    """Пометка шва продукта SO₂ в каталоге источников (`mark_product_versions.py`, решение 2026-09-26, п. 5)."""
    src = json.loads((CAT / f"sources_SO2_{PERIOD}.geojson").read_text(encoding="utf-8"))
    note = src.get("product_break") or ""
    m = re.search(r"processor (\S+) from (\d{4}-\d{2}-\d{2});.*comparable (\d{4})-(\d{4})", note)
    if not m:
        raise RuntimeError(f"sources_SO2_{PERIOD}.geojson: пометки шва продукта `product_break` нет или она "
                           f"не разбирается ({note!r}); её пишет mark_product_versions.py")
    return {"version": m.group(1), "date": m.group(2), "years": (int(m.group(3)), int(m.group(4)))}


def tile_scale_info(data: dict) -> dict | None:
    """tileScale таблиц этой сборки по журналу дозаписи в свойства ассетов (`backfill_tile_scale.log`).

    Таблица `rows_{gas}_{yyyy}_{mm}.csv` выгружена из ассета `{gas}_{yyyy}_{mm}`. Без журнала None;
    иначе число таблиц сборки, из них с записанным tileScale, и записанные значения.
    """
    path = EP / "backfill_tile_scale.log"
    if not path.exists():
        return None
    done = {}
    for ln in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"\s*((?:NO2|SO2)_\d{4}_\d{2}): tile_scale = (\d+) записано", ln)
        if m:
            done[m.group(1)] = int(m.group(2))
    names = [f"{g}_{month_of(f).replace('-', '_')}" for g in GASES for f in data[g]["gj"]["config"]["files"]]
    return {"tables": len(names), "recorded": sum(nm in done for nm in names),
            "values": sorted({done[nm] for nm in names if nm in done})}


def export_failures() -> dict[tuple[str, str], str]:
    """Причины отказа заданий экспорта таблиц по журналу очереди (`export_state.json` папки эпизодов):
    (газ, «yyyy-mm») -> сообщение GEE. Нет файла: пусто (у 3.3.0 причины описаны в `rule_final`)."""
    path = EP / "export_state.json"
    if not path.exists():
        return {}
    out: dict[tuple[str, str], str] = {}
    for f in json.loads(path.read_text(encoding="utf-8")).get("failed") or []:
        # запись [газ, год, месяц, сообщение] или у части месяца [газ, год, месяц, k, N, сообщение]
        out[(str(f[0]), f"{int(f[1])}-{int(f[2]):02d}")] = clean(f[-1]) if len(f) > 3 else ""
    return out


def known_events_info(data: dict) -> dict | None:
    """Черновик задачи 4.1 (`top_episodes_known_events.json`): по какому каталогу он собран и что из
    его записей осталось в каталогах этой сборки (по `episode_id`).

    Перечень, собранный на слоях другой версии, по `episode_id` не сопоставляется: номера полей при
    пересегментации назначены заново, совпавший id может быть другим полигоном. Перенос идёт по газу,
    пролёту, времени и координатам группы (решение архитектора 2026-09-30, п. 8); здесь только пометка.
    """
    path = EP / "top_episodes_known_events.json"
    if not path.exists():
        return None
    ke = json.loads(path.read_text(encoding="utf-8"))
    run_ids = (ke.get("selection") or {}).get("run_id") or {}
    layers = sorted({str(e.get("algorithm_version") or "3.3.0") for e in ke.get("episodes") or []})
    other = any(v != data[g]["gj"]["config"].get("algorithm_version") for g in GASES for v in layers)
    out = {"status": ke.get("status") or "статус не указан", "per_gas": {}, "layers": layers, "other_layers": other,
           "carry_over": carry_over_info(data)}
    for g in GASES:
        ids = {e["episode_id"] for e in ke.get("episodes") or [] if e.get("gas") == g}
        out["per_gas"][g] = {"n": len(ids), "kept": None if other else len(ids & set(data[g]["df"].episode_id)),
                             "same_run": list(run_ids.get(g) or []) == [data[g]["gj"]["config"]["run_id"]]}
    return out


def carry_over_info(data: dict) -> dict | None:
    """Итог переноса перечня (episodes_carry_over.py, `carry_over_{PERIOD}.json` в папке эпизодов): числа по статусам
    и газам и признак current, что перенос сделан на каталогах этой сборки (run_id каталогов эпизодов совпадают).
    Ревью Астры 2026-10-10, P2 №12: сводка утверждала, что перенос не выполнен, хотя результат был. None, если
    файла нет."""
    path = EP / f"carry_over_{PERIOD}.json"
    if not path.exists():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    run_ids = {g: (doc.get("new_catalog") or {}).get(g, {}).get("run_id") for g in GASES}
    summ = doc.get("summary") or {}
    return {"file": path.name, "records": summ.get("records"), "by_status": summ.get("by_status") or {},
            "by_gas": summ.get("by_gas") or {}, "run_ids": run_ids,
            "by_tier": summ.get("by_new_acceptance_tier") or {},
            "current": all(run_ids[g] == data[g]["gj"]["config"].get("run_id") for g in GASES)}


def probe_days() -> dict[str, dict]:
    """Дни, разобранные пробой WP8 (`so2_aai_probe.json`, блок `same_day`): день -> целевой пролёт и поле."""
    path = EP / "so2_aai_probe.json"
    if not path.exists():
        return {}
    sd = json.loads(path.read_text(encoding="utf-8")).get("same_day") or {}
    return (sd.get("config") or {}).get("days") or {}


def undetermined_text(df: pd.DataFrame) -> str:
    """Записи яруса источников с неопределённой квотой и чего не хватает по полям самой записи."""
    parts = []
    und = df[(df.tier == "source") & (df.category == "undetermined")].sort_values(["date", "source_id"])
    for r in und.to_dict("records"):
        why = []
        if r["aerosol_group"] is None:
            why.append("нет индекса аэрозоля по группе")
        if r["fire_near"] is None:
            why.append("не определён пожар рядом")
        if r["aerosol"] is None:
            aai = r["aai_max_over"]
            why.append("в таблице пустая ячейка индекса" if pd.isna(aai) else
                       "в таблице −999 при пикселях выше порога" if aai <= cal.AAI_NONE else
                       "табличный индекс не прочитан")
        parts.append(f"{r['source_id']} {r['date']} ({', '.join(why) or 'причина по полям записи не видна'})")
    return "; ".join(parts)


def summary_md(data: dict) -> str:
    # события: счёт по event_id записей сверен с config.events сборки (решение 2026-09-26, п. 3)
    evs = {g: events_summary(g, data[g]["df"], data[g]["gj"]["config"]) for g in GASES}
    link = sorted({fnum(data[g]["gj"]["config"]["events"]["link_km"], 0) for g in GASES})
    L = ["# Эпизоды NO₂ и SO₂ за 2019-2025: сводка и карты", "",
         f"**Дата сводки:** {date.today().isoformat()}. **Задача:** 5.2 change `no2-so2-episodes`. "
         "**Сборка:** `python src/py/v3/episodes_map.py` (без GEE). **Числа:** сняты скриптом из "
         "`episodes_{NO2,SO2}_2019-2025.csv` и `.geojson` (блоки `config`, в том числе `config.events`, "
         f"`null_control`, `expected_events`), `docs/v3/{CAT.name}/sources_{{NO2,SO2}}_2019-2025.geojson` (поля и пометка "
         "шва продукта SO₂), месячных таблиц `rows_{газ}_{год}_{мес}.csv` с заплатками индекса аэрозоля (неизвестный "
         "индекс и повтор правила без порога `n_clean`), `aai_patch_summary.json`, `so2_aai_probe.json`, "
         "`backfill_tile_scale.log` и `top_episodes_known_events.json`; ход работ и решения архитектора в "
         "`rule_final_2019-2025.md`.",
         "",
         "Эпизод здесь: запись «источник × пролёт», прошедшая правило. Событие: записи одного пролёта с "
         f"центроидами групп не дальше {' / '.join(link)} км; событие в квоте, только если в квоте все его записи "
         "(решение архитектора 2026-09-26, п. 3). Квота, нулевой контроль, доли ложных, экстраполяция и перебор Z "
         "считаются по событиям, число записей дано рядом. Ни одно число сводки не оценка выброса: "
         "`d_sum_mol` означает интеграл аномалии над устойчивым месячным уровнем по группе пикселей (CLAUDE.md §3.1). "
         "Перечень ожиданий `expected_events.json` не ground truth. Доли ложных: отрицательные / положительные "
         "события при том же правиле (у отрицательной стороны событие: записи одного пролёта с пересекающимися "
         "окнами полей), интервал точный пуассоновский 95 %; это нижняя граница доли не-эпизодов, а не FDR.",
         "", "## 1. Итог", ""]
    n, s = data["NO2"], data["SO2"]

    def col(gas: str, d: dict) -> dict:
        c, ee = d["gj"]["config"], d["gj"]["expected_events"]
        ev = c["events"]    # нулевой контроль и квота по событиям (решение 2026-09-26, п. 3)
        und = lambda a, b: f", не опр. {a} / {b}" if (a or b) else ""  # noqa: E731
        ext = ("нет" if ev["events_quota_ext_lo"] is None else
               f"{fnum(ev['events_quota_ext_lo'])}-{fnum(ev['events_quota_ext_hi'])}")
        return {
            "rule": f"`{c['rule']}`",
            "run": f"`{c['run_id']}`",
            "prov": f"`{c['params_hash'][:8]}` / `{c['config_id']}` / {c['algorithm_version']}",
            "months": f"{len(c['files'])} / {c['months_observed']} / {c['months_period']}",
            "rows": f"{fint(c['rows_total'])} / {fint(c['rows_eligible'])}",
            "src": f"{c['sources_total']} / {fint(c['orbits_total'])}",
            "ep": f"{c['episodes']}",
            "ep_src": f"{c['episodes_sources']} / {c['episodes_days']} / {c['episodes_max_per_day']}",
            "events": f"**{ev['events']}**",
            "quota": (f"**{ev['events_quota']}** / {ev['events_not_quota']} / "
                      f"{ev['events_quota_undetermined']}"),
            "quota_rec": f"{c['episodes_quota']} / {c['episodes_not_quota']} / {c['episodes_quota_undetermined']}",
            "ext": f"{ext} (цель {c['quota_target'][0]}-{c['quota_target'][1]})",
            "neg": f"{ev['negatives']}; {fpct(ev['false_share'])} ({fci_opt(ev['false_share_lo'], ev['false_share_hi'])})",
            "neg_group": (f"{ev['positives_quota']} / {ev['negatives_quota']}; {fpct(ev['false_share_quota'])} "
                          f"({fci_opt(ev['false_share_quota_lo'], ev['false_share_quota_hi'])})"
                          + und(ev["quota_undetermined_positives"], ev["quota_undetermined_negatives"])),
            "neg_field": (f"{ev['positives_quota_field']} / {ev['negatives_quota_field']}; "
                          f"{fpct(ev['false_share_quota_field'])} "
                          f"({fci_opt(ev['false_share_quota_field_lo'], ev['false_share_quota_field_hi'])})"
                          + und(ev["quota_field_undetermined_positives"], ev["quota_field_undetermined_negatives"])),
            "z": z_text_of(c),
            "tiers": tiers_cell(c, d["df"]),
            "tier_share": tier_share_cell(c),
            "nor": f"{c['external_reference']} / {evs[gas]['events_external_reference']}",
            "ee": f"{ee['n_hit']} ожид. / {ee['n_rows_hit']} зап. (из {ee['n_positive']} «всплесков» и «ростов»)",
            "aer": (f"{fint(d['aer_unknown'])} из {fint(d['aer_eligible'])} "
                    f"({fpct(d['aer_unknown'] / d['aer_eligible']) if d['aer_eligible'] else 'нет'})"),
        }

    a, b = col("NO2", n), col("SO2", s)
    # подпись строк правила: при пороге n_clean сборки (config.min_clean) он назван, при 0 прежняя
    thr = {cal.catalog_min_clean(data[g]["gj"]["config"]) for g in GASES}
    rows_label = "строк таблицы / с покрытием ≥ 0,5"
    if thr != {0}:
        rows_label += f" и `n_clean ≥ {thr.pop()}`" if len(thr) == 1 else " и порогом `n_clean` сборки"
    rows = [
        ["правило (Z каталога)", a["rule"], b["rule"]],
        ["Z ярусов приёмки", a["z"], b["z"]],
        ["записей у источников каталога: надёжные / только кандидаты (события, в квоте)", a["tiers"], b["tiers"]],
        ["доля ложных в квоте по ярусам: отр. / пол. события; доля (95 %)", a["tier_share"], b["tier_share"]],
        ["run_id", a["run"], b["run"]],
        ["params_hash / config_id / версия", a["prov"], b["prov"]],
        ["месяцев: с таблицей / наблюдённых / в периоде", a["months"], b["months"]],
        [rows_label, a["rows"], b["rows"]],
        ["источников / пролётов", a["src"], b["src"]],
        ["записей (кандидатов) у источников каталога", a["ep"], b["ep"]],
        ["источников с записями / дней / наибольшее записей в день", a["ep_src"], b["ep_src"]],
        [f"**событий** у источников каталога (записи одного пролёта, центроиды групп ≤ {' / '.join(link)} км)",
         a["events"], b["events"]],
        ["событий в квоте / вне квоты / не определено", a["quota"], b["quota"]],
        ["записей в квоте / вне квоты / не определено (справочно)", a["quota_rec"], b["quota_rec"]],
        ["экстраполяция событий в квоте на 84 месяца", a["ext"], b["ext"]],
        ["отрицательных событий (нулевой контроль); доля ложных, все", a["neg"], b["neg"]],
        ["в квоте по точке группы (как в каталоге): пол. / отр. события; доля", a["neg_group"], b["neg_group"]],
        ["в квоте по точке поля (симметрично): пол. / отр. события; доля", a["neg_field"], b["neg_field"]],
        ["Норильск, вне квоты: записей / событий", a["nor"], b["nor"]],
        ["совпадения с перечнем ожиданий (50 км, ±3 дня)", a["ee"], b["ee"]],
        ["строк правила с неизвестным табличным индексом аэрозоля (после заплатки)", a["aer"], b["aer"]],
    ]
    L += md_table(["показатель", "NO₂", "SO₂"], rows)
    if v3lib.ALGORITHM_VERSION == "3.3.0":
        z_text = ("Допуск Z по событиям (решение архитектора 2026-09-26, п. 3): NO₂ по симметричной доле ложных "
                  "(решение 2026-09-24); SO₂ выпущен при Z = 18 с признанием, что цель 30-100 недостижима "
                  "(`rule_final_2019-2025.md` §5 и §9).")
    else:
        # правило приёмки 2026-10-11: два яруса вместо совместного условия «30-100 и доля ложных не больше 5 %»
        accs = {g: data[g]["gj"]["config"].get("acceptance") or {} for g in GASES}
        status = "; ".join(f"{GAS_RU[g]} " + ("ярусы совпадают" if a.get("coincide") else
                                               "единого порога нет" if not a.get("single_threshold") else
                                               "ярусы различаются") for g, a in accs.items())
        gates = sorted({a.get("gate") for a in accs.values() if a})
        z_text = ("Правило приёмки эпизодов `tiers-2026-10-11` (решение архитектора 2026-10-11, `docs/DNA_v3_interview.md`, "
                  "последняя запись, п. 1) вместо совместного условия «30-100 событий в квоте и доля ложных не больше 5 %»: "
                  "ярус «надёжные» при наименьшем Z сетки с долей ложных в квоте не больше 5 % (строка контроля "
                  + ", ".join(f"`{x}`" for x in gates)
                  + "), ярус «кандидаты» при наибольшем Z сетки, не строже надёжных, с не меньше чем 30 событиями в квоте; "
                  "каталог записан при Z кандидатов, ярус каждой записи в поле `acceptance_tier`. Итог: " + status
                  + ". Разделы «Ярусы» в `episodes_{NO2,SO2}_2019-2025.md`.")
    L += ["", z_text + " Перебор Z (события; в скобках записи):", ""]
    for gas in GASES:
        c = data[gas]["gj"]["config"]
        acc = c.get("acceptance") or {}
        by_events = all(r.get("unit") == "events" for r in c["z_sweep"]["rows"])
        rows = []
        for r in c["z_sweep"]["rows"]:
            rec = r.get("records") or {}
            mark = " и ".join(ACC_RU[t] for t, k in (("reliable", "z_reliable"), ("candidate", "z_candidate"))
                              if acc.get(k) is not None and float(acc[k]) == float(r["z"]))
            rows.append([fnum(r["z"], 0) + (" (каталог)" if r["z"] == c["z"] else ""),
                         f"{r['episodes']}" + (f" ({rec['episodes']})" if "episodes" in rec else ""),
                         f"{r['episodes_quota']}" + (f" ({rec['episodes_quota']})" if "episodes_quota" in rec else "")
                         + (f", не опр. {r['episodes_quota_undetermined']}" if r["episodes_quota_undetermined"] else ""),
                         r["negatives"], fpct(r["false_share_quota"]), fpct(r["false_share_quota_field"]),
                         f"{fnum_opt(r['quota_ext_lo'])}-{fnum_opt(r['quota_ext_hi'])}", mark or "нет"])
        unit = "событий" if by_events else "записей"
        L += ([] if L[-1] == "" else [""]) + [f"{GAS_RU[gas]}:", ""]
        L += md_table(["Z", unit, "в квоте", "отрицательных", "доля ложных, точка группы",
                       "доля ложных, симметрично", "на 7 лет (в квоте)", "ярус"], rows)
    nc = data["NO2"]["gj"]["null_control"]
    if nc.get("rows"):
        L += ["", "Отрицательные срабатывания NO₂ (группы у отрицательной стороны нет, признаки сняты в центроиде поля):", ""]
        rows = [[r["date"], r["source_id"], clean(r["source_name"]), POSITION_RU[r["position"]],
                 fnum(r["z_rule"]), "да" if r["in_quota"] else "нет"] for r in nc["rows"]]
        L += md_table(["дата", "поле", "имя", "положение", "z", "в квоте"], rows)
    ee = data["NO2"]["gj"]["expected_events"]
    cov = "; ".join(f"{k}: {', '.join(v)}" for k, v in ee["covered"].items())
    soft = "; ".join(f"{k}: {', '.join(v)}" for k, v in ee["covered_soft"].items())
    ndf = data["NO2"]["df"]
    hit_cats = []
    for v in list(ee["covered"].values()) + list(ee["covered_soft"].values()):
        for s in v:
            sid, day = s.split()
            hit_cats += [CAT_LABEL[k] for k in ndf.category[(ndf.source_id == sid) & (ndf.date == day)]]
    s_hits = data["SO2"]["gj"]["expected_events"]["n_hit"]
    L += ([] if L[-1] == "" else [""]) + [
        f"Совпадения с перечнем ожиданий NO₂: {cov or 'нет'}; при 100 км для условных координат: {soft or 'нет'}. "
        f"Категории совпавших записей: {', '.join(sorted(set(hit_cats))) or 'нет'}. "
        f"У SO₂ совпадений {'нет' if not s_hits else s_hits}.", ""]

    L += ["## 2. Карты", "",
          "![Эпизоды NO₂ 2019-2025](fig_episodes_NO2_2019-2025.png)", "",
          "![Эпизоды SO₂ 2019-2025](fig_episodes_SO2_2019-2025.png)", "",
          "Файлы: `fig_episodes_NO2_2019-2025.png` и `.svg`, `fig_episodes_SO2_2019-2025.png` и `.svg` (PNG 300 dpi). "
          "Точка: центроид группы пикселей записи (`group_lon_deg`, `group_lat_deg`). Цвет: синий в квоте, оранжевый "
          "вне квоты по пожару рядом (`fire_near`), зелёный вне квоты по аэрозолю в группе (`aerosol_group`), "
          "половинки круга оба флага, серый квота не определена; чёрная звезда Норильск (эталон вне квоты). Размер: "
          "класс `d_sum_mol`, границы классов свои у каждого газа (интеграл SO₂ на порядок больше). Контуры: поля "
          "каталога источников (уровень `field`, оба яруса). Подложка локальная, без тайлов: граница равнины, область "
          "расчёта (равнина и 300 км, буфер восстановлен локально и отличается от геодезического буфера GEE порядка "
          "процента), границы субъектов GAUL 2015 (Таймырский и Эвенкийский округа слиты с Красноярским краем), "
          "реки HydroSHEDS с расходом больше 250 м³/с (слой обрезан рамкой запроса вокруг равнины). Проекция: "
          "равновеликая коническая Альберса, осевой меридиан 76° в. д.", "",
          "Записи соседних полей с общей группой пикселей в один день рисуются одна поверх другой (раздел о "
          "центроидах у каждого газа); число точек на карте поэтому меньше числа записей в легенде.", ""]

    for i, gas in enumerate(GASES, 3):
        L += gas_section(i, gas, data[gas])

    # --- ограничения: числа из файлов этой сборки, решения архитектора 2026-09-26
    cfg_n, cfg_s = data["NO2"]["gj"]["config"], data["SO2"]["gj"]["config"]
    no_tab = {g: [k for y in YEARS for k in (f"{y}-{m:02d}" for m in range(1, 13))
                  if k not in {month_of(f) for f in data[g]["gj"]["config"]["files"]}] for g in GASES}
    so2_winter = ", ".join(no_tab["SO2"])
    # формулировка «ноябрь-февраль и март 2021» проверяется по данным, а не принимается на веру
    odd = [k for k in no_tab["SO2"] if int(k[5:]) not in (11, 12, 1, 2) and k != "2021-03"]
    if odd:
        raise RuntimeError(f"SO2: месяцы без таблицы вне зимы: {odd}")
    sec = {g: 3 + i for i, g in enumerate(GASES)}    # номер раздела газа (gas_section)

    # 1. месяцы NO₂ без таблиц: вариант (а) принят 2026-09-26 (rule_final_2019-2025.md §7)
    n24 = [MONTHS_FULL[int(k[5:]) - 1] for k in no_tab["NO2"] if k.startswith("2024")]
    ev24 = evs["NO2"]["by_year"].get(2024, (0, 0, 0))
    if v3lib.ALGORITHM_VERSION == "3.3.0":
        b_months = (f"- **{len(no_tab['NO2'])} месяцев NO₂ без таблиц, пробел принят:** {', '.join(no_tab['NO2']) or 'нет'}. "
                    "Экспорт не прошёл по памяти GEE ни при tileScale 4, ни при 16, половинки месяца тоже не прошли "
                    "(`rule_final_2019-2025.md` §7). Архитектор 2026-09-26 принял вариант (а): месяцы остаются "
                    f"пробелом, каталог NO₂ стоит на {len(cfg_n['files'])} месяцах с таблицей, "
                    f"{cfg_n['months_observed']} наблюдённых. "
                    + (f"2024 год недопредставлен: нет таблиц за {', '.join(n24)}, событий за год {ev24[0]}, в квоте "
                       f"{ev24[1]}. " if n24 else "")
                    + "Экстраполяция квоты учитывает только наблюдённые месяцы; ожидания из этих месяцев не проверены.")
    elif not no_tab["NO2"]:
        b_months = (f"- **Месяцы NO₂ без таблиц: нет** (слои {v3lib.ALGORITHM_VERSION}): таблицы есть за все "
                    f"{len(cfg_n['files'])} месяцев периода, наблюдённых {cfg_n['months_observed']}.")
    else:
        # пробел семи месяцев принят для таблиц 3.3.0 и на новую выгрузку не переносится (ревью
        # layers_v340_review2.md): месяцы и причины отказа объявляются здесь, решение за архитектором
        fails = export_failures()
        why = "; ".join(f"{k} ({fails.get(('NO2', k)) or 'причина в журнале экспорта не записана'})"
                        for k in no_tab["NO2"])
        b_months = (f"- **{len(no_tab['NO2'])} месяцев NO₂ без таблиц** (слои {v3lib.ALGORITHM_VERSION}): {why}. "
                    "Решение архитектора 2026-09-26 о пробеле (вариант (а), `rule_final_2019-2025.md` §7) относится к "
                    "таблицам 3.3.0 и на эту выгрузку не переносится: пробел ждёт решения. Каталог NO₂ стоит на "
                    f"{len(cfg_n['files'])} месяцах с таблицей, {cfg_n['months_observed']} наблюдённых. "
                    + (f"За 2024 год нет таблиц за {', '.join(n24)}, событий за год {ev24[0]}, в квоте {ev24[1]}. "
                       if n24 else "")
                    + "Экстраполяция квоты учитывает только наблюдённые месяцы; ожидания из этих месяцев не проверены.")

    # 2. индекс аэрозоля: причина найдена, пустые ячейки закрыты заплаткой (п. 1)
    ap = aai_patch_info(data)
    unk = {g: {"all": data[g]["aer_unknown"], "elig": data[g]["aer_eligible"],
               "masked": sum(v["unknown_masked"] for v in data[g]["rows"].values()),
               "empty": sum(v["unknown_empty"] for v in data[g]["rows"].values())} for g in GASES}
    patched = "; ".join(f"{GAS_RU[g]} {len(v)} мес. ({', '.join(m for m, _ in v)}), заполнено {fint(sum(f for _, f in v))}"
                        for g, v in ap["per_gas"].items() if v)
    total_filled = sum(f for v in ap["per_gas"].values() for _, f in v)
    if ap["summary"]:
        check = (f"Итог досчёта (`aai_patch_summary.json`): расхождений `n_over` по строкам {ap['mismatch']}, "
                 f"пустых ячеек после склейки {ap['empty_after']}; досчёт сам дал метку −999 в "
                 + ", ".join(f"{GAS_RU[g]} {fint(ap['filled_none'][g])}" for g in GASES) + " ячейках. ")
    else:
        check = ""
    empties = ", ".join(f"{GAS_RU[g]} {fint(unk[g]['empty'])}" for g in GASES)
    und_parts = []
    for g in GASES:
        txt = undetermined_text(data[g]["df"])
        if txt:
            und_parts.append(f"у {GAS_RU[g]} {txt}; событий с неопределённой квотой "
                             f"{evs[g]['events_quota_undetermined']}, в симметричной строке не определено "
                             f"положительных событий {data[g]['gj']['config']['events']['quota_field_undetermined_positives']}")
    if v3lib.ALGORITHM_VERSION == "3.3.0" or patched:
        aai_head = ("- **Индекс аэрозоля: пустые ячейки закрыты заплаткой.** Причина найдена пробой WP8 "
                    "(`so2_aai_probe.md`): экспорт брал индекс через `unmask` с обрезкой по следу гранулы, а у части "
                    "гранул след записан многоугольником с вершиной у полюса, и индекс над пикселями выше порога "
                    "пропадал целиком. По решению архитектора 2026-09-26 (п. 1) `aai_max_over` досчитан в новые ассеты "
                    "рядом со старыми и приложен при чтении таблиц (`config.aai_patch`): "
                    + (f"{patched}; всего {fint(total_filled)} ячеек. " if patched else "заплаток нет. "))
    else:
        # таблицы новых слоёв выгружены кодом после ce63fed: индекс без обрезки по следу, заплатка не нужна
        aai_head = ("- **Индекс аэрозоля: заплатка не нужна.** Таблицы слоёв "
                    f"{v3lib.ALGORITHM_VERSION} выгружены кодом с `unmask` без обрезки по следу гранулы (коммит "
                    "ce63fed, причина в пробе WP8 `so2_aai_probe.md`), заплаток в этой сборке нет (`config.aai_patch` "
                    "пуст). ")
    b_aai = (aai_head
             + check
             + f"Пустых ячеек индекса среди строк правила: {empties}. Неизвестным (функция `aerosol_from_table`) "
             "индекс остаётся там, где он замаскирован в самом продукте, то есть метка −999 при пикселях выше "
             "порога: "
             + "; ".join(f"{GAS_RU[g]} {fint(unk[g]['masked'])} из {fint(unk[g]['elig'])} строк правила "
                         f"({fpct(unk[g]['masked'] / unk[g]['elig']) if unk[g]['elig'] else 'нет'})" for g in GASES)
             + ". "
             + ("Квота не определена: " + "; ".join(und_parts)
                + ". Такие записи и события в квоту, доли и экстраполяцию не входят."
                if und_parts else "Записей с неопределённой квотой нет."))

    # 3. счёт по событиям (п. 3)
    mixed = []
    for g in GASES:
        dates = dict(zip(data[g]["df"].episode_id, data[g]["df"].date))
        for m in data[g]["gj"]["config"]["events"].get("multi_record") or []:
            vals = list(m["in_quota"])
            if len({str(v) for v in vals}) < 2:
                continue
            st = ("в квоте" if all(v is True for v in vals) else
                  "вне квоты" if any(v is False for v in vals) else "не определено")
            mixed.append(f"{GAS_RU[g]} {dates.get(m['records'][0], m['event_id'])}: записей {len(vals)}, в квоте "
                         f"{sum(v is True for v in vals)}, событие {st}")
    b_events = ("- **Счёт по событиям, а не по записям** (решение архитектора 2026-09-26, п. 3). Окна соседних "
                f"полей (поле и {fint(cfg_n['window_km'])} км) перекрываются, и одна группа пикселей даёт запись "
                "каждому полю, в чьё окно попадает: счёт по записям считал бы одно облако несколько раз и завышал "
                f"квоту. Событие: записи одного пролёта с центроидами групп не дальше {' / '.join(link)} км; оно в "
                "квоте, только если в квоте все его записи. "
                + "; ".join(f"{GAS_RU[g]}: записей {data[g]['gj']['config']['episodes']}, событий {evs[g]['events']}, "
                            f"в квоте записей {data[g]['gj']['config']['episodes_quota']}, событий {evs[g]['events_quota']}"
                            for g in GASES)
                + ". Квота 30-100, доли ложных и экстраполяция считаются по событиям. "
                + (f"Флаг квоты снимается в центроиде своей группы, поэтому записи одного события могут расходиться "
                   f"по квоте ({'; '.join(mixed)}). " if mixed else "")
                + f"Группы разделов {sec['NO2']}.7 и {sec['SO2']}.7 объединяют записи одного дня, события только "
                "записи одного пролёта: групп " + ", ".join(f"{GAS_RU[g]} {data[g]['n_groups']['all']}" for g in GASES)
                + " при событиях " + ", ".join(f"{GAS_RU[g]} {evs[g]['events']}" for g in GASES) + ".")

    # 4. порог нормировки пролёта n_clean (п. 2)
    pdays = probe_days()
    mcs = sorted({data[g]["min_clean"]["min_clean"] for g in GASES})
    mc_parts, gone_parts = [], []
    for g in GASES:
        mcd, eff = data[g]["gj"]["config"].get("min_clean_dropped") or {}, data[g]["min_clean"]
        if mcd:
            s_ = (f"{GAS_RU[g]}: снято строк с покрытием {fint(mcd['dropped_eligible'])} из "
                  f"{fint(mcd['rows_eligible'])} ({fshare(mcd['dropped_eligible'], mcd['rows_eligible'])}), всего в "
                  f"таблицах {fint(mcd['dropped'])} из {fint(mcd['rows'])} ({fshare(mcd['dropped'], mcd['rows'])})")
        else:
            s_ = f"{GAS_RU[g]}: в config нет счёта снятых строк (`min_clean_dropped`)"
        for r in eff["months_emptied"]:
            s_ += (f"; месяц {r['month']} снят целиком (строк с покрытием {r['dropped_eligible']}) и выпал из "
                   f"наблюдённых: в таблице раздела {sec[g]}.2 он помечен «н», хотя строки с покрытием у него были")
        mc_parts.append(s_)
        by: dict[tuple[str, str], list[dict]] = {}
        for r in eff["gone"]:
            by.setdefault((r["date"], r["orbit"]), []).append(r)
        parts = []
        for (day, orbit), rs_ in by.items():
            ext = sum(r["external"] for r in rs_)
            t = (f"{len(rs_)} записей {day} (пролёт {orbit.split('_')[0]}, `n_clean` "
                 f"{span([r['n_clean'] for r in rs_])}: {', '.join(r['source_id'] for r in rs_)}"
                 + (f"; из них эталон Норильск {ext}" if ext else "") + ")")
            pr = pdays.get(day) or {}
            if g == "SO2" and pr.get("target") == orbit:
                t += ", пролёт разобран в `so2_aai_probe.md` §7"
            parts.append(t)
        s_ = f"у {GAS_RU[g]} порог снял " + "; ".join(parts) if parts else f"у {GAS_RU[g]} порог записей не снял"
        if eff["new"]:
            s_ += (f", а сдвигом z соседних строк добавил {len(eff['new'])} ("
                   + ", ".join(r["source_id"] + " " + r["date"] for r in eff["new"]) + ")")
        gone_parts.append(s_)
    if mcs == [0]:
        b_clean = "- **Порог нормировки пролёта `n_clean`** в этой сборке не применялся (`config.min_clean` = 0)."
    else:
        b_clean = (f"- **Порог нормировки пролёта `n_clean ≥ {' / '.join(str(v) for v in mcs)}`** (решение архитектора "
                   "2026-09-26, п. 2): строки, у которых масштаб `s` и сдвиг `c` пролёта сняты по меньшему числу "
                   "чистых ячеек, не входят ни в z источника, ни в правило, ни в нулевой контроль. "
                   + "; ".join(mc_parts)
                   + ". Повтор правила этой сборки без порога (функции `episodes_calibrate`, те же таблицы с "
                   "заплатками; в группах нормировки, где порог снял строки, повтор при пороге совпадает с "
                   "каталогом): " + "; ".join(gone_parts) + ". Наименьшее `n_clean` у записей каталога: "
                   + ", ".join(f"{GAS_RU[g]} {fint(v) if v is not None else 'нет'}"
                               for g, v in ((g, data[g]["min_clean"]["catalog_min_n_clean"]) for g in GASES))
                   + ".")

    # 5. шов продукта SO₂ (п. 5)
    pb = product_break_info()
    s_months = sorted(month_of(f) for f in cfg_s["files"])
    after = [m for m in s_months if m > pb["date"][:7]]
    sd_all = data["SO2"]["df"]
    late = sd_all[sd_all.year > pb["years"][1]]
    late_src, late_ext = late[late.tier == "source"], late[late.tier == "external_reference"]
    if after and pb["date"][:7] not in s_months:
        between = (f"между этой датой и первым месяцем SO₂ с таблицей после неё ({after[0]}) таблиц нет (зима пуста "
                   f"по построению), поэтому сезон {after[0][:4]} посчитан новой версией целиком")
    else:
        between = "в месяцах с таблицей шов проходит внутри месяца"
    b_break = ("- **Шов продукта SO₂** (решение архитектора 2026-09-26, п. 5; пометка `product_break` в "
               f"`sources_SO2_{PERIOD}.geojson`, разбор `so2_processor_break_2024-11-16.md`): с {pb['date']} SO₂ "
               f"считается процессором L2 {pb['version']}; {between}. Абсолютная динамика SO₂ (мкмоль/м², у "
               f"эпизодов моль `d_sum_mol`) сопоставима только за {pb['years'][0]}-{pb['years'][1]}; записей SO₂ "
               f"после {pb['years'][1]} года у источников {len(late_src)}, у Норильска {len(late_ext)}"
               + (f" ({', '.join(sorted(late_ext.date))})" if len(late_ext) else "") + ". "
               + ("Эпизоды нормируются внутри календарного месяца источника (z по пролётам того же месяца), поэтому "
                  "шов входит в них мягче, чем в абсолютные величины; прямой проверки не было."
                  if cfg_s.get("normalisation") == "month" else
                  "Нормировка эпизодов не внутри месяца: z через шов несопоставимы без проверки.")
               + (" В записях эпизодов версии продукта нет, шов помечен этим текстом и в каталоге источников."
                  if "l2_processor" not in sd_all.columns else ""))

    # 6. воспроизводимость и tileScale
    ts = tile_scale_info(data)
    ts_cfg = {g: data[g]["gj"]["config"].get("tile_scale") for g in GASES}
    if ts is None and all(v is not None for v in ts_cfg.values()):
        # с 3.4.0 экспорт пишет tileScale в свойства ассета, сборка сверяет его по всем месяцам выборки
        ts_text = ("tileScale записан в свойства ассетов таблиц при экспорте и одинаков у всех месяцев выборки "
                   "(`config.tile_scale`: " + ", ".join(f"{GAS_RU[g]} {ts_cfg[g]}" for g in GASES) + ").")
    elif ts is None:
        ts_text = "tileScale не записан в свойства ассетов таблиц (пробел происхождения)."
    elif ts["recorded"] == ts["tables"]:
        ts_text = (f"tileScale записан в свойства ассетов всех {ts['tables']} таблиц этой сборки задним числом "
                   f"(значение {', '.join(str(v) for v in ts['values'])}; `backfill_tile_scale.log`).")
    else:
        ts_text = (f"tileScale записан в свойства ассетов у {ts['recorded']} из {ts['tables']} таблиц этой сборки "
                   "(`backfill_tile_scale.log`), у остальных пробел происхождения.")

    # 7. положение по ветру (п. 4)
    def dshare(r: dict) -> str:
        return f"{r['downwind']} из {r['with_wind']}" if r["with_wind"] else "нет"

    dw_parts, quota_src = [], []
    for g in GASES:
        k = downwind_kinds(g, data[g]["df"], data[g]["fields"], data[g]["gj"]["config"])
        so, pl, rf = k["source"], k["plume"], k["reference"]
        t = (f"{GAS_RU[g]}: у полей с объектом записей {so['records']}, в квоте {so['records_quota']} (событий в "
             f"квоте {so['events_quota']}), у полей без объекта {pl['records']}, в квоте {pl['records_quota']} "
             f"({pl['events_quota']}); с подветренной стороны (cos > 0) {dshare(so)} и {dshare(pl)}")
        if so["events_mixed"]:
            t += f"; событий с записями обоих видов {so['events_mixed']} (считаются в обеих строках)"
        if rf["records"]:
            t += (f"; Норильск отдельно (эталон, вне квоты по построению): записей {rf['records']}, событий "
                  f"{rf['events']}, с подветренной стороны {dshare(rf)}")
        dw_parts.append(t)
        quota_src.append(f"{so['records_quota']} из {so['records_quota'] + pl['records_quota']} записей в квоте {GAS_RU[g]}")
    b_wind = ("- **Положение по ветру: атрибут записи, не условие** (решение архитектора 2026-09-26, п. 4). В записи "
              "смещение центроида группы от пика поля (`downwind_offset_km`), угол этого смещения к направлению "
              "«куда дует» (`downwind_angle_deg`) и его косинус (`downwind_cos`); отбор, квота и события от них не "
              f"зависят. Формулировка «{k['kind_source']}» только у записей полей с объектом (`source_type` не "
              f"`{k['unattributed']}`), у остальных «{k['kind_plume']}». " + "; ".join(dw_parts)
              + f". «{k['kind_source'].capitalize()}» поэтому относится только к " + " и ".join(quota_src)
              + "; остальные записи в квоте это кратковременные шлейфы в окне поля. Проверка связи положения с "
              "ветром в `episodes_downwind_2019-2025.md`, здесь она не повторяется.")

    # 8. день SO₂ с наибольшим числом записей, если его пролёт разобран пробой WP8
    b_day = []
    sdf = data["SO2"]["df"][data["SO2"]["df"].tier == "source"]
    if len(sdf):
        day = sdf.groupby("date").size().idxmax()
        dd = sdf[sdf.date == day]
        pr = pdays.get(day) or {}
        if len(dd) > 1 and pr.get("target") in set(dd.orbit):
            near = pr.get("near_source")
            fl_s = data["SO2"]["fields"]
            nm = clean(fl_s.at[near, "object_name"]) if near in fl_s.index else "поле не найдено в каталоге"
            neg_same = [r["source_id"] for r in (data["NO2"]["gj"]["null_control"].get("rows") or [])
                        if r["date"] == day]
            b_day = [f"- **SO₂ {day}:** записей в один день {len(dd)} ({', '.join(dd.source_id)}), событий "
                     f"{dd.event_id.nunique()}, в квоте записей {int((dd.category == 'quota').sum())}"
                     + (f"; в тот же день отрицательное срабатывание NO₂ ({', '.join(neg_same)})" if neg_same else "")
                     + f". Пролёт разобран пробой WP8 (`so2_aai_probe.md` §7): `n_clean` {span(list(dd.n_clean))}, "
                     f"превышение у поля {near} ({nm}); открыт вопрос о зависимости `a_max` от угла наблюдения у "
                     "края полосы обзора (угол в таблицу не пишется)."]

    # 9. внешние сведения
    ke = known_events_info(data)
    if ke is None:
        ke_text = "перечня известных событий для крупнейших эпизодов (задача 4.1) нет"
    elif ke["other_layers"]:
        co_info = ke.get("carry_over")
        if co_info is None:
            carry = "не выполнен"
        else:
            st = co_info["by_status"]
            kept = st.get("воспроизведён", 0) + st.get("воспроизведён с изменением", 0)
            per = ", ".join(f"{GAS_RU[g]} {v.get('воспроизведён', 0) + v.get('воспроизведён с изменением', 0)} из "
                            f"{sum(v.values())}" for g, v in co_info["by_gas"].items())
            review = f"episodes_v{v3lib.ALGORITHM_VERSION.replace('.', '')}_carry_over_review.md"
            bt = "; ".join(f"{GAS_RU[g]} " + ", ".join(f"{ACC_RU.get(t, 'ярус не определён')} {n}" for t, n in c.items() if n)
                           for g, c in co_info["by_tier"].items() if any(c.values()))
            carry = (f"выполнен (`{co_info['file']}`, разбор причин `{review}`): "
                     f"воспроизведено {kept} из {co_info['records']} записей ({per}"
                     + (f"; по ярусу приёмки найденной записи: {bt}" if bt else "") + ")"
                     + ("" if co_info["current"] else
                        "; перенос сделан на каталогах эпизодов прежней сборки (другой `run_id`), для этой сборки его "
                        "нужно повторить (`episodes_carry_over.py`)"))
        ke_text = (f"перечень известных событий для крупнейших эпизодов (задача 4.1, `top_episodes_known_events.md`): "
                   f"{ke['status']}; собран по каталогам слоёв {', '.join(ke['layers'])}, перенос на поля этой сборки "
                   f"по газу, пролёту, времени и координатам группы (решение архитектора 2026-09-30, п. 8) {carry}; "
                   "по `episode_id` записи не сопоставляются, номера полей назначены заново")
    else:
        same = all(v["same_run"] for v in ke["per_gas"].values())
        ke_text = (f"перечень известных событий для крупнейших эпизодов (задача 4.1, `top_episodes_known_events.md`): "
                   f"{ke['status']}; "
                   + ("собран по каталогам этой сборки" if same else
                      "собран по каталогам с другим `run_id` (до пересборки), из его записей в нынешних каталогах "
                      + ", ".join(f"{GAS_RU[g]} {v['kept']} из {v['n']}" for g, v in ke["per_gas"].items())))

    if v3lib.ALGORITHM_VERSION == "3.3.0":
        b_so2 = (f"- **{len(no_tab['SO2'])} месяцев SO₂ пусты по построению:** ноябрь-февраль каждого года и март 2021 "
                 f"({so2_winter}). После ворот снега и угла Солнца ни один пролёт не проходит, это не потеря данных; из-за "
                 "них цель 30-100 событий для SO₂ недостижима.")
    else:
        # у новых слоёв перечень и причина из данных и журнала экспорта, а не формулировка 3.3.0
        so2_fails = export_failures()
        n_empty = sum(1 for k in no_tab["SO2"] if "empty" in (so2_fails.get(("SO2", k)) or "").lower())
        spring = [k for k in no_tab["SO2"] if int(k[5:]) not in (11, 12, 1, 2)]  # после проверки выше только 2021-03
        b_so2 = (f"- **{len(no_tab['SO2'])} месяцев SO₂ без таблиц** ({so2_winter or 'нет'}), все в ноябре-феврале"
                 + ("" if not spring else f" и {', '.join(spring)}")
                 + f"; задание экспорта отказало с «Table is empty» у {n_empty} из них: после ворот снега и угла Солнца "
                 "ни один пролёт не проходит, это нулевые месяцы по построению, а не потеря данных"
                 + ("" if n_empty == len(no_tab["SO2"]) else "; причины остальных в журнале экспорта") + ".")
        if not no_tab["SO2"]:
            b_so2 = f"- **Месяцы SO₂ без таблиц: нет** (слои {v3lib.ALGORITHM_VERSION})."

    # 2026-10-11: ярусы приёмки вместо совместного условия; статус выпуска по ярусам (ревью Астры 2026-10-10, P0 №2)
    tparts = []
    for g in GASES:
        acc = data[g]["gj"]["config"].get("acceptance")
        if not acc:
            continue
        rel_, cand_ = acc.get("reliable"), acc.get("candidate")
        key = acc["gate_share"]
        if acc.get("coincide"):
            tparts.append(f"{GAS_RU[g]}: ярусы совпадают при Z = {fnum(rel_['z'], 0)} ({rel_['episodes_quota']} событий в "
                          f"квоте, доля ложных {fpct(rel_[key])}), все записи надёжные")
        else:
            tparts.append(f"{GAS_RU[g]}: единого порога нет; надёжные при Z = "
                          + ("нет" if rel_ is None else f"{fnum(rel_['z'], 0)} ({rel_['episodes_quota']} событий в квоте, "
                                                         f"доля ложных {fpct(rel_[key])})")
                          + ", кандидаты при Z = "
                          + ("нет" if cand_ is None else f"{fnum(cand_['z'], 0)} ({cand_['episodes_quota']} событий в "
                                                          f"квоте, доля ложных {fpct(cand_[key])})")
                          + "; кандидаты условие доли ложных не проходят и это перечень для разбора, а не "
                            "подтверждённые эпизоды")
    no_single = [GAS_RU[g] for g in GASES if (data[g]["gj"]["config"].get("acceptance") or {})
                 and not data[g]["gj"]["config"]["acceptance"].get("single_threshold")]
    b_tiers = ("- **Ярусы приёмки эпизодов** (решение архитектора 2026-10-11, п. 1; правило `tiers-2026-10-11`): "
               + "; ".join(tparts) + "."
               + (f" Условие «не меньше 30 событий в квоте и доля ложных не больше 5 %» одним порогом выпуск "
                  f"{', '.join(no_single)} не выполняет ни при одном Z сетки; это записано как результат (раздел "
                  "«Результат: единого порога нет» в отчёте сборки), а не как исключение из правила."
                  if no_single else "")) if tparts else None
    L += ["## 5. Ограничения", "",
          b_months,
          b_so2,
          *([b_tiers] if b_tiers else []),
          b_aai,
          b_events,
          b_clean,
          b_break,
          "- **Воспроизводимость GEE до последних разрядов.** Та же статистика в разные дни расходится в 1-2 последних "
          "разрядах s и c и сильнее в a_max (`rule_final_2019-2025.md` §6: «до 18»); обогащение побитно "
          "воспроизводится только из кэша `enrich_cache_{газ}.json`. Эта сводка и карты считаются из файлов без GEE и "
          "повторяются побитно. " + ts_text,
          "- **Нулевой контроль** (по событиям) слеп к односторонним положительным структурам (дым, пожары) и держится "
          f"на малых числах: у NO₂ отрицательных событий {cfg_n['events']['negatives']}, доля в квоте по точке группы "
          f"{fpct(cfg_n['events']['false_share_quota'])}, по симметричной строке "
          f"{fpct(cfg_n['events']['false_share_quota_field'])}; у SO₂ отрицательных событий "
          f"{cfg_s['events']['negatives']}, верхняя граница интервала в квоте "
          f"{fpct(cfg_s['events']['false_share_quota_hi'])} при положительных событиях "
          f"{cfg_s['events']['positives_quota']}.",
          "- **Положение групп в окне.** Центроиды групп удалены от своего поля примерно так же, как равномерная "
          "точка того же окна: " + "; ".join(
              f"{GAS_RU[g]} медиана {fmedian(data[g]['dist_km'])} км против "
              f"{fnum(data[g]['uniform']['median_km'])} км, в квоте "
              f"{fmedian(data[g]['dist_km'][data[g]['df'].category == 'quota'])} км, внутри полигона поля "
              f"{int((data[g]['dist_km'] == 0).sum())} из {len(data[g]['df'])} против "
              f"{fpct(data[g]['uniform']['inside_share'])} у равномерной точки" for g in GASES)
          + ". Связь группы с самим полем по положению этими числами не показана; положение относительно ветра "
          "в следующем пункте.",
          b_wind,
          "- **Перенос порога** за пределы наблюдённых месяцев не проверен (в каталоге источников такой перенос "
          "сдвинул долю ложных с 2 % до 18 %). Нормировка внутри месяца слепа к событиям длиной в месяц и дольше.",
          *b_day,
          "- **Проверка по внешним сведениям неполная.** Тест эталона Норильска (задача 4.3) в `norilsk_test.md`; "
          + ke_text + ". Совпадения с перечнем ожиданий: NO₂ "
          f"ожиданий {ee['n_hit']} (совпавших записей в квоте {hit_cats.count(CAT_LABEL['quota'])}), SO₂ {s_hits}.",
          "- **Ярус «вне каталога»** не входит (отложен решением архитектора 2026-09-18).",
          "", "## 6. Файлы", "",
          # продукты этой сборки в папках читаемой версии слоёв; заплатка, проба и записка лежат только в
          # docs/v3/episodes (3.3.0)
          f"- карты: `docs/v3/{EP.name}/fig_episodes_{{NO2,SO2}}_2019-2025.{{png,svg}}`",
          f"- каталоги эпизодов: `docs/v3/{EP.name}/episodes_{{NO2,SO2}}_2019-2025.{{csv,geojson,md}}`",
          f"- события и положение по ветру: `docs/v3/{EP.name}/episodes_events_2019-2025.md`, "
          f"`docs/v3/{EP.name}/episodes_downwind_2019-2025.md`",
          "- заплатка индекса аэрозоля и её причина: `docs/v3/episodes/aai_patch_summary.json`, "
          "`docs/v3/episodes/so2_aai_probe.md`" + ("" if ap["summary"] or v3lib.ALGORITHM_VERSION == "3.3.0"
                                                   else " (таблицы 3.3.0; в этой сборке заплаток нет)"),
          "- шов продукта SO₂: `docs/v3/so2_processor_break_2024-11-16.md`",
          "- итоговая записка и решения: `docs/v3/episodes/rule_final_2019-2025.md`",
          f"- каталоги источников: `docs/v3/{CAT.name}/sources_{{NO2,SO2}}_2019-2025.geojson`",
          "- скрипт: `src/py/v3/episodes_map.py`", ""]
    text = "\n".join(L)
    bad = [ln for ln in text.splitlines() if any(dch in ln for dch in DASHES)]
    if bad:
        raise RuntimeError(f"тире в сводке: {bad[:3]}")
    return text


# ---------------------------------------------------------------- запуск

def prepare(gas: str) -> dict:
    df, gj = load_episodes(gas)
    fields = load_fields(gas)
    missing = set(df.source_id) - set(fields.index)
    if missing:
        raise RuntimeError(f"{gas}: полей записей нет в каталоге источников: {sorted(missing)}")
    cfg = gj["config"]
    dist = window_check(df, fields, cfg["crs_metric"])
    if not (dist <= cfg["window_km"] + 1e-6).all():
        raise RuntimeError(f"{gas}: центроид группы вне окна поля: {df.episode_id[dist > cfg['window_km']].tolist()}")
    src = df[df.tier == "source"]
    clusters, link_max, gap_min = same_day_groups(src)
    q_clusters, _, _ = same_day_groups(src[src.in_quota == True])  # noqa: E712
    shared = {}
    for c in clusters:
        if len(c) > 1:
            for i in c:
                own = df.at[i, "source_id"]
                labs = [df.at[j, "source_id"] + (" (другой пролёт)" if df.at[j, "source_id"] == own else "")
                        for j in c if j != i]
                shared[df.at[i, "episode_id"]] = list(dict.fromkeys(labs))
    keep: dict = {}
    rs = rows_stats(gas, cfg, keep=keep)
    elig = rows_seam(gas, cfg, rs)
    # повтор правила без порога n_clean (только сводка; вся таблица дальше не держится)
    mce = min_clean_effect(gas, cfg, df, keep.pop("full"))
    uni = uniform_window(df, fields, cfg["crs_metric"], cfg["window_km"])
    return {"df": df, "gj": gj, "fields": fields, "dist_km": dist, "uniform": uni, "clusters": clusters,
            "link_max": link_max, "gap_min": gap_min, "shared": shared, "rows": rs,
            "n_groups": {"all": len(clusters), "quota": len(q_clusters)},
            "aer_unknown": sum(v["unknown"] for v in rs.values()), "aer_eligible": elig,
            "min_clean": mce}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--no-maps", action="store_true")
    ap.add_argument("--no-summary", action="store_true")
    args = ap.parse_args()
    gases = [g.strip() for g in args.gases.split(",") if g.strip()]
    if not args.no_summary and set(gases) != set(GASES):
        raise SystemExit("сводка строится по обоим газам: --gases NO2,SO2 или --no-summary")
    data = {g: prepare(g) for g in gases}
    for g in gases:
        d = data[g]
        print(f"{g}: записей {len(d['df'])}, групп {d['n_groups']}, окна: max {d['dist_km'].max():.1f} км, "
              f"строк с покрытием {d['aer_eligible']}, неизвестный индекс аэрозоля {d['aer_unknown']}")
    if not args.no_maps:
        plain, area = study_area()
        for g in gases:
            f = data[g]["fields"]
            outside = [i for i, geom in zip(f.index, f.geometry) if not area.contains(geom.representative_point())]
            print(f"{g}: полей вне области расчёта (локальный буфер): {len(outside)} {outside[:5]}")
            info = draw_map(g, data[g]["df"], data[g]["gj"], f, plain, area, data[g]["n_groups"],
                            EP / f"fig_episodes_{g}_{PERIOD}")
            print(f"{g}: карта записана, классы размера {info['size_n']}, "
                  f"подписи без места: {info['crowded'] or 'нет'}")
    if not args.no_summary:
        out = EP / f"episodes_summary_{PERIOD}.md"
        out.write_text(summary_md(data), encoding="utf-8")
        print(f"сводка -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
