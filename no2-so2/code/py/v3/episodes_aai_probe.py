"""Проба WP8 (change no2-so2-episodes): почему у SO₂ пуст индекс аэрозоля в таблицах эпизодов.

Вопрос. В `rows_SO2_YYYY_MM.csv` столбец `aai_max_over` пуст у десятков тысяч строк с `n_over > 0`
в тринадцати месяцах 2023-2025, хотя контракт `episodes_export.py` даёт там число или метку
AAI_NONE = -999. Проба только читает: таблицы на диске и синхронные getInfo; ни экспортов, ни
записи в ассеты.

Что делается:

1. Таблицы (локально): по месяцам числа пустых ячеек, меток -999 и чисел среди строк с `n_over > 0`;
   состояние каждого пролёта (все строки пусты, ни одной пустой, смешанный) и границы полосы по датам.
2. Строки (GEE): пустые строки из 2023-07, 2024-06, 2025-05 и строки с числом из 2022-07 и 2023-09,
   плюс контроль из «целого» пролёта 2023-07 и сверка с обогащением. Для каждой аномалия пролёта
   строится заново в окне источника (s и c из строки, окно как в `episodes_enrich.source_window`),
   путь экспорта повторяется один в один (стек, редьюсер, `_fill_nulls`), и на сетке продукта
   считается, у скольких пикселей `a ≥ T_PROBE` индекс валиден: в грануле L3_SO2 без ворот, после
   ворот `v3lib.gated_collection`, после `unmask(AAI_NONE)` с `sameFootprint` по умолчанию (True)
   и с False, в той же сцене L3_NO2 и L3_AER_AI. Плюс свойства гранул: версия процессора и след.
3. Перепись следов (GEE, только метаданные): класс `system:footprint` каждой гранулы L3_SO2 в месяцах
   таблиц (весь мир, с вершиной у полюса, полоса) и версия процессора; сверка класса следа с
   состоянием пролёта в таблице. Для сравнения отдельные месяцы L3_NO2 и L3_AER_AI.

Выход: docs/v3/episodes/so2_aai_probe.json; сводные таблицы для отчёта печатаются в конце (Markdown).

Использование:
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_aai_probe.py > docs/v3/episodes/so2_aai_probe.log 2>&1
    python src/py/v3/episodes_aai_probe.py --no-census     # только таблицы и строки
    python src/py/v3/episodes_aai_probe.py --report-only   # сводка из готового JSON, без GEE-запросов
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402
import episodes_enrich as enrich  # noqa: E402  окно источника, как в обогащении
import episodes_export as export  # noqa: E402  стек, редьюсер и метка экспорта

_REPO_ROOT = Path(__file__).resolve().parents[3]
EP = v3lib.episodes_dir()  # папка эпизодов читаемой версии слоёв
OUT_JSON = EP / "so2_aai_probe.json"

PROBE_VERSION = "episodes-aai-probe-2026-09-26"
GAS = "SO2"
AAI_BAND = "absorbing_aerosol_index"
COLLECTIONS = {"SO2": v3lib.GAS["SO2"]["collection"], "NO2": v3lib.GAS["NO2"]["collection"],
               "AER": "COPERNICUS/S5P/OFFL/L3_AER_AI"}
MATCH_S = 60          # допуск по началу гранулы при поиске той же сцены в L3_NO2 и L3_AER_AI, с
COVER_MIN = 0.5       # покрытие строки n_valid / n_window, как в замере 2026-09-24
N_OVER_MIN = 10       # у пробуемой строки хотя бы столько пикселей выше порога
POLE_LAT = 89.0       # след с вершиной севернее этой широты считается «полярным»
# (месяц, какие строки, сколько): пустые из трёх месяцев полосы, с числом из двух месяцев вне её;
# строка с числом из 2023-07 берётся как контроль из «целого» пролёта внутри полосы
PLAN = [("2023-07", "empty", 2), ("2023-07", "number", 1), ("2024-06", "empty", 2),
        ("2025-05", "empty", 2), ("2022-07", "number", 2), ("2023-09", "number", 2)]
# сверка с обогащением: пролёт полосы, у которого `episodes_enrich.group_stats` получил aai_max = 0,656
CROSS_CHECK = [("Воркутинская ТЭЦ-2", "20230802T034448_20230804T013446")]
# перепись других продуктов для сравнения классов следа (газ/продукт, год, месяц)
CENSUS_EXTRA = [("NO2", 2024, 3), ("NO2", 2024, 6), ("AER", 2024, 6)]
# дополнение координатора: два дня с групповыми срабатываниями каталога SO₂ (правило z ≥ 18).
# Для каждого дня целевой пролёт и два опорных: соседний пролёт того же дня и пролёт того же часа
# UTC в другой день месяца; район (lon0, lat0, lon1, lat1) и точка скопления окон для счёта
# «рядом / вдали»; окна, где снимаются углы наблюдения
SAME_DAY = {
    "2022-05-31": {"target": "20220531T091413_20220602T065141",
                   "refs": ["20220531T073243_20220602T051849", "20220526T090746_20220528T064047"],
                   "box": (50.0, 49.0, 65.0, 69.0), "near_source": "SO2-F008",
                   "windows": ["SO2-F008", "SO2-F144", "SO2-F016"]},
    "2023-08-02": {"target": "20230802T034448_20230804T013446",
                   "refs": ["20230802T052617_20230804T032228", "20230803T032540_20230805T012222"],
                   "box": (55.0, 62.0, 75.0, 72.0), "near_source": "SO2-F004",
                   "windows": ["SO2-F004", "SO2-F020"]},
}
NEAR_KM = 150.0       # «рядом» со скоплением окон
FAR_KM = 300.0        # «вдали» от него


# ---------------------------------------------------------------- 1. таблицы (локально)

def load_tables(gas: str) -> pd.DataFrame:
    """Все помесячные таблицы газа с покрытием строки и видом ячейки `aai_max_over`."""
    paths = sorted(EP.glob(f"rows_{gas}_[0-9][0-9][0-9][0-9]_[0-9][0-9].csv"))
    df = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
    df["cover"] = df["n_valid"] / df["n_window"]
    df["cell"] = np.select([df["aai_max_over"].isna(), df["aai_max_over"] <= export.AAI_NONE],
                           ["empty", "none"], "number")
    return df


def orbit_states(df: pd.DataFrame) -> pd.DataFrame:
    """Состояние пролёта по строкам с n_over > 0: все пусты, ни одной пустой или смешанный."""
    ov = df[df["n_over"] > 0]
    g = ov.groupby("orbit").agg(t=("t", "first"), date=("date", "first"), n=("cell", "size"),
                                n_empty=("cell", lambda s: int((s == "empty").sum())))
    g["state"] = np.where(g["n_empty"] == g["n"], "all_empty",
                          np.where(g["n_empty"] == 0, "no_empty", "mixed"))
    g["utc_hour"] = g.index.str[9:11].astype(int)
    return g.sort_values("t")


def scan_months(df: pd.DataFrame) -> list[dict]:
    """Помесячные числа ячеек среди строк с n_over > 0 (всех и с покрытием ≥ COVER_MIN)."""
    out = []
    for (y, m), part in df.groupby(["year", "month"]):
        ov = part["n_over"] > 0
        cov = part["cover"] >= COVER_MIN
        rec = {"month": f"{y}-{m:02d}", "rows": int(len(part)), "rows_over": int(ov.sum())}
        for kind in ("empty", "none", "number"):
            rec[f"{kind}_over"] = int((ov & (part["cell"] == kind)).sum())
            rec[f"{kind}_over_cov"] = int((ov & cov & (part["cell"] == kind)).sum())
        rec["empty_no_over"] = int((~ov & (part["cell"] == "empty")).sum())
        out.append(rec)
    return out


def band_edges(states: pd.DataFrame) -> list[dict]:
    """По годам: первый и последний пролёт с пустыми строками и «целые» пролёты между ними."""
    out = []
    st = states.copy()
    st["year"] = st["date"].str[:4]
    for y, part in st.groupby("year"):
        emp = part[part["state"] == "all_empty"]
        if emp.empty:
            continue
        t0, t1 = emp["t"].min(), emp["t"].max()
        inside = part[(part["t"] >= t0) & (part["t"] <= t1)]
        ok = inside[inside["state"] == "no_empty"]
        out.append({"year": y, "first_empty": emp.index[0], "last_empty": emp.index[-1],
                    "orbits_inside": int(len(inside)), "all_empty_inside": int(len(emp)),
                    "no_empty_inside": int(len(ok)), "mixed_inside": int((inside["state"] == "mixed").sum()),
                    "no_empty_utc_hours": {str(h): int(n) for h, n in ok["utc_hour"].value_counts().sort_index().items()},
                    "all_empty_utc_hours": {str(h): int(n) for h, n in emp["utc_hour"].value_counts().sort_index().items()}})
    return out


def pick_rows(df: pd.DataFrame, states: pd.DataFrame) -> list[dict]:
    """Строки пробы по PLAN и CROSS_CHECK; выбор детерминирован.

    Отбор: n_over ≥ N_OVER_MIN, покрытие ≥ COVER_MIN, нужный вид ячейки; список по (t, source_id),
    берутся строки на долях j/(k+1) списка, при повторе пролёта или источника берётся следующая.
    """
    picked: list[dict] = []
    for month, kind, k in PLAN:
        y, m = (int(x) for x in month.split("-"))
        el = df[(df["year"] == y) & (df["month"] == m) & (df["n_over"] >= N_OVER_MIN)
                & (df["cover"] >= COVER_MIN) & (df["cell"] == kind)]
        el = el.sort_values(["t", "source_id"]).reset_index(drop=True)
        used_orbits: set = set()
        used_src: set = set()
        for j in range(1, k + 1):
            i = int(len(el) * j / (k + 1))
            while i < len(el) and (el.at[i, "orbit"] in used_orbits or el.at[i, "source_id"] in used_src):
                i += 1
            if i >= len(el):
                print(f"  {month} {kind}: подходящих строк не хватило для {j}-й", flush=True)
                break
            r = el.iloc[i].to_dict()
            used_orbits.add(r["orbit"])
            used_src.add(r["source_id"])
            r.update({"plan": f"{month} {kind}"})
            picked.append(r)
    for name, orbit in CROSS_CHECK:
        hit = df[(df["source_name"] == name) & (df["orbit"] == orbit)]
        if hit.empty:
            print(f"  сверка с обогащением: строка {name} / {orbit} не найдена", flush=True)
            continue
        r = hit.iloc[0].to_dict()
        r.update({"plan": "enrich cross-check"})
        picked.append(r)
    for r in picked:
        r["orbit_state"] = str(states["state"].get(r["orbit"], "absent"))
        for key in list(r):
            if isinstance(r[key], (np.integer,)):
                r[key] = int(r[key])
            elif isinstance(r[key], (np.floating,)):
                r[key] = None if np.isnan(r[key]) else float(r[key])
    return picked


# ---------------------------------------------------------------- 2. строки (GEE)

def export_reducer() -> ee.Reducer:
    """Редьюсер `episodes_export.rows_collection` один в один: части без весов, порядок полос стека."""
    red = ee.Reducer.max().unweighted().setOutputs(["a_max"])
    for _, out in export.STACK_TO_OUTPUT[1:]:
        part = ee.Reducer.max() if out == "aai_max_over" else (
            ee.Reducer.min() if out == "a_min" else ee.Reducer.sum())
        red = red.combine(part.unweighted().setOutputs([out]), sharedInputs=False)
    return red


def granule_meta(img: ee.Image) -> ee.Dictionary:
    """Свойства гранулы: версии, время обработки и сводка следа `system:footprint`."""
    fp = ee.Geometry(img.get("system:footprint"))
    flat = ee.List(fp.coordinates()).flatten()  # lon0, lat0, lon1, lat1, ... для кольца и полигона
    n = flat.size()
    lats = ee.List.sequence(1, n.subtract(1), 2).map(lambda i: flat.get(i))
    return ee.Dictionary({
        "index": img.get("system:index"), "t": img.get("system:time_start"),
        "processor_version": img.get("PROCESSOR_VERSION"), "algorithm_version": img.get("ALGORITHM_VERSION"),
        "l3_processing_time": img.get("L3_PROCESSING_TIME"),
        "l3_processing_version": img.get("L3_PROCESSING_VERSION"), "product_id": img.get("PRODUCT_ID"),
        "lat_max": img.get("LAT_MAX"), "lat_min": img.get("LAT_MIN"),
        "fp_type": fp.type(), "fp_n_vertices": n.divide(2),
        "fp_lat_max": lats.reduce(ee.Reducer.max()), "fp_lat_min": lats.reduce(ee.Reducer.min()),
        "fp_coords": fp.coordinates(), "aai_projection": img.select(AAI_BAND).projection()})


def same_scene(key: str, t_ms: int) -> tuple[ee.Image, ee.ImageCollection]:
    """Гранула продукта `key` той же сцены: начало в пределах ±MATCH_S от начала гранулы SO₂.

    Если гранулы нет, вместо неё полностью замаскированная полоса: счёт даст 0, а не ошибку.
    """
    coll = ee.ImageCollection(COLLECTIONS[key]).filterDate(t_ms - MATCH_S * 1000, t_ms + MATCH_S * 1000)
    blank = ee.Image.constant(0).toFloat().rename(AAI_BAND).selfMask()
    return ee.Image(ee.Algorithms.If(coll.size().gt(0), coll.first(), blank)), coll


def _valid(img: ee.Image) -> ee.Image:
    """1, где у полосы есть значение (маска > 0)."""
    return img.mask().gt(0)


def probe_row(r: dict) -> dict:
    """Один getInfo на строку: путь экспорта, счёт валидного индекса по источникам, свойства гранул."""
    y, m = int(r["year"]), int(r["month"])
    s, c = float(r["s"]), float(r["c"])
    t_ms, orbit = int(float(r["t"])), str(r["orbit"])
    window = enrich.source_window(GAS, r["source_id"], r.get("source_name"))
    d0, d1 = v3lib.month_range(y, m)
    raw = ee.Image(ee.ImageCollection(COLLECTIONS["SO2"]).filterDate(d0, d1)
                   .filter(ee.Filter.eq("system:index", orbit)).first())
    gated = ee.Image(v3lib.gated_collection(GAS, y, m).filter(ee.Filter.eq("system:index", orbit)).first())
    comp = v3lib.monthly_composite(GAS, y, m)
    v_m = comp.select("v").updateMask(comp.select("observed"))
    # аномалия как в rows_collection; s и c из строки (статистика пролёта по всей области не пересчитывается)
    d = gated.select("v").subtract(v_m).rename("d")
    a = d.subtract(c).divide(s).rename("a")
    over = a.gte(export.T_PROBE)
    under = a.lte(-export.T_PROBE)
    aai_g = gated.select("aai")
    aai_raw = raw.select(AAI_BAND)
    no2, no2_coll = same_scene("NO2", t_ms)
    aer, aer_coll = same_scene("AER", t_ms)
    aai_no2 = no2.select(AAI_BAND)
    aai_aer = aer.select(AAI_BAND)

    # путь экспорта один в один: стек rows_collection, тот же редьюсер, затем _fill_nulls
    stack = (a.rename("a_hi")
             .addBands(a.rename("a_lo"))
             .addBands(d.updateMask(over).rename("d_over"))
             .addBands(d.updateMask(under).rename("d_under"))
             .addBands(d.updateMask(a.mask()).rename("d_all"))
             .addBands(over.rename("c_over"))
             .addBands(under.rename("c_under"))
             .addBands(a.mask().rename("c_valid"))
             .addBands(ee.Image.constant(1).rename("c_window"))
             .addBands(aai_g.unmask(export.AAI_NONE).updateMask(over).rename("aai_over")))
    fc = stack.select([b for b, _ in export.STACK_TO_OUTPUT]).reduceRegions(
        ee.FeatureCollection([ee.Feature(window, {"source_id": r["source_id"]})]),
        export_reducer(), v3lib.PRODUCT_SCALE_M, crs="EPSG:4326")
    raw_row = ee.Feature(fc.first())
    filled = export._fill_nulls(raw_row)  # noqa: SLF001  именно та функция, что писала таблицу

    # счёт пикселей на той же сетке продукта: у скольких пикселей a ≥ T индекс валиден по каждому пути
    counts = (over.rename("n_over")
              .addBands(over.And(_valid(aai_raw)).rename("over_aai_raw"))
              .addBands(over.And(_valid(aai_g)).rename("over_aai_gated"))
              .addBands(over.And(_valid(aai_g.unmask(export.AAI_NONE))).rename("over_aai_unmask_fp_true"))
              .addBands(over.And(_valid(aai_g.unmask(export.AAI_NONE, False))).rename("over_aai_unmask_fp_false"))
              # NaN не меньше и не больше любого числа: валидный, но не конечный индекс здесь не посчитается
              .addBands(over.And(aai_raw.gt(-1e30).And(aai_raw.lt(1e30))).rename("over_aai_raw_finite"))
              .addBands(over.And(_valid(aai_no2)).rename("over_aai_no2"))
              .addBands(over.And(_valid(aai_aer)).rename("over_aai_aer"))
              .addBands(_valid(aai_raw).rename("win_aai_raw"))
              .addBands(_valid(raw.select(v3lib.GAS[GAS]["band"])).rename("win_so2_raw"))
              .addBands(_valid(a).rename("win_a_valid"))
              .addBands(ee.Image.constant(1).rename("win_px")))
    geo = {"geometry": window, "scale": v3lib.PRODUCT_SCALE_M, "crs": "EPSG:4326", "maxPixels": int(1e9)}
    count_d = counts.reduceRegion(ee.Reducer.sum().unweighted(), **geo)
    maxes = (aai_raw.updateMask(over).rename("raw")
             .addBands(aai_g.unmask(export.AAI_NONE).updateMask(over).rename("export_path"))
             .addBands(aai_g.unmask(export.AAI_NONE, False).updateMask(over).rename("unmask_fp_false"))
             .addBands(aai_no2.updateMask(over).rename("no2"))
             .addBands(aai_aer.updateMask(over).rename("aer")))
    max_d = maxes.reduceRegion(ee.Reducer.max().unweighted(), **geo)
    diffs = (aai_raw.subtract(aai_no2).abs().updateMask(over).rename("so2_vs_no2")
             .addBands(aai_raw.subtract(aai_aer).abs().updateMask(over).rename("so2_vs_aer")))
    diff_red = (ee.Reducer.mean().unweighted().combine(ee.Reducer.max().unweighted(), sharedInputs=True)
                .combine(ee.Reducer.count().unweighted(), sharedInputs=True))
    diff_d = diffs.reduceRegion(diff_red, **geo)

    info = ee.Dictionary({
        "export_raw": raw_row.toDictionary(), "export_raw_names": raw_row.propertyNames(),
        "export_filled": filled.toDictionary(), "export_filled_names": filled.propertyNames(),
        "counts": count_d, "max": max_d, "diff": diff_d,
        "gated_index": gated.get("system:index"), "granule_so2": granule_meta(raw),
        "n_no2": no2_coll.size(), "n_aer": aer_coll.size(),
        "granule_no2": ee.Algorithms.If(no2_coll.size().gt(0), granule_meta(ee.Image(no2_coll.first())), None),
        "granule_aer": ee.Algorithms.If(aer_coll.size().gt(0), granule_meta(ee.Image(aer_coll.first())), None),
    }).getInfo()
    return info


def _fp_class(n_vert: float | None, lat_max: float | None, lat_min: float | None) -> str:
    """Класс следа: весь мир (кольцо из 5 точек через оба полюса), с вершиной у полюса, полоса."""
    if n_vert is None or lat_max is None or lat_min is None:
        return "unknown"
    if n_vert <= 5 and lat_max >= 89.999 and lat_min <= -89.999:
        return "world"
    if lat_max >= POLE_LAT:
        return "polar"
    return "strip"


def summarise_row(r: dict, info: dict) -> dict:
    """Плоская сводка строки для таблицы отчёта."""
    raw_names = set(info.get("export_raw_names") or [])
    filled_names = set(info.get("export_filled_names") or [])
    ex_raw = info.get("export_raw") or {}
    ex_fill = info.get("export_filled") or {}
    cnt = info.get("counts") or {}
    mx = info.get("max") or {}
    g = {k: info.get(f"granule_{k}") or {} for k in ("so2", "no2", "aer")}
    return {
        "plan": r["plan"], "month": f"{r['year']}-{int(r['month']):02d}", "source_id": r["source_id"],
        "source_name": r["source_name"], "orbit": r["orbit"], "orbit_state": r["orbit_state"],
        "table_cell": r["cell"], "table_aai_max_over": r.get("aai_max_over"),
        "table_n_over": r["n_over"], "table_n_valid": r["n_valid"], "table_n_window": r["n_window"],
        "table_a_max": r["a_max"],
        "repro_n_over": ex_raw.get("n_over"), "repro_n_valid": ex_raw.get("n_valid"),
        "repro_n_window": ex_raw.get("n_window"), "repro_a_max": ex_raw.get("a_max"),
        # у редьюсера без пикселей свойство либо отсутствует, либо null: различаем оба случая
        "repro_aai_raw": ex_raw.get("aai_max_over"),
        "repro_aai_raw_present": "aai_max_over" in raw_names,
        "repro_aai_filled": ex_fill.get("aai_max_over"),
        "repro_aai_filled_present": "aai_max_over" in filled_names,
        "n_over": cnt.get("n_over"), "over_aai_raw": cnt.get("over_aai_raw"),
        "over_aai_gated": cnt.get("over_aai_gated"),
        "over_aai_unmask_fp_true": cnt.get("over_aai_unmask_fp_true"),
        "over_aai_unmask_fp_false": cnt.get("over_aai_unmask_fp_false"),
        "over_aai_raw_finite": cnt.get("over_aai_raw_finite"),
        "over_aai_no2": cnt.get("over_aai_no2"), "over_aai_aer": cnt.get("over_aai_aer"),
        "win_aai_raw": cnt.get("win_aai_raw"), "win_so2_raw": cnt.get("win_so2_raw"),
        "win_a_valid": cnt.get("win_a_valid"), "win_px": cnt.get("win_px"),
        "max_raw": mx.get("raw"), "max_export_path": mx.get("export_path"),
        "max_unmask_fp_false": mx.get("unmask_fp_false"), "max_no2": mx.get("no2"), "max_aer": mx.get("aer"),
        "diff": info.get("diff"),
        "gated_index_matches": info.get("gated_index") == r["orbit"],
        "n_no2": info.get("n_no2"), "n_aer": info.get("n_aer"),
        **{f"{k}_{f}": g[k].get(f) for k in ("so2", "no2", "aer")
           for f in ("index", "processor_version", "fp_n_vertices", "fp_lat_max", "fp_lat_min")},
        **{f"{k}_fp_class": _fp_class(g[k].get("fp_n_vertices"), g[k].get("fp_lat_max"), g[k].get("fp_lat_min"))
           for k in ("so2", "no2", "aer")},
    }


# ---------------------------------------------------------------- 3. перепись следов (GEE, метаданные)

def census_month(key: str, y: int, m: int) -> list[dict]:
    """Все гранулы продукта за месяц: индекс, время, версия процессора и сводка следа."""
    d0, d1 = v3lib.month_range(y, m)
    coll = ee.ImageCollection(COLLECTIONS[key]).filterDate(d0, d1)

    def one(im: ee.Image) -> ee.Feature:
        fp = ee.Geometry(im.get("system:footprint"))
        flat = ee.List(fp.coordinates()).flatten()
        n = flat.size()
        lats = ee.List.sequence(1, n.subtract(1), 2).map(lambda i: flat.get(i))
        return ee.Feature(None, {
            "index": im.get("system:index"), "t": im.get("system:time_start"),
            "processor_version": im.get("PROCESSOR_VERSION"), "lat_max": im.get("LAT_MAX"),
            "l3_processing_time": im.get("L3_PROCESSING_TIME"),
            "fp_n_vertices": n.divide(2), "fp_lat_max": lats.reduce(ee.Reducer.max()),
            "fp_lat_min": lats.reduce(ee.Reducer.min())})

    feats = ee.FeatureCollection(coll.map(one)).getInfo()["features"]
    out = []
    for f in feats:
        p = f["properties"]
        p["fp_class"] = _fp_class(p.get("fp_n_vertices"), p.get("fp_lat_max"), p.get("fp_lat_min"))
        out.append(p)
    return out


def census_summary(census: dict, states: pd.DataFrame, gas_orbits: set) -> dict:
    """Классы следа по месяцам, сопряжённость класса с состоянием пролёта и границы «полярных» следов."""
    rows = [dict(p, month=month) for month, ps in census.items() for p in ps]
    cen = pd.DataFrame(rows)
    cen["date"] = pd.to_datetime(cen["t"], unit="ms").dt.strftime("%Y-%m-%d")

    def state_of(idx: str) -> str:
        if idx in states.index:
            return str(states.at[idx, "state"])
        return "rows_without_over" if idx in gas_orbits else "not_in_table"

    cen["state"] = cen["index"].map(state_of)
    by_month = []
    for month, part in cen.groupby("month"):
        rec = {"month": month, "granules": int(len(part))}
        rec.update({f"fp_{k}": int(v) for k, v in part["fp_class"].value_counts().items()})
        rec["processor_versions"] = sorted(str(v) for v in part["processor_version"].dropna().unique())
        rec["in_table_with_over"] = int(part["state"].isin(["all_empty", "no_empty", "mixed"]).sum())
        by_month.append(rec)
    tab = cen[cen["state"].isin(["all_empty", "no_empty", "mixed"])]
    cross = pd.crosstab(tab["fp_class"], tab["state"])
    polar = cen[cen["fp_class"] == "polar"]
    non_world = cen[cen["fp_class"] != "world"]
    ranges = []
    for y, part in polar.groupby(polar["date"].str[:4]):
        ranges.append({"year": y, "first": str(part["date"].min()), "last": str(part["date"].max()),
                       "n": int(len(part))})
    return {
        "by_month": by_month,
        "crosstab_fp_class_by_state": {str(k): {str(kk): int(vv) for kk, vv in v.items()}
                                       for k, v in cross.to_dict(orient="index").items()},
        "polar_date_ranges": ranges,
        "first_non_world": None if non_world.empty else
        {"date": str(non_world["date"].min()),
         "index": str(non_world.sort_values("t")["index"].iloc[0])},
        "last_world_before_first_non_world": None if non_world.empty else
        str(cen[(cen["fp_class"] == "world") & (cen["t"] < non_world["t"].min())]["date"].max()),
    }


# ---------------------------------------------------------------- 4. два дня с групповыми срабатываниями

def pass_stats(y: int, m: int, orbit: str, s: float, c: float, cfg: dict) -> dict:
    """Один getInfo на пролёт: артефакт нормировки по всей полосе или локальное превышение.

    Считается на сетке оценки шума экспорта (SCALE_STAT_M в v3lib.CRS, tileScale как в экспорте):
    повтор статистики шума по чистым ячейкам области (n_clean, s, c), доли ячеек с a ≥ T и a ≤ -T
    по чистым ячейкам области, по району `box` (все валидные и чистые ячейки) и по чистым ячейкам
    рядом со скоплением окон и вдали от него; в окнах `windows` на сетке продукта: средние углы
    наблюдения и Солнца, медиана d и максимум a. a строится с s и c пролёта из таблицы.
    """
    from coverage_census import study_area  # тот же модуль, что у экспорта

    comp = v3lib.monthly_composite(GAS, y, m)
    v_m = comp.select("v").updateMask(comp.select("observed"))
    gated = ee.Image(v3lib.gated_collection(GAS, y, m).filter(ee.Filter.eq("system:index", orbit)).first())
    d0, d1 = v3lib.month_range(y, m)
    raw = ee.Image(ee.ImageCollection(COLLECTIONS["SO2"]).filterDate(d0, d1)
                   .filter(ee.Filter.eq("system:index", orbit)).first())
    d = gated.select("v").subtract(v_m).rename("d")
    a = d.subtract(c).divide(s).rename("a")
    clean = v3lib.clean_mask(from_asset=True).eq(1)
    area = study_area()
    stat = {"scale": export.SCALE_STAT_M, "crs": v3lib.CRS, "maxPixels": int(1e9), "tileScale": export.TILE_SCALE}
    ind = a.gte(export.T_PROBE).rename("hi").addBands(a.lte(-export.T_PROBE).rename("lo"))
    shares = ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True)
    pct = ee.Reducer.percentile([10, 25, 50, 75, 90]).combine(ee.Reducer.count(), sharedInputs=True)
    lon0, lat0, lon1, lat1 = cfg["box"]
    box = ee.Geometry.Rectangle([lon0, lat0, lon1, lat1], None, False)
    wins = {sid: enrich.source_window(GAS, sid) for sid in cfg["windows"]}
    near_pt = wins[cfg["near_source"]].centroid(1000)
    near = near_pt.buffer(NEAR_KM * 1000, 1000)
    far = area.difference(near_pt.buffer(FAR_KM * 1000, 1000), 1000)
    out = {
        # повтор статистики шума экспорта: те же ячейки, сетка и редьюсер
        "noise_area_clean": d.updateMask(clean).reduceRegion(
            ee.Reducer.percentile([25, 50, 75]).combine(ee.Reducer.count(), sharedInputs=True), area, **stat),
        "shares_area_clean": ind.updateMask(clean).reduceRegion(shares, area, **stat),
        "d_box_all": d.reduceRegion(pct, box, **stat),
        "shares_box_all": ind.reduceRegion(shares, box, **stat),
        "d_box_clean": d.updateMask(clean).reduceRegion(pct, box, **stat),
        "shares_box_clean": ind.updateMask(clean).reduceRegion(shares, box, **stat),
        "shares_near_clean": ind.updateMask(clean).reduceRegion(shares, near, **stat),
        "shares_far_clean": ind.updateMask(clean).reduceRegion(shares, far, **stat),
    }
    geo_p = {"scale": v3lib.PRODUCT_SCALE_M, "crs": "EPSG:4326", "maxPixels": int(1e9)}
    wstack = (raw.select("sensor_zenith_angle").updateMask(a.mask()).rename("vza")
              .addBands(raw.select("solar_zenith_angle").updateMask(a.mask()).rename("sza")))
    for sid, w in wins.items():
        out[f"win_{sid}"] = ee.Dictionary({
            "angles": wstack.reduceRegion(ee.Reducer.mean(), w, **geo_p),
            "d": d.reduceRegion(ee.Reducer.median().combine(ee.Reducer.count(), sharedInputs=True), w, **geo_p),
            "a_max": a.reduceRegion(ee.Reducer.max(), w, **geo_p)})
    return ee.Dictionary(out).getInfo()


def same_day() -> dict:
    """Целевые и опорные пролёты двух дней: s, c, n_clean из таблицы и пробы GEE по каждому."""
    res: dict = {"config": {"near_km": NEAR_KM, "far_km": FAR_KM, "t_probe": export.T_PROBE,
                            "scale_stat_m": export.SCALE_STAT_M, "tile_scale": export.TILE_SCALE,
                            "stat_crs": v3lib.CRS, "days": SAME_DAY}, "passes": []}
    for day, cfg in SAME_DAY.items():
        y, m = int(day[:4]), int(day[5:7])
        rows = pd.read_csv(EP / f"rows_{GAS}_{y}_{m:02d}.csv")
        for role, orbit in [("target", cfg["target"])] + [("ref", o) for o in cfg["refs"]]:
            part = rows[rows["orbit"] == orbit]
            if part.empty:
                print(f"{day}: пролёт {orbit} не найден в таблице", flush=True)
                continue
            s, c = float(part["s"].iloc[0]), float(part["c"].iloc[0])
            rec = {"day": day, "role": role, "orbit": orbit, "s": s, "c": c,
                   "n_clean": int(part["n_clean"].iloc[0]), "windows": int(len(part)),
                   "windows_a_max_ge8": int((part["a_max"] >= 8).sum()),
                   "px_share_over": float(part["n_over"].sum() / part["n_valid"].sum()),
                   "px_share_under": float(part["n_under"].sum() / part["n_valid"].sum()),
                   "d_mean_windows_p50": float((part["d_sum"] / part["n_valid"]).median())}
            t0 = time.time()
            try:
                rec["gee"] = pass_stats(y, m, orbit, s, c, cfg)
            except Exception as e:  # пролёт без пробы не молча: полный traceback в журнал
                traceback.print_exc()
                rec["error"] = f"{type(e).__name__}: {e}"
            rec["seconds"] = round(time.time() - t0, 1)
            print(f"{day} {role} {orbit}: {rec['seconds']} с", flush=True)
            res["passes"].append(rec)
    return res


def report_same_day(sd: dict) -> None:
    """Таблица для раздела отчёта о двух днях."""
    print("\n## Два дня с групповыми срабатываниями\n")
    print("| день | пролёт | роль | n_clean табл./проба | s | c | доля a≥4 / a≤-4, чистые ячейки области | "
          "район: доля a≥4 / a≤-4 (все ячейки), медиана d | чистые ячейки рядом / вдали: доля a≥4 | "
          "VZA / SZA в окне скопления, a_max |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for p in sd["passes"]:
        g = p.get("gee") or {}
        na = g.get("noise_area_clean") or {}
        sa = g.get("shares_area_clean") or {}
        sb = g.get("shares_box_all") or {}
        db = g.get("d_box_all") or {}
        sn = g.get("shares_near_clean") or {}
        sf = g.get("shares_far_clean") or {}
        near_sid = SAME_DAY[p["day"]]["near_source"]
        w = g.get(f"win_{near_sid}") or {}
        ang = w.get("angles") or {}
        print(f"| {p['day']} | {p['orbit'][:15]} | {p['role']} | {_n(p['n_clean'])} / {_n(na.get('d_count'))} | "
              f"{_n(p['s'], 1)} | {_n(p['c'], 1)} | {_n(sa.get('hi_mean'), 3)} / {_n(sa.get('lo_mean'), 3)} "
              f"(ячеек {_n(sa.get('hi_count'))}) | {_n(sb.get('hi_mean'), 3)} / {_n(sb.get('lo_mean'), 3)}, "
              f"{_n(db.get('d_p50'), 0)} | {_n(sn.get('hi_mean'), 3)} ({_n(sn.get('hi_count'))}) / "
              f"{_n(sf.get('hi_mean'), 3)} ({_n(sf.get('hi_count'))}) | {_n(ang.get('vza'), 1)} / "
              f"{_n(ang.get('sza'), 1)}, {_n((w.get('a_max') or {}).get('a'), 1)} |")


# ---------------------------------------------------------------- вывод

def _n(x: object, nd: int = 0) -> str:
    """Число для таблицы Markdown: пусто для None, иначе с запятой как десятичным знаком."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "нет"
    if isinstance(x, bool):
        return "да" if x else "нет"
    if isinstance(x, (int, np.integer)) or (isinstance(x, float) and nd == 0 and float(x).is_integer()):
        return f"{int(x):,}".replace(",", " ")
    return f"{float(x):.{nd}f}".replace(".", ",")


def report(data: dict) -> None:
    """Сводные таблицы для отчёта (Markdown) по готовому JSON."""
    print("\n## Таблицы: месяцы с пустыми ячейками\n")
    print("| месяц | строк с n_over>0 | пусто | -999 | число | пусто при покрытии ≥ 0,5 |")
    print("|---|---|---|---|---|---|")
    tot = 0
    for rec in data["tables"]["months"]:
        if rec["empty_over"] or rec["month"] in ("2023-05", "2023-09", "2024-03", "2024-09", "2025-03", "2025-09"):
            print(f"| {rec['month']} | {_n(rec['rows_over'])} | {_n(rec['empty_over'])} | {_n(rec['none_over'])} | "
                  f"{_n(rec['number_over'])} | {_n(rec['empty_over_cov'])} |")
            tot += rec["empty_over_cov"]
    print(f"\nвсего пустых при покрытии ≥ 0,5: {_n(tot)}")
    print("\n## Границы полосы по пролётам\n")
    for e in data["tables"]["band_edges"]:
        print(f"- {e['year']}: {e['first_empty']} ... {e['last_empty']}; пролётов внутри {e['orbits_inside']}, "
              f"все пусты {e['all_empty_inside']}, ни одной пустой {e['no_empty_inside']}, смешанных "
              f"{e['mixed_inside']}; часы UTC «целых» {e['no_empty_utc_hours']}")
    print("\n## Строки пробы\n")
    print("| строка | пролёт | в таблице | n_over табл./проба | aai_max_over проба (путь экспорта) | "
          "валиден: сырой / ворота / unmask True / unmask False / NO2 / AER_AI | max: сырой / NO2 / AER_AI | "
          "след SO2 | версия |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s in data["rows_summary"]:
        cell = "пусто" if s["table_cell"] == "empty" else _n(s["table_aai_max_over"], 3)
        rep = ("нет свойства" if not s["repro_aai_filled_present"] else
               ("null" if s["repro_aai_filled"] is None else _n(s["repro_aai_filled"], 3)))
        print(f"| {s['plan']}: {s['source_name']} | {s['orbit'][:15]} ({s['orbit_state']}) | {cell} | "
              f"{_n(s['table_n_over'])} / {_n(s['repro_n_over'])} | {rep} | "
              f"{_n(s['over_aai_raw'])} / {_n(s['over_aai_gated'])} / {_n(s['over_aai_unmask_fp_true'])} / "
              f"{_n(s['over_aai_unmask_fp_false'])} / {_n(s['over_aai_no2'])} / {_n(s['over_aai_aer'])} | "
              f"{_n(s['max_raw'], 3)} / {_n(s['max_no2'], 3)} / {_n(s['max_aer'], 3)} | "
              f"{s['so2_fp_class']} ({_n(s['so2_fp_n_vertices'])} верш.) | {s['so2_processor_version']} |")
    if data.get("census"):
        cs = data["census"]["summary"]
        print("\n## Перепись следов L3_SO2: класс следа × состояние пролёта в таблице\n")
        states = sorted({st for v in cs["crosstab_fp_class_by_state"].values() for st in v})
        print("| класс следа | " + " | ".join(states) + " |")
        print("|---|" + "---|" * len(states))
        for k, v in cs["crosstab_fp_class_by_state"].items():
            print(f"| {k} | " + " | ".join(_n(v.get(st, 0)) for st in states) + " |")
        print("\n| месяц | гранул | world | polar | strip | версии процессора |")
        print("|---|---|---|---|---|---|")
        for rec in cs["by_month"]:
            print(f"| {rec['month']} | {rec['granules']} | {rec.get('fp_world', 0)} | {rec.get('fp_polar', 0)} | "
                  f"{rec.get('fp_strip', 0)} | {', '.join(rec['processor_versions'])} |")
        print("\nполярные следы по годам:", cs["polar_date_ranges"])
        print("первый след не «весь мир»:", cs["first_non_world"], "| последний «весь мир» перед ним:",
              cs["last_world_before_first_non_world"])
        for key, recs in (data["census"].get("extra_summary") or {}).items():
            print(f"\n{key}: " + "; ".join(f"{k} {v}" for k, v in recs.items()))


# ---------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-census", action="store_true", help="без переписи следов")
    ap.add_argument("--no-rows", action="store_true", help="без проб строк")
    ap.add_argument("--report-only", action="store_true", help="сводка из готового JSON")
    ap.add_argument("--same-day", action="store_true",
                    help="только два дня с групповыми срабатываниями; результат дописывается в готовый JSON")
    args = ap.parse_args()
    if args.report_only:
        data = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        report(data)
        if data.get("same_day"):
            report_same_day(data["same_day"])
        return 0
    if args.same_day:
        data = json.loads(OUT_JSON.read_text(encoding="utf-8")) if OUT_JSON.exists() else {}
        data["same_day"] = same_day()
        data["same_day"]["run_date"] = time.strftime("%Y-%m-%d")
        OUT_JSON.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")
        report_same_day(data["same_day"])
        print(f"\nзаписано -> {OUT_JSON}", flush=True)
        return 0

    t_start = time.time()
    prov = json.loads((EP / "rows_SO2_2019-2025.provenance.json").read_text(encoding="utf-8"))["assets"]
    df = load_tables(GAS)
    states = orbit_states(df)
    months = scan_months(df)
    edges = band_edges(states)
    print(f"таблицы {GAS}: строк {len(df)}, пролётов с n_over > 0 {len(states)}, смешанных "
          f"{int((states['state'] == 'mixed').sum())}", flush=True)
    data: dict = {
        "config": {"probe_version": PROBE_VERSION, "run_date": time.strftime("%Y-%m-%d"), "gas": GAS,
                   "collections": COLLECTIONS, "aai_band": AAI_BAND, "t_probe": export.T_PROBE,
                   "aai_none": export.AAI_NONE, "product_scale_m": v3lib.PRODUCT_SCALE_M,
                   "reduce_crs": "EPSG:4326", "window_km": enrich.WINDOW_KM, "cover_min": COVER_MIN,
                   "n_over_min": N_OVER_MIN, "match_s": MATCH_S, "pole_lat": POLE_LAT, "plan": PLAN,
                   "cross_check": CROSS_CHECK, "algorithm_version": v3lib.ALGORITHM_VERSION,
                   "export_criterion": export.CRITERION,
                   "note": "только чтение: синхронные getInfo, без экспортов и записи в ассеты"},
        "tables": {"months": months, "band_edges": edges,
                   "orbit_state_counts": {k: int(v) for k, v in states["state"].value_counts().items()}},
    }

    if not args.no_rows:
        picked = pick_rows(df, states)
        data["config"]["table_run_ids"] = sorted({prov.get(f"{r['year']}-{int(r['month']):02d}", {}).get("run_id", "?")
                                                  for r in picked})
        data["rows"], data["rows_summary"] = [], []
        for i, r in enumerate(picked, 1):
            t0 = time.time()
            print(f"[{i}/{len(picked)}] {r['plan']}: {r['source_id']} {r['source_name']} {r['orbit']} "
                  f"({r['orbit_state']}, ячейка {r['cell']})", flush=True)
            try:
                info = probe_row(r)
            except Exception as e:  # строка не должна ронять пробу, но ошибка пишется полностью
                traceback.print_exc()
                data["rows"].append({"row": r, "error": f"{type(e).__name__}: {e}"})
                continue
            sec = round(time.time() - t0, 1)
            summ = summarise_row(r, info)
            summ["seconds"] = sec
            data["rows"].append({"row": r, "gee": info, "seconds": sec})
            data["rows_summary"].append(summ)
            print(f"    {sec} с: n_over табл. {summ['table_n_over']} / проба {summ['repro_n_over']}; "
                  f"aai экспорта {summ['repro_aai_filled']} (свойство {summ['repro_aai_filled_present']}); "
                  f"валиден у пикселей a≥T: сырой {summ['over_aai_raw']}, ворота {summ['over_aai_gated']}, "
                  f"unmask True {summ['over_aai_unmask_fp_true']}, unmask False {summ['over_aai_unmask_fp_false']}, "
                  f"NO2 {summ['over_aai_no2']}, AER {summ['over_aai_aer']}; след {summ['so2_fp_class']}", flush=True)
            OUT_JSON.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")

    if not args.no_census:
        census: dict = {}
        so2_months = sorted({(int(y), int(m)) for y, m in df[["year", "month"]].drop_duplicates().itertuples(index=False)})
        for y, m in so2_months:
            t0 = time.time()
            try:
                census[f"{y}-{m:02d}"] = census_month("SO2", y, m)
            except Exception:  # месяц без переписи не молча: полный traceback в журнал
                traceback.print_exc()
                continue
            classes = pd.Series([p["fp_class"] for p in census[f"{y}-{m:02d}"]]).value_counts().to_dict()
            print(f"перепись SO2 {y}-{m:02d}: гранул {len(census[f'{y}-{m:02d}'])}, классы {classes}, "
                  f"{time.time() - t0:.0f} с", flush=True)
        summary = census_summary(census, states, set(df["orbit"]))
        extra, extra_summary = {}, {}
        for key, y, m in CENSUS_EXTRA:
            try:
                ps = census_month(key, y, m)
            except Exception:
                traceback.print_exc()
                continue
            extra[f"{key} {y}-{m:02d}"] = ps
            extra_summary[f"{key} {y}-{m:02d}"] = {k: int(v) for k, v in
                                                     pd.Series([p["fp_class"] for p in ps]).value_counts().items()}
            print(f"перепись {key} {y}-{m:02d}: {extra_summary[f'{key} {y}-{m:02d}']}", flush=True)
        # единственный пролёт NO₂ с пустыми строками (март 2024): класс его следа
        no2 = load_tables("NO2")
        no2_empty = sorted(no2.loc[(no2["cell"] == "empty") & (no2["n_over"] > 0), "orbit"].unique().tolist())
        no2_meta = {p["index"]: p for p in extra.get("NO2 2024-03", [])}
        data["census"] = {"so2": census, "summary": summary, "extra": extra, "extra_summary": extra_summary,
                          "no2_empty_orbits": {o: no2_meta.get(o) for o in no2_empty}}
        OUT_JSON.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")

    data["config"]["seconds_total"] = round(time.time() - t_start, 1)
    OUT_JSON.write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")
    report(data)
    print(f"\nзаписано -> {OUT_JSON} ({data['config']['seconds_total']} с)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
