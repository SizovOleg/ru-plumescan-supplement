"""Нулевой контроль каталога 3.5.0 при отнесении полей к равнине по доле площади.

Каталог относит поле к равнине по центроиду, и порог z_min подобран по этому правилу
(`null_control_position.py --check`: отрицательных полей внутри равнины не больше 5 % положительных).
Редакция статьи «только по равнине» относит поле к равнине, если внутри равнины с акваторией Обской
губы лежит не менее трети его площади (`plain_membership_v350.py`, решение автора 2026-12-05). Скрипт
пересчитывает то же отношение при этом правиле: сегментирует растр устойчивости и его отрицательную
копию принятыми порогами каталога и относит каждое поле к равнине по доле площади.

Каталог, пороги и растры не меняются, расчётов на платформе нет. Самопроверки: счёт по центроиду
совпадает с отчётом `null_control_{gas}_{period}_check.json`; число положительных полей по доле площади
совпадает с таблицей принадлежности `plain_membership_v350.json`. С ключом `--lower-grid` то же отношение
считается для трёх значений сетки порога ниже принятого (шаг 0,2): проверка, что выбор порога по правилу
5 % не зависит от правила отнесения.

Вход: `docs/v3/catalog_v350/pers_{gas}_2019-2025.tif` и `..._neg.tif`.
Выход: `docs/v3/catalog_v350/plain_null_control_v350.json` и `.md`.

Использование:
    PYTHONIOENCODING=utf-8 python src/py/v3/plain_null_control_v350.py
    PYTHONIOENCODING=utf-8 python src/py/v3/plain_null_control_v350.py --lower-grid
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path
from typing import Any

from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform as shp_transform
from shapely.prepared import prep

sys.path.insert(0, str(Path(__file__).resolve().parent))

import null_control_position as nc  # noqa: E402
import plain_membership_v350 as pm  # noqa: E402
import segment as seg  # noqa: E402
import v3lib  # noqa: E402

SCRIPT_VERSION = "1.1"
GRID_STEP = 0.2  # шаг сетки порога z_min при подборе (как в калибровке каталога)
LOWER_STEPS = 3  # сколько значений сетки ниже принятого порога проверяется
PERIOD = "2019-2025"
CAT = pm.CAT
OUT_JSON = CAT / "plain_null_control_v350.json"
OUT_MD = CAT / "plain_null_control_v350.md"
TO_EASE = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}


def fail(msg: str) -> None:
    print(f"ОШИБКА: {msg}", file=sys.stderr)
    raise SystemExit(1)


def pct(x: float | None) -> str:
    return "нет" if x is None else f"{x * 100:.1f}".replace(".", ",") + " %"


def classify(bands: dict, tr: Any, crs: Any, gas: str, zapsib: Any, region: Any, region_prep: Any) -> dict:
    """Сегментирует растр порогами каталога и считает поля по двум правилам отнесения."""
    res = seg.segment(bands, tr, crs, gas)
    out: dict[str, Any] = {"total": 0, "by_centroid": {"inside_region": 0, "buffer": 0, "external_reference": 0},
                           "by_area": {"plain": 0, "buffer": 0, "external_reference": 0}, "plain_fields": []}
    for rec in res["fields"]:
        position = nc.position(rec["lon"], rec["lat"], zapsib)
        share = pm.area_share(shp_transform(TO_EASE, shape(rec["geometry"])), region, region_prep)
        cls = pm.article_class(share, position)
        out["total"] += 1
        out["by_centroid"][position] += 1
        out["by_area"][cls] += 1
        if cls == "plain":
            out["plain_fields"].append({"lon": rec["lon"], "lat": rec["lat"], "cells": rec["cells"],
                                        "share_plain_with_bay": round(share, 4), "position_catalog": position})
    return out


def lower_grid(gas: str, pos_bands: dict, neg_bands: dict, tr: Any, crs: Any, zapsib: Any, region: Any,
               region_prep: Any) -> list[dict]:
    """Отношение отрицательных полей к положительным на равнине при порогах ниже принятого."""
    saved = dict(seg.THRESHOLDS[gas])
    rows = []
    try:
        for k in range(1, LOWER_STEPS + 1):
            z = round(saved["z_min"] - k * GRID_STEP, 1)
            seg.THRESHOLDS[gas] = {**saved, "z_min": z}
            pos = classify(pos_bands, tr, crs, gas, zapsib, region, region_prep)
            neg = classify(neg_bands, tr, crs, gas, zapsib, region, region_prep)
            row = {"z_min": z}
            for rule, key in (("by_area", "plain"), ("by_centroid", "inside_region")):
                k_neg, n_pos = neg[rule][key], pos[rule][key]
                row[rule] = {"positive": n_pos, "negative": k_neg, "false_share": k_neg / n_pos,
                             "ci95": nc.share_interval(k_neg, n_pos)}
            rows.append(row)
            print(f"{gas}, z_min {z}: по доле площади {row['by_area']['positive']} / "
                  f"{row['by_area']['negative']} ({pct(row['by_area']['false_share'])}), по центроиду "
                  f"{row['by_centroid']['positive']} / {row['by_centroid']['negative']} "
                  f"({pct(row['by_centroid']['false_share'])})", flush=True)
    finally:
        seg.THRESHOLDS[gas] = saved
    return rows


def run_gas(gas: str, zapsib: Any, region: Any, region_prep: Any, with_lower_grid: bool) -> dict:
    """Положительные и отрицательные поля газа по двум правилам и отношение при правиле статьи."""
    pos_tif, neg_tif = CAT / f"pers_{gas}_{PERIOD}.tif", CAT / f"pers_{gas}_{PERIOD}_neg.tif"
    years = [int(x) for x in PERIOD.split("-")]
    m_pos, _ = v3lib.check_raster_pair(pos_tif, neg_tif, {"layers_version": v3lib.ALGORITHM_VERSION,
                                                          "gas": gas, "years": years})
    pos_bands, tr, crs = seg.load(pos_tif)
    neg_bands, _, _ = seg.load(neg_tif)
    pos = classify(pos_bands, tr, crs, gas, zapsib, region, region_prep)
    neg = classify(neg_bands, tr, crs, gas, zapsib, region, region_prep)

    # самопроверка 1: счёт по центроиду совпадает с заключительным контролем каталога
    ref = json.loads((CAT / f"null_control_{gas}_{PERIOD}_check.json").read_text(encoding="utf-8"))["rows"][0]
    for sign, got in (("positive", pos), ("negative", neg)):
        want = {k: ref[sign][k] for k in ("inside_region", "buffer", "external_reference")}
        if got["by_centroid"] != want:
            fail(f"{gas}: {sign} по центроиду {got['by_centroid']} не совпадает с отчётом контроля {want}")
    # самопроверка 2: положительных полей по доле площади столько же, сколько в таблице принадлежности
    n_table = len(pm.plain_ids(gas))
    if pos["by_area"]["plain"] != n_table:
        fail(f"{gas}: положительных полей равнины {pos['by_area']['plain']}, в таблице принадлежности {n_table}")

    grid = lower_grid(gas, pos_bands, neg_bands, tr, crs, zapsib, region, region_prep) if with_lower_grid else None
    k, n = neg["by_area"]["plain"], pos["by_area"]["plain"]
    kb, nb = neg["by_area"]["buffer"], pos["by_area"]["buffer"]
    kc, ncn = neg["by_centroid"]["inside_region"], pos["by_centroid"]["inside_region"]
    return {
        "threshold": dict(seg.THRESHOLDS[gas]),
        "provenance": {key: m_pos.get(key) for key in v3lib.PAIR_KEYS},
        "rasters_sha256": {pos_tif.name: nc.sha256(pos_tif), neg_tif.name: nc.sha256(neg_tif)},
        "positive": {key: pos[key] for key in ("total", "by_centroid", "by_area")},
        "negative": {key: neg[key] for key in ("total", "by_centroid", "by_area")},
        "negative_plain_fields": neg["plain_fields"],
        "false_share_plain_by_area": k / n, "false_share_plain_by_area_ci95": nc.share_interval(k, n),
        "false_share_plain_by_centroid": kc / ncn, "false_share_plain_by_centroid_ci95": nc.share_interval(kc, ncn),
        "false_share_buffer_by_area": kb / nb, "false_share_buffer_by_area_ci95": nc.share_interval(kb, nb),
        "false_max": nc.FALSE_MAX, "within_rule": (k / n) <= nc.FALSE_MAX,
        "lower_grid": grid,
        # выбор порога не зависит от правила отнесения, если ниже принятого порога отношение выше 5 %
        "same_threshold_choice": None if grid is None else all(
            r["by_area"]["false_share"] > nc.FALSE_MAX for r in grid),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lower-grid", action="store_true",
                    help="дополнительно пороги сетки ниже принятого (около 2 минут на значение)")
    args = ap.parse_args()
    seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
    zapsib = shape(json.loads(nc.ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    plain_ease = pm.load_plain_ease()
    region = pm.plain_with_bay(plain_ease)
    region_prep = prep(region)
    gases = {gas: run_gas(gas, zapsib, region, region_prep, args.lower_grid) for gas in pm.GASES}
    report = {
        "script_version": SCRIPT_VERSION, "date": dt.date.today().isoformat(), "period": PERIOD,
        "rule": {"share_min": round(pm.SHARE_MIN, 6), "closing_km": pm.CLOSING_KM,
                 "membership_script_version": pm.SCRIPT_VERSION},
        "gases": gases,
    }
    OUT_JSON.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# Нулевой контроль при отнесении к равнине по доле площади (каталог 3.5.0)",
        "",
        f"Скрипт `src/py/v3/plain_null_control_v350.py` {SCRIPT_VERSION}, прогон {report['date']}. Растры устойчивости "
        "и их отрицательные копии сегментированы принятыми порогами каталога; поле отнесено к равнине, если внутри "
        "равнины с акваторией Обской губы лежит не менее трети его площади (`plain_membership_v350.py`). Каталог, "
        "пороги и растры не менялись. Счёт по центроиду совпал с `null_control_*_check.json`, число положительных "
        "полей равнины совпало с таблицей принадлежности.",
        "",
        "| газ | порог z_min | положительных на равнине | отрицательных на равнине | отношение | интервал 95 % | "
        "по центроиду: положительных / отрицательных | отношение по центроиду |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for gas, g in gases.items():
        ci = g["false_share_plain_by_area_ci95"]
        lines.append(
            f"| {GAS_RU[gas]} | {str(g['threshold']['z_min']).replace('.', ',')} | {g['positive']['by_area']['plain']} "
            f"| {g['negative']['by_area']['plain']} | {pct(g['false_share_plain_by_area'])} "
            f"| {pct(ci[0])} - {pct(ci[1])} "
            f"| {g['positive']['by_centroid']['inside_region']} / {g['negative']['by_centroid']['inside_region']} "
            f"| {pct(g['false_share_plain_by_centroid'])} |")
    lines += ["", "В буфере по доле площади: " + "; ".join(
        f"{GAS_RU[gas]} отрицательных {g['negative']['by_area']['buffer']} на {g['positive']['by_area']['buffer']} "
        f"положительных, {pct(g['false_share_buffer_by_area'])}" for gas, g in gases.items()) + "."]
    if args.lower_grid:
        lines += ["", "Пороги сетки ниже принятого (положительных / отрицательных на равнине, отношение):", "",
                  "| газ | z_min | по доле площади | по центроиду |", "|---|---|---|---|"]
        for gas, g in gases.items():
            for r in g["lower_grid"]:
                a, c = r["by_area"], r["by_centroid"]
                lines.append(f"| {GAS_RU[gas]} | {str(r['z_min']).replace('.', ',')} "
                             f"| {a['positive']} / {a['negative']}, {pct(a['false_share'])} "
                             f"| {c['positive']} / {c['negative']}, {pct(c['false_share'])} |")
        lines += ["", "Выбор порога по правилу 5 % при отнесении по доле площади тот же, что по центроиду: " + "; ".join(
            f"{GAS_RU[gas]} {'да' if g['same_threshold_choice'] else 'нет'}" for gas, g in gases.items()) + "."]
    lines += ["", "Отрицательные поля, отнесённые к равнине по доле площади:", ""]
    for gas, g in gases.items():
        for f in g["negative_plain_fields"]:
            lines.append(f"- {GAS_RU[gas]}: {f['lon']:.2f}E {f['lat']:.2f}N, ячеек {f['cells']}, доля площади "
                         f"{pct(f['share_plain_with_bay'])}, класс каталога `{f['position_catalog']}`")
    lines += ["", "Происхождение: " + "; ".join(
        f"{GAS_RU[gas]} `params_hash` {str(g['provenance'].get('params_hash'))[:8]}, `config_id` "
        f"{g['provenance'].get('config_id')}, версия {g['provenance'].get('algorithm_version')}"
        for gas, g in gases.items()) + ". sha256 растров в json.", ""]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")
    for gas, g in gases.items():
        print(f"{gas}: по доле площади {g['positive']['by_area']['plain']} / {g['negative']['by_area']['plain']} "
              f"({pct(g['false_share_plain_by_area'])}), по центроиду "
              f"{g['positive']['by_centroid']['inside_region']} / {g['negative']['by_centroid']['inside_region']}")
    print(f"ГОТОВО: {OUT_JSON.name}, {OUT_MD.name}")


if __name__ == "__main__":
    main()
