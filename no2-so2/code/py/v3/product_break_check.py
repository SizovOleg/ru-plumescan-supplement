"""Задевает ли смена процессора L2 критерий устойчивости каталога (решение архитектора 2026-09-26, п. 5).

Только чтение локальных файлов, GEE не нужен:
    docs/v3/catalog/monthly_{gas}_2019-2025.json   месячные записи полей (z, z_max, bg_mad, l2_processor)
    docs/v3/catalog/sources_{gas}_2019-2025.geojson  years_active, ярус, положение полей
    docs/v3/l2_processor_versions.json               смены версий (сценарий l2_processor_versions.py)

Что считается (уровень «field»):
    по годам        активный сезон (SO₂ апрель-август, NO₂ апрель-сентябрь): наблюдённые поле-месяцы,
                    доля активных (z_max ≥ z_min, как n_months_active в catalog_build.step_sources),
                    квантили z и z_max у всех наблюдённых и у активных;
    2025 против     критерий Манна-Уитни для z и z_max (все наблюдённые и активные), парная разность
    2019-2024       медиан z_max поля за год против остальных лет 2019-2024 (для каждого года);
    зависимость     сколько полей активны в году Y по years_active каталога и у скольких из них
    состава от Y    лет активности не больше двух; то же по годовому аналогу критерия устойчивости
                    (окно K = 3 наблюдённых месяца внутри года по z_max поля, год активен, если
                    максимум медианы окна ≥ z_min): у скольких полей без года Y остаётся < 2 лет;
    ступени фона    медиана bg_mad по полям за месяц, делённая на медиану того же календарного
                    месяца за все годы (снимает сезон); у каждой смены версии ступень = медиана
                    отношения за ≤ 3 месяца после месяца смены / за ≤ 3 месяца до него (только
                    месяцы, где наблюдено ≥ 100 полей); шкала: те же ступени в месяцах, где версия
                    до и после одна и та же.

Выход: docs/v3/product_break_check.json, сводка печатается.

Использование:
    python -X utf8 src/py/v3/product_break_check.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CATALOG_DIR = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
VERSIONS = _REPO_ROOT / "docs" / "v3" / "l2_processor_versions.json"
OUT = v3lib.report_dir() / "product_break_check.json"
YEARS = range(2019, 2026)
NEW_YEAR = 2025
K = 3  # окно устойчивости, как catalog_build.K
SEASON = {"SO2": range(4, 9), "NO2": range(4, 10)}
STEP_MONTHS = 3
STEP_MIN_FIELDS = 100


def q(values: list[float]) -> list[float] | None:
    return [round(float(x), 2) for x in np.percentile(values, [25, 50, 75, 90])] if values else None


def load(gas: str) -> tuple[list[dict], list[dict], float]:
    src = json.loads((CATALOG_DIR / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    rows = [r for r in v3lib.load_series(CATALOG_DIR / f"monthly_{gas}_2019-2025.json", v3lib.series_stamp(src),
                                         must_exist=True, allow_legacy=True,
                                         expect_ids={f["properties"]["id"] for f in src["features"]},
                                         expect_months=v3lib.period_months((2019, 2025)),
                                         accept_catalog_hashes=v3lib.accepted_catalog_hashes(src.get("config") or {}))
            if r["level"] == "field"]
    fields = [f["properties"] for f in src["features"] if f["properties"]["level"] == "field"]
    return rows, fields, float(src["config"]["z_min"])


def season_rows(rows: list[dict], gas: str) -> list[dict]:
    return [r for r in rows if r["month"] in SEASON[gas] and r["observed"]
            and r["z"] is not None and r["z_max"] is not None]


def by_year(season: list[dict], z_min: float) -> dict:
    out = {}
    for y in YEARS:
        s = [r for r in season if r["year"] == y]
        a = [r for r in s if r["z_max"] >= z_min]
        out[y] = {"n_observed": len(s), "n_active": len(a), "active_share": round(len(a) / len(s), 3) if s else None,
                  "z_all_q": q([r["z"] for r in s]), "z_max_all_q": q([r["z_max"] for r in s]),
                  "z_active_q": q([r["z"] for r in a]), "z_max_active_q": q([r["z_max"] for r in a]),
                  "bg_mad_median": round(float(np.median([r["bg_mad"] for r in s])), 3) if s else None,
                  "exc_median": round(float(np.median([r["exc"] for r in s])), 3) if s else None}
    return out


def new_vs_old(season: list[dict], z_min: float) -> dict:
    """Манн-Уитни 2025 против 2019-2024 и парная разность медиан z_max поля по годам."""
    old = [r for r in season if r["year"] < NEW_YEAR]
    new = [r for r in season if r["year"] == NEW_YEAR]
    res = {}
    for key in ("z", "z_max"):
        for sub, pick in (("all", lambda r: True), ("active", lambda r: r["z_max"] >= z_min)):
            a, b = [r[key] for r in new if pick(r)], [r[key] for r in old if pick(r)]
            res[f"mw_p_{key}_{sub}"] = float(mannwhitneyu(a, b).pvalue) if a and b else None
    per_field: dict[str, dict[int, list[float]]] = defaultdict(lambda: defaultdict(list))
    for r in season:
        per_field[r["id"]][r["year"]].append(r["z_max"])
    paired = {}
    for y in YEARS:
        d = []
        for yy in per_field.values():
            ref = [v for yr, vv in yy.items() if yr != y and yr < NEW_YEAR for v in vv]
            if y in yy and ref:
                d.append(float(np.median(yy[y]) - np.median(ref)))
        paired[y] = {"n_fields": len(d), "median_diff": round(float(np.median(d)), 3) if d else None,
                     "share_positive": round(float(np.mean(np.array(d) > 0)), 3) if d else None}
    res["paired_z_max"] = paired
    return res


def yearly_analog(rows: list[dict], z_min: float) -> dict[str, dict[int, bool]]:
    """Годовой аналог критерия устойчивости по z_max поля: год активен, если в нём есть окно из K
    наблюдённых месяцев с медианой ≥ z_min (в каталоге то же считается по ячейкам, не по полю)."""
    per: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        per[r["id"]].append(r)
    out = {}
    for fid, s in per.items():
        s.sort(key=lambda r: (r["year"], r["month"]))
        act = {}
        for y in YEARS:
            z = [r["z_max"] for r in s if r["year"] == y and r["observed"] and r["z_max"] is not None]
            w = [float(np.median(z[i:i + K])) for i in range(len(z) - K + 1)]
            act[y] = bool(w) and max(w) >= z_min
        out[fid] = act
    return out


def dependency(rows: list[dict], fields: list[dict], z_min: float) -> dict:
    props = {p["id"]: p for p in fields}
    analog = yearly_analog(rows, z_min)
    res = {"n_fields": len(fields), "years": {}}
    for y in YEARS:
        in_y = [p for p in fields if y in p["years_active"]]
        dep = [fid for fid, a in analog.items() if a[y] and sum(v for yr, v in a.items() if yr != y) < 2]
        res["years"][y] = {"catalog_active": len(in_y),
                           "catalog_active_with_le2_years": sum(1 for p in in_y if p["n_years_active"] <= 2),
                           "analog_active": sum(1 for a in analog.values() if a[y]),
                           "analog_dependent": len(dep)}
    res["analog_n_active_years"] = {n: sum(1 for a in analog.values() if sum(a.values()) == n) for n in range(8)}
    res["dependent_on_new_year"] = [
        {"id": fid, "cells": props[fid]["cells"], "tier": props[fid].get("tier"), "position": props[fid].get("position"),
         "object_name": props[fid].get("object_name"), "catalog_years_active": props[fid]["years_active"],
         "analog_years_active": [y for y, v in analog[fid].items() if v]}
        for fid, a in analog.items() if a[NEW_YEAR] and sum(v for yr, v in a.items() if yr != NEW_YEAR) < 2]
    return res


def version_steps(rows: list[dict], gas: str) -> dict:
    """Помесячный нормированный разброс фона и ступени на сменах версии процессора."""
    per: dict[tuple[int, int], list[dict]] = defaultdict(list)
    for r in rows:
        if r["observed"] and r["bg_mad"] is not None:
            per[(r["year"], r["month"])].append(r)
    med = {k: float(np.median([r["bg_mad"] for r in v])) for k, v in per.items()}
    cal: dict[int, list[float]] = defaultdict(list)
    for (_, m), v in med.items():
        cal[m].append(v)
    monthly = {f"{y}-{m:02d}": {"n_fields": len(per[(y, m)]), "bg_mad_median": round(v, 3),
                                "ratio_to_calendar": round(v / float(np.median(cal[m])), 3),
                                "l2_processor": per[(y, m)][0]["l2_processor"]}
               for (y, m), v in sorted(med.items())}
    good = [(ym, v) for ym, v in monthly.items() if v["n_fields"] >= STEP_MIN_FIELDS]

    def step_at(t: str) -> dict:
        # месяц смены смешанный и в ступень не входит; зимой SO₂ пуст, поэтому «после» может
        # начинаться через несколько месяцев и захватывать следующую версию (видно по after_versions)
        before = [v for ym, v in good if ym < t][-STEP_MONTHS:]
        after = [v for ym, v in good if ym > t][:STEP_MONTHS]
        rb = float(np.median([v["ratio_to_calendar"] for v in before])) if before else None
        ra = float(np.median([v["ratio_to_calendar"] for v in after])) if after else None
        return {"months_before": len(before), "months_after": len(after),
                "before_versions": sorted({v["l2_processor"] for v in before}),
                "after_versions": sorted({v["l2_processor"] for v in after}),
                "ratio_before": None if rb is None else round(rb, 3), "ratio_after": None if ra is None else round(ra, 3),
                "step": None if not (rb and ra) else round(ra / rb, 3)}

    changes = json.loads(VERSIONS.read_text(encoding="utf-8"))["gases"][gas]["changes"]
    steps = [{"from": c["from"], "to": c["to"], "date_utc": c["first_new_utc"], **step_at(c["first_new_utc"][:7])}
             for c in changes]
    # шкала: та же ступень в месяцах без смены версии (преобладающая версия месяца и соседей одна)
    change_months = {c["first_new_utc"][:7] for c in changes}
    null = [s["step"] for ym, _ in good if ym not in change_months
            for s in [step_at(ym)] if s["step"] is not None and len(s["before_versions"] + s["after_versions"]) == 2
            and s["before_versions"] == s["after_versions"]]
    null_q = [round(float(x), 3) for x in np.percentile(null, [5, 50, 95])] if null else None
    return {"monthly": monthly, "steps": steps, "null_steps": {"n": len(null), "p5_p50_p95": null_q}}


def main() -> int:
    result = {"season_months": {g: list(m) for g, m in SEASON.items()}, "gases": {}}
    for gas in ("SO2", "NO2"):
        rows, fields, z_min = load(gas)
        season = season_rows(rows, gas)
        r = {"z_min": z_min, "by_year": by_year(season, z_min), "new_vs_old": new_vs_old(season, z_min),
             "dependency": dependency(rows, fields, z_min), "version_steps": version_steps(rows, gas)}
        result["gases"][gas] = r
        print(f"== {gas} (z_min {z_min}, сезон {SEASON[gas][0]}-{SEASON[gas][-1]})")
        print("год  набл  актив  доля  | медиана z все/актив | медиана z_max все/актив | bg_mad")
        for y, s in r["by_year"].items():
            print(f"{y} {s['n_observed']:5d} {s['n_active']:5d} {s['active_share']:.3f} | "
                  f"{s['z_all_q'][1]:5.2f} {s['z_active_q'][1]:5.2f} | {s['z_max_all_q'][1]:5.2f} "
                  f"{s['z_max_active_q'][1]:5.2f} | {s['bg_mad_median']}")
        nv = r["new_vs_old"]
        print("Манн-Уитни 2025 против 2019-2024:", {k: round(v, 4) for k, v in nv.items() if k.startswith("mw_")})
        print("парная разность медиан z_max:", {y: v["median_diff"] for y, v in nv["paired_z_max"].items()})
        d = r["dependency"]
        print("зависимость от года:", {y: (v["catalog_active"], v["catalog_active_with_le2_years"],
                                        v["analog_active"], v["analog_dependent"]) for y, v in d["years"].items()})
        print("зависят от 2025:", [x["id"] for x in d["dependent_on_new_year"]])
        vs = r["version_steps"]
        print("ступени bg_mad:", [(s["to"], s["date_utc"][:10], s["step"], "+".join(s["after_versions"]))
                                  for s in vs["steps"]])
        print("ступени без смены версии (n, p5/p50/p95):", vs["null_steps"])
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"-> {OUT.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
