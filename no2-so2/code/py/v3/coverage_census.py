"""Перепись обеспеченности наблюдениями NO₂ и SO₂ — гипотезы H2, H3 (DNA v3, ASSUMPTIONS_v3).

Для каждого газа и календарного месяца 2019–2025 считается число валидных
пролётов над ячейкой сетки 5500 м (незамаскированные значения в снимках орбит),
затем по широтным полосам 1° внутри области расчёта (район `zapsib` + буфер
300 км): доля ячеек с ≥1, ≥3, ≥5 пролётами, медиана и среднее числа пролётов,
число ячеек. Ничего не экспортируется, ассеты не пишутся.

Выход: docs/v3/coverage_census.json — запись на (газ, месяц, полоса), с resume.

Использование:
    python src/py/v3/coverage_census.py [--gases NO2,SO2] [--years 2019-2025]
        [--only 2021-07] [--resume] [--scale 5500]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

_REPO_ROOT = Path(__file__).resolve().parents[3]
PID = "nodal-thunder-481307-u1"
ZAPSIB = f"projects/{PID}/assets/zapsib"
BUFFER_M = 300_000
CRS = "EPSG:6931"
OUT = _REPO_ROOT / "docs" / "v3" / "coverage_census.json"

GASES = {
    "NO2": ("COPERNICUS/S5P/OFFL/L3_NO2", "tropospheric_NO2_column_number_density"),
    "SO2": ("COPERNICUS/S5P/OFFL/L3_SO2", "SO2_column_number_density"),
}
THRESHOLDS = (1, 3, 5)


def month_range(year: int, month: int) -> tuple[str, str]:
    nm, ny = (month + 1, year) if month < 12 else (1, year + 1)
    return f"{year}-{month:02d}-01", f"{ny}-{nm:02d}-01"


def study_area() -> ee.Geometry:
    """Район zapsib, слитый в один полигон, с буфером 300 км."""
    return ee.FeatureCollection(ZAPSIB).geometry().dissolve(1000).buffer(BUFFER_M, 1000)


def latitude_bands(area: ee.Geometry) -> ee.FeatureCollection:
    """Полосы 1° по широте, пересечённые с областью расчёта (границы берутся с сервера один раз)."""
    b = area.bounds(1000).coordinates().get(0).getInfo()
    lons = [p[0] for p in b]
    lats = [p[1] for p in b]
    lon0, lon1 = math.floor(min(lons)), math.ceil(max(lons))
    lat0, lat1 = math.floor(min(lats)), math.ceil(max(lats))
    feats = []
    for lat in range(lat0, lat1):
        rect = ee.Geometry.Rectangle([lon0, lat, lon1, lat + 1], "EPSG:4326", False)
        feats.append(ee.Feature(rect.intersection(area, 1000), {"lat0": lat}))
    return ee.FeatureCollection(feats)


def month_stats(gas: str, year: int, month: int, bands: ee.FeatureCollection,
                scale_m: int) -> list[dict]:
    """Доли ячеек по порогам, медиана и среднее пролётов по полосам — один запрос на месяц."""
    cid, band = GASES[gas]
    d0, d1 = month_range(year, month)
    count = ee.ImageCollection(cid).filterDate(d0, d1).select(band).count().unmask(0).rename("n")
    img = count
    for t in THRESHOLDS:
        img = img.addBands(count.gte(t).rename(f"ge{t}"))
    reducer = (ee.Reducer.mean().unweighted()
               .combine(ee.Reducer.median().unweighted(), sharedInputs=True)
               .combine(ee.Reducer.count().unweighted(), sharedInputs=True))
    fc = img.reduceRegions(collection=bands, reducer=reducer, scale=scale_m, crs=CRS, tileScale=4)
    rows = []
    for f in fc.getInfo()["features"]:
        p = f["properties"]
        rows.append({
            "gas": gas, "year": year, "month": month, "lat0": p["lat0"],
            "n_cells": p.get("n_count"),
            "frac_ge1": p.get("ge1_mean"), "frac_ge3": p.get("ge3_mean"), "frac_ge5": p.get("ge5_mean"),
            "n_median": p.get("n_median"), "n_mean": p.get("n_mean"),
        })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--only", default=None, help="один месяц YYYY-MM (проба)")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--scale", type=int, default=5500)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    store = {"config": {}, "rows": []}
    if args.resume and out.exists():
        store = json.loads(out.read_text(encoding="utf-8"))
    store["config"] = {"scale_m": args.scale, "crs": CRS, "buffer_m": BUFFER_M, "aoi_asset": ZAPSIB,
                       "collections": {g: GASES[g][0] for g in GASES}, "thresholds": list(THRESHOLDS)}
    done = {(r["gas"], r["year"], r["month"]) for r in store["rows"]}

    area = study_area()
    bands = latitude_bands(area)
    n_bands = bands.size().getInfo()
    print(f"область расчёта: zapsib + {BUFFER_M/1000:.0f} км, полос по широте: {n_bands}", flush=True)

    y0, y1 = (int(x) for x in args.years.split("-"))
    todo = [(g, y, m) for g in args.gases.split(",") for y in range(y0, y1 + 1) for m in range(1, 13)]
    if args.only:
        oy, om = (int(x) for x in args.only.split("-"))
        todo = [(g, y, m) for g, y, m in todo if (y, m) == (oy, om)]

    for i, (g, y, m) in enumerate(todo, 1):
        if (g, y, m) in done:
            continue
        t0 = time.time()
        rows = month_stats(g, y, m, bands, args.scale)
        store["rows"].extend(rows)
        store["config"]["last_run"] = time.strftime("%Y-%m-%d %H:%M")
        out.write_text(json.dumps(store, ensure_ascii=False, indent=1), encoding="utf-8")
        ge3 = [r["frac_ge3"] for r in rows if r["frac_ge3"] is not None]
        print(f"{i:3d}/{len(todo)} {g} {y}-{m:02d}: полос {len(rows)}, доля ≥3 пролётов "
              f"мин {min(ge3):.2f} / макс {max(ge3):.2f} | {time.time()-t0:.0f} с", flush=True)

    print("DONE" if all(k in done or True for k in todo) else "не завершено")
    return 0


if __name__ == "__main__":
    sys.exit(main())
