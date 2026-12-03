"""Прототип продукта A на одном регионе: помесячные ячейки, кольцо, превышение, z (задачи 2–3 change).

Для региона и набора месяцев считает на сервере композит и превышение (v3lib) и
снимает:
  * распределение z по чистым наблюдённым ячейкам региона (p5…p95, MAD) — контроль
    калибровки: ожидаем медиану ≈ 0 и MAD ≈ 1;
  * значения в известных источниках и контрольных точках (медиана в круге 5 км):
    v, превышение, z, пролётов, угол Солнца, расширение кольца;
  * долю наблюдённых ячеек и долю ячеек с расширенным кольцом;
  * миниатюру поля z (PNG) для отчёта.

Ассеты не пишутся. Выход: docs/v3/proto/monthly_{region}.json (resume), PNG рядом.

Использование:
    python src/py/v3/proto_monthly_probe.py --region omsk_pavlodar --gases NO2,SO2 --year 2021 [--months 1-12]
        [--mask asset|local] [--no-thumbs] [--resume]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = _REPO_ROOT / "docs" / "v3" / "proto"

REGIONS = {  # bbox [lon0, lat0, lon1, lat1]; точки: имя → (lon, lat, роль)
    "omsk_pavlodar": {
        "bbox": [70.5, 51.0, 78.5, 57.0],
        "points": {
            "Омский НПЗ": (73.30, 55.10, "источник"), "Омск ТЭЦ-5": (73.52, 54.95, "источник"),
            "Павлодар": (76.95, 52.30, "источник"), "Экибастуз ГРЭС-1": (75.47, 52.03, "источник"),
            "Экибастуз ГРЭС-2": (75.60, 52.12, "источник"), "Аксу ГРЭС": (76.98, 52.03, "источник"),
            "контроль лес 71.5E 56.5N": (71.5, 56.5, "контроль"), "контроль степь 75.5E 55.5N": (75.5, 55.5, "контроль"),
        },
    },
}
Z_VIS = {"min": -3, "max": 8, "palette": ["1a237e", "ffffff", "ff6f00", "b71c1c"]}


def probe_month(gas: str, year: int, month: int, region: dict, clean: ee.Image, thumbs: bool,
                tag: str) -> dict:
    t0 = time.time()
    rect = ee.Geometry.Rectangle(region["bbox"], "EPSG:4326", False)
    comp = v3lib.monthly_composite(gas, year, month)
    img = ee.Image(v3lib.exceedance(gas, comp, clean))
    scale = v3lib.WORK_SCALE_M
    clean_fine = clean.reproject(crs=v3lib.CRS, scale=scale).eq(1)
    # 1) распределение z по чистым наблюдённым ячейкам
    zc = img.select("z").updateMask(clean_fine)
    pct = zc.reduceRegion(ee.Reducer.percentile([5, 25, 50, 75, 95]).unweighted()
                          .combine(ee.Reducer.count().unweighted(), sharedInputs=True),
                          rect, scale, crs=v3lib.CRS, maxPixels=int(1e9), tileScale=8)
    # 2) доли: наблюдённых ячеек, расширенных колец (среди наблюдённых)
    obs_frac = comp.select("observed").unmask(0).reduceRegion(ee.Reducer.mean().unweighted(), rect, scale, crs=v3lib.CRS, maxPixels=int(1e9), tileScale=8)
    ext_frac = img.select("ring_extended").reduceRegion(ee.Reducer.mean().unweighted(), rect, scale, crs=v3lib.CRS, maxPixels=int(1e9), tileScale=8)
    # 3) точки — медиана в круге 5 км
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([lon, lat]).buffer(5000), {"name": n, "role": role})
                                for n, (lon, lat, role) in region["points"].items()])
    fc = img.select(["v", "exc", "z", "n", "sza_med", "ring_extended", "med", "mad"]).reduceRegions(
        pts, ee.Reducer.median().unweighted(), scale, crs=v3lib.CRS)
    # четыре отдельных запроса: один общий словарь превышал лимит памяти
    res = {"pct": pct.getInfo(), "obs": obs_frac.getInfo(), "ext": ext_frac.getInfo(), "pts": fc.getInfo()}
    p = res["pct"]
    row = {
        "gas": gas, "year": year, "month": month, "region": tag,
        "z_clean": {"p5": p.get("z_p5"), "p25": p.get("z_p25"), "p50": p.get("z_p50"), "p75": p.get("z_p75"),
                    "p95": p.get("z_p95"), "n_cells": p.get("z_count")},
        "observed_frac": res["obs"].get("observed"), "ring_extended_frac": res["ext"].get("ring_extended"),
        "points": [{"name": f["properties"]["name"], "role": f["properties"]["role"],
                    **{k: f["properties"].get(k) for k in ("v", "exc", "z", "n", "sza_med", "ring_extended", "med", "mad")}}
                   for f in res["pts"]["features"]],
        "elapsed_s": round(time.time() - t0, 1),
    }
    if thumbs:
        try:
            url = img.select("z").getThumbURL({"region": rect, "dimensions": 900, **Z_VIS, "format": "png"})
            path = OUT_DIR / f"z_{tag}_{gas}_{year}-{month:02d}.png"
            urllib.request.urlretrieve(url, path)
            row["thumb"] = str(path.relative_to(_REPO_ROOT))
        except Exception as exc:  # миниатюра не критична
            row["thumb_error"] = str(exc)[:120]
    return row


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--region", default="omsk_pavlodar", choices=list(REGIONS))
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--year", type=int, default=2021)
    ap.add_argument("--months", default="1-12")
    ap.add_argument("--mask", default="asset", choices=["asset", "local"])
    ap.add_argument("--no-thumbs", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"monthly_{args.region}.json"
    store = {"config": {g: v3lib.config_snapshot(g, args.region, [args.year]) for g in args.gases.split(",")},
             "region": REGIONS[args.region], "rows": []}
    if args.resume and out.exists():
        store["rows"] = json.loads(out.read_text(encoding="utf-8")).get("rows", [])
    done = {(r["gas"], r["year"], r["month"]) for r in store["rows"]}
    m0, m1 = (int(x) for x in args.months.split("-"))
    clean = v3lib.clean_mask(from_asset=(args.mask == "asset"))
    region = REGIONS[args.region]
    todo = [(g, args.year, m) for g in args.gases.split(",") for m in range(m0, m1 + 1)]
    for i, (g, y, m) in enumerate(todo, 1):
        if (g, y, m) in done:
            continue
        row = probe_month(g, y, m, region, clean, not args.no_thumbs, args.region)
        store["rows"].append(row)
        out.write_text(json.dumps(store, ensure_ascii=False, indent=1), encoding="utf-8")
        zc = row["z_clean"]
        src = [p for p in row["points"] if p["role"] == "источник" and p.get("z") is not None]
        zs = " ".join(f"{p['name'].split()[0]}:{p['z']:.1f}" for p in src)
        obs = row["observed_frac"]
        print(f"{i:2d}/{len(todo)} {g} {y}-{m:02d}: набл. {obs if obs is None else round(obs,2)} | z чистых p50 "
              f"{zc['p50'] if zc['p50'] is None else round(zc['p50'],2)} p95 {zc['p95'] if zc['p95'] is None else round(zc['p95'],2)} "
              f"(n={zc['n_cells']}) | расшир. кольцо {row['ring_extended_frac']} | источники z: {zs} | {row['elapsed_s']} с", flush=True)
    print("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
