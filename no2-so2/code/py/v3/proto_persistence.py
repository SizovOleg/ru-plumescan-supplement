"""Прототип критерия устойчивости (задача 4 change no2-so2-source-catalog).

Решение архитектора 2026-09-06: ячейка устойчива, если существует окно из K = 3
последовательных НАБЛЮДЁННЫХ месяцев (пропуски перепрыгиваются) с медианой
z ≥ z_min; ядро — связная область таких ячеек не меньше N ячеек.

Схема расчёта:
  1. На сервере: месячные поля z (v3lib.exceedance) → массив по пикселю только из
     наблюдённых месяцев (ImageCollection.toArray отбрасывает замаскированные) →
     для каждого сдвига i медиана среза длины K, максимум по сдвигам → `wmax`;
     плюс медиана z за период, число наблюдённых месяцев, число месяцев с
     z ≥ 2 / 3 / 4. Растр региона (2750 м, 7 полос) скачивается как GeoTIFF —
     это меньше мегабайта, а серверная векторизация превышала лимит памяти.
  2. Локально: перебор z_min ∈ {2, 3, 4} и минимального ядра ∈ {1, 2, 4};
     связные компоненты (8-связность, scipy), атрибуты ядра, ближайший известный объект.

Выход: docs/v3/proto/pers_{region}_{gas}_{year}.tif и sources_{region}_{gas}_{year}.json.
Ассеты не пишутся.

Использование:
    python src/py/v3/proto_persistence.py --region omsk_pavlodar --gas NO2 --year 2021 [--reuse-tif]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from scipy import ndimage

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
from proto_monthly_probe import REGIONS  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = _REPO_ROOT / "docs" / "v3" / "proto"
K = 3
ZMINS = (2.0, 3.0, 4.0)
MIN_CELLS_SWEEP = (1, 2, 4)
BANDS = ["wmax", "z_med", "n_obs", "n_active_2", "n_active_3", "n_active_4", "clean"]


def km(lon1, lat1, lon2, lat2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371 * math.asin(math.sqrt(a))


def z_stack(gas: str, year: int, clean: ee.Image, from_assets: bool = False) -> ee.Image:
    """Массив z по наблюдённым месяцам (ось 0), по времени. from_assets — из коллекции
    RuPlumeScan/v3/monthly_{gas} (export_monthly.py) вместо расчёта на лету."""
    if from_assets:
        coll = (ee.ImageCollection(v3lib.monthly_collection(gas))
                .filter(ee.Filter.eq("year", year))
                .map(lambda im: im.select("z").updateMask(im.select("observed"))))
        return coll.sort("system:time_start").toArray()
    imgs = []
    for m in range(1, 13):
        comp = v3lib.monthly_composite(gas, year, m)
        ex = ee.Image(v3lib.exceedance(gas, comp, clean))
        imgs.append(ex.select("z").updateMask(ex.select("observed"))
                    .set("system:time_start", ee.Date.fromYMD(year, m, 1).millis()))
    return ee.ImageCollection(imgs).sort("system:time_start").toArray()


def persistence_image(arr: ee.Image, clean: ee.Image, n_windows: int, negate: bool = False) -> ee.Image:
    a = arr.arraySlice(1, 0, 1)
    if negate:  # нулевой контроль: тот же критерий на −z (шум симметричен, источники — нет)
        a = a.multiply(-1)
    n_obs = a.arrayLength(0).rename("n_obs")
    z_med = a.arrayReduce(ee.Reducer.median(), [0]).arrayGet([0, 0]).rename("z_med")
    acts = [a.gte(zm).arrayReduce(ee.Reducer.sum(), [0]).arrayGet([0, 0]).rename(f"n_active_{int(zm)}") for zm in ZMINS]
    wmax = None
    for i in range(n_windows):
        ok = n_obs.gte(i + K)
        win = a.arraySlice(0, i, i + K).arrayReduce(ee.Reducer.median(), [0]).arrayGet([0, 0]).updateMask(ok)
        wmax = win if wmax is None else wmax.max(win.unmask(-1e9))
    wmax = wmax.updateMask(n_obs.gte(K)).rename("wmax")
    img = wmax.addBands(z_med).addBands(n_obs)
    for b in acts:
        img = img.addBands(b)
    return img.addBands(clean.reproject(crs=v3lib.CRS, scale=v3lib.WORK_SCALE_M).rename("clean")).toFloat()


def download_tif(img: ee.Image, rect: ee.Geometry, path: Path) -> None:
    url = img.getDownloadURL({"region": rect, "scale": v3lib.WORK_SCALE_M, "crs": v3lib.CRS,
                              "format": "GEO_TIFF", "bands": BANDS})
    urllib.request.urlretrieve(url, path)


def analyse(path: Path, points: dict) -> dict:
    with rasterio.open(path) as ds:
        data = ds.read().astype(float)  # [band, row, col]
        transform, crs = ds.transform, ds.crs
        nodata = ds.nodata
    if nodata is not None:
        data[data == nodata] = np.nan
    b = {name: data[i] for i, name in enumerate(BANDS)}
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    clean = b["clean"] >= 0.5
    valid = ~np.isnan(b["wmax"])
    wc = b["wmax"][valid & clean]
    out = {"wmax_clean": {"n": int(wc.size), **{f"p{q}": float(np.percentile(wc, q)) for q in (50, 90, 95, 99)}} if wc.size else {},
           "results": []}
    struct = np.ones((3, 3), dtype=int)  # 8-связность
    for zm in ZMINS:
        hit = valid & (b["wmax"] >= zm)
        labels, n = ndimage.label(hit, structure=struct)
        cores = []
        if n:
            idx = np.arange(1, n + 1)
            cells = ndimage.sum(hit, labels, idx)
            for lab, ncell in zip(idx, cells):
                sel = labels == lab
                rows, cols = np.nonzero(sel)
                x, y = transform * (cols.mean() + 0.5, rows.mean() + 0.5)
                lon, lat = to_ll.transform(x, y)
                near = min(((nm, km(lon, lat, plon, plat)) for nm, (plon, plat, _) in points.items()), key=lambda t: t[1])
                cores.append({"cells": int(ncell), "area_km2": round(float(ncell) * (v3lib.WORK_SCALE_M / 1000) ** 2, 1),
                              "lon": round(lon, 3), "lat": round(lat, 3),
                              "wmax_mean": float(np.nanmean(b["wmax"][sel])), "wmax_max": float(np.nanmax(b["wmax"][sel])),
                              "z_med_mean": float(np.nanmean(b["z_med"][sel])), "n_obs_mean": float(np.nanmean(b["n_obs"][sel])),
                              "n_active_mean": float(np.nanmean(b[f"n_active_{int(zm)}"][sel])),
                              "clean_share": float(np.nanmean(b["clean"][sel])),
                              "nearest": near[0], "nearest_km": round(near[1], 1)})
        cores.sort(key=lambda r: -r["cells"])
        out["results"].append({"z_min": zm, "n_cores_by_min_cells": {str(c): sum(1 for r in cores if r["cells"] >= c) for c in MIN_CELLS_SWEEP},
                               "cells_hit": int(hit.sum()), "cores": cores[:60]})
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--region", default="omsk_pavlodar", choices=list(REGIONS))
    ap.add_argument("--gas", default="NO2", choices=list(v3lib.GAS))
    ap.add_argument("--year", type=int, default=2021)
    ap.add_argument("--reuse-tif", action="store_true")
    ap.add_argument("--work-scale", type=int, default=v3lib.WORK_SCALE_M, help="рабочая сетка, м (сравнение H5: 2750 против 5500)")
    ap.add_argument("--negate", action="store_true", help="нулевой контроль: критерий на −z")
    ap.add_argument("--from-assets", action="store_true", help="z из ассетов RuPlumeScan/v3/monthly_{gas}")
    args = ap.parse_args()
    v3lib.WORK_SCALE_M = args.work_scale  # exceedance() читает константу модуля при вызове
    region = REGIONS[args.region]
    rect = ee.Geometry.Rectangle(region["bbox"], "EPSG:4326", False)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    suffix = ("" if args.work_scale == 2750 else f"_{args.work_scale}m") + ("_neg" if args.negate else "") + ("_assets" if args.from_assets else "")
    tif = OUT_DIR / f"pers_{args.region}_{args.gas}_{args.year}{suffix}.tif"
    t0 = time.time()
    if not (args.reuse_tif and tif.exists()):
        clean = v3lib.clean_mask(from_asset=True)
        img = persistence_image(z_stack(args.gas, args.year, clean, args.from_assets), clean, 12, negate=args.negate)
        download_tif(img, rect, tif)
        print(f"растр устойчивости скачан: {tif.name}, {tif.stat().st_size/1e6:.2f} МБ, {time.time()-t0:.0f} с", flush=True)
    res = analyse(tif, region["points"])
    res["config"] = {**v3lib.config_snapshot(args.gas, args.region, [args.year]), "K": K, "zmins": list(ZMINS),
                     "min_cells_sweep": list(MIN_CELLS_SWEEP), "raster": tif.name}
    if args.from_assets:  # z взяты из читаемых слоёв: снимок текущего кода их не описывает (ревью Н10)
        first = ee.ImageCollection(v3lib.monthly_collection(args.gas)).first().toDictionary(
            ["params_hash", "algorithm_version", "config_id", "run_id"]).getInfo()
        res["config"] = {"layers": v3lib.monthly_collection(args.gas), "layers_provenance": first, "K": K,
                         "zmins": list(ZMINS), "min_cells_sweep": list(MIN_CELLS_SWEEP), "raster": tif.name}
    (OUT_DIR / f"sources_{args.region}_{args.gas}_{args.year}{suffix}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("wmax по чистым ячейкам:", {k: (round(v, 2) if isinstance(v, float) else v) for k, v in res["wmax_clean"].items()})
    for r in res["results"]:
        top = "; ".join(f"{c['nearest']} {c['nearest_km']} км: {c['cells']} яч., wmax {c['wmax_mean']:.1f}, чистых {c['clean_share']:.0%}" for c in r["cores"][:8])
        print(f"z_min {r['z_min']:.0f}: ячеек {r['cells_hit']}, ядер ≥1/≥2/≥4 = {r['n_cores_by_min_cells']} | {top}")
    print("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
