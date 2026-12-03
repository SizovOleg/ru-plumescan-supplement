"""Карта каталога: поле wmax по всей области, контуры полей, граница района, подписи крупнейших.

Читает docs/v3/catalog/pers_{gas}_{period}.tif и sources_{gas}_{period}.geojson; подписи —
предварительное отождествление по ближайшему объекту из встроенного списка (до атрибуции).
Без обращения к GEE.

Использование: python src/py/v3/catalog_plot.py --gas NO2 --years 2021 [--top 30]
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform as shp_transform

from proto_persistence import BANDS

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
ZAPSIB = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"

# Предварительный справочник для подписей (lon, lat); атрибуция — отдельный change
KNOWN = {
    "Омск": (73.37, 54.99), "Новосибирск": (82.92, 55.03), "Томск": (84.97, 56.50), "Тюмень": (65.53, 57.15),
    "Сургут": (73.42, 61.25), "Нижневартовск": (76.57, 60.94), "Новый Уренгой": (76.63, 66.08), "Барнаул": (83.77, 53.35),
    "Кемерово": (86.09, 55.35), "Новокузнецк": (87.11, 53.76), "Красноярск": (92.87, 56.01), "Ачинск": (90.50, 56.27),
    "Абакан": (91.43, 53.72), "Кызыл": (94.45, 51.72), "Челябинск": (61.40, 55.16), "Магнитогорск": (58.98, 53.41),
    "Рефтинская ГРЭС": (61.70, 57.09), "Екатеринбург": (60.60, 56.84), "Орск–Новотроицк": (58.47, 51.20), "Оренбург": (55.10, 51.77),
    "Астана": (71.43, 51.17), "Караганда–Темиртау": (73.10, 49.95), "Павлодар–Аксу": (76.95, 52.20), "Экибастуз": (75.32, 51.72),
    "Петропавловск": (69.15, 54.87), "Кокшетау": (69.39, 53.28), "Костанай": (63.63, 53.21), "Усть-Каменогорск": (82.61, 49.95),
    "Семей": (80.23, 50.41), "Норильск": (88.20, 69.35), "Курган": (65.34, 55.44), "Бийск": (85.21, 52.54), "Рубцовск": (81.21, 51.51),
    "Ишим": (69.49, 56.11), "Ноябрьск": (75.45, 63.20), "Нефтеюганск": (72.60, 61.10), "Уфа": (55.97, 54.73), "Пермь": (56.23, 58.01),
    # 2026-10-07 (решение архитектора, п. 1; south_edge_fields_review.md §7): Кулундинская степь, OSM.
    # Кулунда way 24009996, Славгород relation 3442040, Яровое node 288795864; Табуны (way 103258815,
    # обратный геокодер Nominatim) добавлен, чтобы его застройка (78.78E 52.78N) не получила имя Яровое в 21 км.
    "Кулунда": (78.9354, 52.5666), "Славгород": (78.6485, 52.9969), "Яровое": (78.5750, 52.9166), "Табуны": (78.7904, 52.7747),
    # 2026-10-07, доработка: Воркута (OSM relation 9744962, Nominatim), чтобы поля города не назывались по шахте
    "Воркута": (64.0627, 67.5036),
}


def km(lon1, lat1, lon2, lat2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371 * math.asin(math.sqrt(a))


def label_for(lon: float, lat: float, max_km: float = 60) -> str:
    name, d = min(((n, km(lon, lat, x, y)) for n, (x, y) in KNOWN.items()), key=lambda t: t[1])
    return name if d <= max_km else f"{lon:.1f}E {lat:.1f}N"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--top", type=int, default=30)
    args = ap.parse_args()
    period = args.years if "-" in args.years else f"{args.years}-{args.years}"
    tif = CAT / f"pers_{args.gas}_{period}.tif"
    with rasterio.open(tif) as ds:
        data = ds.read().astype(float); tr = ds.transform; crs = ds.crs; nodata = ds.nodata
    if nodata is not None:
        data[data == nodata] = np.nan
    wmax = data[BANDS.index("wmax")]
    h, w = wmax.shape
    x0, y0 = tr * (0, 0); x1, y1 = tr * (w, h)
    to_xy = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform

    src = json.loads((CAT / f"sources_{args.gas}_{period}.geojson").read_text(encoding="utf-8"))
    fields = [f for f in src["features"] if f["properties"]["level"] == "field"]
    fields.sort(key=lambda f: -f["properties"]["cells"])

    fig, ax = plt.subplots(figsize=(13, 11), dpi=120)
    vmax = max(6, float(np.nanpercentile(wmax, 99.7)))
    im = ax.imshow(wmax, extent=[x0, x1, y1, y0], cmap="magma", vmin=-1, vmax=vmax)
    if ZAPSIB.exists():
        zb = shape(json.loads(ZAPSIB.read_text(encoding="utf-8"))["features"][0]["geometry"])
        zb = shp_transform(to_xy, zb)
        for poly in getattr(zb, "geoms", [zb]):
            xs, ys = poly.exterior.xy; ax.plot(xs, ys, color="white", lw=0.8, alpha=0.8)
    for f in fields:
        g = shp_transform(to_xy, shape(f["geometry"]))
        for poly in getattr(g, "geoms", [g]):
            xs, ys = poly.exterior.xy; ax.plot(xs, ys, color="cyan", lw=0.6)
    for f in fields[:args.top]:
        p = f["properties"]; x, y = to_xy(p["lon"], p["lat"])
        ax.annotate(f"{label_for(p['lon'], p['lat'])} ({p['cells']})", (x, y), fontsize=6.5, color="white",
                    textcoords="offset points", xytext=(3, 3))
    plt.colorbar(im, ax=ax, shrink=0.7, label="wmax — максимум по окнам из 3 наблюдённых месяцев медианы z")
    ax.set_title(f"{args.gas} {period}: {len(fields)} полей устойчивого превышения (голубой контур), граница района — белый; "
                 f"подписи — предварительно, по ближайшему объекту", fontsize=9)
    ax.set_xlabel("EPSG:6931, м"); ax.set_ylabel("EPSG:6931, м")
    out = CAT / f"map_{args.gas}_{period}.png"
    fig.tight_layout(); fig.savefig(out); print("записано ->", out)
    print("\nкрупнейшие поля с предварительными подписями:")
    for f in fields[:args.top]:
        p = f["properties"]
        print(f"  {p['id']} {label_for(p['lon'], p['lat']):22s} {p['cells']:5d} яч. wmax {p['wmax_mean']:.1f}/{p['wmax_max']:.1f} "
              f"z_мед {p.get('z_period_median')} набл {p.get('n_months_observed')} акт {p.get('n_months_active')} {p.get('position','')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
