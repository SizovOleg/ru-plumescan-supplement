"""Годовая устойчивость: окно K наблюдённых месяцев внутри года, источник активен в ≥ N годах.

Решение архитектора 2026-09-08. Прежний критерий (максимум по всем окнам за весь период)
не инвариантен к длине ряда: за семь лет окон в одиннадцать раз больше, чем за год, и тот же
порог z пропускает вшестеро большую долю шума (`docs/v3/full_period_findings.md` §2).
Здесь окно считается отдельно внутри каждого года, а устойчивым признаётся источник,
активный не менее чем в N годах.

Ключевая величина — `wmax`: N-й по величине годовой максимум окна. Условие «активен в ≥ N годах
на уровне z» тождественно `wmax ≥ z`, поэтому весь низлежащий конвейер (сегментация водоразделом,
пороги, нулевой контроль) работает без изменений. Строгость критерия при этом не зависит от длины
периода: добавление лет не увеличивает число попыток внутри года.

Полосы совпадают с `proto_persistence.BANDS`, но означают годовые величины:
    wmax        N-й по величине годовой максимум окна (N = min_years)
    z_med       медиана z по всем наблюдённым месяцам периода
    n_obs       число лет с достаточным покрытием (не месяцев!)
    n_active_2/3/4  число лет, в которых годовой максимум окна ≥ 2 / 3 / 4
    clean       маска чистых ячеек

Использование — через `catalog_build.py --mode yearly`; напрямую:
    python src/py/v3/persistence_yearly.py --gas NO2 --years 2019-2025 --probe
"""

from __future__ import annotations

import argparse
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
from coverage_census import study_area  # noqa: E402
from proto_persistence import K, ZMINS  # noqa: E402

MIN_YEARS = 2  # решение архитектора 2026-09-08: активен не менее чем в двух годах


def year_collection(gas: str, year: int) -> ee.ImageCollection:
    """Месячные слои одного года из v3lib.monthly_collection(gas); маска: наблюдённые ячейки."""
    return (ee.ImageCollection(v3lib.monthly_collection(gas))
            .filter(ee.Filter.eq("year", year)).sort("system:time_start"))


def year_wmax(gas: str, year: int, negate: bool = False) -> ee.Image:
    """Максимум по скользящим окнам K наблюдённых месяцев внутри одного года.

    Возвращает одну полосу `wmax_year`, замаскированную там, где в году меньше K
    наблюдённых месяцев (окно не собирается).
    """
    coll = year_collection(gas, year)
    n_img = coll.size().getInfo()
    if n_img < K:
        return None
    arr = coll.map(lambda im: im.select("z").updateMask(im.select("observed"))).toArray()
    a = arr.arraySlice(1, 0, 1)
    if negate:  # нулевой контроль: тот же критерий на −z
        a = a.multiply(-1)
    n_obs = a.arrayLength(0)
    wmax = None
    for i in range(n_img - K + 1):
        ok = n_obs.gte(i + K)
        win = a.arraySlice(0, i, i + K).arrayReduce(ee.Reducer.median(), [0]).arrayGet([0, 0]).updateMask(ok)
        wmax = win if wmax is None else wmax.max(win.unmask(-1e9))
    return wmax.updateMask(n_obs.gte(K)).rename("wmax_year")


def fetch(img: ee.Image, area: ee.Geometry, bands: list, path: Path, max_tiles: int = 5,
          start_tiles: int = 2) -> Path:
    """Скачивает изображение в GeoTIFF, при нехватке памяти на сервере дробит область на плитки.

    Годовой растр (12 слоёв, 10 окон) проходит одним запросом; сшивка всех лет в один
    серверный конвейер не проходит даже на сетке 5×5, поэтому годы качаются по одному.
    """
    import rasterio
    from rasterio.merge import merge as rio_merge

    # GEE выгружает ограничивающий прямоугольник региона, полигон сам по себе ничего не маскирует:
    # без clip растр покрывал Кызыл, Монгольский Алтай и Новую Землю за 300-км буфером
    img = img.clip(area)
    b = area.bounds(1000).coordinates().get(0).getInfo()
    lons = [p[0] for p in b]; lats = [p[1] for p in b]
    # с сетки 1×1 начинать бессмысленно: годовой растр по всей области проходит не всегда,
    # а неудачная попытка стоит около минуты ожидания
    for n in range(start_tiles, max_tiles + 1):
        parts, ok = [], True
        for t in range(n * n):
            i, j = divmod(t, n)
            lon0, lat0 = min(lons), min(lats)
            dlon, dlat = (max(lons) - lon0) / n, (max(lats) - lat0) / n
            rect = [lon0 + dlon * i, lat0 + dlat * j, lon0 + dlon * (i + 1), lat0 + dlat * (j + 1)]
            geom = ee.Geometry.Rectangle(rect, "EPSG:4326", False).intersection(area, 1000)
            part = path.with_name(f"_part_{path.stem}_{t:02d}.tif")
            url = img.getDownloadURL({"region": geom, "scale": v3lib.WORK_SCALE_M, "crs": v3lib.CRS,
                                      "format": "GEO_TIFF", "bands": bands})
            try:
                urllib.request.urlretrieve(url, part)
            except urllib.error.HTTPError:
                ok = False
                for p in parts:
                    p.unlink(missing_ok=True)
                part.unlink(missing_ok=True)
                break
            parts.append(part)
        if not ok:
            print(f"    сетка {n}×{n} не прошла по памяти, дроблю дальше", flush=True)
            continue
        if len(parts) == 1:
            parts[0].replace(path)
        else:
            srcs = [rasterio.open(p) for p in parts]
            mosaic, tr = rio_merge(srcs)
            meta = srcs[0].meta.copy()
            meta.update({"height": mosaic.shape[1], "width": mosaic.shape[2], "transform": tr})
            with rasterio.open(path, "w", **meta) as dst:
                dst.write(mosaic)
            for s in srcs:
                s.close()
            for p in parts:
                p.unlink()
        return path
    raise SystemExit(f"не удалось скачать {path.name} даже на сетке {max_tiles}×{max_tiles}")


def yearly_persistence_image(gas: str, years: tuple[int, int], clean: ee.Image,
                             min_years: int = MIN_YEARS, negate: bool = False) -> ee.Image:
    """Растр годовой устойчивости за период (полосы — как у proto_persistence, но по годам)."""
    per_year = []
    for y in range(years[0], years[1] + 1):
        im = year_wmax(gas, y, negate=negate)
        if im is not None:
            per_year.append(im)
    if len(per_year) < min_years:
        raise SystemExit(f"лет с достаточным покрытием {len(per_year)} < {min_years}")
    stack = ee.ImageCollection(per_year).toArray()  # ось 0 — годы, замаскированные годы выпадают
    n_years = stack.arrayLength(0).rename("n_obs")
    # N-й по величине годовой максимум: сортируем по убыванию и берём элемент N−1
    desc = stack.multiply(-1).arraySort().multiply(-1)
    wmax = (desc.arraySlice(0, min_years - 1, min_years).arrayGet([0, 0])
            .updateMask(n_years.gte(min_years)).rename("wmax"))
    # число лет с превышением каждого уровня (для перебора порогов)
    acts = [stack.gte(zm).arrayReduce(ee.Reducer.sum(), [0]).arrayGet([0, 0]).rename(f"n_active_{int(zm)}")
            for zm in ZMINS]
    # медиана z по всем наблюдённым месяцам периода — как в прежнем режиме
    months = (ee.ImageCollection(v3lib.monthly_collection(gas))
              .filter(ee.Filter.rangeContains("year", years[0], years[1])).sort("system:time_start")
              .map(lambda im: im.select("z").updateMask(im.select("observed"))).toArray().arraySlice(1, 0, 1))
    if negate:
        months = months.multiply(-1)
    z_med = months.arrayReduce(ee.Reducer.median(), [0]).arrayGet([0, 0]).rename("z_med")
    img = wmax.addBands(z_med).addBands(n_years)
    for b in acts:
        img = img.addBands(b)
    return img.addBands(clean.reproject(crs=v3lib.CRS, scale=v3lib.WORK_SCALE_M).rename("clean")).toFloat()


def build_yearly_raster(gas: str, years: tuple[int, int], out_dir: Path, area: ee.Geometry,
                        min_years: int = MIN_YEARS, negate: bool = False) -> Path:
    """Растр годовой устойчивости: годы качаются по одному, сшиваются локально.

    Полосы на выходе — как у proto_persistence.BANDS, но по годам (см. докстринг модуля).
    """
    import numpy as np
    import rasterio

    tag = f"{gas}_{years[0]}-{years[1]}" + ("_neg" if negate else "")
    clean = v3lib.clean_mask(from_asset=True)
    stack, kept = [], []
    for y in range(years[0], years[1] + 1):
        im = year_wmax(gas, y, negate=negate)
        if im is None:
            print(f"  {y}: месяцев меньше {K}, год пропущен", flush=True)
            continue
        t0 = time.time()
        p = fetch(im, area, ["wmax_year"], out_dir / f"_year_{tag}_{y}.tif")
        with rasterio.open(p) as ds:
            a = ds.read(1).astype("float32")
            if ds.nodata is not None:
                a[a == ds.nodata] = np.nan
            meta = ds.meta.copy()
        stack.append(a); kept.append(y)
        print(f"  {y}: {a.shape[1]}×{a.shape[0]} px, {time.time()-t0:.0f} с", flush=True)
        p.unlink()
    if len(kept) < min_years:
        raise SystemExit(f"лет с покрытием {len(kept)} < {min_years}")

    # медиана z за период и маска чистых ячеек — отдельным запросом (без окон, память меньше)
    months = (ee.ImageCollection(v3lib.monthly_collection(gas))
              .filter(ee.Filter.rangeContains("year", years[0], years[1])).sort("system:time_start")
              .map(lambda im: im.select("z").updateMask(im.select("observed"))).toArray().arraySlice(1, 0, 1))
    if negate:
        months = months.multiply(-1)
    aux = (months.arrayReduce(ee.Reducer.median(), [0]).arrayGet([0, 0]).rename("z_med")
           .addBands(clean.reproject(crs=v3lib.CRS, scale=v3lib.WORK_SCALE_M).rename("clean")).toFloat())
    t0 = time.time()
    pa = fetch(aux, area, ["z_med", "clean"], out_dir / f"_aux_{tag}.tif")
    with rasterio.open(pa) as ds:
        z_med = ds.read(1).astype("float32"); clean_a = ds.read(2).astype("float32")
        if ds.nodata is not None:
            z_med[z_med == ds.nodata] = np.nan
    pa.unlink()
    print(f"  медиана z и маска: {time.time()-t0:.0f} с", flush=True)

    arr = np.stack(stack)                                   # [годы, строки, столбцы]
    n_obs = np.sum(~np.isnan(arr), axis=0).astype("float32")  # число лет с покрытием
    srt = np.sort(arr, axis=0)                              # по возрастанию, NaN в конце
    idx = np.clip(n_obs.astype(int) - min_years, 0, arr.shape[0] - 1)
    wmax = np.take_along_axis(srt, idx[None, ...], axis=0)[0]
    wmax[n_obs < min_years] = np.nan                        # лет не хватает — источника нет
    with np.errstate(invalid="ignore"):
        acts = [np.sum(arr >= zm, axis=0).astype("float32") for zm in ZMINS]
    bands = [wmax, z_med, n_obs] + acts + [clean_a]
    meta.update({"count": len(bands), "dtype": "float32", "nodata": None})
    out = out_dir / f"pers_{tag}.tif"
    with rasterio.open(out, "w", **meta) as dst:
        for i, b in enumerate(bands, 1):
            dst.write(b.astype("float32"), i)
    print(f"растр годовой устойчивости: {out.name}, лет {kept}, порог лет {min_years}", flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--min-years", type=int, default=MIN_YEARS)
    ap.add_argument("--probe", action="store_true", help="значения в опорных точках вместо выгрузки")
    args = ap.parse_args()
    y0, y1 = (int(x) for x in args.years.split("-"))
    clean = v3lib.clean_mask(from_asset=True)
    img = yearly_persistence_image(args.gas, (y0, y1), clean, args.min_years)
    if args.probe:
        pts = {"Омск": (73.37, 54.99), "Сургут": (73.40, 61.25), "Норильск": (88.20, 69.35),
               "болота (контроль)": (78.5, 58.5)}
        for name, (lon, lat) in pts.items():
            v = img.reduceRegion(ee.Reducer.first(), ee.Geometry.Point([lon, lat]), v3lib.WORK_SCALE_M).getInfo()
            f = lambda k: "—" if v.get(k) is None else f"{v[k]:.2f}"
            print(f"  {name:<20} wmax {f('wmax'):>6}  лет наблюдено {f('n_obs'):>5}  "
                  f"лет с z≥3 {f('n_active_3'):>5}  медиана z {f('z_med'):>6}")
        return 0
    print("используйте catalog_build.py --mode yearly для выгрузки растра")
    return 0


if __name__ == "__main__":
    sys.exit(main())
