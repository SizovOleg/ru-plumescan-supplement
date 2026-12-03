"""S против классического MAD кольца на выборке месяцев (задача 2.11 change no2-so2-article-v3, проверка Б;
решение архитектора 2026-12-01, п. 7; каркас статьи, разделы 2.3 и 4.5). Каталог не пересобирается.

Знаменатель z в слоях 3.5.0 (v3lib._ring_stats, методика 2.3): S(x) = медиана по ячейкам кольца y модуля их
собственного локального превышения |v(y) − M(y)|, где M(y) медиана кольца вокруг y. Классический MAD кольца:
MAD(x) = медиана по тем же ячейкам y кольца x модуля |v(y) − M(x)|, где M(x) медиана того же кольца. В остальном
расчёт тот же: чистые наблюдённые ячейки кольца (маска clean_mask_v35 на сетке 5500 м и наблюдённость узла),
радиусы газа, основное кольцо при обеспеченности не меньше 30 % ячеек, иначе расширенное на 50 км (выбор по
числу ячеек основного кольца, как v3lib._pick_ring, и для S, и для MAD), сетка кольца 5500 м с входом одной
ячейкой 2750 м в узле (v3lib._to_ring_scale), билинейный перенос на 2750 м, нижний предел газа (NO₂ 0,3,
SO₂ 3,0 мкмоль/м²) после переноса, z = exc / (1,4826 · max(знаменатель, предел)).

Сервер GEE считает медиану кольца ee.Reducer.median (на больших выборках по гистограмме), классический MAD
сервером не считается (у него M(x) своя для каждого центра, reduceNeighborhood так не умеет, а массив окрестности
кольца не проходит по памяти). Поэтому M, S и MAD считаются локально точной медианой (numba) по входу кольца,
выгруженному из GEE тем же выражением, что в v3lib.exceedance (путь на лету: композит месяца, _to_ring_scale,
маска чистых ячеек); локальные M и S сверяются со слоями 3.5.0 (полосы med и mad ассета месяца). Отношение
S/MAD берётся из локального расчёта (одна реализация медианы для обеих величин); z_S есть z слоя, z_MAD = exc слоя
/ (1,4826 · max(MAD, предел)); проверочный вариант z_S · max(S, предел) / max(MAD, предел).

Выборка: по 4 месяца на газ в разные сезоны 2021-2023 (SAMPLE); у SO₂ только наблюдаемые месяцы март-октябрь,
до шва продукта 2024-11-16.

Шаги (--stage): fetch выгружает вход кольца (сетка 5500 м маски чистых ячеек) и полосы ассета месяца (сетка 2750 м
слоёв) в кэш npz (по умолчанию data/cache/s_vs_mad, в git не входит); compute считает и пишет отчёт; all оба шага.
Выгрузка пропускает месяцы, уже лежащие в кэше. --dry печатает план и выходы без расчёта и выгрузки.

Выход: docs/v3/catalog_v350/s_vs_mad_sample.json (все числа и происхождение) и s_vs_mad_sample.md.

Использование:
    python src/py/v3/s_vs_mad_sample.py --dry
    python src/py/v3/s_vs_mad_sample.py --stage fetch [--gases NO2,SO2]
    python src/py/v3/s_vs_mad_sample.py --stage compute [--threads 8]
    python src/py/v3/s_vs_mad_sample.py --stage all --threads 8
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402  (импорт ee без инициализации)
from rca import detection_ch4  # noqa: E402  та же матрица весов кольца, что у ядра GEE

_REPO_ROOT = Path(__file__).resolve().parents[3]
LAYERS = "3.5.0"
SCRIPT_VERSION = "1.0"
OUT_NAME = "s_vs_mad_sample"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
# Выборка (обоснование в отчёте): по одному месяцу на сезон, годы 2021-2023; у SO₂ окно наблюдаемости март-октябрь,
# поэтому зимы нет и лето взято дважды (начало и конец); апрель 2021 и октябрь 2022 общие для двух газов
SAMPLE = {"NO2": ((2022, 1), (2021, 4), (2023, 7), (2022, 10)),
          "SO2": ((2021, 4), (2022, 6), (2023, 8), (2022, 10))}
SEASON_RU = {1: "зима", 4: "весна", 6: "начало лета", 7: "лето", 8: "конец лета", 10: "осень"}
QUANTILES = (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
SENTINEL = -9999.0  # значение замаскированных пикселей в выгрузке
ASSET_BANDS = ("z", "exc", "med", "mad", "v", "n_ring", "ring_extended", "observed")
RING_BANDS = ("v2750", "obs2750")
DEFAULT_CACHE = _REPO_ROOT / "data" / "cache" / "s_vs_mad"


# ---------------------------------------------------------------- сетки и кольцо (чистые функции)


def ring_offsets(inner_km: float, outer_km: float, pixel_km: float = v3lib.RING_SCALE_M / 1000) -> tuple[np.ndarray, np.ndarray]:
    """Смещения (строка, столбец) ячеек кольца по той же матрице весов, что ядро GEE
    (detection_ch4.build_annulus_weights_numpy; число ячеек равно v3lib.ring_cells)."""
    w = detection_ch4.build_annulus_weights_numpy(inner_km, outer_km, pixel_km)
    half = w.shape[0] // 2
    ii, jj = np.nonzero(w > 0)
    return (ii - half).astype(np.int64), (jj - half).astype(np.int64)


def bilinear_index(work_tr: list[float], ring_tr: list[float], shape_hw: tuple[int, int]) -> dict:
    """Индексы и веса билинейного переноса с сетки кольца (5500 м) на рабочую (2750 м) по центрам ячеек:
    значение в центре рабочей ячейки интерполируется между центрами четырёх узлов кольца (как resample("bilinear")
    GEE). work_tr и ring_tr: аффинные преобразования [a, 0, x0, 0, e, y0] в метрах одной проекции."""
    h, w = shape_hw
    xc = work_tr[2] + work_tr[0] * (np.arange(w) + 0.5)
    yc = work_tr[5] + work_tr[4] * (np.arange(h) + 0.5)
    fj = (xc - ring_tr[2]) / ring_tr[0] - 0.5
    fi = (yc - ring_tr[5]) / ring_tr[4] - 0.5
    j0 = np.floor(fj).astype(np.int64)
    i0 = np.floor(fi).astype(np.int64)
    return {"i0": i0, "wy": fi - i0, "j0": j0, "wx": fj - j0}


def bilinear(field: np.ndarray, idx: dict) -> tuple[np.ndarray, np.ndarray]:
    """Билинейный перенос поля узлов (NaN: нет значения) на рабочую сетку. Если часть из четырёх узлов без значения,
    веса нормируются по узлам со значением (второй выход: True, где нормировка понадобилась)."""
    i0, j0 = idx["i0"][:, None], idx["j0"][None, :]
    wy, wx = idx["wy"][:, None], idx["wx"][None, :]
    num = np.zeros((i0.shape[0], j0.shape[1]))
    den = np.zeros_like(num)
    full = np.ones(num.shape, bool)
    for di, dj, wgt in ((0, 0, (1 - wy) * (1 - wx)), (0, 1, (1 - wy) * wx), (1, 0, wy * (1 - wx)), (1, 1, wy * wx)):
        v = field[i0 + di, j0 + dj]
        ok = np.isfinite(v)
        wgt = np.broadcast_to(wgt, num.shape)
        num += np.where(ok, v, 0.0) * wgt
        den += np.where(ok, wgt, 0.0)
        full &= ok | (wgt == 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(den > 0, num / den, np.nan)
    return out, ~full & (den > 0)


def pick_ring(n_base: np.ndarray, need_base: int, base: dict, ext: dict) -> tuple[dict, np.ndarray]:
    """Основное кольцо, где оно обеспечено (не меньше need_base ячеек), иначе расширенное (v3lib._pick_ring);
    одинаково для M, S и MAD. Возвращает выбранные поля и маску «взято расширенное»."""
    short = n_base < need_base
    return {k: np.where(short, ext[k], base[k]) for k in base}, short


def quantiles(a: np.ndarray, qs: tuple = QUANTILES) -> dict:
    """Квантили конечных значений (ключи q01 ... q99) и число значений."""
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    out = {"n": int(a.size)}
    for q in qs:
        out[f"q{int(round(q * 100)):02d}"] = None if a.size == 0 else float(np.quantile(a, q))
    out["mean"] = None if a.size == 0 else float(np.mean(a))
    return out


def crossing(z_s: np.ndarray, z_m: np.ndarray, z_min: float) -> dict:
    """Ячейко-месяцы по разные стороны порога z_min: были не ниже порога при S и стали ниже при MAD (lost), были
    ниже и стали не ниже (gained); доли от всех ячейко-месяцев с z и от ячеек не ниже порога при S."""
    ok = np.isfinite(z_s) & np.isfinite(z_m)
    a, b = z_s[ok] >= z_min, z_m[ok] >= z_min
    n, above = int(ok.sum()), int(a.sum())
    lost, gained = int(np.sum(a & ~b)), int(np.sum(~a & b))
    return {"z_min": z_min, "n": n, "above_s": above, "above_mad": int(b.sum()), "lost": lost, "gained": gained,
            "share_other_side": (lost + gained) / n if n else None,
            "lost_share_of_above_s": lost / above if above else None}


def sha256_file(path: Path) -> str:
    return v3lib.file_sha256(Path(path))


# ---------------------------------------------------------------- локальные медианы кольца (numba)


def numba_kernels():
    """Ядра numba: медиана кольца, медиана модуля отклонения от центра (MAD) и число ячеек. Компиляция при первом
    вызове; потоки задаёт --threads (numba.set_num_threads)."""
    from numba import njit, prange

    @njit(parallel=True, cache=False)
    def ring_median(vals, valid, dy, dx, r0, r1, c0, c1):
        h, w = vals.shape
        out = np.full((r1 - r0, c1 - c0), np.nan)
        cnt = np.zeros((r1 - r0, c1 - c0), np.int64)
        k = dy.shape[0]
        for i in prange(r0, r1):
            buf = np.empty(k)
            for j in range(c0, c1):
                n = 0
                for t in range(k):
                    y = i + dy[t]
                    x = j + dx[t]
                    if 0 <= y < h and 0 <= x < w and valid[y, x]:
                        buf[n] = vals[y, x]
                        n += 1
                cnt[i - r0, j - c0] = n
                if n > 0:
                    out[i - r0, j - c0] = np.median(buf[:n])
        return out, cnt

    @njit(parallel=True, cache=False)
    def ring_mad(vals, valid, centre, dy, dx, r0, r1, c0, c1):
        """Классический MAD: медиана |v(y) − M(x)| по ячейкам кольца центра x (M(x) из centre, в координатах сетки)."""
        h, w = vals.shape
        out = np.full((r1 - r0, c1 - c0), np.nan)
        k = dy.shape[0]
        for i in prange(r0, r1):
            buf = np.empty(k)
            for j in range(c0, c1):
                m = centre[i, j]
                if not np.isfinite(m):
                    continue
                n = 0
                for t in range(k):
                    y = i + dy[t]
                    x = j + dx[t]
                    if 0 <= y < h and 0 <= x < w and valid[y, x]:
                        buf[n] = abs(vals[y, x] - m)
                        n += 1
                if n > 0:
                    out[i - r0, j - c0] = np.median(buf[:n])
        return out

    return ring_median, ring_mad


def ring_stats_local(vals: np.ndarray, valid: np.ndarray, inner_km: float, outer_km: float,
                     window: tuple[int, int, int, int], kernels) -> dict:
    """M, S, MAD и число ячеек одного кольца. M считается на всей сетке (нужен M(y) соседей для S), S и MAD в окне
    window = (r0, r1, c0, c1) узлов, покрывающем рабочую сетку с запасом. Семантика S как у compute_z_local при
    annulus_only=True: |v(y) − M(y)| там, где у y есть значение входа и M(y) определён (порог обеспеченности к M(y)
    не применяется)."""
    ring_median, ring_mad = kernels
    dy, dx = ring_offsets(inner_km, outer_km)
    h, w = vals.shape
    m_full, n_full = ring_median(vals, valid, dy, dx, 0, h, 0, w)
    dev = np.abs(vals - m_full)
    dev_ok = valid & np.isfinite(m_full)
    r0, r1, c0, c1 = window
    s, _ = ring_median(np.where(dev_ok, dev, 0.0), dev_ok, dy, dx, r0, r1, c0, c1)
    mad = ring_mad(vals, valid, m_full, dy, dx, r0, r1, c0, c1)
    return {"med": m_full[r0:r1, c0:c1], "n": n_full[r0:r1, c0:c1].astype(float), "s": s, "mad": mad,
            "ring_cells": int(dy.shape[0])}


# ---------------------------------------------------------------- выгрузка из GEE


def grid_of(info_band: dict) -> tuple[list[float], tuple[int, int]]:
    """Преобразование и размер (строк, столбцов) полосы ассета из getInfo."""
    tr = [float(v) for v in info_band["crs_transform"]]
    w, h = info_band["dimensions"]
    return tr, (int(h), int(w))


TILE_MAX = 512  # сторона плитки выгрузки, пикселей: см. download


def download(img, tr: list[float], shape_hw: tuple[int, int], bands: tuple[str, ...], path: Path,
             max_split: int = 4, tile_max: int = TILE_MAX) -> np.ndarray:
    """Выгрузка изображения на заданную сетку (crs_transform и размер) плитками не больше tile_max пикселей по
    стороне; при отказе сервера плитки дробятся вдвое мельче (до max_split ступеней). Возвращает массив
    [полоса, строка, столбец] float32 и пишет npz в path.

    Плитки не крупнее 512 пикселей обязательны для композита на лету: на запросе 839×839 ячеек 2750 м сервер берёт
    другой уровень пирамиды продукта L3, и совпадение v с ассетом слоя падает до 59 %, а плитками 256 и 512 оно 100 %
    (замер 2026-12-01, NO₂ 2021-04)."""
    import rasterio

    h, w = shape_hw
    for step in range(max_split):
        size = max(16, tile_max // (2 ** step))
        rb = list(range(0, h, size)) + [h]
        cb = list(range(0, w, size)) + [w]
        out = np.full((len(bands), h, w), np.nan, np.float32)
        ok = True
        for a in range(len(rb) - 1):
            for b in range(len(cb) - 1):
                r0, r1, c0, c1 = rb[a], rb[a + 1], cb[b], cb[b + 1]
                ttr = [tr[0], 0.0, tr[2] + tr[0] * c0, 0.0, tr[4], tr[5] + tr[4] * r0]
                part = path.with_name(f"_part_{path.stem}_{a}{b}.tif")
                try:
                    url = img.getDownloadURL({"bands": list(bands), "crs": v3lib.CRS, "crs_transform": ttr,
                                              "dimensions": f"{c1 - c0}x{r1 - r0}", "format": "GEO_TIFF"})
                    urllib.request.urlretrieve(url, part)
                except (urllib.error.HTTPError, Exception) as exc:  # noqa: BLE001  отказ сервера: дробим дальше
                    print(f"    плитки {size}: отказ ({type(exc).__name__}: {str(exc)[:160]}), дроблю", flush=True)
                    part.unlink(missing_ok=True)
                    ok = False
                    break
                with rasterio.open(part) as ds:
                    got = ds.read().astype(np.float32)
                    if [float(v) for v in ds.transform[:6]] != [ttr[0], 0.0, ttr[2], 0.0, ttr[4], ttr[5]]:
                        raise SystemExit(f"{part.name}: сетка выгрузки {ds.transform} не та, что запрошена {ttr}")
                    if ds.nodata is not None:
                        got[got == ds.nodata] = np.nan
                part.unlink()
                out[:, r0:r1, c0:c1] = got
            if not ok:
                break
        if ok:
            got = out.copy()
            got[~np.isfinite(got)] = SENTINEL  # -inf и NaN выгрузки считаются маской
            np.savez_compressed(path, data=got, bands=np.array(bands), transform=np.array(tr), shape=np.array(shape_hw),
                                tile=np.array(size))
            return got
    raise SystemExit(f"не удалось выгрузить {path.name} даже плитками {max(16, tile_max // 2 ** (max_split - 1))}")


def fetch_clean(cache: Path) -> dict:
    """Маска чистых ячеек 3.5.0 на её собственной сетке 5500 м (она же сетка кольца): 1 чистая, 0 нет, вне поддержки
    SENTINEL (маска не определена, в кольцо не входит). Выгружается один раз."""
    import ee

    path = cache / "clean_mask_v35.npz"
    meta_path = cache / "clean_mask_v35.meta.json"
    if path.exists() and meta_path.exists():
        return json.loads(meta_path.read_text(encoding="utf-8"))
    asset_id = v3lib.CLEAN_MASK_ASSETS[LAYERS]
    info = ee.Image(asset_id).getInfo()
    tr, hw = grid_of(next(b for b in info["bands"] if b["id"] == "clean"))
    if abs(tr[0] - v3lib.RING_SCALE_M) > 1e-6:
        raise SystemExit(f"шаг маски {tr[0]} не равен шагу кольца {v3lib.RING_SCALE_M}")
    download(ee.Image(asset_id).select("clean").unmask(SENTINEL).toFloat(), tr, hw, ("clean",), path)
    meta = {"asset_id": asset_id, "transform": tr, "shape": list(hw), "sha256": sha256_file(path),
            "properties": {k: info.get("properties", {}).get(k) for k in ("layers_version", "support_km", "scale_m", "built")},
            "fetch_date": time.strftime("%Y-%m-%d")}
    meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    return meta


MEDIAN_PROBE_N = (51, 101, 201, 500, 1000, 2000, 3000)


def median_probe(cache: Path) -> dict:
    """Медиана ee.Reducer.median на списках известных значений против numpy: где GEE переходит от точной медианы к
    гистограмме. Выборки: нормальная N(10, 3) и модуль отклонения |N(0, 3)| (форма входа S), зерно 20261201."""
    import ee

    path = cache / "gee_median_probe.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    rng = np.random.default_rng(20261201)
    rows = []
    for kind in ("normal", "abs_dev"):
        for n in MEDIAN_PROBE_N:
            x = rng.normal(10.0, 3.0, n) if kind == "normal" else np.abs(rng.normal(0.0, 3.0, n))
            x = np.round(x, 6)
            g = float(ee.List(x.tolist()).reduce(ee.Reducer.median()).getInfo())
            ref = float(np.median(x))
            rows.append({"kind": kind, "n": n, "gee": g, "numpy": ref, "rel_diff": (g - ref) / ref})
    doc = {"date": time.strftime("%Y-%m-%d"), "seed": 20261201, "rows": rows}
    path.write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    return doc


def fetch_month(gas: str, year: int, month: int, cache: Path, clean_meta: dict) -> dict:
    """Вход кольца на лету и полосы ассета месяца.

    Вход кольца: композит месяца тем же выражением, что в v3lib.exceedance (monthly_composite, v и observed,
    reproject на 2750 м), выгруженный плитками не больше 512 ячеек на сетке 2750 м, совмещённой с сеткой маски
    (поддержка: область плюс 260 км). Узел кольца 5500 м берёт ячейку 2750 м своей фазы 00 (левая верхняя), как
    v3lib._to_ring_scale (сверено на лету: _to_ring_scale совпадает с фазой 00 во всех узлах окна). Ассет месяца
    хранит v только в области и только там, где кольцо годно, поэтому вход берётся с пути на лету; совпадение с полосой
    v ассета сверяется при расчёте."""
    import ee

    asset_id = f"{v3lib.monthly_collection(gas, LAYERS)}/{gas}_{year}_{month:02d}"
    tag = f"{gas}_{year}_{month:02d}"
    meta_path = cache / f"{tag}.meta.json"
    if meta_path.exists() and (cache / f"{tag}_ring.npz").exists() and (cache / f"{tag}_asset.npz").exists():
        print(f"  {tag}: уже в кэше", flush=True)
        return json.loads(meta_path.read_text(encoding="utf-8"))
    t0 = time.time()
    asset = ee.Image(asset_id)
    ainfo = asset.getInfo()
    props = ainfo.get("properties", {})
    if props.get("algorithm_version") != LAYERS:
        raise SystemExit(f"{asset_id}: algorithm_version {props.get('algorithm_version')}, ожидается {LAYERS}")
    work_tr, work_hw = grid_of(next(b for b in ainfo["bands"] if b["id"] == "z"))
    ring_tr, ring_hw = clean_meta["transform"], tuple(clean_meta["shape"])
    if abs(work_tr[0] - v3lib.WORK_SCALE_M) > 1e-6:
        raise SystemExit(f"шаг рабочей сетки {work_tr[0]} не равен {v3lib.WORK_SCALE_M}")
    fine_tr = [v3lib.WORK_SCALE_M, 0.0, ring_tr[2], 0.0, -v3lib.WORK_SCALE_M, ring_tr[5]]
    fine_hw = (2 * ring_hw[0], 2 * ring_hw[1])
    comp = v3lib.monthly_composite(gas, year, month)
    fine = lambda im: im.reproject(crs=v3lib.CRS, scale=v3lib.WORK_SCALE_M)  # noqa: E731  как первый шаг _to_ring_scale
    ring_img = (fine(comp.select("v")).unmask(SENTINEL).rename("v2750")
                .addBands(fine(comp.select("observed")).unmask(0).rename("obs2750")).toFloat())
    download(ring_img, fine_tr, fine_hw, RING_BANDS, cache / f"{tag}_ring.npz")
    t1 = time.time()
    a_img = ee.Image.cat([asset.select(b).unmask(SENTINEL).rename(b) for b in ASSET_BANDS]).toFloat()
    download(a_img, work_tr, work_hw, ASSET_BANDS, cache / f"{tag}_asset.npz")
    meta = {"gas": gas, "year": year, "month": month, "asset_id": asset_id,
            "asset_properties": {k: props.get(k) for k in ("params_hash", "config_id", "algorithm_version", "run_id",
                                                           "build_date", "clean_mask", "ring_spread", "ring_sampling")},
            "work_transform": work_tr, "work_shape": list(work_hw), "ring_transform": ring_tr, "ring_shape": list(ring_hw),
            "fine_transform": fine_tr, "fine_shape": list(fine_hw), "tile_max": TILE_MAX,
            "clean_mask_asset": v3lib.CLEAN_MASK_ASSETS[LAYERS], "fetch_date": time.strftime("%Y-%m-%d"),
            "seconds_ring": round(t1 - t0, 1), "seconds_asset": round(time.time() - t1, 1),
            "ring_expression": "monthly_composite(gas, year, month): v и observed .reproject(EPSG:6931, 2750); узел "
                               "5500 м = ячейка фазы 00; маска кольца clean_mask_v35 == 1 и observed узла"}
    for kind in ("ring", "asset"):
        meta[f"sha256_{kind}"] = sha256_file(cache / f"{tag}_{kind}.npz")
    meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"  {tag}: вход кольца {meta['seconds_ring']} с, ассет {meta['seconds_asset']} с", flush=True)
    return meta


# ---------------------------------------------------------------- расчёт по месяцу


def load_npz(path: Path) -> dict:
    d = np.load(path, allow_pickle=False)
    data = d["data"].astype(np.float64)
    data[data == SENTINEL] = np.nan
    return {str(b): data[i] for i, b in enumerate(d["bands"])}


def field_raster(src_path: Path, tr: list[float], shape_hw: tuple[int, int]) -> tuple[np.ndarray, list[dict]]:
    """Номера полей каталога (level = field, 1..N; 0 вне полей) на рабочей сетке по центрам ячеек; число ячеек каждого
    поля сверяется с cells записи (полигоны собраны из границ ячеек, segment.polygons_from_labels)."""
    from pyproj import Transformer
    from rasterio import features
    from rasterio.transform import Affine
    from shapely.geometry import mapping, shape
    from shapely.ops import transform as shp_transform

    doc = json.loads(src_path.read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    recs, shapes = [], []
    for f in doc["features"]:
        p = f["properties"]
        if p.get("level") != "field":
            continue
        recs.append({"id": p["id"], "cells": int(p["cells"]), "position": p.get("position"), "tier": p.get("tier")})
        shapes.append((mapping(shp_transform(fwd, shape(f["geometry"]))), len(recs)))
    lab = features.rasterize(shapes, out_shape=shape_hw, transform=Affine(*tr[:6]), fill=0, all_touched=False,
                             dtype="int32")
    counts = np.bincount(lab.ravel(), minlength=len(recs) + 1)
    bad = [r["id"] for i, r in enumerate(recs, 1) if counts[i] != r["cells"]]
    if bad:
        raise SystemExit(f"{src_path.name}: число ячеек по полигону не совпало с cells у {len(bad)} полей ({bad[:5]})")
    return lab, recs


def compare(local: np.ndarray, layer: np.ndarray, mask: np.ndarray) -> dict:
    """Сверка локального значения со слоем: квантили относительной разности и доли ячеек в допуске."""
    ok = mask & np.isfinite(local) & np.isfinite(layer) & (np.abs(layer) > 0)
    rel = (local[ok] - layer[ok]) / np.abs(layer[ok])
    return {"n": int(ok.sum()), "n_missing_local": int(np.sum(mask & np.isfinite(layer) & ~np.isfinite(local))),
            "share_rel_lt_1e-4": float(np.mean(np.abs(rel) < 1e-4)) if rel.size else None,
            "share_rel_lt_1e-2": float(np.mean(np.abs(rel) < 1e-2)) if rel.size else None,
            "share_rel_lt_5e-2": float(np.mean(np.abs(rel) < 5e-2)) if rel.size else None,
            "rel_diff": quantiles(rel), "abs_rel_max": float(np.max(np.abs(rel))) if rel.size else None}


def input_check(ring: dict, asset: dict, fine_tr: list[float], work_tr: list[float]) -> dict:
    """Композит на лету (сетка 2750 м поддержки) против полос v и observed ассета месяца на общей части сеток: доля
    ячеек с тем же значением (относительная разность < 1e-6) и совпадение наблюдённости."""
    oi = int(round((fine_tr[5] - work_tr[5]) / work_tr[0]))
    oj = int(round((work_tr[2] - fine_tr[2]) / work_tr[0]))
    h, w = asset["v"].shape
    vf = ring["v2750"][oi:oi + h, oj:oj + w]
    of = np.nan_to_num(ring["obs2750"][oi:oi + h, oj:oj + w])
    va = asset["v"]
    ok = np.isfinite(vf) & np.isfinite(va)
    same = np.abs(vf[ok] - va[ok]) <= 1e-6 * np.maximum(1.0, np.abs(va[ok]))
    oa = np.nan_to_num(asset["observed"])
    return {"offset_cells": [oi, oj], "v_both": int(ok.sum()), "v_same_share": float(np.mean(same)) if ok.any() else None,
            "v_asset_only": int(np.sum(np.isfinite(va) & ~np.isfinite(vf))),
            "observed_agree_share": float(np.mean((of >= 0.5) == (oa >= 0.5)))}


def month_result(gas: str, year: int, month: int, cache: Path, src_path: Path, z_min: float, kernels) -> dict:
    """Все сравнения одного месяца; возвращает числа и массивы ячеек полей для общей сводки."""
    tag = f"{gas}_{year}_{month:02d}"
    meta = json.loads((cache / f"{tag}.meta.json").read_text(encoding="utf-8"))
    for kind in ("ring", "asset"):
        if sha256_file(cache / f"{tag}_{kind}.npz") != meta[f"sha256_{kind}"]:
            raise SystemExit(f"{tag}_{kind}.npz: sha256 не совпал с записанным при выгрузке")
    ring, asset = load_npz(cache / f"{tag}_ring.npz"), load_npz(cache / f"{tag}_asset.npz")
    clean = load_npz(cache / "clean_mask_v35.npz")["clean"]
    ring_tr, work_tr, fine_tr = meta["ring_transform"], meta["work_transform"], meta["fine_transform"]
    work_hw = tuple(meta["work_shape"])
    g = v3lib.GAS[gas]
    floor = float(g["mad_floor"])
    # вход 2750 м: в области значения ассета слоя (v там, где оно сохранено, observed везде в области), вне области и
    # там, где ассет v не хранит (кольцо не годно), композит на лету (см. input_check и развилку 4 в отчёте)
    v2750, o2750 = ring["v2750"].copy(), ring["obs2750"].copy()
    oi = int(round((fine_tr[5] - work_tr[5]) / work_tr[0]))
    oj = int(round((work_tr[2] - fine_tr[2]) / work_tr[0]))
    win = (slice(oi, oi + work_hw[0]), slice(oj, oj + work_hw[1]))
    blk_v, blk_o = v2750[win], o2750[win]
    have_v, have_o = np.isfinite(asset["v"]), np.isfinite(asset["observed"])
    blk_v[have_v] = asset["v"][have_v]
    blk_o[have_o] = asset["observed"][have_o]
    filled = {"cells_asset_v": int(have_v.sum()), "cells_fly_v_in_work_grid": int(np.sum(np.isfinite(blk_v) & ~have_v)),
              "cells_fly_v_outside_work_grid": int(np.isfinite(v2750).sum() - np.isfinite(blk_v).sum())}
    # узел 5500 м: ячейка 2750 м фазы 00 (v3lib._to_ring_scale); маска кольца: чистый узел и наблюдённый узел
    vals = v2750[0::2, 0::2]
    obs = np.nan_to_num(o2750[0::2, 0::2]) >= 0.5
    if vals.shape != clean.shape:
        raise SystemExit(f"{tag}: сетка входа {vals.shape} не совпала с сеткой маски {clean.shape}")
    valid = np.isfinite(vals) & obs & (np.nan_to_num(clean, nan=0.0) == 1)
    vals = np.where(valid, vals, 0.0)
    # окно узлов, покрывающее рабочую сетку с запасом в узел для билинейного переноса
    idx = bilinear_index(work_tr, ring_tr, work_hw)
    r0, r1 = int(idx["i0"].min()), int(idx["i0"].max()) + 2
    c0, c1 = int(idx["j0"].min()), int(idx["j0"].max()) + 2
    t0 = time.time()
    base = ring_stats_local(vals, valid, g["inner_km"], g["outer_km"], (r0, r1, c0, c1), kernels)
    ext = ring_stats_local(vals, valid, g["inner_km"], g["outer_km"] + v3lib.RING_EXTEND_KM, (r0, r1, c0, c1), kernels)
    t_ring = time.time() - t0
    need_b = v3lib.ring_min_cells(g["inner_km"], g["outer_km"])
    need_e = v3lib.ring_min_cells(g["inner_km"], g["outer_km"] + v3lib.RING_EXTEND_KM)
    if base["ring_cells"] != v3lib.ring_cells(g["inner_km"], g["outer_km"]):
        raise SystemExit("число ячеек кольца не совпало с v3lib.ring_cells")
    picked, short = pick_ring(base["n"], need_b, {k: base[k] for k in ("med", "s", "mad")},
                              {k: ext[k] for k in ("med", "s", "mad")})
    n_ring = np.where(short, ext["n"], base["n"])
    ring_ok = n_ring / np.where(short, need_e, need_b)
    # перенос на рабочую сетку (индексы окна)
    sub = {"i0": idx["i0"] - r0, "wy": idx["wy"], "j0": idx["j0"] - c0, "wx": idx["wx"]}
    m_f, _ = bilinear(picked["med"], sub)
    s_f, s_renorm = bilinear(picked["s"], sub)
    mad_f, _ = bilinear(picked["mad"], sub)
    ok_f, _ = bilinear(np.where(np.isfinite(ring_ok), ring_ok, np.nan), sub)

    # ячейки с определённым фоном: в слое определён разброс кольца (полоса mad), то есть кольцо годно
    bg = np.isfinite(asset["mad"])
    lab, recs = field_raster(src_path, work_tr, work_hw)
    in_field = lab > 0
    z_s = asset["z"]
    exc = asset["exc"]
    s_eff, mad_eff = np.maximum(s_f, floor), np.maximum(mad_f, floor)
    # основной вариант: z слоя, умноженный на отношение знаменателей одной (локальной) реализации медианы; проверочный:
    # exc слоя, делённый на локальный MAD (несёт и расхождение медианы GEE с точной, см. сверку S)
    z_mad = z_s * s_eff / mad_eff
    z_mad_alt = exc / (v3lib.MAD_TO_SIGMA_GAUSSIAN * mad_eff)
    z_check = exc / (v3lib.MAD_TO_SIGMA_GAUSSIAN * np.maximum(asset["mad"], floor))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_raw = np.where(mad_f > 0, s_f / mad_f, np.nan)  # MAD = 0 (вырожденное кольцо): отношение не определено
    ratio_eff = s_eff / mad_eff
    zcells = in_field & np.isfinite(z_s) & np.isfinite(z_mad) & (np.nan_to_num(asset["observed"]) == 1)
    res = {
        "gas": gas, "year": year, "month": month, "season": SEASON_RU.get(month), "asset": meta["asset_id"],
        "asset_properties": meta["asset_properties"], "sha256_ring_input": meta["sha256_ring"],
        "sha256_asset_bands": meta["sha256_asset"], "floor": floor, "z_min": z_min,
        "ring_need": {"base": need_b, "extended": need_e, "cells_base": base["ring_cells"], "cells_extended": ext["ring_cells"]},
        "seconds_ring_stats": round(t_ring, 1),
        "input": {"ring_nodes_valid": int(valid.sum()), "check": input_check(ring, asset, fine_tr, work_tr),
                  "hybrid": filled},
        "checks": {
            "z_layer_equals_exc_over_sigma": compare(z_check, z_s, np.isfinite(z_s)),
            # M сверяется в единицах знаменателя: |ΔM| / (1,4826 · max(S слоя, предел)) есть сдвиг z от расхождения M
            "med_local_vs_layer_z_units": quantiles(np.abs(m_f - asset["med"])[bg]
                                                    / (v3lib.MAD_TO_SIGMA_GAUSSIAN * np.maximum(asset["mad"][bg], floor))),
            "s_local_vs_layer": compare(s_f, asset["mad"], bg),
            "s_local_vs_layer_fields": compare(s_f, asset["mad"], bg & in_field),
            # медиана GEE на выборках больше maxRaw считается по гистограмме: сверка S по обеспеченности кольца
            "s_local_vs_layer_ring_le_1000": compare(s_f, asset["mad"], bg & (bilinear(n_ring, sub)[0] <= 1000)),
            "s_local_vs_layer_ring_gt_1000": compare(s_f, asset["mad"], bg & (bilinear(n_ring, sub)[0] > 1000)),
            "ring_extended_local_vs_layer": {
                "n": int(np.sum(bg & np.isfinite(asset["ring_extended"]))),
                "agree": float(np.mean((bilinear(short.astype(float), sub)[0][bg] > 0.5)
                                       == (asset["ring_extended"][bg] > 0.5))) if bg.any() else None},
            "valid_local_vs_layer": {"layer_bg": int(bg.sum()), "local_valid": int(np.sum(np.nan_to_num(ok_f) >= 1)),
                                     "both": int(np.sum(bg & (np.nan_to_num(ok_f) >= 1)))},
            "s_renormalised_cells": int(np.sum(s_renorm & bg)),
        },
        "all_cells": {"n": int(bg.sum()), "ratio_raw": quantiles(ratio_raw[bg]), "ratio_eff": quantiles(ratio_eff[bg]),
                      "s": quantiles(s_f[bg]), "mad": quantiles(mad_f[bg]), "s_layer": quantiles(asset["mad"][bg]),
                      "share_s_below_floor": float(np.mean(s_f[bg] < floor)), "share_mad_below_floor": float(np.mean(mad_f[bg] < floor)),
                      "share_mad_gt_s": float(np.mean(mad_f[bg] > s_f[bg])),
                      "share_ring_extended": float(np.mean(bilinear(short.astype(float), sub)[0][bg] > 0.5))},
        "field_cells": {"n": int((bg & in_field).sum()), "ratio_raw": quantiles(ratio_raw[bg & in_field]),
                        "ratio_eff": quantiles(ratio_eff[bg & in_field]), "s": quantiles(s_f[bg & in_field]),
                        "mad": quantiles(mad_f[bg & in_field]),
                        "share_mad_gt_s": float(np.mean(mad_f[bg & in_field] > s_f[bg & in_field])) if (bg & in_field).any() else None},
        "z_fields": {"n": int(zcells.sum()), "z_s": quantiles(z_s[zcells]), "z_mad": quantiles(z_mad[zcells]),
                     "diff": quantiles((z_mad - z_s)[zcells]), "ratio": quantiles((z_mad / z_s)[zcells & (np.abs(z_s) > 1e-6)]),
                     "crossing": crossing(z_s[zcells], z_mad[zcells], z_min),
                     "crossing_alt": crossing(z_s[zcells], z_mad_alt[zcells], z_min),
                     "diff_alt_vs_main": quantiles((z_mad_alt - z_mad)[zcells])},
    }
    pooled = {"ratio_raw_all": ratio_raw[bg], "ratio_eff_all": ratio_eff[bg], "ratio_raw_fields": ratio_raw[bg & in_field],
              "ratio_eff_fields": ratio_eff[bg & in_field], "z_s": z_s[zcells], "z_mad": z_mad[zcells],
              "z_mad_alt": z_mad_alt[zcells], "field_id": lab[zcells]}
    return {"result": res, "pooled": pooled, "fields": recs}


# ---------------------------------------------------------------- отчёт


def fmt(v, nd: int = 2) -> str:
    if v is None:
        return "?"
    return f"{v:.{nd}f}".replace(".", ",")


def pct(v, nd: int = 1) -> str:
    return "?" if v is None else f"{100 * v:.{nd}f} %".replace(".", ",")


def qrow(label: str, q: dict, nd: int = 2) -> str:
    return (f"| {label} | {q['n']} | " + " | ".join(fmt(q[f'q{int(round(x * 100)):02d}'], nd) for x in QUANTILES) + " |")


QHEAD = ("| выборка | n | " + " | ".join(f"{int(round(x * 100))} %" for x in QUANTILES) + " |",
         "|---|---|" + "---|" * len(QUANTILES))


def report_lines(doc: dict) -> list[str]:
    prov = doc["provenance"]
    L = ["# S против классического MAD кольца на выборке месяцев (каталог 3.5.0, без пересборки)", "",
         f"Дата прогона: {prov['run_date']}. Скрипт `src/py/v3/{OUT_NAME}.py` (версия {SCRIPT_VERSION}, sha256 "
         f"`{prov['script_sha256'][:12]}`); все числа и происхождение в `{OUT_NAME}.json`. Задача 2.11 change "
         "`no2-so2-article-v3`, решение архитектора 2026-12-01, п. 7; каркас статьи, разделы 2.3 и 4.5. Команда: "
         f"`{prov['command']}`. Время счёта {prov['seconds_total']} с.", "",
         "## Определения и выборка", "",
         "- S(x) (знаменатель z слоёв 3.5.0, `v3lib._ring_stats`, методика 2.3): медиана по ячейкам y кольца x модуля "
         "|v(y) − M(y)|, где M(y) медиана кольца вокруг y.",
         "- Классический MAD(x): медиана по тем же ячейкам y кольца x модуля |v(y) − M(x)|, где M(x) медиана того же "
         "кольца.",
         "- Общее для обоих: чистые наблюдённые узлы кольца (маска `clean_mask_v35` на сетке 5500 м и наблюдённость "
         "узла), радиусы NO₂ 50-150 км, SO₂ 100-200 км, расширение на 50 км при обеспеченности основного кольца ниже "
         "30 % (NO₂ 623 из 2076, SO₂ 938 из 3124; расширенное NO₂ 1172 из 3904, SO₂ 1638 из 5460), вход кольца одной "
         "ячейкой 2750 м в узле 5500 м, билинейный перенос на 2750 м, нижний предел после переноса (NO₂ 0,3, SO₂ "
         "3,0 мкмоль/м²), z = exc / (1,4826 · max(знаменатель, предел)).",
         "- z_S есть z слоя 3.5.0; z_MAD = z_S · max(S, предел) / max(MAD, предел), где S и MAD из одного локального "
         "расчёта (точная медиана); проверочный вариант z_MAD = exc слоя / (1,4826 · max(MAD, предел)). Отношение S/MAD "
         "до предела (сырое) и после предела (действующее, им и меняется z).",
         "- Выборка: " + "; ".join(f"{GAS_RU[g]} " + ", ".join(f"{y}-{m:02d} ({SEASON_RU[m]})" for y, m in SAMPLE[g])
                                   for g in doc["gases"]) + ". " + doc["sample_reason"], "",
         "Ячейки «с определённым фоном»: ячейки 2750 м области, где в слое определена полоса mad (кольцо годно), "
         "независимо от наблюдённости самой ячейки. Ячейки полей: ячейки внутри полигонов полей каталога 3.5.0 своего "
         "газа (level = field, `sources_{gas}_2019-2025.geojson`, число ячеек по полигону сверено с cells). Сравнение z "
         "только по наблюдённым ячейкам полей с z слоя (ячейко-месяцы).", ""]
    L += ["## Сводка", ""]
    for gas, g in doc["gases"].items():
        P = g["pooled"]
        L.append(f"- {GAS_RU[gas]}, 4 месяца вместе: медиана сырого S/MAD по всем ячейкам с фоном {fmt(P['all']['ratio_raw']['q50'])} "
                 f"(5-95 %: {fmt(P['all']['ratio_raw']['q05'])}-{fmt(P['all']['ratio_raw']['q95'])}), по ячейкам полей "
                 f"{fmt(P['fields']['ratio_raw']['q50'])} ({fmt(P['fields']['ratio_raw']['q05'])}-{fmt(P['fields']['ratio_raw']['q95'])}); "
                 f"действующее отношение по ячейкам полей {fmt(P['fields']['ratio_eff']['q50'])} "
                 f"({fmt(P['fields']['ratio_eff']['q05'])}-{fmt(P['fields']['ratio_eff']['q95'])}). z в ячейках полей: "
                 f"медиана z_MAD / z_S {fmt(P['z']['ratio']['q50'])}, медиана z_MAD − z_S {fmt(P['z']['diff']['q50'])}; по "
                 f"другую сторону z_min {fmt(doc['z_min'][gas], 1)} оказываются {pct(P['z']['crossing']['share_other_side'])} "
                 f"ячейко-месяцев полей ({P['z']['crossing']['lost']} ушли ниже, {P['z']['crossing']['gained']} поднялись "
                 f"из {P['z']['crossing']['n']}; ушли {pct(P['z']['crossing']['lost_share_of_above_s'])} из "
                 f"{P['z']['crossing']['above_s']} ячейко-месяцев не ниже порога при S).")
        sc = [r["checks"]["s_local_vs_layer"] for r in g["months"]]
        zc = [r["checks"]["z_layer_equals_exc_over_sigma"]["share_rel_lt_1e-4"] for r in g["months"]]
        L.append(f"  Сверка со слоем: z слоя равен exc / (1,4826 · max(mad, предел)) в {pct(min(zc), 2)}-{pct(max(zc), 2)} "
                 f"ячеек; локальный S в пределах 5 % от S слоя в {pct(min(c['share_rel_lt_5e-2'] for c in sc))}-"
                 f"{pct(max(c['share_rel_lt_5e-2'] for c in sc))} ячеек с фоном по месяцам, медиана относительной разности "
                 f"от {fmt(min(c['rel_diff']['q50'] for c in sc), 4)} до {fmt(max(c['rel_diff']['q50'] for c in sc), 4)}.")
    L.append("")
    for gas, g in doc["gases"].items():
        L += [f"## {GAS_RU[gas]}", "", "### Отношение S/MAD (квантили)", "", *QHEAD]
        for r in g["months"]:
            lab = f"{r['year']}-{r['month']:02d}"
            L.append(qrow(f"{lab}, все с фоном, сырое", r["all_cells"]["ratio_raw"]))
            L.append(qrow(f"{lab}, поля, сырое", r["field_cells"]["ratio_raw"]))
        P = g["pooled"]
        L.append(qrow("4 месяца, все с фоном, сырое", P["all"]["ratio_raw"]))
        L.append(qrow("4 месяца, все с фоном, действующее", P["all"]["ratio_eff"]))
        L.append(qrow("4 месяца, поля, сырое", P["fields"]["ratio_raw"]))
        L.append(qrow("4 месяца, поля, действующее", P["fields"]["ratio_eff"]))
        L += ["", "Доли ячеек с фоном: MAD > S; S и MAD ниже предела; расширенное кольцо:", "",
              "| месяц | ячеек с фоном | MAD > S | S < предела | MAD < предела | расширенное | медиана S | медиана MAD | ячеек полей | MAD > S в полях |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for r in g["months"]:
            a, f = r["all_cells"], r["field_cells"]
            L.append(f"| {r['year']}-{r['month']:02d} | {a['n']} | {pct(a['share_mad_gt_s'])} | {pct(a['share_s_below_floor'])} | "
                     f"{pct(a['share_mad_below_floor'])} | {pct(a['share_ring_extended'])} | {fmt(a['s']['q50'])} | "
                     f"{fmt(a['mad']['q50'])} | {f['n']} | {pct(f['share_mad_gt_s'])} |")
        L += ["", f"### Месячный z в ячейках полей (z_min {fmt(doc['z_min'][gas], 1)})", "",
              "Разность z_MAD − z_S и отношение z_MAD / z_S (квантили) по наблюдённым ячейкам полей:", "", *QHEAD]
        for r in g["months"]:
            lab = f"{r['year']}-{r['month']:02d}"
            L.append(qrow(f"{lab}, z_MAD − z_S", r["z_fields"]["diff"]))
            L.append(qrow(f"{lab}, z_MAD / z_S", r["z_fields"]["ratio"]))
        L.append(qrow("4 месяца, z_S", P["z"]["z_s"]))
        L.append(qrow("4 месяца, z_MAD", P["z"]["z_mad"]))
        L.append(qrow("4 месяца, z_MAD − z_S", P["z"]["diff"]))
        L.append(qrow("4 месяца, z_MAD / z_S", P["z"]["ratio"]))
        L += ["", "Ячейко-месяцы полей по разные стороны z_min (ушли: z_S не ниже порога, z_MAD ниже; поднялись: наоборот):", "",
              "| месяц | ячейко-месяцев | не ниже порога при S | при MAD | ушли | поднялись | по другую сторону | ушли от не ниже при S | проверочный вариант: ушли / поднялись |",
              "|---|---|---|---|---|---|---|---|---|"]
        for r in g["months"] + [{"year": "4 месяца", "month": None, "z_fields": {"crossing": P["z"]["crossing"],
                                                                                "crossing_alt": P["z"]["crossing_alt"]}}]:
            c, ca = r["z_fields"]["crossing"], r["z_fields"]["crossing_alt"]
            lab = r["year"] if r["month"] is None else f"{r['year']}-{r['month']:02d}"
            L.append(f"| {lab} | {c['n']} | {c['above_s']} | {c['above_mad']} | {c['lost']} | {c['gained']} | "
                     f"{pct(c['share_other_side'])} | {pct(c['lost_share_of_above_s'])} | {ca['lost']} / {ca['gained']} |")
        L += ["", f"Полей 3.5.0 с хотя бы одним ячейко-месяцем выборки не ниже порога при S: {P['fields_above_s']}; из них "
                  f"без единого такого ячейко-месяца при MAD: {P['fields_lost_all']}.", ""]
        L += ["### Сверка локального расчёта со слоем 3.5.0", "",
              "Вход: доля ячеек, где v композита на лету равен v ассета. z слоя: доля ячеек, где z = exc / (1,4826 · "
              "max(mad, предел)) с точностью 1e-4. M: медиана и 99-й процентиль |ΔM| в единицах знаменателя (сдвиг z). "
              "S: доли ячеек с относительной разностью меньше 1e-4, 1e-2, 5e-2, всего и отдельно при обеспеченности кольца "
              "не больше 1000 и больше 1000 ячеек.", "",
              "| месяц | вход = ассет | z слоя | M: сдвиг z, медиана / 99 % | S: 1e-4 / 1e-2 / 5e-2 | S при n ≤ 1000: 1e-4 / 1e-2 | S при n > 1000: 1e-2 / 5e-2 | S в полях: 1e-2 / 5e-2 | отн. разность S: 1 %, 50 %, 99 % | расширенное: согласие |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for r in g["months"]:
            c = r["checks"]
            zc, mq, sc, sf = (c["z_layer_equals_exc_over_sigma"], c["med_local_vs_layer_z_units"], c["s_local_vs_layer"],
                              c["s_local_vs_layer_fields"])
            s1, s2 = c["s_local_vs_layer_ring_le_1000"], c["s_local_vs_layer_ring_gt_1000"]
            ic = r["input"]["check"]
            L.append(f"| {r['year']}-{r['month']:02d} | {pct(ic['v_same_share'], 2)} | {pct(zc['share_rel_lt_1e-4'], 2)} | "
                     f"{fmt(mq['q50'], 4)} / {fmt(mq['q99'], 3)} | {pct(sc['share_rel_lt_1e-4'])} / {pct(sc['share_rel_lt_1e-2'])} / "
                     f"{pct(sc['share_rel_lt_5e-2'])} | {pct(s1['share_rel_lt_1e-4'])} / {pct(s1['share_rel_lt_1e-2'])} "
                     f"(n {s1['n']}) | {pct(s2['share_rel_lt_1e-2'])} / {pct(s2['share_rel_lt_5e-2'])} (n {s2['n']}) | "
                     f"{pct(sf['share_rel_lt_1e-2'])} / {pct(sf['share_rel_lt_5e-2'])} | {fmt(sc['rel_diff']['q01'], 4)}, "
                     f"{fmt(sc['rel_diff']['q50'], 4)}, {fmt(sc['rel_diff']['q99'], 4)} | "
                     f"{pct(c['ring_extended_local_vs_layer']['agree'])} |")
        L.append("")
    mp = doc.get("gee_median_probe")
    if mp:
        L += ["## Медиана GEE", "",
              f"`ee.Reducer.median` на списках известных значений (зерно {mp['seed']}, прогон {mp['date']}) против точной "
              "медианы numpy, относительная разность:", "",
              "| выборка | " + " | ".join(str(n) for n in MEDIAN_PROBE_N) + " |", "|---|" + "---|" * len(MEDIAN_PROBE_N)]
        for kind, lab in (("normal", "N(10, 3)"), ("abs_dev", "|N(0, 3)|")):
            rr = {r["n"]: r for r in mp["rows"] if r["kind"] == kind}
            L.append(f"| {lab} | " + " | ".join(f"{100 * rr[n]['rel_diff']:+.3f} %".replace(".", ",") for n in MEDIAN_PROBE_N) + " |")
        exact = [r["n"] for r in mp["rows"] if r["rel_diff"] == 0.0]
        approx = [r["n"] for r in mp["rows"] if r["rel_diff"] != 0.0]
        L += ["", f"Совпадение с точной медианой на выборках до {max(exact) if exact else '?'} значений; расхождение уже с "
                  f"{min(approx) if approx else '?'} значений. Кольцо годно от 623 (NO₂) и 938 (SO₂) ячеек, поэтому S и M слоя "
                  "всегда считаются приближённой медианой; это наиболее вероятная причина разброса сверки S (локальная точная "
                  "медиана против слоя): вход кольца в области взят из ассета слоя, z слоя восстанавливается из exc и mad "
                  "точно. Доказательством это не является: вход кольца внутри выгрузки слоя восстановить нельзя (развилка 4).", ""]
    L += ["## Развилки и оговорки", ""] + [f"{i}. {t}" for i, t in enumerate(doc["forks"], 1)] + [""]
    L += ["## Происхождение", "",
          "Config: " + "; ".join(f"{GAS_RU[g]} {json.dumps(c, ensure_ascii=False)}" for g, c in prov["config"].items())
          + f". Потоков numba {prov['threads']}, кэш выгрузок `{prov['cache_dir']}` (в git не входит, пересобирается "
            "`--stage fetch`).", "",
          "| файл или ассет | sha256 или свойства |", "|---|---|"]
    for k, v in prov["inputs"].items():
        L.append(f"| {k} | `{v}` |")
    L.append("")
    return L


FORKS = [
    "Выбор кольца для MAD: основное или расширенное берётся по числу ячеек основного кольца, как для M и S "
    "(`v3lib._pick_ring`); MAD расширенного кольца считается от M того же расширенного кольца. Так ближе всего к 3.5.0: "
    "у края области и у пропусков знаменатели сравниваются на одной выборке ячеек.",
    "M(y) внутри S: медиана кольца соседа y без порога обеспеченности (так считает `compute_z_local` при "
    "annulus_only=True); у MAD M(x) центра берётся при том же выборе кольца, что у слоя. Нижний предел применяется к MAD "
    "так же, как к S: после билинейного переноса на 2750 м, перед делением.",
    "Медиана: GEE (`ee.Reducer.median`) точна только на малых выборках, на больших считает по гистограмме (замер в "
    "разделе «Медиана GEE»), а в кольце от 623 ячеек; локальный расчёт точный (numpy). Поэтому отношение S/MAD берётся "
    "из локального расчёта (одна реализация "
    "для обеих величин), и основной z_MAD есть z слоя, умноженный на это отношение после предела. Проверочный вариант "
    "z_MAD = exc слоя / (1,4826 · max(MAD, предел)) несёт ещё и расхождение медианы GEE с точной (сверка S), он дан "
    "рядом в таблице пересечений порога.",
    "Вход кольца: в области значения ассета слоя (v, где сохранено, и observed), вне области (поддержка маски до 260 км) "
    "и в ячейках, где ассет v не хранит (кольцо не годно), композит на лету тем же выражением, что в "
    "`v3lib.exceedance`, плитками не больше 512 ячеек; узел 5500 м берёт ячейку фазы 00, как `_to_ring_scale` (сверено "
    "на лету в окне: совпадение 100 %). Путь на лету зависит от размера и положения плитки запроса (уровень пирамиды "
    "L3): плитка 839 ячеек совпадает с ассетом на 59 %, плитки 512 от начала рабочей сетки на 100 %, плитки 512 от "
    "начала сетки маски на 88 %; каким был вход кольца внутри выгрузки слоя, восстановить нельзя.",
    "Билинейный перенос: при части узлов без значения веса нормируются по узлам со значением (число таких ячеек с фоном "
    "в json, `s_renormalised_cells`); поведение GEE на краю маски в точности не повторяется, на ячейки полей это не "
    "влияет, если сверка в полях близка к 100 %.",
    "Сравнение z помесячное, по ячейкам; критерий каталога годовой по окнам и по полям, поэтому доля ячеек по другую "
    "сторону z_min не переводится в число полей каталога: каталог не пересобирался, это требовало бы пересчёта всех "
    "168 слоёв.",
]


# ---------------------------------------------------------------- главный ход


def pooled_summary(pool: list[dict], recs: list[dict], z_min: float) -> dict:
    cat = lambda k: np.concatenate([p[k] for p in pool]) if pool else np.array([])  # noqa: E731
    zs, zm, za, fid = cat("z_s"), cat("z_mad"), cat("z_mad_alt"), cat("field_id")
    nz = np.abs(zs) > 1e-6
    above_s = set(np.unique(fid[zs >= z_min]).tolist())
    above_m = set(np.unique(fid[zm >= z_min]).tolist())
    return {"all": {"ratio_raw": quantiles(cat("ratio_raw_all")), "ratio_eff": quantiles(cat("ratio_eff_all"))},
            "fields": {"ratio_raw": quantiles(cat("ratio_raw_fields")), "ratio_eff": quantiles(cat("ratio_eff_fields"))},
            "z": {"z_s": quantiles(zs), "z_mad": quantiles(zm), "diff": quantiles(zm - zs), "ratio": quantiles(zm[nz] / zs[nz]),
                  "crossing": crossing(zs, zm, z_min), "crossing_alt": crossing(zs, za, z_min)},
            "fields_above_s": len(above_s), "fields_lost_all": len(above_s - above_m),
            "fields_lost_all_ids": sorted(recs[i - 1]["id"] for i in above_s - above_m)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", default="all", choices=("fetch", "compute", "all"))
    ap.add_argument("--gases", default=",".join(GASES))
    ap.add_argument("--cache-dir", default=str(DEFAULT_CACHE))
    ap.add_argument("--out-dir", default=None, help="папка отчёта (по умолчанию папка каталога 3.5.0)")
    ap.add_argument("--threads", type=int, default=8, help="потоков numba (не грузить процессор целиком)")
    ap.add_argument("--dry", action="store_true", help="план и выходы без выгрузки и расчёта")
    args = ap.parse_args()
    t_start = time.time()
    gases = [g for g in args.gases.split(",") if g]
    cache = Path(args.cache_dir)
    out_dir = Path(args.out_dir) if args.out_dir else v3lib.catalog_dir(LAYERS)
    if v3lib.ALGORITHM_VERSION != LAYERS:
        raise SystemExit(f"читаются слои {v3lib.ALGORITHM_VERSION}, проверка написана для {LAYERS}")
    if args.dry:
        for g in gases:
            print(g, "месяцы:", ", ".join(f"{y}-{m:02d}" for y, m in SAMPLE[g]))
        print("кэш:", cache, "| отчёт:", out_dir / f"{OUT_NAME}.md", "и .json")
        return 0
    cache.mkdir(parents=True, exist_ok=True)
    if args.stage in ("fetch", "all"):
        import ee
        ee.Initialize(project=v3lib.PID)
        clean_meta = fetch_clean(cache)
        median_probe(cache)
        for g in gases:
            for y, m in SAMPLE[g]:
                fetch_month(g, y, m, cache, clean_meta)
    if args.stage == "fetch":
        print("выгрузка готова", flush=True)
        return 0
    import numba
    numba.set_num_threads(max(1, min(args.threads, numba.config.NUMBA_NUM_THREADS)))
    kernels = numba_kernels()
    doc = {"layers_version": LAYERS, "sample": {g: [list(x) for x in SAMPLE[g]] for g in gases},
           "sample_reason": "по одному месяцу на сезон в 2021-2023 гг.; у SO₂ только окно наблюдаемости март-октябрь "
                            "до шва 2024-11-16 (зимы нет, лето взято дважды); апрель 2021 и октябрь 2022 общие для газов.",
           "z_min": {}, "gases": {}, "forks": FORKS}
    inputs = {}
    for g in gases:
        src_path = v3lib.catalog_dir(LAYERS) / f"sources_{g}_2019-2025.geojson"
        src = json.loads(src_path.read_text(encoding="utf-8"))
        z_min = float(src["config"]["z_min"])
        doc["z_min"][g] = z_min
        inputs[src_path.name] = sha256_file(src_path)
        months, pool, recs = [], [], []
        for y, m in SAMPLE[g]:
            t0 = time.time()
            r = month_result(g, y, m, cache, src_path, z_min, kernels)
            months.append(r["result"])
            pool.append(r["pooled"])
            recs = r["fields"]
            inputs[f"{g}_{y}_{m:02d}_ring.npz"] = r["result"]["sha256_ring_input"]
            inputs[f"{g}_{y}_{m:02d}_asset.npz"] = r["result"]["sha256_asset_bands"]
            inputs[r["result"]["asset"]] = (f"params_hash {str(r['result']['asset_properties'].get('params_hash'))[:8]}, "
                                            f"run_id {r['result']['asset_properties'].get('run_id')}, build_date "
                                            f"{r['result']['asset_properties'].get('build_date')}")
            zf = r["result"]["z_fields"]
            sc = r["result"]["checks"]["s_local_vs_layer"]
            print(f"[{g}] {y}-{m:02d}: S/MAD медиана все {fmt(r['result']['all_cells']['ratio_raw']['q50'])}, поля "
                  f"{fmt(r['result']['field_cells']['ratio_raw']['q50'])}; S локально vs слой в 1e-2 {pct(sc['share_rel_lt_1e-2'])}; "
                  f"по другую сторону z_min {pct(zf['crossing']['share_other_side'])}; {time.time() - t0:.0f} с", flush=True)
        doc["gases"][g] = {"months": months, "pooled": pooled_summary(pool, recs, z_min),
                           "fields_catalog": len(recs)}
    clean_meta = json.loads((cache / "clean_mask_v35.meta.json").read_text(encoding="utf-8"))
    if sha256_file(cache / "clean_mask_v35.npz") != clean_meta["sha256"]:
        raise SystemExit("clean_mask_v35.npz: sha256 не совпал с записанным при выгрузке")
    inputs["clean_mask_v35.npz"] = clean_meta["sha256"]
    probe_path = cache / "gee_median_probe.json"
    doc["gee_median_probe"] = json.loads(probe_path.read_text(encoding="utf-8")) if probe_path.exists() else None
    inputs[v3lib.CLEAN_MASK_ASSETS[LAYERS]] = f"маска чистых ячеек 3.5.0, свойства {clean_meta['properties']}"
    doc["provenance"] = {"run_date": time.strftime("%Y-%m-%d"), "script": f"src/py/v3/{OUT_NAME}.py",
                         "script_version": SCRIPT_VERSION, "script_sha256": sha256_file(Path(__file__)),
                         "command": "python src/py/v3/" + OUT_NAME + ".py " + " ".join(sys.argv[1:]),
                         "threads": args.threads, "cache_dir": str(cache), "inputs": inputs,
                         "config": {g: {k: v3lib.GAS[g][k] for k in ("inner_km", "outer_km", "mad_floor")} | {
                             "ring_extend_km": v3lib.RING_EXTEND_KM, "ring_min_fraction": v3lib.RING_MIN_FRACTION,
                             "ring_scale_m": v3lib.RING_SCALE_M, "work_scale_m": v3lib.WORK_SCALE_M,
                             "mad_to_sigma": v3lib.MAD_TO_SIGMA_GAUSSIAN} for g in gases},
                         "seconds_total": round(time.time() - t_start, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_dir / f"{OUT_NAME}.json.tmp"
    tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    os.replace(tmp, out_dir / f"{OUT_NAME}.json")
    (out_dir / f"{OUT_NAME}.md").write_text("\n".join(report_lines(doc)) + "\n", encoding="utf-8")
    print(f"записано -> {out_dir / (OUT_NAME + '.md')} и .json; {doc['provenance']['seconds_total']} с", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
