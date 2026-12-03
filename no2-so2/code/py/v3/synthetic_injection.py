"""Синтетический устойчивый сигнал через штатный детектор каталога (DNA v3 §4.1).

Методика 2 (ревью Астры 2026-10-10, P0 1 и P1 3; решение архитектора 2026-10-11, docs/DNA_v3_interview.md).
Прежняя методика (до 2026-10-11) считала ячейки с z ≥ z_min в круге 5 км без связности и требовала ядро
не меньше 4 ячеек в каждом месяце окна; это не детектор каталога. Её функция `yearly_recovery` оставлена
только для сравнения в отчёте.

Модель сигнала прежняя: гауссово пятно σ = SIGMA_KM с пиком A (мкмоль/м²) добавляется к столбу каждого годного
пролёта (`v3lib.gated_collection`) во всех площадках сразу, затем штатные `composite_from_collection` и
`exceedance` (маска версии слоёв); значения приводятся к float32, как в ассетах слоёв (`export_monthly.month_image`).

«Восстановлено» означает обнаружение тем же детектором, что строит каталог:
1. месячные z в окне WINDOW × WINDOW ячеек 2750 м вокруг ячейки площадки (EPSG:6931, сетка растров каталога
   с началом в нуле проекции): один запрос sampleRectangle на месяц и амплитуду по всем окнам; ответы
   кэшируются с подписью, повторный запуск в GEE за окнами не ходит;
2. годовая устойчивость каждой ячейки окна: чистые эквиваленты `persistence_yearly.year_wmax` (скользящее окно
   K наблюдённых месяцев внутри года, максимум медиан окна; месяц ячейки входит при observed = 1 и годном z)
   и сводки годов `persistence_yearly.build_yearly_raster` (N-й по величине годовой максимум, N = MIN_YEARS);
   тождественность проверена на реальном фрагменте каталога (tests/sanity/test_synthetic_injection_v2.py);
3. штатная сегментация `segment.segment` с порогами `segment.THRESHOLDS_BY_LAYERS[version]` (8-связные
   компоненты ячеек wmax ≥ z_min не меньше min_cells), сверенная с разметкой `confidence_calibrate.label_fields`;
4. площадка восстановлена при амплитуде A, если есть поле, содержащее ячейку площадки или ячейку в NEAR_CELLS
   от неё (по 8-связности), и такого поля нет при A = 0.

Полнота: матрица «амплитуда × площадка × месяц» обязана быть полной. Месяц без годных пролётов в ячейке
площадки записывается как «не наблюдён» (observed = 0), месяц без пролётов вовсе как «нет пролётов», годный
месяц без кольца как «кольцо не годно»; это не ошибки. Ошибка запроса повторяется RETRIES раз, затем отказ
без итогового отчёта (код выхода 2).

Проверки шва в прогоне: окна при A = 0 сверяются со слоями версии (ассеты, отдельный путь computePixels по
точной сетке); params_hash кода сборки слоёв обязан совпасть с params_hash ассетов.

Использование:
    python src/py/v3/synthetic_injection.py --gas NO2 --years 2021-2022 --amplitudes 0,3,6,12,24
    python src/py/v3/synthetic_injection.py --gas SO2 --years 2021-2022 --amplitudes 0,80,160,320,640,1280
        [--version 3.5.0] [--workers 4] [--retries 3] [--cache-dir data/cache/synthetic_v2] [--dry] [--offline]
    python src/py/v3/synthetic_injection.py --fragment NO2:NO2-F075 --pers-tif PATH   # фикстура реального фрагмента
Выход: {report_dir(version)}/synthetic_v2_{gas}_{years}.md и .json; журнал прогона logs/runs.jsonl.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, Iterator

import ee
import numpy as np

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
import confidence_calibrate as cc  # noqa: E402
import segment as seg  # noqa: E402
from persistence_yearly import MIN_YEARS  # noqa: E402
from proto_persistence import BANDS, K, ZMINS  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
METHOD = "synthetic-v2"
METHOD_DATE = "2026-10-11"
SIGMA_KM = 4.0  # пятно сигнала: σ гауссианы, км
CELL_M = v3lib.WORK_SCALE_M
HALF = 10
WINDOW = 2 * HALF + 1  # 21 ячейка 2750 м = 57,75 км, ячейка площадки в центре
NEAR_CELLS = 1  # поле засчитывается, если касается ячейки площадки или её 8 соседей
FETCH_BANDS = ("z", "exc", "mad", "observed", "n")
SENTINEL = -9999.0
RETRIES = 3
RETRY_PAUSE_S = 30.0
SEAM_TOL = 1e-5  # |Δz| между путём на лету и ассетом слоёв, ниже которого ячейки считаются совпавшими (float32)
WORKERS = 4
SUMMER = (6, 7, 8)
STATUSES = ("observed", "unobserved", "ring_invalid", "no_orbits")
STATUS_RU = {"observed": "наблюдён", "unobserved": "не наблюдён", "ring_invalid": "кольцо не годно",
             "no_orbits": "нет пролётов"}
DEFAULT_CACHE = _REPO_ROOT / "data" / "cache" / "synthetic_v2"
FIXTURES = _REPO_ROOT / "tests" / "sanity" / "fixtures"
# прежний диагностический критерий (до 2026-10-11), только для сравнения
LEGACY_CORE_MIN_CELLS = 4
LEGACY_CORE_RADIUS_M = 5000
# чистые точки равнины по широтным полосам (проверяются маской при запуске; занятые пропускаются)
SITES = [("Кулунда", 79.0, 52.6), ("Бараба", 79.5, 55.3), ("Ишимская степь", 69.5, 55.8), ("Тобол", 64.5, 57.2),
         ("Васюганье", 77.0, 58.0), ("Юганский", 74.64, 59.74), ("Конда", 66.0, 60.0), ("Кеть", 84.5, 59.5),
         ("Сибирские Увалы", 78.5, 62.0), ("Верхне-Тазовский", 84.07, 62.82), ("Надым", 72.5, 65.5),
         ("Пур", 79.0, 66.0), ("Таз", 80.5, 68.0), ("Ямал восток", 72.0, 69.5), ("Гыдан", 78.0, 70.5)]


class IncompleteRun(RuntimeError):
    """Матрица «амплитуда × площадка × месяц» неполна или запрос не прошёл после повторов: итогового отчёта нет."""


# ---------------------------------------------------------------- сетка окон (без GEE)


def window_grid(lon: float, lat: float, half: int = HALF) -> dict:
    """Окно (2·half+1)² ячеек 2750 м EPSG:6931 вокруг ячейки, содержащей точку; сетка растров каталога
    (начало в нуле проекции: у pers_*.tif левый верхний угол кратен 2750 м). Ячейка точки: [half, half]."""
    from pyproj import Transformer
    x, y = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform(lon, lat)
    col, row_y = math.floor(x / CELL_M), math.floor(y / CELL_M)
    return {"col": col, "row_y": row_y, "half": half, "size": 2 * half + 1, "cell_m": CELL_M, "crs": v3lib.CRS,
            "x0": (col - half) * CELL_M, "y_top": (row_y + half + 1) * CELL_M}


def grid_transform(grid: dict):
    """Аффинное преобразование окна (rasterio), как у растров каталога."""
    from rasterio.transform import from_origin
    return from_origin(grid["x0"], grid["y_top"], grid["cell_m"], grid["cell_m"])


def grid_crs():
    from rasterio.crs import CRS
    return CRS.from_string(v3lib.CRS)


def compute_pixels_grid(grid: dict) -> dict:
    """Сетка окна для ee.data.computePixels (точное задание, без выбора пикселей по границе)."""
    return {"dimensions": {"width": grid["size"], "height": grid["size"]},
            "affineTransform": {"scaleX": grid["cell_m"], "shearX": 0, "translateX": grid["x0"],
                                "shearY": 0, "scaleY": -grid["cell_m"], "translateY": grid["y_top"]},
            "crsCode": grid["crs"]}


def window_rect(grid: dict) -> ee.Geometry:
    """Прямоугольник окна в метрах EPSG:6931, отступивший на 1 м внутрь от граней ячеек: sampleRectangle
    выбирает ровно size × size ячеек (сверено с computePixels пробой 2026-10-11 и швом A = 0 против слоёв)."""
    x0, y1 = grid["x0"], grid["y_top"]
    x1, y0 = x0 + grid["size"] * grid["cell_m"], y1 - grid["size"] * grid["cell_m"]
    return ee.Geometry.Rectangle([x0 + 1, y0 + 1, x1 - 1, y1 - 1], ee.Projection(grid["crs"]), False)


# ---------------------------------------------------------------- подмешивание (GEE)


def site_features(gas: str, version: str) -> list[dict]:
    """Площадки, где маска версии чиста и ячейка не занята: имя, lon, lat."""
    clean = v3lib.clean_mask(from_asset=True, version=version)
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([lon, lat]), {"name": n}) for n, lon, lat in SITES])
    got = clean.reduceRegions(fc, ee.Reducer.first(), v3lib.RING_SCALE_M, crs=v3lib.CRS).getInfo()["features"]
    out = []
    for f in got:
        p = f["properties"]
        if p.get("first") == 1:
            lon, lat = f["geometry"]["coordinates"]
            out.append({"name": p["name"], "lon": lon, "lat": lat})
        else:
            print(f"  площадка {p['name']} не чиста по маске {version}, пропущена", flush=True)
    return out


def blob_image(sites: list[dict], amplitude: float) -> ee.Image:
    """Сумма гауссовых пятен с пиком amplitude в точках площадок, в единицах столба (мкмоль/м²)."""
    if amplitude <= 0:
        return ee.Image.constant(0.0)
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([s["lon"], s["lat"]])) for s in sites])
    dist = pts.distance(searchRadius=6 * SIGMA_KM * 1000, maxError=100)  # метры до ближайшей площадки
    return dist.pow(2).divide(-2 * (SIGMA_KM * 1000) ** 2).exp().multiply(amplitude).unmask(0)


def injected_exceedance(gas: str, year: int, month: int, amplitude: float, sites: list[dict],
                        clean: ee.Image) -> ee.Image:
    """Штатный слой месяца с сигналом, подмешанным в каждый годный пролёт до месячной медианы."""
    blob = blob_image(sites, amplitude)
    coll = v3lib.gated_collection(gas, year, month).map(lambda im: im.addBands(im.select("v").add(blob), ["v"], True))
    comp = v3lib.composite_from_collection(gas, coll, year, month)
    return ee.Image(v3lib.exceedance(gas, comp, clean))


def fetch_image(ex: ee.Image, bands: tuple[str, ...] = FETCH_BANDS) -> ee.Image:
    """Полосы для выборки: значения float32 (как ассеты слоёв), маски отдельными полосами, маска снята."""
    sel = ex.select(list(bands))
    vals = sel.toFloat().unmask(SENTINEL, False)
    masks = sel.mask().toFloat().rename([f"{b}_m" for b in bands]).unmask(0, False)
    return vals.addBands(masks)


def parse_window(props: dict, bands: tuple[str, ...], size: int) -> dict[str, np.ndarray]:
    """Полосы окна из ответа GEE: float32, NaN там, где полоса замаскирована."""
    out = {}
    for b in bands:
        v = np.asarray(props[b], dtype=np.float64)
        m = np.asarray(props[f"{b}_m"], dtype=np.float64)
        if v.shape != (size, size) or m.shape != (size, size):
            raise RuntimeError(f"окно полосы {b}: форма {v.shape}, ожидалось {(size, size)}")
        out[b] = np.where(m > 0, v, np.nan).astype(np.float32)
    return out


def fetch_windows(img: ee.Image, grids: dict[str, dict], bands: tuple[str, ...] = FETCH_BANDS) -> dict:
    """Окна всех площадок одним запросом sampleRectangle; отказ, если ответ неполон."""
    feats = [img.sampleRectangle(region=window_rect(g), defaultValue=SENTINEL).set("site", name)
             for name, g in grids.items()]
    got = ee.FeatureCollection(feats).getInfo()["features"]
    out = {}
    for f in got:
        p = f["properties"]
        name = p["site"]
        out[name] = parse_window(p, bands, grids[name]["size"])
    if set(out) != set(grids):
        raise RuntimeError(f"ответ без окон {sorted(set(grids) - set(out))}")
    return out


def fetch_windows_exact(img: ee.Image, grids: dict[str, dict], bands: tuple[str, ...]) -> dict:
    """Те же окна по точной сетке computePixels (по запросу на окно): независимый путь для шва со слоями."""
    out = {}
    for name, g in grids.items():
        arr = ee.data.computePixels({"expression": img, "fileFormat": "NUMPY_NDARRAY", "grid": compute_pixels_grid(g)})
        props = {b: np.asarray(arr[b], dtype=np.float64) for b in arr.dtype.names}
        out[name] = parse_window(props, bands, g["size"])
    return out


def layer_image(gas: str, version: str, year: int, month: int) -> ee.Image:
    """Месячный слой версии из ассетов (тот, что читает каталог)."""
    coll = ee.ImageCollection(v3lib.monthly_collection(gas, version))
    return ee.Image(coll.filter(ee.Filter.eq("year", year)).filter(ee.Filter.eq("month", month)).first())


def orbit_counts(gas: str, months: list[tuple[int, int]]) -> dict[tuple[int, int], int]:
    """Число пролётов продукта в каждом месяце (до гейтинга): месяц без пролётов помечается явно, без запроса окон."""
    coll = v3lib.GAS[gas]["collection"]
    d = {f"{y}-{m:02d}": ee.ImageCollection(coll).filterDate(*v3lib.month_range(y, m)).size() for y, m in months}
    got = ee.Dictionary(d).getInfo()
    return {(y, m): int(got[f"{y}-{m:02d}"]) for y, m in months}


def layers_provenance(gas: str, version: str) -> dict:
    """Происхождение месячных слоёв версии: один params_hash, config_id и algorithm_version на коллекцию."""
    coll = ee.ImageCollection(v3lib.monthly_collection(gas, version))
    keys = ("params_hash", "algorithm_version", "config_id")
    got = ee.Dictionary({k: coll.aggregate_array(k).distinct() for k in keys}).set("count", coll.size()).getInfo()
    bad = {k: got[k] for k in keys if len(got[k]) != 1}
    if bad:
        raise SystemExit(f"слои {v3lib.monthly_collection(gas, version)} разнородны по происхождению: {bad}")
    return {"collection": v3lib.monthly_collection(gas, version), "images": got["count"], **{k: got[k][0] for k in keys}}


# ---------------------------------------------------------------- кэш окон


def _canon(doc) -> str:
    return json.dumps(doc, sort_keys=True, ensure_ascii=False)


class WindowCache:
    """Кэш ответов GEE: файл npz на ключ (амплитуда, год, месяц или служебный ключ) с подписью.

    Подпись включает всё, от чего зависят значения окон (газ, версия и params_hash слоёв, σ пятна, все площадки
    подмешивания, сетки окон, полосы, методика). Запись с другой подписью не читается (пересчёт с сообщением).
    """

    def __init__(self, root: Path, base: dict, site_order: list[str]):
        self.root = Path(root)
        self.base = base
        self.sites = list(site_order)

    @staticmethod
    def key_name(key: tuple) -> str:
        if key[0] == "layers":
            return f"layers_{key[1]}-{key[2]:02d}"
        if key[0] == "clean":
            return "clean"
        a, y, m = key
        return f"A{a:g}_{y}-{m:02d}"

    def path(self, key: tuple) -> Path:
        return self.root / f"{self.key_name(key)}.npz"

    def signature(self, key: tuple) -> dict:
        return {**self.base, "key": self.key_name(key), "sites": self.sites}

    def load(self, key: tuple) -> dict | None:
        p = self.path(key)
        if not p.exists():
            return None
        with np.load(p, allow_pickle=False) as d:
            sig = json.loads(str(d["signature"]))
            if sig != self.signature(key):
                print(f"  кэш {p.name}: подпись не совпала, пересчёт", flush=True)
                return None
            if bool(d["no_orbits"]):
                return {"no_orbits": True}
            bands = [b for b in d.files if b not in ("signature", "no_orbits")]
            return {"windows": {s: {b: d[b][i] for b in bands} for i, s in enumerate(self.sites)}}

    def save(self, key: tuple, data: dict) -> None:
        self.root.mkdir(parents=True, exist_ok=True)
        arrays = {}
        if not data.get("no_orbits"):
            wins = data["windows"]
            for b in sorted(next(iter(wins.values()))):
                arrays[b] = np.stack([wins[s][b] for s in self.sites]).astype(np.float32)
        tmp = self.path(key).with_suffix(".tmp.npz")
        np.savez_compressed(tmp, signature=np.array(_canon(self.signature(key))),
                            no_orbits=np.array(bool(data.get("no_orbits"))), **arrays)
        tmp.replace(self.path(key))

    def content_sha256(self, keys: list[tuple]) -> str:
        """Подпись содержимого кэша по ключам прогона: подпись записи и байты массивов в порядке площадок
        (не зависит от сжатия npz)."""
        h = hashlib.sha256()
        for key in sorted(keys, key=lambda k: self.key_name(k)):
            got = self.load(key)
            if got is None:
                raise IncompleteRun(f"в кэше нет записи {self.key_name(key)}")
            h.update(_canon(self.signature(key)).encode("utf-8"))
            if got.get("no_orbits"):
                h.update(b"no_orbits")
                continue
            for s in self.sites:
                for b in sorted(got["windows"][s]):
                    h.update(f"{s}/{b}".encode("utf-8"))
                    h.update(np.ascontiguousarray(got["windows"][s][b], dtype=np.float32).tobytes())
        return h.hexdigest()


def fetch_all(keys: list[tuple], fetch_fn: Callable[[tuple], dict], cache: WindowCache, sites: list[str],
              workers: int = WORKERS, retries: int = RETRIES, pause_s: float = RETRY_PAUSE_S,
              offline: bool = False, log: Callable[[str], None] | None = None) -> dict[tuple, dict]:
    """Ответы по всем ключам: из кэша или запросом с повторами. Ошибка после retries попыток не пропускается:
    после обхода всех ключей поднимается IncompleteRun со списком отказов (кэш удачных ключей сохранён)."""
    log = log or (lambda msg: print(msg, flush=True))  # журнал фонового прогона пишется в файл без задержки
    results: dict[tuple, dict] = {}
    todo = []
    for key in keys:
        got = cache.load(key)
        if got is None:
            todo.append(key)
        else:
            results[key] = got
    if todo and offline:
        raise IncompleteRun(f"--offline: в кэше нет {len(todo)} записей, например {[cache.key_name(k) for k in todo[:5]]}")
    log(f"  записей в кэше {len(results)}, к запросу {len(todo)}")

    def task(key: tuple) -> tuple[tuple, dict | None, str | None, float]:
        last, t0 = None, time.time()
        for attempt in range(1, retries + 1):
            try:
                data = fetch_fn(key)
                if not data.get("no_orbits"):
                    missing = set(sites) - set(data["windows"])
                    if missing:
                        raise RuntimeError(f"нет окон {sorted(missing)}")
                cache.save(key, data)
                return key, data, None, time.time() - t0
            except Exception as e:  # noqa: BLE001  повтор, затем явный отказ ключа
                last = f"{type(e).__name__}: {str(e)[:300]}"
                log(f"  {cache.key_name(key)}: попытка {attempt}/{retries} не прошла: {last}")
                if attempt < retries:
                    time.sleep(pause_s * attempt)
        return key, None, last, time.time() - t0

    failures = {}
    if todo:
        with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
            futs = [pool.submit(task, k) for k in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                key, data, err, dt = fut.result()
                if err is None:
                    results[key] = data
                    log(f"  {cache.key_name(key)}: готово за {dt:.0f} с ({i}/{len(todo)})")
                else:
                    failures[cache.key_name(key)] = err
    if failures:
        raise IncompleteRun(f"запросы не прошли после {retries} попыток: {failures}")
    return results


# ---------------------------------------------------------------- устойчивость и сегментация (без GEE)


def year_wmax_local(z_year: np.ndarray, k: int = K) -> np.ndarray | None:
    """Чистый эквивалент persistence_yearly.year_wmax для окна.

    z_year: [месяцы года по времени, строки, столбцы], NaN там, где месяц ячейки выпал (в каталоге
    z.updateMask(observed): не наблюдён или кольцо не годно). Наблюдённые месяцы ячейки идут подряд без
    пропусков (как toArray по коллекции), окно = k соседних из них, значение окна = медиана, годовое = максимум
    по окнам; ячейка без k наблюдённых месяцев NaN. Год с числом слоёв меньше k пропускается (None)."""
    if z_year.shape[0] < k:
        return None
    h, w = z_year.shape[1:]
    out = np.full((h, w), np.nan, dtype=np.float32)
    for r in range(h):
        for c in range(w):
            vals = z_year[:, r, c]
            vals = vals[~np.isnan(vals)]
            if len(vals) < k:
                continue
            out[r, c] = max(np.median(vals[i:i + k]) for i in range(len(vals) - k + 1))
    return out


def combine_years_local(per_year: list[np.ndarray], min_years: int = MIN_YEARS) -> dict[str, np.ndarray]:
    """Чистый эквивалент numpy-сводки persistence_yearly.build_yearly_raster: wmax = N-й по величине годовой
    максимум (N = min_years), NaN при числе лет с покрытием меньше N; n_obs = число таких лет;
    n_active_z = число лет с годовым максимумом ≥ z для z из ZMINS."""
    if len(per_year) < min_years:
        raise ValueError(f"лет с покрытием {len(per_year)} < {min_years}")
    arr = np.stack([a.astype("float32") for a in per_year])
    n_obs = np.sum(~np.isnan(arr), axis=0).astype("float32")
    srt = np.sort(arr, axis=0)
    idx = np.clip(n_obs.astype(int) - min_years, 0, arr.shape[0] - 1)
    wmax = np.take_along_axis(srt, idx[None, ...], axis=0)[0]
    wmax[n_obs < min_years] = np.nan
    with np.errstate(invalid="ignore"):
        acts = {f"n_active_{int(zm)}": np.sum(arr >= zm, axis=0).astype("float32") for zm in ZMINS}
    return {"wmax": wmax, "n_obs": n_obs, **acts}


def persistence_window(z_by_month: dict[tuple[int, int], np.ndarray], years: list[int], k: int = K,
                       min_years: int = MIN_YEARS) -> dict:
    """Растр годовой устойчивости окна (полосы proto_persistence.BANDS без clean) и годовые максимумы."""
    per_year, year_maps = [], {}
    for y in years:
        months = sorted(m for (yy, m) in z_by_month if yy == y)
        wy = year_wmax_local(np.stack([z_by_month[(y, m)] for m in months]), k) if months else None
        if wy is not None:
            per_year.append(wy)
            year_maps[y] = wy
    bands = combine_years_local(per_year, min_years)
    allm = np.stack([z_by_month[ym] for ym in sorted(z_by_month)])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # ячейка без наблюдений: медиана NaN
        bands["z_med"] = np.nanmedian(allm, axis=0).astype("float32")
    return {"bands": bands, "year_wmax": year_maps}


@contextmanager
def thresholds_of(version: str, gas: str) -> Iterator[dict]:
    """Пороги версии слоёв в segment.THRESHOLDS на время сегментации (как null_control_position)."""
    seg.assert_thresholds_for(version)
    saved = seg.THRESHOLDS.get(gas)
    seg.THRESHOLDS[gas] = dict(seg.THRESHOLDS_BY_LAYERS[version][gas])
    try:
        yield seg.THRESHOLDS[gas]
    finally:
        if saved is None:
            seg.THRESHOLDS.pop(gas, None)
        else:
            seg.THRESHOLDS[gas] = saved


def detect_at_site(bands: dict[str, np.ndarray], grid: dict, gas: str, version: str,
                   near: int = NEAR_CELLS) -> dict:
    """Поля окна штатной сегментацией и поле у площадки.

    segment.segment даёт записи полей; разметка confidence_calibrate.label_fields (та же, что у segment до
    водораздела) сверяется с ними по центроиду и числу ячеек (check_against_segment, отказ при расхождении)
    и даёт метки ячеек. Поле у площадки: метка в квадрате (2·near+1)² вокруг ячейки площадки; если таких
    несколько, берётся содержащее ячейку площадки, иначе наибольшее."""
    tr, crs = grid_transform(grid), grid_crs()
    full = {b: bands[b] for b in BANDS if b in bands}
    for b in BANDS:
        if b not in full:
            raise ValueError(f"нет полосы {b}")
    with thresholds_of(version, gas) as thr:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # пустые средние у ячеек без охвата
            res = seg.segment(full, tr, crs, gas)
        labels, n = cc.label_fields(full["wmax"], thr["z_min"], thr["min_cells"], full["z_med"], thr["zmed_min"])
    recs = cc.extract_fields(full["wmax"], labels, tr, crs, lambda lon, lat: "inside_region", "positive")
    cc.check_against_segment(recs, res["fields"], f"{gas} окно {grid['col']},{grid['row_y']}")
    h = grid["half"]
    nb = labels[h - near:h + near + 1, h - near:h + near + 1]
    near_labels = sorted({int(v) for v in nb.ravel() if v > 0})
    wc = full["wmax"][h, h]
    out = {"field": bool(near_labels), "n_fields_window": int(n), "n_fields_near": len(near_labels),
           "wmax_centre": None if np.isnan(wc) else round(float(wc), 3),
           "field_cells": 0, "field_wmax_max": None, "field_touches_edge": False, "field_contains_site": False,
           "field_core_above_confidence_z": None, "field_peak_offset_cells": None}
    if near_labels:
        lab = int(labels[h, h]) if labels[h, h] > 0 else max(near_labels, key=lambda l: int((labels == l).sum()))
        sel = labels == lab
        rows, cols = np.nonzero(sel)
        rec = next(r for r in recs if r.label == lab)
        theirs = {cc.field_key(f["lon"], f["lat"], f["cells"]): f for f in res["fields"]}[cc.field_key(rec.lon, rec.lat, rec.cells)]
        i = int(np.nanargmax(np.where(sel, full["wmax"], -np.inf)))
        pr, pc = divmod(i, sel.shape[1])
        out.update({"field_cells": int(sel.sum()), "field_wmax_max": round(float(np.nanmax(full["wmax"][sel])), 3),
                    "field_touches_edge": bool(rows.min() == 0 or cols.min() == 0 or rows.max() == sel.shape[0] - 1
                                               or cols.max() == sel.shape[1] - 1),
                    "field_contains_site": bool(labels[h, h] == lab),
                    "field_core_above_confidence_z": theirs.get("core_above_confidence_z"),
                    "field_peak_offset_cells": [int(pr - h), int(pc - h)]})
    return out


def entry_status(win: dict[str, np.ndarray] | None, half: int = HALF) -> str:
    """Статус месяца в ячейке площадки: нет пролётов, не наблюдён, кольцо не годно, наблюдён."""
    if win is None:
        return "no_orbits"
    obs = win["observed"][half, half]
    if np.isnan(obs) or obs < 0.5:
        return "unobserved"
    if np.isnan(win["z"][half, half]):
        return "ring_invalid"
    return "observed"


def effective_z(win: dict[str, np.ndarray] | None, size: int = WINDOW) -> np.ndarray:
    """z месяца, как его видит годовая устойчивость: z.updateMask(observed); месяц без пролётов весь NaN."""
    if win is None:
        return np.full((size, size), np.nan, dtype=np.float32)
    with np.errstate(invalid="ignore"):
        return np.where(win["observed"] >= 0.5, win["z"], np.nan).astype(np.float32)


def build_matrix(results: dict[tuple, dict], amplitudes: list[float], sites: list[str],
                 months: list[tuple[int, int]]) -> dict[tuple, str]:
    """Статусы «амплитуда × площадка × месяц» по ответам; ключа без ответа в матрице нет."""
    out = {}
    for a in amplitudes:
        for (y, m) in months:
            got = results.get((a, y, m))
            if got is None:
                continue
            for s in sites:
                if got.get("no_orbits"):
                    out[(a, s, (y, m))] = "no_orbits"
                elif s in got["windows"]:
                    out[(a, s, (y, m))] = entry_status(got["windows"][s])
    return out


def check_matrix(matrix: dict[tuple, str], amplitudes: list[float], sites: list[str],
                 months: list[tuple[int, int]]) -> None:
    """Отказ, если хоть один элемент матрицы без допустимого статуса (ошибка расчёта или пропуск)."""
    missing = [(a, s, f"{y}-{m:02d}") for a in amplitudes for s in sites for (y, m) in months
               if matrix.get((a, s, (y, m))) not in STATUSES]
    if missing:
        raise IncompleteRun(f"матрица неполна: {len(missing)} элементов без статуса, например {missing[:5]}")


def legacy_disc(grid: dict, lon: float, lat: float, radius_m: float = LEGACY_CORE_RADIUS_M) -> np.ndarray:
    """Ячейки окна, чей центр в радиусе radius_m (геодезически) от точки: круг прежнего критерия."""
    from pyproj import Geod, Transformer
    to_ll = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True)
    rr, cc_ = np.mgrid[0:grid["size"], 0:grid["size"]]
    xs = grid["x0"] + (cc_ + 0.5) * grid["cell_m"]
    ys = grid["y_top"] - (rr + 0.5) * grid["cell_m"]
    lons, lats = to_ll.transform(xs.ravel(), ys.ravel())
    _, _, d = Geod(ellps="WGS84").inv(np.full(lons.shape, lon), np.full(lats.shape, lat), lons, lats)
    return (d <= radius_m).reshape(rr.shape)


def yearly_recovery(series: dict, years: list[int], z_min: float) -> dict:
    """Прежний диагностический критерий (до 2026-10-11), только для сравнения: окно K наблюдённых месяцев
    внутри года с медианой z центра ≥ z_min и ядром не меньше LEGACY_CORE_MIN_CELLS ячеек в каждом месяце
    окна (ячейки в круге без связности); восстановлено при не менее MIN_YEARS таких годах."""
    good_years = []
    for y in years:
        obs = [(m, r) for (yy, m), r in sorted(series.items()) if yy == y and r.get("z") is not None]
        hit = False
        for i in range(len(obs) - K + 1):
            win = [r for _, r in obs[i:i + K]]
            zs = sorted(r["z"] for r in win)
            if zs[K // 2] >= z_min and all((r.get("core_cells") or 0) >= LEGACY_CORE_MIN_CELLS for r in win):
                hit = True
                break
        if hit:
            good_years.append(y)
    return {"years_active": good_years, "recovered": len(good_years) >= MIN_YEARS,
            "months_observed": sum(1 for r in series.values() if r.get("z") is not None)}


def legacy_series(z_by_month: dict[tuple[int, int], np.ndarray], disc: np.ndarray, z_min: float,
                  half: int = HALF) -> dict:
    """Ряд прежнего критерия по окнам: z ячейки площадки и число ячеек круга с z ≥ z_min."""
    out = {}
    for ym, z in z_by_month.items():
        zc = z[half, half]
        with np.errstate(invalid="ignore"):
            core = int(np.sum((z >= z_min) & disc))
        out[ym] = {"z": None if np.isnan(zc) else float(zc), "core_cells": core}
    return out


# ---------------------------------------------------------------- разбор прогона (без GEE)


def analyse(results: dict[tuple, dict], clean_windows: dict[str, np.ndarray], sites: list[dict],
            grids: dict[str, dict], amplitudes: list[float], months: list[tuple[int, int]], years: list[int],
            gas: str, version: str) -> dict:
    """Обнаружение у каждой площадки при каждой амплитуде, восстановление против A = 0, прежний критерий."""
    names = [s["name"] for s in sites]
    matrix = build_matrix(results, amplitudes, names, months)
    check_matrix(matrix, amplitudes, names, months)
    if 0.0 not in amplitudes:
        raise ValueError("нужна контрольная амплитуда 0")
    thr = seg.THRESHOLDS_BY_LAYERS[version][gas]
    by_site: dict[str, dict] = {}
    for s in sites:
        name, grid = s["name"], grids[s["name"]]
        disc = legacy_disc(grid, s["lon"], s["lat"])
        by_amp = {}
        for a in amplitudes:
            wins = {ym: (None if results[(a, *ym)].get("no_orbits") else results[(a, *ym)]["windows"][name])
                    for ym in months}
            z_by_month = {ym: effective_z(w) for ym, w in wins.items()}
            pw = persistence_window(z_by_month, years)
            bands = {**pw["bands"], "clean": clean_windows[name].astype("float32")}
            det = detect_at_site(bands, grid, gas, version)
            h = grid["half"]
            det["year_wmax_centre"] = {str(y): (None if np.isnan(v[h, h]) else round(float(v[h, h]), 3))
                                       for y, v in pw["year_wmax"].items()}
            det["status_counts"] = {st: sum(1 for ym in months if matrix[(a, name, ym)] == st) for st in STATUSES}
            det["legacy"] = yearly_recovery(legacy_series(z_by_month, disc, thr["z_min"]), years, thr["z_min"])
            obs_c = [ym for ym in months if matrix[(a, name, ym)] == "observed"]
            det["z_centre_median_observed"] = (round(float(np.median([wins[ym]["z"][h, h] for ym in obs_c])), 3)
                                               if obs_c else None)
            by_amp[a] = det
        control = by_amp[0.0]["field"]
        for a in amplitudes:
            by_amp[a]["recovered"] = bool(a > 0 and by_amp[a]["field"] and not control)
        rec_amps = [a for a in amplitudes if by_amp[a]["recovered"]]
        by_site[name] = {"lon": s["lon"], "lat": s["lat"], "grid": {k: grid[k] for k in ("col", "row_y", "half")},
                         "control_field": control, "min_amplitude_recovered": min(rec_amps) if rec_amps else None,
                         "monotonic": all(by_amp[a]["recovered"] for a in amplitudes if rec_amps and a >= min(rec_amps)),
                         "by_amplitude": {f"{a:g}": by_amp[a] for a in amplitudes}}
    summary = []
    for a in amplitudes:
        n_field = sum(1 for n in names if by_site[n]["by_amplitude"][f"{a:g}"]["field"])
        n_rec = sum(1 for n in names if by_site[n]["by_amplitude"][f"{a:g}"]["recovered"])
        n_leg = sum(1 for n in names if by_site[n]["by_amplitude"][f"{a:g}"]["legacy"]["recovered"])
        summary.append({"amplitude": a, "sites": len(names), "field_near_site": n_field, "recovered": n_rec,
                        "share": round(n_rec / max(1, len(names)), 3), "legacy_recovered_on_v2_windows": n_leg})
    full = [s["amplitude"] for s in summary if s["amplitude"] > 0 and s["recovered"] == len(names)]
    full_from = None
    for a in sorted(x for x in amplitudes if x > 0):
        if all(next(s for s in summary if s["amplitude"] == b)["recovered"] == len(names) for b in amplitudes if b >= a):
            full_from = a
            break
    counts = {st: sum(1 for v in matrix.values() if v == st) for st in STATUSES}
    return {"summary": summary, "by_site": by_site, "full_recovery_from": full_from,
            "full_recovery_amplitudes": full, "matrix": {"elements": len(matrix), "status_counts": counts,
            "expected": len(amplitudes) * len(names) * len(months), "complete": True}}


def layers_seam(results: dict[tuple, dict], layers: dict[tuple, dict], sites: list[str],
                months: list[tuple[int, int]]) -> dict:
    """Шов: окна пути подмешивания при A = 0 против слоёв версии (ассеты, computePixels по точной сетке), всего
    и по площадкам: ячейки-месяцы с z в обоих, расхождения маски, ячейки с |Δz| > SEAM_TOL, медиана и максимум |Δz|.

    Расхождение не означает ошибку выборки: все пути на лету (computePixels, sampleRectangle по одному и по 11 окнам)
    совпадают между собой побитно (проба 2026-10-11), а ассеты слоёв посчитаны экспортом; у части окон композит
    экспорта отличается (v и число пролётов n в ячейке), как в находке 2026-10-08 о пути через ассеты композита."""
    cells = mask_diff = n_diff = 0
    max_dz = 0.0
    worst = None
    per_site = {}
    for s in sites:
        c = md = nd = 0
        dz_all: list[np.ndarray] = []
        for (y, m) in months:
            a0 = results[(0.0, y, m)]
            if a0.get("no_orbits"):
                continue
            za, zl = a0["windows"][s]["z"], layers[("layers", y, m)]["windows"][s]["z"]
            ma, ml = ~np.isnan(za), ~np.isnan(zl)
            md += int(np.sum(ma != ml))
            both = ma & ml
            c += int(both.sum())
            if both.any():
                d = np.abs(za[both].astype(np.float64) - zl[both].astype(np.float64))
                nd += int(np.sum(d > SEAM_TOL))
                dz_all.append(d[d > SEAM_TOL])
                if float(d.max()) > max_dz:
                    max_dz, worst = float(d.max()), f"{s} {y}-{m:02d}"
        dd = np.concatenate(dz_all) if dz_all else np.array([])
        per_site[s] = {"cells_compared": c, "mask_mismatch_cells": md, "differing_cells": nd,
                       "identical_share": round(1 - nd / c, 4) if c else None,
                       "median_abs_dz_differing": round(float(np.median(dd)), 3) if dd.size else 0.0,
                       "max_abs_dz": round(float(dd.max()), 3) if dd.size else 0.0}
        cells += c; mask_diff += md; n_diff += nd
    return {"cells_compared": cells, "mask_mismatch_cells": mask_diff, "differing_cells": n_diff,
            "max_abs_dz": max_dz, "worst": worst, "tolerance": SEAM_TOL,
            "identical": mask_diff == 0 and n_diff == 0, "by_site": per_site,
            "sites_differing": [s for s in sites if per_site[s]["differing_cells"] or per_site[s]["mask_mismatch_cells"]]}


def layer_noise_detection(results: dict[tuple, dict], layers: dict[tuple, dict], clean_windows: dict[str, np.ndarray],
                          sites: list[dict], grids: dict[str, dict], amplitudes: list[float],
                          months: list[tuple[int, int]], years: list[int], gas: str, version: str) -> dict:
    """Устойчивость вывода к шву со слоями: тот же детектор на шуме ассетов слоёв.

    Контроль: z самих слоёв (A = 0 по ассетам, каталог видит именно их). Амплитуда A (приближение): z слоёв плюс
    приращение z пути на лету z_A − z_0 в той же ячейке и месяце; ячейка-месяц входит, если годна во всех трёх.
    Приближение пренебрегает изменением кольца от пятна (пятно лежит во внутреннем радиусе кольца)."""
    out: dict[str, dict] = {}
    for s in sites:
        name, grid = s["name"], grids[s["name"]]
        lay = {ym: effective_z(layers[("layers", *ym)]["windows"][name]) for ym in months}
        z0 = {ym: effective_z(None if results[(0.0, *ym)].get("no_orbits") else results[(0.0, *ym)]["windows"][name])
              for ym in months}
        by_amp = {}
        for a in amplitudes:
            za = {ym: effective_z(None if results[(a, *ym)].get("no_orbits") else results[(a, *ym)]["windows"][name])
                  for ym in months}
            z_by = {ym: (lay[ym] if a == 0 else (lay[ym] + (za[ym] - z0[ym])).astype(np.float32)) for ym in months}
            pw = persistence_window(z_by, years)
            det = detect_at_site({**pw["bands"], "clean": clean_windows[name].astype("float32")}, grid, gas, version)
            by_amp[a] = {"field": det["field"], "field_cells": det["field_cells"], "wmax_centre": det["wmax_centre"]}
        control = by_amp[0.0]["field"]
        for a in amplitudes:
            by_amp[a]["recovered"] = bool(a > 0 and by_amp[a]["field"] and not control)
        out[name] = {"control_field": control, "by_amplitude": {f"{a:g}": v for a, v in by_amp.items()}}
    summary = {f"{a:g}": sum(1 for n in out if out[n]["by_amplitude"][f"{a:g}"]["recovered"]) for a in amplitudes}
    return {"summary_recovered": summary, "by_site": out,
            "rule": "control: layer assets z; amplitude A: layer z + (z_A - z_0) of the on-the-fly path, same cell and month"}


def ring_spread(layers: dict[tuple, dict], results: dict[tuple, dict], sites: list[str], amplitudes: list[float],
                months: list[tuple[int, int]], gas: str, half: int = HALF) -> dict:
    """Разброс кольца S в ячейке площадки по слоям версии: σ = max(mad, пол) · MAD_TO_SIGMA_GAUSSIAN,
    медиана по летним месяцам SUMMER с годным кольцом; передача сигнала (exc_A − exc_0) / A в ячейке площадки
    (медиана по наблюдённым месяцам) и амплитуда, при которой z центра достигает z_min в типичный летний месяц."""
    floor = v3lib.GAS[gas]["mad_floor"]
    out = {}
    for s in sites:
        mads = [float(layers[("layers", y, m)]["windows"][s]["mad"][half, half]) for (y, m) in months
                if m in SUMMER and not np.isnan(layers[("layers", y, m)]["windows"][s]["mad"][half, half])]
        sig = [max(v, floor) * v3lib.MAD_TO_SIGMA_GAUSSIAN for v in mads]
        transfer = {}
        for a in amplitudes:
            if a <= 0:
                continue
            vals = []
            for (y, m) in months:
                r0, ra = results[(0.0, y, m)], results[(a, y, m)]
                if r0.get("no_orbits") or ra.get("no_orbits"):
                    continue
                e0, ea = r0["windows"][s]["exc"][half, half], ra["windows"][s]["exc"][half, half]
                if not (np.isnan(e0) or np.isnan(ea)):
                    vals.append((float(ea) - float(e0)) / a)
            transfer[f"{a:g}"] = round(float(np.median(vals)), 4) if vals else None
        out[s] = {"summer_months": len(sig), "mad_summer_median": round(float(np.median(mads)), 3) if mads else None,
                  "S_summer_median": round(float(np.median(sig)), 3) if sig else None, "transfer": transfer}
    return out


# ---------------------------------------------------------------- отчёт


def config_doc(gas: str, version: str, years: list[int], amplitudes: list[float], sites: list[dict],
               grids: dict[str, dict], prov: dict, code_hash: str) -> dict:
    """Полный config опыта: всё, от чего зависит результат."""
    thr = seg.THRESHOLDS_BY_LAYERS[version][gas]
    return {"method": METHOD, "method_date": METHOD_DATE, "gas": gas, "years": years,
            "months": [f"{y}-{m:02d}" for y, m in v3lib.period_months(years)],
            "layers": {"version": version, "collection": prov["collection"], "params_hash": prov["params_hash"],
                       "config_id": prov["config_id"], "algorithm_version": prov["algorithm_version"],
                       "images": prov["images"], "code_params_hash": code_hash},
            "clean_mask": v3lib.CLEAN_MASK_ASSETS[version],
            "signal": {"model": "gaussian", "sigma_km": SIGMA_KM, "amplitudes_umol_m2": amplitudes,
                       "injection": "each gated overpass before the monthly median (v3lib.gated_collection)",
                       "dtype": "float32 as monthly layer assets"},
            "persistence": {"K": K, "min_years": MIN_YEARS, "mode": "yearly", "zmins_counts": list(ZMINS)},
            "segmentation": {"thresholds_layers": version, **thr, "connectivity": 8,
                             "min_dist_km": seg.MIN_DIST_KM, "h_depth": seg.H_DEPTH,
                             "confidence": seg.CONFIDENCE_BY_LAYERS.get(version, {}).get(gas)},
            "recovery": {"near_cells": NEAR_CELLS, "control_amplitude": 0.0,
                         "rule": "field (segment.segment) containing the site cell or within near_cells of it at A, absent at A=0"},
            "grid": {"crs": v3lib.CRS, "cell_m": CELL_M, "window_cells": WINDOW, "origin": "projection zero",
                     "fetch": "sampleRectangle, 1 m inset", "bands": list(FETCH_BANDS)},
            "sites": [{"name": s["name"], "lon": s["lon"], "lat": s["lat"],
                       "col": grids[s["name"]]["col"], "row_y": grids[s["name"]]["row_y"]} for s in sites],
            "sites_checked": [{"name": n, "lon": lo, "lat": la} for n, lo, la in SITES],
            "summer_months": list(SUMMER), "retries": RETRIES}


def config_sha256(cfg: dict) -> str:
    return hashlib.sha256(_canon(cfg).encode("utf-8")).hexdigest()


def legacy_reported(gas: str, years: str, version: str) -> dict | None:
    """Числа прежнего прогона из его JSON (файл не меняется), с sha256 файла."""
    p = v3lib.report_dir(version) / f"synthetic_{gas}_{years}.json"
    if not p.exists():
        return None
    doc = json.loads(p.read_text(encoding="utf-8"))
    return {"file": p.name, "sha256": v3lib.file_sha256(p), "run_date": doc.get("run_date"),
            "recovered": {f"{s['amplitude']:g}": s["recovered"] for s in doc.get("summary", [])}}


def fmt(v, nd: int = 2) -> str:
    if v is None:
        return "нет"
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return f"{float(v):.{nd}f}".replace(".", ",")
    return str(v)


def write_report(out_dir: Path, gas: str, years_tag: str, doc: dict) -> tuple[Path, Path]:
    """Отчёт md и json; вызывается только при полной матрице."""
    an, cfg, prov = doc["analysis"], doc["config"], doc["provenance"]
    amps = cfg["signal"]["amplitudes_umol_m2"]
    names = [s["name"] for s in cfg["sites"]]
    thr = cfg["segmentation"]
    L = [f"# Синтетический устойчивый сигнал через штатный детектор: {gas} {years_tag}, слои {cfg['layers']['version']}", "",
         f"Методика {METHOD} ({METHOD_DATE}; ревью Астры 2026-10-10, P0 1 и P1 3). Пятно σ = {fmt(SIGMA_KM, 0)} км с пиком A "
         "(мкмоль/м²) подмешано в каждый годный пролёт всех площадок; штатные медиана, кольцо, z (float32, как ассеты слоёв). "
         f"Окна {WINDOW} × {WINDOW} ячеек 2750 м EPSG:6931 вокруг ячейки площадки; годовая устойчивость по каждой ячейке "
         f"(окно K = {cfg['persistence']['K']} наблюдённых месяцев внутри года, не менее {cfg['persistence']['min_years']} лет, "
         f"растр wmax), затем `segment.segment` с порогами {thr['thresholds_layers']}: z_min {fmt(thr['z_min'], 1)}, "
         f"не меньше {thr['min_cells']} ячеек, 8-связность. Восстановлено = поле, содержащее ячейку площадки или соседнюю "
         "(в 1 ячейке), есть при A и нет при A = 0. Это обнаружимость выбранной модели сигнала, не полнота каталога (DNA v3 §4.1).", "",
         f"run_id `{prov['run_id']}`, config sha256 `{prov['config_sha256'][:16]}…`, слои params_hash `{cfg['layers']['params_hash'][:16]}…` "
         f"({cfg['layers']['config_id']}, {cfg['layers']['algorithm_version']}), кэш окон sha256 `{doc['cache']['sha256'][:16]}…` "
         f"({doc['cache']['entries']} записей), дата {prov['run_date']}.", "",
         "## Восстановление по амплитудам", "",
         "| A, мкмоль/м² | площадок | поле у площадки | восстановлено | доля | прежний критерий на тех же окнах |",
         "|---|---|---|---|---|---|"]
    for s in an["summary"]:
        L.append(f"| {s['amplitude']:g} | {s['sites']} | {s['field_near_site']} | {s['recovered']} | "
                 f"{fmt(s['share'])} | {s['legacy_recovered_on_v2_windows']} |")
    ff = an["full_recovery_from"]
    L += ["", f"Полное восстановление (все {len(names)} площадок при этой и всех больших амплитудах): "
          + (f"с A = {ff:g} мкмоль/м²." if ff is not None else "не достигнуто в сетке амплитуд."), ""]
    leg = doc.get("legacy_reported")
    if leg:
        L += [f"Прежний прогон ({leg['file']}, {leg['run_date']}, прежний критерий): "
              + ", ".join(f"A = {a}: {n}" for a, n in leg["recovered"].items()) + ".", ""]
    L += ["## По площадкам", "",
          "Наименьшая амплитуда восстановления; в ячейках таблицы: размер поля у площадки в ячейках / wmax ячейки площадки "
          "(«нет» = поля нет; * = поле упирается в край окна).", "",
          "| площадка | широта | контроль A = 0 | наименьшая A | " + " | ".join(f"A={a:g}" for a in amps) + " |",
          "|---|---|---|---|" + "---|" * len(amps)]
    for n in names:
        b = an["by_site"][n]
        cells = []
        for a in amps:
            d = b["by_amplitude"][f"{a:g}"]
            fc = f"{d['field_cells']}{'*' if d['field_touches_edge'] else ''}" if d["field"] else "нет"
            cells.append(f"{fc} / {fmt(d['wmax_centre'])}")
        ma = b["min_amplitude_recovered"]
        L.append(f"| {n} | {fmt(b['lat'], 2)} | {'поле есть' if b['control_field'] else 'чисто'} | "
                 f"{'нет' if ma is None else f'{ma:g}'}{'' if b['monotonic'] else ' (немонотонно)'} | " + " | ".join(cells) + " |")
    mx = an["matrix"]
    L += ["", "## Полнота матрицы «амплитуда × площадка × месяц»", "",
          f"Элементов {mx['elements']} из {mx['expected']}; статусы ячейки площадки: "
          + ", ".join(f"{STATUS_RU[k]} {v}" for k, v in mx["status_counts"].items())
          + ". Ошибок расчёта нет (при ошибке после повторов прогон отказывает без отчёта).", "",
          "## Шов со слоями", ""]
    sm = doc["layers_seam"]
    L += [f"Окна пути подмешивания при A = 0 против ассетов слоёв (computePixels по точной сетке): сравнено {sm['cells_compared']} "
          f"ячеек-месяцев, расхождений маски {sm['mask_mismatch_cells']}, ячеек с |Δz| > {sm['tolerance']:g} {sm['differing_cells']}, "
          f"наибольшее |Δz| {fmt(sm['max_abs_dz'])}" + (f" ({sm['worst']})" if sm["worst"] else "") + ". "
          f"params_hash кода сборки слоёв совпал с ассетами: {'да' if cfg['layers']['code_params_hash'] == cfg['layers']['params_hash'] else 'нет'}. "
          "Пути на лету (computePixels, sampleRectangle по одному и по 11 окнам) совпадают между собой побитно (проба 2026-10-11); "
          "расхождение возникает между расчётом на лету и экспортом ассетов: у части окон различается сам композит "
          "(v и число пролётов n в ячейке при тех же observed и кольце), вероятно, той же природы, что находка 2026-10-08 "
          "о пути эпизодов через ассеты композита.", ""]
    if sm["sites_differing"]:
        L += ["| площадка | ячеек-месяцев | доля совпавших | расхождений маски | медиана |Δz| несовпавших | макс |Δz| |",
              "|---|---|---|---|---|---|"]
        for n in sm["sites_differing"]:
            r = sm["by_site"][n]
            L.append(f"| {n} | {r['cells_compared']} | {fmt(r['identical_share'], 3)} | {r['mask_mismatch_cells']} | "
                     f"{fmt(r['median_abs_dz_differing'])} | {fmt(r['max_abs_dz'])} |")
        L.append("")
    ln = doc["layer_noise"]
    ctrl = [n for n in names if ln["by_site"][n]["control_field"]]
    L += ["Устойчивость вывода к шву: тот же детектор на шуме ассетов слоёв (контроль = z слоёв; при A: z слоёв плюс приращение "
          "z_A − z_0 пути на лету в той же ячейке и месяце; приближение пренебрегает изменением кольца от пятна). "
          "Контроль по слоям: " + ("поле у площадки " + ", ".join(ctrl) if ctrl else "полей у площадок нет") + "; восстановлено "
          + ", ".join(f"A = {a}: {v}" for a, v in ln["summary_recovered"].items()) + ".", "",
          "## Разброс кольца S и предел обнаружения", "",
          f"S = max(mad, пол {fmt(v3lib.GAS[gas]['mad_floor'], 1)}) · 1,4826 в ячейке площадки по слоям {cfg['layers']['version']}, "
          f"медиана по месяцам {', '.join(str(m) for m in SUMMER)} {years_tag}; передача = медиана (exc_A − exc_0) / A в ячейке площадки "
          "по наблюдённым месяцам (доля пика пятна, дошедшая до превышения ячейки 2750 м после медианы и кольца); "
          f"A* = z_min · S / передача: амплитуда, при которой z ячейки площадки в типичный летний месяц равен z_min.", "",
          "| площадка | S лето | передача | A* | z центра (медиана наблюдённых месяцев) по амплитудам |", "|---|---|---|---|---|"]
    a_ref = f"{max(amps):g}"
    for n in names:
        r = doc["ring_spread"][n]
        tr_ = r["transfer"].get(a_ref)
        a_star = (thr["z_min"] * r["S_summer_median"] / tr_) if (tr_ and r["S_summer_median"]) else None
        zc = ", ".join(f"{a:g}: {fmt(an['by_site'][n]['by_amplitude'][f'{a:g}']['z_centre_median_observed'])}" for a in amps)
        L.append(f"| {n} | {fmt(r['S_summer_median'])} | {fmt(tr_, 3)} | {fmt(a_star, 0)} | {zc} |")
    t = doc["timing"]
    runs_txt = "; ".join(f"{r['start']}: {r['window_requests']} запросов окон и {r['layer_requests']} слоёв за "
                         f"{fmt(r['seconds_fetch'] / 60, 1)} мин, параллельно {r['workers']}" for r in t.get("fetch_runs", []))
    L += ["", "## Время", "",
          f"Счёт в GEE (запросы окон по {WINDOW} × {WINDOW} ячеек, sampleRectangle на месяц и амплитуду): "
          + (runs_txt or "нет данных") + f". Этот запуск: из кэша {t['cached']} из {t['requests']} запросов окон, "
          f"{fmt(t['seconds_total'] / 60, 1)} мин всего.", ""]
    md = out_dir / f"synthetic_v2_{gas}_{years_tag}.md"
    js = out_dir / f"synthetic_v2_{gas}_{years_tag}.json"
    md.write_text("\n".join(L) + "\n", encoding="utf-8")
    js.write_text(json.dumps(doc, ensure_ascii=False, indent=1, allow_nan=False), encoding="utf-8")
    return md, js


def previous_fetch_runs(report_json: Path, run_id: str) -> list[dict]:
    """Время счёта прежнего прогона того же run_id из его отчёта (если контекста в кэше ещё не было)."""
    if not report_json.exists():
        return []
    doc = json.loads(report_json.read_text(encoding="utf-8"))
    if doc.get("provenance", {}).get("run_id") != run_id:
        return []
    t = doc.get("timing", {})
    if t.get("fetch_runs"):
        return list(t["fetch_runs"])
    if t.get("requests", 0) - t.get("cached", 0) <= 0:
        return []
    return [{"start": doc["provenance"].get("start"), "seconds_fetch": t.get("seconds_fetch"),
             "window_requests": t["requests"] - t["cached"], "layer_requests": t.get("layer_requests"),
             "workers": t.get("workers")}]


def log_run(record: dict) -> None:
    """Запись жизненного цикла прогона в logs/runs.jsonl (CLAUDE.md §6.4)."""
    p = _REPO_ROOT / "logs" / "runs.jsonl"
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("a", encoding="utf-8") as f:
        f.write(json.dumps(record, ensure_ascii=False) + "\n")


# ---------------------------------------------------------------- фикстура реального фрагмента


def build_fragment(gas: str, field_id: str, pers_tif: Path, years: tuple[int, int] = (2019, 2025),
                   check_years: tuple[int, ...] = (2021, 2022), workers: int = WORKERS) -> Path:
    """Фикстура теста тождественности: месячные z и observed слоёв версии ALGORITHM_VERSION в окне вокруг пика
    поля каталога за весь период, годовой wmax штатной persistence_yearly.year_wmax (GEE) за check_years и
    вырезка растра устойчивости каталога pers_{gas}_{years}.tif той же сетки."""
    import rasterio
    from rasterio.windows import Window
    import persistence_yearly as pyy

    version = v3lib.ALGORITHM_VERSION
    src = json.loads((v3lib.catalog_dir(version) / f"sources_{gas}_{years[0]}-{years[1]}.geojson").read_text(encoding="utf-8"))
    fld = next(f["properties"] for f in src["features"] if f["properties"]["id"] == field_id)
    grid = window_grid(fld["peak_lon"], fld["peak_lat"])
    months = v3lib.period_months(years)

    def one(ym: tuple[int, int]) -> tuple[tuple[int, int], dict]:
        img = fetch_image(layer_image(gas, version, *ym), ("z", "observed"))
        return ym, fetch_windows_exact(img, {"w": grid}, ("z", "observed"))["w"]

    got = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for ym, w in pool.map(one, months):
            got[ym] = w
    z = np.stack([got[ym]["z"] for ym in months])
    obs = np.stack([got[ym]["observed"] for ym in months])
    ywm = []
    for y in check_years:
        im = pyy.year_wmax(gas, y)
        img = fetch_image(im.toFloat(), ("wmax_year",))
        ywm.append(fetch_windows_exact(img, {"w": grid}, ("wmax_year",))["w"]["wmax_year"])
    with rasterio.open(pers_tif) as ds:
        t = ds.transform
        col_off = (grid["x0"] - t.c) / CELL_M
        row_off = (t.f - grid["y_top"]) / CELL_M
        if (t.a, t.e) != (CELL_M, -CELL_M) or col_off != int(col_off) or row_off != int(row_off):
            raise SystemExit(f"сетка {pers_tif.name} не совпадает с сеткой окон: {t}")
        pers = ds.read(window=Window(int(col_off), int(row_off), grid["size"], grid["size"])).astype("float32")
    manifest = json.loads(v3lib.manifest_path(pers_tif).read_text(encoding="utf-8")) if v3lib.manifest_path(pers_tif).exists() else None
    meta = {"gas": gas, "field_id": field_id, "field": {k: fld[k] for k in ("cells", "lon", "lat", "peak_lon", "peak_lat", "peak_wmax", "wmax_max")},
            "grid": grid, "months": [f"{y}-{m:02d}" for y, m in months], "check_years": list(check_years),
            "layers_collection": v3lib.monthly_collection(gas, version), "layers_version": version,
            "pers_tif": pers_tif.name, "pers_tif_sha256": v3lib.file_sha256(pers_tif), "pers_manifest": manifest,
            "pers_bands": BANDS, "min_years": MIN_YEARS, "K": K, "built": time.strftime("%Y-%m-%d")}
    FIXTURES.mkdir(parents=True, exist_ok=True)
    out = FIXTURES / f"synthetic_v2_fragment_{gas}.npz"
    np.savez_compressed(out, z=z, observed=obs, year_wmax_gee=np.stack(ywm), pers=pers, meta=np.array(_canon(meta)))
    print(f"фикстура {out.name}: окно {grid['col']},{grid['row_y']}, месяцев {len(months)}, "
          f"ячеек wmax {int(np.sum(~np.isnan(pers[0])))}", flush=True)
    return out


# ---------------------------------------------------------------- прогон


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gas", default="NO2", choices=list(v3lib.GAS))
    ap.add_argument("--years", default="2021-2022")
    ap.add_argument("--amplitudes", default=None, help="пики сигнала, мкмоль/м², через запятую; 0 = контроль")
    ap.add_argument("--version", default=v3lib.BUILD_VERSION, help="версия слоёв (маска, пороги, сверка ассетов)")
    ap.add_argument("--workers", type=int, default=WORKERS)
    ap.add_argument("--retries", type=int, default=RETRIES)
    ap.add_argument("--cache-dir", default=str(DEFAULT_CACHE))
    ap.add_argument("--dry", action="store_true", help="config, площадки и состояние кэша без расчёта окон")
    ap.add_argument("--offline", action="store_true", help="только из кэша; отказ при недостающих записях")
    ap.add_argument("--fragment", default=None, help="GAS:FIELD_ID: собрать фикстуру реального фрагмента")
    ap.add_argument("--pers-tif", default=None, help="растр устойчивости каталога для --fragment")
    args = ap.parse_args()

    if args.fragment:
        gas, fid = args.fragment.split(":")
        tif = Path(args.pers_tif) if args.pers_tif else v3lib.catalog_dir() / f"pers_{gas}_2019-2025.tif"
        build_fragment(gas, fid, tif, workers=args.workers)
        return 0

    t_start = time.time()
    start_iso = time.strftime("%Y-%m-%dT%H:%M:%S")
    gas, version = args.gas, args.version
    y0, y1 = (int(x) for x in args.years.split("-"))
    years = list(range(y0, y1 + 1))
    months = v3lib.period_months(years)
    amps = sorted({float(a) for a in (args.amplitudes or ("0,3,6,12,24" if gas == "NO2" else "0,80,160,320,640")).split(",")})
    if 0.0 not in amps:
        raise SystemExit("нужна контрольная амплитуда 0")
    if version != v3lib.BUILD_VERSION:
        raise SystemExit(f"путь подмешивания строит слои версии сборки {v3lib.BUILD_VERSION}, запрошена {version}")
    seg.assert_thresholds_for(version)
    import export_monthly
    code_hash = export_monthly.params_hash(gas)  # код сборки слоёв, без обращения к GEE
    ctx_path = Path(args.cache_dir) / f"{gas}_{version.replace('.', '')}" / "context.json"
    old_ctx = json.loads(ctx_path.read_text(encoding="utf-8")) if ctx_path.exists() else None
    if args.offline:
        if old_ctx is None:
            raise SystemExit(f"--offline: нет контекста прогона {ctx_path}")
        prov, sites = old_ctx["layers"], old_ctx["sites"]
        counts = {tuple(int(x) for x in k.split("-")): n for k, n in old_ctx["orbit_counts"].items()}
    else:
        prov = layers_provenance(gas, version)
        sites = site_features(gas, version)
        counts = orbit_counts(gas, months)
    if prov["params_hash"] != code_hash or prov["algorithm_version"] != version:
        raise SystemExit(f"код сборки слоёв (params_hash {code_hash[:8]}) не совпадает со слоями "
                         f"{prov['collection']} ({prov['params_hash'][:8]}, {prov['algorithm_version']})")
    if set(f"{y}-{m:02d}" for y, m in months) - set(f"{y}-{m:02d}" for y, m in counts):
        raise SystemExit("в контексте прогона нет числа пролётов части месяцев")
    names = [s["name"] for s in sites]
    grids = {s["name"]: window_grid(s["lon"], s["lat"]) for s in sites}
    cfg = config_doc(gas, version, years, amps, sites, grids, prov, code_hash)
    csha = config_sha256(cfg)
    run_id = f"{METHOD}_{gas}_{args.years}_{prov['params_hash'][:8]}_{csha[:8]}"
    print(f"{gas}: площадок {len(sites)}, амплитуды {amps}, z_min {cfg['segmentation']['z_min']}, слои {version}, "
          f"run_id {run_id}", flush=True)
    base_sig = {"method": METHOD, "gas": gas, "layers_version": version, "layers_params_hash": prov["params_hash"],
                "sigma_km": SIGMA_KM, "blob_sites": [[s["name"], s["lon"], s["lat"]] for s in sites],
                "grids": {n: [g["col"], g["row_y"], g["half"]] for n, g in grids.items()},
                "bands": list(FETCH_BANDS), "clean_mask": v3lib.CLEAN_MASK_ASSETS[version], "dtype": "float32"}
    cache = WindowCache(Path(args.cache_dir) / f"{gas}_{version.replace('.', '')}", base_sig, names)
    keys = [(a, y, m) for a in amps for (y, m) in months]
    layer_keys = [("layers", y, m) for (y, m) in months]
    if args.dry:
        have = sum(1 for k in keys + layer_keys + [("clean",)] if cache.load(k) is not None)
        print(f"кэш {cache.root}: есть {have} из {len(keys) + len(layer_keys) + 1} записей; config sha256 {csha}", flush=True)
        print(json.dumps(cfg, ensure_ascii=False, indent=1))
        return 0

    status = "failed"
    try:
        no_orbits = sorted(ym for ym, n in counts.items() if n == 0)
        if no_orbits:
            print(f"  месяцы без пролётов продукта: {no_orbits}", flush=True)
        clean_ee = v3lib.clean_mask(from_asset=True, version=version)

        def fetch_key(key: tuple) -> dict:
            if key[0] == "clean":
                img = fetch_image(clean_ee.reproject(crs=v3lib.CRS, scale=v3lib.WORK_SCALE_M).rename("clean"), ("clean",))
                return {"windows": fetch_windows(img, grids, ("clean",))}
            if key[0] == "layers":
                img = fetch_image(layer_image(gas, version, key[1], key[2]), ("z", "mad", "observed"))
                return {"windows": fetch_windows_exact(img, grids, ("z", "mad", "observed"))}
            a, y, m = key
            if counts.get((y, m), 1) == 0:
                return {"no_orbits": True}
            return {"windows": fetch_windows(fetch_image(injected_exceedance(gas, y, m, a, sites, clean_ee)), grids)}

        t0 = time.time()
        cached_before = sum(1 for k in keys if cache.load(k) is not None)
        aux = fetch_all([("clean",)] + layer_keys, fetch_key, cache, names, workers=args.workers,
                        retries=args.retries, offline=args.offline)
        results = fetch_all(keys, fetch_key, cache, names, workers=args.workers, retries=args.retries,
                            offline=args.offline)
        t_fetch = time.time() - t0
        runs = list((old_ctx or {}).get("fetch_runs", [])) or previous_fetch_runs(
            v3lib.report_dir(version) / f"synthetic_v2_{gas}_{args.years}.json", run_id)
        fetched = len(keys) - cached_before
        if fetched:
            runs.append({"start": start_iso, "seconds_fetch": round(t_fetch, 1), "window_requests": fetched,
                         "layer_requests": len(layer_keys) * len(names), "workers": args.workers})
        ctx_path.parent.mkdir(parents=True, exist_ok=True)
        ctx_path.write_text(json.dumps({"layers": prov, "code_params_hash": code_hash, "sites": sites,
                                        "orbit_counts": {f"{y}-{m:02d}": n for (y, m), n in counts.items()},
                                        "fetch_runs": runs}, ensure_ascii=False, indent=1), encoding="utf-8")
        clean_w = {n: aux[("clean",)]["windows"][n]["clean"] for n in names}
        analysis = analyse(results, clean_w, sites, grids, amps, months, years, gas, version)
        seam = layers_seam(results, aux, names, months)
        layer_noise = layer_noise_detection(results, aux, clean_w, sites, grids, amps, months, years, gas, version)
        spread = ring_spread(aux, results, names, amps, months, gas)
        cache_sha = cache.content_sha256(keys + layer_keys + [("clean",)])
        doc = {"provenance": {"run_id": run_id, "run_date": time.strftime("%Y-%m-%d"), "config_id": METHOD,
                              "params_hash": prov["params_hash"], "algorithm_version": version,
                              "config_sha256": csha, "start": start_iso},
               "config": cfg,
               "cache": {"dir": str(cache.root.relative_to(_REPO_ROOT)) if cache.root.is_relative_to(_REPO_ROOT) else str(cache.root),
                         "entries": len(keys) + len(layer_keys) + 1, "sha256": cache_sha,
                         "sha256_rule": "sha256 over records sorted by key: canonical signature JSON, then float32 bytes per site and band"},
               "orbit_counts": {f"{y}-{m:02d}": n for (y, m), n in counts.items()},
               "analysis": analysis, "layers_seam": seam, "layer_noise": layer_noise, "ring_spread": spread,
               "legacy_reported": legacy_reported(gas, args.years, version),
               "timing": {"seconds_total": round(time.time() - t_start, 1), "seconds_fetch": round(t_fetch, 1),
                          "requests": len(keys), "cached": cached_before, "layer_requests": len(layer_keys) * len(names),
                          "workers": args.workers, "fetch_runs": runs,
                          "seconds_fetch_all_runs": round(sum(r["seconds_fetch"] for r in runs), 1)}}
        out_dir = v3lib.report_dir(version)
        out_dir.mkdir(parents=True, exist_ok=True)
        md, js = write_report(out_dir, gas, args.years, doc)
        status = "done"
        print("записано ->", md, flush=True)
        for s in analysis["summary"]:
            print(f"A={s['amplitude']:g}: поле у площадки {s['field_near_site']}, восстановлено {s['recovered']} из "
                  f"{s['sites']} (прежний критерий на тех же окнах {s['legacy_recovered_on_v2_windows']})", flush=True)
        return 0
    except IncompleteRun as e:
        print(f"ОТКАЗ: {e}; итоговый отчёт не пишется", flush=True)
        return 2
    finally:
        log_run({"start_time": start_iso, "end_time": time.strftime("%Y-%m-%dT%H:%M:%S"), "config_id": METHOD,
                 "params_hash": prov["params_hash"], "run_id": run_id, "aoi": names, "period": args.years,
                 "gas": gas, "amplitudes": amps, "status": status,
                 "output": f"synthetic_v2_{gas}_{args.years}" if status == "done" else None})


if __name__ == "__main__":
    sys.exit(main())
