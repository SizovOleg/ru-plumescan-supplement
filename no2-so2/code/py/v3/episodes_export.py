"""Таблицы «источник × пролёт» для эпизодов NO₂/SO₂ — задачи 1.1a (WP1) и 2.1 change
no2-so2-episodes.

Что считается (design.md §1, та же арифметика, что в `episodes_probe.py`): для месяца берётся
медиана ячейки `v_m` (v3lib.monthly_composite, полоса `v` под маской `observed`), для каждого
пролёта месяца `d = v_пролёта − v_m`; по чистым ячейкам области расчёта на сетке 5500 м
считаются квартили `d`, откуда масштаб `s = (p75 − p25) / 1,349` и сдвиг `c = p50`; нормированная
аномалия пролёта `a = (d − c) / s`. Осреднения нет нигде, кроме уровня `v_m`.

Отличие от пробы: область оценки шума — вся область расчёта (`coverage_census.study_area()`), а не
окрестность окон, и считается не синхронным `getInfo` (упирается в пятиминутный лимит GEE уже на
пяти окнах), а асинхронным экспортом таблицы в ассет — по одному заданию на (газ, год, месяц) и
сразу по всем окнам каталога.

Строка таблицы — пара (окно источника, пролёт): `a_max`, `a_min`, числа и суммы по пикселям
`a ≥ T` и `a ≤ −T`, интеграл `d_sum` по валидным пикселям окна, `n_valid`, `n_window`,
`aai_max_over` (индекс поглощающего аэрозоля продукта по пикселям `a ≥ T`), плюс атрибуты пролёта
`t`, `orbit`, `s`, `c`, `n_clean`. Строки с `n_valid < 20` отбрасываются на сервере. Геометрия
окна не пишется (иначе к каждой из тысяч строк месяца прицеплялся бы полигон поля) — окно
восстанавливается по `source_id` из каталога.

Происхождение — в свойствах ассета-таблицы (CLAUDE.md §3.3): `params_hash` месячных слоёв,
`catalog_hash` каталога источников, версия критерия, `algorithm_version`, `run_id`. С 2026-10-09 ещё
`segmentation_hash` каталога (часть config, определяющая поля): строки таблицы зависят от окон полей и
сегментации, но не от флагов, уверенности и атрибуции, поэтому потребители сверяют таблицу по подписи окон и
segmentation_hash строго, а catalog_hash с предупреждением (`v3lib.check_tables_provenance`).

Части месяца (`--parts N`, решение архитектора 2026-09-24 для месяцев NO₂, не прошедших по памяти
и при tileScale 16): строка зависит только от своего пролёта — уровень `v_m` месячный при любом
наборе пролётов задания, s и c — статистика самого пролёта, — поэтому месяц считается N заданиями
по непрерывным интервалам дат (`part_ranges`). Задание части пишет ассет `{gas}_{yyyy}_{mm}_p{k}of{N}`
с тем же происхождением плюс `part`, `parts`, `date_from`, `date_to` (конец исключается). Месяц
готов, если есть целый ассет или все N частей; состояние очереди частей — `export_state_parts.json`
(основной `export_state.json` при `--parts 1` пишется как раньше).

Заплатка индекса аэрозоля (`--aai-patch`, решение архитектора 2026-09-26, п. 1; проба WP8,
docs/v3/episodes/so2_aai_probe.md): до коммита ce63fed `unmask` обрезал полосу `aai` по следу гранулы,
и у пролётов с «полярным» следом `aai_max_over` пуст. Для месяца пишется новый ассет
`{gas}_{yyyy}_{mm}_aai` рядом с основной таблицей (её не трогает): только пролёты с «полярным» следом
(критерий и перепись следов из `episodes_aai_probe.py`), только окна источников, столбцы `source_id`,
`orbit`, `n_over`, `aai_max_over`. Строки строит тот же `month_collection`, что и основную таблицу,
поэтому `n_over` совпадает с ней по построению, а `aai_max_over` идёт уже по исправленному пути.
Свойства ассета: как у основной таблицы плюс `patch_of` и описание заплатки; до запуска свойства
происхождения основной таблицы сверяются с текущими, при расхождении месяц не считается. Состояние
очереди: `export_state_aai.json`; выгрузка и сверка: `episodes_aai_patch.py`.

Уровень v_m из ассетов-композитов (`--export-vm`, `--vm-from-assets`; решение архитектора 2026-10-07,
п. 1, для шести тяжёлых месяцев NO₂, которые не проходят ни целиком, ни частями). На лету композит
`v3lib.monthly_composite` пересчитывается в каждом сокращении каждого пролёта, и на каждой из двух
сеток (GEE считает его в проекции выхода): статистика шума на сетке SCALE_STAT_M в v3lib.CRS и
сводки окон на сетке продукта в EPSG:4326. `--export-vm` считает композит месяца один раз на каждой
из этих сеток и пишет ассеты-изображения `vm_{gas}_{yyyy}_{mm}_stat` и `vm_{gas}_{yyyy}_{mm}_win`
(полосы v и observed, double) с происхождением слоёв; очередь `export_state_vm_assets.json`.
`--vm-from-assets` строит таблицу месяца тем же `rows_collection`, но v_m читает из этих ассетов
(отказ, если ассета нет или его происхождение не совпадает с текущим): d = v − v_m_stat для
статистики шума и d = v − v_m_win для окон. На лету это одно выражение на тех же двух сетках, поэтому
строки те же; у таблицы в свойствах `vm_source = asset` и id обоих ассетов (в обычном пути
`vm_source = on_the_fly`), в описании задания метка `_vm`; очередь `export_state_vm.json`.
`--folder` переносит ассеты (таблицы и композиты) в другую папку RuPlumeScan/v3 (пробы), файлы
состояния тогда получают имя папки в суффиксе.

Использование:
    # синхронная проба одного месяца по именованным окнам (сверка с episodes_probe.py)
    python src/py/v3/episodes_export.py --probe --gas NO2 --years 2021 --months 7-7 \
        --sources Омск,Сургут [--stat-region area|win300] [--chunk 10]
    # одно задание экспорта
    python src/py/v3/episodes_export.py --gases NO2 --years 2021 --months 7-7 --limit 1
    # очередь по всем месяцам и обоим газам
    python src/py/v3/episodes_export.py --gases NO2,SO2 --years 2019-2025 --parallel 4 --poll 90
    # отдельные месяцы по частям (два задания на месяц)
    python src/py/v3/episodes_export.py --gases NO2 --years 2019-2025 --months-list 2019-07,2022-07 \
        --parts 2 --tile-scale 4 --parallel 2 --poll 90
    # заплатки индекса аэрозоля по месяцам (--dry-run: только перепись следов и сверка происхождения)
    python src/py/v3/episodes_export.py --aai-patch --gases SO2 --years 2023-2025 \
        --months-list 2023-06,2024-06 --tile-scale 4 --parallel 2 --poll 90
    # тяжёлые месяцы: сначала ассеты композита, затем таблицы по ним (целыми месяцами)
    python src/py/v3/episodes_export.py --export-vm --gases NO2 --years 2019-2025 \
        --months-list 2019-07,2022-07 --parallel 4 --poll 60
    python src/py/v3/episodes_export.py --vm-from-assets --gases NO2 --years 2019-2025 \
        --months-list 2019-07,2022-07 --parallel 4 --poll 90
    # проба в отдельной папке ассетов (таблица и композиты в RuPlumeScan/v3/probe_vm)
    python src/py/v3/episodes_export.py --export-vm --folder probe_vm --gases NO2 --years 2021 --months 2-2
"""

from __future__ import annotations

import argparse
import calendar
import functools
import json
import re
import sys
import time
from pathlib import Path
from types import ModuleType

import numpy as np
from pyproj import Transformer
from shapely.geometry import mapping, shape
from shapely.ops import transform as shp_transform
from shapely.ops import unary_union

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402
from coverage_census import study_area  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
OUT = v3lib.episodes_dir()  # папка эпизодов читаемой версии слоёв
STATE = OUT / "export_state.json"
STATE_PARTS = OUT / "export_state_parts.json"  # очередь частей месяца (--parts > 1)
STATE_AAI = OUT / "export_state_aai.json"      # очередь заплаток индекса аэрозоля (--aai-patch)
FOLDER = f"projects/{v3lib.PID}/assets/RuPlumeScan/v3"
# таблицы эпизодов по версии читаемых слоёв: на слоях 3.4.0 окна полей другие, прежние таблицы не годятся
# и не должны считаться готовыми (ревью Н7); для 3.3.0 путь прежний, RuPlumeScan/v3/episodes
EPISODES = f"{FOLDER}/" + v3lib.EPISODES_DIRS[v3lib.ALGORITHM_VERSION]
EPISODES_DEFAULT = EPISODES  # --folder переназначает EPISODES (пробы), файлы состояния тогда с суффиксом
CONFIG_ID = "v3-default"
CRITERION = "episodes-probe-2026-09-17"  # версия критерия эпизода, отдельно от версии слоёв
WINDOW_KM = 25.0
T_PROBE = 4.0          # предварительный уровень для счёта пикселей; порог эпизода калибруется позже
SCALE_STAT_M = 5500    # масштаб редукции при оценке s и c по чистым ячейкам (сетка кольца)
IQR_TO_SIGMA = 1.349
MIN_VALID = 20         # строки с меньшим числом валидных пикселей окна не пишутся
SCALE_REGION_KM = 300  # окрестность окон для режима --stat-region win300 (как в старой пробе)
AAI_NONE = -999.0      # явная метка «индекса аэрозоля нет» вместо NULL (CLAUDE.md §3.4)
RETRY_MAX = 1
# задания по версии читаемых слоёв: задание 3.3.0 не должно подхватиться очередью 3.4.0 (ревью Р5)
DESC_PREFIX = "ep_" if v3lib.ALGORITHM_VERSION == "3.3.0" else "ep" + v3lib.ALGORITHM_VERSION.replace(".", "") + "_"
# заплатка индекса аэрозоля (--aai-patch): суффикс ассета и задания, столбцы строки заплатки
AAI_PATCH_SUFFIX = "_aai"
AAI_PATCH_COLUMNS = ["source_id", "orbit", "n_over", "aai_max_over"]
# свойства происхождения, которые у заплатки и основной таблицы месяца обязаны совпасть
AAI_PATCH_MATCH_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "criterion",
                        "t_probe", "window_km", "scale_stat_m", "product_scale_m", "stat_region",
                        "stat_crs", "min_valid", "aai_none", "units", "tile_scale", "windows_hash")

# уровень v_m из ассетов-композитов (--export-vm, --vm-from-assets): сетки двух сокращений таблицы.
# stat: та же проекция и масштаб, что у reduceRegion статистики шума (без crsTransform, как там);
# win: та же, что у reduceRegions по окнам
VM_GRIDS = {"stat": (v3lib.CRS, SCALE_STAT_M), "win": ("EPSG:4326", v3lib.PRODUCT_SCALE_M)}
VM_BANDS = ["v", "observed"]
VM_COMPOSITE = "v3lib.monthly_composite"
VM_MARGIN_M = 10000  # запас ассета за областью статистики и за окнами (больше полудиагонали ячейки 5500 м)
VM_SOURCE_FLY, VM_SOURCE_ASSET = "on_the_fly", "asset"
VM_TAG = "_vm"       # метка в описании задания таблицы по ассетам композита: обычная очередь её не подхватит
VM_DESC_PREFIX = "vm" + v3lib.ALGORITHM_VERSION.replace(".", "") + "_"
# происхождение ассета композита, которое сверяется перед чтением; по сетке ещё свои ключи
VM_MATCH_KEYS = ("params_hash", "config_id", "algorithm_version", "gas", "year", "month", "grid",
                 "crs", "scale", "composite", "bands", "dtype")
VM_GRID_KEYS = {"stat": ("stat_region",), "win": ("windows_hash", "window_km")}

# порядок полос стека и порядок выходов редуктора должны совпадать: части редуктора собраны
# с sharedInputs=False, каждая забирает следующую полосу
STACK_TO_OUTPUT = [
    ("a_hi", "a_max"), ("a_lo", "a_min"), ("d_over", "d_over_sum"), ("d_under", "d_under_sum"),
    ("d_all", "d_sum"), ("c_over", "n_over"), ("c_under", "n_under"), ("c_valid", "n_valid"),
    ("c_window", "n_window"), ("aai_over", "aai_max_over"),
]
ROW_COLUMNS = [
    "source_id", "source_name", "tier", "position", "gas", "year", "month", "t", "orbit",
    "a_max", "a_min", "n_over", "n_under", "d_over_sum", "d_under_sum", "d_sum",
    "n_valid", "n_window", "aai_max_over", "s", "c", "n_clean",
]


def source_windows(gas: str, names: list[str] | None = None) -> tuple[ee.FeatureCollection, ee.Geometry, str]:
    """Окна источников: полигоны полей каталога, расширенные на WINDOW_KM (в EPSG:6931).

    names=None — все записи уровня `field`; иначе только перечисленные `object_name` (режим пробы).
    Возвращает коллекцию окон, объединяющую геометрию (для filterBounds) и catalog_hash каталога.
    """
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    chash = src["config"]["catalog_hash"]
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    inv = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True).transform
    feats, polys, found = [], [], []
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        if names is not None and p.get("object_name") not in names:
            continue
        buf = shp_transform(fwd, shape(f["geometry"])).buffer(WINDOW_KM * 1000)
        ring = shp_transform(inv, buf)
        polys.append(buf)
        # lon/lat центра поля из каталога: ими подменяется геометрия строки после редукции,
        # потому что Export.table.toAsset отказывается писать записи без геометрии, а полигон
        # окна в каждой из тысяч строк месяца — это десятки мегабайт на месяц
        feats.append(ee.Feature(ee.Geometry(mapping(ring)), {
            "source_id": p["id"], "source_name": p.get("object_name"), "tier": p.get("tier"),
            "position": p.get("position"), "catalog_hash": p.get("catalog_hash", chash),
            "lon": p["lon"], "lat": p["lat"]}))
        found.append(p.get("object_name"))
    if names is not None:
        missing = sorted(set(names) - set(found))
        if missing:
            print("не найдены в каталоге:", missing, flush=True)
    # объединение считается локально: серверный windows.geometry() на 216 полигонах дороже,
    # а для filterBounds нужна именно грубая оболочка
    union = shp_transform(inv, unary_union(polys))
    return ee.FeatureCollection(feats), ee.Geometry(mapping(union)), chash


def stat_geometry(mode: str, win_geom: ee.Geometry) -> ee.Geometry:
    """Область оценки шума пролёта: вся область расчёта (`area`) или окна + 300 км (`win300`)."""
    area = study_area()
    if mode == "area":
        return area
    if mode == "win300":
        return win_geom.buffer(SCALE_REGION_KM * 1000, 1000).intersection(area, 1000)
    raise SystemExit(f"неизвестная область статистики: {mode}")


# tileScale редукции масштаба шума: 4 проходит для большинства месяцев, но июль 2019 дважды упал
# с «User memory limit exceeded» в задании экспорта; для повтора отказавших месяцев поднимается через --tile-scale.
# Не нейтрален: при 16 меняются n_clean, s и c (сверка 2026-09-24 на NO₂ 2021-03 — у пролёта 2021-03-26
# n_clean 27 617 против 27 058), поэтому таблица считается при 4, а тяжёлые месяцы — частями (--parts)
TILE_SCALE = 4


def rows_collection(gas: str, year: int, month: int, coll: ee.ImageCollection, windows: ee.FeatureCollection,
                    v_m: ee.Image, clean_prod: ee.Image, stat_region: ee.Geometry,
                    v_m_win: ee.Image | None = None) -> ee.FeatureCollection:
    """Строки «окно × пролёт» для коллекции пролётов: аномалия a и её сводки по каждому окну.

    v_m: уровень месяца для статистики шума (сокращение на сетке SCALE_STAT_M в v3lib.CRS);
    v_m_win: уровень для стека окон (сетка продукта в EPSG:4326). None: тот же v_m, расчёт на лету,
    граф вычислений прежний. С ассетами композита (--vm-from-assets) это два изображения на своих сетках.
    """
    v_m_win = v_m if v_m_win is None else v_m_win

    def per_orbit(im: ee.Image) -> ee.FeatureCollection:
        d = im.select("v").subtract(v_m).rename("d")
        # на лету d_win тот же объект d; с ассетами разность с уровнем на сетке окон
        d_win = d if v_m_win is v_m else im.select("v").subtract(v_m_win).rename("d")
        st = d.updateMask(clean_prod).reduceRegion(
            ee.Reducer.percentile([25, 50, 75]).combine(ee.Reducer.count(), sharedInputs=True),
            stat_region, SCALE_STAT_M, crs=v3lib.CRS, maxPixels=int(1e9), tileScale=TILE_SCALE)
        # пролёт, не задевший чистых ячеек области (край, море), даёт null в статистике —
        # его аномалия не определена, маскируем целиком вместо падения Number.subtract
        ok = ee.Number(st.get("d_count", 0)).gt(0)
        s = ee.Number(ee.Algorithms.If(ok, ee.Number(st.get("d_p75", 1)).subtract(ee.Number(st.get("d_p25", 0))).divide(IQR_TO_SIGMA), 1))
        c = ee.Number(ee.Algorithms.If(ok, st.get("d_p50", 0), 0))
        a = d_win.subtract(c).divide(s).updateMask(ee.Image.constant(ok)).rename("a")
        over = a.gte(T_PROBE)
        under = a.lte(-T_PROBE)
        # d_sum — интеграл по всем валидным пикселям окна: при смещении шлейфа ветром максимум
        # пикселя скачет, а интеграл сохраняется; отрицательная половина (a ≤ −T) нужна как
        # нулевой контроль того же критерия (задача 4.2)
        stack = (a.rename("a_hi")
                 .addBands(a.rename("a_lo"))
                 .addBands(d_win.updateMask(over).rename("d_over"))
                 .addBands(d_win.updateMask(under).rename("d_under"))
                 .addBands(d_win.updateMask(a.mask()).rename("d_all"))
                 .addBands(over.rename("c_over"))
                 .addBands(under.rename("c_under"))
                 .addBands(a.mask().rename("c_valid"))
                 .addBands(ee.Image.constant(1).rename("c_window"))
                 # sameFootprint=False: у части гранул L3_SO2 след записан многоугольником с вершиной
                 # у полюса, и unmask по умолчанию обрезал всё изображение по нему; индекс пропадал
                 # у 1 227 пролётов лета 2023-2025 (WP8, docs/v3/episodes/so2_aai_probe.md)
                 .addBands(im.select("aai").unmask(AAI_NONE, False).updateMask(over).rename("aai_over")))
        # все части без весов: max/min в GEE всегда без весов, а sum с весами с ними не сочетается
        red = ee.Reducer.max().unweighted().setOutputs(["a_max"])
        for name, out in STACK_TO_OUTPUT[1:]:
            part = ee.Reducer.max() if out == "aai_max_over" else (
                ee.Reducer.min() if out == "a_min" else ee.Reducer.sum())
            red = red.combine(part.unweighted().setOutputs([out]), sharedInputs=False)
        rows = stack.select([b for b, _ in STACK_TO_OUTPUT]).reduceRegions(
            windows, red, v3lib.PRODUCT_SCALE_M, crs="EPSG:4326")
        rows = rows.map(lambda f: f.setGeometry(ee.Geometry.Point([f.get("lon"), f.get("lat")])).set({
            "t": im.get("system:time_start"), "orbit": im.get("system:index"),
            "s": s, "c": c, "n_clean": st.get("d_count"),
            "gas": gas, "year": year, "month": month}))
        return rows.filter(ee.Filter.gte("n_valid", MIN_VALID)).map(_fill_nulls)

    return coll.map(per_orbit).flatten()


def _fill_nulls(f: ee.Feature) -> ee.Feature:
    """Суммы по пустому множеству пикселей — 0, индекс аэрозоля без таких пикселей — AAI_NONE.

    Вызывается уже после фильтра n_valid ≥ MIN_VALID, поэтому n_over/n_under определены.
    """
    return f.set({
        "d_over_sum": ee.Number(ee.Algorithms.If(f.get("d_over_sum"), f.get("d_over_sum"), 0)),
        "d_under_sum": ee.Number(ee.Algorithms.If(f.get("d_under_sum"), f.get("d_under_sum"), 0)),
        "aai_max_over": ee.Number(ee.Algorithms.If(
            ee.Number(f.get("n_over")).gt(0), f.get("aai_max_over"), AAI_NONE)),
    })


def month_collection(gas: str, year: int, month: int, windows: ee.FeatureCollection, win_geom: ee.Geometry,
                     clean_prod: ee.Image, stat_region: ee.Geometry,
                     coll: ee.ImageCollection | None = None, vm: dict | None = None) -> ee.FeatureCollection:
    """Все строки месяца: пролёты, задевающие окна источников, по всем окнам.

    vm: None, уровень v_m на лету (v3lib.monthly_composite); {'stat': id, 'win': id}: из ассетов
    композита месяца (`vm_assets_for_month` уже сверил их происхождение)."""
    v_m_win = None
    if vm is None:
        comp = v3lib.monthly_composite(gas, year, month)
        v_m = comp.select("v").updateMask(comp.select("observed"))
    else:
        v_m, v_m_win = vm_level(vm["stat"]), vm_level(vm["win"])
    if coll is None:
        coll = v3lib.gated_collection(gas, year, month).filterBounds(win_geom)
    return rows_collection(gas, year, month, coll, windows, v_m, clean_prod, stat_region, v_m_win)


# ---------------------------------------------------------------- происхождение и ассеты

def layers_provenance(gas: str) -> dict:
    """Происхождение месячных слоёв: params_hash обязан быть один на всю коллекцию."""
    coll = ee.ImageCollection(v3lib.monthly_collection(gas))
    distinct = {k: coll.aggregate_array(k).distinct() for k in ("params_hash", "algorithm_version", "config_id")}
    got = ee.Dictionary(distinct).getInfo()
    bad = {k: v for k, v in got.items() if len(v) != 1}
    if bad:
        raise SystemExit(f"слои monthly_{gas} разнородны по происхождению: {bad} — экспорт не запускается")
    return {k: v[0] for k, v in got.items()}


@functools.lru_cache(maxsize=None)
def current_windows_hash(gas: str) -> str:
    """Подпись окон текущего каталога газа (все поля, окно WINDOW_KM)."""
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    return v3lib.windows_hash(src, WINDOW_KM)


@functools.lru_cache(maxsize=None)
def current_segmentation_hash(gas: str) -> str:
    """segmentation_hash текущего каталога газа (часть config, определяющая поля; v3lib.SEGMENTATION_KEYS).
    Вместе с подписью окон это ключ, по которому таблица сверяется с каталогом: от флагов, уверенности и
    атрибуции строки не зависят, поэтому catalog_hash таблицы с текущим сравнивается с предупреждением
    (v3lib.check_tables_provenance, 2026-10-09)."""
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    return v3lib.config_segmentation_hash(src.get("config") or {})


def check_existing_windows(have: set, gases: list[str]) -> None:
    """Готовые таблицы пропускаются только с подписью окон текущего каталога; у слоёв 3.3.0 таблицы
    без подписи (выгружены до связки 3.4.0) принимаются как есть (ревью Астры 2026-09-27, Р5)."""
    bad = []
    for g, y, m, k, n in sorted(have):
        if g not in gases:
            continue
        props = ee.data.getAsset(asset_id(g, y, m, k, n)).get("properties") or {}
        got = props.get("windows_hash")
        if got is None and v3lib.ALGORITHM_VERSION == "3.3.0":
            continue
        if got != current_windows_hash(g):
            bad.append(f"{g}_{y}_{m:02d}" + (f"_p{k}of{n}" if n > 1 else "") + f": {str(got)[:8]}")
    if bad:
        raise SystemExit(f"в {EPISODES} таблицы других окон (ожидается {', '.join(current_windows_hash(g)[:8] for g in gases)}): "
                         f"{bad[:10]}{'…' if len(bad) > 10 else ''}; их надо разобрать вручную, экспорт остановлен")


def asset_properties(gas: str, year: int, month: int, prov: dict, chash: str, stat_mode: str,
                     part: int = 1, parts: int = 1, vm: dict | None = None) -> dict:
    """Свойства ассета-таблицы (CLAUDE.md §3.3); у части месяца ещё part, parts, date_from, date_to.

    vm_source: откуда уровень v_m (`on_the_fly` или `asset`); при ассетах ещё их id (vm_stat_asset,
    vm_win_asset)."""
    run_id = f"{prov['config_id']}_{gas}_{year}-{month:02d}_{prov['params_hash'][:8]}_{chash[:6]}"
    props = {
        "gas": gas, "year": year, "month": month,
        "params_hash": prov["params_hash"], "config_id": prov["config_id"],
        "algorithm_version": prov["algorithm_version"], "catalog_hash": chash,
        "criterion": CRITERION, "t_probe": T_PROBE, "window_km": WINDOW_KM,
        "scale_stat_m": SCALE_STAT_M, "product_scale_m": v3lib.PRODUCT_SCALE_M,
        "stat_region": stat_mode, "stat_crs": v3lib.CRS, "min_valid": MIN_VALID,
        "windows_hash": current_windows_hash(gas),
        # с 2026-10-09: сегментация каталога, по которой таблица сверяется строго (catalog_hash с предупреждением)
        "segmentation_hash": current_segmentation_hash(gas),
        "aai_none": AAI_NONE, "units": "umol/m2", "run_id": run_id,
        "build_date": time.strftime("%Y-%m-%d"),
        # tileScale меняет статистику шума (s, c, n_clean): проверка WP7 на NO2 2021-03
        "tile_scale": TILE_SCALE,
        "vm_source": VM_SOURCE_FLY if vm is None else VM_SOURCE_ASSET,
    }
    if vm is not None:
        props.update({"vm_stat_asset": vm["stat"], "vm_win_asset": vm["win"]})
    if parts > 1:
        # run_id общий у всех частей: это один расчёт месяца, часть различают part/parts;
        # date_to исключается, как в filterDate
        d0, d1 = part_ranges(year, month, parts)[part - 1]
        props.update({"part": part, "parts": parts, "date_from": d0, "date_to": d1})
    return props


def ensure_assets() -> None:
    for path in (FOLDER, EPISODES):
        try:
            ee.data.getAsset(path)
        except Exception:
            ee.data.createAsset({"type": "Folder"}, path)
            print("создан ассет:", path, flush=True)


def part_ranges(year: int, month: int, parts: int) -> list[tuple[str, str]]:
    """Интервалы дат [date_from, date_to) N частей месяца по календарным дням.

    Часть — ndays // N дней подряд, последняя тянется до конца месяца (июль на 2 части: 1–15 и
    16–31). Конец исключается, как в filterDate и v3lib.month_range: пролёт попадает в ту часть,
    где лежит его system:time_start, поэтому части не пересекаются и покрывают месяц без щелей.
    """
    ndays = calendar.monthrange(year, month)[1]
    if not 1 <= parts <= ndays:
        raise SystemExit(f"--parts {parts}: месяц {year}-{month:02d} делится на 1–{ndays} частей")
    step = ndays // parts
    starts = [f"{year}-{month:02d}-{1 + k * step:02d}" for k in range(parts)]
    return list(zip(starts, starts[1:] + [v3lib.month_range(year, month)[1]]))


def part_suffix(part: int, parts: int) -> str:
    """Суффикс части в имени ассета и задания: пусто у целого месяца, `_p1of2` у части."""
    return "" if parts == 1 else f"_p{part}of{parts}"


def asset_id(gas: str, year: int, month: int, part: int = 1, parts: int = 1) -> str:
    return f"{EPISODES}/{gas}_{year}_{month:02d}{part_suffix(part, parts)}"


# имя ассета (и описание задания без префикса): NO2_2021_07 — целый месяц, NO2_2021_07_p1of2 — часть
_NAME_RE = re.compile(r"^([A-Z0-9]+)_(\d{4})_(\d{2})(?:_p(\d+)of(\d+))?$")


def parse_name(name: str) -> tuple[str, int, int, int, int] | None:
    """(газ, год, месяц, часть, частей) по имени; целый месяц — часть 1 из 1, чужое имя — None."""
    mt = _NAME_RE.match(name)
    if not mt:
        return None
    g, y, m, k, n = mt.groups()
    return g, int(y), int(m), int(k or 1), int(n or 1)


def existing_assets() -> set:
    """Ассеты эпизодов как (газ, год, месяц, часть, частей)."""
    try:
        lst = ee.data.listAssets({"parent": EPISODES}).get("assets", [])
    except Exception:
        return set()
    return {k for k in (parse_name(a["name"].rsplit("/", 1)[-1]) for a in lst) if k is not None}


def complete_splits(have: set, gas: str, year: int, month: int) -> list[int]:
    """Числа частей N, при которых у месяца есть все N ассетов частей (по возрастанию)."""
    split: dict[int, set] = {}
    for g, y, m, k, n in have:
        if (g, y, m) == (gas, year, month) and n > 1:
            split.setdefault(n, set()).add(k)
    return sorted(n for n, ks in split.items() if ks == set(range(1, n + 1)))


def ready_months(have: set) -> set:
    """Готовые месяцы (газ, год, месяц): есть целый ассет или все N частей одного разбиения."""
    months = {k[:3] for k in have}
    return {gm for gm in months if (*gm, 1, 1) in have or complete_splits(have, *gm)}


def existing_months() -> set:
    return ready_months(existing_assets())


# ключи, которые определяют происхождение таблицы: у готового ассета их не перезаписывают
PROVENANCE_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "criterion", "window_km",
                   "tile_scale", "windows_hash", "stat_region", "scale_stat_m", "product_scale_m", "min_valid",
                   "vm_source", "segmentation_hash")


def windows_tag(gas: str) -> str:
    """Метка окон в описании задания (слои новее 3.3.0): подхватывается только задание тех же окон
    (ревью Астры 2026-09-30, A-P0-6)."""
    return "" if v3lib.ALGORITHM_VERSION == "3.3.0" else f"_w{current_windows_hash(gas)[:6]}"


def split_desc(desc: str) -> tuple[tuple | None, str]:
    """Описание задания -> (единица очереди, метка окон). Чужое имя -> (None, метка)."""
    name = desc[len(DESC_PREFIX):]
    mt = re.search(r"_w[0-9a-f]{6}$", name)
    tag = mt.group(0) if mt else ""
    return parse_name(name[:len(name) - len(tag)] if tag else name), tag


def patch_properties(gas: str, year: int, month: int, props: dict, part: int = 1, parts: int = 1,
                     aid: str | None = None) -> bool:
    """Досылает свойства, если экспорт таблицы их не перенёс: без них строки без происхождения.

    aid: явный ассет (заплатка индекса аэрозоля); по умолчанию ассет месяца или его части.
    Дописываются только отсутствующие свойства; если у ассета уже стоит другое значение ключа
    происхождения, ассет не перемаркируется и возвращается False (ревью Астры 2026-09-30, A-P0-6).
    """
    aid = aid or asset_id(gas, year, month, part, parts)
    try:
        have = ee.data.getAsset(aid).get("properties") or {}
    except Exception as e:
        print(f"  свойства {aid}: ассет не читается ({str(e)[:80]})", flush=True)
        return False
    conflict = sorted(k for k in PROVENANCE_KEYS if k in have and k in props and have[k] != props[k])
    if conflict:
        print(f"  свойства {aid}: КОНФЛИКТ происхождения {conflict}, ассет не перемаркирован", flush=True)
        return False
    missing = {k: v for k, v in props.items() if k not in have}
    if missing:
        ee.data.updateAsset(aid, {"properties": {**have, **missing}}, ["properties"])
        print(f"  свойства {aid}: дописано {len(missing)}", flush=True)
    return True


def table_desc(gas: str, year: int, month: int, part: int = 1, parts: int = 1, vm: bool = False) -> str:
    """Описание задания таблицы: NO2_2021_07[_p1of2][_vm]_w<окна>. Метка `_vm` (v_m из ассетов) не
    разбирается split_desc, поэтому обычная очередь такое задание не подхватит и наоборот."""
    return f"{DESC_PREFIX}{gas}_{year}_{month:02d}{part_suffix(part, parts)}{VM_TAG if vm else ''}{windows_tag(gas)}"


def start_export(gas: str, year: int, month: int, windows: ee.FeatureCollection, win_geom: ee.Geometry,
                 clean_prod: ee.Image, stat_region: ee.Geometry, props: dict,
                 part: int = 1, parts: int = 1, vm: dict | None = None) -> tuple[str, str]:
    coll = None
    if parts > 1:
        # часть месяца — пролёты своего интервала дат; уровень v_m month_collection по-прежнему
        # строит по всему месяцу, поэтому строки те же, что дал бы целый месяц
        d0, d1 = part_ranges(year, month, parts)[part - 1]
        coll = v3lib.gated_collection(gas, year, month).filterBounds(win_geom).filterDate(d0, d1)
    fc = month_collection(gas, year, month, windows, win_geom, clean_prod, stat_region, coll=coll, vm=vm).set(props)
    desc = table_desc(gas, year, month, part, parts, vm is not None)
    task = ee.batch.Export.table.toAsset(collection=fc, description=desc,
                                         assetId=asset_id(gas, year, month, part, parts))
    task.start()
    return task.id, desc


def active_tasks() -> dict:
    """description -> (id, state) для заданий эпизодов, которые ещё не завершены."""
    out = {}
    for t in ee.data.getTaskList():
        d = t.get("description", "")
        if d.startswith(DESC_PREFIX) and t.get("state") in ("READY", "RUNNING"):
            out[d] = (t["id"], t["state"])
    return out


# ---------------------------------------------------------------- заплатка индекса аэрозоля (WP8)

# имя ассета-заплатки: SO2_2024_06_aai; parse_name его не разбирает, поэтому основная очередь,
# episodes_fetch и existing_assets заплатки не видят, а здесь не видны основные таблицы
_AAI_NAME_RE = re.compile(r"^([A-Z0-9]+)_(\d{4})_(\d{2})" + AAI_PATCH_SUFFIX + r"$")


def aai_patch_asset_id(gas: str, year: int, month: int) -> str:
    """Ассет-заплатка индекса аэрозоля месяца `{gas}_{yyyy}_{mm}_aai` в папке основных таблиц."""
    return asset_id(gas, year, month) + AAI_PATCH_SUFFIX


def aai_patch_desc(gas: str, year: int, month: int) -> str:
    """Описание задания заплатки (по нему очередь подхватывает уже идущее задание)."""
    return f"{DESC_PREFIX}{gas}_{year}_{month:02d}{AAI_PATCH_SUFFIX}{windows_tag(gas)}"


def existing_aai_patches() -> set:
    """Готовые заплатки как (газ, год, месяц). Ошибка чтения папки не глотается: без списка
    очередь запустила бы заново уже посчитанные месяцы."""
    out = set()
    for a in ee.data.listAssets({"parent": EPISODES}).get("assets", []):
        mt = _AAI_NAME_RE.match(a["name"].rsplit("/", 1)[-1])
        if mt:
            out.add((mt.group(1), int(mt.group(2)), int(mt.group(3))))
    return out


def _aai_probe() -> ModuleType:
    """Модуль пробы WP8 (перепись следов гранул и класс следа). Импорт ленивый: проба сама
    импортирует этот модуль и episodes_enrich, основной очереди она не нужна."""
    import episodes_aai_probe  # noqa: PLC0415
    return episodes_aai_probe


def polar_orbits(gas: str, year: int, month: int) -> list[str]:
    """system:index гранул месяца с «полярным» следом: критерий пробы WP8 без изменений.

    `episodes_aai_probe.census_month` читает `system:footprint` всех гранул продукта газа за месяц,
    `_fp_class` относит след к «полярным», если он не «весь мир» и его вершина севернее POLE_LAT
    (89° с.ш.). По пробе признак строгий: у всех таких пролётов индекс пуст целиком, у прочих нет.
    """
    probe = _aai_probe()
    return sorted(p["index"] for p in probe.census_month(gas, year, month) if p["fp_class"] == "polar")


def main_table_assets(have: set, gas: str, year: int, month: int) -> list[str]:
    """Ассеты основной таблицы месяца: целый или все части наименьшего полного разбиения; [], если таблицы нет."""
    if (gas, year, month, 1, 1) in have:
        return [asset_id(gas, year, month)]
    splits = complete_splits(have, gas, year, month)
    if not splits:
        return []
    return [asset_id(gas, year, month, k, splits[0]) for k in range(1, splits[0] + 1)]


def provenance_mismatch(expected: dict, got: dict, keys: tuple = AAI_PATCH_MATCH_KEYS) -> list[str]:
    """Ключи происхождения, по которым `got` расходится с `expected` (пустой список, если совпадают).

    Числа сравниваются как float: GEE законно отдаёт 25 и 25.0; отсутствие ключа тоже расхождение.
    """
    bad = []
    for k in keys:
        if k not in expected or k not in got:
            bad.append(f"{k}: нет ключа ({'в образце' if k not in expected else 'в сверяемом'})")
            continue
        a, b = expected[k], got[k]
        num = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (a, b))
        if (float(a) != float(b)) if num else (a != b):
            bad.append(f"{k}: {b!r} вместо {a!r}")
    return bad


def aai_patch_properties(gas: str, year: int, month: int, prov: dict, chash: str, stat_mode: str,
                         patch_of: list[str], n_orbits: int) -> dict:
    """Свойства ассета-заплатки: происхождение как у основной таблицы (`asset_properties`) плюс
    описание заплатки. run_id: run_id месяца с суффиксом `_aai`: это отдельный расчёт той же
    конфигурации."""
    props = asset_properties(gas, year, month, prov, chash, stat_mode)
    props.update({
        "run_id": props["run_id"] + AAI_PATCH_SUFFIX,
        "patch_of": ",".join(patch_of),   # основная таблица; у месяца из частей все части через запятую
        "patch_columns": "aai_max_over",  # что заменяет заплатка
        "patch_key": "source_id,orbit",
        "patch_check": "n_over",          # столбец сверки строки с основной таблицей
        "patch_orbit_filter": "polar_footprint",
        "patch_pole_lat": _aai_probe().POLE_LAT,
        "patch_orbits": n_orbits,         # гранул месяца с «полярным» следом (до filterBounds по окнам)
        "patch_reason": "unmask sameFootprint=False, commit ce63fed (WP8, docs/v3/episodes/so2_aai_probe.md)",
    })
    return props


def aai_patch_collection(gas: str, year: int, month: int, windows: ee.FeatureCollection, win_geom: ee.Geometry,
                         clean_prod: ee.Image, stat_region: ee.Geometry, orbits: list[str]) -> ee.FeatureCollection:
    """Строки заплатки: строки основной таблицы тех же пролётов, только столбцы AAI_PATCH_COLUMNS.

    Строку строит тот же `month_collection` (уровень v_m по всему месяцу, s и c по пролёту), что и
    основную таблицу, отличается только набор пролётов, поэтому `n_over` совпадает по построению.
    """
    coll = (v3lib.gated_collection(gas, year, month).filterBounds(win_geom)
            .filter(ee.Filter.inList("system:index", orbits)))
    fc = month_collection(gas, year, month, windows, win_geom, clean_prod, stat_region, coll=coll)
    return fc.select(AAI_PATCH_COLUMNS)  # геометрия-точка остаётся: без неё экспорт в ассет не пишет


def start_aai_patch(gas: str, year: int, month: int, windows: ee.FeatureCollection, win_geom: ee.Geometry,
                    clean_prod: ee.Image, stat_region: ee.Geometry, orbits: list[str],
                    props: dict) -> tuple[str, str]:
    fc = aai_patch_collection(gas, year, month, windows, win_geom, clean_prod, stat_region, orbits).set(props)
    desc = aai_patch_desc(gas, year, month)
    task = ee.batch.Export.table.toAsset(collection=fc, description=desc,
                                         assetId=aai_patch_asset_id(gas, year, month))
    task.start()
    return task.id, desc


def aai_patch(args: argparse.Namespace, gases: list[str], months: list[tuple[int, int]]) -> int:
    """Режим --aai-patch: очередь заплаток индекса аэрозоля (решение архитектора 2026-09-26, п. 1).

    До запуска по каждому месяцу: заплатки ещё нет; основная таблица есть (целиком или частями);
    её свойства происхождения совпадают с текущими (слои, каталог, критерий, tileScale и др.,
    AAI_PATCH_MATCH_KEYS); пролёты с «полярным» следом есть. Месяц без таких пролётов
    пропускается, месяц без основной таблицы или с расхождением происхождения идёт в отказ.
    """
    clean_prod = v3lib.clean_mask(from_asset=True).eq(1)
    wins = {g: source_windows(g) for g in gases}
    prov = {g: layers_provenance(g) for g in gases}
    stat_region = stat_geometry(args.stat_region, wins[gases[0]][1])
    print("заплатки индекса аэрозоля | params_hash слоёв:", {g: p["params_hash"][:8] for g, p in prov.items()},
          "| catalog_hash:", {g: wins[g][2][:8] for g in gases}, "| критерий:", CRITERION,
          "| tileScale:", TILE_SCALE, flush=True)
    have = existing_assets()
    patches = existing_aai_patches()
    state = {"started": time.strftime("%Y-%m-%d %H:%M"), "mode": "aai-patch", "criterion": CRITERION,
             "tile_scale": TILE_SCALE, "params_hash": {g: p["params_hash"] for g, p in prov.items()},
             "catalog_hash": {g: wins[g][2] for g in gases}, "months": {},
             "done": [], "failed": [], "skipped": [], "retries": {}}
    pending: list[tuple] = []  # (газ, год, месяц, пролёты, свойства)
    for g in gases:
        for y, m in months:
            label = f"{g} {y}-{m:02d}"
            if (g, y, m) in patches:
                print(f"{label}: заплатка уже есть, пропуск", flush=True)
                state["skipped"].append([g, y, m, "patch exists"])
                continue
            main_assets = main_table_assets(have, g, y, m)
            if not main_assets:
                print(f"{label}: ОТКАЗ: основной таблицы нет", flush=True)
                state["failed"].append([g, y, m, "no main table"])
                continue
            props = aai_patch_properties(g, y, m, prov[g], wins[g][2], args.stat_region, main_assets, 0)
            bad = [f"{a.rsplit('/', 1)[-1]} {b}" for a in main_assets
                   for b in provenance_mismatch(ee.data.getAsset(a).get("properties") or {}, props)]
            if bad:
                print(f"{label}: ОТКАЗ: происхождение расходится с основной таблицей: {'; '.join(bad)}", flush=True)
                state["failed"].append([g, y, m, "provenance mismatch: " + "; ".join(bad)])
                continue
            orbits = polar_orbits(g, y, m)
            state["months"][label] = {"main": main_assets, "polar_orbits": len(orbits)}
            if not orbits:
                print(f"{label}: пролётов с «полярным» следом нет, пропуск", flush=True)
                state["skipped"].append([g, y, m, "no polar orbits"])
                continue
            props["patch_orbits"] = len(orbits)
            print(f"{label}: основная таблица {', '.join(a.rsplit('/', 1)[-1] for a in main_assets)}, "
                  f"гранул с «полярным» следом {len(orbits)}", flush=True)
            pending.append((g, y, m, orbits, props))
    if args.dry_run:
        print(f"dry-run: заданий {len(pending)}, отказов {len(state['failed'])}, "
              f"пропущено {len(state['skipped'])}", flush=True)
        return 1 if state["failed"] else 0
    ensure_assets()
    OUT.mkdir(parents=True, exist_ok=True)
    running: dict = {}  # desc -> (единица очереди, task_id)
    active = active_tasks()
    for unit in list(pending):
        desc = aai_patch_desc(*unit[:3])
        if desc in active:
            running[desc] = (unit, active[desc][0])
            pending.remove(unit)
            print(f"подхвачено идущее задание {desc} ({active[desc][1]})", flush=True)
    started = 0
    while pending or running:
        while pending and len(running) < args.parallel and (not args.limit or started < args.limit):
            unit = pending.pop(0)
            g, y, m, orbits, props = unit
            tid, desc = start_aai_patch(g, y, m, wins[g][0], wins[g][1], clean_prod, stat_region, orbits, props)
            running[desc] = (unit, tid)
            started += 1
            print(f"запущено {desc} ({tid}) в {time.strftime('%H:%M:%S')}", flush=True)
        if args.limit and started >= args.limit and not running:
            break
        time.sleep(args.poll)
        ids = {v[1] for v in running.values()}
        states = {t["id"]: t for t in ee.data.getTaskList() if t["id"] in ids}
        for desc, (unit, tid) in list(running.items()):
            g, y, m, _, props = unit
            st = states.get(tid, {}).get("state")
            if st == "COMPLETED":
                running.pop(desc)
                if patch_properties(g, y, m, props, aid=aai_patch_asset_id(g, y, m)):
                    state["done"].append([g, y, m])
                    print(f"готово {desc} в {time.strftime('%H:%M:%S')}", flush=True)
                else:  # конфликт происхождения свойств: заплатка не принимается (проверка Астры, п. 5)
                    state["failed"].append([g, y, m, "конфликт происхождения свойств ассета"])
                    print(f"ОШИБКА {desc}: конфликт происхождения свойств ассета; отказ", flush=True)
            elif st in ("FAILED", "CANCELLED"):
                running.pop(desc)
                msg = states.get(tid, {}).get("error_message", "")[:160]
                n = state["retries"].get(desc, 0)
                if n < RETRY_MAX:
                    state["retries"][desc] = n + 1
                    pending.insert(0, unit)
                    print(f"ОШИБКА {desc}: {msg}; повтор", flush=True)
                else:
                    state["failed"].append([g, y, m, msg])
                    print(f"ОШИБКА {desc}: {msg}; отказ", flush=True)
        state["running"] = list(running.keys())
        state["pending"] = len(pending)
        STATE_AAI.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    state["running"], state["pending"] = list(running.keys()), len(pending)
    STATE_AAI.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    # незапущенное из-за --limit и повторы, до которых не дошла очередь, это не успех
    print(f"итог заплаток: готово {len(state['done'])}, отказов {len(state['failed'])}, "
          f"пропущено {len(state['skipped'])}, в очереди осталось {len(pending)}", flush=True)
    return 0 if not state["failed"] and not pending else 1


# ---------------------------------------------------------------- уровень v_m из ассетов-композитов

# имя ассета композита: vm_NO2_2019_07_stat; parse_name и _AAI_NAME_RE его не разбирают, поэтому
# очереди таблиц и заплаток, episodes_fetch и existing_assets ассеты композита не видят
_VM_NAME_RE = re.compile(r"^vm_([A-Z0-9]+)_(\d{4})_(\d{2})_(" + "|".join(VM_GRIDS) + r")$")


def vm_asset_id(gas: str, year: int, month: int, grid: str) -> str:
    """Ассет композита месяца на сетке grid (`stat` или `win`) в папке таблиц."""
    if grid not in VM_GRIDS:
        raise SystemExit(f"неизвестная сетка композита: {grid}")
    return f"{EPISODES}/vm_{gas}_{year}_{month:02d}_{grid}"


def parse_vm_name(name: str) -> tuple[str, int, int, str] | None:
    """(газ, год, месяц, сетка) по имени ассета композита; чужое имя: None."""
    mt = _VM_NAME_RE.match(name)
    return None if mt is None else (mt.group(1), int(mt.group(2)), int(mt.group(3)), mt.group(4))


def vm_desc(gas: str, year: int, month: int, grid: str) -> str:
    """Описание задания композита (по нему очередь подхватывает уже идущее задание)."""
    return f"{VM_DESC_PREFIX}{gas}_{year}_{month:02d}_{grid}{windows_tag(gas)}"


def vm_properties(gas: str, year: int, month: int, grid: str, prov: dict, stat_mode: str) -> dict:
    """Свойства ассета композита (CLAUDE.md §3.3): происхождение слоёв, сетка, способ расчёта.

    У сетки stat ещё область статистики, у win подпись окон: ассет покрывает окна этого каталога."""
    crs, scale = VM_GRIDS[grid]
    props = {
        "gas": gas, "year": year, "month": month, "grid": grid,
        "params_hash": prov["params_hash"], "config_id": prov["config_id"],
        "algorithm_version": prov["algorithm_version"],
        "crs": crs, "scale": scale, "composite": VM_COMPOSITE, "bands": ",".join(VM_BANDS), "dtype": "double",
        "units": "umol/m2", "margin_m": VM_MARGIN_M,
        "run_id": f"{prov['config_id']}_vm_{gas}_{year}-{month:02d}_{grid}_{prov['params_hash'][:8]}",
        "build_date": time.strftime("%Y-%m-%d"),
    }
    if grid == "stat":
        props["stat_region"] = stat_mode
    else:
        props.update({"windows_hash": current_windows_hash(gas), "window_km": WINDOW_KM})
    return props


def vm_match_keys(grid: str) -> tuple:
    """Ключи, по которым ассет композита сетки grid обязан совпасть с текущим происхождением."""
    return VM_MATCH_KEYS + VM_GRID_KEYS[grid]


def vm_assets_for_month(gas: str, year: int, month: int, prov: dict, stat_mode: str,
                        get_asset=None) -> tuple[dict | None, list[str]]:
    """Ассеты композита месяца для `--vm-from-assets`: ({'stat': id, 'win': id}, []) или (None, причины).

    Отказ, если какого-то ассета нет или его происхождение (params_hash слоёв, сетка, способ расчёта,
    область статистики или подпись окон) расходится с текущим. get_asset: подмена ee.data.getAsset в тестах.
    """
    get_asset = ee.data.getAsset if get_asset is None else get_asset
    ids, bad = {}, []
    for grid in VM_GRIDS:
        aid = vm_asset_id(gas, year, month, grid)
        try:
            have = get_asset(aid).get("properties") or {}
        except Exception as e:  # ассета нет или папка не читается: месяц не считается
            name = aid.rsplit("/", 1)[-1]
            bad.append(f"{grid}: ассет не читается ({str(e).replace(aid, name)[:100]})")
            continue
        diff = provenance_mismatch(vm_properties(gas, year, month, grid, prov, stat_mode), have, vm_match_keys(grid))
        if diff:
            bad.append(f"{grid}: " + "; ".join(diff))
        ids[grid] = aid
    return (None, bad) if bad else (ids, [])


def vm_level(aid: str) -> ee.Image:
    """Уровень v_m из ассета композита: полоса v под маской observed, как в month_collection на лету."""
    img = ee.Image(aid)
    return img.select("v").updateMask(img.select("observed"))


def vm_image(gas: str, year: int, month: int) -> ee.Image:
    """Композит месяца для ассета: полосы v и observed из v3lib.monthly_composite, double."""
    return v3lib.monthly_composite(gas, year, month).select(VM_BANDS).toDouble()


def vm_win_region(gas: str) -> ee.Geometry:
    """Область ассета сетки окон: поля каталога + WINDOW_KM + VM_MARGIN_M (объединение в EPSG:6931)."""
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    inv = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True).transform
    polys = [shp_transform(fwd, shape(f["geometry"])).buffer(WINDOW_KM * 1000 + VM_MARGIN_M)
             for f in src["features"] if f["properties"]["level"] == "field"]
    # упрощение с допуском 1 км (меньше запаса) только сокращает число вершин оболочки
    return ee.Geometry(mapping(shp_transform(inv, unary_union(polys).simplify(1000))))


def vm_region(gas: str, grid: str, stat_region: ee.Geometry) -> ee.Geometry:
    """Область ассета: область статистики + VM_MARGIN_M (stat) или окна с запасом (win)."""
    return stat_region.buffer(VM_MARGIN_M, 1000) if grid == "stat" else vm_win_region(gas)


def start_vm_export(gas: str, year: int, month: int, grid: str, stat_region: ee.Geometry,
                    props: dict) -> tuple[str, str]:
    """Задание ассета композита: crs и scale как у сокращения своей сетки (без crsTransform: сетка от
    начала координат проекции, как у reduceRegion/reduceRegions с теми же crs и scale)."""
    crs, scale = VM_GRIDS[grid]
    region = vm_region(gas, grid, stat_region)
    desc = vm_desc(gas, year, month, grid)
    task = ee.batch.Export.image.toAsset(
        image=vm_image(gas, year, month).clip(region).set(props), description=desc,
        assetId=vm_asset_id(gas, year, month, grid), region=region, crs=crs, scale=scale,
        maxPixels=int(1e10), pyramidingPolicy={".default": "sample"})
    task.start()
    return task.id, desc


def task_timing(t: dict) -> dict:
    """Время задания по статусу GEE: создано, старт, конец (местное время), минуты счёта, EECU-секунды."""
    def fmt(ms: float | None) -> str | None:
        return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(ms / 1000)) if ms else None
    t0, t1 = t.get("start_timestamp_ms"), t.get("update_timestamp_ms")
    return {"created": fmt(t.get("creation_timestamp_ms")), "started": fmt(t0), "ended": fmt(t1),
            "run_min": round((t1 - t0) / 60000, 1) if t0 and t1 else None,
            "eecu_s": round(float(t.get("batch_eecu_usage_seconds") or 0), 1), "attempt": t.get("attempt")}


def state_file(name: str) -> Path:
    """Файл состояния очереди `export_state_{name}.json`; при --folder с именем папки ассетов в суффиксе,
    чтобы проба не перезаписала состояние основной очереди."""
    if EPISODES == EPISODES_DEFAULT:
        return OUT / f"export_state_{name}.json"
    return OUT / f"export_state_{name}_{EPISODES.rsplit('/', 1)[-1]}.json"


def export_vm(args: argparse.Namespace, gases: list[str], months: list[tuple[int, int]]) -> int:
    """Режим --export-vm: очередь ассетов композита, по два на месяц (сетки stat и win).

    Готовый ассет с тем же происхождением пропускается, с другим идёт в отказ (не перезаписывается).
    """
    wins = {g: source_windows(g) for g in gases}
    prov = {g: layers_provenance(g) for g in gases}
    stat_region = stat_geometry(args.stat_region, wins[gases[0]][1])
    print("ассеты композита v_m | params_hash слоёв:", {g: p["params_hash"][:8] for g, p in prov.items()},
          "| сетки:", {k: f"{c} {s}" for k, (c, s) in VM_GRIDS.items()}, "| папка:", EPISODES, flush=True)
    state_path = state_file("vm_assets")
    state = {"started": time.strftime("%Y-%m-%d %H:%M"), "mode": "export-vm", "folder": EPISODES,
             "params_hash": {g: p["params_hash"] for g, p in prov.items()}, "grids": VM_GRIDS,
             "done": [], "failed": [], "skipped": [], "retries": {}, "timing": {}}
    pending: list[tuple] = []  # ((газ, год, месяц, сетка), свойства)
    for g in gases:
        for y, m in months:
            for grid in VM_GRIDS:
                props = vm_properties(g, y, m, grid, prov[g], args.stat_region)
                aid = vm_asset_id(g, y, m, grid)
                try:
                    have = ee.data.getAsset(aid).get("properties") or {}
                except Exception:
                    have = None
                if have is None:
                    pending.append(((g, y, m, grid), props))
                    continue
                diff = provenance_mismatch(props, have, vm_match_keys(grid))
                if diff:
                    print(f"{aid.rsplit('/', 1)[-1]}: ОТКАЗ: ассет есть, происхождение другое: {'; '.join(diff)}", flush=True)
                    state["failed"].append([g, y, m, grid, "exists with other provenance: " + "; ".join(diff)])
                else:
                    print(f"{aid.rsplit('/', 1)[-1]}: уже есть, пропуск", flush=True)
                    state["skipped"].append([g, y, m, grid])
    print(f"ассетов композита: в очереди {len(pending)}, есть {len(state['skipped'])}, "
          f"отказов {len(state['failed'])}", flush=True)
    if args.dry_run:
        return 1 if state["failed"] else 0
    ensure_assets()
    OUT.mkdir(parents=True, exist_ok=True)
    running: dict = {}  # desc -> (единица очереди, task_id)
    active = {t["description"]: t["id"] for t in ee.data.getTaskList()
              if t.get("description", "").startswith(VM_DESC_PREFIX) and t.get("state") in ("READY", "RUNNING")}
    for unit in list(pending):
        desc = vm_desc(*unit[0])
        if desc in active:
            running[desc] = (unit, active[desc])
            pending.remove(unit)
            print(f"подхвачено идущее задание {desc}", flush=True)
    started = 0
    while pending or running:
        while pending and len(running) < args.parallel and (not args.limit or started < args.limit):
            unit = pending.pop(0)
            (g, y, m, grid), props = unit
            tid, desc = start_vm_export(g, y, m, grid, stat_region, props)
            running[desc] = (unit, tid)
            started += 1
            print(f"запущено {desc} ({tid}) в {time.strftime('%H:%M:%S')}", flush=True)
        if args.limit and started >= args.limit and not running:
            break
        time.sleep(args.poll)
        ids = {v[1] for v in running.values()}
        states = {t["id"]: t for t in ee.data.getTaskList() if t["id"] in ids}
        for desc, (unit, tid) in list(running.items()):
            (g, y, m, grid), props = unit
            st = states.get(tid, {}).get("state")
            if st == "COMPLETED":
                running.pop(desc)
                state["timing"][desc] = task_timing(states[tid])
                if patch_properties(g, y, m, props, aid=vm_asset_id(g, y, m, grid)):
                    state["done"].append([g, y, m, grid])
                    print(f"готово {desc} в {time.strftime('%H:%M:%S')} ({state['timing'][desc]['run_min']} мин, "
                          f"EECU {state['timing'][desc]['eecu_s']} с)", flush=True)
                else:
                    state["failed"].append([g, y, m, grid, "конфликт происхождения свойств ассета"])
                    print(f"ОШИБКА {desc}: конфликт происхождения свойств ассета, отказ", flush=True)
            elif st in ("FAILED", "CANCELLED"):
                running.pop(desc)
                msg = states.get(tid, {}).get("error_message", "")[:160]
                n = state["retries"].get(desc, 0)
                state["timing"][f"{desc}#{n + 1}"] = {**task_timing(states.get(tid, {})), "error": msg}
                if n < RETRY_MAX:
                    state["retries"][desc] = n + 1
                    pending.insert(0, unit)
                    print(f"ОШИБКА {desc}: {msg}; повтор", flush=True)
                else:
                    state["failed"].append([g, y, m, grid, msg])
                    print(f"ОШИБКА {desc}: {msg}; отказ", flush=True)
        state["running"], state["pending"] = list(running.keys()), len(pending)
        state_path.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    state["running"], state["pending"] = list(running.keys()), len(pending)
    state_path.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"VM_DONE: готово {len(state['done'])}, отказов {len(state['failed'])}, "
          f"пропущено {len(state['skipped'])}, в очереди осталось {len(pending)}", flush=True)
    return 0 if not state["failed"] and not pending else 1


# ---------------------------------------------------------------- синхронная проба

def probe(args: argparse.Namespace, y0: int, m0: int, m1: int) -> int:
    """Синхронный расчёт месяца по именованным окнам — сверка с episodes_probe.py."""
    gas = args.gases.split(",")[0]
    names = [s.strip() for s in args.sources.split(",")]
    windows, win_geom, chash = source_windows(gas, names)
    clean_prod = v3lib.clean_mask(from_asset=True).eq(1)
    stat_region = stat_geometry(args.stat_region, win_geom)
    OUT.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    for month in range(m0, m1 + 1):
        base = v3lib.gated_collection(gas, y0, month).filterBounds(win_geom)
        ids = base.aggregate_array("system:index").getInfo()
        print(f"{gas} {y0}-{month:02d}: пролётов в месяце {len(ids)}, "
              f"область статистики {args.stat_region}", flush=True)
        for i in range(0, len(ids), args.chunk):
            t0 = time.time()
            sub = ee.ImageCollection(base.toList(args.chunk, i))
            fc = month_collection(gas, y0, month, windows, win_geom, clean_prod, stat_region, coll=sub)
            got = fc.getInfo()["features"]
            rows += [f["properties"] for f in got]
            print(f"  пролёты {i}–{min(i + args.chunk, len(ids)) - 1}: строк {len(got)}, "
                  f"{time.time() - t0:.0f} с", flush=True)
    out = OUT / f"probe_export_{gas}_{y0}-{m0:02d}_{args.stat_region}.json"
    out.write_text(json.dumps({"config": {"gas": gas, "year": y0, "months": [m0, m1], "sources": names,
                                          "window_km": WINDOW_KM, "t_probe": T_PROBE,
                                          "scale_stat_m": SCALE_STAT_M, "stat_region": args.stat_region,
                                          "catalog_hash": chash, "criterion": CRITERION},
                               "rows": rows}, ensure_ascii=False), encoding="utf-8")
    summarise(rows)
    print("\nзаписано ->", out, flush=True)
    return 0


def summarise(rows: list[dict]) -> None:
    """Сводка распределения a_max по источникам — тот же формат, что в episodes_probe.py."""
    by: dict[str, list] = {}
    for r in rows:
        by.setdefault(r.get("source_name") or r.get("source_id"), []).append(r)
    print(f"\n{'источник':<18}{'пролётов':>9}{'a_max p50':>10}{'p90':>7}{'p99':>7}{'макс':>7}"
          f"{'≥4':>5}{'≥6':>5}{'≥8':>5}{'≥6 и n≥4':>10}", flush=True)
    for name, rs in sorted(by.items(), key=lambda kv: -len(kv[1])):
        a = np.array([r["a_max"] for r in rs if r.get("a_max") is not None], dtype=float)
        n4 = np.array([r.get("n_over") or 0 for r in rs if r.get("a_max") is not None], dtype=float)
        if a.size == 0:
            continue
        print(f"{str(name)[:18]:<18}{a.size:>9}{np.percentile(a, 50):>10.2f}{np.percentile(a, 90):>7.2f}"
              f"{np.percentile(a, 99):>7.2f}{a.max():>7.2f}{(a >= 4).sum():>5}{(a >= 6).sum():>5}"
              f"{(a >= 8).sum():>5}{((a >= 6) & (n4 >= 4)).sum():>10}", flush=True)


# ---------------------------------------------------------------- очередь заданий

def parse_months_list(text: str) -> list[tuple[int, int]]:
    """'2019-07,2022-07' -> [(2019, 7), (2022, 7)]: по времени, без повторов."""
    out = set()
    for item in (s.strip() for s in text.split(",")):
        if not item:
            continue
        mt = re.fullmatch(r"(\d{4})-(\d{2})", item)
        if not mt or not 1 <= int(mt.group(2)) <= 12:
            raise SystemExit(f"--months-list: ожидается YYYY-MM, получено {item!r}")
        out.add((int(mt.group(1)), int(mt.group(2))))
    return sorted(out)


def state_entry(key: tuple) -> list:
    """Запись в файле состояния: [газ, год, месяц] у целого месяца (как раньше), с частью — [.., k, N]."""
    return list(key[:3]) if key[4] == 1 else list(key)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gases", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--months", default="1-12")
    ap.add_argument("--months-list", default="",
                    help="явный список месяцев YYYY-MM через запятую (внутри --years/--months) вместо всей сетки")
    ap.add_argument("--parts", type=int, default=1,
                    help="делить месяц на N интервалов дат, задание и ассет _p{k}of{N} на часть (1 — целый месяц)")
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--poll", type=int, default=90)
    ap.add_argument("--limit", type=int, default=0, help="запустить не больше N новых заданий (0 — без предела)")
    ap.add_argument("--stat-region", default="area", choices=("area", "win300"))
    ap.add_argument("--tile-scale", type=int, default=4, help="tileScale редукции шума; не нейтрален (16 меняет s, c, n_clean) — упавшие по памяти месяцы лучше --parts")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--probe", action="store_true", help="синхронный расчёт по --sources без экспорта")
    ap.add_argument("--sources", default="Омск,Сургут")
    ap.add_argument("--chunk", type=int, default=10, help="пролётов на один getInfo в режиме --probe")
    ap.add_argument("--aai-patch", action="store_true",
                    help="заплатки индекса аэрозоля {gas}_{yyyy}_{mm}_aai по пролётам с «полярным» следом (WP8)")
    ap.add_argument("--export-vm", action="store_true",
                    help="ассеты композита v_m месяца vm_{gas}_{yyyy}_{mm}_stat и _win (сетки двух сокращений таблицы)")
    ap.add_argument("--vm-from-assets", action="store_true",
                    help="таблицы с уровнем v_m из ассетов композита (отказ, если их нет или происхождение другое)")
    ap.add_argument("--folder", default="",
                    help="папка ассетов внутри RuPlumeScan/v3 вместо папки эпизодов версии слоёв (пробы)")
    args = ap.parse_args()
    global TILE_SCALE, EPISODES
    TILE_SCALE = args.tile_scale
    if args.folder:
        if not re.fullmatch(r"[A-Za-z0-9_]+", args.folder):
            raise SystemExit(f"--folder: ожидается имя папки внутри {FOLDER}, получено {args.folder!r}")
        EPISODES = f"{FOLDER}/{args.folder}"
    if args.export_vm and (args.vm_from_assets or args.aai_patch or args.probe or args.parts != 1):
        raise SystemExit("--export-vm пишет только ассеты композита: с --vm-from-assets, --aai-patch, --probe, "
                         "--parts не сочетается")
    if args.vm_from_assets and (args.aai_patch or args.probe):
        raise SystemExit("--vm-from-assets: только очередь таблиц (без --aai-patch и --probe)")
    y0, y1 = (int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    m0, m1 = (int(x) for x in args.months.split("-")) if "-" in args.months else (int(args.months),) * 2
    gases = args.gases.split(",")
    if args.probe:
        return probe(args, y0, m0, m1)

    months = [(y, m) for y in range(y0, y1 + 1) for m in range(m0, m1 + 1)]
    if args.months_list:
        listed = parse_months_list(args.months_list)
        outside = [f"{y}-{m:02d}" for y, m in listed if (y, m) not in months]
        if outside:
            raise SystemExit(f"--months-list вне --years {args.years} / --months {args.months}: {', '.join(outside)}")
        months = listed
    if args.aai_patch:
        if args.parts != 1:
            raise SystemExit("--aai-patch считает месяц одним заданием: --parts с ним не сочетается")
        return aai_patch(args, gases, months)
    if args.export_vm:
        return export_vm(args, gases, months)
    for y, m in months:
        part_ranges(y, m, args.parts)  # проверка --parts до обращений к GEE
    todo = [(g, y, m) for g in gases for y, m in months]
    clean_prod = v3lib.clean_mask(from_asset=True).eq(1)
    wins = {g: source_windows(g) for g in gases}
    prov = {g: layers_provenance(g) for g in gases}
    stat_region = stat_geometry(args.stat_region, wins[gases[0]][1])
    print("params_hash слоёв:", {g: p["params_hash"][:8] for g, p in prov.items()},
          "| catalog_hash:", {g: wins[g][2][:8] for g in gases},
          "| критерий:", CRITERION, flush=True)
    print("окон источников:", {g: wins[g][0].size().getInfo() for g in gases}, flush=True)
    # --vm-from-assets: месяц считается, только если оба ассета композита есть и их происхождение текущее
    vm_ids: dict = {}
    vm_failed: list = []
    if args.vm_from_assets:
        for g, y, m in todo:
            ids, bad = vm_assets_for_month(g, y, m, prov[g], args.stat_region)
            if ids is None:
                print(f"{g} {y}-{m:02d}: ОТКАЗ: ассеты композита не годятся: {'; '.join(bad)}", flush=True)
                vm_failed.append([g, y, m, "vm assets: " + "; ".join(bad)])
                continue
            vm_ids[(g, y, m)] = ids
            print(f"{g} {y}-{m:02d}: v_m из {ids['stat'].rsplit('/', 1)[-1]} и {ids['win'].rsplit('/', 1)[-1]}",
                  flush=True)
        todo = [t for t in todo if t in vm_ids]
    if args.dry_run:
        print("dry-run: заданий", len(todo) * args.parts, flush=True)
        if args.parts > 1:
            for g, y, m in todo:
                print(f"  {g} {y}-{m:02d}:", ", ".join(
                    f"p{k}of{args.parts} [{d0}, {d1})" for k, (d0, d1) in enumerate(part_ranges(y, m, args.parts), 1)),
                    flush=True)
        return 1 if vm_failed else 0
    ensure_assets()
    have = existing_assets()
    check_existing_windows(have, gases)  # готовые таблицы других окон не пропускаются как готовые
    done = ready_months(have)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.vm_from_assets:
        state_path = state_file("vm")
    elif EPISODES != EPISODES_DEFAULT:
        state_path = state_file("parts" if args.parts > 1 else "main")
    else:
        state_path = STATE_PARTS if args.parts > 1 else STATE
    state = {"started": time.strftime("%Y-%m-%d %H:%M"), "criterion": CRITERION,
             "params_hash": {g: p["params_hash"] for g, p in prov.items()},
             "catalog_hash": {g: wins[g][2] for g in gases},
             "done": [], "failed": list(vm_failed), "retries": {}, "timing": {}}
    if args.parts > 1:
        state["parts"] = args.parts
    if args.vm_from_assets:
        state.update({"vm_source": VM_SOURCE_ASSET, "folder": EPISODES,
                      "vm_assets": {f"{g} {y}-{m:02d}": ids for (g, y, m), ids in vm_ids.items()}})
    # единица очереди — (газ, год, месяц, часть, частей); целый месяц — часть 1 из 1. Часть не
    # ставится, если месяц уже готов (целиком или другим полным разбиением) или её ассет уже есть
    units = [(g, y, m, k, args.parts) for g, y, m in todo for k in range(1, args.parts + 1)]
    pending = [u for u in units if u[:3] not in done and u not in have]
    if args.parts > 1:
        print(f"частей: всего {len(units)} ({len(todo)} мес. × {args.parts}), уже есть {len(units) - len(pending)}, "
              f"в очереди {len(pending)}", flush=True)
    else:
        print(f"всего {len(todo)}, уже есть {len(todo) - len(pending)}, в очереди {len(pending)}", flush=True)
    running: dict = {}  # desc -> (единица очереди, task_id)
    for d, (tid, st) in active_tasks().items():
        if args.vm_from_assets:
            # задание таблицы по ассетам композита подхватывается только по точному описанию (метка _vm)
            key = next((u for u in pending if table_desc(*u, vm=True) == d), None)
            if key is None:
                continue
        else:
            key, tag = split_desc(d)  # NO2_2021_07 или NO2_2021_07_p1of2, у новых версий ещё _w<окна>
            if key is not None and key in pending and tag != windows_tag(key[0]):
                print(f"задание {d} посчитано для других окон, не подхватывается", flush=True)
                continue
        if key in pending:
            running[d] = (key, tid)
            pending.remove(key)
            print(f"подхвачено идущее задание {d} ({st})", flush=True)
    started = 0
    while pending or running:
        while pending and len(running) < args.parallel and (not args.limit or started < args.limit):
            key = pending.pop(0)
            g, y, m, part, parts = key
            vm = vm_ids.get((g, y, m))  # None в обычном пути
            props = asset_properties(g, y, m, prov[g], wins[g][2], args.stat_region, part, parts, vm)
            tid, desc = start_export(g, y, m, wins[g][0], wins[g][1], clean_prod, stat_region, props, part, parts, vm)
            running[desc] = (key, tid)
            started += 1
            print(f"запущено {desc} ({tid}) в {time.strftime('%H:%M:%S')}", flush=True)
        if args.limit and started >= args.limit and not running:
            break
        time.sleep(args.poll)
        ids = {v[1] for v in running.values()}
        states = {t["id"]: t for t in ee.data.getTaskList() if t["id"] in ids}
        for desc, (key, tid) in list(running.items()):
            g, y, m, part, parts = key
            st = states.get(tid, {}).get("state")
            if st == "COMPLETED":
                running.pop(desc)
                state["timing"][desc] = task_timing(states[tid])
                if patch_properties(g, y, m, asset_properties(g, y, m, prov[g], wins[g][2], args.stat_region, part, parts,
                                                              vm_ids.get((g, y, m))),
                                    part, parts):
                    state["done"].append(state_entry(key))
                    print(f"готово {desc} в {time.strftime('%H:%M:%S')} ({state['timing'][desc]['run_min']} мин, "
                          f"EECU {state['timing'][desc]['eecu_s']} с)", flush=True)
                else:
                    state["failed"].append(state_entry(key) + ["конфликт происхождения свойств ассета"])
                    print(f"ОШИБКА {desc}: конфликт происхождения свойств ассета, отказ", flush=True)
            elif st in ("FAILED", "CANCELLED"):
                running.pop(desc)
                msg = states.get(tid, {}).get("error_message", "")[:160]
                n = state["retries"].get(desc, 0)
                state["timing"][f"{desc}#{n + 1}"] = {**task_timing(states.get(tid, {})), "error": msg}
                if n < RETRY_MAX:
                    state["retries"][desc] = n + 1
                    pending.insert(0, key)
                    print(f"ОШИБКА {desc}: {msg} — повтор", flush=True)
                else:
                    state["failed"].append(state_entry(key) + [msg])
                    print(f"ОШИБКА {desc}: {msg} — отказ", flush=True)
        state["running"] = list(running.keys())
        state["pending"] = len(pending)
        state_path.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
        if args.limit and started >= args.limit and not running:
            print(f"достигнут предел --limit {args.limit}", flush=True)
            break
    # незапущенное из-за --limit и повторы, до которых не дошла очередь, — это не успех
    print(f"DONE: готово {len(state['done'])}, отказов {len(state['failed'])}, "
          f"в очереди осталось {len(pending)}", flush=True)
    return 0 if not state["failed"] and not pending else 1


if __name__ == "__main__":
    sys.exit(main())
