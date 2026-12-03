"""Калибровка порога эпизодов NO₂/SO₂ по таблицам «источник × пролёт»: задача 2.2 change
no2-so2-episodes.

Что считается. Таблицы `episodes_export.py` дают на каждую пару (окно источника, пролёт) готовую
сводку нормированной аномалии `a` по окну: `a_max`, `a_min`, числа и суммы пикселей выше `+T_PROBE`
и ниже `−T_PROBE`, интеграл `d_sum` по валидным пикселям окна, покрытие `n_valid / n_window`,
индекс поглощающего аэрозоля `aai_max_over`. Из этих столбцов (без GEE) считаются четыре меры
строки и их отрицательные двойники, каждая нормируется по распределению самого источника, после
чего перебирается правило «кандидат в эпизоды» и для каждой комбинации порогов считаются число
кандидатов, экстраполяция на 2019-2025, отрицательный контроль и флаг аэрозоля.

Меры строки (design.md §1-2, приёмка WP1: масштаб по чистым ячейкам области не режет, потому что
у источника собственная изменчивость пролёт-к-пролёту много больше фоновой, а дымные дни поднимают
всё окно):

- `m1 = a_max`: пик окна, как в пробе; двойник `−a_min`;
- `m2 = d_sum / n_valid`: средняя по окну добавка к устойчивому уровню, µmol/m²; устойчива к
  сносу шлейфа ветром, потому что интеграл не зависит от того, куда сместился максимум;
  двойник `−m2`;
- `m3 = n_over / n_valid`: доля окна выше `T_PROBE` (компактность); у шлейфа малая, у сдвига
  всего поля (дым, перенос) большая; двойник `n_under / n_valid`. Мера не нормируется и входит в
  правило как ограничение сверху;
- `m4 = d_over_sum / n_over`: средняя интенсивность пикселей выше порога, µmol/m²; определена
  только при `n_over > 0`; двойник `−d_under_sum / n_under`.

Нормировка: `z_src(x) = (x − med_src(x)) / (1,4826 · MAD_src(x))`, медиана и MAD по пролётам того
же источника внутри выборки, только по строкам с покрытием `n_valid ≥ COVERAGE · n_window` (иначе
доля покрытия искажает интеграл `m2`). Порог покрытия и минимальное число строк источника:
параметры, чувствительность к покрытию показана в отчёте.

Правило кандидата: `z_src(m) ≥ Z` при `m3 ≤ C` и, опционально, `a_max ≥ A`. Отрицательный
контроль: то же правило на отрицательных двойниках; доля ложных = отрицательных / положительных.
Норильск (`position = external_reference`) считается отдельным списком и в квоту 30-100 эпизодов
на газ не входит. Флаг аэрозоля строки даёт `aerosol_from_table` (True / False / None): строки с
флагом считаются отдельно, основа калибровки: строки без флага аэрозоля (design.md §3), а строки с
неизвестным индексом (−999 при `n_over > 0` или пустая ячейка) не входят ни в одну из двух групп.

Нормировка пролёта (решение архитектора 2026-09-26, п. 2): строки с `n_clean < --min-clean` (по
умолчанию 1000) снимаются до z и правила (`drop_low_clean`), число снятых строк по месяцам идёт в
отчёт; `--min-clean 0` даёт прежнее поведение, отрицательный порог отвергается. Индекс
аэрозоля (п. 1): заплатка `rows_{gas}_YYYY_MM.aai_patch.csv` рядом с месячной таблицей
заполняет пустые `aai_max_over` при загрузке (`apply_aai_patch`, сверка `n_over` каждой строки
и уже заполненных ячеек).

Экстраполяция на 84 месяца 2019-2025 по наблюдённым месяцам выборки, без догадок о ненаблюдённых:
нижняя оценка: наблюдённые месяцы повторяются семь лет (×7 / число наблюдённых лет), верхняя:
каждый месяц периода ведёт себя как наблюдённые (×84 / число наблюдённых месяцев). При полном годе
оценки совпадают.

Вход: docs/v3/episodes/rows_{gas}_{yyyy}_{mm}.csv (или склейка rows_{gas}_{y0}-{y1}.csv),
docs/v3/catalog/sources_{gas}_2019-2025.geojson (полигоны окон для сверки с событиями),
docs/v3/episodes/expected_events.json (перечень ожиданий, не истина).
Выход: docs/v3/episodes/calibration_{gas}_{period}.md и .json.

Использование:
    python src/py/v3/episodes_calibrate.py --gas NO2 --years 2021
    python src/py/v3/episodes_calibrate.py --gas NO2 --years 2021 --coverage 0.5 --min-rows 8
    python src/py/v3/episodes_calibrate.py --gas SO2 --years 2019-2025 --no-synthetic
    python src/py/v3/episodes_calibrate.py --gas SO2 --years 2019-2025 --min-clean 0
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import time
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import Point, shape
from shapely.ops import transform as shp_transform

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

EP = v3lib.episodes_dir()  # папка эпизодов читаемой версии слоёв
CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв

CRS_EQ = "EPSG:6931"      # равновеликая проекция проекта (v3lib.CRS), нужна только для расстояний
T_PROBE = 4.0             # уровень, при котором в таблице считались n_over / d_over_sum
MAD_TO_SIGMA = 1.4826     # MAD → σ для нормального распределения
AAI_FLAG = 1.0            # порог флага аэрозоля (design.md §3)
AAI_NONE = -999.0         # метка episodes_export.py; читается только через aerosol_from_table
TARGET = (30, 100)        # целевое число эпизодов на газ за 2019-2025
MONTHS_FULL = 84          # месяцев в периоде 2019-2025
FALSE_MAX = 0.10          # приёмочная доля ложных для отчёта
MATCH_KM = 50.0           # радиус сверки с ожидаемыми событиями
MATCH_DAYS = 3            # допуск по дате при сверке
GRID_Z = (3.0, 4.0, 5.0, 6.0, 8.0)
GRID_C = (0.05, 0.1, 0.2, 0.5, 1.0)
GRID_A = (0.0, 6.0)
MEASURES = {"m1": "a_max", "m2": "d_mean = d_sum / n_valid", "m4": "d_over_mean = d_over_sum / n_over"}
COVERAGE_SWEEP = (0.3, 0.5, 0.7)
CRITERION = "episodes-calibrate-2026-09-17"
# нижний порог числа чистых ячеек нормировки пролёта (решение архитектора 2026-09-26, п. 2):
# масштаб s и сдвиг c пролёта по единицам ячеек дают шум, а не аномалию (SO₂ 2022-05-31)
MIN_CLEAN_DEFAULT = 1000
# заплатка индекса аэрозоля рядом с месячной таблицей (решение архитектора 2026-09-26, п. 1)
AAI_PATCH_SUFFIX = ".aai_patch.csv"
AAI_PATCH_COLUMNS = ("source_id", "orbit", "n_over", "aai_max_over")
# допуск сверки уже заполненной ячейки с заплаткой: оба числа из CSV полной точности, разница
# только в последних разрядах разбора строки
AAI_PATCH_TOL = 1e-9


def aerosol_from_table(aai_max_over: float | None, n_over: float | None) -> bool | None:
    """Флаг аэрозоля по табличному `aai_max_over`: True, False или None (индекс неизвестен).

    Единственное место, где читается табличный индекс: мера `aerosol` в `add_measures`, а через
    неё сборка каталога (`episodes_build.py`), берут флаг только отсюда. Метка `AAI_NONE` в
    таблице `episodes_export.py` появляется двумя путями и значит разное:

    - `n_over = 0`: пикселей выше T_PROBE нет, метку ставит `_fill_nulls` по контракту
      экспорта; аэрозоля над такими пикселями нет, значит False;
    - `n_over > 0`: индекс замаскирован на самих пикселях выше порога (`unmask(AAI_NONE)` до
      маски `over`), максимум по ним и есть метка: индекс неизвестен, значит None, а не «аэрозоля нет»
      (замер 2026-09-24: у SO₂ 865 строк с покрытием ≥ 0,5, у NO₂ ни одной).

    Пустая ячейка (NaN) тоже None: значения в таблице нет (тот же замер: у SO₂ 37 206 строк
    с покрытием, апрель-август 2023-2025; у NO₂ 3 строки 2024-03).
    """
    if aai_max_over is None or pd.isna(aai_max_over):
        return None
    aai = float(aai_max_over)
    if aai <= AAI_NONE:
        if n_over is None or pd.isna(n_over):
            return None
        return False if float(n_over) == 0 else None
    return aai >= AAI_FLAG


# ---------------------------------------------------------------- загрузка

def parse_years(text: str) -> list[int]:
    if "-" in text:
        a, b = text.split("-")
        return list(range(int(a), int(b) + 1))
    return [int(text)]


def apply_aai_patch(df: pd.DataFrame, path: Path) -> tuple[pd.DataFrame, dict]:
    """Заплатка индекса аэрозоля: досчитанный `aai_max_over` заполняет только пустые ячейки.

    Решение архитектора 2026-09-26 (п. 1): индекс, потерянный экспортом из-за `unmask` с
    обрезкой по следу гранулы (`so2_aai_probe.md`), досчитывается отдельно, таблица не
    переписывается. Файл `rows_{gas}_YYYY_MM.aai_patch.csv` со столбцами `AAI_PATCH_COLUMNS`
    лежит рядом с месячной таблицей. Ключ строки (source_id, orbit). У каждой строки заплатки
    `n_over` обязан совпасть с таблицей: иначе индекс снят над другими пикселями выше порога, и
    сборка останавливается. Число и метка -999 в таблице не трогаются, но сверяются: заплатка
    обязана дать то же значение с точностью `AAI_PATCH_TOL` (пустая ячейка заплатки против
    заполненной в таблице тоже расхождение), иначе сборка останавливается: заплатка снята не с
    тех пикселей или не той версией. Пустая ячейка заплатки оставляет пустую ячейку таблицы
    пустой. Возвращает таблицу и сведения для происхождения (`already_set`: заполненные ячейки,
    сверенные с заплаткой).
    """
    patch = pd.read_csv(path, dtype={"source_id": str, "orbit": str})
    missing = [c for c in AAI_PATCH_COLUMNS if c not in patch.columns]
    if missing:
        raise SystemExit(f"заплатка {path.name}: нет столбцов {', '.join(missing)} "
                         f"(нужны {', '.join(AAI_PATCH_COLUMNS)})")
    dup = patch.duplicated(["source_id", "orbit"], keep=False)
    if dup.any():
        ex = patch.loc[dup, ["source_id", "orbit"]].head(3).to_records(index=False).tolist()
        raise SystemExit(f"заплатка {path.name}: ключ (source_id, orbit) повторяется в "
                         f"{int(dup.sum())} строках, например {ex}")
    key = pd.MultiIndex.from_arrays([df["source_id"].astype(str), df["orbit"].astype(str)])
    if not key.is_unique:
        raise SystemExit(f"заплатка {path.name}: в таблице ключ (source_id, orbit) не уникален, "
                         f"строку заплатки не к чему однозначно приложить")
    pos = key.get_indexer(pd.MultiIndex.from_arrays([patch["source_id"], patch["orbit"]]))
    if (pos < 0).any():
        ex = patch.loc[pos < 0, ["source_id", "orbit"]].head(3).to_records(index=False).tolist()
        raise SystemExit(f"заплатка {path.name}: {int((pos < 0).sum())} строк без пары в таблице, "
                         f"например {ex}")
    n_tab = df["n_over"].to_numpy(dtype=float)[pos]
    n_patch = patch["n_over"].to_numpy(dtype=float)
    bad = ~(n_tab == n_patch)   # NaN с любой стороны тоже расхождение
    if bad.any():
        i = int(np.flatnonzero(bad)[0])
        raise SystemExit(f"заплатка {path.name}: n_over не совпадает с таблицей в {int(bad.sum())} "
                         f"строках, например {patch['source_id'].iloc[i]} {patch['orbit'].iloc[i]}: "
                         f"в таблице {n_tab[i]:g}, в заплатке {n_patch[i]:g}. Индекс снят над "
                         f"другими пикселями, склейка остановлена")
    tab = df["aai_max_over"].to_numpy(dtype=float)[pos]
    empty = np.isnan(tab)
    value = patch["aai_max_over"].to_numpy(dtype=float)
    # заполненная ячейка сверяется с заплаткой; NaN в заплатке против числа тоже расхождение
    differ = ~empty & ~(np.abs(tab - value) <= AAI_PATCH_TOL)
    if differ.any():
        i = int(np.flatnonzero(differ)[0])
        raise SystemExit(f"заплатка {path.name}: aai_max_over расходится с уже заполненной ячейкой "
                         f"таблицы в {int(differ.sum())} строках (допуск {AAI_PATCH_TOL:g}), например "
                         f"{patch['source_id'].iloc[i]} {patch['orbit'].iloc[i]}: в таблице "
                         f"{float(tab[i])!r}, в заплатке {float(value[i])!r}. Заплатка снята "
                         f"не с тех пикселей, склейка остановлена")
    fill = empty & ~np.isnan(value)
    out = df.copy()
    col = out.columns.get_loc("aai_max_over")
    out.iloc[pos[fill], col] = value[fill]
    info = {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "rows_patch": int(len(patch)), "filled": int(fill.sum()),
            "already_set": int((~empty).sum()), "patch_empty": int((empty & np.isnan(value)).sum())}
    return out, info


PROV_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "criterion",
             "t_probe", "window_km", "stat_region", "product_scale_m", "scale_stat_m",
             "min_valid", "units")
# у таблиц на слоях не 3.3.0 ещё tileScale и подпись окон, и обязательные ключи не пусты (ревью Астры
# 2026-09-27, Р6); у 3.3.0 набор прежний: файлы происхождения скачаны до дописывания tile_scale
PROV_KEYS_NEW = PROV_KEYS + ("tile_scale", "windows_hash")
# ключи каталога, которые у таблиц слоёв не 3.3.0 сверяются по месяцам, а не на одинаковость (2026-10-09): catalog_hash
# таблицы может быть прежним при тех же полях и сегментации (v3lib.check_tables_provenance)
TABLE_CATALOG_KEYS = ("catalog_hash",)


def provenance_assets(gas: str, years: list[int], base: Path | None = None) -> tuple[dict[str, dict], list[str]]:
    """Свойства ассетов по месяцам из всех `rows_{gas}_*.provenance.json` папки; один месяц с разным
    происхождением в двух файлах не принимается. Возвращает (месяц -> свойства, имена файлов)."""
    base = EP if base is None else Path(base)
    paths = [base / f"rows_{gas}_{years[0]}-{years[-1]}.provenance.json"]
    paths += [p for p in sorted(base.glob(f"rows_{gas}_*.provenance.json")) if p not in paths]
    assets: dict[str, dict] = {}
    used: list[str] = []
    for p in paths:
        if not p.exists():
            continue
        doc = json.loads(p.read_text(encoding="utf-8"))
        for key, val in (doc.get("assets") or {}).items():
            if key in assets and assets[key] != val:  # один месяц с разным происхождением в двух файлах
                raise SystemExit(f"месяц {key}: разное происхождение в {used[-1] if used else '?'} и {p.name}")
            assets.setdefault(key, val)
        used.append(p.name)
    if not used:
        raise SystemExit(f"нет rows_{gas}_*.provenance.json: эпизоды без происхождения "
                         f"не выдаются (CLAUDE.md §3.3)")
    return assets, used


def check_rows_file(path: Path, assets: dict[str, dict]) -> None:
    """CSV таблицы строк годится к чтению, только если он тот, что скачан под своё происхождение
    (ревью Астры 2026-09-30, A-P0-2). Месячный файл: манифест со свойствами ассета месяца и sha256
    содержимого. Склейка периода: манифест с sha256 склейки и по каждому месяцу его свойства. У слоёв
    3.3.0 файлы без манифеста читаются как раньше, но манифест с чужой версией не принимается."""
    mp = v3lib.manifest_path(path)
    legacy = v3lib.ALGORITHM_VERSION == "3.3.0"
    if not mp.exists():
        if legacy:
            return
        raise SystemExit(f"{path.name}: нет манифеста скачивания, таблица не читается")
    man = json.loads(mp.read_text(encoding="utf-8"))
    months = man.get("months") or {path.stem.split("_", 2)[2].replace("_", "-"): man}
    for key, m in months.items():
        if legacy:
            if m.get("algorithm_version") not in (None, "3.3.0"):
                raise SystemExit(f"{path.name}: месяц {key} по слоям {m.get('algorithm_version')}, читаются 3.3.0")
            continue
        want = assets.get(key)
        if want is None:
            raise SystemExit(f"{path.name}: для месяца {key} нет происхождения в rows_*.provenance.json")
        diff = [k for k in v3lib.ROWS_MANIFEST_KEYS if m.get(k) != want.get(k)]
        if diff:
            raise SystemExit(f"{path.name}: месяц {key} скачан под другое происхождение: {diff}")
    if not legacy:
        if man.get("sha256") is None or man["sha256"] != v3lib.file_sha256(path):
            raise SystemExit(f"{path.name}: содержимое не совпадает с sha256 манифеста")


def check_patch_file(patch: Path, rows_sha256: str | None, month_prov: dict | None) -> None:
    """Заплатка индекса аэрозоля прикладывается, только если она та, что посчитана против этой таблицы
    (A-P0-2; проверка Астры 2026-09-30, п. 3): для слоёв новее 3.3.0 манифест обязателен и совпадают
    sha256 самой заплатки, sha256 таблицы месяца (`rows_sha256`, у склейки из её манифеста), версия
    слоёв и подпись окон месяца. У 3.3.0 заплатка без манифеста принимается, с явно чужой версией нет."""
    mp = v3lib.manifest_path(patch)
    legacy = v3lib.ALGORITHM_VERSION == "3.3.0"
    if not mp.exists():
        if legacy:
            return
        raise SystemExit(f"{patch.name}: нет манифеста заплатки, не прикладывается")
    man = json.loads(mp.read_text(encoding="utf-8"))
    if legacy:
        if man.get("algorithm_version") not in (None, "3.3.0"):
            raise SystemExit(f"{patch.name}: заплатка по слоям {man.get('algorithm_version')}, читаются 3.3.0")
        return
    if man.get("sha256") is None or man["sha256"] != v3lib.file_sha256(patch):
        raise SystemExit(f"{patch.name}: содержимое не совпадает с sha256 манифеста")
    if rows_sha256 is None or man.get("rows_sha256") != rows_sha256:
        raise SystemExit(f"{patch.name}: посчитана против другой версии таблицы месяца")
    if man.get("algorithm_version") != v3lib.ALGORITHM_VERSION:
        raise SystemExit(f"{patch.name}: заплатка по слоям {man.get('algorithm_version')}")
    if month_prov is None or man.get("windows_hash") != month_prov.get("windows_hash"):
        raise SystemExit(f"{patch.name}: заплатка для других окон")


def load_provenance(gas: str, years: list[int], months: list[tuple[int, int]],
                    window_km: float | None = None, allow_mixed_vm: bool = False) -> dict:
    """Происхождение таблиц выборки. Все месяцы обязаны нести один params_hash и одни параметры таблицы:
    ни калибровка, ни запись эпизода без однозначного происхождения не выдаются (CLAUDE.md §3.3).

    Одна функция для калибровки и сборки (`episodes_build`), чтобы порог подбирался по тем же
    таблицам, по которым потом собирается каталог. Для слоёв не 3.3.0 подпись окон таблиц должна
    совпасть с окнами текущего каталога; окно берётся из `window_km` (сборка) или из таблиц.

    Каталог (слои не 3.3.0, с 2026-10-09): каждый месяц сверяется с текущим каталогом источников по
    сегментации (`v3lib.check_tables_provenance`: segmentation_hash таблицы, у таблиц без него catalog_hash
    текущий или из catalog_hash_history с той же сегментацией). Прежний catalog_hash при тех же полях не
    останавливает сборку: строки от флагов и уверенности не зависят, имена и типы источников сборка берёт из
    текущего каталога. В происхождении: `catalog_hash` текущего каталога (по нему собирается каталог
    эпизодов), `tables_catalog_hash` таблиц (строка или список, если месяцы выгружены при разных),
    `segmentation_hash` и `catalog_hash_note` с предупреждением для отчёта. У 3.3.0 прежняя строгая сверка.
    """
    assets, used = provenance_assets(gas, years)
    missing = [f"{y}-{m:02d}" for y, m in months if f"{y}-{m:02d}" not in assets]
    if missing:
        raise SystemExit(f"нет происхождения для месяцев выборки: {', '.join(missing)}")
    sel = [assets[f"{y}-{m:02d}"] for y, m in months]
    legacy = v3lib.ALGORITHM_VERSION == "3.3.0"
    prov: dict = {}
    for k in (PROV_KEYS if legacy else tuple(k for k in PROV_KEYS_NEW if k not in TABLE_CATALOG_KEYS)):
        seen = sorted({json.dumps(a.get(k), ensure_ascii=False) for a in sel})
        if len(seen) > 1:
            raise SystemExit(f"месяцы выборки несут разные {k}: {seen}, сборка прекращена")
        prov[k] = sel[0].get(k)
        if not legacy and prov[k] is None:
            raise SystemExit(f"у таблиц выборки нет обязательного свойства {k}")
    if legacy and prov.get("algorithm_version") not in (None, "3.3.0"):  # ревью 2026-09-30, A-P1-2
        raise SystemExit(f"таблицы посчитаны по слоям {prov['algorithm_version']}, читаются слои 3.3.0")
    if not legacy:
        if prov["algorithm_version"] != v3lib.ALGORITHM_VERSION:
            raise SystemExit(f"таблицы посчитаны по слоям {prov['algorithm_version']}, читаются слои "
                             f"{v3lib.ALGORITHM_VERSION}")
        src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
        want = v3lib.windows_hash(src, float(prov["window_km"] if window_km is None else window_km))
        if prov["windows_hash"] != want:
            raise SystemExit(f"таблицы посчитаны для окон {prov['windows_hash'][:8]}, текущий каталог {want[:8]}: "
                             "окна изменились, нужна перевыгрузка таблиц эпизодов")
        # при тех же окнах каталог мог быть пересобран с другими параметрами сегментации: ярус и положение строк
        # таблицы описывали бы прежний каталог (аудит эпизодов 3.5.0); правка только флагов и уверенности
        # (тот же segmentation_hash) строк не меняет и даёт предупреждение (2026-10-09)
        notes = Counter()
        for (y, m), a in zip(months, sel):
            note = v3lib.check_tables_provenance(a, src, f"таблица эпизодов {gas} {y}-{m:02d}")
            if note:
                notes[note] += 1
        tab_hashes = sorted({a["catalog_hash"] for a in sel})
        prov["tables_catalog_hash"] = tab_hashes[0] if len(tab_hashes) == 1 else tab_hashes
        prov["tables_with_segmentation_hash"] = sum(1 for a in sel if a.get("segmentation_hash") is not None)
        prov["catalog_hash"] = v3lib.sources_provenance(src)["catalog_hash"]
        cfg = src.get("config") or {}
        # у каталогов без части параметров сегментации в config (собраны до 2026-10-09 вне цепочки) пусто
        prov["segmentation_hash"] = (v3lib.config_segmentation_hash(cfg)
                                     if all(k in cfg for k in v3lib.SEGMENTATION_KEYS) else None)
        if notes:
            prov["catalog_hash_note"] = "; ".join(f"{t} (месяцев {n} из {len(sel)})" for t, n in sorted(notes.items()))
            print(f"ПРЕДУПРЕЖДЕНИЕ: {prov['catalog_hash_note']}", flush=True)
    # откуда уровень v_m (episodes_export --vm-from-assets, решение архитектора 2026-10-08, п. 1: все месяцы через
    # ассеты композита). Тождественности путей нет (уровень пирамиды на швах тайлов, docs/v3/episodes_v350/
    # vm_assets.md), поэтому с 2026-10-11 (ревью Астры 2026-10-10, P1 №8) для слоёв 3.5.0 и новее окончательный
    # выпуск требует vm_source = asset у всех месяцев выборки, а id ассетов композита месяцев и их подпись идут в
    # происхождение (vm_signature). Смешение путей (on_the_fly или таблица без свойства) только для проб, с
    # allow_mixed_vm и явной записью в отчёт (vm_mixed). У таблиц без свойства уровень считался на лету
    prov["vm_from_assets"] = sorted(f"{y}-{m:02d}" for y, m in months
                                    if assets[f"{y}-{m:02d}"].get("vm_source") == "asset")
    prov.update(vm_signature(assets, months, allow_mixed_vm))
    prov["files"] = used
    prov["months"] = len(sel)
    return prov


VM_SOURCE_ASSET = "asset"  # episodes_export.VM_SOURCE_ASSET (модуль экспорта тянет ee.Initialize при импорте)
VM_ASSET_KEYS = {"stat": "vm_stat_asset", "win": "vm_win_asset"}
# свойства таблицы месяца, по которым при выгрузке сверялись ассеты композита (episodes_export.vm_match_keys:
# слои; у сетки stat область статистики, у сетки win подпись и ширина окон; газ, год и месяц в id ассета).
# Они одинаковы у всех месяцев выборки (PROV_KEYS_NEW сверяются на одинаковость) и пишутся один раз
VM_CONTRACT_KEYS = ("params_hash", "config_id", "algorithm_version", "stat_region", "windows_hash", "window_km")


def vm_required() -> bool:
    """Ассетный путь уровня v_m обязателен для слоёв 3.5.0 и новее (у 3.3.0 и 3.4.0 таблицы считались на лету)."""
    return v3lib.ALGORITHM_VERSION >= "3.5.0"


def vm_signature(assets: dict[str, dict], months: list[tuple[int, int]], allow_mixed_vm: bool = False) -> dict:
    """Источник уровня v_m по месяцам выборки и подпись ассетов композита (ревью Астры 2026-10-10, P1 №8).

    Возвращает vm_source (`asset`, если у всех месяцев ассеты композита; один и тот же иной источник, например
    `on_the_fly` или `none` у таблиц без свойства; иначе `mixed`), vm_composites (assets: месяц -> id ассетов
    сеток stat и win; contract: свойства таблиц, по которым ассеты сверялись при выгрузке), vm_composites_sha256
    (sha256 канонического JSON vm_composites) и vm_mixed (месяцы по источникам; только если не все по ассетам).
    Для слоёв 3.5.0 и новее смешение без allow_mixed_vm и месяц с vm_source = asset без id ассетов не принимаются:
    окончательный выпуск эпизодов идёт только по ассетам композита. Свойства самих ассетов композита сверены при
    выгрузке таблицы (episodes_export.vm_assets_for_month); здесь они не перечитываются (без GEE)."""
    by_src: dict[str, list[str]] = {}
    ids: dict[str, dict] = {}
    for y, m in months:
        key = f"{y}-{m:02d}"
        a = assets[key]
        src = a.get("vm_source") or "none"
        by_src.setdefault(src, []).append(key)
        if src == VM_SOURCE_ASSET:
            got = {grid: a.get(prop) for grid, prop in VM_ASSET_KEYS.items()}
            if any(v in (None, "") for v in got.values()):
                raise SystemExit(f"месяц {key}: vm_source = asset, но нет id ассетов композита {got}")
            ids[key] = got
    mixed = set(by_src) != {VM_SOURCE_ASSET}
    if mixed and vm_required() and not allow_mixed_vm:
        other = {s: v for s, v in by_src.items() if s != VM_SOURCE_ASSET}
        raise SystemExit(f"уровень v_m не из ассетов композита у месяцев {other} (vm_source; none: свойства нет): "
                         "окончательный выпуск эпизодов только по ассетам (решение архитектора 2026-10-08, п. 1); "
                         "для пробы --allow-mixed-vm, смешение будет записано в отчёт")
    first = assets[f"{months[0][0]}-{months[0][1]:02d}"] if months else {}
    comps = {"assets": ids, "contract": {k: first.get(k) for k in VM_CONTRACT_KEYS} if ids else {}}
    out = {"vm_source": next(iter(by_src)) if len(by_src) == 1 else "mixed", "vm_composites": comps,
           "vm_composites_sha256": hashlib.sha256(json.dumps(comps, sort_keys=True, ensure_ascii=False)
                                                  .encode("utf-8")).hexdigest()}
    if mixed:
        out["vm_mixed"] = {s: sorted(v) for s, v in sorted(by_src.items())}
    return out


def load_rows(gas: str, years: list[int], rows_dir: Path | None = None,
              patch_log: list[dict] | None = None) -> tuple[pd.DataFrame, list[str]]:
    """Строки «источник × пролёт» за запрошенные годы: месячные файлы, иначе склейка периода.

    Если рядом с месячной таблицей лежит заплатка индекса аэрозоля (`AAI_PATCH_SUFFIX`), она
    прикладывается при чтении (`apply_aai_patch`); сведения о каждой заплатке (файл, sha256,
    месяц, заполнено строк) дописываются в `patch_log`, если он передан. У склейки периода
    прикладываются заплатки всех месяцев её лет. `rows_dir` меняет каталог таблиц (проверки).
    """
    base = EP if rows_dir is None else Path(rows_dir)
    paths: list[Path] = []
    for y in years:
        paths += sorted(base.glob(f"rows_{gas}_{y}_??.csv"))
    combined = not paths
    if combined:
        comb = base / f"rows_{gas}_{years[0]}-{years[-1]}.csv"
        if not comb.exists():
            raise SystemExit(f"нет таблиц строк {gas} за {years}: ни месячных, ни {comb.name}")
        paths = [comb]
    # каждый файл сверяется с манифестом скачивания и с происхождением своего месяца до чтения
    assets = {} if v3lib.ALGORITHM_VERSION == "3.3.0" else provenance_assets(gas, years, base)[0]
    for p in paths:
        check_rows_file(p, assets)
    # sha256 таблицы каждого месяца: у месячного файла сам файл, у склейки запись месяца в её манифесте
    month_sha: dict[str, str] = {}
    if combined:
        cm = v3lib.manifest_path(paths[0])
        if cm.exists():
            month_sha = {k: v.get("sha256") for k, v in
                         (json.loads(cm.read_text(encoding="utf-8")).get("months") or {}).items()}
    else:
        month_sha = {p.stem.split("_", 2)[2].replace("_", "-"): v3lib.file_sha256(p) for p in paths}
    frames = []
    for p in paths:
        part = pd.read_csv(p)
        if combined:
            patches = [q for y in years for q in sorted(base.glob(f"rows_{gas}_{y}_??{AAI_PATCH_SUFFIX}"))]
        else:
            patches = [p.with_name(p.stem + AAI_PATCH_SUFFIX)]
        for q in patches:
            if not q.exists():
                continue
            mq = re.search(r"_(\d{4})_(\d{2})\.aai_patch\.csv$", q.name)
            key = f"{mq.group(1)}-{mq.group(2)}" if mq else None
            check_patch_file(q, month_sha.get(key), assets.get(key))
            part, info = apply_aai_patch(part, q)
            m = re.search(r"_(\d{4})_(\d{2})\.aai_patch\.csv$", q.name)
            info["month"] = f"{m.group(1)}-{m.group(2)}" if m else None
            info["table"] = p.name
            print(f"заплатка индекса аэрозоля {q.name}: строк {info['rows_patch']}, заполнено "
                  f"пустых {info['filled']}, в таблице уже было {info['already_set']}, пусто в "
                  f"заплатке {info['patch_empty']}", flush=True)
            if patch_log is not None:
                patch_log.append(info)
        frames.append(part)
    df = pd.concat(frames, ignore_index=True)
    df = df[(df["gas"] == gas) & df["year"].isin(years)].copy()
    # склейка периода и месячные файлы пересекаются: пара (источник, пролёт) уникальна
    n_raw = len(df)
    df = df.drop_duplicates(subset=["source_id", "orbit"], keep="first").reset_index(drop=True)
    df["day"] = pd.to_datetime(df["date"]).dt.date
    print(f"строк {len(df)} (из {n_raw} до снятия дублей), источников {df.source_id.nunique()}, "
          f"пролётов {df.orbit.nunique()}, месяцев {df.groupby(['year', 'month']).ngroups}", flush=True)
    return df, [p.name for p in paths]


def add_measures(df: pd.DataFrame) -> pd.DataFrame:
    """Меры строки и их отрицательные двойники: всё из столбцов таблицы, без GEE."""
    out = df.copy()
    n_over = out["n_over"].replace(0, np.nan)
    n_under = out["n_under"].replace(0, np.nan)
    out["cover"] = out["n_valid"] / out["n_window"]
    out["m1"] = out["a_max"]
    out["m1_neg"] = -out["a_min"]
    out["m2"] = out["d_sum"] / out["n_valid"]
    out["m2_neg"] = -out["m2"]
    out["m3"] = out["n_over"] / out["n_valid"]
    out["m3_neg"] = out["n_under"] / out["n_valid"]
    out["m4"] = out["d_over_sum"] / n_over
    out["m4_neg"] = -out["d_under_sum"] / n_under
    # True / False / None: неизвестный индекс не равен «без аэрозоля», поэтому столбец не
    # булев: «без аэрозоля» везде отбирается как .eq(False), «с аэрозолем» как .eq(True)
    out["aerosol"] = pd.Series([aerosol_from_table(a, n) for a, n in
                                zip(out["aai_max_over"], out["n_over"])],
                               index=out.index, dtype=object)
    out["norilsk"] = out["position"] == "external_reference"
    return out


def add_z(df: pd.DataFrame, min_rows: int, keys: tuple[str, ...] = ("source_id",)) -> pd.DataFrame:
    """Робастный z по распределению самого источника для каждой меры и её двойника.

    keys: по чему группируется распределение; по умолчанию весь ряд источника внутри выборки;
    ("source_id", "year", "month") даёт нормировку внутри месяца (проверка вклада сезонного хода).
    """
    out = df.copy()
    for col in ("m1", "m1_neg", "m2", "m2_neg", "m4", "m4_neg"):
        grp = out.groupby(list(keys))[col]
        med = grp.transform("median")
        mad = grp.transform(lambda s: (s - s.median()).abs().median())
        cnt = grp.transform("count")
        scale = MAD_TO_SIGMA * mad
        # MAD = 0 (вырожденное распределение) и источники с коротким рядом z не получают
        out[f"z_{col}"] = ((out[col] - med) / scale.where(scale > 0)).where(cnt >= min_rows)
    return out


def eligible(df: pd.DataFrame, coverage: float) -> pd.DataFrame:
    """Строки с достаточным покрытием окна: только на них считаются нормировка и кандидаты."""
    return df[df["cover"] >= coverage].reset_index(drop=True)


def drop_low_clean(df: pd.DataFrame, min_clean: int) -> pd.DataFrame:
    """Снимает строки с `n_clean < min_clean` до нормировки (решение архитектора 2026-09-26, п. 2).

    Масштаб `s` и сдвиг `c` пролёта считаются по чистым ячейкам области; при единицах ячеек это
    шум, и `a = (d - c) / s` у такой строки не аномалия. Снятые строки не входят ни в z источника,
    ни в кандидатов, ни в нулевой контроль. Пустой `n_clean` тоже снимается: основание масштаба
    неизвестно. При `min_clean <= 0` кадр возвращается тем же объектом, без фильтра: поведение
    прежнее побитно.
    """
    if min_clean <= 0:
        return df
    return df[df["n_clean"] >= min_clean].reset_index(drop=True)


def rule_rows(gas: str, years: list[int], coverage: float, min_clean: int,
              rows_dir: Path | None = None,
              patch_log: list[dict] | None = None) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Строки, которые видит правило сборки: одна дорога для сборки и её вторых потребителей.

    Таблица «источник × пролёт» с заплатками индекса аэрозоля (`load_rows`), меры строки
    (`add_measures`), покрытие окна (`eligible`) и порог `n_clean` (`drop_low_clean`), в этом
    порядке. Так читают таблицы `episodes_build` и потребители его каталога (сводка
    `episodes_map`, замер `episodes_fire_base_rate`): если потребитель читает месячные файлы
    мимо этой функции, он не видит ни заплаток, ни порога, и его числа расходятся со сборкой.
    Месячные файлы и склейка периода дают одну выборку (пары источник и пролёт уникальны;
    проверено на NO₂ 2019-2021: множества пар совпадают, 241 104 строки).

    Возвращает всю таблицу с мерами, строки правила (покрытие и порог) и имена прочитанных файлов.
    """
    raw, files = load_rows(gas, years, rows_dir, patch_log)
    full = add_measures(raw)
    return full, drop_low_clean(eligible(full, coverage), min_clean), files


def catalog_min_clean(config: dict | None) -> int:
    """Порог `n_clean`, при котором собран каталог эпизодов: `config.min_clean` сборки.

    Потребитель каталога берёт порог отсюда, а не своим ключом, иначе его строки расходятся со
    строками сборки. В config каталога, собранного до решения 2026-09-26, ключа нет: тогда
    `MIN_CLEAN_DEFAULT` (такой каталог собран без порога, и сверка числа строк у потребителя
    остановит его с объяснением).
    """
    if not config or config.get("min_clean") is None:
        return MIN_CLEAN_DEFAULT
    value = int(config["min_clean"])
    if value < 0:
        raise SystemExit(f"config.min_clean = {value}: порог не может быть отрицательным")
    return value


def low_clean_counts(full: pd.DataFrame, coverage: float, min_clean: int) -> dict:
    """Сколько строк снимает порог `n_clean`: всего в таблице и среди строк с покрытием, по месяцам.

    В `by_month` только месяцы, где снята хоть одна строка. Счёт среди строк с покрытием и есть
    то, что порог меняет в нормировке и правиле: остальные строки туда и так не входят.
    """
    if min_clean > 0:
        low = ~(full["n_clean"] >= min_clean)
    else:
        low = pd.Series(False, index=full.index)
    cov = full["cover"] >= coverage
    by_month = []
    for (y, m), idx in full.groupby(["year", "month"]).groups.items():
        lo, cv = low.loc[idx], cov.loc[idx]
        if int(lo.sum()):
            by_month.append({"month": f"{int(y)}-{int(m):02d}", "rows": int(len(idx)),
                             "dropped": int(lo.sum()), "rows_eligible": int(cv.sum()),
                             "dropped_eligible": int((lo & cv).sum())})
    return {"min_clean": int(min_clean), "rows": int(len(full)), "dropped": int(low.sum()),
            "rows_eligible": int(cov.sum()), "dropped_eligible": int((low & cov).sum()),
            "by_month": by_month}


def low_clean_lines(info: dict, coverage: float) -> list[str]:
    """Строка отчёта о пороге `n_clean`: сколько строк снято всего и среди строк с покрытием."""
    if info["min_clean"] <= 0:
        return ["- порог чистых ячеек нормировки пролёта не применяется (`--min-clean 0`)"]
    share = info["dropped_eligible"] / max(1, info["rows_eligible"])
    return [f"- порог чистых ячеек нормировки пролёта `n_clean ≥ {info['min_clean']}` (решение "
            f"архитектора 2026-09-26): снято строк с покрытием ≥ {_n(coverage)} "
            f"{info['dropped_eligible']} из {info['rows_eligible']} ({_n(100 * share, 2)} %), всего в "
            f"таблице {info['dropped']} из {info['rows']} "
            f"({_n(100 * info['dropped'] / max(1, info['rows']), 2)} %); снятые строки не входят "
            "ни в z источника, ни в кандидатов, ни в нулевой контроль; по месяцам ниже"]


def low_clean_table(info: dict) -> list[str]:
    """Таблица месяцев, где порог `n_clean` снял хоть одну строку с покрытием (пусто, если таких нет)."""
    rows = [r for r in info["by_month"] if r["dropped_eligible"]]
    if info["min_clean"] <= 0 or not rows:
        return []
    out = ["", f"Снято порогом `n_clean ≥ {info['min_clean']}` по месяцам (только месяцы, где "
           "снята хоть одна строка с покрытием):", "",
           "| месяц | строк с покрытием | снято | строк всего | снято всего |",
           "|---|---|---|---|---|"]
    out += [f"| {r['month']} | {r['rows_eligible']} | {r['dropped_eligible']} | {r['rows']} | "
            f"{r['dropped']} |" for r in rows]
    return out


def patch_lines(patches: list[dict]) -> list[str]:
    """Строка отчёта о заплатках индекса аэрозоля: файлы, sha256 и заполненные ячейки по месяцам."""
    if not patches:
        return ["- заплаток индекса аэрозоля (`rows_*.aai_patch.csv`) нет"]
    parts = ", ".join(f"{p['month']}: {p['filled']} (`{p['file']}`, sha256 {p['sha256'][:12]})"
                      for p in patches)
    return [f"- заплатки индекса аэрозоля (решение архитектора 2026-09-26): файлов {len(patches)}, "
            f"заполнено пустых ячеек `aai_max_over` {sum(p['filled'] for p in patches)}; по "
            f"месяцам: {parts}"]


# ---------------------------------------------------------------- правило и перебор

def candidate_mask(df: pd.DataFrame, measure: str, z_thr: float, c_max: float, a_min: float,
                   negative: bool = False) -> pd.Series:
    """Маска правила: z_src(m) ≥ Z, компактность ≤ C, опционально пик ≥ A."""
    suf = "_neg" if negative else ""
    ok = (df[f"z_{measure}{suf}"] >= z_thr) & (df[f"m3{suf}"] <= c_max)
    if a_min > 0:
        ok = ok & (df[f"m1{suf}"] >= a_min)
    return ok.fillna(False)


def extrapolate(n: int, years_obs: int, months_obs: int) -> tuple[float, float]:
    """Оценка числа кандидатов за 84 месяца 2019-2025 по наблюдённым месяцам выборки.

    Нижняя: ненаблюдённые календарные месяцы не дают ни одного кандидата (наблюдённые месяцы
    повторяются семь лет). Верхняя: каждый месяц периода ведёт себя как наблюдённые.
    """
    lo = n * (MONTHS_FULL / 12) / max(1, years_obs)
    hi = n * MONTHS_FULL / max(1, months_obs)
    return round(lo, 1), round(hi, 1)


def combo_stats(df: pd.DataFrame, measure: str, z_thr: float, c_max: float, a_min: float,
                years_obs: int, months_obs: int) -> dict:
    """Числа одной комбинации порогов: кандидаты, источники, Норильск, аэрозоль, контроль на −a."""
    pos = candidate_mask(df, measure, z_thr, c_max, a_min)
    neg = candidate_mask(df, measure, z_thr, c_max, a_min, negative=True)
    quota = pos & ~df["norilsk"]                 # квота 30-100: Норильск вне неё
    no_aero = df["aerosol"].eq(False)            # индекс известен и ниже порога
    clean = quota & no_aero
    aero = quota & df["aerosol"].eq(True)
    neg_quota = neg & ~df["norilsk"]
    n_pos, n_clean, n_neg = int(quota.sum()), int(clean.sum()), int(neg_quota.sum())
    lo, hi = extrapolate(n_clean, years_obs, months_obs)
    # форма кандидатов: доля компактных (шлейф) против поднятого целиком окна, и групповые
    # срабатывания в один день (признак регионального события, а не эпизода источника)
    sub = df.loc[quota, ["day", "m3"]]
    per_day = sub.groupby("day").size() if n_pos else pd.Series(dtype=int)
    return {
        "measure": measure, "z": z_thr, "c": c_max, "a": a_min, "grid": "сетка",
        "cand": n_pos, "cand_clean": n_clean, "cand_aero": int(aero.sum()),
        "cand_aero_unknown": int((quota & df["aerosol"].isna()).sum()),
        "sources": int(df.loc[quota, "source_id"].nunique()),
        "sources_clean": int(df.loc[clean, "source_id"].nunique()),
        "norilsk": int((pos & df["norilsk"]).sum()),
        "norilsk_clean": int((pos & df["norilsk"] & no_aero).sum()),
        "neg": n_neg, "neg_norilsk": int((neg & df["norilsk"]).sum()),
        "false_share": None if n_pos == 0 else round(n_neg / n_pos, 3),
        "false_share_clean": None if n_clean == 0 else round(n_neg / n_clean, 3),
        "ext_lo": lo, "ext_hi": hi,
        "share_compact": None if n_pos == 0 else round(float((sub["m3"] <= 0.2).mean()), 2),
        "days": int(len(per_day)), "max_per_day": int(per_day.max()) if n_pos else 0,
    }


def grid(df: pd.DataFrame, years_obs: int, months_obs: int) -> list[dict]:
    """Полный перебор Z × C × A по мерам m1, m2, m4."""
    rows = []
    for measure in MEASURES:
        for a_min in GRID_A:
            for z_thr in GRID_Z:
                for c_max in GRID_C:
                    rows.append(combo_stats(df, measure, z_thr, c_max, a_min, years_obs, months_obs))
    return rows


def fine_z_sweep(df: pd.DataFrame, years_obs: int, months_obs: int,
                 c_values: tuple[float, ...] = (0.05, 0.2, 1.0)) -> list[dict]:
    """Мелкая сетка Z (3-20, шаг 0,5) при выбранных C.

    Сетка архитектора кончается на Z = 8 и может не дойти до квоты 30-100, поэтому перебирается
    ещё и мелкая: её строки участвуют и в выборе лучшей комбинации.
    """
    out = []
    for measure in MEASURES:
        for a_min in GRID_A:
            for c_max in c_values:
                for z_thr in np.arange(3.0, 20.01, 0.5):
                    r = combo_stats(df, measure, float(z_thr), c_max, a_min, years_obs, months_obs)
                    r["grid"] = "сетка" if float(z_thr) in GRID_Z and c_max in GRID_C else "мелкая"
                    out.append(r)
    return out


def first_in_quota(sweep: list[dict], c_values: tuple[float, ...] = (0.05, 0.2, 1.0)) -> list[dict]:
    """Первый по возрастанию Z порог, при котором нижняя оценка на семь лет укладывается в квоту."""
    out = []
    for measure in MEASURES:
        for a_min in GRID_A:
            for c_max in c_values:
                sel = sorted([r for r in sweep if r["measure"] == measure and r["a"] == a_min
                              and r["c"] == c_max], key=lambda r: r["z"])
                found = next((r for r in sel if r["ext_lo"] <= TARGET[1]), None)
                out.append(found or {"measure": measure, "z": None, "c": c_max, "a": a_min,
                                     "cand": None, "cand_clean": None, "neg": None,
                                     "false_share": None, "ext_lo": None, "ext_hi": None,
                                     "sources": None})
    return out


def month_breakdown(df: pd.DataFrame, measure: str, z_thr: float, c_max: float,
                    a_min: float) -> list[dict]:
    """Кандидаты и контроль по месяцам: сезонный ход строгости правила виден только так."""
    pos = candidate_mask(df, measure, z_thr, c_max, a_min) & ~df["norilsk"]
    neg = candidate_mask(df, measure, z_thr, c_max, a_min, negative=True) & ~df["norilsk"]
    out = []
    for (y, m), part in df.groupby(["year", "month"]):
        n_pos = int(pos[part.index].sum())
        n_neg = int(neg[part.index].sum())
        out.append({"label": f"{int(y)}-{int(m):02d}", "rows": int(len(part)), "cand": n_pos,
                    "cand_clean": int((pos[part.index] & part["aerosol"].eq(False)).sum()),
                    "neg": n_neg, "false_share": None if n_pos == 0 else round(n_neg / n_pos, 3)})
    return out


def in_target(row: dict) -> bool:
    """Комбинация попадает в цель, если интервал экстраполяции пересекает 30-100."""
    return row["ext_hi"] >= TARGET[0] and row["ext_lo"] <= TARGET[1]


def rank_combos(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Комбинации в цели при доле ложных ≤ 10 % и ближайшие к цели (по логарифму середины)."""
    center = float(np.sqrt(TARGET[0] * TARGET[1]))

    def score(r: dict) -> float:
        mid = max(0.5, float(np.sqrt(max(0.25, r["ext_lo"]) * max(0.25, r["ext_hi"]))))
        return abs(float(np.log(mid / center)))

    def key(r: dict) -> tuple:
        # сначала комбинации, где кандидаты в основном компактны: подъём всего окна в дымный день
        # назван в приёмке WP1 как известный артефакт, и контроль на −a к нему слеп
        compact = round(r.get("share_compact") or 0.0, 1)
        return (-compact, score(r), r["false_share"])

    ok = [r for r in rows if r["false_share"] is not None and r["false_share"] <= FALSE_MAX]
    hits = sorted([r for r in ok if in_target(r)], key=key)
    near = sorted([r for r in ok if not in_target(r)], key=key)
    for r in hits + near:
        r["score"] = round(score(r), 3)
    return hits, near[:5]


# ---------------------------------------------------------------- сверка с ожидаемыми событиями

def source_polygons(gas: str) -> tuple[dict[str, object], dict[str, str]]:
    """Полигоны полей каталога в равновеликой проекции и имена источников по id."""
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", CRS_EQ, always_xy=True).transform
    polys, names = {}, {}
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        polys[p["id"]] = shp_transform(fwd, shape(f["geometry"]))
        names[p["id"]] = p.get("object_name") or f"{p['lon']:.2f}E {p['lat']:.2f}N"
    return polys, names


def load_expected(gas: str) -> list[dict]:
    """Ожидаемые события нужного газа: интервал дат и точка в равновеликой проекции."""
    path = EP / "expected_events.json"
    if not path.exists():
        print("нет expected_events.json, сверка с ожиданиями пропущена", flush=True)
        return []
    doc = json.loads(path.read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", CRS_EQ, always_xy=True).transform
    out = []
    for ev in doc["events"]:
        if gas not in ev.get("gas", ""):
            continue
        parts = ev["date"].split("..")
        d0 = datetime.strptime(parts[0], "%Y-%m-%d").date()
        d1 = datetime.strptime(parts[-1], "%Y-%m-%d").date()
        out.append({"id": ev["id"], "place": ev["place"], "date": ev["date"], "d0": d0, "d1": d1,
                    "direction": ev.get("direction", ""), "confidence": ev.get("confidence", ""),
                    "point": shp_transform(fwd, Point(ev["lon"], ev["lat"]))})
    return out


def match_events(rows: pd.DataFrame, events: list[dict], polys: dict[str, object]) -> dict:
    """Совпадения кандидатов с ожиданиями: место ≤ 50 км от поля источника, дата ±3 дня."""
    per_row: dict[int, list[str]] = {}
    covered: dict[str, list[str]] = {}
    for idx, r in rows.iterrows():
        poly = polys.get(r["source_id"])
        day = r["day"]
        hit = []
        for ev in events:
            if not (ev["d0"] - timedelta(days=MATCH_DAYS) <= day <= ev["d1"] + timedelta(days=MATCH_DAYS)):
                continue
            if poly is None or poly.distance(ev["point"]) / 1000.0 > MATCH_KM:
                continue
            hit.append(ev["id"])
            covered.setdefault(ev["id"], []).append(f"{r['source_id']} {day}")
        if hit:
            per_row[idx] = hit
    return {"per_row": per_row, "covered": covered}


def event_context(events: list[dict], polys: dict[str, object], el: pd.DataFrame) -> dict[str, dict]:
    """Обстановка вокруг каждого ожидания: есть ли вообще окно источника рядом и были ли пролёты.

    Без этого «не покрыто» неразличимо: место могло не попасть ни в одно окно каталога, или окно
    есть, но в эти дни у него нет ни одной строки выборки с достаточным покрытием.
    """
    out: dict[str, dict] = {}
    for ev in events:
        near = [sid for sid, poly in polys.items() if poly.distance(ev["point"]) / 1000.0 <= MATCH_KM]
        lo, hi = ev["d0"] - timedelta(days=MATCH_DAYS), ev["d1"] + timedelta(days=MATCH_DAYS)
        rows = el[el["source_id"].isin(near) & (el["day"] >= lo) & (el["day"] <= hi)]
        out[ev["id"]] = {"sources": near, "n_sources": len(near), "n_rows": int(len(rows)),
                         "a_max_best": None if rows.empty else round(float(rows["a_max"].max()), 2)}
    return out


def events_in_sample(events: list[dict], months: set[tuple[int, int]]) -> list[dict]:
    """Ожидания, чей интервал (с допуском ±3 дня) попадает в наблюдённые месяцы выборки."""
    out = []
    for ev in events:
        day = ev["d0"] - timedelta(days=MATCH_DAYS)
        last = ev["d1"] + timedelta(days=MATCH_DAYS)
        hit = False
        while day <= last and not hit:
            hit = (day.year, day.month) in months
            day += timedelta(days=1)
        if hit:
            out.append(ev)
    return out


# ---------------------------------------------------------------- инварианты

def invariants(df: pd.DataFrame, min_rows: int, synth_rows: int, seed: int) -> dict:
    """Проверки построения: медиана z по источнику, симметрия двойника m2, чистый шум."""
    out: dict = {}
    for col in ("m1", "m2", "m4"):
        med = df.groupby("source_id")[f"z_{col}"].median()
        out[f"z_{col}_median_max_abs"] = round(float(med.abs().max()), 6)
        out[f"z_{col}_nan_share"] = round(float(df[f"z_{col}"].isna().mean()), 4)
    pair = df[["z_m2", "z_m2_neg"]].dropna()
    out["z_m2_mirror_max_abs_diff"] = round(float((pair["z_m2"] + pair["z_m2_neg"]).abs().max()), 9)
    out["z_m2_mirror_rows"] = int(len(pair))
    if synth_rows > 0:
        out["synthetic"] = synthetic_check(df, min_rows, synth_rows, seed)
    return out


def synthetic_check(df: pd.DataFrame, min_rows: int, synth_rows: int, seed: int) -> dict:
    """Чистый шум: то же правило на независимых нормальных пикселях даёт симметричный контроль.

    Для подвыборки строк рисуется n_valid независимых N(0,1) «пикселей» окна, из них считаются те
    же столбцы таблицы (a_max, a_min, n_over, n_under, суммы), затем то же правило и его двойник.
    Проверяется только симметрия по знаку: пространственной связности у такого шума нет, поэтому
    абсолютные числа кандидатов с реальными не сравниваются.
    """
    rng = np.random.default_rng(seed)
    sub = df if len(df) <= synth_rows else df.sample(synth_rows, random_state=seed)
    cap = 4000  # больше пикселей на строку не нужно: проверяется симметрия, а не абсолютный уровень
    rec = []
    for _, r in sub.iterrows():
        n = int(min(cap, max(20, r["n_valid"])))
        x = rng.standard_normal(n)
        over, under = x >= T_PROBE, x <= -T_PROBE
        rec.append({
            "source_id": r["source_id"], "position": r["position"], "aai_max_over": AAI_NONE,
            "a_max": x.max(), "a_min": x.min(), "n_over": float(over.sum()), "n_under": float(under.sum()),
            "d_over_sum": float(x[over].sum()), "d_under_sum": float(x[under].sum()),
            "d_sum": float(x.sum()), "n_valid": float(n), "n_window": float(n),
        })
    syn = add_z(add_measures(pd.DataFrame(rec)), min_rows)
    res = {}
    for measure in ("m1", "m2"):
        for z_thr in (3.0, 4.0, 5.0):
            p = int(candidate_mask(syn, measure, z_thr, 1.0, 0.0).sum())
            n = int(candidate_mask(syn, measure, z_thr, 1.0, 0.0, negative=True).sum())
            # отклонение от симметрии в единицах пуассоновского разброса: под симметрией
            # (n − p) / sqrt(n + p) ~ N(0,1), поэтому |σ| ≲ 2 это шум, а не дефект правила
            sigma = None if p + n == 0 else round((n - p) / float(np.sqrt(p + n)), 2)
            res[f"{measure}_Z{z_thr:g}"] = {"pos": p, "neg": n, "sigma": sigma,
                                            "false_share": None if p == 0 else round(n / p, 3)}
    res["rows"] = int(len(syn))
    return res


# ---------------------------------------------------------------- отчёт

def _n(x: float | None, digits: int = 2) -> str:
    """Число с запятой как разделителем, как в остальных заметках проекта.

    Незначащие нули срезаются только в дробной части: иначе «70» превратилось бы в «7».
    """
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "-"
    s = f"{float(x):.{digits}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s.replace(".", ",")


def _inv(x: float) -> str:
    """Значение инварианта: точный ноль, машинный ноль или обычное число."""
    if x == 0:
        return "0"
    return f"{x:.1e}" if abs(x) < 1e-6 else _n(x, 6)


def _pct(x: float | None) -> str:
    return "-" if x is None else f"{x:.0%}".replace(".", ",")


def matrix_table(rows: list[dict], measure: str, a_min: float) -> list[str]:
    """Матрица Z × C: кандидатов без флага аэрозоля и доля ложных в ячейке."""
    sel = {(r["z"], r["c"]): r for r in rows if r["measure"] == measure and r["a"] == a_min}
    head = "| Z \\ C | " + " | ".join(_n(c) for c in GRID_C) + " |"
    lines = [head, "|---" * (len(GRID_C) + 1) + "|"]
    for z_thr in GRID_Z:
        cells = []
        for c_max in GRID_C:
            r = sel[(z_thr, c_max)]
            cells.append(f"{r['cand_clean']} / {_pct(r['false_share'])}")
        lines.append(f"| {_n(z_thr)} | " + " | ".join(cells) + " |")
    return lines


def detail_table(rows: list[dict]) -> list[str]:
    lines = ["| мера | Z | C | A | сетка | канд. | без аэр. | с аэр. | ист. | Норильск | отриц. | "
             "доля ложных | на 7 лет | компакт. | дней / макс. в день |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(
            f"| {r['measure']} | {_n(r['z'])} | {_n(r['c'])} | {'-' if r['a'] == 0 else _n(r['a'])} | "
            f"{r.get('grid', 'сетка')} | {r['cand']} | {r['cand_clean']} | {r['cand_aero']} | "
            f"{r['sources']} | {r['norilsk']} | {r['neg']} | {_pct(r['false_share'])} | "
            f"{_n(r['ext_lo'], 0)}-{_n(r['ext_hi'], 0)} | {_pct(r.get('share_compact'))} | "
            f"{r.get('days', 0)} / {r.get('max_per_day', 0)} |")
    return lines


def top_table(df: pd.DataFrame, mask: pd.Series, measure: str, names: dict[str, str],
              matches: dict, top: int) -> tuple[list[str], pd.DataFrame]:
    """Первые кандидаты лучшей комбинации по убыванию z."""
    cand = df[mask].sort_values(f"z_{measure}", ascending=False).head(top)
    lines = ["| № | источник | дата | z_src | a_max | d_mean | компактность | d_over_mean | аэрозоль | "
             "покрытие | ожидание |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, (idx, r) in enumerate(cand.iterrows(), 1):
        hit = ", ".join(matches["per_row"].get(idx, [])) or "-"
        aero = ("неизв." if pd.isna(r["aerosol"]) else
                "да " + _n(r["aai_max_over"]) if r["aerosol"] else "нет")
        lines.append(
            f"| {i} | {names.get(r['source_id'], r['source_id'])} ({r['source_id']}) | {r['day']} | "
            f"{_n(r[f'z_{measure}'])} | {_n(r['a_max'])} | {_n(r['m2'])} | {_n(r['m3'], 4)} | "
            f"{'-' if pd.isna(r['m4']) else _n(r['m4'])} | "
            f"{aero} | {_n(r['cover'], 2)} | {hit} |")
    return lines, cand


def prov_line(prov: dict) -> str:
    """Строка происхождения таблиц для отчёта (CLAUDE.md §3.3)."""
    wh = prov.get("windows_hash")
    vm = prov.get("vm_from_assets") or []
    tab = prov.get("tables_catalog_hash")
    tab_s = None if tab is None else ", ".join(f"`{str(h)[:8]}`" for h in (tab if isinstance(tab, list) else [tab]))
    seg = prov.get("segmentation_hash")
    return (f"**Происхождение таблиц:** params_hash `{str(prov.get('params_hash'))[:8]}`, config_id "
            f"`{prov.get('config_id')}`, слои {prov.get('algorithm_version')}, catalog_hash "
            f"`{str(prov.get('catalog_hash'))[:8]}`"
            + (f" (каталог источников; у таблиц {tab_s}, segmentation_hash `{str(seg)[:8]}`)" if tab_s else "")
            + f", подпись окон `{wh[:8] if wh else 'нет (3.3.0)'}`, "
            f"месяцев {prov.get('months')}, файлы {', '.join(prov.get('files') or [])}."
            + (f" Уровень v_m из ассетов композита у всех {len(vm)} месяцев (vm_source = asset, обязательно для "
               f"выпуска), подпись ассетов `{str(prov.get('vm_composites_sha256'))[:8]}`."
               if vm and prov.get("vm_source") == "asset" else "")
            + (f" Уровень v_m из ассетов композита (vm_source = asset): {', '.join(vm)}." if vm and
               prov.get("vm_source") != "asset" else "")
            + (" ПРОБА со смешением источника уровня v_m (--allow-mixed-vm), не окончательный выпуск: "
               + "; ".join(f"{s} {len(v)} мес." for s, v in prov["vm_mixed"].items()) + "."
               if prov.get("vm_mixed") and vm_required() else "")
            + (f" Предупреждение: {prov['catalog_hash_note']}." if prov.get("catalog_hash_note") else ""))


def write_report(path: Path, ctx: dict) -> None:
    gas, period = ctx["gas"], ctx["period"]
    rows, hits, near = ctx["grid"], ctx["hits"], ctx["near"]
    lines = [f"# Калибровка порога эпизодов: {gas} {period}", "",
             f"**Дата:** {time.strftime('%Y-%m-%d')}. **Задача:** 2.2 change `no2-so2-episodes`. "
             f"**Критерий:** `{CRITERION}`. **Входные таблицы:** {', '.join(ctx['files'])}.", "",
             prov_line(ctx["prov"]), "",
             "Отчёт даёт архитектору таблицу выбора порога эпизода. Ни одно число здесь не является "
             "оценкой выброса: считаются только сводки нормированной аномалии по окну источника и "
             "число строк, проходящих то или иное правило (CLAUDE.md §3.1, §8).", "",
             "## 1. Выборка", "",
             f"- строк (источник × пролёт): {ctx['n_rows']}, источников {ctx['n_sources']}, "
             f"пролётов {ctx['n_orbits']}",
             f"- наблюдённые месяцы: {ctx['months_obs']} из {12 * ctx['years_obs']} "
             f"({', '.join(ctx['month_labels'])})",
             f"- порог покрытия окна: `n_valid ≥ {_n(ctx['coverage'])} · n_window` → строк для "
             f"нормировки и правил {ctx['n_eligible']} ({_pct(ctx['eligible_share'])} строк), "
             f"источников {ctx['n_sources_el']}",
             f"- минимум строк источника для нормировки: {ctx['min_rows']}; источников, получивших z: "
             f"{ctx['n_sources_z']}",
             *low_clean_lines(ctx["low_clean"], ctx["coverage"]),
             *patch_lines(ctx["aai_patch"]),
             f"- Норильск (`position = external_reference`): строк {ctx['n_norilsk']}, считается вне квоты",
             f"- строки с флагом аэрозоля (`aai_max_over ≥ {_n(AAI_FLAG)}`): {ctx['n_aero']} "
             f"({_n(100 * ctx['aero_share'], 1)} %)",
             f"- строки с неизвестным индексом аэрозоля: {ctx['n_aero_unknown']} "
             f"({_n(100 * ctx['aero_unknown_share'], 1)} %), из них `aai_max_over = {_n(AAI_NONE, 0)}` "
             f"при `n_over > 0` (индекс замаскирован на самих пикселях выше T_PROBE) "
             f"{ctx['n_aero_unknown_masked']}, пустая ячейка {ctx['n_aero_unknown_empty']}; такие "
             "строки не входят ни в «без аэрозоля», ни в «с аэрозолем» (`aerosol_from_table`)", "",
             "Экспозиция по месяцам (строк с достаточным покрытием), основа сезонной поправки:", "",
             "| месяц | строк | источников | пролётов |", "|---|---|---|---|"]
    for lab, cnt, src, orb in ctx["exposure"]:
        lines.append(f"| {lab} | {cnt} | {src} | {orb} |")
    lines += low_clean_table(ctx["low_clean"])
    lines += ["", "## 2. Меры и нормировка", "",
              "| мера | столбцы таблицы | смысл | двойник для контроля |", "|---|---|---|---|",
              "| m1 | `a_max` | пик нормированной аномалии в окне | `−a_min` |",
              "| m2 | `d_sum / n_valid` | средняя добавка к устойчивому уровню по окну, µmol/m²; "
              "не зависит от того, куда снесло шлейф | `−d_sum / n_valid` (симметричен по построению) |",
              "| m3 | `n_over / n_valid` | компактность: доля окна выше T_PROBE; шлейф: малая доля, "
              "сдвиг всего поля: большая | `n_under / n_valid` |",
              "| m4 | `d_over_sum / n_over` | средняя интенсивность пикселей выше порога, µmol/m²; "
              "определена только при `n_over > 0` | `−d_under_sum / n_under` |", "",
              f"Нормировка: `z_src(x) = (x − медиана_источника) / ({_n(MAD_TO_SIGMA)} · MAD_источника)` "
              "по пролётам того же источника внутри выборки. Компактность m3 не нормируется и входит "
              "в правило как ограничение сверху. Правило кандидата: `z_src(m) ≥ Z` при `m3 ≤ C` и "
              "опционально `a_max ≥ A`.", "",
              "## 3. Проверки инвариантов", "", "| проверка | значение | ожидание |", "|---|---|---|"]
    inv = ctx["invariants"]
    lines += [f"| медиана z_src(m1) по источнику, макс. | {_inv(inv['z_m1_median_max_abs'])} | 0 |",
              f"| медиана z_src(m2) по источнику, макс. | {_inv(inv['z_m2_median_max_abs'])} | 0 |",
              f"| медиана z_src(m4) по источнику, макс. | {_inv(inv['z_m4_median_max_abs'])} | 0 |",
              f"| `z(m2) + z(−m2)`, макс. модуль ({inv['z_m2_mirror_rows']} строк) "
              f"| {_inv(inv['z_m2_mirror_max_abs_diff'])} | 0 (двойник m2 симметричен по построению) |",
              f"| доля строк без z_src(m1) (короткий ряд источника, MAD = 0) "
              f"| {_pct(inv['z_m1_nan_share'])} | мала |",
              f"| доля строк без z_src(m4) (нет пикселей выше порога) "
              f"| {_pct(inv['z_m4_nan_share'])} | велика по построению: m4 определена только при "
              "`n_over > 0` |"]
    if "synthetic" in inv:
        syn = inv["synthetic"]
        lines += ["", f"Чистый шум ({syn['rows']} строк, независимые N(0,1) «пиксели» окна, "
                  "правило без ограничения компактности):", "",
                  "| мера, Z | положительных | отрицательных | доля | отклонение, σ |",
                  "|---|---|---|---|---|"]
        for key, val in syn.items():
            if key == "rows":
                continue
            lines.append(f"| {key} | {val['pos']} | {val['neg']} | {_pct(val['false_share'])} | "
                         f"{_n(val['sigma'], 2)} |")
        lines.append("")
        lines.append("На чистом шуме доля ложных ожидается около 100 %: положительных и "
                     "отрицательных строк одинаково. Столбец σ: отклонение от симметрии в "
                     "единицах пуассоновского разброса, `(отриц. − полож.) / √(сумма)`; по модулю "
                     "до 2 это шум одной реализации, а не перекос правила. Абсолютные числа с "
                     "реальными не сопоставимы: у независимых пикселей нет пространственной "
                     "связности, поэтому проверяется только знаковая симметрия.")
    lines += ["", "## 4. Перебор порога", "",
              "В ячейке: кандидатов без флага аэрозоля за выборку (Норильск исключён) / доля ложных "
              "по контролю на −a (отрицательных ко всем положительным при том же правиле). Доля "
              "около 100 % и выше означает, что мера при таком пороге не разделяет знак: "
              "отрицательных строк набирается столько же или больше. «Без флага аэрозоля»: "
              "только строки с известным индексом ниже порога; кандидаты с неизвестным индексом "
              "не входят ни в «без аэр.», ни в «с аэр.» и в таблицах ниже видны как разность "
              "«канд.» − «без аэр.» − «с аэр.».", ""]
    for measure, descr in MEASURES.items():
        for a_min in GRID_A:
            tail = "без ограничения на пик" if a_min == 0 else f"при `a_max ≥ {_n(a_min)}`"
            lines += [f"### Мера {measure} = {descr}, {tail}", ""]
            lines += matrix_table(rows, measure, a_min)
            lines.append("")
    lines += ["### Сводка по мерам (при C = 0,2)", "",
              "| мера | A | доля ложных при Z = 3 | первый Z с долей ≤ 10 % | канд. при нём | "
              "на 7 лет |", "|---|---|---|---|---|---|"]
    for measure in MEASURES:
        for a_min in GRID_A:
            sel = [r for r in rows if r["measure"] == measure and r["a"] == a_min and r["c"] == 0.2]
            sel.sort(key=lambda r: r["z"])
            base = sel[0]
            good = next((r for r in sel if r["false_share"] is not None and r["false_share"] <= FALSE_MAX), None)
            lines.append(
                f"| {measure} | {'-' if a_min == 0 else _n(a_min)} | {_pct(base['false_share'])} | "
                + (f"{_n(good['z'])} | {good['cand_clean']} | {_n(good['ext_lo'], 0)}-"
                   f"{_n(good['ext_hi'], 0)} |" if good else "нет в сетке | - | - |"))
    lines.append("")
    lines += ["## 5. Экстраполяция на 2019-2025 и цель 30-100", "",
              f"Нижняя оценка: ненаблюдённые календарные месяцы не дают кандидатов (наблюдённые "
              f"месяцы повторяются семь лет, ×{_n(MONTHS_FULL / 12 / max(1, ctx['years_obs']))}). "
              f"Верхняя: каждый месяц периода ведёт себя как наблюдённые "
              f"(×{_n(MONTHS_FULL / max(1, ctx['months_obs']))}). "
              + ("Оценки совпадают: наблюдён полный год." if ctx["months_obs"] == 12 * ctx["years_obs"]
                 else "Оценки расходятся: год наблюдён не полностью."), "",
              f"Комбинации, у которых интервал экстраполяции пересекает {TARGET[0]}-{TARGET[1]} при "
              f"доле ложных ≤ {FALSE_MAX:.0%}: {len(hits)} шт. (столбец «сетка» отличает пороги "
              "из сетки архитектора от найденных мелким перебором ниже; «компакт.»: доля "
              "кандидатов с компактностью ≤ 0,2, то есть похожих на шлейф, а не на поднятое "
              "целиком окно; «дней / макс. в день» показывает групповые срабатывания одного дня, "
              "признак регионального события, а не эпизода источника):", ""]
    lines += detail_table(hits[:25]) if hits else ["_таких комбинаций нет_"]
    lines += ["", "Ближайшие к цели (доля ложных ≤ 10 %, но интервал не пересекает цель):", ""]
    lines += detail_table(near) if near else ["_нет_"]
    lines += ["", f"Всего перебрано комбинаций: {ctx['n_pool']} (сетка архитектора "
              f"{len(GRID_Z) * len(GRID_C) * len(GRID_A) * len(MEASURES)} плюс мелкая сетка Z при "
              "C = 0,05 / 0,2 / 1).",
              "", "### Какой Z укладывается в квоту", "",
              f"Сетка Z архитектора кончается на 8 и может не дойти до квоты. Здесь первый Z из "
              f"мелкой сетки (3-20, шаг 0,5), при котором нижняя оценка на семь лет не превышает "
              f"{TARGET[1]}; знак «-» означает, что и при Z = 20 кандидатов больше квоты.", "",
              "| мера | A | C | Z | канд. | без аэр. | ист. | отриц. | доля ложных | на 7 лет |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for r in ctx["fine_z"]:
        if r["z"] is None:
            lines.append(f"| {r['measure']} | {'-' if r['a'] == 0 else _n(r['a'])} | {_n(r['c'])} | "
                         "- | - | - | - | - | - | - |")
            continue
        lines.append(
            f"| {r['measure']} | {'-' if r['a'] == 0 else _n(r['a'])} | {_n(r['c'])} | {_n(r['z'])} | "
            f"{r['cand']} | {r['cand_clean']} | {r['sources']} | {r['neg']} | "
            f"{_pct(r['false_share'])} | {_n(r['ext_lo'], 0)}-{_n(r['ext_hi'], 0)} |")
    ref = ctx["ref_combo"]
    lines += ["", "### Правило по месяцам", "",
              f"Комбинация {ref[0]}, Z = {_n(ref[1])}, C = {_n(ref[2])}"
              + (f", A = {_n(ref[3])}" if ref[3] else "") + " в разбивке по месяцам выборки: "
              "строгость правила не одинакова по сезону, потому что нормировка берёт весь ряд "
              "источника, а уровень `v_m` считается внутри месяца.", "",
              "| месяц | строк | кандидатов | без аэр. | отриц. | доля ложных |",
              "|---|---|---|---|---|---|"]
    for r in ctx["months_table"]:
        lines.append(f"| {r['label']} | {r['rows']} | {r['cand']} | {r['cand_clean']} | {r['neg']} | "
                     f"{_pct(r['false_share'])} |")
    best = ctx["best"]
    lines += ["", "## 6. Лучшие три комбинации", "",
              "Порядок: сначала комбинации с долей ложных ≤ 10 %, чей интервал экстраполяции "
              "пересекает цель; внутри них сначала те, у кого кандидаты в основном компактны "
              "(доля с `m3 ≤ 0,2`, округлённая до 0,1), затем по близости середины интервала "
              f"(геометрической) к середине цели ({_n(float(np.sqrt(TARGET[0] * TARGET[1])), 1)}), "
              "затем по доле ложных. Компактность поднята в ключ потому, что поднятое целиком окно "
              "в дымный день это названный в приёмке WP1 артефакт, к которому контроль на −a слеп.",
              ""]
    if ctx["relaxed"]:
        lines += [f"**Приёмочное правило не выполнено:** ни одна комбинация сетки не даёт долю "
                  f"ложных ≤ {FALSE_MAX:.0%}. Ниже лучшие из имеющихся по доле ложных; порог "
                  "по этой выборке выбирать нельзя, числа даны как состояние дел.", ""]
    lines += detail_table(ctx["best3"]) if ctx["best3"] else ["_нет_"]
    if best is None:
        lines += ["", "## 7. Кандидаты", "", "_комбинация не выбрана: нет ни одной с долей ложных "
                  "≤ 10 % и непустым списком_"]
    else:
        lines += ["", f"## 7. Кандидаты лучшей комбинации: показано {ctx['n_top']} из "
                  f"{best['cand']} (мера {best['measure']}, Z = {_n(best['z'])}, C = {_n(best['c'])}"
                  + (f", A = {_n(best['a'])}" if best["a"] else "") + ")", ""]
        lines += ctx["top_lines"]
        sc = ctx["scale_check"]
        verdict = ("масштаб у кандидатов не занижен, так что кандидаты не набираются пролётами "
                   "со случайно узким разбросом" if sc["s_cand"] >= sc["s_all"] else
                   "масштаб у кандидатов ниже выборочного: часть кандидатов может идти от "
                   "пролётов со случайно узким разбросом, это надо проверить отдельно")
        lines += ["", "Проверка масштаба пролёта: у кандидатов медиана числа чистых ячеек "
                  f"`n_clean` {_n(sc['n_clean_cand'], 0)} против {_n(sc['n_clean_all'], 0)} по "
                  f"выборке, медиана масштаба `s` {_n(sc['s_cand'])} против {_n(sc['s_all'])}: "
                  f"{verdict}."]
        if ctx["norilsk_lines"]:
            lines += ["", "Норильск тем же правилом, отдельным списком (в квоту не входит):", ""]
            lines += ctx["norilsk_lines"]
        lines += ["", f"Совпадений с `expected_events.json`: {ctx['n_top_match']} из "
                  f"{ctx['n_top']} показанных кандидатов; по всему списку комбинации "
                  f"{ctx['n_cand_match']} из {best['cand']}. "
                  f"Ожиданий по {gas} в перечне всего {ctx['n_events_gas']}, с датой внутри "
                  f"наблюдённых месяцев {ctx['n_events_sample']}, из них покрыто кандидатами "
                  f"{ctx['n_events_hit']}."]
        st = ctx["events_stats"]
        if st["positive"]:
            lines += ["", f"Из ожиданий выборки направления «всплеск» и «рост уровня»: "
                      f"{st['positive']}: без окна каталога в 50 км {st['no_window']}, с окном, но "
                      f"без пролётов с покрытием в эти дни {st['no_rows']}, со строками выборки, но "
                      f"без кандидата {st['no_cand']}, покрыто кандидатами {st['covered']}."]
        if ctx["events_table"]:
            lines += ["", "Столбцы «окон в 50 км» и «строк выборки» отделяют пропуск детектора от "
                      "случая, когда рядом нет окна каталога или в эти дни нет пролёта с "
                      "достаточным покрытием.", "",
                      "| ожидание | дата | направление | место | окон в 50 км | строк выборки | "
                      "макс. a_max | покрыто |", "|---|---|---|---|---|---|---|---|"]
            lines += ctx["events_table"]
    lines += ["", "## 8. Чувствительность к порогу покрытия", "",
              "Тот же перебор при других порогах покрытия окна; в строке числа лучшей комбинации "
              "основного порога.", "",
              "| покрытие | строк | источников | канд. | без аэр. | отриц. | доля ложных | на 7 лет |",
              "|---|---|---|---|---|---|---|---|"]
    for cov, r, n_el, n_src in ctx["coverage_rows"]:
        if r is None:
            lines.append(f"| {_n(cov)} | {n_el} | {n_src} | - | - | - | - | - |")
        else:
            lines.append(f"| {_n(cov)} | {n_el} | {n_src} | {r['cand']} | {r['cand_clean']} | "
                         f"{r['neg']} | {_pct(r['false_share'])} | {_n(r['ext_lo'], 0)}-"
                         f"{_n(r['ext_hi'], 0)} |")
    if ctx["season_rows"]:
        lines += ["", "### Нормировка внутри месяца", "",
                  "Тот же перебор, но медиана и MAD источника считаются внутри каждого месяца: "
                  "сезонный ход внутри года раздувает MAD и снижает z летних строк. Строки "
                  f"месяцев, где у источника меньше {ctx['min_rows']} пролётов с покрытием, z не "
                  f"получают (доля без z: {_pct(ctx['season_nan'])}).", "",
                  "| мера | A | C | Z | канд. | без аэр. | отриц. | доля ложных | на 7 лет |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for r in ctx["season_rows"]:
            lines.append(
                f"| {r['measure']} | {'-' if r['a'] == 0 else _n(r['a'])} | {_n(r['c'])} | "
                f"{_n(r['z'])} | {r['cand']} | {r['cand_clean']} | {r['neg']} | "
                f"{_pct(r['false_share'])} | {_n(r['ext_lo'], 0)}-{_n(r['ext_hi'], 0)} |")
        if ctx["season_quota"]:
            lines += ["", "Тот же поиск порога под квоту, но при нормировке внутри месяца: прямое "
                      "сравнение с таблицей «Какой Z укладывается в квоту» выше:", "",
                      "| мера | A | C | Z | канд. | без аэр. | ист. | отриц. | доля ложных | "
                      "на 7 лет | компакт. | дней / макс. в день |",
                      "|---|---|---|---|---|---|---|---|---|---|---|---|"]
            for r in ctx["season_quota"]:
                if r["z"] is None:
                    lines.append(f"| {r['measure']} | {'-' if r['a'] == 0 else _n(r['a'])} | "
                                 f"{_n(r['c'])} | - | - | - | - | - | - | - | - | - |")
                    continue
                lines.append(
                    f"| {r['measure']} | {'-' if r['a'] == 0 else _n(r['a'])} | {_n(r['c'])} | "
                    f"{_n(r['z'])} | {r['cand']} | {r['cand_clean']} | {r['sources']} | {r['neg']} | "
                    f"{_pct(r['false_share'])} | {_n(r['ext_lo'], 0)}-{_n(r['ext_hi'], 0)} | "
                    f"{_pct(r.get('share_compact'))} | {r.get('days', 0)} / {r.get('max_per_day', 0)} |")
    thin = [r for r in ctx["months_table"] if r["rows"] < 100 and r["neg"] > 0]
    if thin:
        lines += ["", "Месяцы с малым числом строк дают отрицательные срабатывания почти без "
                  "положительных (" + ", ".join(f"{r['label']}: строк {r['rows']}, отриц. "
                                                f"{r['neg']}, канд. {r['cand']}" for r in thin) +
                  "). В такие месяцы уровень `v_m` построен на единицах пролётов, и разность "
                  "«пролёт минус месяц» в обе стороны ненадёжна. Нужен ли порог по числу пролётов "
                  "месяца: решение архитектора; здесь это только замер."]
    lines += ["", "## 9. Оговорки", "",
              f"- Выборка: наблюдённых месяцев {ctx['months_obs']} из {MONTHS_FULL} периода "
              f"({'полный год' if ctx['months_obs'] == 12 else 'год наблюдён не полностью'}), один газ. "
              "Порог, снятый на короткой выборке, не переносится на семилетний ряд автоматически: "
              "в каталоге устойчивых источников тот же перенос сдвинул долю ложных с 2 % до 18 % "
              "(`docs/v3/method_note_thresholds.md`). Числа ниже это вход для решения, не решение.",
              f"- Столбцы `n_over`, `n_under`, `d_over_sum`, `d_under_sum` посчитаны при "
              f"`T_PROBE = {_n(T_PROBE)}`, зашитом в экспорт таблиц. Меры m3 и m4 и ограничение C "
              "поэтому зависят от этого уровня; смена T_PROBE требует перевыгрузки таблиц.",
              "- Контроль на −a слеп к односторонним положительным структурам: дым, пыль, "
              "почвенный NOₓ, пожары. Он даёт нижнюю границу доли не-эпизодов, а не FDR "
              "(знаменатель содержит истинные эпизоды).",
              "- «Без флагов» здесь означает только флаг аэрозоля из таблицы "
              f"(`aai_max_over ≥ {_n(AAI_FLAG)}`). Флаги `fire`, `edge`, `gap` считаются обогащением "
              "(`episodes_enrich.py`) и в этот перебор не входят; в пожарный сезон это смещает "
              "оценку в сторону лишних кандидатов.",
              f"- Табличный индекс читается одной функцией `aerosol_from_table`: метка "
              f"`{_n(AAI_NONE, 0)}` при `n_over = 0`: пикселей выше T_PROBE нет, значит и "
              "аэрозоля над ними нет; та же метка при `n_over > 0` и пустая ячейка: индекс "
              f"неизвестен. Здесь таких строк {ctx['n_aero_unknown']}: они не считаются «без "
              "аэрозоля», поэтому числа «без аэр.» и экстраполяция по ним это нижняя граница, а не "
              "оценка с поправкой на неизвестные.",
              "- Норильск считается тем же правилом, но отдельным списком и вне квоты 30-100.",
              "- Нормировка по распределению самого источника делает порог относительным: у "
              "источника с постоянно сильными шлейфами MAD велик, и такой же по величине выброс "
              "даёт меньший z. Это осознанное следствие решения архитектора «значительно "
              "превосходит устойчивый уровень того же места».",
              "- Сверка с `expected_events.json` это сверка с перечнем ожиданий, не с истиной: "
              "несовпадение не доказывает пропуск, совпадение не доказывает правильность.",
              "- Мера m4 определена только на строках с пикселями выше T_PROBE, поэтому её "
              "нормировка считается по усечённому распределению источника и с другими мерами "
              "напрямую не сравнима.", ""]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("записано ->", path.name, flush=True)


# ---------------------------------------------------------------- основной ход

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--coverage", type=float, default=0.5, help="порог n_valid / n_window")
    ap.add_argument("--min-rows", type=int, default=8, help="минимум строк источника для нормировки")
    ap.add_argument("--min-clean", type=int, default=MIN_CLEAN_DEFAULT,
                    help="нижний порог n_clean нормировки пролёта: строки с меньшим числом чистых "
                         "ячеек не входят в z, кандидатов и контроль; 0 без порога (как раньше)")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--synth-rows", type=int, default=3000, help="строк в проверке на чистом шуме, 0: без неё")
    ap.add_argument("--seed", type=int, default=20260917)
    ap.add_argument("--no-synthetic", action="store_true")
    ap.add_argument("--allow-mixed-vm", action="store_true",
                    help="проба: принять месяцы с уровнем v_m не из ассетов композита (смешение пишется в отчёт); "
                         "окончательный выпуск слоёв 3.5.0 только по ассетам")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.min_clean < 0:
        raise SystemExit(f"--min-clean {args.min_clean}: порог не может быть отрицательным "
                         "(0 значит без порога)")

    years = parse_years(args.years)
    period = args.years if "-" in args.years else str(years[0])
    patches: list[dict] = []
    raw, files = load_rows(args.gas, years, patch_log=patches)
    full = add_measures(raw)
    low_clean = low_clean_counts(full, args.coverage, args.min_clean)
    el = add_z(drop_low_clean(eligible(full, args.coverage), args.min_clean), args.min_rows)
    months = sorted({(int(y), int(m)) for y, m in el[["year", "month"]].itertuples(index=False)})
    years_obs, months_obs = len({y for y, _ in months}), len(months)
    # порог подбирается по таблицам одного происхождения и тех же окон, что у сборки (ревью Р5, Р6)
    prov = load_provenance(args.gas, years, months, allow_mixed_vm=args.allow_mixed_vm)
    print(f"строк с покрытием ≥ {args.coverage:g}: {len(el)}; месяцев {months_obs}, лет {years_obs}", flush=True)
    if args.min_clean > 0:
        print(f"порог n_clean ≥ {args.min_clean}: снято строк с покрытием "
              f"{low_clean['dropped_eligible']} из {low_clean['rows_eligible']}", flush=True)

    inv = invariants(el, args.min_rows, 0 if args.no_synthetic else args.synth_rows, args.seed)
    print("инварианты:", {k: v for k, v in inv.items() if k != "synthetic"}, flush=True)

    rows = grid(el, years_obs, months_obs)
    sweep = fine_z_sweep(el, years_obs, months_obs)
    fine_z = first_in_quota(sweep)
    # выбор идёт по объединению сеток: сетка архитектора (Z ≤ 8) может не дойти до квоты,
    # и тогда единственные комбинации в цели приходят из мелкой сетки
    seen_combo = {(r["measure"], r["z"], r["c"], r["a"]) for r in rows}
    pool = rows + [r for r in sweep if (r["measure"], r["z"], r["c"], r["a"]) not in seen_combo]
    hits, near = rank_combos(pool)
    best3 = hits[:3] if hits else near[:3]
    relaxed = False
    if not best3:
        # ни одна комбинация не проходит приёмочное правило: показываем лучшие из того, что есть,
        # с явной пометкой, иначе отчёт остаётся без списка кандидатов
        relaxed = True
        cand_rows = [r for r in pool if r["cand"] > 0 and r["false_share"] is not None]
        best3 = sorted(cand_rows, key=lambda r: (not in_target(r), r["false_share"], -r["cand"]))[:3]
    best = best3[0] if best3 else None
    for r in best3:
        print(f"лучшая: {r['measure']} Z={r['z']:g} C={r['c']:g} A={r['a']:g} -> канд. {r['cand']} "
              f"(без аэр. {r['cand_clean']}), отриц. {r['neg']}, доля {r['false_share']}, "
              f"на 7 лет {r['ext_lo']}-{r['ext_hi']}", flush=True)

    polys, names = source_polygons(args.gas)
    events = load_expected(args.gas)
    ev_sample = events_in_sample(events, set(months))
    ev_ctx = event_context(ev_sample, polys, el)
    top_lines: list[str] = []
    norilsk_lines: list[str] = []
    scale_check: dict[str, float] = {}
    events_stats = {"positive": 0, "covered": 0, "no_window": 0, "no_rows": 0, "no_cand": 0}
    events_table: list[str] = []
    n_top = n_top_match = n_cand_match = n_events_hit = 0
    cand_ids: list[str] = []
    if best is not None:
        mask = candidate_mask(el, best["measure"], best["z"], best["c"], best["a"]) & ~el["norilsk"]
        cand_all = el[mask]
        m_all = match_events(cand_all, ev_sample, polys)
        n_cand_match = len(m_all["per_row"])
        n_events_hit = len(m_all["covered"])
        top_lines, cand_top = top_table(el, mask, best["measure"], names, m_all, args.top)
        scale_check = {"n_clean_cand": float(cand_all["n_clean"].median()),
                       "n_clean_all": float(el["n_clean"].median()),
                       "s_cand": float(cand_all["s"].median()), "s_all": float(el["s"].median())}
        nor_mask = candidate_mask(el, best["measure"], best["z"], best["c"], best["a"]) & el["norilsk"]
        norilsk_lines: list[str] = []
        if int(nor_mask.sum()):
            nor_match = match_events(el[nor_mask], ev_sample, polys)
            norilsk_lines, _ = top_table(el, nor_mask, best["measure"], names, nor_match, 10)
        n_top = len(cand_top)
        n_top_match = sum(1 for idx in cand_top.index if idx in m_all["per_row"])
        z_col = f"z_{best['measure']}"
        cand_ids = [{"source_id": r["source_id"], "source_name": names.get(r["source_id"]),
                     "date": str(r["day"]), "z": round(float(r[z_col]), 2),
                     "a_max": round(float(r["a_max"]), 2), "d_mean": round(float(r["m2"]), 2),
                     "m3": round(float(r["m3"]), 5),
                     "aerosol": None if pd.isna(r["aerosol"]) else bool(r["aerosol"]),
                     "expected": m_all["per_row"].get(idx, [])}
                    for idx, r in cand_top.iterrows()]
        positive_dirs = ("всплеск", "рост уровня", "всплеск, затем провал")
        for ev in ev_sample:
            got = m_all["covered"].get(ev["id"])
            cx = ev_ctx[ev["id"]]
            if ev["direction"] in positive_dirs:
                events_stats["positive"] += 1
                if got:
                    events_stats["covered"] += 1
                elif cx["n_sources"] == 0:
                    events_stats["no_window"] += 1
                elif cx["n_rows"] == 0:
                    events_stats["no_rows"] += 1
                else:
                    events_stats["no_cand"] += 1
            if got:
                status = "да: " + got[0]
            elif cx["n_sources"] == 0:
                status = "нет окна каталога рядом"
            elif cx["n_rows"] == 0:
                status = "нет пролётов с покрытием в эти дни"
            else:
                status = "нет"
            events_table.append(
                f"| {ev['id']} | {ev['date']} | {ev['direction']} | {ev['place'][:60]} | "
                f"{cx['n_sources']} | {cx['n_rows']} | {_n(cx['a_max_best'])} | {status} |")

    coverage_rows = []
    for cov in COVERAGE_SWEEP:
        el_cov = add_z(drop_low_clean(eligible(full, cov), args.min_clean), args.min_rows)
        n_el, n_src = len(el_cov), el_cov["source_id"].nunique()
        r = None
        if best is not None and n_el:
            m_obs = sorted({(int(y), int(m)) for y, m in el_cov[["year", "month"]].itertuples(index=False)})
            r = combo_stats(el_cov, best["measure"], best["z"], best["c"], best["a"],
                            len({y for y, _ in m_obs}), len(m_obs))
        coverage_rows.append((cov, r, n_el, n_src))
        print(f"покрытие {cov:g}: строк {n_el}" + ("" if r is None else
              f", канд. {r['cand']}, отриц. {r['neg']}, доля {r['false_share']}"), flush=True)

    # сезонная чувствительность: та же сетка при нормировке внутри месяца (только если месяцев > 1)
    season_rows: list[dict] = []
    season_quota: list[dict] = []
    season_nan = 0.0
    if months_obs > 1:
        el_m = add_z(drop_low_clean(eligible(full, args.coverage), args.min_clean), args.min_rows,
                     ("source_id", "year", "month"))
        season_nan = float(el_m["z_m1"].isna().mean())
        combos = [(r["measure"], r["z"], r["c"], r["a"]) for r in best3]
        combos += [(m, z, 0.2, 6.0) for m in ("m1", "m2", "m4") for z in (4.0, 6.0, 8.0)]
        seen = set()
        for measure, z_thr, c_max, a_min in combos:
            if (measure, z_thr, c_max, a_min) in seen:
                continue
            seen.add((measure, z_thr, c_max, a_min))
            season_rows.append(combo_stats(el_m, measure, z_thr, c_max, a_min, years_obs, months_obs))
        season_quota = first_in_quota(fine_z_sweep(el_m, years_obs, months_obs))
        print(f"нормировка внутри месяца: без z {season_nan:.1%} строк; в квоте "
              f"{sum(1 for r in season_quota if r['z'] is not None)} комбинаций", flush=True)

    ref = ((best["measure"], best["z"], best["c"], best["a"]) if best is not None
           else ("m1", 6.0, 0.2, 0.0))
    months_table = month_breakdown(el, *ref)

    exposure = []
    for (y, m), part in el.groupby(["year", "month"]):
        exposure.append((f"{y}-{m:02d}", len(part), part["source_id"].nunique(), part["orbit"].nunique()))
    aero_unknown = el["aerosol"].isna()
    print(f"неизвестный индекс аэрозоля: {int(aero_unknown.sum())} строк из {len(el)}", flush=True)
    ctx = {
        "gas": args.gas, "period": period, "files": files, "coverage": args.coverage,
        "prov": prov, "low_clean": low_clean, "aai_patch": patches,
        "min_rows": args.min_rows, "n_rows": len(full), "n_sources": full["source_id"].nunique(),
        "n_orbits": full["orbit"].nunique(), "n_eligible": len(el),
        "eligible_share": len(el) / max(1, len(full)), "n_sources_el": el["source_id"].nunique(),
        "n_sources_z": int(el.loc[el["z_m1"].notna(), "source_id"].nunique()),
        "n_norilsk": int(el["norilsk"].sum()), "n_aero": int(el["aerosol"].eq(True).sum()),
        "aero_share": float(el["aerosol"].eq(True).mean()),
        "n_aero_unknown": int(aero_unknown.sum()), "aero_unknown_share": float(aero_unknown.mean()),
        "n_aero_unknown_masked": int((aero_unknown & el["aai_max_over"].notna()).sum()),
        "n_aero_unknown_empty": int((aero_unknown & el["aai_max_over"].isna()).sum()),
        "months_obs": months_obs, "years_obs": years_obs,
        "month_labels": [f"{y}-{m:02d}" for y, m in months], "exposure": exposure,
        "invariants": inv, "grid": rows, "hits": hits, "near": near, "best3": best3, "best": best,
        "top_lines": top_lines, "n_top": n_top, "n_top_match": n_top_match,
        "n_cand_match": n_cand_match, "n_events_sample": len(ev_sample), "n_events_hit": n_events_hit,
        "events_table": events_table, "coverage_rows": coverage_rows, "fine_z": fine_z,
        "norilsk_lines": norilsk_lines, "scale_check": scale_check, "relaxed": relaxed,
        "events_stats": events_stats,
        "months_table": months_table, "ref_combo": ref,
        "n_events_gas": len(events), "season_rows": season_rows, "season_nan": season_nan,
        "season_quota": season_quota,
        "n_pool": len(pool),
    }
    out_md = Path(args.out) if args.out else EP / f"calibration_{args.gas}_{period}.md"
    write_report(out_md, ctx)
    out_md.with_suffix(".json").write_text(json.dumps({
        "gas": args.gas, "period": period, "criterion": CRITERION, "files": files,
        "provenance": prov, "coverage": args.coverage, "min_rows": args.min_rows, "t_probe": T_PROBE,
        "min_clean": args.min_clean, "min_clean_dropped": low_clean, "aai_patch": patches,
        "aai_flag": AAI_FLAG, "aai_none": AAI_NONE,
        "aerosol_unknown": {"rows": ctx["n_aero_unknown"], "masked": ctx["n_aero_unknown_masked"],
                            "empty": ctx["n_aero_unknown_empty"]},
        "target": list(TARGET), "false_max": FALSE_MAX,
        "months_observed": [f"{y}-{m:02d}" for y, m in months], "years_observed": years_obs,
        "n_rows": len(full), "n_eligible": len(el), "invariants": inv, "grid": rows,
        "hits": hits, "near": near, "best3": best3, "fine_z": fine_z, "candidates_top": cand_ids,
        "season_rows": season_rows, "season_nan_share": round(season_nan, 4),
        "season_quota": season_quota,
        "scale_check": scale_check, "relaxed": relaxed, "months_table": months_table,
        "ref_combo": list(ref),
        "events_in_sample": [e["id"] for e in ev_sample], "events_hit": n_events_hit,
        "events_stats": events_stats,
        "events_context": {k: {kk: vv for kk, vv in v.items() if kk != "sources"}
                           for k, v in ev_ctx.items()},
        "build_date": time.strftime("%Y-%m-%d"),
    }, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
