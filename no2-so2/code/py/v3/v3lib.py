"""Общие функции линии NO₂/SO₂ v3: гейтинг, помесячные ячейки, кольцевой эталон, превышение.

Реализует спецификации v3-monthly-cells и v3-exceedance (openspec change
no2-so2-source-catalog) на якорях calibration.md §4 и решениях К1–К4:

    NO₂: без гейтинга; кольцо 50-150 км.
    SO₂: угол Солнца < 60° и снег < 10 % поорбитно; кольцо 100-200 км.
    Полоса high_sza: медианный угол ≥ 45° (NO₂) или ≥ 50° (SO₂).
    Месяц наблюдён при ≥ 3 пролётах. Кольцо: чистые наблюдённые ячейки, не меньше 30 % ячеек
    кольца, иначе расширение на +50 км (одна ступень) с флагом ring_extended.

Сетки: рабочая 2750 м (композит, превышение, z), кольцо на 5500 м. С версии слоёв 3.4.0 кольцо
берёт значения одиночных ячеек 2750 м в узлах 5500 м, а не средние по ячейке 5500 м: разброс
кольца тогда соответствует шуму превышения (change no2-so2-monthly-layers-v340, design.md Р1).
Проекция EPSG:6931. Единицы расчёта: µmol/m².

Переиспользование метановой линии: ядра кольца и медиана/MAD —
`rca.detection_ch4.build_annulus_kernel / build_annulus_count_kernel / compute_z_local`.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import ee

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT / "src" / "py") not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT / "src" / "py"))

from rca import detection_ch4  # noqa: E402
from rca.detection_ch4 import MAD_TO_SIGMA_GAUSSIAN  # noqa: E402

PID = "nodal-thunder-481307-u1"
CRS = "EPSG:6931"
WORK_SCALE_M = 2750
RING_SCALE_M = 5500
PRODUCT_SCALE_M = 1113.2  # сетка L3-продукта 0,01°
SNOW = "ECMWF/ERA5_LAND/MONTHLY_AGGR"
SNOW_DAILY = "ECMWF/ERA5_LAND/DAILY_AGGR"
# Снежный фильтр поорбитно вместо помесячного. Помесячное среднее ERA5 снимает целый месяц
# там, где снег сходит в его середине: в Норильске так терялся июнь при девяти бесснежных
# пролётах из восемнадцати. Для угла Солнца поорбитный гейтинг сделан с самого начала.
SNOW_PER_ORBIT = True  # принято архитектором 2026-09-08 вместе с углом 60° ради Норильска
# Две версии: читаемые слои и строящиеся. ALGORITHM_VERSION: версия слоёв, которые сейчас читают
# потребители (monthly_collection); её же пишут в свои записи эпизоды. BUILD_VERSION: версия,
# которую строит этот код при экспорте (export_monthly). Переключение на новые слои: поднять
# ALGORITHM_VERSION до BUILD_VERSION после перевыгрузки и проверки (change no2-so2-monthly-layers-v340).
ALGORITHM_VERSION = "3.5.0"  # переключено 2026-10-06: 168 слоёв 3.5.0 выгружены и проверены валидатором
# 3.5.0 (решения архитектора 2026-09-30): маска чистых ячеек на всей поддержке расчёта фона (ассет
# clean_mask_v35 вместо clean_mask_v3, чей охват был ограничен рамкой 60-95E/50-75N ассета инфраструктуры
# метановой линии), диагностики n и sza_med вне общей маски слоя; остальная связка как у 3.4.0.
BUILD_VERSION = "3.5.0"
MONTHLY_COLLECTIONS = {"3.3.0": "monthly_{gas}", "3.4.0": "monthly_{gas}_v340", "3.5.0": "monthly_{gas}_v350"}
# Маска чистых ячеек по версии слоёв: у 3.3.0 и 3.4.0 ассет с усечённым охватом (дефект найден 2026-09-30,
# docs/v3/catalog_v340/buffer_edge_probe.md), у 3.5.0 новый ассет на области расчёта плюс
# CLEAN_MASK_SUPPORT_KM в метрах проекции (замер docs/v3/catalog_v340/mask_radius_probe.md).
CLEAN_MASK_ASSETS = {"3.3.0": f"projects/{PID}/assets/RuPlumeScan/industrial/clean_mask_v3",
                     "3.4.0": f"projects/{PID}/assets/RuPlumeScan/industrial/clean_mask_v3",
                     "3.5.0": f"projects/{PID}/assets/RuPlumeScan/industrial/clean_mask_v35"}
CLEAN_MASK_ASSET = CLEAN_MASK_ASSETS[BUILD_VERSION]  # маска, с которой строятся слои текущей версии сборки
CLEAN_MASK_SUPPORT_KM = 260  # охват маски за границей области расчёта, км в проекции EPSG:6931 (3.5.0)
DIAGNOSTICS_UNMASKED = BUILD_VERSION >= "3.5.0"  # n и sza_med слоя не маскируются годностью кольца

GAS = {
    "NO2": {"collection": "COPERNICUS/S5P/OFFL/L3_NO2", "band": "tropospheric_NO2_column_number_density",
            "sza_max": None, "snow_max": None, "inner_km": 50, "outer_km": 150, "mad_floor": 0.3,
            "high_sza_from": 45.0},
    "SO2": {"collection": "COPERNICUS/S5P/OFFL/L3_SO2", "band": "SO2_column_number_density",
            "sza_max": 60.0, "snow_max": 10.0, "inner_km": 100, "outer_km": 200, "mad_floor": 3.0,
            "high_sza_from": 50.0},  # 50°: решение архитектора 2026-09-26 (порог флага)
}
MIN_ORBITS = 3
RING_MIN_FRACTION = 0.30  # решение архитектора 2026-09-26: вместо фиксированных 50 ячеек
RING_EXTEND_KM = 50
SO2_PHYS_MIN = -0.001  # mol/m² — ниже физически невозможно (CLAUDE.md §3.2)


# Каталог и эпизоды на слоях разных версий лежат в разных папках: растры устойчивости, ряды, кэши
# ковариат и таблицы одной версии не перезаписывают и не подхватывают файлы другой (ревью Н6, Н7).
CATALOG_DIRS = {"3.3.0": "catalog", "3.4.0": "catalog_v340", "3.5.0": "catalog_v350"}
EPISODES_DIRS = {"3.3.0": "episodes", "3.4.0": "episodes_v340", "3.5.0": "episodes_v350"}


def catalog_dir(version: str = ALGORITHM_VERSION) -> Path:
    """Папка каталога источников для слоёв версии version (по умолчанию читаемой)."""
    return _REPO_ROOT / "docs" / "v3" / CATALOG_DIRS[version]


def report_dir(version: str = ALGORITHM_VERSION) -> Path:
    """Папка отчётов каталога (нулевой контроль, атрибуция, флаги, сравнения): для 3.3.0 прежняя
    docs/v3, для новых версий папка каталога, чтобы не перезаписать отчёты 3.3.0 (ревью Астры, Р10)."""
    return _REPO_ROOT / "docs" / "v3" if version == "3.3.0" else catalog_dir(version)


def episodes_dir(version: str = ALGORITHM_VERSION) -> Path:
    """Папка продукта «эпизоды» для слоёв версии version (по умолчанию читаемой)."""
    return _REPO_ROOT / "docs" / "v3" / EPISODES_DIRS[version]


def manifest_path(path: Path) -> Path:
    """Файл-манифест рядом с растром или кэшем: <имя>.manifest.json."""
    return path.with_name(path.name + ".manifest.json")


def write_manifest(path: Path, info: dict) -> Path:
    """Происхождение производного файла (растр устойчивости, кэш): версия слоёв и что на входе."""
    import json as _json
    out = manifest_path(path)
    out.write_text(_json.dumps({"layers_version": ALGORITHM_VERSION, **info}, ensure_ascii=False, indent=1),
                   encoding="utf-8")
    return out


def check_manifest(path: Path, expect: dict) -> dict:
    """Манифест производного файла должен совпасть с ожидаемым по всем ключам expect.

    Для слоёв 3.3.0 файлы без манифеста (собраны до связки 3.4.0) принимаются с предупреждением;
    для других версий манифест обязателен (ревью 2026-09-27, Н6).
    """
    import json as _json
    mp = manifest_path(path)
    if not mp.exists():
        if ALGORITHM_VERSION == "3.3.0" and expect.get("layers_version", ALGORITHM_VERSION) == "3.3.0":
            print(f"предупреждение: у {path.name} нет манифеста (файл собран до связки 3.4.0)", flush=True)
            return {}
        raise SystemExit(f"{path.name}: нет манифеста происхождения, файл не принимается")
    got = _json.loads(mp.read_text(encoding="utf-8"))
    bad = {k: (got.get(k), v) for k, v in expect.items() if got.get(k) != v}
    if bad:
        raise SystemExit(f"{path.name}: манифест не совпадает с ожидаемым (есть, ожидается): {bad}")
    return got


COVERED_MIN = 0.5  # месяц поля наблюдён, если годных ячеек не меньше половины поля
# Правило рядов (Р3): значения по годным ячейкам, месяц наблюдён при covered_share ≥ COVERED_MIN.
# Вместе с версией слоёв пишется в файл рядов; дописывать файл другой версии или правила нельзя.
SERIES_RULE = "covered-0.5-gap-spa"  # тип пропуска по SPA, диагностики по ячейкам с пролётами (2026-10-05)


def sources_hash(src: dict) -> str:
    """Подпись набора полей: упорядоченные пары (id, геометрия); свойства полей в подпись не входят.

    При пересегментации id назначаются заново, и старый F001 может быть другим полигоном; без этой
    подписи ряды прежних полей подхватились бы по совпавшим id (ревью 2026-09-27, Н5).
    """
    items = sorted((f["properties"]["id"], json.dumps(f["geometry"], sort_keys=True)) for f in src["features"])
    return hashlib.sha256(json.dumps(items, ensure_ascii=False).encode("utf-8")).hexdigest()


def sources_provenance(src: dict) -> dict:
    """Происхождение каталога из самого файла источников: версия, params_hash и config_id слоёв одни на
    все записи, catalog_hash из конфига. Разнородный файл не принимается (ревью Астры 2026-09-27, Р4)."""
    vals = {k: {f["properties"].get(k) for f in src["features"]} for k in ("algorithm_version", "params_hash", "config_id")}
    bad = {k: sorted(map(str, v)) for k, v in vals.items() if len(v) > 1}
    if bad:
        raise SystemExit(f"файл источников разнороден по происхождению: {bad}")
    one = {k: (next(iter(v)) if v else None) for k, v in vals.items()}
    out = {"layers_version": one["algorithm_version"], "params_hash": one["params_hash"],
           "config_id": one["config_id"], "catalog_hash": (src.get("config") or {}).get("catalog_hash")}
    # у каталогов новых версий происхождение обязательно; одинаково пустое у всех записей не принимается
    # (ревью Астры 2026-09-30, Н5); файлы 3.3.0 читаются как раньше
    empty = [k for k, v in out.items() if v in (None, "")]
    if src["features"] and empty and not (ALGORITHM_VERSION == "3.3.0" and out["layers_version"] in (None, "3.3.0")):
        raise SystemExit(f"в файле источников нет обязательного происхождения: {empty}")
    return out


def series_stamp(src: dict) -> dict:
    """Метка файла рядов из проверенного файла источников: версия и params_hash слоёв, хэш каталога,
    правило рядов, подпись набора полей. Источники, собранные не на читаемых слоях, не принимаются."""
    prov = sources_provenance(src)
    if src["features"] and prov["layers_version"] != ALGORITHM_VERSION:
        raise SystemExit(f"источники собраны на слоях {prov['layers_version']}, читаются слои {ALGORITHM_VERSION}")
    return {"layers_version": ALGORITHM_VERSION, "params_hash": prov["params_hash"], "catalog_hash": prov["catalog_hash"],
            "series_rule": SERIES_RULE, "sources_hash": sources_hash(src)}


def windows_hash(src: dict, window_km: float) -> str:
    """Подпись окон эпизодов: поля каталога (id и геометрия), ширина окна, версия слоёв каталога.

    catalog_hash описывает параметры каталога, а не фактические полигоны: повторная сегментация с теми же
    параметрами даёт тот же хэш при других окнах. Подпись пишется в таблицы эпизодов, манифесты скачанных
    CSV и кэш обогащения (ревью Астры 2026-09-27, Р5, Р6).

    Каталог, собранный на других слоях, окон не даёт: иначе проверки сравнили бы подпись старых окон
    с тем же старым файлом и приняли бы сочетание новых слоёв со старыми окнами (ревью 2026-09-30, A-P0-3).
    """
    prov = sources_provenance(src)
    if src["features"] and prov["layers_version"] != ALGORITHM_VERSION:
        raise SystemExit(f"каталог источников собран на слоях {prov['layers_version']}, читаются слои "
                         f"{ALGORITHM_VERSION}: окна эпизодов по нему не строятся")
    fields = {"features": [f for f in src["features"] if f["properties"].get("level") == "field"]}
    doc = {"fields": sources_hash(fields), "window_km": float(window_km), "layers_version": prov["layers_version"]}
    return hashlib.sha256(json.dumps(doc, sort_keys=True).encode("utf-8")).hexdigest()


CATALOG_PROV_KEYS = ("params_hash", "config_id", "catalog_hash")


def check_catalog_provenance(prov: dict, src: dict, what: str) -> None:
    """Происхождение каталога эпизодов совпадает с текущим каталогом источников: params_hash и config_id слоёв,
    catalog_hash каталога (аудит готовности эпизодов 3.5.0, 2026-10-06).

    Подпись окон этого не заменяет: при пересборке каталога с другими параметрами (ярусы, положение,
    уровень уверенности, флаги) полигоны полей и окна могут остаться прежними, и записи эпизодов несли бы
    catalog_hash прежнего каталога. Каталог эпизодов берёт из каталога источников имена, типы и уверенность,
    поэтому сверяется строго; таблицы «источник × пролёт» от флагов не зависят и сверяются
    check_tables_provenance (по сегментации, catalog_hash с предупреждением; 2026-10-09).
    """
    cur = sources_provenance(src)
    bad = {k: (str(prov.get(k))[:8], str(cur.get(k))[:8]) for k in CATALOG_PROV_KEYS if prov.get(k) != cur.get(k)}
    if bad:
        raise SystemExit(f"{what}: происхождение не совпадает с текущим каталогом источников (есть, каталог): {bad}")


# ---------------------------------------------------------------- сегментация и история catalog_hash
# (флаги 2026-10-09, docs/v3/catalog_v350/flags_update_2026-10-09.md §5)

# Часть config каталога, которая определяет поля и подъядра: пороги ячеек, версия набора порогов, критерий
# устойчивости растра (режим, окно K, число лет, версия критерия), водораздел подъядер. Остальные ключи
# config составляют блок уверенности, флагов и атрибуции (flag_artefacts.confidence_block; с 2026-10-10 в нём
# и правило атрибуции с подписями реестра, attribute.attribution_block, решение архитектора 2026-10-10, п. 4)
# и меняют только свойства записей. Таблицы «источник × пролёт», месячные ряды и кэш ковариат считаются по
# полигонам полей и от этого блока не зависят.
SEGMENTATION_KEYS = ("z_min", "min_cells", "zmed_min", "thresholds_layers", "K", "min_dist_km", "h_depth",
                     "persistence_mode", "min_years", "criterion_version")
# производные члены config: в catalog_hash не входят (хэш считается по параметрам)
DERIVED_CONFIG_KEYS = ("catalog_hash", "segmentation_hash", "catalog_hash_history")


def _sha_json(doc) -> str:
    return hashlib.sha256(json.dumps(doc, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()


def catalog_hash(cfg: dict) -> str:
    """Хэш параметров каталога: sha256 канонического JSON config без производных членов (одна реализация
    для catalog_build, patch_catalog_provenance и проверок истории)."""
    return _sha_json({k: v for k, v in cfg.items() if k not in DERIVED_CONFIG_KEYS})


def segmentation_hash(cfg: dict) -> str:
    """Хэш части config, определяющей поля (SEGMENTATION_KEYS)."""
    missing = [k for k in SEGMENTATION_KEYS if k not in cfg]
    if missing:
        raise SystemExit(f"в config каталога нет параметров сегментации {missing}: segmentation_hash не считается")
    return _sha_json({k: cfg[k] for k in SEGMENTATION_KEYS})


def config_segmentation_hash(cfg: dict) -> str:
    """segmentation_hash каталога по его config; записанное в config значение обязано совпасть с пересчитанным."""
    got = segmentation_hash(cfg)
    if cfg.get("segmentation_hash") not in (None, got):
        raise SystemExit(f"config каталога: записанный segmentation_hash {str(cfg['segmentation_hash'])[:8]} "
                         f"не совпадает с пересчитанным {got[:8]}")
    return got


def accepted_catalog_hashes(cfg: dict) -> dict:
    """catalog_hash, при которых файлы, посчитанные по полям каталога (таблицы эпизодов, ряды, кэш ковариат),
    годятся для него: текущий (значение None) и прежние из catalog_hash_history с той же сегментацией
    (значение: запись истории). Запись истории с другим segmentation_hash не принимается. Без истории (в том
    числе у каталогов 3.3.0 без части параметров сегментации в config) принимается только текущий."""
    out: dict = {cfg.get("catalog_hash"): None}
    if not cfg.get("catalog_hash_history"):
        return out
    seg = config_segmentation_hash(cfg)
    for h in cfg.get("catalog_hash_history") or []:
        if h.get("catalog_hash") and h.get("segmentation_hash") == seg:
            out.setdefault(h["catalog_hash"], h)
    return out


def history_entry(old_cfg: dict, new_params: dict, date: str, reason: str) -> dict:
    """Запись catalog_hash_history о замене конфигурации old_cfg на new_params (при тех же полях)."""
    # изменённые, добавленные и снятые ключи параметров (добавленный со значением null тоже изменение)
    changed = sorted(k for k in set(old_cfg) | set(new_params) if k not in DERIVED_CONFIG_KEYS
                     and (k not in old_cfg or k not in new_params or old_cfg[k] != new_params[k]))
    # версии флагов и правила атрибуции заменённого config (у config до 2026-10-10 версии атрибуции нет: null)
    return {"catalog_hash": old_cfg["catalog_hash"], "segmentation_hash": segmentation_hash(old_cfg),
            "flags_version": old_cfg.get("flags_version"),
            "attribution_rule_version": old_cfg.get("attribution_rule_version"), "replaced": date, "reason": reason,
            "changed_keys": changed}


def rehash_config(old_cfg: dict, new_params: dict, date: str, reason: str) -> dict:
    """Новый config каталога при прежних полях: параметры new_params (catalog_config кода), catalog_hash и
    segmentation_hash по ним; прежний catalog_hash уходит в catalog_hash_history с датой и причиной.

    Разрешено, только если часть сегментации не изменилась (иначе другие поля, нужна пересборка каталога) и
    записанный в old_cfg catalog_hash совпадает с пересчитанным из его параметров (иначе история указала бы
    на хэш, которого у этих параметров не было)."""
    if segmentation_hash(old_cfg) != segmentation_hash(new_params):
        diff = {k: (old_cfg.get(k), new_params.get(k)) for k in SEGMENTATION_KEYS if old_cfg.get(k) != new_params.get(k)}
        raise SystemExit(f"параметры сегментации изменились {diff}: поля другие, нужна пересборка каталога (segment)")
    old_hash = old_cfg.get("catalog_hash")
    if old_hash != catalog_hash(old_cfg):
        raise SystemExit(f"записанный catalog_hash {str(old_hash)[:8]} не совпадает с пересчитанным из config "
                         f"{catalog_hash(old_cfg)[:8]}: история не пишется, нужна пересборка каталога")
    new_hash = catalog_hash(new_params)
    history = [dict(h) for h in old_cfg.get("catalog_hash_history") or []]
    if new_hash != old_hash:
        history.append(history_entry(old_cfg, new_params, date, reason))
    return {**{k: v for k, v in new_params.items() if k not in DERIVED_CONFIG_KEYS},
            "catalog_hash": new_hash, "segmentation_hash": segmentation_hash(new_params), "catalog_hash_history": history}


def carried_history(old_src: dict, new_src: dict, date: str, reason: str) -> list:
    """catalog_hash_history при пересборке каталога (catalog_build.step_segment): переносится, только если
    поля те же (подпись набора полей) и сегментация та же; прежний catalog_hash добавляется записью, если он
    отличается от нового и согласован со своим config. Иначе история начинается заново (пустая)."""
    old_cfg, new_cfg = old_src.get("config") or {}, new_src["config"]
    if not all(k in old_cfg for k in SEGMENTATION_KEYS) or not old_src.get("features"):
        return []
    if sources_hash(old_src) != sources_hash(new_src) or segmentation_hash(old_cfg) != segmentation_hash(new_cfg):
        return []
    history = [dict(h) for h in old_cfg.get("catalog_hash_history") or []]
    old_hash = old_cfg.get("catalog_hash")
    if old_hash and old_hash != new_cfg.get("catalog_hash") and old_hash == catalog_hash(old_cfg) \
            and all(h.get("catalog_hash") != old_hash for h in history):
        history.append(history_entry(old_cfg, new_cfg, date, reason))
    return history


def check_tables_provenance(props: dict, src: dict, what: str) -> str | None:
    """Происхождение таблицы «источник × пролёт» против текущего каталога источников (2026-10-09).

    Строки таблицы зависят от полей (подпись окон, её сверяет вызывающий) и параметров сегментации, но не от
    флагов, уверенности и атрибуции: имена и типы источников сборка эпизодов берёт из текущего каталога.
    Строго: params_hash и config_id слоёв; segmentation_hash таблицы равен текущему. Таблица без
    segmentation_hash (выгружена до 2026-10-09) принимается, только если её catalog_hash текущий или записан в
    catalog_hash_history каталога с той же сегментацией. Иной catalog_hash при тех же полях не ошибка:
    возвращается текст предупреждения для отчёта (общий для таблиц одного хэша), при совпадении None.
    """
    cur = sources_provenance(src)
    cfg = src.get("config") or {}
    bad = {k: (str(props.get(k))[:8], str(cur.get(k))[:8]) for k in ("params_hash", "config_id") if props.get(k) != cur.get(k)}
    if bad:
        raise SystemExit(f"{what}: слои таблицы не совпадают с текущим каталогом источников (есть, каталог): {bad}")
    got_hash, got_seg = props.get("catalog_hash"), props.get("segmentation_hash")
    if got_hash in (None, ""):
        raise SystemExit(f"{what}: у таблицы нет catalog_hash")
    if got_seg is not None:
        seg = config_segmentation_hash(cfg)
        if got_seg != seg:
            raise SystemExit(f"{what}: таблица посчитана при другой сегментации (segmentation_hash {str(got_seg)[:8]}, "
                             f"каталог {seg[:8]}): нужна перевыгрузка таблиц")
    if got_hash == cur["catalog_hash"]:
        return None  # тот же config целиком: сегментация та же по построению
    accepted = accepted_catalog_hashes(cfg)
    if got_seg is None and got_hash not in accepted:
        raise SystemExit(f"{what}: у таблицы нет segmentation_hash, а её catalog_hash {got_hash[:8]} не текущий "
                         f"({str(cur['catalog_hash'])[:8]}) и не записан в catalog_hash_history каталога с той же "
                         "сегментацией: происхождение не установлено")
    h = accepted.get(got_hash)
    where = (f"в истории каталога: заменён {h.get('replaced')}, {h.get('reason')}" if h else
             "в истории каталога его нет")
    return (f"таблицы выгружены при catalog_hash {got_hash[:8]} ({where}), текущий {str(cur['catalog_hash'])[:8]}: "
            "поля и сегментация те же, изменились правило уверенности, флаги или атрибуция (правило и подписи реестра)")


def stamp_accepts(got: dict, stamp: dict, accept: dict | set | None) -> bool:
    """Метка файла рядов или кэша ковариат подходит к текущей: совпадает целиком или отличается только
    catalog_hash, который входит в принимаемые (accepted_catalog_hashes каталога: те же поля и сегментация)."""
    if got == stamp:
        return True
    if not accept or got.get("catalog_hash") not in accept:
        return False
    return {k: v for k, v in got.items() if k != "catalog_hash"} == {k: v for k, v in stamp.items() if k != "catalog_hash"}


def check_episode_windows(cfg: dict, gas: str) -> None:
    """Каталог эпизодов собран по читаемым слоям и на окнах текущего каталога источников.

    Потребители каталога эпизодов (events, map, downwind) строят окна полей заново по текущему каталогу;
    записи, собранные на других окнах, дали бы расхождение без ошибки (ревью Астры 2026-09-27, Р5, Р6).
    У сборок на слоях 3.3.0 подписи окон в config нет, для них проверка пропускается; явно чужая версия
    не принимается и там (ревью 2026-09-30, A-P1-2).
    """
    if ALGORITHM_VERSION == "3.3.0" and cfg.get("windows_hash") is None:
        if cfg.get("algorithm_version") not in (None, "3.3.0"):
            raise SystemExit(f"{gas}: эпизоды собраны по слоям {cfg.get('algorithm_version')}, читаются 3.3.0")
        return
    if cfg.get("algorithm_version") != ALGORITHM_VERSION:
        raise SystemExit(f"{gas}: эпизоды собраны по слоям {cfg.get('algorithm_version')}, читаются {ALGORITHM_VERSION}")
    if cfg.get("windows_hash") is None or cfg.get("window_km") is None:
        raise SystemExit(f"{gas}: в config эпизодов нет подписи окон или ширины окна")
    src = json.loads((catalog_dir() / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    want = windows_hash(src, float(cfg["window_km"]))
    if cfg["windows_hash"] != want:
        raise SystemExit(f"{gas}: эпизоды собраны на окнах {cfg['windows_hash'][:8]}, текущий каталог {want[:8]}")
    check_catalog_provenance(cfg, src, f"{gas}: каталог эпизодов")


# свойства ассета-таблицы эпизодов, которые пишутся в манифест скачанного CSV и сверяются при его чтении
ROWS_MANIFEST_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "criterion", "window_km",
                      "tile_scale", "run_id", "windows_hash", "segmentation_hash")
# происхождение записи каталога эпизодов, которое должно совпасть с config
EPISODE_PROV_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash")


def file_sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def episode_config_hash(block: dict) -> str:
    """Хэш полной конфигурации выпуска эпизодов (episodes_build.episode_config: отбор, нормировка, обогащение,
    объединение событий, квота и выбор Z, подписи входов): sha256 канонического JSON. Ревью Астры 2026-10-10,
    P1 №7: параметры, меняющие отбор, нормировку, группы или события, обязаны менять подпись и run_id."""
    return _sha_json(block)


def check_episode_config(cfg: dict, what: str) -> None:
    """Каталог эпизодов слоёв 3.5.0 и новее несёт полную конфигурацию выпуска и её хэш (с 2026-10-11): хэш
    пересчитывается из записанного блока и стоит хвостом run_id. Каталоги прежних слоёв не проверяются."""
    if str(cfg.get("algorithm_version") or "3.3.0") < "3.5.0":
        return
    block, got = cfg.get("episode_config"), cfg.get("episode_config_hash")
    if not isinstance(block, dict) or not got:
        raise SystemExit(f"{what}: в config нет полной конфигурации выпуска (episode_config, episode_config_hash): "
                         "каталог собран до 2026-10-11, пересоберите episodes_build.py")
    want = episode_config_hash(block)
    if got != want:
        raise SystemExit(f"{what}: episode_config_hash {str(got)[:8]} не совпадает с пересчитанным из config {want[:8]}")
    if not str(cfg.get("run_id") or "").endswith("_" + want[:8]):
        raise SystemExit(f"{what}: run_id {cfg.get('run_id')} не оканчивается хэшем конфигурации {want[:8]}")


def check_episode_files(gj_path: Path, csv_path: Path, doc: dict) -> None:
    """Комплект каталога эпизодов согласован (ревью Астры 2026-09-30, A-P0-5).

    1. Для слоёв новее 3.3.0 обязателен общий манифест у GeoJSON с sha256 обоих файлов, и оба совпадают:
       прерванная запись или подмена одного файла не пройдёт.
    2. Происхождение каждой записи GeoJSON, строки CSV и записи отрицательного контроля совпадает с config.
    """
    mp = manifest_path(gj_path)
    if mp.exists():
        man = json.loads(mp.read_text(encoding="utf-8"))
        got = {"geojson_sha256": file_sha256(gj_path), "csv_sha256": file_sha256(csv_path)}
        bad = {k: (man.get(k), v) for k, v in got.items() if man.get(k) != v}
        if bad:
            raise SystemExit(f"{gj_path.name}: файлы не совпадают с манифестом комплекта: {sorted(bad)}")
    elif ALGORITHM_VERSION != "3.3.0":
        raise SystemExit(f"{gj_path.name}: нет манифеста комплекта (GeoJSON и CSV), каталог не принимается")
    import csv as _csv
    with Path(csv_path).open(encoding="utf-8", newline="") as fh:
        csv_rows = list(_csv.DictReader(fh))
    cfg = doc["config"]
    check_episode_config(cfg, gj_path.name)  # полная конфигурация выпуска и её хэш в run_id (2026-10-11)
    keys = EPISODE_PROV_KEYS + ("run_id",)
    want = {k: cfg.get(k) for k in keys}
    empty = [k for k, v in want.items() if v in (None, "")]
    if empty:
        raise SystemExit(f"{gj_path.name}: в config нет обязательного происхождения {empty}")
    recs = [("GeoJSON", f["properties"]) for f in doc["features"]]
    recs += [("CSV", r) for r in csv_rows]
    recs += [("отрицательный контроль", r) for r in (doc.get("null_control") or {}).get("rows", [])]
    for where, r in recs:
        diff = {k: (r.get(k), v) for k, v in want.items() if str(r.get(k)) != str(v)}
        if diff:
            raise SystemExit(f"{gj_path.name}: запись {r.get('episode_id')} ({where}) другого происхождения: {diff}")


def period_months(years: tuple[int, int] | list[int]) -> list[tuple[int, int]]:
    """Все месяцы периода (год, месяц)."""
    return [(y, m) for y in range(years[0], years[-1] + 1) for m in range(1, 13)]


def legacy_ok(data: dict, stamp: dict) -> bool:
    """Файл без метки, собранный до связки 3.4.0: читать можно, пока читаются слои 3.3.0."""
    return ALGORITHM_VERSION == "3.3.0" and all(data.get(k) is None for k in stamp)


def load_series(out: Path, stamp: dict, must_exist: bool = False, allow_legacy: bool = False,
                expect_ids: set | None = None, expect_months: list | None = None,
                accept_catalog_hashes: dict | set | None = None) -> list:
    """Записи рядов; файл с другой меткой (или без неё) не смешивается с новыми и не читается.

    allow_legacy: только для чтения (флаги, сводки) старых файлов 3.3.0 без метки; шаг, который
    дописывает ряды, его не включает, чтобы старое и новое правило рядов не смешались.
    expect_ids и expect_months: ряды должны быть полными, каждое поле за каждый месяц, без чужих полей
    (иначе отсутствие записи превратилось бы в отсутствие наблюдения; ревью Астры 2026-09-27, Р4).
    accept_catalog_hashes: accepted_catalog_hashes каталога; ряды, собранные при прежнем catalog_hash тех же
    полей и той же сегментации (правка флагов), читаются с предупреждением (stamp_accepts; 2026-10-09).
    """
    if not out.exists():
        if must_exist:
            raise SystemExit(f"{out.name}: нет файла рядов, сначала шаг monthly")
        return []
    data = json.loads(out.read_text(encoding="utf-8"))
    got = {k: data.get(k) for k in stamp}
    if allow_legacy and legacy_ok(data, stamp):
        print(f"предупреждение: {out.name} без метки (собран до связки 3.4.0), читается как есть", flush=True)
    elif got != stamp and stamp_accepts(got, stamp, accept_catalog_hashes):
        print(f"предупреждение: {out.name} собран при catalog_hash {str(got.get('catalog_hash'))[:8]} (история каталога: "
              f"те же поля и сегментация), текущий {str(stamp.get('catalog_hash'))[:8]}", flush=True)
    elif got != stamp:
        raise SystemExit(f"{out.name}: записи построены по {got}, текущие {stamp}; смешивать нельзя, "
                         "перенесите файл и запустите шаг monthly заново")
    rows = data["rows"]
    keys = [(r["id"], r["year"], r["month"]) for r in rows]
    if len(keys) != len(set(keys)):
        raise SystemExit(f"{out.name}: повторы (поле, месяц) в рядах: {len(keys) - len(set(keys))}")
    if expect_ids is not None and expect_months is not None:
        have = set(keys)
        want = {(i, y, m) for i in expect_ids for y, m in expect_months}
        # лишние пары: и чужие поля, и месяцы вне периода у своих полей (ревью Астры 2026-09-30, Н5)
        missing, extra = want - have, have - want
        if missing or extra:
            raise SystemExit(f"{out.name}: ряды неполны: нет {len(missing)} пар (поле, месяц), лишних {len(extra)}; "
                             f"пример {sorted(missing)[:3] or sorted(extra)[:3]}")
    return rows


PAIR_KEYS = ("gas", "years", "params_hash", "config_id", "algorithm_version", "mode", "min_years")


def check_raster_pair(pos: Path, neg: Path, expect: dict) -> tuple[dict, dict]:
    """Растр устойчивости и его отрицательная копия для нулевого контроля: оба с манифестом по expect,
    один критерий (газ, годы, слои, режим, min_years) и одна сетка (ревью Астры 2026-09-27, Р3).
    Возвращает манифесты обоих растров (пустые у файлов 3.3.0 без манифеста) для отчёта."""
    import rasterio
    m_pos = check_manifest(pos, {**expect, "negate": False})
    m_neg = check_manifest(neg, {**expect, "negate": True})
    if m_pos and m_neg:
        diff = {k: (m_pos.get(k), m_neg.get(k)) for k in PAIR_KEYS if m_pos.get(k) != m_neg.get(k)}
        if diff:
            raise SystemExit(f"{pos.name} и {neg.name} построены по разному критерию: {diff}")
    with rasterio.open(pos) as a, rasterio.open(neg) as b:
        if a.transform != b.transform or a.crs != b.crs or (a.width, a.height) != (b.width, b.height):
            raise SystemExit(f"сетки растров различаются: {a.transform} {a.crs} {a.width}x{a.height} и "
                             f"{b.transform} {b.crs} {b.width}x{b.height}")
    return m_pos, m_neg


def monthly_collection(gas: str, version: str = ALGORITHM_VERSION) -> str:
    """Путь коллекции месячных слоёв газа указанной версии (по умолчанию читаемой)."""
    return f"projects/{PID}/assets/RuPlumeScan/v3/" + MONTHLY_COLLECTIONS[version].format(gas=gas)


def ring_cells(inner_km: float, outer_km: float) -> int:
    """Число ячеек кольца на сетке 5500 м по той же матрице весов, что строит ядро подсчёта."""
    w = detection_ch4.build_annulus_weights_numpy(inner_km, outer_km, RING_SCALE_M / 1000)
    return int((w > 0).sum())


def ring_min_cells(inner_km: float, outer_km: float) -> int:
    """Минимум валидных ячеек кольца: RING_MIN_FRACTION от числа его ячеек, с округлением вверх."""
    return math.ceil(RING_MIN_FRACTION * ring_cells(inner_km, outer_km))


def month_range(year: int, month: int) -> tuple[str, str]:
    nm, ny = (month + 1, year) if month < 12 else (1, year + 1)
    return f"{year}-{month:02d}-01", f"{ny}-{nm:02d}-01"


def gated_collection(gas: str, year: int, month: int) -> ee.ImageCollection:
    """Пролёты месяца с полосами `v` (µmol/m²), `sza` и `aai`; SO₂ — с поорбитным гейтингом.

    Полоса `aai` (absorbing_aerosol_index продукта) нужна эпизодам как флаг дыма и пыли и
    берётся как есть, без маски `v`. На месячные слои она не влияет: monthly_composite и
    export_monthly выбирают только `v` и `sza`, params_hash считается по config_snapshot.
    """
    g = GAS[gas]
    d0, d1 = month_range(year, month)
    coll = ee.ImageCollection(g["collection"]).filterDate(d0, d1)

    def prep(im: ee.Image) -> ee.Image:
        v = im.select(g["band"])
        if gas == "SO2":
            v = v.updateMask(v.gte(SO2_PHYS_MIN))  # отрицательные сохраняются, невозможные — нет
        sza = im.select("solar_zenith_angle")
        if g["sza_max"] is not None:
            v = v.updateMask(sza.lt(g["sza_max"]))
        if SNOW_PER_ORBIT and g["snow_max"] is not None:
            day = ee.Date(im.get("system:time_start")).update(hour=0, minute=0, second=0)
            snow = ee.Image(ee.ImageCollection(SNOW_DAILY)
                            .filterDate(day, day.advance(1, "day")).first()).select("snow_cover")
            v = v.updateMask(snow.lt(g["snow_max"]).unmask(1))
        aai = im.select("absorbing_aerosol_index").rename("aai")
        return (v.multiply(1e6).rename("v").addBands(sza.updateMask(v.mask()).rename("sza"))
                .addBands(aai).copyProperties(im, ["system:time_start"]))

    return coll.map(prep)


def monthly_composite(gas: str, year: int, month: int) -> ee.Image:
    """Полосы: v (медиана, µmol/m²), n (пролётов), sza_med, observed (n ≥ 3), high_sza. Сетка продукта."""
    return composite_from_collection(gas, gated_collection(gas, year, month), year, month)


def composite_from_collection(gas: str, coll: ee.ImageCollection, year: int, month: int) -> ee.Image:
    """Месячный композит из готовой коллекции пролётов (тот же расчёт, что monthly_composite; отдельная
    точка входа нужна синтетическому сигналу, который подмешивается в пролёты до медианы, DNA v3 §4.1)."""
    g = GAS[gas]
    v = coll.select("v").median().rename("v")
    n = coll.select("v").count().unmask(0).rename("n")
    sza_med = coll.select("sza").median().rename("sza_med")
    if g["snow_max"] is not None and not SNOW_PER_ORBIT:  # поорбитный вариант уже отсеял в gated_collection
        d0, d1 = month_range(year, month)
        snow = ee.Image(ee.ImageCollection(SNOW).filterDate(d0, d1).first()).select("snow_cover")
        keep = snow.lt(g["snow_max"]).unmask(1)
        v = v.updateMask(keep); n = n.updateMask(keep); sza_med = sza_med.updateMask(keep)
    observed = n.gte(MIN_ORBITS).rename("observed")
    high_sza = sza_med.gte(g["high_sza_from"]).unmask(0).rename("high_sza")
    # композиты (median/count) теряют проекцию по умолчанию — возвращаем сетку продукта 0,01°,
    # иначе reduceResolution/reproject в exceedance() отказывают
    comp = (v.updateMask(observed).addBands(n).addBands(sza_med).addBands(observed).addBands(high_sza)
            .setDefaultProjection(crs="EPSG:4326", scale=PRODUCT_SCALE_M))
    return ee.Image(comp.set({"gas": gas, "year": year, "month": month}))


def clean_mask(from_asset: bool = True, version: str = ALGORITHM_VERSION) -> ee.Image:
    """1 = чистая ячейка (вне буферов инфраструктуры и вне города + 10 км).

    По умолчанию маска читаемой версии слоёв (растры устойчивости, эпизоды); экспорт слоёв передаёт
    BUILD_VERSION, чтобы новая версия строилась со своей маской.
    """
    if from_asset:
        return ee.Image(CLEAN_MASK_ASSETS[version]).select("clean")
    from build_clean_mask import clean_mask as build  # локальная сборка, без ассета
    return build()


def _to_ring_scale(img: ee.Image) -> ee.Image:
    """Значения одиночных ячеек рабочей сетки в узлах сетки кольца 5500 м.

    Первый reproject закрепляет расчёт композита на 2750 м, второй берёт ближайший узел: в ячейке
    5500 м оказывается значение одной ячейки 2750 м (одна из четырёх фаз), а не среднее по ячейке
    5500 м. Иначе осреднение гасит шум и σ кольца меньше шума превышения, которое считается на
    2750 м (замер июля 2021: у SO₂ в 1,14 раза). Ядро и число ячеек кольца те же, что прежде.
    Средние на 5500 м брались через пирамиду продукта (слои 3.3.0): reduceResolution заставил бы считать
    медиану на сетке 0,01° по всей окрестности, превышение памяти."""
    return img.reproject(crs=CRS, scale=WORK_SCALE_M).reproject(crs=CRS, scale=RING_SCALE_M)


def _ring_stats(v5500: ee.Image, ring_mask: ee.Image, inner_km: float, outer_km: float,
                mad_floor: float) -> ee.Image:
    """Фон кольца `med` = медиана v по кольцу, разброс `mad`, число годных ячеек `n_ring`.

    Разброс `mad` (так считает общая compute_z_local) не классический MAD кольца median|v(y) - m(x)|,
    а медиана по кольцу модуля локального превышения соседей median|v(y) - m(y)|, где m(y) фон кольца
    вокруг соседа y. Это шум того же превышения, что стоит в числителе z; на чистом градиенте он равен
    нулю, и z = 0 на полу MAD. Закреплено для v3 решением архитектора 2026-09-27 (ревью Астры, Н1);
    numpy-эталон compute_z_local_numpy считает классический MAD и для v3 эталоном не служит.
    """
    k = detection_ch4.build_annulus_kernel(inner_km=inner_km, outer_km=outer_km, pixel_size_km=RING_SCALE_M / 1000)
    kc = detection_ch4.build_annulus_count_kernel(inner_km=inner_km, outer_km=outer_km, pixel_size_km=RING_SCALE_M / 1000)
    z = detection_ch4.compute_z_local(
        v5500, k, ring_mask, target_band="v", reproject_crs=CRS, reproject_scale_m=RING_SCALE_M,
        min_annulus_count=ring_min_cells(inner_km, outer_km), annulus_count_kernel=kc,
        annulus_only=True, mad_floor_ppb=mad_floor)
    return z.select(["v_median_local", "v_mad_local", "v_n_local"]).rename(["med", "mad", "n_ring"])


def _pick_ring(base: ee.Image, ext: ee.Image, short: ee.Image) -> tuple[ee.Image, ee.Image, ee.Image]:
    """Медиана, MAD и число ячеек: основного кольца, где оно годно, иначе расширенного.

    Image.where не трогает замаскированный вход: при пустом основном кольце его медиана в маске, и
    base.where(short, ext) оставил бы ячейку без фона даже при годном расширенном кольце. Поэтому
    берётся расширенное и заменяется основным там, где основное годно: годное основное кольцо
    (не меньше своего порога) лежит внутри расширенного, значит расширенное там определено
    (ревью 2026-09-27, Н2а). Счётчики ячеек не маскируются, для них порядок безразличен.
    """
    med = ext.select("med").where(short.Not(), base.select("med"))
    mad = ext.select("mad").where(short.Not(), base.select("mad"))
    n_ring = base.select("n_ring").where(short, ext.select("n_ring"))
    return med, mad, n_ring


def exceedance(gas: str, comp: ee.Image, clean: ee.Image) -> ee.Image:
    """Превышение и z на рабочей сетке 2750 м; кольцо на 5500 м по чистым наблюдённым ячейкам.

    Кольцо годно, если в нём не меньше RING_MIN_FRACTION его ячеек; иначе берётся кольцо,
    расширенное на RING_EXTEND_KM, с тем же требованием к его собственному числу ячеек; если не
    годно и оно, ячейка маскируется.

    Полосы: v, exc (v − med), z, med, mad, n_ring, ring_extended, n, sza_med, observed, high_sza.
    """
    g = GAS[gas]
    outer_ext = g["outer_km"] + RING_EXTEND_KM
    need_base = ring_min_cells(g["inner_km"], g["outer_km"])
    need_ext = ring_min_cells(g["inner_km"], outer_ext)
    v5500 = _to_ring_scale(comp.select("v"))
    obs5500 = _to_ring_scale(comp.select("observed")).gte(0.5)
    ring_mask = clean.reproject(crs=CRS, scale=RING_SCALE_M).eq(1).And(obs5500).rename("m")
    base = _ring_stats(v5500, ring_mask, g["inner_km"], g["outer_km"], g["mad_floor"])
    ext = _ring_stats(v5500, ring_mask, g["inner_km"], outer_ext, g["mad_floor"])
    short = base.select("n_ring").lt(need_base)
    med, mad, n_ring = _pick_ring(base, ext, short)
    # доля от требования: при ≥ 1 кольцо годно (основное против своего порога, расширенное против своего)
    ring_ok = n_ring.divide(ee.Image.constant(need_base).where(short, need_ext))
    ring_extended = short.rename("ring_extended")

    # на рабочую сетку: композит — средним, статистика кольца — билинейно
    v_fine = comp.select("v").reproject(crs=CRS, scale=WORK_SCALE_M)  # через пирамиду продукта
    fine = lambda im: im.resample("bilinear").reproject(crs=CRS, scale=WORK_SCALE_M)
    med_f, mad_f = fine(med), fine(mad)
    sigma = mad_f.max(g["mad_floor"]).multiply(MAD_TO_SIGMA_GAUSSIAN)
    exc = v_fine.subtract(med_f).rename("exc")
    z = exc.divide(sigma).rename("z")
    valid = fine(ring_ok).gte(1)
    diag = (comp.select(["n", "sza_med", "observed", "high_sza"])
            .reproject(crs=CRS, scale=WORK_SCALE_M))
    values = (v_fine.rename("v").addBands(exc).addBands(z).addBands(med_f.rename("med"))
              .addBands(mad_f.rename("mad")).addBands(fine(n_ring).rename("n_ring"))
              .addBands(fine(ring_extended.toFloat()).gt(0.5).rename("ring_extended")).updateMask(valid))
    if DIAGNOSTICS_UNMASKED:
        # с 3.5.0 диагностики наблюдений (пролёты, угол Солнца, наблюдённость) не зависят от годности кольца:
        # у месяца-пропуска ряд хранит число пролётов и угол, а тип пропуска выводится по ним (решение
        # архитектора 2026-09-30, п. 6; ревью Астры 2.3). До 3.5.0 общая маска стирала их вместе с z.
        out = values.addBands(diag)
    else:
        out = values.addBands(diag).updateMask(valid)
    return out.copyProperties(comp, ["gas", "year", "month"])


def config_snapshot(gas: str, region_name: str, years: list[int]) -> dict:
    """Снимок параметров сборки слоёв текущим кодом (версия BUILD_VERSION)."""
    g = GAS[gas]
    snap = {"gas": gas, "region": region_name, "years": years, "algorithm_version": BUILD_VERSION,
            "crs": CRS, "work_scale_m": WORK_SCALE_M, "ring_scale_m": RING_SCALE_M,
            "ring_sampling": "work_scale_nearest", "ring_spread": "median_abs_local_excess",
            "min_orbits": MIN_ORBITS,
            "ring_min_fraction": RING_MIN_FRACTION,
            "ring_min_cells": ring_min_cells(g["inner_km"], g["outer_km"]),
            "ring_min_cells_extended": ring_min_cells(g["inner_km"], g["outer_km"] + RING_EXTEND_KM),
            "ring_extend_km": RING_EXTEND_KM, "clean_mask": CLEAN_MASK_ASSET, **g}
    if g["snow_max"] is not None:  # только там, где снежный фильтр вообще применяется (SO₂)
        snap["snow_per_orbit"] = SNOW_PER_ORBIT
    if BUILD_VERSION >= "3.5.0":  # охват маски и правило диагностик входят в params_hash новых слоёв
        snap["clean_mask_support_km"] = CLEAN_MASK_SUPPORT_KM
        snap["diagnostics_unmasked"] = DIAGNOSTICS_UNMASKED
    return snap
