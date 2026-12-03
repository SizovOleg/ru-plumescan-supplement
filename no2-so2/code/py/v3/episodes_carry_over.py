"""Перенос утверждённого перечня эпизодов NO₂/SO₂ между версиями каталога эпизодов.

Зачем. Идентификаторы полей (`NO2-F091`) и эпизодов (`E-NO2-20250930-NO2-F020`) назначаются заново при
каждой сборке и между версиями не совпадают, поэтому перечень эпизодов с известными событиями
(`top_episodes_known_events.json`, 27 записей, утверждён архитектором 2026-09-27) нельзя перенести на
новый каталог по номеру поля. Решение архитектора 2026-09-30 вечер, п. 8 (`docs/DNA_v3_interview.md`),
и черновик мутации DNA 3.2, §9 (`docs/v3/DNA_v3_amendments_consolidated_3.2.md`): перечень переносится
по газу, пролёту, дате и координатам группы; невоспроизведённые записи сохраняются с причиной.

Что читается у старой версии (по умолчанию 3.3.0, папка `v3lib.episodes_dir(old)`):

- `top_episodes_known_events.json`, массив `episodes`: `episode_id`, `gas`, `source_id`, `source_name`,
  `date`, `overpass_hour_utc`, `group_lon_deg`, `group_lat_deg`, `relation`, `confidence`; из шапки
  `window.radius_km` (радиус сопоставления с событиями). Номера пролёта (`orbit`) в перечне нет;
- `episodes_{gas}_{period}.geojson`, каталог той же версии: по `episode_id` берутся `orbit` (system:index
  гранулы L3), `t` (system:time_start, мс UTC) и `event_id`; `gas`, `date`, `source_id` и координаты
  группы обязаны совпасть с перечнем, иначе отказ;
- `v3lib.catalog_dir(old)/sources_{gas}_{period}.geojson`, поля `level = field`: центроид старого поля
  (выбор между равноудалёнными записями новой версии и координаты записи без группы); необязателен.

Что читается у новой версии (по умолчанию `v3lib.ALGORITHM_VERSION`, папка `v3lib.episodes_dir(new)`):

- `episodes_{gas}_{period}.geojson` обязателен для каждого газа перечня: без него отказ, отчёт не
  пишется. Для версий новее 3.3.0 обязателен и манифест комплекта `<geojson>.manifest.json` с sha256
  GeoJSON и CSV (ревью A-P0-5). Из записей: `episode_id`, `event_id`, `source_id`, `tier`, `orbit`, `t`,
  `date`, `group_lon_deg`, `group_lat_deg`, `z_rule`; происхождение каждой записи (`params_hash`,
  `config_id`, `algorithm_version`, `catalog_hash`, `run_id`) сверяется с `config`. Из `config`:
  параметры правила (`rule`, `rule_measure`, `z`, `c`, `a`, `coverage`, `min_rows`, `min_clean`,
  `norm_keys`), прочитанные сборкой таблицы (`files`) и ширина окна (`window_km`);
- только для причин невоспроизведения: таблицы «источник × пролёт» `rows_{gas}_{yyyy}_{mm}.csv` (или
  склейка `rows_{gas}_{period}.csv`) с манифестами скачивания (sha256; без манифеста таблица версии
  новее 3.3.0 не читается), `rows_{gas}_*.provenance.json` (ключи `assets`: выгруженные месяцы),
  `export_state.json` (`failed`: газ, год, месяц, ошибка экспорта);
- `v3lib.catalog_dir(new)/sources_{gas}_{period}.geojson`, поля `level = field`: окна (поле плюс
  `window_km`, буфер в EPSG:6931, как в `episodes_export`) и центроиды полей;
- необязательно `compare_v{new}_vs_v{old}_ids_{gas}.csv` (`compare_catalog_versions.py`): в какие поля
  новой версии пространственно перешло старое поле; идёт только в примечание.

Сопоставление. Кандидаты: записи нового каталога того же газа на том же пролёте: совпал `orbit`, а
если идентификатор гранулы другой, то та же дата и |Δt| не больше OVERPASS_TOL_MIN минут (ключ `t`;
период орбиты около 100 минут, соседние пролёты не спутать). Расстояние геодезическое (WGS84) между
центроидом группы старой записи и центроидом группы кандидата; у кандидата без группы берётся центроид
его поля. Одна группа в окнах соседних полей даёт по записи каждому полю, центроиды таких записей
различаются на доли шага сетки, поэтому из кандидатов не дальше GRID_KM (шаг сетки 2,75 км) от
ближайшего берётся тот, чьё поле ближе к старому полю; затем меньшее расстояние, больший z, меньший id.

Статусы:

- «воспроизведён»: тот же пролёт, расстояние не больше `--max-km`;
- «воспроизведён с изменением»: тот же пролёт, ближайшая группа дальше `--max-km`, но не дальше
  `--near-km` (по умолчанию `window.radius_km` перечня, 50 км: в этом радиусе группе сопоставлялись
  известные события, отношение к событию тогда нужно перепроверить);
- «не воспроизведён»: на пролёте нет эпизода ближе `--near-km`. Причина по данным новой версии, по
  порядку: нет таблицы месяца (пропуск экспорта, ошибка из `export_state.json`); пролёта нет в таблице
  месяца; окно источника отсутствует (центроид группы дальше `window_km` от всех полей нового
  каталога); иначе правило сборки на строках окон этого пролёта (функции `episodes_calibrate`: меры,
  покрытие, порог `n_clean`, z источника по `norm_keys`, компактность, пик): «аномалия ниже порога»
  (z < Z) или «иное» с тем, что не прошло. Если для причины нет данных: «причина не установлена: нет
  <файла>».

Порог `--max-km` 30 км. (1) В каталоге 3.3.0 записи одного пролёта с общей группой расходятся по
центроиду до 11,8 км (группа ищется внутри окна своего поля), а разные группы одного пролёта не ближе
55,3 км (`docs/v3/episodes/episodes_events_2019-2025.md`, раздел о пороге связи): порог в этом
промежутке отделяет «ту же группу» от «другой». (2) При смене окна центроид группы может сместиться на
величину самой группы: эквивалентный радиус групп перечня до 25,3 км (медиана около 7 км), граница
поля между версиями сдвигается на 1-2 ячейки сетки 2,75 км. 30 км: буфер окна 25 км плюс две ячейки,
больше наибольшего радиуса группы и меньше 55,3 км. Для сравнения: медианный эквивалентный радиус поля
около 5 км, у 90 % полей NO₂ до 31 км (3.3.0 и 3.5.0).

Выход: `{папка новой версии}/carry_over_{period}.md` и `.json` с теми же записями, сводкой по статусам,
газам и причинам и происхождением (имена и sha256 входных файлов, пороги, дата, версия критерия,
`params_hash` и `run_id` переноса, происхождение обоих каталогов эпизодов). Длинное и среднее тире в
выходе заменяются дефисом.

Самопроверка `--self-check`: старый перечень против старой же версии; каждая запись должна выйти
«воспроизведён» с нулевым расстоянием и тем же `episode_id`. При самопроверке файлы пишутся только
с `--out-dir`. `--dry`: посчитать и напечатать сводку без записи файлов. GEE не используется.

Использование:
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_carry_over.py --self-check
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_carry_over.py --new-version 3.5.0 --dry
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_carry_over.py --new-version 3.5.0 --max-km 30
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from pyproj import Geod, Transformer
from shapely.geometry import Point, shape
from shapely.ops import transform as shp_transform

sys.path.insert(0, str(Path(__file__).resolve().parent))
import episodes_calibrate as cal  # noqa: E402  меры строки, z источника, правило: арифметика сборки
import v3lib  # noqa: E402  папки версий, манифесты, sha256

_REPO_ROOT = Path(__file__).resolve().parents[3]
PERIOD = "2019-2025"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
OLD_VERSION = "3.3.0"
LEGACY_VERSION = "3.3.0"      # каталоги этой версии собраны до манифестов комплекта и таблиц
KNOWN_NAME = "top_episodes_known_events.json"
MAX_KM = 30.0                 # порог «воспроизведён», обоснование в шапке
NEAR_KM = 50.0                # «воспроизведён с изменением», если в перечне нет window.radius_km
GRID_KM = v3lib.WORK_SCALE_M / 1000.0   # шаг рабочей сетки 2,75 км
OVERPASS_TOL_MIN = 10.0       # допуск по времени пролёта, если идентификатор гранулы другой
WINDOW_KM = 25.0              # окно поля, если в config каталога нет window_km
CRITERION = "episodes-carry-over-2026-10-06"
GEOD = Geod(ellps="WGS84")
DASHES = (chr(0x2014), chr(0x2013))   # длинное и среднее тире: в выходе запрещены
STATUS_ORDER = ("reproduced", "changed", "not_reproduced")
STATUS_RU = {"reproduced": "воспроизведён", "changed": "воспроизведён с изменением",
             "not_reproduced": "не воспроизведён"}
REASON_ORDER = ("month_missing", "overpass_missing", "no_window", "below_threshold", "other", "undetermined")
REASON_RU = {"month_missing": "нет таблицы месяца в новой версии (пропуск экспорта)",
             "overpass_missing": "пролёта нет в таблице месяца",
             "no_window": "окно источника в новом каталоге отсутствует",
             "below_threshold": "пролёт есть, но аномалия ниже порога",
             "other": "иное",
             "undetermined": "причина не установлена"}
ACC_RU = {"reliable": "надёжные", "candidate": "кандидаты"}   # ярус приёмки записи (episodes_build, 2026-10-11)
KNOWN_KEYS = ("episode_id", "gas", "source_id", "date")
PROV_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "run_id")
RULE_KEYS = ("rule_measure", "z", "c", "coverage", "min_rows", "min_clean", "norm_keys")
# порядок вердиктов правила по близости к прохождению: первый в списке объясняет запись
VERDICT_RANK = {"passes": 0, "below_z": 1, "compactness": 2, "below_a": 3, "z_undefined": 4,
                "n_clean": 5, "coverage": 6, "no_row": 7}
MONTH_FILE_RE = re.compile(r"^rows_(NO2|SO2)_(\d{4})_(\d{2})\.csv$")
_FWD = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True)
_INV = Transformer.from_crs(v3lib.CRS, "EPSG:4326", always_xy=True)


# ---------------------------------------------------------------- мелкие помощники

def clean(obj: object) -> object:
    """Строки без длинного и среднего тире, рекурсивно по словарям и спискам."""
    if isinstance(obj, str):
        for d in DASHES:
            obj = obj.replace(d, "-")
        return obj
    if isinstance(obj, dict):
        return {clean(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    return obj


def num(v: object) -> float | None:
    """Число или None (пусто, NaN, не число)."""
    if v is None or v == "":
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def fnum(v: object, nd: int = 1) -> str:
    x = num(v)
    return "нет" if x is None else f"{x:.{nd}f}".replace(".", ",")


def rel(path: Path) -> str:
    """Путь относительно корня репозитория (если внутри), в виде posix."""
    p = Path(path).resolve()
    try:
        return p.relative_to(_REPO_ROOT).as_posix()
    except ValueError:
        return p.as_posix()


def vtag(version: str) -> str:
    return "v" + version.replace(".", "")


def geo_km(lon1: float, lat1: float, lon2: float, lat2: float) -> float:
    """Геодезическое расстояние WGS84, км."""
    _, _, d = GEOD.inv(lon1, lat1, lon2, lat2)
    return d / 1000.0


def orbit_head(orbit: object) -> str:
    """Начало пролёта из system:index гранулы (`20250930T065108_...` -> `20250930T065108`)."""
    return str(orbit).split("_")[0]


class Inputs:
    """Входные файлы прогона: роль, газ, путь, sha256 (для происхождения отчёта)."""

    def __init__(self) -> None:
        self.items: dict[str, dict] = {}

    def add(self, role: str, path: Path, gas: str | None = None) -> None:
        key = str(Path(path).resolve())
        if key not in self.items:
            self.items[key] = {"role": role, "gas": gas, "path": rel(path), "sha256": v3lib.file_sha256(path)}

    def listing(self) -> list[dict]:
        return sorted(self.items.values(), key=lambda d: (d["role"], d["gas"] or "", d["path"]))


@dataclass
class Setup:
    """Что с чем сравнивается: перечень, версии и их папки, пороги."""
    known: Path
    old_version: str
    new_version: str
    old_dir: Path
    old_catalog_dir: Path
    new_dir: Path
    new_catalog_dir: Path
    period: str = PERIOD
    max_km: float = MAX_KM
    near_km: float | None = None


def version_dirs(version: str) -> tuple[Path, Path]:
    """Папки эпизодов и каталога источников версии по v3lib."""
    if version not in v3lib.EPISODES_DIRS or version not in v3lib.CATALOG_DIRS:
        raise SystemExit(f"версия {version} не описана в v3lib.EPISODES_DIRS и CATALOG_DIRS; "
                         "папки задаются ключами --old-dir, --new-dir и т. п.")
    return v3lib.episodes_dir(version), v3lib.catalog_dir(version)


# ---------------------------------------------------------------- загрузка

def load_known(path: Path) -> dict:
    """Перечень известных эпизодов: непустой, обязательные поля заполнены, id не повторяются."""
    if not path.exists():
        raise SystemExit(f"нет перечня {rel(path)}")
    doc = json.loads(path.read_text(encoding="utf-8"))
    eps = doc.get("episodes") or []
    if not eps:
        raise SystemExit(f"{path.name}: в перечне нет записей")
    bad = [e.get("episode_id") for e in eps if any(e.get(k) in (None, "") for k in KNOWN_KEYS)]
    if bad:
        raise SystemExit(f"{path.name}: у записей {bad} не заполнены {KNOWN_KEYS}")
    dup = [k for k, n in Counter(e["episode_id"] for e in eps).items() if n > 1]
    if dup:
        raise SystemExit(f"{path.name}: повторяются episode_id {dup}")
    unknown = sorted({e["gas"] for e in eps} - set(GASES))
    if unknown:
        raise SystemExit(f"{path.name}: неизвестные газы {unknown}")
    return doc


def load_episodes(ep_dir: Path, gas: str, period: str, version: str) -> dict:
    """Каталог эпизодов версии: GeoJSON, манифест комплекта, происхождение каждой записи."""
    gj = ep_dir / f"episodes_{gas}_{period}.geojson"
    csv_path = gj.with_suffix(".csv")
    if not gj.exists():
        raise SystemExit(f"нет каталога эпизодов {rel(gj)}")
    doc = json.loads(gj.read_text(encoding="utf-8"))
    mp = v3lib.manifest_path(gj)
    if mp.exists():
        man = json.loads(mp.read_text(encoding="utf-8"))
        got = {"geojson_sha256": v3lib.file_sha256(gj)}
        if csv_path.exists():
            got["csv_sha256"] = v3lib.file_sha256(csv_path)
        elif man.get("csv_sha256"):
            raise SystemExit(f"{gj.name}: в манифесте комплекта есть CSV, а файла {csv_path.name} нет")
        bad = sorted(k for k, v in got.items() if man.get(k) != v)
        if bad:
            raise SystemExit(f"{gj.name}: файлы не совпадают с манифестом комплекта: {bad}")
    elif version != LEGACY_VERSION:
        raise SystemExit(f"{gj.name}: нет манифеста комплекта, каталог версии {version} не принимается (ревью A-P0-5)")
    cfg = doc.get("config") or {}
    if str(cfg.get("algorithm_version")) != version:
        raise SystemExit(f"{gj.name}: каталог собран на слоях {cfg.get('algorithm_version')}, ожидается {version}")
    if cfg.get("gas") not in (None, gas):
        raise SystemExit(f"{gj.name}: в config газ {cfg.get('gas')}, ожидается {gas}")
    if version != LEGACY_VERSION:
        empty = [k for k in PROV_KEYS if cfg.get(k) in (None, "")]
        if empty:
            raise SystemExit(f"{gj.name}: в config нет обязательного происхождения {empty}")
        v3lib.check_episode_config(cfg, gj.name)  # слои 3.5.0 и новее: полная конфигурация выпуска (2026-10-11)
    recs = [dict(f.get("properties") or {}) for f in doc.get("features") or []]
    for r in recs:
        diff = {k: (r.get(k), cfg.get(k)) for k in PROV_KEYS if str(r.get(k)) != str(cfg.get(k))}
        if diff:
            raise SystemExit(f"{gj.name}: запись {r.get('episode_id')} другого происхождения: {diff}")
        if r.get("gas") != gas:
            raise SystemExit(f"{gj.name}: запись {r.get('episode_id')} газа {r.get('gas')}")
    ids = [r.get("episode_id") for r in recs]
    if len(set(ids)) != len(ids):
        raise SystemExit(f"{gj.name}: episode_id повторяются")
    files = [gj] + [p for p in (csv_path, mp) if p.exists()]
    return {"gas": gas, "path": gj, "config": cfg, "recs": recs, "by_id": dict(zip(ids, recs)), "files": files}


def load_fields(cat_dir: Path, gas: str, period: str, version: str) -> dict | None:
    """Поля каталога источников (level = field) в EPSG:6931 с центроидами; None, если файла нет."""
    path = cat_dir / f"sources_{gas}_{period}.geojson"
    if not path.exists():
        return None
    src = json.loads(path.read_text(encoding="utf-8"))
    feats = src.get("features") or []
    vers = {str(f["properties"]["algorithm_version"]) for f in feats
            if f.get("properties", {}).get("algorithm_version") is not None}
    if vers and vers != {version}:
        raise SystemExit(f"{rel(path)}: поля собраны на слоях {sorted(vers)}, ожидается {version}")
    fields: dict[str, dict] = {}
    for f in feats:
        p = f["properties"]
        if p.get("level") != "field":
            continue
        poly = shp_transform(_FWD.transform, shape(f["geometry"]))
        c = poly.centroid
        lon, lat = _INV.transform(c.x, c.y)
        fields[p["id"]] = {"poly": poly, "x": c.x, "y": c.y, "lon": lon, "lat": lat}
    return {"path": path, "fields": fields}


def load_id_map(cat_dir: Path, old_version: str, new_version: str, gas: str) -> dict | None:
    """Таблица соответствия полей `compare_catalog_versions.py`: старое поле -> новые поля."""
    path = cat_dir / f"compare_{vtag(new_version)}_vs_{vtag(old_version)}_ids_{gas}.csv"
    if not path.exists():
        return None
    out: dict[str, list[str]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            for oid in (row.get("old_ids") or "").split(";"):
                if oid:
                    out[oid].append(row["new_id"])
    return {"path": path, "map": dict(out)}


def month_tables(ep_dir: Path, gas: str, cfg: dict) -> dict:
    """Какие месяцы новой версии имеют таблицу строк, по всем доступным признакам.

    Признаки: таблицы, прочитанные сборкой (`config.files`), ключи `assets` в
    `rows_{gas}_*.provenance.json`, месячные CSV на диске. Ошибки экспорта по месяцам берутся из
    `export_state.json` (`failed`). `known` ложно, если ни одного признака нет.
    """
    months: set[str] = set()
    evidence: list[str] = []
    files: list[Path] = []
    names = [Path(str(f)).name for f in (cfg.get("files") or [])]
    m_cfg = {f"{m.group(2)}-{m.group(3)}" for n in names
             if (m := MONTH_FILE_RE.match(n)) and m.group(1) == gas}
    if m_cfg:
        months |= m_cfg
        evidence.append("config.files")
    for p in sorted(ep_dir.glob(f"rows_{gas}_*.provenance.json")):
        months |= set((json.loads(p.read_text(encoding="utf-8")).get("assets") or {}).keys())
        evidence.append(p.name)
        files.append(p)
    disk = {f"{m.group(2)}-{m.group(3)}" for p in ep_dir.glob(f"rows_{gas}_*.csv")
            if (m := MONTH_FILE_RE.match(p.name)) and m.group(1) == gas}
    if disk:
        months |= disk
        evidence.append("месячные CSV")
    failed: dict[str, str] = {}
    state = ep_dir / "export_state.json"
    if state.exists():
        files.append(state)
        for item in json.loads(state.read_text(encoding="utf-8")).get("failed") or []:
            if len(item) >= 3 and item[0] == gas:
                failed[f"{int(item[1])}-{int(item[2]):02d}"] = str(item[3]).strip() if len(item) > 3 else ""
    return {"months": months, "known": bool(evidence), "evidence": evidence, "failed": failed, "files": files}


def read_rows_file(path: Path, version: str, cache: dict) -> tuple[pd.DataFrame | None, str | None]:
    """Таблица строк, сверенная с манифестом скачивания; (None, почему) если читать нельзя."""
    key = str(path.resolve())
    if key in cache:
        return cache[key]
    mp = v3lib.manifest_path(path)
    res: tuple[pd.DataFrame | None, str | None]
    if mp.exists():
        man = json.loads(mp.read_text(encoding="utf-8"))
        months = man.get("months") or {"": man}
        alien = sorted({str(m.get("algorithm_version")) for m in months.values()
                        if m.get("algorithm_version") not in (None, version)})
        if man.get("sha256") is not None and man["sha256"] != v3lib.file_sha256(path):
            res = (None, f"{path.name} не совпадает с sha256 манифеста")
        elif alien:
            res = (None, f"{path.name} скачан по слоям {alien}, ожидается {version}")
        else:
            res = (pd.read_csv(path), None)
    elif version != LEGACY_VERSION:
        res = (None, f"манифеста скачивания у {path.name}")
    else:
        res = (pd.read_csv(path), None)
    cache[key] = res
    return res


def month_rows(ep_dir: Path, version: str, gas: str, period: str, months: list[str],
               cache: dict) -> tuple[pd.DataFrame | None, list[Path], str | None]:
    """Строки газа за месяцы: месячные CSV, иначе склейка периода. (кадр, файлы, чего не хватило)."""
    frames: list[pd.DataFrame] = []
    used: list[Path] = []
    for ym in months:
        y, m = ym.split("-")
        path = ep_dir / f"rows_{gas}_{y}_{m}.csv"
        comb = ep_dir / f"rows_{gas}_{period}.csv"
        if path.exists():
            df, note = read_rows_file(path, version, cache)
            if df is None:
                return None, used, note
            frames.append(df)
            used.append(path)
        elif comb.exists():
            df, note = read_rows_file(comb, version, cache)
            if df is None:
                return None, used, note
            part = df[(df["year"] == int(y)) & (df["month"] == int(m))]
            if part.empty:
                return None, used, f"строк месяца {ym} в {comb.name}"
            frames.append(part)
            if comb not in used:
                used.append(comb)
        else:
            return None, used, path.name
    out = pd.concat(frames, ignore_index=True)
    out = out[out["gas"] == gas]
    # склейка периода и месячные файлы пересекаются: пара (источник, пролёт) уникальна, как в cal.load_rows
    out = out.drop_duplicates(subset=["source_id", "orbit"], keep="first").reset_index(drop=True)
    return out, used, None


# ---------------------------------------------------------------- сопоставление

def overpass_key(rec: dict, orbit: str, t_ms: float | None, date: str) -> str | None:
    """Тот же пролёт: совпал orbit, иначе та же дата и |Δt| не больше допуска."""
    if rec.get("orbit") is not None and str(rec["orbit"]) == str(orbit):
        return "orbit"
    tn = num(rec.get("t"))
    if t_ms is not None and tn is not None and str(rec.get("date")) == date \
            and abs(tn - t_ms) <= OVERPASS_TOL_MIN * 60000.0:
        return "t"
    return None


def overpass_mask(df: pd.DataFrame, orbit: str, t_ms: float | None, date: str) -> pd.Series:
    """Строки таблицы на том же пролёте (то же правило, что overpass_key)."""
    hit = df["orbit"].astype(str) == str(orbit)
    if t_ms is not None:
        near = (df["date"].astype(str) == date) & ((pd.to_numeric(df["t"], errors="coerce") - t_ms).abs()
                                                   <= OVERPASS_TOL_MIN * 60000.0)
        hit = hit | near
    return hit


def rec_point(rec: dict, fields: dict | None) -> tuple[float, float, str] | None:
    """Координаты записи: центроид группы, иначе центроид поля; None, если нет ни того ни другого."""
    lon, lat = num(rec.get("group_lon_deg")), num(rec.get("group_lat_deg"))
    if lon is not None and lat is not None:
        return lon, lat, "group"
    f = (fields or {}).get("fields", {}).get(rec.get("source_id"))
    if f is not None:
        return f["lon"], f["lat"], "field"
    return None


def status_of(km: float, max_km: float, near_km: float) -> str:
    if km <= max_km:
        return "reproduced"
    return "changed" if km <= near_km else "not_reproduced"


def resolve_old(e: dict, old_cat: dict, old_fields: dict | None) -> dict:
    """Старая запись перечня с пролётом из каталога своей версии; перечень и каталог обязаны совпасть."""
    r = old_cat["by_id"].get(e["episode_id"])
    if r is None:
        raise SystemExit(f"{e['episode_id']}: записи нет в {rel(old_cat['path'])}, пролёт не определить")
    for k in ("gas", "date", "source_id"):
        if str(r.get(k)) != str(e.get(k)):
            raise SystemExit(f"{e['episode_id']}: {k} в перечне {e.get(k)!r}, в каталоге {r.get(k)!r}")
    if r.get("orbit") in (None, ""):
        raise SystemExit(f"{e['episode_id']}: в каталоге {rel(old_cat['path'])} нет orbit")
    pt_list, pt_cat = rec_point(e, None), rec_point(r, None)
    if pt_list and pt_cat and (abs(pt_list[0] - pt_cat[0]) > 1e-6 or abs(pt_list[1] - pt_cat[1]) > 1e-6):
        raise SystemExit(f"{e['episode_id']}: координаты группы в перечне {pt_list[:2]}, в каталоге {pt_cat[:2]}")
    pt = pt_list or pt_cat or rec_point(r, old_fields)
    if pt is None:
        raise SystemExit(f"{e['episode_id']}: нет ни координат группы, ни поля старой версии")
    f = (old_fields or {}).get("fields", {}).get(e["source_id"])
    return {"episode_id": e["episode_id"], "gas": e["gas"], "date": str(e["date"]), "orbit": str(r["orbit"]),
            "t": num(r.get("t")), "event_id": r.get("event_id"), "source_id": e["source_id"],
            "source_name": e.get("source_name"), "overpass_hour_utc": e.get("overpass_hour_utc"),
            "lon": pt[0], "lat": pt[1], "point": pt[2], "field_xy": (f["x"], f["y"]) if f else None,
            "relation": e.get("relation"), "confidence": e.get("confidence"), "tier": r.get("tier")}


def match_overpass(old: dict, new_cat: dict, new_fields: dict | None, max_km: float, near_km: float) -> dict:
    """Кандидаты нового каталога на том же пролёте, ближайший и выбранный (см. шапку)."""
    cands = []
    for r in new_cat["recs"]:
        key = overpass_key(r, old["orbit"], old["t"], old["date"])
        if key is None:
            continue
        pt = rec_point(r, new_fields)
        km = None if pt is None else geo_km(old["lon"], old["lat"], pt[0], pt[1])
        nf = (new_fields or {}).get("fields", {}).get(r.get("source_id"))
        field_km = None
        if old["field_xy"] is not None and nf is not None:
            field_km = math.hypot(nf["x"] - old["field_xy"][0], nf["y"] - old["field_xy"][1]) / 1000.0
        cands.append({"rec": r, "km": km, "point": pt[2] if pt else None, "key": key, "field_km": field_km})
    measured = [c for c in cands if c["km"] is not None]
    if not measured:
        return {"status": "not_reproduced", "chosen": None, "cands": cands, "best_km": None}
    best = min(c["km"] for c in measured)
    st = status_of(best, max_km, near_km)
    pool = [c for c in measured if c["km"] <= best + GRID_KM and status_of(c["km"], max_km, near_km) == st]

    def order(c: dict) -> tuple:
        z = num(c["rec"].get("z_rule"))
        return (math.inf if c["field_km"] is None else c["field_km"], c["km"],
                math.inf if z is None else -z, str(c["rec"].get("episode_id")))

    # дальше --near-km запись не переносится: новый id пуст, далёкий эпизод пролёта идёт в примечание
    chosen = None if st == "not_reproduced" else min(pool, key=order)
    return {"status": st, "chosen": chosen, "cands": cands, "best_km": best}


# ---------------------------------------------------------------- причины невоспроизведения

def rule_verdicts(df: pd.DataFrame, cfg: dict, source_ids: list[str], old: dict) -> list[dict]:
    """Правило сборки на строках окон этого пролёта: где и почему строка не стала эпизодом.

    Порядок фильтров как в `episodes_build`: меры строки, покрытие окна, порог `n_clean`, z источника по
    `norm_keys` (не меньше `min_rows` строк), затем z, компактность и пик.
    """
    measure, z_thr, c_max = str(cfg["rule_measure"]), float(cfg["z"]), float(cfg["c"])
    a_min = float(cfg.get("a") or 0.0)
    coverage, min_clean, min_rows = float(cfg["coverage"]), int(cfg["min_clean"]), int(cfg["min_rows"])
    keys = tuple(cfg["norm_keys"])
    full = cal.add_measures(df)
    el = cal.add_z(cal.drop_low_clean(cal.eligible(full, coverage), min_clean), min_rows, keys=keys)
    on_full = overpass_mask(full, old["orbit"], old["t"], old["date"])
    on_el = overpass_mask(el, old["orbit"], old["t"], old["date"])
    out = []
    for sid in source_ids:
        hit = full[on_full & (full["source_id"] == sid)]
        if hit.empty:
            out.append({"source_id": sid, "verdict": "no_row"})
            continue
        row = hit.iloc[0]
        v = {"source_id": sid, "cover": num(row["cover"]), "n_clean": num(row["n_clean"]),
             "a_max": num(row["a_max"]), "m3": num(row["m3"]), "z": None}
        e = el[on_el & (el["source_id"] == sid)]
        if not (v["cover"] is not None and v["cover"] >= coverage):
            v["verdict"] = "coverage"
        elif e.empty:
            v["verdict"] = "n_clean"
        else:
            erow = e.iloc[0]
            v["z"] = num(erow[f"z_{measure}"])
            grp = el
            for k in keys:
                grp = grp[grp[k] == erow[k]]
            v["n_rows"] = int(len(grp))
            if v["z"] is None:
                v["verdict"] = "z_undefined"
            elif v["z"] < z_thr:
                v["verdict"] = "below_z"
            elif not (v["m3"] is not None and v["m3"] <= c_max):
                v["verdict"] = "compactness"
            elif a_min > 0 and not (v["a_max"] is not None and v["a_max"] >= a_min):
                v["verdict"] = "below_a"
            else:
                v["verdict"] = "passes"
        out.append(v)
    return sorted(out, key=lambda v: (VERDICT_RANK[v["verdict"]], -(v.get("z") or -math.inf), v["source_id"]))


def verdict_text(v: dict, cfg: dict) -> str:
    sid, kind = v["source_id"], v["verdict"]
    if kind == "no_row":
        return f"{sid}: строки окна на пролёте нет (годных ячеек окна меньше порога выгрузки)"
    if kind == "coverage":
        return f"{sid}: покрытие окна {fnum(v['cover'], 2)} < {fnum(cfg['coverage'], 2)}"
    if kind == "n_clean":
        return f"{sid}: чистых ячеек пролёта {fnum(v['n_clean'], 0)} < {cfg['min_clean']}"
    if kind == "z_undefined":
        return (f"{sid}: z не определён (строк источника в выборке нормировки {v.get('n_rows')}, "
                f"минимум {cfg['min_rows']}, или MAD = 0)")
    if kind == "below_z":
        return f"{sid}: z = {fnum(v['z'], 2)} < {fnum(cfg['z'], 1)} (a_max = {fnum(v['a_max'], 2)})"
    if kind == "compactness":
        return f"{sid}: z = {fnum(v['z'], 2)}, но компактность {fnum(v['m3'], 3)} > {fnum(cfg['c'], 2)}"
    if kind == "below_a":
        return f"{sid}: z = {fnum(v['z'], 2)}, но a_max = {fnum(v['a_max'], 2)} < {fnum(cfg.get('a'), 2)}"
    return f"{sid}: строка проходит правило (z = {fnum(v['z'], 2)}), а записи нового каталога у группы нет"


def explain(old: dict, ctx: dict) -> tuple[str, str]:
    """Причина невоспроизведения по данным новой версии (порядок в шапке модуля)."""
    gas, ym = old["gas"], old["date"][:7]
    new, period = ctx["setup"].new_version, ctx["setup"].period
    cfg, tables, fields = ctx["new_cat"][gas]["config"], ctx["tables"][gas], ctx["new_fields"][gas]
    y, m = ym.split("-")
    if tables["known"] and ym not in tables["months"]:
        err = tables["failed"].get(ym)
        return "month_missing", (f"нет таблицы месяца {ym} в версии {new} (пропуск экспорта"
                                 + (f": {err}" if err else "") + ")")
    missing: list[str] = []
    df = None
    if not tables["known"]:
        missing.append(f"rows_{gas}_{y}_{m}.csv и rows_{gas}_*.provenance.json")
    else:
        need = [ym] if {"year", "month"} <= set(cfg.get("norm_keys") or []) else sorted(tables["months"])
        df, used, note = month_rows(ctx["setup"].new_dir, new, gas, period, need, ctx["rows_cache"])
        for p in used:
            ctx["inputs"].add("new_rows", p, gas)
            mp = v3lib.manifest_path(p)
            if mp.exists():
                ctx["inputs"].add("new_rows_manifest", mp, gas)
        if df is None:
            missing.append(note)
    if df is not None and not overpass_mask(df, old["orbit"], old["t"], old["date"]).any():
        return "overpass_missing", (f"пролёта {orbit_head(old['orbit'])} нет в таблице месяца {ym} версии {new} "
                                    "(ни одно окно не набрало годных ячеек или пролёт снят воротами)")
    inside: list[str] = []
    if fields is None:
        missing.append(f"sources_{gas}_{period}.geojson")
    else:
        window_km = float(cfg.get("window_km") or WINDOW_KM)
        x, y_ = _FWD.transform(old["lon"], old["lat"])
        pt = Point(x, y_)
        dists = sorted((f["poly"].distance(pt) / 1000.0, fid) for fid, f in fields["fields"].items())
        inside = [fid for d, fid in dists if d <= window_km]
        if not inside:
            near = f" (ближайшее поле {dists[0][1]} в {fnum(dists[0][0])} км)" if dists else ""
            return "no_window", (f"окно источника в новом каталоге отсутствует: центроид группы дальше "
                                 f"{fnum(window_km, 0)} км от всех полей версии {new}{near}")
    if missing:
        return "undetermined", "причина не установлена: нет " + ", ".join(missing)
    absent = [k for k in RULE_KEYS if cfg.get(k) in (None, "", [])]
    if absent:
        return "undetermined", f"причина не установлена: в config каталога {new} нет параметров правила {absent}"
    verdicts = rule_verdicts(df, cfg, inside, old)
    text = "; ".join(verdict_text(v, cfg) for v in verdicts)
    if verdicts[0]["verdict"] == "below_z":
        return "below_threshold", f"аномалия ниже порога: {text}"
    return "other", f"иное: {text}"


# ---------------------------------------------------------------- прогон

def carry_over(setup: Setup) -> dict:
    """Перенос перечня: записи с новым id, расстоянием, статусом и причиной, сводка, происхождение."""
    if not setup.max_km > 0:
        raise SystemExit(f"--max-km должен быть больше нуля, задано {setup.max_km}")
    inputs = Inputs()
    known = load_known(setup.known)
    inputs.add("known_list", setup.known)
    near_km = setup.near_km
    if near_km is None:
        near_km = float((known.get("window") or {}).get("radius_km") or NEAR_KM)
    if near_km < setup.max_km:
        raise SystemExit(f"--near-km ({near_km}) меньше --max-km ({setup.max_km})")
    gases = [g for g in GASES if any(e["gas"] == g for e in known["episodes"])]
    # без каталога эпизодов новой версии перенос не выполняется: пустой отчёт молча не пишется
    missing = [f"episodes_{g}_{setup.period}.geojson" for g in gases
               if not (setup.new_dir / f"episodes_{g}_{setup.period}.geojson").exists()]
    if missing:
        raise SystemExit(f"у версии {setup.new_version} нет каталога эпизодов в {rel(setup.new_dir)}: нет "
                         f"{', '.join(missing)}; перенос не выполняется, отчёт не пишется")
    ctx: dict = {"setup": setup, "inputs": inputs, "rows_cache": {}, "new_cat": {}, "tables": {},
                 "new_fields": {}}
    old_cat, old_fields, id_maps = {}, {}, {}
    for g in gases:
        old_cat[g] = load_episodes(setup.old_dir, g, setup.period, setup.old_version)
        ctx["new_cat"][g] = load_episodes(setup.new_dir, g, setup.period, setup.new_version)
        old_fields[g] = load_fields(setup.old_catalog_dir, g, setup.period, setup.old_version)
        ctx["new_fields"][g] = load_fields(setup.new_catalog_dir, g, setup.period, setup.new_version)
        ctx["tables"][g] = month_tables(setup.new_dir, g, ctx["new_cat"][g]["config"])
        id_maps[g] = None if setup.new_version == setup.old_version else \
            load_id_map(setup.new_catalog_dir, setup.old_version, setup.new_version, g)
        for p in old_cat[g]["files"]:
            inputs.add("old_episodes", p, g)
        for p in ctx["new_cat"][g]["files"]:
            inputs.add("new_episodes", p, g)
        if old_fields[g]:
            inputs.add("old_sources", old_fields[g]["path"], g)
        if ctx["new_fields"][g]:
            inputs.add("new_sources", ctx["new_fields"][g]["path"], g)
        for p in ctx["tables"][g]["files"]:
            inputs.add("new_rows_provenance" if p.name.endswith(".provenance.json") else "new_export_state", p, g)
        if id_maps[g]:
            inputs.add("field_id_map", id_maps[g]["path"], g)

    records = []
    for e in known["episodes"]:
        g = e["gas"]
        old = resolve_old(e, old_cat[g], old_fields[g])
        res = match_overpass(old, ctx["new_cat"][g], ctx["new_fields"][g], setup.max_km, near_km)
        ch = res["chosen"]
        notes: list[str] = []
        rec = {"event": old["event_id"], "gas": g, "date": old["date"], "orbit": old["orbit"], "t": old["t"],
               "overpass_hour_utc": old["overpass_hour_utc"], "old_episode_id": old["episode_id"],
               "old_source_id": old["source_id"], "old_source_name": old["source_name"],
               "old_lon_deg": old["lon"], "old_lat_deg": old["lat"], "old_point": old["point"],
               "relation": old["relation"], "confidence": old["confidence"],
               "status": res["status"], "status_ru": STATUS_RU[res["status"]],
               "new_episode_id": None, "new_source_id": None, "new_event_id": None, "new_tier": None,
               "new_acceptance_tier": None,
               "new_z_rule": None, "new_point": None, "distance_km": None, "match_key": None,
               "new_within_max_km": [], "overpass_candidates": len(res["cands"]),
               "reason_code": None, "reason": None, "field_map": None, "notes": notes}
        if ch is not None:
            r = ch["rec"]
            rec.update({"new_episode_id": r.get("episode_id"), "new_source_id": r.get("source_id"),
                        "new_event_id": r.get("event_id"), "new_tier": r.get("tier"),
                        # ярус приёмки записи новой версии (правило сборки tiers-2026-10-11): надёжные или кандидаты
                        "new_acceptance_tier": r.get("acceptance_tier"),
                        "new_z_rule": num(r.get("z_rule")), "new_point": ch["point"],
                        "distance_km": ch["km"], "match_key": ch["key"]})
            if ch["point"] == "field":
                notes.append("у записи новой версии нет группы, расстояние до центроида её поля")
            if ch["key"] == "t":
                notes.append(f"идентификатор гранулы другой ({r.get('orbit')}), пролёт сопоставлен по времени")
        rec["new_within_max_km"] = sorted(str(c["rec"].get("episode_id")) for c in res["cands"]
                                          if c["km"] is not None and c["km"] <= setup.max_km)
        if any(c["km"] is None for c in res["cands"]):
            notes.append("у части записей пролёта нет ни группы, ни поля в каталоге источников, расстояние не определено")
        if res["status"] == "changed":
            notes.append(f"группа дальше {fnum(setup.max_km, 0)} км: отношение к событию нужно перепроверить")
        if res["status"] == "not_reproduced":
            if res["best_km"] is not None:
                far = min((c for c in res["cands"] if c["km"] is not None), key=lambda c: c["km"])
                notes.append(f"на пролёте есть эпизоды версии {setup.new_version} дальше {fnum(near_km, 0)} км: "
                             f"{len(res['cands'])}, ближайший {far['rec'].get('episode_id')} в {fnum(far['km'])} км")
            code, text = explain(old, ctx)
            rec["reason_code"], rec["reason"] = code, text
        idm = id_maps[g]
        if idm is not None:
            mapped = sorted(idm["map"].get(old["source_id"], []))
            rec["field_map"] = mapped
            if ch is not None and ch["rec"].get("source_id") not in mapped:
                notes.append(f"поле {old['source_id']} по таблице соответствия перешло в "
                             f"{', '.join(mapped) or 'никуда (исчезло)'}, запись найдена в окне {ch['rec'].get('source_id')}")
        records.append(rec)

    summary = summarize(records, gases)
    params = {"max_km": setup.max_km, "near_km": near_km, "grid_km": GRID_KM,
              "overpass_tol_min": OVERPASS_TOL_MIN, "criterion": CRITERION}
    inp = inputs.listing()
    ph = hashlib.sha256(json.dumps({"params": params, "old": setup.old_version, "new": setup.new_version,
                                    "inputs": [(d["role"], d["path"], d["sha256"]) for d in inp]},
                                   sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()

    def cat_prov(cat: dict) -> dict:
        cfg = cat["config"]
        acc = cfg.get("acceptance") or {}
        return {**{k: cfg.get(k) for k in PROV_KEYS}, "rule": cfg.get("rule"), "file": rel(cat["path"]),
                "episodes": len(cat["recs"]),
                # ярусы приёмки каталога (правило сборки tiers-2026-10-11); у каталогов без ярусов None
                "z_reliable": acc.get("z_reliable"), "z_candidate": acc.get("z_candidate")}

    return {
        "title": "Перенос перечня известных эпизодов между версиями каталога эпизодов",
        "criterion": CRITERION,
        "created": time.strftime("%Y-%m-%d %H:%M"),
        "period": setup.period,
        "old_version": setup.old_version,
        "new_version": setup.new_version,
        "self_check": setup.new_version == setup.old_version and setup.new_dir.resolve() == setup.old_dir.resolve(),
        "params_hash": ph,
        "run_id": f"carry-over_{vtag(setup.old_version)}-{vtag(setup.new_version)}_{setup.period}_{ph[:8]}",
        "params": params,
        "decision": ("решение архитектора 2026-09-30 вечер, п. 8 (docs/DNA_v3_interview.md); черновик DNA 3.2, "
                     "§9 (docs/v3/DNA_v3_amendments_consolidated_3.2.md)"),
        "known": {"file": rel(setup.known), "status": known.get("status"), "count": len(known["episodes"]),
                  "by_gas": dict(Counter(e["gas"] for e in known["episodes"])),
                  "selection_run_id": (known.get("selection") or {}).get("run_id")},
        "old_catalog": {g: cat_prov(old_cat[g]) for g in gases},
        "new_catalog": {g: cat_prov(ctx["new_cat"][g]) for g in gases},
        "month_tables": {g: {"known": t["known"], "evidence": t["evidence"], "months": len(t["months"]),
                             "failed": t["failed"]} for g, t in ctx["tables"].items()},
        "summary": summary,
        "records": records,
        "inputs": inp,
        "disclaimer": ("Перечень известных событий из открытых источников не является ground truth (CLAUDE.md §3.1); "
                       "перенос сопоставляет записи каталогов, а не подтверждает события. Отношение к событию "
                       "(relation) установлено на старой версии; d_sum_mol не эмиссия."),
    }


def summarize(records: list[dict], gases: list[str]) -> dict:
    """Сводка по статусам, газам, причинам и событиям (событие: event_id старой версии)."""
    by_status = Counter(r["status"] for r in records)
    by_gas = {g: Counter(r["status"] for r in records if r["gas"] == g) for g in gases}
    by_reason = Counter(r["reason_code"] for r in records if r["reason_code"])
    ev: dict[tuple, list[str]] = defaultdict(list)
    for r in records:
        ev[(r["gas"], r["event"] or r["old_episode_id"])].append(r["status"])
    ev_status = {k: min(v, key=STATUS_ORDER.index) for k, v in ev.items()}  # лучший статус записей события
    # ярус приёмки сопоставленной записи новой версии (с 2026-10-11): воспроизведённые и воспроизведённые с изменением
    found = [r for r in records if r["status"] != "not_reproduced"]
    tiers = sorted({str(r.get("new_acceptance_tier")) for r in found}, key=lambda x: (x == "None", x))
    by_tier = {g: {t: sum(1 for r in found if r["gas"] == g and str(r.get("new_acceptance_tier")) == t) for t in tiers}
               for g in gases}
    return {"records": len(records),
            "by_status": {STATUS_RU[s]: by_status.get(s, 0) for s in STATUS_ORDER},
            "by_new_acceptance_tier": by_tier,
            "by_gas": {g: {STATUS_RU[s]: c.get(s, 0) for s in STATUS_ORDER} for g, c in by_gas.items()},
            "by_reason": {REASON_RU[k]: by_reason[k] for k in REASON_ORDER if by_reason.get(k)},
            "events": {"total": len(ev_status),
                       "by_gas": {g: sum(1 for k in ev_status if k[0] == g) for g in gases},
                       "by_status": {STATUS_RU[s]: sum(1 for v in ev_status.values() if v == s) for s in STATUS_ORDER},
                       "rule": "событие: event_id записи в каталоге старой версии; статус события по лучшей записи"}}


def self_check_problems(res: dict) -> list[str]:
    """Самопроверка: все записи «воспроизведён», расстояние 0, тот же episode_id и поле."""
    probs = []
    if len(res["records"]) != res["known"]["count"]:
        probs.append(f"записей {len(res['records'])}, в перечне {res['known']['count']}")
    for r in res["records"]:
        if r["status"] != "reproduced":
            probs.append(f"{r['old_episode_id']}: {r['status_ru']} ({r['reason'] or ''})")
        elif r["distance_km"] is None or abs(r["distance_km"]) > 1e-9:
            probs.append(f"{r['old_episode_id']}: расстояние {r['distance_km']} км вместо 0")
        elif r["new_episode_id"] != r["old_episode_id"] or r["new_source_id"] != r["old_source_id"]:
            probs.append(f"{r['old_episode_id']}: сопоставлена запись {r['new_episode_id']} ({r['new_source_id']})")
    return probs


# ---------------------------------------------------------------- отчёт

def md_table(header: list[str], rows: list[list[object]]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c).replace("|", "/") for c in r) + " |" for r in rows]
    return out


def render_md(res: dict, command: str) -> str:
    gases = list(res["new_catalog"])
    p = res["params"]
    L = [f"# Перенос перечня известных эпизодов: {res['old_version']} → {res['new_version']}, {res['period']}", ""]
    L.append(f"**Дата:** {res['created']}. **Критерий:** `{res['criterion']}`. **run_id:** `{res['run_id']}`. "
             f"**Сценарий:** `{command}` (без GEE, только чтение файлов).")
    L.append("")
    k = res["known"]
    L.append(f"**Перечень:** `{k['file']}`, записей {k['count']} ("
             + ", ".join(f"{GAS_RU[g]} {k['by_gas'].get(g, 0)}" for g in gases) + f"), статус: {k['status']}.")
    sel = k.get("selection_run_id") or {}
    other = {g: ids for g, ids in sel.items() if g in res["old_catalog"]
             and res["old_catalog"][g]["run_id"] not in (ids if isinstance(ids, list) else [ids])}
    if other:
        L.append("Перечень отобран по прогонам " + ", ".join(f"`{i}`" for ids in other.values()
                                                            for i in (ids if isinstance(ids, list) else [ids]))
                 + "; пролёт и координаты групп взяты из каталога старой версии (прогоны "
                 + ", ".join(f"`{res['old_catalog'][g]['run_id']}`" for g in other)
                 + "), совпадение записей по episode_id, газу, дате, полю и координатам группы проверено.")
    for side, title in (("old_catalog", "Старая версия"), ("new_catalog", "Новая версия")):
        parts = [f"{GAS_RU[g]}: `{c['file']}`, записей {c['episodes']}, правило `{c['rule']}`, run_id `{c['run_id']}`, "
                 f"params_hash `{str(c['params_hash'])[:8]}`, config_id `{c['config_id']}`, слои {c['algorithm_version']}"
                 + ("" if c.get("z_reliable") is None and c.get("z_candidate") is None else
                    f", ярусы приёмки: надёжные Z {fnum(c.get('z_reliable'), 0) if c.get('z_reliable') is not None else 'нет'}, "
                    f"кандидаты Z {fnum(c.get('z_candidate'), 0) if c.get('z_candidate') is not None else 'нет'}")
                 for g, c in res[side].items()]
        L.append(f"**{title}:** " + "; ".join(parts) + ".")
    L.append("")
    L.append(f"**Правило сопоставления** (решение архитектора 2026-09-30, п. 8): тот же газ и тот же пролёт "
             f"(совпал `orbit`, иначе та же дата и время в пределах {fnum(p['overpass_tol_min'], 0)} мин), затем "
             f"геодезическое расстояние между центроидами групп (у записи без группы центроид поля). "
             f"«Воспроизведён»: не дальше {fnum(p['max_km'], 0)} км; «воспроизведён с изменением»: дальше "
             f"{fnum(p['max_km'], 0)}, но не дальше {fnum(p['near_km'], 0)} км (радиус сопоставления с событиями "
             f"в перечне); иначе «не воспроизведён» с причиной по данным новой версии. Среди записей пролёта в "
             f"пределах {fnum(p['grid_km'], 2)} км от ближайшей берётся та, чьё поле ближе к старому.")
    L.append("")
    L.append(f"**Порог {fnum(p['max_km'], 0)} км:** в каталоге 3.3.0 записи одного пролёта с общей группой расходятся "
             "до 11,8 км, разные группы не ближе 55,3 км (`episodes_events_2019-2025.md`); эквивалентный радиус "
             "групп перечня до 25,3 км; 30 км: буфер окна 25 км плюс две ячейки сетки 2,75 км.")
    L.append("")
    L += ["## Сводка", ""]
    rows = []
    for g in gases:
        c = res["summary"]["by_gas"].get(g, {})
        rows.append([GAS_RU[g]] + [c.get(STATUS_RU[s], 0) for s in STATUS_ORDER] + [sum(c.values())])
    tot = res["summary"]["by_status"]
    rows.append(["всего"] + [tot[STATUS_RU[s]] for s in STATUS_ORDER] + [res["summary"]["records"]])
    L += md_table(["газ"] + [STATUS_RU[s] for s in STATUS_ORDER] + ["всего"], rows)
    L.append("")
    ev = res["summary"]["events"]
    L.append(f"Событий {ev['total']} (" + ", ".join(f"{GAS_RU[g]} {n}" for g, n in ev["by_gas"].items())
             + "; " + ev["rule"] + "): " + ", ".join(f"{s} {n}" for s, n in ev["by_status"].items()) + ".")
    L.append("")
    bt = res["summary"].get("by_new_acceptance_tier") or {}
    if any(bt.values()):
        L.append("Ярус приёмки сопоставленной записи новой версии (поле `acceptance_tier`, правило сборки "
                 "`tiers-2026-10-11`; воспроизведённые и воспроизведённые с изменением): "
                 + "; ".join(f"{GAS_RU[g]} " + ", ".join(f"{ACC_RU.get(t, 'не определён')} {n}" for t, n in c.items() if n)
                             for g, c in bt.items() if any(c.values()))
                 + ". Ярус «кандидаты» значит, что запись прошла только мягкий Z яруса кандидатов, а не порог надёжных.")
        L.append("")
    if res["summary"]["by_reason"]:
        L += md_table(["причина невоспроизведения", "записей"], [[k, v] for k, v in res["summary"]["by_reason"].items()])
        L.append("")
    L += ["## Записи", "",
          "Пролёт: начало пролёта из идентификатора гранулы, полный `orbit` в JSON. Расстояние в км.", ""]
    trows = []
    for r in res["records"]:
        trows.append([r["event"] or "", GAS_RU[r["gas"]], r["date"], orbit_head(r["orbit"]), r["old_episode_id"],
                      r["new_episode_id"] or "нет", r["new_source_id"] or "нет",
                      fnum(r["distance_km"], 2) if r["distance_km"] is not None else "нет",
                      r["status_ru"], ACC_RU.get(r.get("new_acceptance_tier") or "", "нет"),
                      r["relation"] or "", r["reason"] or ""])
    L += md_table(["событие", "газ", "дата", "пролёт", "старый id", "новый id", "новое поле", "расстояние",
                   "статус", "ярус приёмки", "отношение к событию", "причина"], trows)
    L.append("")
    noted = [r for r in res["records"] if r["notes"] or r["field_map"] is not None]
    if noted:
        L += ["## Примечания", ""]
        for r in noted:
            extra = list(r["notes"])
            if r["field_map"] is not None:
                extra.append(f"соответствие полей: {r['old_source_id']} -> {', '.join(r['field_map']) or 'нет'}")
            L.append(f"- `{r['old_episode_id']}`: " + "; ".join(extra) + ".")
        L.append("")
    L += ["## Происхождение", ""]
    L += md_table(["роль", "газ", "файл", "sha256"],
                  [[d["role"], d["gas"] or "", f"`{d['path']}`", d["sha256"][:12]] for d in res["inputs"]])
    L.append("")
    L.append(f"params_hash переноса `{res['params_hash']}`. {res['disclaimer']}")
    L.append("")
    return "\n".join(clean(x) for x in L)


def write_outputs(res: dict, out_dir: Path, command: str) -> tuple[Path, Path]:
    """carry_over_{period}.md и .json; в выходе нет длинного и среднего тире."""
    out_dir.mkdir(parents=True, exist_ok=True)
    md = render_md(res, command)
    js = json.dumps(clean({**res, "command": command}), ensure_ascii=False, indent=1)
    for text in (md, js):
        if any(d in text for d in DASHES):
            raise RuntimeError("в выходе осталось длинное или среднее тире")
    md_path = out_dir / f"carry_over_{res['period']}.md"
    js_path = out_dir / f"carry_over_{res['period']}.json"
    md_path.write_text(md, encoding="utf-8")
    js_path.write_text(js + "\n", encoding="utf-8")
    return md_path, js_path


def print_summary(res: dict) -> None:
    s = res["summary"]
    print(f"перенос {res['old_version']} -> {res['new_version']}: записей {s['records']}; "
          + ", ".join(f"{k} {v}" for k, v in s["by_status"].items()), flush=True)
    for g, c in s["by_gas"].items():
        print(f"  {g}: " + ", ".join(f"{k} {v}" for k, v in c.items()), flush=True)
    for k, v in s["by_reason"].items():
        print(f"  причина «{k}»: {v}", flush=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Перенос перечня известных эпизодов между версиями каталога эпизодов")
    ap.add_argument("--old-version", default=OLD_VERSION)
    ap.add_argument("--new-version", default=v3lib.ALGORITHM_VERSION)
    ap.add_argument("--known", type=Path, default=None, help="перечень (по умолчанию в папке старой версии)")
    ap.add_argument("--period", default=PERIOD)
    ap.add_argument("--max-km", type=float, default=MAX_KM)
    ap.add_argument("--near-km", type=float, default=None, help="по умолчанию window.radius_km перечня")
    ap.add_argument("--self-check", action="store_true", help="старый перечень против старой же версии")
    ap.add_argument("--dry", action="store_true", help="посчитать и напечатать, файлы не писать")
    ap.add_argument("--out-dir", type=Path, default=None, help="по умолчанию папка эпизодов новой версии")
    ap.add_argument("--old-dir", type=Path, default=None)
    ap.add_argument("--old-catalog-dir", type=Path, default=None)
    ap.add_argument("--new-dir", type=Path, default=None)
    ap.add_argument("--new-catalog-dir", type=Path, default=None)
    args = ap.parse_args(argv)
    argv_used = sys.argv[1:] if argv is None else argv
    command = "python src/py/v3/episodes_carry_over.py" + ("" if not argv_used else " " + " ".join(argv_used))

    old_ep, old_cat = (args.old_dir, args.old_catalog_dir)
    if old_ep is None or old_cat is None:
        d_ep, d_cat = version_dirs(args.old_version)
        old_ep, old_cat = old_ep or d_ep, old_cat or d_cat
    if args.self_check:
        if args.new_dir or args.new_catalog_dir or args.new_version != v3lib.ALGORITHM_VERSION:
            raise SystemExit("--self-check сравнивает старую версию с самой собой: ключи новой версии не задаются")
        new_version, new_ep, new_cat = args.old_version, old_ep, old_cat
    else:
        new_version, new_ep, new_cat = args.new_version, args.new_dir, args.new_catalog_dir
        if new_ep is None or new_cat is None:
            d_ep, d_cat = version_dirs(new_version)
            new_ep, new_cat = new_ep or d_ep, new_cat or d_cat
        if Path(new_ep).resolve() == Path(old_ep).resolve():
            raise SystemExit("папка новой версии совпадает со старой: для такого сравнения есть --self-check")
    setup = Setup(known=args.known or Path(old_ep) / KNOWN_NAME, old_version=args.old_version,
                  new_version=new_version, old_dir=Path(old_ep), old_catalog_dir=Path(old_cat),
                  new_dir=Path(new_ep), new_catalog_dir=Path(new_cat), period=args.period,
                  max_km=args.max_km, near_km=args.near_km)
    res = carry_over(setup)
    print_summary(res)
    rc = 0
    if args.self_check:
        probs = self_check_problems(res)
        for p in probs:
            print(f"САМОПРОВЕРКА: {p}", flush=True)
        print(f"самопроверка: {'ok' if not probs else 'не пройдена'} "
              f"({res['summary']['by_status'][STATUS_RU['reproduced']]} из {res['known']['count']} воспроизведены)",
              flush=True)
        rc = 0 if not probs else 1
        if args.out_dir is None or args.dry:
            return rc
    elif args.dry:
        return rc
    md_path, js_path = write_outputs(res, args.out_dir or setup.new_dir, command)
    print(f"записано: {rel(md_path)}, {rel(js_path)}", flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main())
