"""Каталог эпизодов NO₂/SO₂ 2019-2025 на уровне событий, а не записей.

Зачем. Запись каталога (`episodes_build.py`) это пара «поле источника × пролёт», прошедшая
правило. Окна соседних полей (полигон поля плюс 25 км, как `episodes_enrich.source_window`)
перекрываются, и одна группа пикселей аномалии даёт запись каждому полю, в окно которого она
попала. Квота 30-100, доли ложных нулевого контроля и экстраполяция на 84 месяца в каталоге
считаются по записям; здесь те же числа пересчитываются по событиям.

Событие положительной стороны. Записи одного пролёта (`orbit`) с одной и той же группой
пикселей. Пиксели групп локально не хранятся (группа строится в GEE при обогащении), поэтому
совпадение группы определяется по центроидам: записи одного пролёта, у которых геодезическое
расстояние между центроидами групп не больше `--link-km`, связываются, событие это компонента
связности (одиночная связь). Порог обосновывается распределением расстояний между записями
одного пролёта (таблица в отчёте, перебор порога) и проверяется вторым, независимым признаком:
пересечением эллипсов групп (ковариационный эллипс с полуосями 2σ, у равномерного эллипса это
его граница, обрезанный окном своего поля, потому что группа ищется внутри окна). Эллипс здесь
только замена пересечения пикселей, которого без GEE не посчитать.

Отрицательные двойники. Группы у них нет, поэтому склейка по полю и пролёту: записи одного
пролёта, у которых окна полей пересекаются (соседние поля), это одно событие. Пересечение окон
необходимо для общей группы пикселей, поэтому правило не строже положительного. Для сравнения
тем же правилом склеиваются и положительные записи (строка чувствительности в отчёте).

Квота события. Статус записи берётся функцией `episodes_build.quota_status` (та же, что ставит
`in_quota` каталога), затем сводится по записям события двумя способами:

- консервативно: событие в квоте, только если в квоте все его записи (ни у одной нет флагов
  квоты); хоть одна запись вне квоты делает событие вне квоты; иначе, если хоть одна запись не
  определена, событие не определено;
- по записи с наибольшим `z_rule` (при равенстве: больше пикселей в группе, затем меньший
  `source_id`): событие получает статус этой записи.

Нулевой контроль: три строки, как в `episodes_build.null_quota`, но по событиям: все события;
в квоте по точке группы (у положительных флаги в центроиде группы, у отрицательных в центроиде
поля, режим `negative`); симметрично (обе стороны по центроиду поля, режим `field`). Доля ложных:
отрицательных событий к положительным, интервал точный пуассоновский 95 %
(`episodes_build.poisson_share`); неопределённые события в долю не входят ни с одной стороны.
Экстраполяция на 84 месяца: `episodes_calibrate.extrapolate` по событиям в квоте по точке группы.
Норильск (`tier = external_reference`) считается отдельно и в квоту не входит.

Ярусы приёмки (решение архитектора 2026-10-11, правило сборки `tiers-2026-10-11`). Каталог записан при Z яруса
«кандидаты», ярус каждой записи в поле `acceptance_tier`. Ярус «надёжные» здесь собирается заново из надёжных
записей той же склейкой и сверяется с прогоном сборки при его Z (`config.acceptance.reliable`), весь каталог с
`config.acceptance.candidate`; расхождение значит, что ярус в записях не тот, что выбран перебором, и отчёт не
пишется. Условия правила (доля строки `gate` не больше 5 %, событий в квоте не меньше 30) показываются вместо
прежнего допуска с интервалом 30-100.

Количественной оценки выброса здесь нет (CLAUDE.md §3.1): `d_sum_mol` означает интеграл аномалии,
а не эмиссию. Сценарий только читает файлы каталога и пишет один отчёт; GEE не нужен, повтор
даёт тот же отчёт (кроме даты).

Вход:  docs/v3/episodes/episodes_{NO2,SO2}_2019-2025.geojson и .csv,
       docs/v3/catalog/sources_{NO2,SO2}_2019-2025.geojson (поля уровня field).
Выход: docs/v3/episodes/episodes_events_2019-2025.md

Использование:
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_events.py
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_events.py --link-km 25 --out other.md
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import sys
import time
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
from shapely.geometry import Polygon, shape
from shapely.geometry.base import BaseGeometry
from shapely.ops import transform as shp_transform

sys.path.insert(0, str(Path(__file__).resolve().parent))
import episodes_build as bld  # noqa: E402  квота записи, интервал Пуассона, допуск Z
import episodes_calibrate as cal  # noqa: E402  экстраполяция на 84 месяца, проекция
import v3lib  # noqa: E402  сверка окон каталога эпизодов с текущим каталогом

EP, CAT = cal.EP, cal.CAT
PERIOD = "2019-2025"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
WINDOW_KM = bld.WINDOW_KM          # окно источника: полигон поля плюс 25 км
LINK_KM = 25.0                     # порог связи центроидов групп одного пролёта, км
LINK_SWEEP_KM = (1.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 55.0, 60.0, 100.0)
ELLIPSE_K = 2.0                    # полуоси эллипса группы в σ
ELLIPSE_N = 72                     # вершин многоугольника эллипса
GEOD = Geod(ellps="WGS84")
OUT = EP / f"episodes_events_{PERIOD}.md"
CRITERION = "episodes-events-2026-09-26"
DASHES = (chr(0x2014), chr(0x2013))   # длинное и среднее тире: в отчёте запрещены
VARIANTS = ("cons", "top")
VARIANT_RU = {"cons": "консервативно", "top": "по записи с наибольшим z"}


# ---------------------------------------------------------------- мелкие помощники

def tri(v: object) -> bool | None:
    """Логическое поле CSV: True, False или None (пустая ячейка)."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    s = str(v).strip().lower()
    if s in ("true", "1", "1.0"):
        return True
    if s in ("false", "0", "0.0"):
        return False
    raise ValueError(f"не логическое значение: {v!r}")


def sha12(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:12]


def fnum(v: float | None, nd: int = 1) -> str:
    if v is None:
        return "нет"
    return f"{float(v):.{nd}f}".replace(".", ",")


def fpct(p: float | None) -> str:
    if p is None:
        return "нет"
    return "0 %" if p == 0 else f"{fnum(100 * p)} %"


def fci(lo: float | None, hi: float | None) -> str:
    """Интервал долей через дефис: 0,3-8,3 %."""
    if lo is None or hi is None:
        return "нет"
    a = "0" if lo == 0 else fnum(100 * lo)
    return f"{a}-{fnum(100 * hi)} %"


def fstatus(v: bool | None) -> str:
    return {True: "в квоте", False: "вне", None: "не опр."}[v]


def clean(s: object) -> str:
    """Текст из данных без длинного и среднего тире."""
    out = str(s)
    for d in DASHES:
        out = out.replace(d, "-")
    return out


def md_table(header: list[str], rows: list[list[object]]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(clean(c) for c in r) + " |" for r in rows]
    return out


# ---------------------------------------------------------------- загрузка и швы

def load_catalog(gas: str) -> dict:
    """Записи каталога эпизодов из GeoJSON со сверкой с CSV (одни и те же записи и значения).

    GeoJSON берётся основой: у него логические поля трёхзначны без разбора, и только в нём
    лежат `config` и записи нулевого контроля (`null_control.rows`).
    """
    gj_path = EP / f"episodes_{gas}_{PERIOD}.geojson"
    csv_path = EP / f"episodes_{gas}_{PERIOD}.csv"
    gj = json.loads(gj_path.read_text(encoding="utf-8"))
    v3lib.check_episode_windows(gj["config"], gas)  # окна полей ниже строятся по текущему каталогу
    v3lib.check_episode_files(gj_path, csv_path, gj)  # комплект и происхождение каждой записи (A-P0-5)
    recs = [dict(f["properties"]) for f in gj["features"]]
    by_id = {r["episode_id"]: r for r in recs}
    csv = pd.read_csv(csv_path)
    if len(by_id) != len(recs) or set(by_id) != set(csv.episode_id) or len(csv) != len(recs):
        raise RuntimeError(f"{gas}: записи CSV и GeoJSON не совпадают")
    for row in csv.to_dict("records"):
        r = by_id[row["episode_id"]]
        for k in ("orbit", "source_id", "tier", "date"):
            if str(row[k]) != str(r[k]):
                raise RuntimeError(f"{gas} {row['episode_id']}: {k} в CSV {row[k]!r}, в GeoJSON {r[k]!r}")
        # ярус приёмки (с 2026-10-11): пустая ячейка CSV равна отсутствию яруса в GeoJSON
        a = row.get("acceptance_tier")
        a = None if a is None or (isinstance(a, float) and math.isnan(a)) else str(a)
        if a != r.get("acceptance_tier"):
            raise RuntimeError(f"{gas} {row['episode_id']}: acceptance_tier в CSV {a!r}, в GeoJSON "
                               f"{r.get('acceptance_tier')!r}")
        for k in ("in_quota", "aerosol_group", "fire_near", "aerosol", "fire_near_field"):
            if tri(row[k]) != r[k]:
                raise RuntimeError(f"{gas} {row['episode_id']}: {k} в CSV {row[k]!r}, в GeoJSON {r[k]!r}")
        for k in ("z_rule", "group_lon_deg", "group_lat_deg"):
            a, b = row[k], r[k]
            if pd.isna(a) != (b is None) or (b is not None and abs(float(a) - float(b)) > 1e-6):
                raise RuntimeError(f"{gas} {row['episode_id']}: {k} в CSV {a!r}, в GeoJSON {b!r}")
    return {"gas": gas, "recs": recs, "config": gj["config"], "null": gj["null_control"],
            "files": {gj_path.name: sha12(gj_path), csv_path.name: sha12(csv_path)}}


def field_windows(gas: str) -> tuple[dict[str, BaseGeometry], dict[str, BaseGeometry], Callable, str]:
    """Полигоны полей и окна (поле плюс WINDOW_KM) в равновеликой проекции.

    Окно строится так же, как `episodes_enrich._load_windows`: буфер в EPSG:6931 с разрешением
    shapely по умолчанию.
    """
    path = CAT / f"sources_{gas}_{PERIOD}.geojson"
    src = json.loads(path.read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", cal.CRS_EQ, always_xy=True).transform
    fields: dict[str, BaseGeometry] = {}
    wins: dict[str, BaseGeometry] = {}
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        poly = shp_transform(fwd, shape(f["geometry"]))
        fields[p["id"]] = poly
        wins[p["id"]] = poly.buffer(WINDOW_KM * 1000.0)
    return fields, wins, fwd, sha12(path)


# ---------------------------------------------------------------- геометрия групп

def centroid_km(a: dict, b: dict) -> float | None:
    """Геодезическое расстояние между центроидами групп двух записей, км."""
    keys = ("group_lon_deg", "group_lat_deg")
    if any(r.get(k) is None for r in (a, b) for k in keys):
        return None
    _, _, d = GEOD.inv(a["group_lon_deg"], a["group_lat_deg"], b["group_lon_deg"], b["group_lat_deg"])
    return d / 1000.0


def group_ellipse(rec: dict, window: BaseGeometry, fwd: Callable) -> BaseGeometry | None:
    """Эллипс группы (полуоси ELLIPSE_K·σ по азимуту `axis_deg`), обрезанный окном своего поля.

    Точки контура откладываются геодезически от центроида, затем переводятся в EPSG:6931, где
    лежат окна. У равномерно заполненного эллипса σ вдоль оси равна половине полуоси, поэтому
    2σ даёт его границу. Без центроида или осей эллипса нет.
    """
    keys = ("group_lon_deg", "group_lat_deg", "axis_deg", "ellipse_sigma_major_km",
            "ellipse_sigma_minor_km")
    if any(rec.get(k) is None for k in keys):
        return None
    lon, lat, az = rec["group_lon_deg"], rec["group_lat_deg"], rec["axis_deg"]
    a_km = ELLIPSE_K * rec["ellipse_sigma_major_km"]
    b_km = ELLIPSE_K * rec["ellipse_sigma_minor_km"]
    pts = []
    for t in np.linspace(0.0, 2.0 * np.pi, ELLIPSE_N, endpoint=False):
        x, y = a_km * math.cos(t), b_km * math.sin(t)
        lo, la, _ = GEOD.fwd(lon, lat, az + math.degrees(math.atan2(y, x)), math.hypot(x, y) * 1000.0)
        pts.append(fwd(lo, la))
    return Polygon(pts).intersection(window)


def pair_table(recs: list[dict], key: str, fields: dict, wins: dict,
               ells: list[BaseGeometry | None]) -> list[dict]:
    """Все пары записей с одним значением `key` (пролёт или день) и их геометрия."""
    out = []
    members: dict[str, list[int]] = {}
    for i, r in enumerate(recs):
        members.setdefault(r[key], []).append(i)
    for value in sorted(members):
        for i, j in itertools.combinations(members[value], 2):
            a, b = recs[i], recs[j]
            ea, eb_ = ells[i], ells[j]
            inter = share = None
            if ea is not None and eb_ is not None and min(ea.area, eb_.area) > 0:
                inter = ea.intersection(eb_).area
                share = inter / min(ea.area, eb_.area)
            # сумма эквивалентных радиусов групп √(площадь/π): масштаб, на котором группы касаются
            req = None
            if a.get("group_area_km2") and b.get("group_area_km2"):
                req = math.sqrt(a["group_area_km2"] / math.pi) + math.sqrt(b["group_area_km2"] / math.pi)
            out.append({
                "i": i, "j": j, "key": value, "date": a["date"], "a": a["source_id"],
                "b": b["source_id"], "same_orbit": a["orbit"] == b["orbit"],
                "tiers": (a["tier"], b["tier"]), "req_sum_km": req,
                "d_km": centroid_km(a, b),
                "field_km": fields[a["source_id"]].distance(fields[b["source_id"]]) / 1000.0,
                "windows_touch": bool(wins[a["source_id"]].intersects(wins[b["source_id"]])),
                "ell_km2": None if inter is None else inter / 1e6, "ell_share": share,
                "px": (a.get("n_px"), b.get("n_px")),
            })
    return out


# ---------------------------------------------------------------- склейка в события

def link_components(n: int, links: list[tuple[int, int]]) -> list[list[int]]:
    """Компоненты связности (одиночная связь) по списку рёбер."""
    parent = list(range(n))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in links:
        ri, rj = root(i), root(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)
    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(root(i), []).append(i)
    return list(groups.values())


def make_events(recs: list[dict], key: str, linked: Callable[[dict, dict], bool]) -> list[list[int]]:
    """События: записи с одним `key`, связанные предикатом `linked`; порядок по дате и полю."""
    links = []
    members: dict[str, list[int]] = {}
    for i, r in enumerate(recs):
        members.setdefault(r[key], []).append(i)
    for idx in members.values():
        for i, j in itertools.combinations(idx, 2):
            if linked(recs[i], recs[j]):
                links.append((i, j))
    comps = link_components(len(recs), links)
    comps = [sorted(c, key=lambda k: recs[k]["source_id"]) for c in comps]
    return sorted(comps, key=lambda c: (recs[c[0]]["date"], recs[c[0]]["orbit"], recs[c[0]]["source_id"]))


def by_centroid(link_km: float) -> Callable[[dict, dict], bool]:
    """Одна группа: центроиды групп ближе link_km (без центроида записи не связываются)."""
    def linked(a: dict, b: dict) -> bool:
        d = centroid_km(a, b)
        return d is not None and d <= link_km
    return linked


def by_window(wins: dict[str, BaseGeometry]) -> Callable[[dict, dict], bool]:
    """Соседние поля: окна полей (поле плюс WINDOW_KM) пересекаются."""
    def linked(a: dict, b: dict) -> bool:
        return bool(wins[a["source_id"]].intersects(wins[b["source_id"]]))
    return linked


# ---------------------------------------------------------------- квота события

def top_member(members: list[int], recs: list[dict]) -> int:
    """Запись с наибольшим z_rule; при равенстве больше пикселей, затем меньший source_id."""
    def key(k: int) -> tuple:
        r = recs[k]
        z = r.get("z_rule")
        return (-(z if z is not None else -math.inf), -(r.get("n_px") or -1), r["source_id"])
    return sorted(members, key=key)[0]


def event_status(members: list[int], status: list[bool | None], recs: list[dict],
                 variant: str) -> bool | None:
    """Статус квоты события по статусам записей (тройная логика)."""
    if variant == "top":
        return status[top_member(members, recs)]
    vals = [status[k] for k in members]
    if any(v is False for v in vals):
        return False
    if any(v is None for v in vals):
        return None
    return True


def count_status(events: list[list[int]], status: list[bool | None], recs: list[dict],
                 variant: str) -> tuple[int, int, int]:
    """(в квоте, вне квоты, не определено) по событиям."""
    vals = [event_status(ev, status, recs, variant) for ev in events]
    return (sum(1 for v in vals if v is True), sum(1 for v in vals if v is False),
            sum(1 for v in vals if v is None))


def share_row(k: int, n: int) -> dict:
    lo, hi = bld.poisson_share(k, n)
    return {"k": k, "n": n, "share": None if n == 0 else k / n, "lo": lo, "hi": hi}


def control_block(pos_ev: list[list[int]], neg_ev: list[list[int]], st: dict, pos: list[dict],
                  neg: list[dict], variant: str, years_obs: int, months_obs: int,
                  gate: str) -> dict:
    """Числа одной единицы счёта (записи или события) при одном способе сведения квоты."""
    pq, pq_out, pq_u = count_status(pos_ev, st["pos_group"], pos, variant)
    nq, _, nq_u = count_status(neg_ev, st["neg_group"], neg, variant)
    pf, _, pf_u = count_status(pos_ev, st["pos_field"], pos, variant)
    nf, _, nf_u = count_status(neg_ev, st["neg_field"], neg, variant)
    avail_q = bld.quota_defined(len(pos_ev), pq_u) and bld.quota_defined(len(neg_ev), nq_u)
    avail_f = bld.quota_defined(len(pos_ev), pf_u) and bld.quota_defined(len(neg_ev), nf_u)
    lo, hi = cal.extrapolate(pq, years_obs, months_obs)
    out = {
        "n_pos": len(pos_ev), "n_neg": len(neg_ev), "all": share_row(len(neg_ev), len(pos_ev)),
        "pos_q": pq, "pos_q_out": pq_out, "pos_q_undef": pq_u, "neg_q": nq, "neg_q_undef": nq_u,
        "quota": share_row(nq, pq) if avail_q else None,
        "pos_f": pf, "pos_f_undef": pf_u, "neg_f": nf, "neg_f_undef": nf_u,
        "field": share_row(nf, pf) if avail_f else None,
        "ext_lo": lo, "ext_hi": hi,
    }
    # условия правила приёмки сборки (`episodes_build.tier_conditions`, правило tiers-2026-10-11) на тех же
    # числах: доля ложных строки `gate` не больше 5 % (ярус «надёжные») и событий в квоте не меньше 30 (ярус
    # «кандидаты»); прежний допуск с интервалом 30-100 снят
    row = {"episodes_quota": pq,
           "false_share_quota": None if out["quota"] is None else out["quota"]["share"],
           "false_share_quota_field": None if out["field"] is None else out["field"]["share"]}
    out["false_ok"], out["quota_ok"] = bld.tier_conditions(row, gate)
    return out


# ---------------------------------------------------------------- расчёт по газу

def analyse(gas: str, link_km: float) -> dict:
    cat = load_catalog(gas)
    fields, wins, fwd, src_sha = field_windows(gas)
    cfg, null = cat["config"], cat["null"]
    flags = tuple(cfg["quota_flags"])
    gate = cfg["z_sweep"]["gate"]
    years_obs, months_obs = cfg["years_observed"], cfg["months_observed"]
    recs = cat["recs"]
    pos = [r for r in recs if r["tier"] == "source"]
    nor = [r for r in recs if r["tier"] == "external_reference"]
    neg = [dict(r) for r in null["rows"]]
    if len(pos) + len(nor) != len(recs):
        raise RuntimeError(f"{gas}: неизвестный ярус записей")

    # статусы записей той же функцией, что ставит in_quota каталога, и сверка с каталогом
    st = {"pos_group": [bld.quota_status(r, flags, "group") for r in pos],
          "neg_group": [bld.quota_status(r, flags, "negative") for r in neg],
          "pos_field": [bld.quota_status(r, flags, "field") for r in pos],
          "neg_field": [bld.quota_status(r, flags, "field") for r in neg]}
    for r, s in zip(pos, st["pos_group"]):
        if s != r["in_quota"]:
            raise RuntimeError(f"{gas} {r['episode_id']}: статус {s} против in_quota {r['in_quota']}")
    for r, s in zip(neg, st["neg_group"]):
        if s != r["in_quota"]:
            raise RuntimeError(f"{gas} {r['episode_id']}: статус {s} против in_quota {r['in_quota']}")
    nor_status = [bld.quota_status(r, flags, "group") for r in nor]

    singles_pos = [[i] for i in range(len(pos))]
    singles_neg = [[i] for i in range(len(neg))]
    rec_blk = control_block(singles_pos, singles_neg, st, pos, neg, "cons", years_obs, months_obs, gate)
    expect = {"n_pos": null["positives"], "n_neg": null["negatives"],
              "pos_q": null["positives_quota"], "neg_q": null["negatives_quota"],
              "pos_q_undef": null["quota_undetermined_positives"],
              "pos_f": null["positives_quota_field"], "neg_f": null["negatives_quota_field"],
              "pos_f_undef": null["quota_field_undetermined_positives"],
              "ext_lo": cfg["quota_ext_lo"], "ext_hi": cfg["quota_ext_hi"]}
    bad = {k: (rec_blk[k], v) for k, v in expect.items() if rec_blk[k] != v}
    if cfg["episodes"] != len(pos) or cfg["external_reference"] != len(nor):
        bad["episodes"] = ((len(pos), len(nor)), (cfg["episodes"], cfg["external_reference"]))
    if bad:
        raise RuntimeError(f"{gas}: счёт по записям расходится с каталогом (здесь, каталог): {bad}")

    # события
    link = by_centroid(link_km)
    pos_ev = make_events(pos, "orbit", link)
    neg_ev = make_events(neg, "orbit", by_window(wins))
    nor_ev = make_events(nor, "orbit", link)
    ev_blk = {v: control_block(pos_ev, neg_ev, st, pos, neg, v, years_obs, months_obs, gate)
              for v in VARIANTS}

    # геометрия пар одного пролёта (положительные всех ярусов вместе: общая группа у Норильска и
    # источника тоже была бы видна) и пары одного дня с разными пролётами
    allpos = pos + nor
    ells = [group_ellipse(r, wins[r["source_id"]], fwd) for r in allpos]
    pairs = pair_table(allpos, "orbit", fields, wins, ells)
    day_pairs = [p for p in pair_table(allpos, "date", fields, wins, ells) if not p["same_orbit"]]
    neg_pairs = pair_table(neg, "orbit", fields, wins, [None] * len(neg))
    ell_ratio = [e.area / 1e6 / r["group_area_km2"] for e, r in zip(ells, allpos)
                 if e is not None and r.get("group_area_km2")]

    # перебор порога связи
    sweep = []
    for d in LINK_SWEEP_KM:
        ev = make_events(pos, "orbit", by_centroid(d))
        row = {"d": d, "events": len(ev)}
        for v in VARIANTS:
            row[v] = count_status(ev, st["pos_group"], pos, v)
        sweep.append(row)

    # чувствительность: положительные склеены правилом отрицательных; склейка по дню
    win_ev = make_events(pos, "orbit", by_window(wins))
    win_blk = {v: control_block(win_ev, neg_ev, st, pos, neg, v, years_obs, months_obs, gate)
               for v in VARIANTS}
    day_ev = make_events(pos, "date", link)
    day_blk = {v: control_block(day_ev, neg_ev, st, pos, neg, v, years_obs, months_obs, gate)
               for v in VARIANTS}

    # по годам
    years = []
    for y in cfg["years"]:
        ys = str(y)
        pe = [ev for ev in pos_ev if pos[ev[0]]["date"].startswith(ys)]
        row = {"year": y, "records": sum(1 for r in pos if r["date"].startswith(ys)),
               "records_q": sum(1 for r, s in zip(pos, st["pos_group"]) if s is True
                                and r["date"].startswith(ys)),
               "events": len(pe),
               "neg_events": sum(1 for ev in neg_ev if neg[ev[0]]["date"].startswith(ys))}
        for v in VARIANTS:
            row[v] = count_status(pe, st["pos_group"], pos, v)[0]
        years.append(row)

    out = {"gas": gas, "cat": cat, "cfg": cfg, "null": null, "flags": flags, "gate": gate,
           "src_sha": src_sha, "pos": pos, "neg": neg, "nor": nor, "st": st,
           "nor_status": nor_status, "pos_ev": pos_ev, "neg_ev": neg_ev, "nor_ev": nor_ev,
           "rec": rec_blk, "ev": ev_blk, "pairs": pairs, "day_pairs": day_pairs,
           "neg_pairs": neg_pairs, "ells": ells, "ell_ratio": ell_ratio, "sweep": sweep,
           "win_ev": win_ev, "win": win_blk, "day_ev": day_ev, "day": day_blk, "years": years,
           "years_obs": years_obs, "months_obs": months_obs}
    # ярусы приёмки (решение архитектора 2026-10-11): надёжные записи заново в события и сверка с config.acceptance
    out["tiers"] = tier_view(out, link_km, wins)
    return out


# ---------------------------------------------------------------- отчёт

def gap_stats(results: list[dict], link_km: float) -> dict:
    """Наибольшее расстояние внутри связанных пар и наименьшее между несвязанными (один пролёт)."""
    linked = [p["d_km"] for r in results for p in r["pairs"] if p["d_km"] is not None
              and p["d_km"] <= link_km]
    apart = [p["d_km"] for r in results for p in r["pairs"] if p["d_km"] is not None
             and p["d_km"] > link_km]
    lmax = max(linked) if linked else None
    amin = min(apart) if apart else None
    mid = None if lmax is None or amin is None or lmax <= 0 else math.sqrt(lmax * amin)
    # масштаб групп: у связанных пар расстояние против суммы эквивалентных радиусов, у
    # несвязанных наименьшее отношение расстояния к этой сумме
    both = [p for r in results for p in r["pairs"] if p["d_km"] is not None and p["req_sum_km"]]
    lk = [p for p in both if p["d_km"] <= link_km]
    ap = [p for p in both if p["d_km"] > link_km]
    return {"linked_max": lmax, "apart_min": amin, "geo_mid": mid, "n_linked": len(linked),
            "n_apart": len(apart),
            "linked_within_req": sum(1 for p in lk if p["d_km"] < p["req_sum_km"]),
            "linked_n": len(lk),
            "apart_ratio_min": min((p["d_km"] / p["req_sum_km"] for p in ap), default=None),
            "apart_req_max": max((p["req_sum_km"] for p in ap if p["windows_touch"]), default=None)}


def thinnest_link(r: dict, link_km: float) -> dict | None:
    """Связанная пара яруса source с наибольшим расстоянием и что изменится без неё."""
    lk = [p for p in r["pairs"] if p["same_orbit"] and p["tiers"] == ("source", "source")
          and p["d_km"] is not None and p["d_km"] <= link_km]
    if not lk:
        return None
    p = max(lk, key=lambda p: p["d_km"])
    pos, st = r["pos"], r["st"]["pos_group"]
    ev = make_events(pos, "orbit", by_centroid(p["d_km"] - 1e-6))
    base = {v: count_status(r["pos_ev"], st, pos, v)[0] for v in VARIANTS}
    alt = {v: count_status(ev, st, pos, v)[0] for v in VARIANTS}
    return {"pair": p, "d_events": len(ev) - len(r["pos_ev"]),
            "d_quota": {v: alt[v] - base[v] for v in VARIANTS}}


def ellipse_agreement(results: list[dict], link_km: float) -> tuple[int, int, list[str]]:
    """Совпадает ли связь по центроидам с пересечением эллипсов групп у пар одного пролёта."""
    agree, total, bad = 0, 0, []
    for r in results:
        for p in r["pairs"]:
            if p["d_km"] is None or p["ell_share"] is None:
                continue
            total += 1
            by_d = p["d_km"] <= link_km
            by_e = p["ell_share"] > 0
            if by_d == by_e:
                agree += 1
            else:
                bad.append(f"{r['gas']} {p['date']} {p['a']}/{p['b']}: {fnum(p['d_km'])} км, "
                           f"доля пересечения {fnum(p['ell_share'], 2)}")
    return agree, total, bad


def members_text(ev: list[int], recs: list[dict], status: list[bool | None]) -> str:
    return ", ".join(f"{recs[k]['source_id']} (z {fnum(recs[k]['z_rule'])}, {fstatus(status[k])})"
                     for k in sorted(ev, key=lambda k: -(recs[k].get("z_rule") or 0)))


def max_link_km(ev: list[int], recs: list[dict]) -> float | None:
    ds = [centroid_km(recs[i], recs[j]) for i, j in itertools.combinations(ev, 2)]
    ds = [d for d in ds if d is not None]
    return max(ds) if ds else None


def summary_rows(r: dict) -> list[list[object]]:
    """Итоговая таблица газа: записи против событий при двух способах сведения квоты."""
    rec, ev = r["rec"], r["ev"]
    cols = [rec, ev["cons"], ev["top"]]

    def cell_share(b: dict, key: str) -> str:
        s = b[key]
        if s is None:
            return "нет"
        return f"{s['k']} / {s['n']}; {fpct(s['share'])} ({fci(s['lo'], s['hi'])})"

    rows = [
        ["положительных (ярус source)"] + [b["n_pos"] for b in cols],
        ["в квоте / вне квоты / не определено (точка группы)"]
        + [f"{b['pos_q']} / {b['pos_q_out']} / {b['pos_q_undef']}" for b in cols],
        ["экстраполяция квоты на 84 месяца"]
        + [f"{fnum(b['ext_lo'])}-{fnum(b['ext_hi'])}" for b in cols],
        ["отрицательных (нулевой контроль)"] + [b["n_neg"] for b in cols],
        ["доля ложных, все: отр. / пол."] + [cell_share(b, "all") for b in cols],
        ["доля ложных, в квоте по точке группы"] + [cell_share(b, "quota") for b in cols],
        ["доля ложных, симметрично (точка поля)"] + [cell_share(b, "field") for b in cols],
        ["не определено по точке поля: пол. / отр."]
        + [f"{b['pos_f_undef']} / {b['neg_f_undef']}" for b in cols],
        [f"доля ложных строки `{r['gate']}` не больше 5 % (условие яруса «надёжные»)"]
        + ["да" if b["false_ok"] else "нет" for b in cols],
        ["событий в квоте не меньше 30 (условие яруса «кандидаты»)"]
        + ["да" if b["quota_ok"] else "нет" for b in cols],
    ]
    return rows


def tier_view(r: dict, link_km: float, wins: dict) -> dict | None:
    """Ярусы приёмки из поля `acceptance_tier` каталога (правило сборки tiers-2026-10-11, `config.acceptance`).

    Ярус «надёжные»: события только надёжных записей той же склейкой (положительные по центроидам, отрицательные
    по окнам полей) и те же числа контроля; они обязаны совпасть с прогоном сборки при Z надёжных
    (`config.acceptance.reliable`), иначе отказ: ярус в записях не тот, что выбран перебором. Ярус «кандидаты» это
    весь каталог; его числа сверяются с `config.acceptance.candidate`. События каталога по ярусам: событие относится
    к надёжным, если в нём есть надёжная запись. None, если каталог собран без ярусов.
    """
    acc = r["cfg"].get("acceptance")
    if not acc:
        return None
    gas, pos, neg, st = r["gas"], r["pos"], r["neg"], r["st"]
    known = (bld.TIER_RELIABLE, bld.TIER_CANDIDATE, None)
    bad = sorted({str(x.get("acceptance_tier")) for x in pos + neg + r["nor"] if x.get("acceptance_tier") not in known})
    if bad:
        raise RuntimeError(f"{gas}: неизвестный ярус приёмки {bad}")

    def keep(recs: list[dict]) -> list[int]:
        return [i for i, x in enumerate(recs) if x.get("acceptance_tier") == bld.TIER_RELIABLE]

    ip, ineg = keep(pos), keep(neg)
    pos_r, neg_r = [pos[i] for i in ip], [neg[i] for i in ineg]
    st_r = {k: [v[i] for i in (ip if k.startswith("pos") else ineg)] for k, v in st.items()}
    ev_p = make_events(pos_r, "orbit", by_centroid(link_km))
    ev_n = make_events(neg_r, "orbit", by_window(wins))
    rel = control_block(ev_p, ev_n, st_r, pos_r, neg_r, "cons", r["years_obs"], r["months_obs"], r["gate"])
    cat = r["ev"]["cons"]

    def seam(blk: dict, want: dict | None, what: str) -> None:
        if want is None:
            return
        got = {"episodes": blk["n_pos"], "episodes_quota": blk["pos_q"], "negatives": blk["n_neg"],
               "negatives_quota": blk["neg_q"], "positives_quota_field": blk["pos_f"],
               "negatives_quota_field": blk["neg_f"]}
        diff = {k: (v, want.get(k)) for k, v in got.items() if want.get(k) is not None and v != want.get(k)}
        if diff:
            raise RuntimeError(f"{gas}: {what} расходится с config.acceptance (здесь, config): {diff}")

    if acc.get("z_reliable") is not None:
        seam(rel, acc.get("reliable"), "ярус «надёжные» из acceptance_tier записей")
    if acc.get("z_candidate") is not None and acc.get("z_candidate") == acc.get("z_catalog"):
        seam(cat, acc.get("candidate"), "ярус «кандидаты» (весь каталог)")
    ev_rel = sum(1 for ev in r["pos_ev"] if any(pos[k].get("acceptance_tier") == bld.TIER_RELIABLE for k in ev))
    return {"acc": acc, "reliable": rel if acc.get("z_reliable") is not None else None, "catalog": cat,
            "records_reliable": len(pos_r), "negatives_reliable": len(neg_r),
            "catalog_events_reliable": ev_rel, "catalog_events_candidate": len(r["pos_ev"]) - ev_rel}


def tier_rows(t: dict) -> list[list[object]]:
    """Таблица ярусов раздела 1: надёжные (только надёжные записи) и кандидаты (весь каталог)."""
    acc = t["acc"]

    def cell(b: dict, key: str) -> str:
        s = b[key]
        return "нет" if s is None else f"{s['k']} / {s['n']}; {fpct(s['share'])} ({fci(s['lo'], s['hi'])})"

    rows = []
    for name, z, b, n_rec in (("надёжные", acc.get("z_reliable"), t["reliable"], t["records_reliable"]),
                              ("кандидаты (весь каталог)", acc.get("z_catalog"), t["catalog"], None)):
        if b is None:
            rows.append([name, "нет", "", "", "", "", "", ""])
            continue
        rows.append([name, fnum(z, 0), f"{b['n_pos']}" + (f" ({n_rec} записей)" if n_rec is not None else ""),
                     f"{b['pos_q']} / {b['pos_q_undef']}", b["n_neg"], cell(b, "quota"), cell(b, "field"),
                     f"{'да' if b['false_ok'] else 'нет'} / {'да' if b['quota_ok'] else 'нет'}"])
    return rows


def write_report(path: Path, results: list[dict], link_km: float) -> str:
    gap = gap_stats(results, link_km)
    agree, total, bad = ellipse_agreement(results, link_km)
    today = time.strftime("%Y-%m-%d")
    L = ["# Эпизоды NO₂ и SO₂ 2019-2025: счёт по событиям", "",
         f"**Дата:** {today}. **Критерий:** `{CRITERION}`. **Сборка:** "
         "`PYTHONIOENCODING=utf-8 python src/py/v3/episodes_events.py` (без GEE, только чтение файлов "
         f"каталога). **Порог связи центроидов:** {fnum(link_km)} км.", "",
         "Запись каталога: пара «поле источника × пролёт», прошедшая правило. Событие: записи одного "
         "пролёта с одной и той же группой пикселей. Окна соседних полей (поле и 25 км) перекрываются, "
         "и одна группа даёт запись каждому полю, поэтому квота, доли ложных и экстраполяция здесь "
         "пересчитаны по событиям. Ни одно число не оценка выброса: `d_sum_mol` означает интеграл "
         "аномалии, а не эмиссию (CLAUDE.md §3.1). Доля ложных: отрицательные / положительные при том "
         "же правиле, интервал точный пуассоновский 95 %; это нижняя граница доли не-эпизодов, а не FDR.",
         "", "Происхождение входа:", ""]
    prov = []
    for r in results:
        c = r["cfg"]
        files = ", ".join(f"`{k}` (sha256 {v})" for k, v in r["cat"]["files"].items())
        prov.append([GAS_RU[r["gas"]], f"`{c['rule']}`", f"`{c['run_id']}`",
                     f"`{c['params_hash'][:8]}` / `{c['config_id']}` / {c['algorithm_version']}",
                     files + f", `sources_{r['gas']}_{PERIOD}.geojson` (sha256 {r['src_sha']})"])
    L += md_table(["газ", "правило", "run_id", "params_hash / config_id / версия", "файлы"], prov)

    # 1. итог
    L += ["", "## 1. Итог", "",
          "Столбцы: счёт по записям (как в каталоге, воспроизведён этим сценарием и сверен с "
          "`config` и `null_control`), по событиям при консервативном статусе квоты и по событиям при "
          "статусе записи с наибольшим z. В ячейках долей: отрицательных / положительных; доля "
          "(интервал 95 %). Неопределённые в долю и экстраполяцию не входят ни с одной стороны.", ""]
    for r in results:
        L += [f"### {GAS_RU[r['gas']]}", ""]
        L += md_table(["показатель", "записи", "события, консервативно", "события, по наибольшему z"],
                      summary_rows(r))
        t = r["tiers"]
        if t is not None:
            acc = t["acc"]
            L += ["", (f"Ярусы приёмки (правило сборки `{acc['rule_version']}`, поле `acceptance_tier`; события "
                       "консервативно; ячейки долей: отрицательных / положительных; доля (интервал 95 %); условия: "
                       f"доля строки `{r['gate']}` не больше 5 % / событий в квоте не меньше 30). Ярус «надёжные» "
                       "пересчитан из надёжных записей той же склейкой и сверен с прогоном сборки при его Z "
                       "(`config.acceptance.reliable`), весь каталог с `config.acceptance.candidate`:"), ""]
            L += md_table(["ярус", "Z", "событий", "в квоте / не опр.", "отрицательных событий",
                           "доля ложных, точка группы", "доля ложных, симметрично", "условия"], tier_rows(t))
            L += ["", f"События каталога с надёжной записью {t['catalog_events_reliable']}, только из кандидатов "
                      f"{t['catalog_events_candidate']}; надёжных отрицательных записей {t['negatives_reliable']}."]
        nev = len(r["nor_ev"])
        nq = [event_status(ev, r["nor_status"], r["nor"], "cons") for ev in r["nor_ev"]]
        L += ["", (f"Норильск (вне квоты, в строки выше не входит): записей {len(r['nor'])}, событий "
                   f"{nev}; отрицательных записей {r['null']['negatives_norilsk']}. "
                   + (f"Флаги квоты у событий Норильска (для сведения): в квоте "
                      f"{sum(1 for v in nq if v is True)}, вне {sum(1 for v in nq if v is False)}, "
                      f"не опр. {sum(1 for v in nq if v is None)}." if nev else "")).rstrip(), ""]

    # 2. правило склейки
    L += ["## 2. Правило склейки положительных записей", "",
          f"Записи одного пролёта (`orbit`) связываются, если геодезическое расстояние между "
          f"центроидами их групп пикселей не больше {fnum(link_km)} км; событие это компонента "
          "связности (одиночная связь). Пиксели групп локально не хранятся, поэтому пересечение "
          "пикселей заменено пересечением эллипсов групп (ниже) и служит проверкой, а не правилом.", "",
          "Все пары записей одного пролёта (оба газа, все ярусы; окна пересекаются: окна двух полей "
          "имеют общую площадь; доля пересечения эллипсов: площадь общей части к площади меньшего "
          "эллипса, эллипс обрезан окном своего поля):", ""]
    rows = []
    for r in results:
        allpos = r["pos"] + r["nor"]
        for p in sorted(r["pairs"], key=lambda p: (p["d_km"] if p["d_km"] is not None else 1e9)):
            rows.append([GAS_RU[r["gas"]], p["date"], f"{p['a']} / {p['b']}", fnum(p["d_km"]),
                         fnum(p["field_km"]), "да" if p["windows_touch"] else "нет",
                         f"{p['px'][0]} / {p['px'][1]}",
                         "нет" if p["ell_share"] is None else fnum(p["ell_share"], 2),
                         "одна группа" if p["d_km"] is not None and p["d_km"] <= link_km else "разные"])
    L += md_table(["газ", "дата", "записи", "центроиды, км", "поля, км", "окна пересекаются",
                   "пикс. в группах", "пересечение эллипсов", "итог"], rows)
    L += ["", f"- Связанных пар {gap['n_linked']}, наибольшее расстояние внутри них "
          f"{fnum(gap['linked_max'])} км; несвязанных пар {gap['n_apart']}, наименьшее расстояние "
          f"{fnum(gap['apart_min'])} км. Любой порог в промежутке {fnum(gap['linked_max'])}-"
          f"{fnum(gap['apart_min'])} км даёт то же разбиение (перебор ниже). Геометрическая середина "
          f"промежутка {fnum(gap['geo_mid'])} км; взят порог {fnum(link_km)} км, он же буфер окна и "
          "порог объединения групп одного дня в сводке `episodes_summary_2019-2025.md`.",
          f"- Проверка пересечением эллипсов: связь по центроидам совпала с пересечением эллипсов у "
          f"{agree} из {total} пар" + ("." if not bad else "; расхождения: " + "; ".join(bad) + "."),
          "- Эллипс взят с полуосями 2σ ковариационного эллипса пикселей группы (у равномерного "
          "эллипса это его граница). Его площадь к площади группы: медиана "
          + "; ".join(f"{GAS_RU[r['gas']]} {fnum(float(np.median(r['ell_ratio'])), 2)} "
                      f"({fnum(float(np.quantile(r['ell_ratio'], 0.1)), 2)}-"
                      f"{fnum(float(np.quantile(r['ell_ratio'], 0.9)), 2)}, 10-90 %)" for r in results)
          + ". Эллипс немного больше группы, поэтому нулевое пересечение надёжно говорит о разных "
          "группах, а ненулевое только допускает общие пиксели.",
          f"- Масштаб групп: сумма эквивалентных радиусов двух групп √(площадь/π) больше расстояния "
          f"между центроидами у {gap['linked_within_req']} из {gap['linked_n']} связанных пар; у "
          f"несвязанных пар расстояние больше этой суммы не меньше чем в "
          f"{fnum(gap['apart_ratio_min'])} раза (у несвязанных пар соседних полей сумма радиусов не "
          f"больше {fnum(gap['apart_req_max'])} км). Разные группы соседних полей друг друга не "
          "касаются, а связанные лежат в пределах размера группы.", ""]
    # перебор порога
    L += ["Перебор порога связи (положительные записи яруса source; в квоте по точке группы):", ""]
    head = ["порог, км"]
    for r in results:
        head += [f"{GAS_RU[r['gas']]}: событий", f"{GAS_RU[r['gas']]}: в квоте, конс. / по z"]
    srows = []
    for k, d in enumerate(LINK_SWEEP_KM):
        row: list[object] = [fnum(d, 0) + (" (принят)" if d == link_km else "")]
        for r in results:
            s = r["sweep"][k]
            row += [s["events"], f"{s['cons'][0]} / {s['top'][0]}"]
        srows.append(row)
    L += md_table(head, srows)

    # пролёты одного дня
    L += ["", "Записи одного дня на разных пролётах (по правилу это разные события):", ""]
    drows = []
    for r in results:
        for p in r["day_pairs"]:
            drows.append([GAS_RU[r["gas"]], p["date"], f"{p['a']} / {p['b']}", fnum(p["d_km"]),
                          "нет" if p["ell_share"] is None else fnum(p["ell_share"], 2)])
    L += md_table(["газ", "дата", "записи", "центроиды, км", "пересечение эллипсов"], drows) if drows \
        else ["_таких нет_"]
    L += ["", "Если склеивать и соседние пролёты одного дня тем же порогом, событий "
          + "; ".join(f"{GAS_RU[r['gas']]} {len(r['day_ev'])} (в квоте {r['day']['cons']['pos_q']})"
                      for r in results)
          + ". Так считались «различные группы» в сводке `episodes_summary_2019-2025.md` (объединение по "
          "дню). Здесь по заданию событие ограничено одним пролётом: повторный пролёт через 1-2 часа "
          "видит ту же область заново.", ""]

    # 3. события из нескольких записей и квота
    L += ["## 3. События из нескольких записей и их квота", "",
          "Статус записи ставит `episodes_build.quota_status` (флаги `aerosol_group`, `fire_near` в "
          "центроиде группы, как `in_quota` каталога). Статус события: консервативно в квоте, только "
          "если в квоте все записи (хоть одна вне квоты делает событие вне квоты, иначе хоть одна "
          "неопределённая делает его неопределённым); альтернативно статус записи с наибольшим "
          "`z_rule` (при равенстве больше пикселей в группе, затем меньший `source_id`).", ""]
    mrows = []
    mixed = []
    for r in results:
        pos, st = r["pos"], r["st"]["pos_group"]
        for ev in r["pos_ev"]:
            if len(ev) < 2:
                continue
            cons = event_status(ev, st, pos, "cons")
            top = event_status(ev, st, pos, "top")
            vals = {st[k] for k in ev}
            if len(vals) > 1:
                detail = "; ".join(
                    f"{pos[k]['source_id']}: ближайший очаг {fnum(pos[k].get('fire_dist_km'))} км, "
                    f"наветренных в 25 км {pos[k].get('fire_upwind_n25')}, `fire_near` "
                    f"{pos[k].get('fire_near')}, `aerosol_group` {pos[k].get('aerosol_group')}"
                    for k in ev)
                mixed.append(f"{GAS_RU[r['gas']]} {pos[ev[0]]['date']} ({detail})")
            mrows.append([GAS_RU[r["gas"]], pos[ev[0]]["date"], pos[ev[0]]["orbit"][:15],
                          members_text(ev, pos, st), fnum(max_link_km(ev, pos)),
                          fstatus(cons), fstatus(top)])
    L += md_table(["газ", "дата", "пролёт", "записи (z, статус записи)", "наиб. расстояние, км",
                   "консервативно", "по наибольшему z"], mrows)
    L += ["", "События с расходящимися статусами записей: "
          + (", ".join(mixed) if mixed else "нет") + ". "
          + "Признаки пожара сняты в центроиде группы своей записи (очаг ближе 10 км или "
          "наветренный в 25 км), поэтому у одной группы в соседних окнах флаг может различаться. "
          "Остальные события из нескольких записей однородны, и оба способа дают одно и то же.", ""]

    # 4. нулевой контроль
    L += ["## 4. Нулевой контроль по событиям", "",
          "Отрицательные двойники склеены по полю и пролёту: записи одного пролёта с пересекающимися "
          "окнами полей (соседние поля) это одно событие; группы у отрицательных нет. Статусы: в "
          "квоте по точке группы (режим `negative`: пожар в центроиде поля, аэрозоль табличный) и "
          "симметрично (режим `field` у обеих сторон).", ""]
    nrows = []
    for r in results:
        neg, stg, stf = r["neg"], r["st"]["neg_group"], r["st"]["neg_field"]
        for ev in r["neg_ev"]:
            nrows.append([GAS_RU[r["gas"]], neg[ev[0]]["date"], ", ".join(neg[k]["source_id"] for k in ev),
                          clean(neg[ev[0]]["source_name"]), fnum(max(neg[k]["z_rule"] for k in ev)),
                          fstatus(event_status(ev, stg, neg, "cons")),
                          fstatus(event_status(ev, stf, neg, "cons"))])
    L += md_table(["газ", "дата", "поля", "имя", "z", "в квоте, точка группы", "в квоте, точка поля"],
                  nrows) if nrows else ["_отрицательных нет_"]
    npairs = sum(len(r["neg_pairs"]) for r in results)
    n_neg_rec = sum(len(r["neg"]) for r in results)
    n_neg_ev = sum(len(r["neg_ev"]) for r in results)
    L += ["", f"Пар отрицательных записей на одном пролёте: {npairs}; отрицательных записей "
          f"{n_neg_rec}, событий {n_neg_ev}"
          + (" (склейка отрицательной стороны ничего не меняет)." if n_neg_rec == n_neg_ev else "."), "",
          "Чувствительность: положительные записи склеены тем же правилом, что отрицательные (окна "
          "полей пересекаются на одном пролёте). Правило грубее центроидного: сливает и разные "
          "группы соседних полей.", ""]
    wrows = []
    for r in results:
        for v in VARIANTS:
            b = r["win"][v]
            wrows.append([GAS_RU[r["gas"]], VARIANT_RU[v], b["n_pos"],
                          f"{b['pos_q']} / {b['pos_q_undef']}",
                          f"{fnum(b['ext_lo'])}-{fnum(b['ext_hi'])}",
                          "нет" if b["quota"] is None else
                          f"{fpct(b['quota']['share'])} ({fci(b['quota']['lo'], b['quota']['hi'])})",
                          "нет" if b["field"] is None else
                          f"{fpct(b['field']['share'])} ({fci(b['field']['lo'], b['field']['hi'])})"])
    L += md_table(["газ", "квота события", "событий", "в квоте / не опр.", "на 84 месяца",
                   "доля ложных, точка группы", "доля ложных, симметрично"], wrows)
    extra = []
    for r in results:
        pos, st = r["pos"], r["st"]["pos_group"]
        for ev in r["win_ev"]:
            if len(ev) > 1 and not any(set(ev) == set(e) for e in r["pos_ev"]):
                extra.append(f"{GAS_RU[r['gas']]} {pos[ev[0]]['date']}: {members_text(ev, pos, st)}; "
                             f"консервативно {fstatus(event_status(ev, st, pos, 'cons'))}, по z "
                             f"{fstatus(event_status(ev, st, pos, 'top'))}")
    L += ["", "Отличия от центроидного правила: " + ("; ".join(extra) if extra else "нет") + ".", ""]

    # 5. по годам
    L += ["## 5. По годам", ""]
    for r in results:
        yrows = [[y["year"], y["records"], y["events"], y["records_q"], y["cons"], y["top"], y["neg_events"]]
                 for y in r["years"]]
        yrows.append(["итого", sum(y["records"] for y in r["years"]), sum(y["events"] for y in r["years"]),
                      sum(y["records_q"] for y in r["years"]), sum(y["cons"] for y in r["years"]),
                      sum(y["top"] for y in r["years"]), sum(y["neg_events"] for y in r["years"])])
        L += [f"{GAS_RU[r['gas']]} (ярус source):", ""]
        L += md_table(["год", "записей", "событий", "записей в квоте", "событий в квоте, конс.",
                       "событий в квоте, по z", "отрицательных событий"], yrows)
        L.append("")

    # 6. экстраполяция
    L += ["## 6. Экстраполяция на 84 месяца", "",
          "`episodes_calibrate.extrapolate` по событиям в квоте по точке группы: нижняя оценка "
          "×7 / число наблюдённых лет, верхняя ×84 / число наблюдённых месяцев.", ""]
    erows = []
    for r in results:
        rec, ev = r["rec"], r["ev"]
        erows.append([GAS_RU[r["gas"]], f"{r['years_obs']} / {r['months_obs']}",
                      f"{rec['pos_q']}: {fnum(rec['ext_lo'])}-{fnum(rec['ext_hi'])}",
                      f"{ev['cons']['pos_q']}: {fnum(ev['cons']['ext_lo'])}-{fnum(ev['cons']['ext_hi'])}",
                      f"{ev['top']['pos_q']}: {fnum(ev['top']['ext_lo'])}-{fnum(ev['top']['ext_hi'])}",
                      "да" if ev["cons"]["ext_lo"] >= 30 and ev["cons"]["ext_hi"] <= 100 else "нет"])
    L += md_table(["газ", "лет / месяцев наблюдено", "записи в квоте", "события, конс.",
                   "события, по z", "события внутри 30-100"], erows)
    undet = [r for r in results if r["ev"]["cons"]["pos_q_undef"]]
    if undet:
        L += ["", "Неопределённые события в экстраполяцию не входят: "
              + "; ".join(f"{GAS_RU[r['gas']]} {r['ev']['cons']['pos_q_undef']} "
                          f"(если бы все были в квоте: "
                          f"{fnum(cal.extrapolate(r['ev']['cons']['pos_q'] + r['ev']['cons']['pos_q_undef'], r['years_obs'], r['months_obs'])[0])}-"
                          f"{fnum(cal.extrapolate(r['ev']['cons']['pos_q'] + r['ev']['cons']['pos_q_undef'], r['years_obs'], r['months_obs'])[1])})"
                          for r in undet) + "."]
    L.append("")

    # 7. что изменилось
    L += ["## 7. Что меняет переход к событиям", ""]
    for r in results:
        rec, ev = r["rec"], r["ev"]["cons"]
        L.append(f"- {GAS_RU[r['gas']]}: положительных: записей {rec['n_pos']}, событий {ev['n_pos']}; "
                 f"в квоте: записей {rec['pos_q']}, событий {ev['pos_q']} (по наибольшему z "
                 f"{r['ev']['top']['pos_q']}); отрицательных: записей {rec['n_neg']}, событий "
                 f"{ev['n_neg']}. Доля ложных в квоте по точке группы "
                 f"{fpct(rec['quota']['share']) if rec['quota'] else 'нет'} по записям против "
                 f"{fpct(ev['quota']['share']) if ev['quota'] else 'нет'} по событиям, симметрично "
                 f"{fpct(rec['field']['share']) if rec['field'] else 'нет'} против "
                 f"{fpct(ev['field']['share']) if ev['field'] else 'нет'}. Условия правила приёмки при Z "
                 f"каталога (доля строки `{r['gate']}` не больше 5 % / событий в квоте не меньше 30): по записям "
                 f"{'да' if rec['false_ok'] else 'нет'} / {'да' if rec['quota_ok'] else 'нет'}, по событиям "
                 f"{'да' if ev['false_ok'] else 'нет'} / {'да' if ev['quota_ok'] else 'нет'}.")
    same_neg = n_neg_rec == n_neg_ev
    L += ["", "Отрицательных событий "
          + ", ".join(f"{GAS_RU[r['gas']]} {r['ev']['cons']['n_neg']}" for r in results)
          + ("; отрицательные записи не склеиваются, поэтому переход к событиям меняет только "
             "знаменатель долей" if same_neg else "; склейка меняет и числитель долей")
          + ". При таком числе отрицательных интервалы долей остаются широкими.", ""]

    # 8. ограничения
    thin = []
    for r in results:
        t = thinnest_link(r, link_km)
        if t is None:
            continue
        p = t["pair"]
        dq = ", ".join(f"{VARIANT_RU[v]} {t['d_quota'][v]:+d}" for v in VARIANTS)
        thin.append(f"{GAS_RU[r['gas']]} {p['date']}, {p['a']} и {p['b']} ({fnum(p['d_km'])} км, "
                    f"пересечение эллипсов {fnum(p['ell_share'], 2)} меньшего): без неё событий "
                    f"{t['d_events']:+d}, событий в квоте {dq}")
    L += ["## 8. Ограничения", "",
          "- Совпадение группы определено по центроидам и эллипсам, а не по пикселям: пиксели групп "
          "есть только в GEE. Самая далёкая связанная пара у каждого газа и что было бы без её "
          "склейки: " + "; ".join(thin) + ".",
          "- Перебор Z (`config.z_sweep`) по событиям не пересчитан: записи других Z в каталог не "
          "выгружены, есть только в кэше обогащения. Условия правила приёмки в таблице раздела 1 проверены "
          "при Z каталога; ярус «надёжные» пересчитан из `acceptance_tier` записей каталога (его Z строже Z "
          "каталога или равен ему, поэтому его записи в каталоге есть) и сверен с прогоном сборки при его Z.",
          "- Норильск держится на трёх записях и в квоту не входит; отрицательных записей Норильска "
          "нет, склеивать нечего.",
          "- Правило события ограничено одним пролётом; соседние пролёты одного дня над той же "
          "областью считаются отдельными событиями (раздел 2).",
          "- Центроид группы зависит от окна: группа ищется внутри окна своего поля, поэтому у "
          f"одной группы в соседних окнах разные размер и центроид (здесь до {fnum(gap['linked_max'])} "
          "км). Флаг пожара "
          "снимается в центроиде, отсюда расхождение статусов записей одного события "
          "(раздел 3).", "",
          "## 9. Файлы", "",
          "- сценарий: `src/py/v3/episodes_events.py`",
          # папки читаемой версии слоёв: у 3.3.0 episodes и catalog, у 3.5.0 episodes_v350 и catalog_v350
          f"- вход: `docs/v3/{EP.name}/episodes_{{NO2,SO2}}_2019-2025.{{geojson,csv}}`, "
          f"`docs/v3/{CAT.name}/sources_{{NO2,SO2}}_2019-2025.geojson`",
          f"- отчёт: `docs/v3/{EP.name}/episodes_events_2019-2025.md` (других файлов сценарий не пишет)", ""]
    text = "\n".join(L)
    for d in DASHES:
        if d in text:
            raise RuntimeError(f"в отчёте тире U+{ord(d):04X}")
    path.write_text(text, encoding="utf-8")
    return text


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--link-km", type=float, default=LINK_KM,
                    help="порог связи центроидов групп одного пролёта, км")
    ap.add_argument("--out", type=Path, default=OUT, help="путь отчёта")
    args = ap.parse_args()
    results = [analyse(g, args.link_km) for g in GASES]
    for r in results:
        rec, ev = r["rec"], r["ev"]
        print(f"{r['gas']}: записей {rec['n_pos']} (в квоте {rec['pos_q']}, не опр. {rec['pos_q_undef']}), "
              f"событий {ev['cons']['n_pos']} (в квоте конс. {ev['cons']['pos_q']}, по z "
              f"{ev['top']['pos_q']}, не опр. {ev['cons']['pos_q_undef']}); отрицательных записей "
              f"{rec['n_neg']}, событий {ev['cons']['n_neg']}; Норильск записей {len(r['nor'])}, "
              f"событий {len(r['nor_ev'])}", flush=True)
    write_report(args.out, results, args.link_km)
    print(f"отчёт: {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
