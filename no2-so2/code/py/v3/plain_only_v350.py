"""Числа каталога 3.5.0 только по полям Западно-Сибирской равнины (редакция статьи 2026-12-04, правило 2026-12-05).

Задача 3.7 change `openspec/changes/no2-so2-article-v3`; решение автора 2026-12-04 (`docs/DNA_v3_interview.md`):
буфер 300 км и внешний эталон остаются в методике и валидации, а результаты и обсуждение статьи даются только
по полям равнины. Задача 3.8, решение автора 2026-12-05 (п. 6 записи того же дня): поле относится к равнине,
если внутри неё вместе с акваторией Обской губы лежит не менее трети его площади (`plain_membership_v350`);
прежнее отнесение по центроиду (`position = inside_region`) остаётся в каталоге и служит здесь самопроверкой.
В расчёте ниже признак `position` поля заменяется классом статьи, признак каталога хранится в
`position_catalog`.

Скрипт ничего не пересчитывает в методике и не меняет каталог: он читает готовые файлы 3.5.0 и повторяет счётчики
реестра чисел на подмножестве полей. Правила счёта не переписаны заново, а вызваны из прежних скриптов:
    article_numbers_v350    состав, типы и основания атрибуции, флаги, годы активности, обеспеченность рядов,
                            названные источники (разделы А.1-А.5 реестра `article/v3_sources/numbers_v350.md`);
    seasonal_cycle          сводка ряда по календарным месяцам и медианный ход по типам (`month_summary`,
                            `type_cycle`);
    product_break_check     активный сезон по годам (`season_rows`, `by_year`);
    co_occurrence_v350      пары полей двух газов (`load_fields`, `pairs`).

Самопроверка: те же вызовы на всех полях каталога обязаны дать числа готовых отчётов
(`seasonal_cycle.json`, `product_break_check.json`, `co_occurrence_v350.json`, `review_checks_v350.json`),
иначе скрипт останавливается и ничего не пишет.

Что добавлено сверх прежних правил (помечено в отчёте как выбор исполнителя):
    справочный случайный уровень пар для равнины: жёстко сдвигаются только поля равнины одного газа
    (расстояние, число повторов и затравка как в `co_occurrence_v350`), в счёт идут поля, которые после
    сдвига остались в равнине по тому же правилу доли площади; второй газ неподвижен и берётся по всей
    области расчёта.

Входы: docs/v3/catalog_v350/sources_{gas}_2019-2025.geojson, monthly_{gas}_2019-2025.csv,
seasonal_cycle.json, product_break_check.json, co_occurrence_v350.json, appear_disappear_v350.json,
review_checks_v350.json, plain_membership_v350.json; docs/v3/episodes_v350/episodes_{gas}_2019-2025.csv и
.geojson; supplement/data/zapsib_boundary.geojson.
Выход: docs/v3/catalog_v350/plain_only_v350.md и .json.

Использование (без аргументов, GEE не нужен; сначала таблица принадлежности):
    PYTHONIOENCODING=utf-8 python src/py/v3/plain_membership_v350.py
    PYTHONIOENCODING=utf-8 python src/py/v3/plain_only_v350.py
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np
from pyproj import Transformer
from shapely import STRtree
from shapely.affinity import translate
from shapely.geometry import Point, shape
from shapely.ops import nearest_points
from shapely.ops import transform as shp_transform
from shapely.prepared import prep

sys.path.insert(0, str(Path(__file__).resolve().parent))
import appear_disappear_v350 as ad  # noqa: E402
import article_numbers_v350 as an  # noqa: E402
import co_occurrence_v350 as co  # noqa: E402
import plain_membership_v350 as pm  # noqa: E402
import product_break_check as pb  # noqa: E402
import seasonal_cycle as sc  # noqa: E402

SCRIPT_VERSION = "2.0"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
EPI = _REPO_ROOT / "docs" / "v3" / "episodes_v350"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
OUT_MD = CAT / "plain_only_v350.md"
OUT_JSON = CAT / "plain_only_v350.json"
GASES = ("NO2", "SO2")
PERIOD = "2019-2025"
INSIDE = "inside_region"
RADIUS_KM = 25.0
MONTH_RU = an.MONTH_RU
SO2_TYPE_MIN_FIELDS = 6  # как в реестре: размах хода SO₂ приводится по типам от шести полей
# названные источники внутри равнины (подстрока имени сверяется, как в article_numbers_v350.NAMED)
NAMED_INSIDE = (
    ("NO2", "NO2-F002", "Экибастуз", "Экибастуз и Павлодар, слитое поле"),
    ("NO2", "NO2-F002-S01", "Экибастуз", "Экибастуз: подъядро"),
    ("NO2", "NO2-F002-S02", "Павлодар", "Павлодар-Аксу: подъядро"),
    ("NO2", "NO2-F003", "Рефтинская", "Рефтинская ГРЭС и Екатеринбург, слитое поле"),
    ("NO2", "NO2-F003-S01", "Рефтинская", "Рефтинская ГРЭС: подъядро"),
    ("NO2", "NO2-F003-S02", "Екатеринбург", "Екатеринбург: подъядро"),
    ("NO2", "NO2-F004", "Челябинск", "Челябинск"),
    ("NO2", "NO2-F006", "Новосибирск", "Новосибирск"),
    ("NO2", "NO2-F008", "Омск", "Омск"),
    ("NO2", "NO2-F009", "Сургут", "Сургут"),
    ("NO2", "NO2-F012", "Красноярск", "Красноярск"),
    ("NO2", "NO2-F014", "Новый Уренгой", "Новый Уренгой"),
    ("NO2", "NO2-F015", "Ачинск", "Ачинск"),
    ("NO2", "NO2-F017", "Тюмень", "Тюмень"),
    ("NO2", "NO2-F020", "Барнаул", "Барнаул"),
    ("NO2", "NO2-F022", "Нижневартовск", "Нижневартовск"),
    ("NO2", "NO2-F043", "viirs_0011", "Сабетта (факельный узел viirs_0011)"),
    ("SO2", "SO2-F004", "Экибастуз", "Экибастуз"),
    ("SO2", "SO2-F009", "Павлодар", "Павлодар-Аксу"),
    ("SO2", "SO2-F017", "Челябинск", "Челябинск"),
    ("SO2", "SO2-F027", "Ачинск", "Ачинск"),
)


def fail(msg: str) -> None:
    """Останов с сообщением: расхождение самопроверки или входов."""
    raise SystemExit(f"plain_only_v350: {msg}")


_BASE_CONFIDENCE = an.base_confidence


def base_confidence_catalog(p: dict, cfg: dict) -> str:
    """Уверенность до флагов по признаку каталога, а не по классу статьи.

    Уверенность присвоена при сборке каталога и зависит от отнесения по центроиду: у полей буфера она строже
    (по связному ядру). У полей, добавленных к равнине правилом доли площади, она не пересчитывается, поэтому
    проверка понижений в `article_numbers_v350` должна видеть признак каталога.
    """
    return _BASE_CONFIDENCE({**p, "position": p.get("position_catalog", p["position"])}, cfg)


an.base_confidence = base_confidence_catalog


def captured(func: Any, *args: Any) -> str:
    """Текст, который функция прежнего скрипта печатает в stdout; заголовки понижены на уровень."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        func(*args)
    return buf.getvalue().replace("\n### А.", "\n#### по правилу А.").strip("\n")


def nz(x: float | None, nd: int = 1) -> str:
    """Число с запятой или «нет», если значения нет."""
    return "нет" if x is None else an.num(x, nd)


def typed_rows(rows: list[dict]) -> list[dict]:
    """Строки месячного CSV в типах, которых ждут seasonal_cycle и product_break_check."""
    def num(v: str) -> float | None:
        return None if v in ("", None) else float(v)

    out = []
    for r in rows:
        out.append({"id": r["id"], "level": r["level"], "year": int(r["year"]), "month": int(r["month"]),
                    "observed": r["observed"] == "True", "gap_reason": r["gap_reason"] or None,
                    "z": num(r["z"]), "z_max": num(r["z_max"]), "exc": num(r["exc"]), "bg_mad": num(r["bg_mad"]),
                    "l2_processor": r["l2_processor"]})
    return out


def steps_summary(vs: dict) -> dict:
    """Ступени разброса фона на сменах версии L2: сколько посчитано и сколько вне 5-95 % ступеней без смены."""
    done = [s for s in vs["steps"] if s["step"] is not None]
    q = vs["null_steps"]["p5_p50_p95"]
    out = [] if q is None else [s for s in done if s["step"] < q[0] or s["step"] > q[2]]
    return {"changes": len(vs["steps"]), "steps_done": len(done),
            "step_min": min(s["step"] for s in done) if done else None,
            "step_max": max(s["step"] for s in done) if done else None,
            "null_n": vs["null_steps"]["n"], "null_p5_p50_p95": q,
            "outside": [{"from": s["from"], "to": s["to"], "date": s["date_utc"][:10], "step": s["step"]} for s in out],
            "steps": [{"from": s["from"], "to": s["to"], "date": s["date_utc"][:10], "step": s["step"],
                       "months_before": s["months_before"], "months_after": s["months_after"]} for s in vs["steps"]]}


def centroid_distance_km(lon: float, lat: float, plain_aeqd: Any, to_aeqd: Transformer, from_aeqd: Transformer) -> float:
    """Геодезическое расстояние от точки до ближайшей точки границы равнины, км; внутри равнины со знаком минус."""
    pt = Point(*to_aeqd.transform(lon, lat))
    near = nearest_points(plain_aeqd.boundary, pt)[0]
    nlon, nlat = from_aeqd.transform(near.x, near.y)
    _, _, d = co.GEOD.inv(lon, lat, nlon, nlat)
    return -d / 1000.0 if plain_aeqd.contains(pt) else d / 1000.0


def type_cycle_rows(tc: list[dict]) -> list[list[object]]:
    """Строки таблицы хода по типам: максимум, минимум, размах, зима и лето (как таблица реестра 3.4)."""
    rows = []
    for t in tc:
        ms = [m for m in t["months"] if m["z_med"] is not None]
        if not ms:
            rows.append([t["type_ru"], t["n_fields"], "нет", "нет", "нет", "нет", "нет"])
            continue
        hi = max(ms, key=lambda m: m["z_med"])
        lo = min(ms, key=lambda m: m["z_med"])

        def cell(i: int, t: dict = t) -> str:
            m = t["months"][i - 1]
            return "нет" if m["z_med"] is None else f"{an.num(m['z_med'])} ({m['n_fields']})"

        rows.append([t["type_ru"], t["n_fields"],
                     f"{MONTH_RU[hi['month'] - 1]} {an.num(hi['z_med'])} ({hi['n_fields']})",
                     f"{MONTH_RU[lo['month'] - 1]} {an.num(lo['z_med'])} ({lo['n_fields']})",
                     an.num(hi["z_med"] - lo["z_med"]),
                     " / ".join(cell(i) for i in (1, 2, 3)), " / ".join(cell(i) for i in (6, 7, 8))])
    return rows


def check_type_cycle(gas: str, ours: list[dict], ref: list[dict]) -> None:
    """Самопроверка: ход по типам на всех полях обязан совпасть с seasonal_cycle.json."""
    a = {(t["type"], m["month"]): (m["z_med"], m["n_fields"]) for t in ours for m in t["months"]}
    b = {(t["type"], m["month"]): (m["z_med"], m["n_fields"]) for t in ref for m in t["months"]}
    bad = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
    if bad:
        fail(f"{gas}: ход по типам на всех полях расходится с seasonal_cycle.json в {len(bad)} ячейках, "
             f"первая {bad[0]}: {a.get(bad[0])} против {b.get(bad[0])}")


def named_peaks(fields: dict[str, dict], summaries: dict[str, list[dict]], ids: list[str]) -> list[dict]:
    """Месяц максимума медианы z у названных полей (месяцы не меньше чем с тремя наблюдёнными годами)."""
    out = []
    for fid in ids:
        ms = [m for m in summaries[fid] if m["n_observed"] >= sc.LOW_SUPPORT_YEARS and m["z_med"] is not None]
        hi = max(ms, key=lambda m: m["z_med"])
        lo = min(ms, key=lambda m: m["z_med"])
        out.append({"id": fid, "name": fields[fid].get("object_name"), "max_month": hi["month"],
                    "max_z_med": hi["z_med"], "max_years": hi["n_observed"], "min_month": lo["month"],
                    "min_z_med": lo["z_med"]})
    return out


def shifted_rate_inside(moving: list[dict], fixed: list[dict], region: Any, radius_km: float) -> dict:
    """Справочный случайный уровень пар для равнины (выбор исполнителя, см. шапку модуля)."""
    rng = np.random.default_rng(co.SEED)
    region_prep = prep(region)
    tree = STRtree([f["geom"] for f in fixed])
    xy = np.array([f["peak_xy"] for f in fixed])
    rates = []
    for _ in range(co.N_SHIFTS):
        dist = rng.uniform(*co.SHIFT_KM) * 1000.0
        ang = rng.uniform(0.0, 2.0 * math.pi)
        dx, dy = dist * math.cos(ang), dist * math.sin(ang)
        n_in = n_hit = 0
        for a in moving:
            g = translate(a["geom"], dx, dy)
            if pm.area_share(g, region, region_prep) < pm.SHARE_MIN:
                continue
            n_in += 1
            if len(tree.query(g, predicate="intersects")):
                n_hit += 1
                continue
            px, py = a["peak_xy"][0] + dx, a["peak_xy"][1] + dy
            if (np.hypot(xy[:, 0] - px, xy[:, 1] - py) <= radius_km * 1000.0).any():
                n_hit += 1
        if n_in:
            rates.append(n_hit / n_in)
    arr = np.array(rates)
    return {"n_shifts": len(rates), "median": float(np.median(arr)), "p05": float(np.quantile(arr, 0.05)),
            "p95": float(np.quantile(arr, 0.95))}


def episodes_inside(gas: str, plain: set[str] | None = None) -> tuple[dict, list[str]]:
    """События и записи эпизодов у полей равнины; правило события и квоты как в article_numbers_v350.

    Без `plain` поля равнины берутся по признаку каталога (самопроверка); с `plain` записи полей из этого
    множества получают положение «равнина» (правило доли площади), признак каталога остаётся в
    `position_catalog`.
    """
    rows, cfg = an.load_episodes(EPI, gas)
    if plain is not None:
        for r in rows:
            r["position_catalog"] = r["position"]
            if r["source_id"] in plain:
                r["position"] = INSIDE
            elif r["position"] == INSIDE:
                r["position"] = "buffer"
    pos = [r for r in rows if r["sign"] == "positive" and r["tier"] == "source"]
    ev: dict[str, list[dict]] = defaultdict(list)
    for r in pos:
        ev[r["event_id"]].append(r)
    inside_ev = {e: rs for e, rs in ev.items() if any(r["position"] == INSIDE for r in rs)}
    recs = [r for r in pos if r["position"] == INSIDE]

    def summary(events: dict[str, list[dict]]) -> dict:
        tier = {e: ("reliable" if any(r["acceptance_tier"] == "reliable" for r in rs) else "candidate")
                for e, rs in events.items()}
        quota = {e: an.event_quota(rs) for e, rs in events.items()}
        return {"events": len(events), "by_tier": dict(Counter(tier.values())),
                "quota": dict(Counter(quota.values())),
                "in_quota_by_tier": dict(Counter(tier[e] for e in events if quota[e] == "in")),
                "by_year": dict(sorted(Counter(rs[0]["date"][:4] for rs in events.values()).items())),
                "by_month": dict(sorted(Counter(int(rs[0]["date"][5:7]) for rs in events.values()).items()))}

    def measures(rs: list[dict]) -> dict:
        def med(key: str) -> float | None:
            vals = [x for x in (an.fnum(r, key) for r in rs) if x is not None]
            return round(statistics.median(vals), 1) if vals else None

        return {"records": len(rs), "z_rule_median": med("z_rule"), "a_max_median": med("a_max"),
                "fire_near": sum(r["fire_near"] == "True" for r in rs),
                "aerosol_group": sum(r["aerosol_group"] == "True" for r in rs),
                "in_quota": dict(Counter(r["in_quota"] or "undetermined" for r in rs))}

    all_s, in_s = summary(ev), summary(inside_ev)
    res = {"rule_version": cfg["acceptance"]["rule_version"], "all_sources": all_s, "inside": in_s,
           "records_all": measures(pos), "records_inside": measures(recs),
           "records_inside_by_tier": {t: measures([r for r in recs if r["acceptance_tier"] == t])
                                      for t in ("reliable", "candidate")},
           "records_all_by_tier": {t: measures([r for r in pos if r["acceptance_tier"] == t])
                                   for t in ("reliable", "candidate")},
           "sources_inside": dict(Counter(an.dash(r["source_name"]) for r in recs).most_common(12)),
           "mixed_position_events": sum(len({r["position"] for r in rs}) > 1 for rs in ev.values()),
           "events_inside": [
               {"event_id": e, "date": rs[0]["date"],
                "tier": "reliable" if any(r["acceptance_tier"] == "reliable" for r in rs) else "candidate",
                "quota": an.event_quota(rs), "z_rule_max": round(max(an.fnum(r, "z_rule") for r in rs), 1),
                "fire_near": any(r["fire_near"] == "True" for r in rs),
                "aerosol_group": any(r["aerosol_group"] == "True" for r in rs),
                "sources": [f"{r['source_id']} {an.dash(r['source_name'])} ({an.POS_RU[r['position']]}, "
                            f"{r['source_tier']})" for r in rs]}
               for e, rs in sorted(inside_ev.items(), key=lambda kv: kv[1][0]["date"])]}
    lines = [f"**{gas}**, правило `{res['rule_version']}`. Все источники каталога: событий {all_s['events']} "
             f"(записей {len(pos)}), в выборке без помех {all_s['quota'].get('in', 0)}. Событие отнесено к равнине, "
             "если хотя бы одна его запись принадлежит полю равнины (правило доли площади).", "",
             an.table(["выборка", "событий", "надёжные", "только кандидаты", "без помех", "вне выборки", "не опр.",
                       "без помех: надёжные / кандидаты"],
                      [[name, s["events"], s["by_tier"].get("reliable", 0), s["by_tier"].get("candidate", 0),
                        s["quota"].get("in", 0), s["quota"].get("out", 0), s["quota"].get("undetermined", 0),
                        f"{s['in_quota_by_tier'].get('reliable', 0)} / {s['in_quota_by_tier'].get('candidate', 0)}"]
                       for name, s in (("все источники", all_s), ("у полей равнины", in_s))]), "",
             f"Записей у полей равнины {len(recs)}: медиана z_rule {nz(res['records_inside']['z_rule_median'])}; по ярусу "
             f"приёмки надёжные {res['records_inside_by_tier']['reliable']['records']} (медиана "
             f"{nz(res['records_inside_by_tier']['reliable']['z_rule_median'])}), только кандидаты "
             f"{res['records_inside_by_tier']['candidate']['records']} (медиана "
             f"{nz(res['records_inside_by_tier']['candidate']['z_rule_median'])}); `fire_near` "
             f"{res['records_inside']['fire_near']}, `aerosol_group` {res['records_inside']['aerosol_group']}. По всем "
             f"источникам медиана z_rule {nz(res['records_all']['z_rule_median'])} (надёжные "
             f"{nz(res['records_all_by_tier']['reliable']['z_rule_median'])}, только кандидаты "
             f"{nz(res['records_all_by_tier']['candidate']['z_rule_median'])}).",
             "События у полей равнины по годам: " + "; ".join(f"{y} {n}" for y, n in in_s["by_year"].items())
             + ". По календарным месяцам: " + "; ".join(f"{MONTH_RU[m - 1]} {n}" for m, n in in_s["by_month"].items())
             + ".",
             "Поля равнины с наибольшим числом записей: "
             + "; ".join(f"{k} {v}" for k, v in res["sources_inside"].items()) + ".",
             f"Событий с записями и в равнине, и вне её: "
             f"{sum(any('равнина' not in s for s in e['sources']) for e in res['events_inside'])}.", "",
             an.table(["дата", "ярус", "выборка без помех", "z_rule макс.", "пожар рядом", "аэрозоль", "поля"],
                      [[e["date"], e["tier"], {"in": "да", "out": "нет", "undetermined": "не опр."}[e["quota"]],
                        an.num(e["z_rule_max"]), "да" if e["fire_near"] else "нет",
                        "да" if e["aerosol_group"] else "нет", "; ".join(e["sources"])]
                       for e in res["events_inside"]])]
    return res, lines


def main() -> None:
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    plain_ease = shp_transform(co.TO_EASE, zapsib)
    region = pm.plain_with_bay(plain_ease)
    member_doc = json.loads(pm.OUT_JSON.read_text(encoding="utf-8"))
    plain_set: dict[str, set[str]] = {}
    member_rows: dict[str, dict[str, dict]] = {}
    for gas in GASES:
        fresh = pm.membership_rows(gas, plain_ease, region)
        if fresh != member_doc["gases"][gas]["rows"]:
            fail(f"{gas}: plain_membership_v350.json устарел, перезапустите plain_membership_v350.py")
        member_rows[gas] = {r["id"]: r for r in fresh}
        plain_set[gas] = {r["id"] for r in fresh if r["class_article"] == "plain"}
    seasonal_ref = json.loads((CAT / "seasonal_cycle.json").read_text(encoding="utf-8"))
    break_ref = json.loads((CAT / "product_break_check.json").read_text(encoding="utf-8"))
    co_ref = json.loads((CAT / "co_occurrence_v350.json").read_text(encoding="utf-8"))
    ad_ref = json.loads((CAT / "appear_disappear_v350.json").read_text(encoding="utf-8"))
    rc_ref = json.loads((CAT / "review_checks_v350.json").read_text(encoding="utf-8"))

    inputs: dict[str, str] = {}
    result: dict = {"script_version": SCRIPT_VERSION, "date": date.today().isoformat(),
                    "scope": "fields with at least one third of the polygon area inside the West Siberian Plain "
                             "including the Ob Bay water area (plain_membership_v350)",
                    "decision": "docs/DNA_v3_interview.md, записи 2026-12-04 и 2026-12-05 (п. 6)",
                    "membership": {"share_min": member_doc["rule"]["share_min"],
                                   "bay": member_doc["rule"]["bay"],
                                   "script_version": member_doc["script_version"]},
                    "inputs_sha256": inputs,
                    "provenance": {}, "gases": {}}
    lines: list[str] = [
        "# Каталог 3.5.0: числа только по полям равнины", "",
        f"Скрипт `src/py/v3/plain_only_v350.py` версии {SCRIPT_VERSION}, {result['date']}. Задачи 3.7 и 3.8 change "
        "`no2-so2-article-v3`. Решение автора 2026-12-04: результаты и обсуждение статьи даются по полям равнины, "
        "буфер и внешний эталон остаются в методике и валидации. Решение автора 2026-12-05: поле относится к "
        "равнине, если внутри неё вместе с акваторией Обской губы лежит не менее трети его площади (таблица "
        "`plain_membership_v350`); в таблицах ниже «равнина» означает этот класс, а не признак `position` "
        "каталога. Каталог не менялся и не пересчитывался; правила счёта вызваны из прежних скриптов реестра "
        "чисел. Самопроверка пройдена: те же вызовы на всех полях дали числа готовых отчётов (сезонный ход по "
        "типам, активный сезон по годам, пары газов), а состав и события по признаку каталога совпали с "
        "`review_checks_v350.json`.", ""]

    all_fields: dict[str, list[dict]] = {}
    all_subs: dict[str, list[dict]] = {}
    csv_rows: dict[str, list[dict]] = {}
    for gas in GASES:
        gj = CAT / f"sources_{gas}_{PERIOD}.geojson"
        csv_path = CAT / f"monthly_{gas}_{PERIOD}.csv"
        inputs[gj.name] = an.sha256(gj)
        inputs[csv_path.name] = an.sha256(csv_path)
        fields, subs, cfg = an.load_catalog(gj)
        rows = an.load_monthly(csv_path, gas)
        all_fields[gas], all_subs[gas], csv_rows[gas] = fields, subs, rows
        result["provenance"][gas] = {k: fields[0].get(k) for k in ("params_hash", "config_id", "algorithm_version",
                                                                    "catalog_hash", "z_min", "run_id")}
        # самопроверка: состав по признаку каталога совпадает с отчётом review_checks (тот же каталог)
        old = [p for p in fields if p["position"] == INSIDE]
        ref_pos = rc_ref["gases"][gas]["crosstabs"]["by_position"][INSIDE]
        if ref_pos["fields"] != len(old) or ref_pos["cells"] != sum(p["cells"] for p in old):
            fail(f"{gas}: поля равнины по центроиду {len(old)} не совпали с review_checks_v350.json "
                 f"{ref_pos['fields']}")
        # класс статьи: правило доли площади; признак каталога сохраняется в position_catalog
        for p in fields:
            p["position_catalog"] = p["position"]
            if p["id"] in plain_set[gas]:
                p["position"] = INSIDE
            elif p["position"] == INSIDE:
                p["position"] = "buffer"
        ins = [p for p in fields if p["position"] == INSIDE]
        ins_ids = {p["id"] for p in ins}
        if ins_ids != plain_set[gas]:
            fail(f"{gas}: состав равнины не совпал с таблицей принадлежности")
        ins_subs = [p for p in subs if p.get("parent") in ins_ids]
        ins_rows = [r for r in rows if r["id"] in ins_ids]
        z_min = float(cfg["z_min"])
        added = sorted((p for p in ins if p["position_catalog"] != INSIDE), key=lambda p: -p["cells"])
        dropped = [p["id"] for p in old if p["id"] not in ins_ids]

        lines += [f"## {gas}: поля равнины ({len(ins)} из {len(fields)})", "",
                  f"По признаку каталога (центроид) к равнине относилось {len(old)} полей; по правилу доли площади "
                  f"добавлено {len(added)} ({sum(p['cells'] for p in added)} ячеек): "
                  + "; ".join(f"{p['id']} {p.get('object_name')} ({p['cells']})" for p in added)
                  + f". Исключено {len(dropped)}. Уверенность добавленных полей взята из каталога без пересчёта: там "
                  "она присвоена по правилу буфера (по связному ядру), более строгому, чем у полей с центроидом "
                  "внутри равнины; среди добавленных " + "; ".join(
                      f"{k} {v}" for k, v in sorted(Counter(p["confidence"] for p in added).items())) + ".", ""]
        g: dict = {"fields": len(ins), "fields_all": len(fields), "subcores": len(ins_subs),
                   "fields_by_centroid": len(old), "cells_by_centroid": sum(p["cells"] for p in old),
                   "added_by_area_rule": [{"id": p["id"], "name": p.get("object_name"), "cells": p["cells"],
                                           "tier": p["tier"], "type": p["source_type"],
                                           "share": member_rows[gas][p["id"]]["share_plain_with_bay"],
                                           "share_land": member_rows[gas][p["id"]]["share_plain"],
                                           "flags": list(p.get("artefact_flags") or [])} for p in added],
                   "dropped_by_area_rule": dropped,
                   "added_confidence": dict(Counter(p["confidence"] for p in added)),
                   "added_tier": dict(Counter(p["tier"] for p in added)),
                   "added_flags_any": sum(1 for p in added if p.get("artefact_flags")),
                   "cells": sum(p["cells"] for p in ins), "cells_all": sum(p["cells"] for p in fields),
                   "area_km2": round(sum(p["area_km2"] for p in ins), 1),
                   "tier": dict(Counter(p["tier"] for p in ins)),
                   "confidence": dict(Counter(p["confidence"] for p in ins)),
                   "type": dict(Counter(p["source_type"] for p in ins)),
                   "basis": dict(Counter(p.get("attribution_basis") for p in ins)),
                   "flags_any": sum(1 for p in ins if p.get("artefact_flags")),
                   "flags": dict(Counter(f for p in ins for f in (p.get("artefact_flags") or []))),
                   "years_active_7": sum(p["n_years_active"] == 7 for p in ins),
                   "years_active_7_main": sum(p["n_years_active"] == 7 and p["tier"] == "catalogue" for p in ins),
                   "active_by_year": dict(sorted(Counter(y for p in ins for y in p["years_active"]).items())),
                   "two_years": sum(p["n_years_active"] == 2 for p in ins),
                   "two_years_with_2025": sum(p["n_years_active"] == 2 and 2025 in p["years_active"] for p in ins),
                   "object_attribution": sum(p.get("attribution_basis") in ("inside_polygon", "within_15km_of_peak",
                                                                           "urban_overlap") for p in ins),
                   "city_by_basis": dict(Counter(p.get("attribution_basis") for p in ins
                                                 if p["source_type"] == "city"))}
        top = sorted(ins, key=lambda p: -p["cells"])[:12]
        g["largest"] = [{"id": p["id"], "name": p.get("object_name"), "cells": p["cells"], "tier": p["tier"],
                         "confidence": p["confidence"], "type": p["source_type"],
                         "n_years_active": p["n_years_active"], "n_subcores": p.get("n_subcores")} for p in top]

        lines += ["### Состав", "", captured(an.section_composition, gas, ins, ins_subs, cfg), "",
                  f"Подъядер у полей равнины {len(ins_subs)} (из {len(subs)} по каталогу). Крупнейшие поля равнины:", "",
                  an.table(["id", "имя", "ячеек", "доля ячеек равнины", "размер", "уверенность", "тип", "активных лет",
                            "подъядер"],
                           [[p["id"], p.get("object_name"), p["cells"], an.pct(p["cells"], g["cells"]), p["tier"],
                             p["confidence"], p.get("source_type_ru"), p["n_years_active"], p.get("n_subcores")]
                            for p in top]), ""]
        lines += ["### Типы источников и основания атрибуции", "", captured(an.section_types, gas, ins), "",
                  f"Объектная или городская привязка без смежности у {g['object_attribution']} из {len(ins)} "
                  f"({an.pct(g['object_attribution'], len(ins))}); тип «город» по основаниям: "
                  + "; ".join(f"`{k}` {v}" for k, v in sorted(g["city_by_basis"].items())) + ".", ""]
        lines += ["### Флаги артефактов", "", captured(an.section_flags, gas, ins, ins_subs), ""]
        lines += ["### Годы активности и обеспеченность", "", captured(an.section_years, gas, ins), "",
                  f"Во все семь лет активны {g['years_active_7']} из {len(ins)} "
                  f"({an.pct(g['years_active_7'], len(ins))}), из основных {g['years_active_7_main']} из "
                  f"{g['tier'].get('catalogue', 0)} ({an.pct(g['years_active_7_main'], g['tier'].get('catalogue', 0))}).",
                  "", captured(an.section_coverage, gas, ins, ins_rows), ""]
        obs = sum(1 for r in ins_rows if r["level"] == "field" and r["observed"] == "True")
        gaps = Counter(r["gap_reason"] for r in ins_rows if r["level"] == "field" and r["observed"] != "True")
        g["series"] = {"records": len(ins) * 84, "observed": obs, "gap_coverage": gaps["coverage"],
                       "gap_outside_illumination": gaps["outside_illumination"],
                       "observed_months_median": statistics.median(p["n_months_observed"] for p in ins)}

        # сезонный ход по типам: сначала самопроверка на всех полях, затем равнина
        typed = typed_rows(rows)
        series = sc.group_series(typed, "field")
        fdict = {p["id"]: p for p in fields}
        summaries = {fid: sc.month_summary(series[fid]) for fid in sorted(fdict)}
        check_type_cycle(gas, sc.type_cycle(fdict, summaries), seasonal_ref["gases"][gas]["type_cycle"])
        ins_dict = {p["id"]: p for p in ins}
        tc = sc.type_cycle(ins_dict, {fid: summaries[fid] for fid in ins_dict})
        g["type_cycle"] = tc
        lines += ["### Сезонный ход по типам источников (поля равнины)", "",
                  "Правило то же, что в реестре (раздел 3.4): медиана по полям типа от медианы z поля в месяце; поле "
                  "входит, если месяц наблюдён не меньше чем в 3 годах; в скобках число таких полей.", "",
                  an.table(["тип", "полей", "максимум", "минимум", "размах", "янв / фев / мар", "июн / июл / авг"],
                           type_cycle_rows(tc)), ""]
        if gas == "SO2":
            big = [t for t in tc if t["n_fields"] >= SO2_TYPE_MIN_FIELDS]
            vals = [m["z_med"] for t in big for m in t["months"] if m["z_med"] is not None]
            months = sorted({m["month"] for t in tc for m in t["months"] if m["z_med"] is not None})
            g["so2_types_ge6"] = {"types": [t["type"] for t in big], "z_med_min": min(vals), "z_med_max": max(vals),
                                  "months_with_data": months}
            lines += [f"Типы от {SO2_TYPE_MIN_FIELDS} полей: " + ", ".join(f"{t['type_ru']} ({t['n_fields']})" for t in big)
                      + f"; медианы z по месяцам от {an.num(min(vals))} до {an.num(max(vals))}; месяцы с данными: "
                      + ", ".join(MONTH_RU[m - 1] for m in months) + ".", ""]
        named_ids = [rid for gg, rid, _, _ in NAMED_INSIDE if gg == gas and "-S" not in rid]
        peaks = named_peaks(fdict, summaries, named_ids)
        g["named_peaks"] = peaks
        lines += ["Месяц максимума и минимума медианы z у названных полей равнины (месяцы не меньше чем с 3 "
                  "наблюдёнными годами):", "",
                  an.table(["id", "имя", "максимум", "лет", "минимум"],
                           [[p["id"], p["name"], f"{MONTH_RU[p['max_month'] - 1]} {an.num(p['max_z_med'])}",
                             p["max_years"], f"{MONTH_RU[p['min_month'] - 1]} {an.num(p['min_z_med'])}"]
                            for p in peaks]), ""]

        # активный сезон по годам: самопроверка на всех полях, затем равнина
        f_typed = [r for r in typed if r["level"] == "field"]
        by_all = pb.by_year(pb.season_rows(f_typed, gas), z_min)
        ref_by = break_ref["gases"][gas]["by_year"]
        for y in pb.YEARS:
            if by_all[y]["n_observed"] != ref_by[str(y)]["n_observed"] or by_all[y]["active_share"] != ref_by[str(y)]["active_share"]:
                fail(f"{gas} {y}: активный сезон на всех полях {by_all[y]['n_observed']} / {by_all[y]['active_share']} "
                     f"не совпал с product_break_check.json")
        by_in = pb.by_year(pb.season_rows([r for r in f_typed if r["id"] in ins_ids], gas), z_min)
        g["season_by_year"] = {str(y): {k: by_in[y][k] for k in ("n_observed", "n_active", "active_share",
                                                                 "bg_mad_median", "exc_median")} for y in pb.YEARS}
        lines += ["### Активный сезон по годам (поля равнины)", "",
                  f"Сезон {'апрель-сентябрь' if gas == 'NO2' else 'апрель-август'}; запись активна при z_max не ниже "
                  f"z_min = {an.num(z_min)}; правило `product_break_check.by_year`.", "",
                  an.table(["год", "наблюдённых записей", "доля активных", "медиана bg_mad, мкмоль/м²",
                            "медиана exc, мкмоль/м²"],
                           [[y, by_in[y]["n_observed"], an.pct(by_in[y]["n_active"], by_in[y]["n_observed"]),
                             an.num(by_in[y]["bg_mad_median"], 2), an.num(by_in[y]["exc_median"], 2)]
                            for y in pb.YEARS]), ""]

        # ступени разброса фона на сменах версии L2: самопроверка на всех полях, затем равнина
        vs_all = pb.version_steps(f_typed, gas)
        ref_vs = break_ref["gases"][gas]["version_steps"]
        if ([s["step"] for s in vs_all["steps"]] != [s["step"] for s in ref_vs["steps"]]
                or vs_all["null_steps"] != ref_vs["null_steps"]):
            fail(f"{gas}: ступени на сменах версии L2 на всех полях не совпали с product_break_check.json")
        st = steps_summary(pb.version_steps([r for r in f_typed if r["id"] in ins_ids], gas))
        st_all = steps_summary(vs_all)
        g["version_steps"] = st
        g["version_steps_all_fields"] = {k: st_all[k] for k in ("changes", "steps_done", "step_min", "step_max",
                                                                "null_n", "null_p5_p50_p95", "outside")}
        lines += ["### Ступени разброса фона на сменах версии L2 (поля равнины)", "",
                  f"Правило `product_break_check.version_steps`: отношение медианы bg_mad по полям к медиане того же "
                  f"календарного месяца, ступень по {pb.STEP_MONTHS} месяцам до и после смены, месяцы от "
                  f"{pb.STEP_MIN_FIELDS} полей. Смен версии {st['changes']}, ступень посчитана у {st['steps_done']}"
                  + (f": {nz(st['step_min'], 3)}-{nz(st['step_max'], 3)}" if st["steps_done"] else "")
                  + f"; ступени без смены версии: n = {st['null_n']}"
                  + ("" if st["null_p5_p50_p95"] is None else ", p5 / p50 / p95 "
                     + " / ".join(an.num(x, 3) for x in st["null_p5_p50_p95"]))
                  + f"; вне 5-95 % {len(st['outside'])}"
                  + ("" if not st["outside"] else ": " + "; ".join(
                      f"{s['from']} → {s['to']} ({s['date']}) {an.num(s['step'], 3)}" for s in st["outside"]))
                  + f". На всех полях каталога: посчитано {st_all['steps_done']} из {st_all['changes']}, вне 5-95 % "
                  f"{len(st_all['outside'])}.", "",
                  an.table(["смена версии", "дата", "месяцев до / после", "ступень"],
                           [[f"{s['from']} → {s['to']}", s["date"], f"{s['months_before']} / {s['months_after']}",
                             nz(s["step"], 3)] for s in st["steps"]]), ""]

        # появившиеся и исчезнувшие: из готового отчёта по положению
        ad_rows = [r for r in ad_ref["gases"][gas]["rows"] if r["id"] in ins_ids]
        g["appear_disappear"] = {
            c: {"n": sum(r["class"] == c for r in ad_rows),
                "main": sum(r["class"] == c and r["tier"] == "catalogue" for r in ad_rows),
                "depends_on_2025": sum(r["class"] == c and bool(r.get("depends_on_2025")) for r in ad_rows)}
            for c in ("appeared", "disappeared")}
        lines += ["### Появившиеся и исчезнувшие ряды (поля равнины)", "",
                  f"Из `appear_disappear_v350.json` (правило скрипта {ad.SCRIPT_VERSION}): появившихся "
                  f"{g['appear_disappear']['appeared']['n']} (основных {g['appear_disappear']['appeared']['main']}, "
                  f"зависят от 2025 г. {g['appear_disappear']['appeared']['depends_on_2025']}), исчезнувших "
                  f"{g['appear_disappear']['disappeared']['n']} (основных {g['appear_disappear']['disappeared']['main']}, "
                  f"зависят от 2025 г. {g['appear_disappear']['disappeared']['depends_on_2025']}). Полей ровно с двумя "
                  f"активными годами {g['two_years']}, из них с 2025 г. {g['two_years_with_2025']}.", ""]
        result["gases"][gas] = g

    # названные источники равнины: правило и колонки как в А.5
    an.NAMED = NAMED_INSIDE
    lines += ["## Названные источники равнины", "", captured(an.section_named, all_fields, all_subs, csv_rows), ""]

    # пары газов
    cf = {g_: co.load_fields(g_) for g_ in GASES}
    for g_ in GASES:
        for f in cf[g_]:
            f["position_catalog"] = f["position"]
            if f["id"] in plain_set[g_]:
                f["position"] = INSIDE
            elif f["position"] == INSIDE:
                f["position"] = "buffer"
    pr = co.pairs(cf["NO2"], cf["SO2"], RADIUS_KM)
    m_no2, m_so2 = {i for i, _, _, _ in pr}, {j for _, j, _, _ in pr}
    ref25 = co_ref["by_radius"]["25"]
    if len(m_no2) != ref25["NO2"]["matched"] or len(m_so2) != ref25["SO2"]["matched"] or len(pr) != ref25["pairs"]:
        fail(f"пары газов {len(pr)} ({len(m_no2)} / {len(m_so2)}) не совпали с co_occurrence_v350.json")
    pair_res: dict = {"radius_km": RADIUS_KM}
    lines += ["## Пары газов (поля равнины)", "",
              "Правило `co_occurrence_v350`: пересечение полигонов или пики не дальше 25 км; партнёр берётся по всему "
              "каталогу (поле равнины может иметь пару в буфере).", ""]
    for gas, matched, other in (("NO2", m_no2, "SO2"), ("SO2", m_so2, "NO2")):
        fs = cf[gas]
        ins_idx = [i for i, f in enumerate(fs) if f["position"] == INSIDE]
        hit = [i for i in ins_idx if i in matched]
        by_type = {t: {"total": n, "matched": sum(1 for i in hit if fs[i]["type"] == t)}
                   for t, n in sorted(Counter(fs[i]["type"] for i in ins_idx).items())}
        partner_pos: Counter = Counter()
        for i, j, _, _ in pr:
            a, b = (i, j) if gas == "NO2" else (j, i)
            if fs[a]["position"] == INSIDE:
                partner_pos[cf[other][b]["position"]] += 1
        only_inside_partner = 0
        for a in hit:
            partners = [(j if gas == "NO2" else i) for i, j, _, _ in pr if (i if gas == "NO2" else j) == a]
            only_inside_partner += all(cf[other][b]["position"] == INSIDE for b in partners)
        rate = shifted_rate_inside([fs[i] for i in ins_idx], cf[other], region, RADIUS_KM)
        pair_res[gas] = {"inside_total": len(ins_idx), "inside_matched": len(hit), "by_type": by_type,
                         "pairs_by_partner_position": dict(partner_pos),
                         "matched_with_all_partners_inside": only_inside_partner, "shifted_rate_inside": rate}
        type_ru = {f["type"]: f["type_ru"] for f in fs}
        lines += [f"**{gas}**: пару {other} имеют {len(hit)} из {len(ins_idx)} полей равнины "
                  f"({an.pct(len(hit), len(ins_idx))}); справочный случайный уровень для равнины "
                  f"{an.num(100 * rate['median'])} % (5-95 %: {an.num(100 * rate['p05'])}-{an.num(100 * rate['p95'])} %, "
                  f"{rate['n_shifts']} сдвигов, выбор исполнителя). У {only_inside_partner} полей все партнёры лежат "
                  "внутри равнины; пар по положению партнёра: "
                  + "; ".join(f"{an.POS_RU[k]} {v}" for k, v in sorted(partner_pos.items())) + ".", "",
                  an.table(["тип поля", "полей равнины", "с парой"],
                           [[type_ru[t], v["total"], v["matched"]] for t, v in by_type.items()]), ""]
    far = [(i, j) for i, j, b, d in pr if b == "polygon" and d > 50.0]
    pair_res["polygon_pairs_peak_gt_50km"] = {
        "all": len(far), "polygon_pairs_all": sum(1 for _, _, b, _ in pr if b == "polygon"),
        "both_inside": sum(cf["NO2"][i]["position"] == INSIDE and cf["SO2"][j]["position"] == INSIDE for i, j in far),
        "polygon_pairs_both_inside": sum(1 for i, j, b, _ in pr if b == "polygon"
                                         and cf["NO2"][i]["position"] == INSIDE and cf["SO2"][j]["position"] == INSIDE)}
    q = pair_res["polygon_pairs_peak_gt_50km"]
    lines += [f"Пересекающихся пар с пиками дальше 50 км: {q['all']} из {q['polygon_pairs_all']} по каталогу, "
              f"{q['both_inside']} из {q['polygon_pairs_both_inside']} пар, где оба поля внутри равнины.", ""]
    result["pairs"] = pair_res

    # пары у названных полей равнины
    named_pairs = []
    for gas, rid, _, label in NAMED_INSIDE:
        if "-S" in rid:
            continue
        other = "SO2" if gas == "NO2" else "NO2"
        idx = next(i for i, f in enumerate(cf[gas]) if f["id"] == rid)
        partners = sorted((j if gas == "NO2" else i) for i, j, _, _ in pr if (i if gas == "NO2" else j) == idx)
        named_pairs.append({"id": rid, "label": label, "partners": [
            {"id": cf[other][b]["id"], "name": cf[other][b]["name"], "position": cf[other][b]["position"],
             "tier": cf[other][b]["tier"]} for b in partners]})
    result["named_pairs"] = named_pairs
    lines += ["Пары у названных полей равнины (партнёры второго газа по тому же правилу):", "",
              an.table(["поле", "id", "партнёров", "партнёры (id, имя, положение)"],
                       [[n["label"], n["id"], len(n["partners"]),
                         "; ".join(f"{p['id']} {p['name']} ({an.POS_RU[p['position']]})" for p in n["partners"][:8])
                         + (" и др." if len(n["partners"]) > 8 else "") or "нет"] for n in named_pairs]), ""]

    # пограничные поля: доля площади полигона в равнине с акваторией и удаление центроида от границы равнины
    lon0, lat0 = zapsib.centroid.x, zapsib.centroid.y
    aeqd = f"+proj=aeqd +lat_0={lat0:.2f} +lon_0={lon0:.2f} +datum=WGS84 +units=m +no_defs"
    to_aeqd = Transformer.from_crs("EPSG:4326", aeqd, always_xy=True)
    from_aeqd = Transformer.from_crs(aeqd, "EPSG:4326", always_xy=True)
    plain_aeqd = shp_transform(to_aeqd.transform, zapsib)
    border: dict = {}
    lines += ["## Пограничные поля", "",
              f"Поле отнесено к равнине при доле площади полигона не менее {an.num(pm.SHARE_MIN, 3)} внутри равнины с "
              "акваторией Обской губы (EPSG:6931). Ниже эта доля, доля без акватории и геодезическое удаление "
              "центроида от границы равнины (внутри равнины со знаком минус); «по центроиду» означает признак "
              "`position` каталога.", ""]
    for gas in GASES:
        props = {p["id"]: p for p in all_fields[gas]}
        rows_b = []
        for f in cf[gas]:
            m = member_rows[gas][f["id"]]
            p = props[f["id"]]
            rows_b.append({"id": f["id"], "name": f["name"], "position": f["position"],
                           "position_catalog": f["position_catalog"], "cells": p["cells"], "tier": p["tier"],
                           "share_inside": round(m["share_plain_with_bay"], 3), "share_land": round(m["share_plain"], 3),
                           "peak_inside": m["peak_inside_plain"],
                           "centroid_km": round(centroid_distance_km(p["lon"], p["lat"], plain_aeqd, to_aeqd,
                                                                     from_aeqd), 1)})
        wrong = [r for r in rows_b if (r["centroid_km"] <= 0) != (r["position_catalog"] == INSIDE)]
        if wrong:
            fail(f"{gas}: положение по центроиду не совпало с каталогом у {[r['id'] for r in wrong][:5]}")
        added_b = sorted((r for r in rows_b if r["position"] == INSIDE and r["position_catalog"] != INSIDE),
                         key=lambda r: -r["cells"])
        buf_touch = sorted((r for r in rows_b if r["position"] != INSIDE and r["share_inside"] > 0),
                           key=lambda r: -r["share_inside"])
        ins_out = sorted((r for r in rows_b if r["position"] == INSIDE and r["share_inside"] < 0.999),
                         key=lambda r: r["share_inside"])
        ins_cells = sum(r["cells"] for r in rows_b if r["position"] == INSIDE)
        border[gas] = {"added_by_area_rule": added_b, "outside_touching_plain": buf_touch,
                       "inside_crossing_boundary": ins_out,
                       "added_by_bay_only": sum(r["share_land"] < pm.SHARE_MIN for r in added_b),
                       "inside_below_half": sum(r["share_inside"] < 0.5 for r in ins_out),
                       "inside_cells_weighted_share": round(
                           sum(r["cells"] * r["share_inside"] for r in rows_b if r["position"] == INSIDE) / ins_cells, 3),
                       "by_share_min": member_doc["gases"][gas]["plain_by_share_min"],
                       "by_closing_km": member_doc["gases"][gas]["plain_by_closing_km"]}
        head = ["id", "имя", "по центроиду", "размер", "ячеек", "доля площади в равнине с акваторией", "без акватории",
                "пик внутри", "центроид от границы, км"]

        def brow(r: dict) -> list[object]:
            return [r["id"], r["name"], an.POS_RU[r["position_catalog"]], r["tier"], r["cells"],
                    an.pct(round(1000 * r["share_inside"]), 1000), an.pct(round(1000 * r["share_land"]), 1000),
                    "да" if r["peak_inside"] else "нет", an.num(r["centroid_km"])]

        lines += [f"**{gas}**. Добавлено правилом доли площади {len(added_b)} полей (по центроиду они были в буфере), "
                  f"из них {border[gas]['added_by_bay_only']} проходят порог только с акваторией губы. Поля равнины, "
                  f"полигон которых выходит за её границу: {len(ins_out)}, из них меньше половины площади внутри у "
                  f"{border[gas]['inside_below_half']}. Поля вне равнины, полигон которых её задевает: {len(buf_touch)}. "
                  f"Доля площади полей равнины, лежащая внутри неё (взвешено по ячейкам): "
                  f"{an.num(100 * border[gas]['inside_cells_weighted_share'])} %. Число полей равнины при других порогах "
                  "доли: " + "; ".join(f"{an.num(float(k), 2)}: {v}" for k, v in border[gas]["by_share_min"].items())
                  + "; при радиусе замыкания акватории: "
                  + "; ".join(f"{k} км: {v}" for k, v in border[gas]["by_closing_km"].items()) + ".", "",
                  "Добавленные поля:", "", an.table(head, [brow(r) for r in added_b]), "",
                  "Поля равнины, выходящие за её границу:", "", an.table(head, [brow(r) for r in ins_out]), "",
                  "Поля вне равнины, задевающие её:", "", an.table(head, [brow(r) for r in buf_touch]), ""]
    result["border_fields"] = border

    # эпизоды
    lines += ["## Эпизоды у полей равнины", ""]
    result["episodes"] = {}
    for gas in GASES:
        for ext in ("csv", "geojson"):
            p = EPI / f"episodes_{gas}_{PERIOD}.{ext}"
            inputs[p.name] = an.sha256(p)
        chk, _ = episodes_inside(gas)
        ref_ev = rc_ref["gases"][gas]["episodes"]["events"]["with_plain_field"]
        if chk["inside"]["events"] != ref_ev["events"] or chk["inside"]["quota"].get("in", 0) != ref_ev["in_quota"]:
            fail(f"{gas}: события у полей равнины по центроиду {chk['inside']['events']} / "
                 f"{chk['inside']['quota'].get('in', 0)} не совпали с review_checks_v350.json {ref_ev}")
        res, ep_lines = episodes_inside(gas, plain_set[gas])
        res["by_centroid"] = {"events": chk["inside"]["events"], "in_quota": chk["inside"]["quota"].get("in", 0),
                              "records": chk["records_inside"]["records"]}
        ep_lines += [f"По признаку каталога (центроид) было событий {chk['inside']['events']}, записей "
                     f"{chk['records_inside']['records']}, в выборке без помех {chk['inside']['quota'].get('in', 0)}."]
        result["episodes"][gas] = res
        lines += ep_lines + [""]

    for name in ("seasonal_cycle.json", "product_break_check.json", "co_occurrence_v350.json",
                 "appear_disappear_v350.json", "review_checks_v350.json", "plain_membership_v350.json"):
        inputs[name] = an.sha256(CAT / name)
    inputs["zapsib_boundary.geojson"] = an.sha256(ZAPSIB_GEOJSON)
    lines += ["## Происхождение", "",
              an.table(["газ", "config_id", "params_hash", "algorithm_version", "catalog_hash", "run_id"],
                       [[g_, p["config_id"], p["params_hash"], p["algorithm_version"], p["catalog_hash"], p["run_id"]]
                        for g_, p in result["provenance"].items()]), "",
              "sha256 входов:", ""] + [f"- `{k}`: `{v}`" for k, v in sorted(inputs.items())] + [""]

    OUT_JSON.write_text(an.dash(json.dumps(result, ensure_ascii=False, indent=1)) + "\n", encoding="utf-8",
                        newline="\n")
    OUT_MD.write_text(an.dash("\n".join(lines)), encoding="utf-8", newline="\n")
    print(f"готово: {OUT_MD.name} ({len(lines)} строк), {OUT_JSON.name}")


if __name__ == "__main__":
    main()
