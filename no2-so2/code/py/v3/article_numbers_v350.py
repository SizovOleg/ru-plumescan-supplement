"""Простые суммы по каталогу 3.5.0 для статьи о каталоге устойчивых источников NO₂/SO₂.

Задачи 2.1, 2.2, 2.3, часть 2.6 (версия 1.0) и 2.4, 2.5, 2.7 (версия 1.1) change
`openspec/changes/no2-so2-article-v3`; сводка чисел с адресами лежит в `article/v3_sources/numbers_v350.md`,
туда же вставлен вывод этого скрипта.

Скрипт ничего не пересчитывает в методике (сегментация, пороги, атрибуция, флаги, правило эпизодов не
трогаются): он только читает готовые файлы каталога и эпизодов 3.5.0 и складывает счётчики, которых нет в
отчётах в нужном разрезе.

Входы (по умолчанию `docs/v3/catalog_v350` и `docs/v3/episodes_v350` этого репозитория):
  sources_{NO2,SO2}_2019-2025.geojson            состав, положение, ярус, уверенность, типы, основания,
                                                 флаги, годы активности, обеспеченность по полю
  compare_v350_vs_v340.json, compare_v350_vs_v330.json
                                                 статусы полей между версиями (геометрия не менялась с
                                                 2026-10-06, поэтому id совпадают; ярус и уверенность
                                                 появившихся полей берутся из текущего geojson)
  synthetic_v2_{NO2,SO2}_2021-2022.json          разброс кольца и передача на площадках синтетики v2
  seasonal_cycle.json (версия 1.1)               сезонный ход по типам и известным источникам, шов SO₂
  product_break_check.json                       годы активного сезона, ступени фона на сменах версии L2
  sensitivity_v350.json (версия 1.1)             варианты z_min, min_cells и уровня t (отношение в буфере
                                                 и счёт отрицательных по ярусу в отчёте не печатаются)
  episodes_{NO2,SO2}_2019-2025.csv, .geojson     записи эпизодов с ярусом приёмки; события, квота и ярус
                                                 события сверяются с `config.acceptance.catalog`
  carry_over_2019-2025.json                      перенос перечня известных событий 3.3.0 на 3.5.0
  monthly_{NO2,SO2}_2019-2025.csv (--monthly-dir, необязательно)
                                                 обеспеченность по поясам и сезонам, типы пропусков,
                                                 превышения названных источников; CSV не лежит в git,
                                                 его sha256 сверяется с происхождением каталога
                                                 (`flags_update_2026-10-09.md` §8), при расхождении отказ

Вывод: Markdown в stdout. Без GEE и без импорта модулей проекта (они инициализируют GEE при импорте).

Запуск (CSV рядов лежит только в основном checkout):
  PYTHONIOENCODING=utf-8 python src/py/v3/article_numbers_v350.py --monthly-dir D:/test/RU-PlumeScan-v2/docs/v3/catalog_v350
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

VERSION = "1.1"
GASES = ("NO2", "SO2")
PERIOD = "2019-2025"
YEARS = tuple(range(2019, 2026))
POSITIONS = ("inside_region", "buffer", "external_reference")
POS_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TIERS = ("candidate", "catalogue")
TIER_RU = {"candidate": "кандидат (4-7 ячеек)", "catalogue": "каталог (от 8 ячеек)"}
TYPE_ORDER = ("energy", "metallurgy", "refining", "flare", "gas_field", "coal", "city", "mixed", "other",
              "unattributed")
BASIS_ORDER = ("inside_polygon", "within_15km_of_peak", "urban_overlap", "adjacent_field", "none")
# sha256 месячных CSV рядов каталога 3.5.0 из происхождения (flags_update_2026-10-09.md §8,
# provenance_update_2026-10-11.md §13): ряды с тех пор побайтно прежние
MONTHLY_CSV_SHA256 = {
    "NO2": "4deb7e52160767112cf894fd778b34d328d924779aeb785e7f5e96a26d72089a",
    "SO2": "86437708a6a42ee29ba4ea142c9868d4398276e514c4e22bca010f6a41829b56",
}
# широтные пояса по центроиду поля и сезоны
LAT_BELTS = ((0.0, 55.0, "< 55°"), (55.0, 60.0, "55-60°"), (60.0, 65.0, "60-65°"), (65.0, 70.0, "65-70°"),
             (70.0, 90.0, "≥ 70°"))
SEASONS = (("зима (XII-II)", (12, 1, 2)), ("весна (III-V)", (3, 4, 5)), ("лето (VI-VIII)", (6, 7, 8)),
           ("осень (IX-XI)", (9, 10, 11)))
# названные в каркасе источники (раздел 3.3) плюс Кузбасс и Рефтинская ГРЭС (решение 2026-10-07, п. 9);
# id проверяются по подстроке имени записи, при расхождении отказ (номера полей меняются при пересборке)
NAMED = (
    ("SO2", "SO2-F001", "Норильск", "Норильск (эталон)"),
    ("NO2", "NO2-F013", "Норильск", "Норильск (эталон)"),
    ("NO2", "NO2-F001", "KUZNETSK", "Кузбасс, слитое поле"),
    ("NO2", "NO2-F001-S01", "KUZNETSK", "Кузбасс: подъядро Новокузнецк"),
    ("NO2", "NO2-F001-S02", "Кемерово", "Кузбасс: подъядро Кемерово"),
    ("SO2", "SO2-F008", "Новокузнецк", "Кузбасс: Новокузнецк"),
    ("NO2", "NO2-F003", "Рефтинская", "Рефтинская ГРЭС"),
    ("SO2", "SO2-F007", "Рефтинская", "Рефтинская ГРЭС"),
    ("NO2", "NO2-F002", "Экибастуз", "Экибастуз и Павлодар, слитое поле"),
    ("NO2", "NO2-F002-S01", "Экибастуз", "Экибастуз: подъядро"),
    ("NO2", "NO2-F002-S02", "Павлодар", "Павлодар-Аксу: подъядро"),
    ("SO2", "SO2-F004", "Экибастуз", "Экибастуз"),
    ("SO2", "SO2-F009", "Павлодар", "Павлодар-Аксу"),
    ("NO2", "NO2-F008", "Омск", "Омск"),
    ("NO2", "NO2-F009", "Сургут", "Сургут"),
)
SO2_COMPARABLE_LAST_YEAR = 2024  # шов процессора SO₂ 02.07 с 2024-11-16: абсолютные величины 2019-2024
MONTH_RU = ("янв", "фев", "мар", "апр", "май", "июн", "июл", "авг", "сен", "окт", "ноя", "дек")
SEASONAL_VERSION = "1.1"  # сезонный ход с делением SO₂ по шву (downgrade_seasonal_update_2026-10-11.md)
SENSITIVITY_VERSION = "1.1"  # пакет чувствительности с единым правилом понижения
LOW_SUPPORT_YEARS = 3  # месяц источника с меньшим числом наблюдённых лет в сводку максимума не берётся
# как product_break_check.version_steps: ступень по ≤ 3 месяцам до и после смены, месяцы от 100 полей
STEP_MONTHS = 3
STEP_MIN_FIELDS = 100
TIER_ACC_RU = {"reliable": "надёжные", "candidate": "только кандидаты"}


def sha256(path: Path) -> str:
    """sha256 файла целиком."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pct(k: int, n: int) -> str:
    """Доля в процентах с одним знаком (запятая), пусто при нулевом знаменателе."""
    return "-" if n == 0 else f"{100.0 * k / n:.1f}".replace(".", ",") + " %"


def num(x: float, nd: int = 1) -> str:
    """Число с запятой."""
    return f"{x:.{nd}f}".replace(".", ",")


def quantiles(vals: list[float]) -> tuple[float, float, float]:
    """p10, медиана, p90 (метод inclusive, как в статистике отчётов)."""
    if len(vals) < 2:
        v = vals[0] if vals else float("nan")
        return v, v, v
    q = statistics.quantiles(vals, n=10, method="inclusive")
    return q[0], statistics.median(vals), q[-1]


def dash(s: str) -> str:
    """Короткое и длинное тире из имён входных файлов (например `source_name` эпизодов) заменяются дефисом:
    в тексте статьи и сводке чисел тире не используются."""
    return s.replace(chr(0x2013), "-").replace(chr(0x2014), "-")


def table(head: list[str], rows: list[list[object]]) -> str:
    """Таблица Markdown."""
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(dash(str(c)) for c in r) + " |" for r in rows]
    return "\n".join(out)


def load_catalog(path: Path) -> tuple[list[dict], list[dict], dict]:
    """Записи каталога: поля, подъядра, config."""
    src = json.loads(path.read_text(encoding="utf-8"))
    recs = [f["properties"] for f in src["features"]]
    fields = [p for p in recs if p["level"] == "field"]
    subs = [p for p in recs if p["level"] == "subcore"]
    return fields, subs, src.get("config") or {}


def base_confidence(p: dict, cfg: dict) -> str:
    """Уверенность до флагов по правилу config (повтор segment.base_confidence, без импорта модуля):
    равнина и эталон «уверенный», буфер по связному ядру не меньше confidence_min_cells при уровне config."""
    if float(p["confidence_z_min"]) != float(cfg["confidence_z_min"]):
        raise SystemExit(f"{p['id']}: уровень ядра записи {p['confidence_z_min']} не равен уровню config "
                         f"{cfg['confidence_z_min']}")
    if p["position"] != "buffer":
        return "confident"
    return "confident" if p["core_above_confidence_z"] >= cfg["confidence_min_cells"] else "probable"


def downgrade_reason(p: dict, cfg: dict) -> str:
    """Причина понижения уверенности (правило config: regional_bias всегда; иначе флаги у типа из
    downgrade_source_types или основания из downgrade_bases)."""
    flags = p.get("artefact_flags") or []
    if "regional_bias" in flags:
        return "regional_bias"
    if flags and p.get("attribution_basis") in cfg["downgrade_bases"]:
        return "флаги и смежное поле"
    if flags and p.get("source_type") in cfg["downgrade_source_types"]:
        return f"флаги и тип {p['source_type']}"
    return ""


def section_composition(gas: str, fields: list[dict], subs: list[dict], cfg: dict) -> None:
    """Состав каталога: положение, ярус, ячейки, площадь, уверенность до и после флагов."""
    print(f"\n### А.1 {gas}: состав (поля level = field)\n")
    print(f"Записей {len(fields) + len(subs)}: полей {len(fields)}, подъядер {len(subs)}. "
          f"z_min {cfg['z_min']}, ядро не меньше {cfg['min_cells']} ячеек, уровень «уверенный» буфера "
          f"{cfg['confidence_z_min']} (правило `{cfg['confidence_rule_version']}`).\n")
    rows = []
    tot_cells = sum(p["cells"] for p in fields)
    for pos in POSITIONS + ("всего",):
        sel = fields if pos == "всего" else [p for p in fields if p["position"] == pos]
        by_tier = Counter(p["tier"] for p in sel)
        cells = sum(p["cells"] for p in sel)
        area = sum(p["area_km2"] for p in sel)
        base = Counter(base_confidence(p, cfg) for p in sel)
        fin = Counter(p["confidence"] for p in sel)
        rows.append([POS_RU.get(pos, pos), len(sel), by_tier["catalogue"], by_tier["candidate"], cells,
                     pct(cells, tot_cells), num(area, 0), base["confident"], fin["confident"],
                     fin["probable"]])
    print(table(["положение", "полей", "ярус каталог", "ярус кандидат", "ячеек", "доля ячеек",
                 "площадь, км²", "уверенных до флагов", "уверенных после флагов", "вероятных после"], rows))
    biggest = max(fields, key=lambda p: p["cells"])
    print(f"\nКрупнейшее поле {biggest['id']} ({biggest.get('object_name')}, {POS_RU[biggest['position']]}): "
          f"{biggest['cells']} ячеек, {pct(biggest['cells'], tot_cells)} всех ячеек полей {gas}.")
    # уверенность после флагов по ярусу и положению
    rows = []
    for pos in POSITIONS:
        for tier in TIERS:
            sel = [p for p in fields if p["position"] == pos and p["tier"] == tier]
            if not sel:
                continue
            fin = Counter(p["confidence"] for p in sel)
            rows.append([POS_RU[pos], TIER_RU[tier], len(sel), fin["confident"], fin["probable"]])
    print("\nУверенность после флагов по положению и ярусу:\n")
    print(table(["положение", "ярус", "полей", "уверенный", "вероятный"], rows))
    # понижения
    down = Counter()
    up = []
    for p in fields:
        b = base_confidence(p, cfg)
        if b == "confident" and p["confidence"] == "probable":
            r = downgrade_reason(p, cfg)
            if not r:
                raise SystemExit(f"{p['id']}: понижен без причины по правилу config")
            down[(POS_RU[p["position"]], r)] += 1
        elif b == "probable" and p["confidence"] == "confident":
            up.append(p["id"])
    if up:
        raise SystemExit(f"{gas}: повышены относительно правила ядра: {up}")
    print("\nПонижено флагами (было «уверенный» по правилу положения и ядра, стало «вероятный»): "
          f"{sum(down.values())}; " + "; ".join(f"{k[0]}, {k[1]}: {v}" for k, v in sorted(down.items())) + ".")


def section_types(gas: str, fields: list[dict]) -> None:
    """Типы источников и основания атрибуции по положению; неатрибутированные по ярусу."""
    print(f"\n### А.2 {gas}: типы и основания атрибуции (поля)\n")
    ru = {p["source_type"]: p.get("source_type_ru") for p in fields}
    types = [t for t in TYPE_ORDER if t in ru] + sorted(set(ru) - set(TYPE_ORDER))
    rows = []
    for t in types:
        c = Counter(p["position"] for p in fields if p["source_type"] == t)
        n = sum(c.values())
        rows.append([f"{ru[t]} (`{t}`)", n, pct(n, len(fields)), c["inside_region"], c["buffer"],
                     c["external_reference"]])
    print(table(["тип", "полей", "доля", "равнина", "буфер", "эталон"], rows))
    rows = []
    bases = [b for b in BASIS_ORDER if any(p.get("attribution_basis") == b for p in fields)]
    for b in bases:
        c = Counter(p["position"] for p in fields if p.get("attribution_basis") == b)
        n = sum(c.values())
        rows.append([f"`{b}`", n, pct(n, len(fields)), c["inside_region"], c["buffer"], c["external_reference"]])
    print()
    print(table(["основание", "полей", "доля", "равнина", "буфер", "эталон"], rows))
    un = [p for p in fields if p["source_type"] == "unattributed"]
    c = Counter((p["position"], p["tier"]) for p in un)
    print(f"\nНеатрибутированных {len(un)} из {len(fields)} ({pct(len(un), len(fields))}); по положению и ярусу: "
          + "; ".join(f"{POS_RU[pos]} {TIER_RU[t].split(' ')[0]} {c[(pos, t)]}" for pos in POSITIONS for t in TIERS
                      if c[(pos, t)]) + ".")
    adj = [p for p in fields if p.get("attribution_basis") == "adjacent_field"]
    print(f"Основание «смежное поле»: полей {len(adj)}, из них ярус кандидат "
          f"{sum(1 for p in adj if p['tier'] == 'candidate')}, уверенных после флагов "
          f"{sum(1 for p in adj if p['confidence'] == 'confident')}.")


def section_flags(gas: str, fields: list[dict], subs: list[dict]) -> None:
    """Флаги артефактов по видам и положению."""
    print(f"\n### А.3 {gas}: флаги артефактов\n")
    kinds = Counter(f for p in fields for f in (p.get("artefact_flags") or []))
    rows = []
    for k, n in kinds.most_common():
        c = Counter(p["position"] for p in fields if k in (p.get("artefact_flags") or []))
        un = sum(1 for p in fields if k in (p.get("artefact_flags") or []) and p["source_type"] == "unattributed")
        cand = sum(1 for p in fields if k in (p.get("artefact_flags") or []) and p["tier"] == "candidate")
        rows.append([f"`{k}`", n, pct(n, len(fields)), c["inside_region"], c["buffer"], c["external_reference"],
                     un, cand])
    print(table(["флаг", "полей", "доля полей", "равнина", "буфер", "эталон", "неатрибут.", "кандидат"], rows))
    anyf = [p for p in fields if p.get("artefact_flags")]
    multi = sum(1 for p in anyf if len(p["artefact_flags"]) > 1)
    subf = sum(1 for p in subs if p.get("artefact_flags"))
    print(f"\nПолей хотя бы с одним флагом {len(anyf)} из {len(fields)} ({pct(len(anyf), len(fields))}), "
          f"с двумя и более {multi}; подъядер с флагами {subf} из {len(subs)}.")
    if "regional_bias" in kinds:
        for pos in ("inside_region", "buffer"):
            n_pos = sum(1 for p in fields if p["position"] == pos)
            k = sum(1 for p in fields if p["position"] == pos and "regional_bias" in (p.get("artefact_flags") or []))
            print(f"regional_bias, {POS_RU[pos]}: {k} из {n_pos} ({pct(k, n_pos)}).")
        k = kinds["regional_bias"]
        print(f"regional_bias, все поля: {k} из {len(fields)} ({pct(k, len(fields))}); записей с подъядрами "
              f"{k + sum(1 for p in subs if 'regional_bias' in (p.get('artefact_flags') or []))} из "
              f"{len(fields) + len(subs)}.")


def section_years(gas: str, fields: list[dict]) -> None:
    """Годы активности внутри года (years_active, DNA 3.2 §2.1) и обеспеченность по полю."""
    print(f"\n### А.4 {gas}: годы активности внутри года (поле `n_years_active`, число активных лет 0-7)\n")
    rows = []
    groups = [("все поля", fields)] + [(POS_RU[pos], [p for p in fields if p["position"] == pos]) for pos in POSITIONS] \
        + [(TIER_RU[t], [p for p in fields if p["tier"] == t]) for t in TIERS]
    for name, sel in groups:
        c = Counter(p["n_years_active"] for p in sel)
        rows.append([name, len(sel)] + [c[k] for k in range(0, 8)] + [pct(c[7], len(sel))])
    print(table(["группа", "полей"] + [str(k) for k in range(0, 8)] + ["доля 7 из 7"], rows))
    per_year = Counter(y for p in fields for y in p["years_active"])
    print("\nПолей, активных в году: " + "; ".join(f"{y} {per_year[y]}" for y in YEARS) + ".")
    dep = [p["id"] for p in fields if p["n_years_active"] == 2 and 2025 in p["years_active"]]
    print(f"Полей ровно с двумя годами активности, один из которых 2025: {len(dep)} ({', '.join(dep)}).")
    ww = Counter((p["persistent_whole_period"], p["n_years_active"] == 7) for p in fields)
    print(f"`persistent_whole_period` (медиана z_max за период не ниже z_min): полей {ww[(True, True)] + ww[(True, False)]}; "
          f"из активных все 7 лет {ww[(True, True)]} из {ww[(True, True)] + ww[(False, True)]}.")
    print(f"\n**{gas}: обеспеченность по полю** (`n_months_observed` из 84 месяцев, p10 / медиана / p90; "
          "`n_months_active` то же):\n")
    rows = []
    for name, sel in groups[:4]:
        if not sel:
            continue
        o = quantiles([float(p["n_months_observed"]) for p in sel])
        a = quantiles([float(p["n_months_active"]) for p in sel])
        rows.append([name, len(sel), " / ".join(num(x, 0) for x in o), " / ".join(num(x, 0) for x in a)])
    print(table(["группа", "полей", "наблюдённых месяцев", "активных месяцев"], rows))


def season_of(month: int) -> str:
    """Сезон по номеру месяца."""
    for name, months in SEASONS:
        if month in months:
            return name
    raise ValueError(month)


def belt_of(lat: float) -> str:
    """Широтный пояс по широте центроида поля."""
    for lo, hi, name in LAT_BELTS:
        if lo <= lat < hi:
            return name
    raise ValueError(lat)


def load_monthly(path: Path, gas: str) -> list[dict]:
    """Строки месячного CSV рядов после сверки sha256 с происхождением каталога."""
    have = sha256(path)
    if have != MONTHLY_CSV_SHA256[gas]:
        raise SystemExit(f"{path}: sha256 {have[:16]}… не равен записанному в происхождении каталога "
                         f"{MONTHLY_CSV_SHA256[gas][:16]}…: ряды не те, числа не печатаются")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def section_coverage(gas: str, fields: list[dict], rows: list[dict]) -> None:
    """Доля наблюдённых месяцев полей по широтным поясам и сезонам, типы пропусков."""
    lat = {p["id"]: float(p["lat"]) for p in fields}
    fr = [r for r in rows if r["level"] == "field"]
    if len(fr) != len(fields) * 84:
        raise SystemExit(f"{gas}: строк полей {len(fr)}, ожидалось {len(fields)} × 84")
    print(f"\n### А.4 {gas}: обеспеченность рядов (поле × месяц, {len(fr)} строк)\n")
    obs = sum(1 for r in fr if r["observed"] == "True")
    gaps = Counter(r["gap_reason"] for r in fr if r["observed"] != "True")
    print(f"Наблюдено {obs} из {len(fr)} ({pct(obs, len(fr))}); пропуски: по обеспеченности (`coverage`) "
          f"{gaps['coverage']} ({pct(gaps['coverage'], len(fr))}), вне окна освещённости "
          f"(`outside_illumination`) {gaps['outside_illumination']} ({pct(gaps['outside_illumination'], len(fr))})"
          + (f", прочие {sum(v for k, v in gaps.items() if k not in ('coverage', 'outside_illumination'))}"
             if set(gaps) - {"coverage", "outside_illumination"} else "") + ".\n")
    cell: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0, 0, 0])
    for r in fr:
        k = (belt_of(lat[r["id"]]), season_of(int(r["month"])))
        c = cell[k]
        c[0] += 1
        if r["observed"] == "True":
            c[1] += 1
        elif r["gap_reason"] == "coverage":
            c[2] += 1
        elif r["gap_reason"] == "outside_illumination":
            c[3] += 1
    n_fields = Counter(belt_of(v) for v in lat.values())
    out = []
    for _, _, belt in LAT_BELTS:
        if not n_fields[belt]:
            continue
        line = [belt, n_fields[belt]]
        for s, _ in SEASONS:
            c = cell[(belt, s)]
            line.append(f"{pct(c[1], c[0])} ({pct(c[3], c[0])})")
        out.append(line)
    print("Доля наблюдённых месяцев (в скобках доля пропусков «вне окна освещённости») по поясу центроида поля:\n")
    print(table(["пояс", "полей"] + [s for s, _ in SEASONS], out))


def section_named(fields_by_gas: dict[str, list[dict]], subs_by_gas: dict[str, list[dict]],
                  rows_by_gas: dict[str, list[dict]]) -> None:
    """Названные источники: годы активности, обеспеченность, превышения (z и exc)."""
    print("\n### А.5 Названные источники (каркас 3.3, 4.3)\n")
    out = []
    for gas, rid, key, label in NAMED:
        recs = {p["id"]: p for p in fields_by_gas[gas] + subs_by_gas[gas]}
        if rid not in recs:
            raise SystemExit(f"{rid}: нет в каталоге")
        p = recs[rid]
        if key not in (p.get("object_name") or "") and not any(key in (o.get("name") or "") for o in p.get("objects") or []):
            raise SystemExit(f"{rid}: имя «{p.get('object_name')}» не содержит «{key}»; номера полей сменились")
        yrs = p["years_active"]
        yrs_s = "все 7" if len(yrs) == 7 else ", ".join(str(y) for y in yrs)
        exc_s = "-"
        rows = rows_by_gas.get(gas)
        if rows is not None:
            obs = [r for r in rows if r["id"] == rid and r["observed"] == "True"]
            if gas == "SO2":
                obs = [r for r in obs if int(r["year"]) <= SO2_COMPARABLE_LAST_YEAR]
            ex = [float(r["exc"]) for r in obs]
            exc_s = f"{num(statistics.median(ex))} / {num(max(ex))}" if ex else "-"
        out.append([label, f"`{rid}`", POS_RU[p["position"]], p["tier"], p["cells"], p["confidence"],
                    ", ".join(p.get("artefact_flags") or []) or "-", yrs_s,
                    f"{p['n_months_active']} / {p['n_months_observed']}", num(p["wmax_max"], 2),
                    num(p["z_max_period_median"], 2) if p.get("z_max_period_median") is not None else "-",
                    num(p["exc_period_median"]) if p.get("exc_period_median") is not None else "-", exc_s])
    print(table(["источник", "id", "положение", "ярус", "ячеек", "уверенность", "флаги", "годы активности",
                 "активных / наблюдённых мес.", "wmax макс.", "медиана z_max за период",
                 "медиана exc за период (geojson), мкмоль/м²", "exc медиана / макс. по рядам*, мкмоль/м²"], out))
    print("\n\\* По наблюдённым месяцам месячного CSV; у SO₂ только 2019-2024 (шов процессора 02.07 с 2024-11-16). "
          "Колонка geojson у SO₂ включает 2025 г.")
    omsk = [p for p in fields_by_gas["SO2"] if (p.get("object_name") or "").startswith("Омск")]
    print(f"\nSO₂, поля с именем «Омск» (имя по словарю городов в 25 км от пика): {len(omsk)}, ячеек "
          f"{sum(p['cells'] for p in omsk)}; " + "; ".join(
              f"{p['id']} {p['cells']} яч., {p['tier']}, {p.get('attribution_basis')}, лет {p['n_years_active']}"
              for p in sorted(omsk, key=lambda q: -q["cells"])) + ".")
    surg = [p for p in fields_by_gas["SO2"] if "Сургут" in (p.get("object_name") or "")]
    print(f"SO₂, поля с именем «Сургут»: {len(surg)}.")


def section_compare(cat_dir: Path, fields_by_gas: dict[str, list[dict]]) -> None:
    """Появившиеся и исчезнувшие поля против 3.4.0 и 3.3.0 с текущими ярусом и уверенностью."""
    print("\n### А.6 Сопоставление версий: появившиеся и исчезнувшие поля с текущими ярусом и уверенностью\n")
    out = []
    for ver, fn in (("3.4.0", "compare_v350_vs_v340.json"), ("3.3.0", "compare_v350_vs_v330.json")):
        data = json.loads((cat_dir / fn).read_text(encoding="utf-8"))
        for g in data:
            gas = g["gas"]
            cur = {p["id"]: p for p in fields_by_gas[gas]}
            for i in g["ids"]:
                if i["new_id"] not in cur or cur[i["new_id"]]["cells"] != i["cells"]:
                    raise SystemExit(f"{fn}: {i['new_id']} не совпадает с текущим каталогом по числу ячеек")
            for pos in POSITIONS:
                cn = g["counts_new"][pos]
                co = g["counts_old"][pos]
                app = [cur[i["new_id"]] for i in g["ids"] if i["status"] == "appeared" and i["position"] == pos]
                dis = [i for i in g["old_unmatched"] if i["status"] == "disappeared" and i["position"] == pos]
                if cn["total"] == 0 and co["total"] == 0:
                    continue
                at = Counter(p["tier"] for p in app)
                ac = Counter(p["confidence"] for p in app)
                dt = Counter(i["tier"] for i in dis)
                out.append([f"{gas} против {ver}", POS_RU[pos], f"{cn['total']} / {co['total']}", cn["same"],
                            f"{cn['total'] - cn['appeared']} ({pct(cn['total'] - cn['appeared'], cn['total'])})",
                            f"{len(app)} (кат. {at['catalogue']}, канд. {at['candidate']}; увер. {ac['confident']})",
                            f"{len(dis)} (кат. {dt['catalogue']}, канд. {dt['candidate']})"])
    print(table(["пара", "положение", "полей 3.5.0 / прежних", "то же (взаимная доля ≥ 50 %)",
                 "есть общая площадь", "появилось (ярус; уверенных сейчас)", "исчезло (ярус в прежней версии)"],
                out))


def section_synthetic(cat_dir: Path) -> None:
    """Разброс кольца, передача и A* на площадках синтетики v2 (диапазоны по 11 площадкам)."""
    print("\n### А.7 Синтетика v2: разброс кольца и передача (11 площадок, лето 2021-2022)\n")
    out = []
    for gas in GASES:
        d = json.loads((cat_dir / f"synthetic_v2_{gas}_2021-2022.json").read_text(encoding="utf-8"))
        zmin = float(d["config"]["segmentation"]["z_min"])
        rs = d["ring_spread"]
        mad = [v["mad_summer_median"] for v in rs.values()]
        s = [v["S_summer_median"] for v in rs.values()]
        tr = [statistics.median(v["transfer"].values()) for v in rs.values()]
        astar = [zmin * v["S_summer_median"] / statistics.median(v["transfer"].values()) for v in rs.values()]
        out.append([gas, len(rs), f"{num(min(mad), 2)}-{num(max(mad), 2)} (медиана {num(statistics.median(mad), 2)})",
                    f"{num(min(s), 2)}-{num(max(s), 2)} (медиана {num(statistics.median(s), 2)})",
                    f"{num(min(tr), 3)}-{num(max(tr), 3)}",
                    f"{num(min(astar), 0)}-{num(max(astar), 0)} (медиана {num(statistics.median(astar), 0)})",
                    num(float(d["analysis"]["full_recovery_from"]), 0), d["provenance"]["run_id"]])
    print(table(["газ", "площадок", "медиана |v − m| кольца летом (mad), мкмоль/м²",
                 "1,4826 · max(mad, пол) («S лето» отчёта), мкмоль/м²", "передача", "A* = z_min · S / передача",
                 "полное восстановление с A", "run_id"], out))


def check_sources_sha(cat_dir: Path, inputs: dict[str, str], report: str) -> None:
    """Отчёт посчитан по тем же файлам источников, что читает этот скрипт (sha256 из блока происхождения)."""
    for gas in GASES:
        name = f"sources_{gas}_{PERIOD}.geojson"
        have = sha256(cat_dir / name)
        if inputs.get(name) != have:
            raise SystemExit(f"{report}: {name} в происхождении {str(inputs.get(name))[:12]}…, на диске {have[:12]}…: "
                             "отчёт посчитан не по нынешнему каталогу")


def section_seasonal(cat_dir: Path) -> None:
    """Сезонный ход 1.1 (`seasonal_cycle.json`): по типам месяцы максимума и минимума медианы z и значения
    I-III и VI-VIII; у выбранных известных источников месяцы максимума и минимума медианы z поля (только месяцы,
    наблюдённые не меньше чем в LOW_SUPPORT_YEARS годах); шов продукта SO₂ из блока `product_break`."""
    d = json.loads((cat_dir / "seasonal_cycle.json").read_text(encoding="utf-8"))
    prov = d["provenance"]
    if prov["script_version"] != SEASONAL_VERSION:
        raise SystemExit(f"seasonal_cycle.json версии {prov['script_version']}, ожидалась {SEASONAL_VERSION}")
    check_sources_sha(cat_dir, prov["inputs"], "seasonal_cycle.json")
    print("\n### А.9 Сезонный ход 1.1: типы и известные источники (`seasonal_cycle.json`)\n")
    print(f"Прогон {prov['run_date']}, `seasonal_cycle.py` версия {prov['script_version']}; файлы источников в его "
          "происхождении те же, что читает этот скрипт (sha256 сверен). Тип: медиана по полям типа от медианы z поля в "
          "месяце, поле входит, если месяц наблюдён не меньше чем в 3 годах (член `type_cycle`); в скобках число таких "
          "полей; размах = максимум минус минимум по месяцам с данными (по неокруглённым значениям). z за 2019-2025 у "
          "обоих газов. Известные источники: месяцы с медианой z поля не меньше чем по "
          f"{LOW_SUPPORT_YEARS} наблюдённым годам (как «*» в отчёте), в скобках число лет.")
    for gas in GASES:
        g = d["gases"][gas]
        print(f"\n**{gas}, типы** (полей {g['n_fields']}):\n")
        rows = []
        for t in g["type_cycle"]:
            ms = {m["month"]: m for m in t["months"] if m["n_fields"] and m["z_med"] is not None}
            hi = max(ms.values(), key=lambda m: m["z_med"])
            lo = min(ms.values(), key=lambda m: m["z_med"])

            def cell(k: int, ms: dict = ms) -> str:
                m = ms.get(k)
                return "нет" if m is None else f"{num(m['z_med'])} ({m['n_fields']})"

            nodata = ", ".join(MONTH_RU[k - 1] for k in range(1, 13) if k not in ms) or "-"
            rows.append([f"{t['type_ru']} (`{t['type']}`)", t["n_fields"], len(ms),
                         f"{MONTH_RU[hi['month'] - 1]} {num(hi['z_med'])} ({hi['n_fields']})",
                         f"{MONTH_RU[lo['month'] - 1]} {num(lo['z_med'])} ({lo['n_fields']})",
                         num(hi["z_med"] - lo["z_med"]), " / ".join(cell(k) for k in (1, 2, 3)),
                         " / ".join(cell(k) for k in (6, 7, 8)), nodata])
        print(table(["тип", "полей", "месяцев с данными", "максимум", "минимум", "размах", "янв / фев / мар",
                     "июн / июл / авг", "без данных"], rows))
        sel = [c for c in g["candidates"] if c["selected"]]
        print(f"\n**{gas}, известные источники:** кандидатов {len(g['candidates'])} (сопоставленных с внешним каталогом "
              f"{g['n_matched']}), выбрано {len(sel)}.\n")
        rows = []
        for c in sel:
            f = c["field"]
            ms = [m for m in c["months"] if m["n_observed"] >= LOW_SUPPORT_YEARS and m.get("z_med") is not None]
            gt = c["gap_totals"]
            if ms:
                hi = max(ms, key=lambda m: m["z_med"])
                lo = min(ms, key=lambda m: m["z_med"])
                hi_s = f"{MONTH_RU[hi['month'] - 1]} {num(hi['z_med'])} ({hi['n_observed']})"
                lo_s = f"{MONTH_RU[lo['month'] - 1]} {num(lo['z_med'])} ({lo['n_observed']})"
            else:
                hi_s = lo_s = "-"
            rows.append([f"`{c['id']}`", f["object_name"], POS_RU[f["position"]], f["source_type_ru"], len(ms), hi_s,
                         lo_s, f"{gt['observed']} / {gt['gap_coverage']} / {gt['gap_outside_illumination']}"])
        print(table(["id", "объект", "положение", "тип", "месяцев от 3 лет", "максимум медианы z", "минимум",
                     "наблюдено / о / н из 84"], rows))
        pb = g.get("product_break")
        if pb:
            print(f"\nШов продукта {gas} (член `product_break`): «{pb['note']}»; версия {pb['version']} с {pb['date']}; "
                  f"сопоставимые годы {'-'.join(str(y) for y in pb['comparable_years'])}, после шва "
                  f"{', '.join(str(y) for y in pb['after_years'])}; наблюдённых записей рядов после шва "
                  f"{pb['observed_rows_after']} из {pb['observed_rows']} ({pct(pb['observed_rows_after'], pb['observed_rows'])}), "
                  f"процессоры после шва {', '.join(pb['processors_after'])}.")
        else:
            print(f"\nШов продукта {gas}: пометки нет, деления периода нет.")


def section_product_break(cat_dir: Path) -> None:
    """Межгодовая динамика активного сезона и ступени фона на сменах версии L2 (`product_break_check.json`).
    Месяцы, по которым считана ступень, восстанавливаются тем же правилом (`product_break_check.version_steps`)
    и ступень пересчитывается: расхождение с json больше 0,001 даёт отказ."""
    d = json.loads((cat_dir / "product_break_check.json").read_text(encoding="utf-8"))
    print("\n### А.10 Межгодовая динамика активного сезона и смены версии L2 (`product_break_check.json`)\n")
    print("Активный сезон (член `season_months`): " + "; ".join(
        f"{gas} {', '.join(MONTH_RU[m - 1] for m in d['season_months'][gas])}" for gas in GASES)
          + ". Поле-месяц активен при z_max не ниже z_min; медианы по наблюдённым поле-месяцам сезона; парная разность: "
          "медиана z_max поля за год против остальных лет 2019-2024 (член `new_vs_old.paired_z_max`); «≤ 2 лет»: поля, "
          "активные в году, у которых лет активности не больше двух (`dependency.years`). Ступень фона: медиана "
          "отношения bg_mad месяца к медиане того же календарного месяца за все годы за ≤ 3 месяца после месяца смены к "
          "≤ 3 месяцам до него, только месяцы от 100 полей; месяц смены не входит. Месяцы восстановлены этим скриптом "
          "тем же правилом, ступень сверена с json.")
    for gas in GASES:
        G = d["gases"][gas]
        print(f"\n**{gas}** (z_min {num(G['z_min'])}):\n")
        rows = []
        pz = G["new_vs_old"]["paired_z_max"]
        dep = G["dependency"]["years"]
        for y, v in G["by_year"].items():
            rows.append([y, v["n_observed"], v["n_active"], pct(v["n_active"], v["n_observed"]),
                         num(v["z_max_active_q"][1], 2), num(v["bg_mad_median"], 2), num(v["exc_median"], 2),
                         f"{num(pz[y]['median_diff'], 3)}; {pct(round(pz[y]['share_positive'] * 1000), 1000)}",
                         f"{dep[y]['catalog_active']} / {dep[y]['catalog_active_with_le2_years']}"])
        print(table(["год", "поле-месяцев сезона", "активных", "доля активных", "медиана z_max активных",
                     "медиана bg_mad, мкмоль/м²", "медиана exc, мкмоль/м²", "парная разность z_max: медиана; доля > 0",
                     "активных полей / из них ≤ 2 лет"], rows))
        nv = G["new_vs_old"]
        p2 = {k: f"{nv[k]:.2g}".replace(".", ",") for k in ("mw_p_z_all", "mw_p_z_active", "mw_p_z_max_all",
                                                              "mw_p_z_max_active")}
        print(f"\n2025 против 2019-2024, критерий Манна-Уитни (p): z все {p2['mw_p_z_all']}, z активных "
              f"{p2['mw_p_z_active']}, z_max все {p2['mw_p_z_max_all']}, z_max активных {p2['mw_p_z_max_active']}.")
        vs = G["version_steps"]
        monthly = vs["monthly"]
        good = [ym for ym in sorted(monthly) if monthly[ym]["n_fields"] >= STEP_MIN_FIELDS]
        n_lo, _, n_hi = vs["null_steps"]["p5_p50_p95"]
        rows = []
        outside = []
        for s in vs["steps"]:
            t = s["date_utc"][:7]
            before = [ym for ym in good if ym < t][-STEP_MONTHS:]
            after = [ym for ym in good if ym > t][:STEP_MONTHS]
            rb = statistics.median(monthly[ym]["ratio_to_calendar"] for ym in before) if before else None
            ra = statistics.median(monthly[ym]["ratio_to_calendar"] for ym in after) if after else None
            for mine, stored, what in ((rb, s["ratio_before"], "до"), (ra, s["ratio_after"], "после")):
                if (mine is None) != (stored is None) or (mine is not None and abs(mine - stored) > 0.001):
                    raise SystemExit(f"{gas} {s['from']} → {s['to']}: отношение {what} {mine} не равно записанному {stored}")
            step = s["step"]
            flag = "-" if step is None else ("вне" if step < n_lo or step > n_hi else "внутри")
            if flag == "вне":
                outside.append(f"{s['from']} → {s['to']} {num(step, 3)}")
            rows.append([f"{s['from']} → {s['to']}", s["date_utc"][:10],
                         ", ".join(f"{ym} ({num(monthly[ym]['ratio_to_calendar'], 3)})" for ym in before) or "-",
                         ", ".join(f"{ym} ({num(monthly[ym]['ratio_to_calendar'], 3)})" for ym in after) or "-",
                         "-" if step is None else num(step, 3), flag])
        print()
        print(table(["смена версии", "дата", "месяцы до (отношение)", "месяцы после (отношение)", "ступень",
                     "к 5-95 % ступеней без смены"], rows))
        steps = [s["step"] for s in vs["steps"] if s["step"] is not None]
        print(f"\nСтупеней посчитано {len(steps)} из {len(vs['steps'])} смен, диапазон {num(min(steps), 3)}-"
              f"{num(max(steps), 3)}; ступени без смены версии: n = {vs['null_steps']['n']}, p5 / p50 / p95 "
              + " / ".join(num(x, 3) for x in vs["null_steps"]["p5_p50_p95"])
              + f"; вне этого диапазона {len(outside)}: " + ("; ".join(outside) if outside else "нет") + ".")


def load_episodes(ep_dir: Path, gas: str) -> tuple[list[dict], dict]:
    """Записи эпизодов (CSV) и config каталога эпизодов (geojson); run_id CSV и geojson должны совпадать."""
    with (ep_dir / f"episodes_{gas}_{PERIOD}.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    cfg = json.loads((ep_dir / f"episodes_{gas}_{PERIOD}.geojson").read_text(encoding="utf-8"))["config"]
    bad = {r["run_id"] for r in rows} - {cfg["run_id"]}
    if bad:
        raise SystemExit(f"episodes_{gas}: run_id CSV {sorted(bad)} не равен run_id geojson {cfg['run_id']}")
    return rows, cfg


def event_quota(recs: list[dict]) -> str:
    """Квота события консервативно, как в сборке: хоть одна запись вне квоты делает событие вне квоты, иначе хоть
    одна неопределённая делает его неопределённым."""
    q = [r["in_quota"] for r in recs]
    if "False" in q:
        return "out"
    if "" in q:
        return "undetermined"
    return "in"


def fnum(r: dict, key: str) -> float | None:
    """Число из ячейки CSV, пусто -> None."""
    v = r.get(key, "")
    return None if v in ("", None) else float(v)


def section_episodes(ep_dir: Path) -> None:
    """Эпизоды по ярусам приёмки: годы, календарные месяцы, медианы мер, доли флагов, Норильск."""
    print("\n### А.11 Эпизоды по ярусам приёмки (`episodes_{gas}_2019-2025.csv`)\n")
    print("Записи у источников каталога (`tier = source`), Норильск (`external_reference`) отдельно. Событие: записи с "
          "одним `event_id`; ярус события «надёжные», если в нём есть запись `acceptance_tier = reliable`, иначе «только "
          "кандидаты» (как в сборке); квота события консервативно: хоть одна запись вне квоты делает событие вне квоты, "
          "иначе хоть одна неопределённая делает его неопределённым. Счёт записей, событий и событий в квоте по ярусам "
          "сверен с `config.acceptance.catalog` geojson (при расхождении отказ). Год и месяц события по дате пролёта. "
          "Перечень известных событий: записи перечня 3.3.0, найденные переносом (`carry_over_2019-2025.json`, член "
          "`records[].new_episode_id`); отношение к событию установлено на 3.3.0.")
    carry = json.loads((ep_dir / "carry_over_2019-2025.json").read_text(encoding="utf-8"))
    for gas in GASES:
        rows, cfg = load_episodes(ep_dir, gas)
        src = [r for r in rows if r["tier"] == "source"]
        ref = [r for r in rows if r["tier"] == "external_reference"]
        ev: dict[str, list[dict]] = defaultdict(list)
        for r in src:
            ev[r["event_id"]].append(r)
        etier = {e: ("reliable" if any(r["acceptance_tier"] == "reliable" for r in rs) else "candidate")
                 for e, rs in ev.items()}
        equota = {e: event_quota(rs) for e, rs in ev.items()}
        edate = {e: rs[0]["date"] for e, rs in ev.items()}
        if any(len({r["date"] for r in rs}) != 1 for rs in ev.values()):
            raise SystemExit(f"{gas}: у события записи разных дат")
        cat = cfg["acceptance"]["catalog"]["episodes"]
        mine = {"records": Counter(r["acceptance_tier"] for r in src), "events": Counter(etier.values()),
                "events_quota": Counter(etier[e] for e in ev if equota[e] == "in")}
        for key in ("records", "events", "events_quota"):
            for t in ("reliable", "candidate"):
                if mine[key][t] != cat[key][t]:
                    raise SystemExit(f"{gas}: {key} {t} {mine[key][t]} не равно config.acceptance.catalog {cat[key][t]}")
        acc = cfg["acceptance"]
        print(f"\n**{gas}**: правило `{acc['rule_version']}`, строка контроля `{acc['gate']}`; Z надёжных "
              f"{num(acc['z_reliable'], 0)}, Z кандидатов {num(acc['z_candidate'], 0)}, каталог при Z "
              f"{num(acc['z_catalog'], 0)}; записей у источников {len(src)}, событий {len(ev)}, Норильск записей "
              f"{len(ref)}; сверка с `config.acceptance.catalog`: совпало.\n")
        tiers = [t for t in ("reliable", "candidate") if mine["records"][t]]
        rows_y = []
        for y in YEARS:
            ys = str(y)
            es = [e for e in ev if edate[e].startswith(ys)]
            rs = [r for r in src if r["date"].startswith(ys)]
            line: list[object] = [y]
            for t in tiers:
                et = [e for e in es if etier[e] == t]
                line.append(f"{sum(1 for r in rs if r['acceptance_tier'] == t)} / {len(et)} / "
                            f"{sum(1 for e in et if equota[e] == 'in')}")
            line += [sum(1 for e in es if equota[e] == "out"), sum(1 for e in es if equota[e] == "undetermined")]
            rows_y.append(line)
        tot: list[object] = ["всего"]
        for t in tiers:
            et = [e for e in ev if etier[e] == t]
            tot.append(f"{mine['records'][t]} / {len(et)} / {sum(1 for e in et if equota[e] == 'in')}")
        tot += [sum(1 for e in ev if equota[e] == "out"), sum(1 for e in ev if equota[e] == "undetermined")]
        rows_y.append(tot)
        print(table(["год"] + [f"{TIER_ACC_RU[t]}: записей / событий / в квоте" for t in tiers]
                    + ["событий вне квоты", "событий не опр."], rows_y))
        rows_m = []
        for m in range(1, 13):
            es = [e for e in ev if int(edate[e][5:7]) == m]
            line = [MONTH_RU[m - 1]]
            for t in tiers:
                et = [e for e in es if etier[e] == t]
                line.append(f"{len(et)} ({sum(1 for e in et if equota[e] == 'in')})")
            rows_m.append(line)
        print("\nСобытий по календарному месяцу (в скобках в квоте):\n")
        print(table(["месяц"] + [TIER_ACC_RU[t] for t in tiers], rows_m))
        rows_s = []
        groups = [(TIER_ACC_RU[t], [r for r in src if r["acceptance_tier"] == t]) for t in tiers]
        if len(tiers) > 1:
            groups.append(("все записи", src))
        groups.append(("Норильск", ref))
        for name, rs in groups:
            if not rs:
                continue

            def med(key: str, nd: int, rs: list[dict] = rs) -> str:
                vals = [x for x in (fnum(r, key) for r in rs) if x is not None]
                return num(statistics.median(vals), nd) if vals else "-"

            def share(key: str, val: str, rs: list[dict] = rs) -> str:
                k = sum(1 for r in rs if r.get(key) == val)
                return f"{k} ({pct(k, len(rs))})"

            rows_s.append([name, len(rs), med("z_rule", 1), med("a_max", 1), med("n_px", 0), med("group_area_km2", 0),
                           med("d_sum_mol", 0), share("fire_near", "True"), share("aerosol_group", "True"),
                           share("aerosol_group", ""), share("fire", "True"), share("edge", "True")])
        print("\nМедианы по записям и доли флагов (в скобках доля записей группы):\n")
        print(table(["записи", "n", "медиана z_rule", "медиана a_max", "медиана пикс. группы", "медиана площади группы, км²",
                     "медиана d_sum_mol, моль (не эмиссия)", "`fire_near`", "`aerosol_group`", "`aerosol_group` не опр.",
                     "`fire` (50 км)", "`edge`"], rows_s))
        if ref:
            print("\nНорильск: " + "; ".join(
                f"{r['date']} `{r['source_id']}` {TIER_ACC_RU[r['acceptance_tier']]}, z {num(float(r['z_rule']), 1)}"
                for r in sorted(ref, key=lambda r: r["date"])) + ".")
        # крупнейшие записи и перечень известных событий (отношение установлено на 3.3.0, перенос по пролёту)
        listed: dict[str, list[dict]] = defaultdict(list)
        for c in carry["records"]:
            if c["gas"] == gas and c["new_episode_id"]:
                listed[c["new_episode_id"]].append(c)
        quota_ru = {"True": "в квоте", "False": "вне", "": "не опр."}
        for key, title in (("z_rule", "z_rule"), ("d_sum_mol", "d_sum_mol (интеграл аномалии, не эмиссия)")):
            top = sorted(src, key=lambda r: (-(fnum(r, key) or 0.0), r["date"], r["source_id"]))[:10]
            rows_t = []
            for i, r in enumerate(top, 1):
                cs = listed.get(r["episode_id"], [])
                rel = "; ".join(sorted({f"{c['relation']} ({c['old_episode_id']})" for c in cs})) or "нет"
                rows_t.append([i, r["date"], f"`{r['source_id']}`", r["source_name"],
                               TIER_ACC_RU[r["acceptance_tier"]], num(float(r["z_rule"]), 1),
                               num(float(r["d_sum_mol"]), 0), quota_ru[r["in_quota"]], rel])
            n_in = sum(1 for r in top if r["episode_id"] in listed)
            print(f"\nДесять крупнейших по {title}; в перечне известных событий (через перенос) {n_in} из 10:\n")
            print(table(["№", "дата", "поле", "имя", "ярус приёмки", "z", "моль", "квота", "перечень: отношение (запись 3.3.0)"],
                        rows_t))
    # перенос перечня по отношению к событию (отношение установлено на 3.3.0)
    by = Counter((c["gas"], c["relation"], c["status_ru"], c["new_acceptance_tier"] or "-") for c in carry["records"])
    print(f"\nПеренос перечня (`carry_over_2019-2025.json`, run_id `{carry['run_id']}`): записей "
          f"{len(carry['records'])} по газу, отношению к событию, статусу и ярусу найденной записи:\n")
    print(table(["газ", "отношение (3.3.0)", "статус переноса", "ярус приёмки", "записей"],
                [[g, rel, st, TIER_ACC_RU.get(t, t), n] for (g, rel, st, t), n in sorted(by.items())]))


def ratio_ci(r: dict) -> str:
    """Отношение отрицательных к положительным с интервалом 95 % из json пакета чувствительности."""
    lo, hi = r["ci95"]
    return f"{r['negative']} / {r['positive']} ({pct(r['negative'], r['positive'])}; {num(100 * lo)}-{num(100 * hi)} %)"


def section_sensitivity(cat_dir: Path) -> None:
    """Пакет чувствительности (`sensitivity_v350.json`): по вариантам z_min и min_cells поля по положению и ярусу,
    отношение на равнине и в буфере с интервалом, устойчивость состава; варианты уровня t."""
    d = json.loads((cat_dir / "sensitivity_v350.json").read_text(encoding="utf-8"))
    prov = d["provenance"]
    if not d.get("complete") or prov["script_version"] != SENSITIVITY_VERSION:
        raise SystemExit(f"sensitivity_v350.json: complete {d.get('complete')}, версия {prov['script_version']}, "
                         f"ожидалась полная версии {SENSITIVITY_VERSION}")
    check_sources_sha(cat_dir, prov["inputs"], "sensitivity_v350.json")
    print("\n### А.12 Пакет чувствительности: равнина и буфер, ярусы, состав (`sensitivity_v350.json`)\n")
    print(f"Прогон {prov['run_date']}, `sensitivity_v350.py` версия {prov['script_version']}; файлы источников в "
          "происхождении те же (sha256 сверен). Поля: всего (каталог / кандидат); отношение: отрицательных / "
          "положительных (доля; интервал 95 % Гарвуда из json); состав: поля базы с полем варианта при взаимной доле "
          "пересечения не меньше 50 % и с любым пересечением.")
    for gas in GASES:
        G = d["gases"][gas]
        rows = []
        for v in G["grid"]:
            if v["kind"] != "fields":
                continue
            r = G["results"][v["id"]]
            P, N = r["counts"]["positive"], r["counts"]["negative"]
            comp = r["composition"]

            def pos(c: dict, where: str) -> str:
                return f"{c[where]['total']} ({c[where]['catalogue']} / {c[where]['candidate']})"

            rows.append([num(v["z_min"]) + (" (база)" if v.get("base") else ""), v["min_cells"],
                         pos(P, "inside_region"), pos(N, "inside_region"), ratio_ci(r["ratio_inside"]),
                         pos(P, "buffer"), pos(N, "buffer"), ratio_ci(r["ratio_buffer"]),
                         f"{P['external_reference']['total']} / {N['external_reference']['total']}",
                         f"{comp['base']['matched']}/{comp['base']['n']}",
                         f"{comp['any_overlap']['matched']}/{comp['any_overlap']['n']}"])
        print(f"\n**{gas}, порог выделения и минимум ячеек:**\n")
        print(table(["z_min", "ячеек от", "равнина полож.", "равнина отриц.", "равнина: отношение",
                     "буфер полож.", "буфер отриц.", "буфер: отношение", "эталон полож. / отриц.",
                     "состав: взаимная ≥ 50 %", "состав: любое пересечение"], rows))
        rows = []
        for v in G["grid"]:
            if v["kind"] == "fields":
                continue
            r = G["results"][v["id"]]
            ch = r["change_vs_base"]
            rows.append([num(v["t"]) + (" (база)" if v.get("base") else "") + (" †" if r["t_not_above_z_min"] else ""),
                         ratio_ci(r["buffer"]), r["positive_after_flags_buffer"], f"+{ch['gained']} / -{ch['lost']}"])
        print(f"\n**{gas}, уровень «уверенный» t при полях базового порога** († t не выше z_min, уверенно каждое поле "
              "буфера):\n")
        print(table(["t", "буфер: уверенных отриц. / полож. (доля; интервал)", "полож. после флагов",
                     "смена класса до флагов (стало / перестало)"], rows))


def section_provenance(cat_dir: Path, mon_dir: Path | None, cfgs: dict[str, dict], ep_dir: Path) -> None:
    """Хэши входов и подписи каталога."""
    print("\n### А.8 Происхождение входов\n")
    out = []
    for gas in GASES:
        c = cfgs[gas]
        out.append([gas, sha256(cat_dir / f"sources_{gas}_{PERIOD}.geojson")[:16] + "…", c["catalog_hash"][:16] + "…",
                    c["segmentation_hash"][:16] + "…", c["region_sha256"][:16] + "…",
                    " → ".join(h["catalog_hash"][:8] for h in c.get("catalog_hash_history") or []) + " → "
                    + c["catalog_hash"][:8]])
    print(table(["газ", "sha256 sources geojson", "catalog_hash", "segmentation_hash", "region_sha256",
                 "история catalog_hash"], out))
    files = ["compare_v350_vs_v340.json", "compare_v350_vs_v330.json", "synthetic_v2_NO2_2021-2022.json",
             "synthetic_v2_SO2_2021-2022.json", "seasonal_cycle.json", "product_break_check.json",
             "sensitivity_v350.json"]
    print("\n" + "; ".join(f"`{f}` {sha256(cat_dir / f)[:12]}…" for f in files) + ".")
    ep_files = [f"episodes_{g}_{PERIOD}.{ext}" for g in GASES for ext in ("csv", "geojson")] \
        + ["carry_over_2019-2025.json"]
    print("Эпизоды (`docs/v3/episodes_v350`): " + "; ".join(f"`{f}` {sha256(ep_dir / f)[:12]}…" for f in ep_files)
          + ".")
    if mon_dir is not None:
        print("Месячные CSV (сверены с происхождением): " + "; ".join(
            f"`monthly_{g}_{PERIOD}.csv` {MONTHLY_CSV_SHA256[g][:12]}…" for g in GASES) + ".")
    print(f"Скрипт `src/py/v3/article_numbers_v350.py` версия {VERSION}.")


def main() -> None:
    repo = Path(__file__).resolve().parents[3]
    ap = argparse.ArgumentParser(description="Простые суммы по каталогу 3.5.0 для статьи (Markdown в stdout)")
    ap.add_argument("--catalog-dir", type=Path, default=repo / "docs" / "v3" / "catalog_v350")
    ap.add_argument("--monthly-dir", type=Path, default=None,
                    help="папка с monthly_{gas}_2019-2025.csv (не в git); без неё разделы по рядам пропускаются")
    ap.add_argument("--episodes-dir", type=Path, default=repo / "docs" / "v3" / "episodes_v350")
    a = ap.parse_args()
    cat_dir: Path = a.catalog_dir
    ep_dir: Path = a.episodes_dir
    fields_by_gas: dict[str, list[dict]] = {}
    subs_by_gas: dict[str, list[dict]] = {}
    cfgs: dict[str, dict] = {}
    for gas in GASES:
        fields_by_gas[gas], subs_by_gas[gas], cfgs[gas] = load_catalog(cat_dir / f"sources_{gas}_{PERIOD}.geojson")
    rows_by_gas: dict[str, list[dict]] = {}
    if a.monthly_dir is not None:
        for gas in GASES:
            rows_by_gas[gas] = load_monthly(a.monthly_dir / f"monthly_{gas}_{PERIOD}.csv", gas)

    print(f"## Вывод `article_numbers_v350.py` (каталог 3.5.0, {PERIOD})")
    for gas in GASES:
        section_composition(gas, fields_by_gas[gas], subs_by_gas[gas], cfgs[gas])
        section_types(gas, fields_by_gas[gas])
        section_flags(gas, fields_by_gas[gas], subs_by_gas[gas])
        section_years(gas, fields_by_gas[gas])
        if gas in rows_by_gas:
            section_coverage(gas, fields_by_gas[gas], rows_by_gas[gas])
        else:
            print(f"\n### А.4 {gas}: обеспеченность рядов\n\nНе считалась: не задан `--monthly-dir`.")
    section_named(fields_by_gas, subs_by_gas, rows_by_gas)
    section_compare(cat_dir, fields_by_gas)
    section_synthetic(cat_dir)
    section_seasonal(cat_dir)
    section_product_break(cat_dir)
    section_episodes(ep_dir)
    section_sensitivity(cat_dir)
    section_provenance(cat_dir, a.monthly_dir, cfgs, ep_dir)


if __name__ == "__main__":
    main()
