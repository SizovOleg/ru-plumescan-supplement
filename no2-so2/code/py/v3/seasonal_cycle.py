"""Сезонный ход известных источников по окончательному каталогу 3.5.0 (задача 5.9 change
no2-so2-monthly-layers-v340; каркас статьи article/v3_sources/outline.ru.md, разделы 3.3, 3.4, 4.3, рис. 3).

Что считается (описательно, без интерпретации причин):

1. Выбор известных источников по газу. Кандидаты: поля каталога (level = field), сопоставленные с внешним
   каталогом в reference_comparison.json (внешний источник внутри полигона поля или ближайшее поле в радиусе
   25 км, признак match_any), и наибольшее поле внешнего эталона (position = external_reference, Норильск).
   Порядок: эталон, затем поля равнины по убыванию числа ячеек, затем поля буфера по убыванию числа ячеек;
   берутся первые N (по умолчанию 10). Равнина раньше буфера, потому что DNA v3 §4.1 говорит о крупнейших
   известных источниках района; буфер добирает места, если на равнине сопоставленных полей меньше N.
2. По каждому полю и календарному месяцу за 2019-2025: число лет с наблюдённым месяцем, число пропусков по
   типам (coverage: по обеспеченности; outside_illumination: вне окна освещённости, правило SPA), медиана,
   минимум и максимум по годам z поля (среднее по годным ячейкам поля), медиана по годам z_max (максимум по
   ячейкам поля), медиана, минимум и максимум превышения exc (мкмоль/м², среднее по полю). Пропуски не
   заполняются и в медиану не входят (DNA v3 §3.2). Годы активности берутся из каталога (years_active,
   правило catalog_build.years_active_within_year), не пересчитываются.
3. Медианный сезонный ход по типам источников по всем полям каталога (каркас, раздел 3.4): для поля медиана
   z по годам в месяце, если месяц наблюдён не меньше чем в LOW_SUPPORT_YEARS годах; для типа медиана таких
   значений по полям и число полей. Тип по атрибуции читаемого файла источников (с 2026-10-11 в отчёте
   catalog_hash каталога).
4. Шов продукта (с версии 1.1, 2026-10-11; решение архитектора 2026-09-26, п. 5, docs/DNA_v3_interview.md;
   ревью Астры 2026-10-10, P1 №10): у газа с пометкой `product_break` в каталоге источников абсолютные
   статистики превышения exc (мкмоль/м²) считаются только за сопоставимые годы пометки, сезон после шва
   отдельной серией (ключ months[].after_break json и отдельная таблица отчёта). Деление по пометке и по версии
   процессора месяца в рядах (`l2_processor`), обе пишет mark_product_versions.py; год в коде не зашит.
   Решение требует пометки для газов PRODUCT_BREAK_REQUIRED (SO₂): без неё или без версии процессора в рядах
   отказ. z и z_max считаются за весь период: ограничение решения записано для абсолютной динамики в
   мкмоль/м²; годы после шва в z перечислены (after_break.years_observed) и названы в тексте.

z есть нормированное превышение (DNA v3 §7), не число стандартных отклонений; величины NO₂ и SO₂ между собой
не сравниваются (DNA v3 §6.3).

Вход (не меняется): {catalog_dir}/monthly_{gas}_2019-2025.json (ряды с меткой каталога; проверяются
v3lib.load_series на принадлежность каталогу и полноту), sources_{gas}_2019-2025.geojson, reference_comparison.json
(сопоставление сделано по тем же файлам источников: sha256 сверяется).
Выход: {out_dir}/seasonal_cycle.md, seasonal_cycle.json (происхождение: sha256 входов и скрипта, метки рядов,
параметры), fig_seasonal_{gas}.png. Без обращения к GEE. С --previous (прежний seasonal_cycle.json, сохранённый
до перезаписи) в отчёт добавляется раздел изменений относительно того прогона.

Использование:
    python src/py/v3/seasonal_cycle.py [--catalog-dir DIR] [--out-dir DIR] [--n 10] [--previous OLD.json]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402  (импорт ee без инициализации, вычислений в GEE нет)
from compare_catalog_versions import POS_RU  # noqa: E402

LAYERS = "3.5.0"
YEARS = (2019, 2025)
PERIOD = f"{YEARS[0]}-{YEARS[1]}"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
N_SOURCES = 10
MATCH_RADIUS_KM = 25  # радиус признака match_any в reference_comparison.json (первый из radii_km)
LOW_SUPPORT_YEARS = 3  # медиана по меньшему числу наблюдённых лет помечается как слабо обеспеченная
MONTHS = tuple(range(1, 13))
GAP_COVERAGE = "coverage"
GAP_OUTSIDE = "outside_illumination"
GAP_TYPES = (GAP_COVERAGE, GAP_OUTSIDE)
GAP_RU = {GAP_COVERAGE: "по обеспеченности", GAP_OUTSIDE: "вне окна освещённости"}
SCRIPT_VERSION = "1.1"  # 1.1 (2026-10-11): шов продукта, exc за сопоставимые годы, сезон после шва отдельно
# Шов продукта (решение архитектора 2026-09-26, п. 5): «сезон 2025 помечается как другая версия продукта в записях и
# тексте, абсолютная динамика SO₂ в мкмоль/м² даётся только за 2019-2024». Газы, для которых решение требует пометки.
PRODUCT_BREAK_REQUIRED = ("SO2",)
# разбор пометки mark_product_versions.PRODUCT_BREAK, тот же образец, что episodes_map.product_break_info
PRODUCT_BREAK_RE = re.compile(r"processor (\S+) from (\d{4}-\d{2}-\d{2});.*comparable (\d{4})-(\d{4})")
PROCESSOR_COLUMN = "l2_processor"  # версия процессора L2 месяца в рядах (mark_product_versions.COLUMN)
EXC_KEYS = ("exc_med", "exc_lo", "exc_hi")
Z_KEYS = ("n_years", "n_observed", "years_observed", "gap_coverage", "gap_outside_illumination", "z_med", "z_lo",
          "z_hi", "zcell_max_med")
EM_DASH, EN_DASH = chr(0x2014), chr(0x2013)  # кодами, чтобы в тексте модуля самих знаков не было


# ---------------------------------------------------------------- выбор источников


def matched_fields(refs: list[dict]) -> dict[str, list[str]]:
    """Поле каталога -> имена внешних источников, сопоставленных с ним: внешний источник внутри полигона
    поля (inside_field) или ближайшее поле в радиусе совпадения (match_any без полигона). Порядок имён
    как в файле сопоставления."""
    out: dict[str, list[str]] = {}
    for r in refs:
        if not r.get("match_any"):
            continue
        fid = r.get("inside_field") or (r.get("nearest") or {}).get("id")
        if not fid:
            raise ValueError(f"внешний источник {r.get('ref_id')} помечен match_any без поля каталога")
        out.setdefault(fid, []).append(str(r.get("name") or r.get("ref_id")))
    return out


def candidate_sources(fields: dict[str, dict], matched: dict[str, list[str]]) -> list[dict]:
    """Кандидаты в известные источники в порядке выбора: наибольшее поле внешнего эталона, затем
    сопоставленные поля равнины, затем буфера; внутри группы по убыванию числа ячеек, при равенстве по id.

    fields: id -> свойства поля (level = field). Возвращает записи {id, group, refs}; group: reference,
    inside_region, buffer. Сопоставленное поле эталона идёт группой reference вместе с наибольшим.
    """
    missing = sorted(set(matched) - set(fields))
    if missing:
        raise ValueError(f"сопоставленные поля отсутствуют в каталоге: {missing[:5]}")
    refs_pos = [p for p in fields.values() if p.get("position") == "external_reference"]
    chosen: dict[str, str] = {}
    if refs_pos:
        top = max(refs_pos, key=lambda p: (int(p["cells"]), str(p["id"])))
        chosen[str(top["id"])] = "reference"
    for fid in matched:
        if fid in chosen:
            continue
        pos = fields[fid].get("position")
        chosen[fid] = "reference" if pos == "external_reference" else str(pos)
    order = {"reference": 0, "inside_region": 1, "buffer": 2}
    unknown = sorted({g for g in chosen.values() if g not in order})
    if unknown:
        raise ValueError(f"неизвестное положение поля: {unknown}")
    ids = sorted(chosen, key=lambda i: (order[chosen[i]], -int(fields[i]["cells"]), i))
    return [{"id": i, "group": chosen[i], "refs": list(matched.get(i, []))} for i in ids]


# ---------------------------------------------------------------- разбор и агрегация рядов


def group_series(rows: list[dict], level: str | None = "field") -> dict[str, list[dict]]:
    """Ряды по id (только записи уровня level; None = все), каждый отсортирован по (год, месяц)."""
    out: dict[str, list[dict]] = {}
    for r in rows:
        if level is not None and r.get("level") != level:
            continue
        out.setdefault(str(r["id"]), []).append(r)
    for s in out.values():
        s.sort(key=lambda r: (int(r["year"]), int(r["month"])))
    return out


def version_key(v: str) -> tuple[int, ...]:
    """Версия процессора L2 для сравнения: «02.07.01» -> (2, 7, 1), «02.07» -> (2, 7) (меньше (2, 7, 0))."""
    return tuple(int(x) for x in str(v).split("."))


def product_break(src: dict, rows: list[dict], gas: str, years: tuple[int, int] = YEARS) -> dict | None:
    """Шов продукта газа по пометке `product_break` каталога источников и версии процессора рядов.

    Без пометки: None (деления нет), а для газа из PRODUCT_BREAK_REQUIRED отказ. С пометкой: версия и дата шва,
    сопоставимые годы (comparable_years) и годы после шва (after_years) в пределах периода. Пометка сверяется с
    рядами: у каждой записи есть версия процессора (PROCESSOR_COLUMN); наблюдённый месяц сопоставимых лет
    посчитан процессором раньше шва, наблюдённый месяц после них процессором шва или позже. Иначе отказ: деление
    по году разошлось бы с версией продукта."""
    note = src.get("product_break")
    if not note:
        if gas in PRODUCT_BREAK_REQUIRED:
            raise SystemExit(f"{gas}: в каталоге источников нет пометки шва продукта `product_break` (решение архитектора "
                             "2026-09-26, п. 5): без неё абсолютные статистики exc смешали бы версии продукта; пометку "
                             "пишет mark_product_versions.py")
        return None
    m = PRODUCT_BREAK_RE.search(str(note))
    if not m:
        raise SystemExit(f"{gas}: пометка `product_break` не разбирается ({note!r}); её пишет mark_product_versions.py")
    version, date, y0, y1 = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
    if y0 > years[0] or y1 < y0:
        raise SystemExit(f"{gas}: сопоставимые годы пометки {y0}-{y1} не покрывают начало периода {years[0]}-{years[1]}")
    missing = [r for r in rows if not r.get(PROCESSOR_COLUMN)]
    if missing:
        raise SystemExit(f"{gas}: у {len(missing)} записей рядов нет версии процессора `{PROCESSOR_COLUMN}` (например "
                         f"{missing[0].get('id')} {missing[0].get('year')}-{int(missing[0].get('month', 0)):02d}); "
                         "прогоните mark_product_versions.py")
    bv = version_key(version)
    obs = [r for r in rows if r.get("observed")]
    early = [r for r in obs if int(r["year"]) <= y1 and version_key(r[PROCESSOR_COLUMN]) >= bv]
    late = [r for r in obs if int(r["year"]) > y1 and version_key(r[PROCESSOR_COLUMN]) < bv]
    if early or late:
        r = (early or late)[0]
        raise SystemExit(f"{gas}: деление по годам {y0}-{y1} расходится с версией процессора рядов: наблюдённых месяцев "
                         f"сопоставимых лет с процессором {version} и новее {len(early)}, после них с прежним {len(late)} "
                         f"(например {r.get('id')} {r['year']}-{int(r['month']):02d} {r[PROCESSOR_COLUMN]})")
    after_obs = [r for r in obs if int(r["year"]) > y1]
    return {"note": str(note), "version": version, "date": date, "comparable_years": [y0, min(y1, years[1])],
            "after_years": list(range(y1 + 1, years[1] + 1)), "processor_column": PROCESSOR_COLUMN,
            "source": "sources product_break + series l2_processor (mark_product_versions.py)",
            "decision": "architect 2026-09-26, item 5 (docs/DNA_v3_interview.md)",
            "observed_rows": len(obs), "observed_rows_after": len(after_obs),
            "processors_after": sorted({str(r[PROCESSOR_COLUMN]) for r in after_obs}, key=version_key)}


def _median(vals: list[float]) -> float | None:
    return float(statistics.median(vals)) if vals else None


def _rnd(v: float | None, nd: int = 3) -> float | None:
    return None if v is None else round(float(v), nd)


def month_summary(series: list[dict], years: tuple[int, int] = YEARS,
                  abs_years: tuple[int, int] | None = None) -> list[dict]:
    """Сводка ряда одного поля по календарным месяцам.

    Ряд обязан содержать каждый (год, месяц) периода ровно один раз; наблюдённая запись обязана иметь z,
    пропуск обязан иметь тип из GAP_TYPES (иначе ValueError: отсутствие записи не должно превращаться в
    отсутствие наблюдения). Значения считаются только по наблюдённым месяцам.

    abs_years (сопоставимые годы шва продукта, product_break): абсолютные exc_* только за эти годы (n_observed_exc
    лет), годы после них отдельной серией after_break (наблюдено, пропуски по типам, exc_*); z и z_max за весь
    период. Без abs_years сводка прежняя (exc за весь период, без новых ключей).
    """
    want = {(y, m) for y in range(years[0], years[1] + 1) for m in MONTHS}
    keys = [(int(r["year"]), int(r["month"])) for r in series]
    if len(keys) != len(set(keys)):
        raise ValueError(f"повторы (год, месяц) в ряду {series[0].get('id') if series else ''}")
    if set(keys) != want:
        raise ValueError(f"ряд {series[0].get('id') if series else ''} неполон: нет {sorted(want - set(keys))[:3]}, "
                         f"лишние {sorted(set(keys) - want)[:3]}")
    out = []
    for m in MONTHS:
        rs = [r for r in series if int(r["month"]) == m]
        obs = [r for r in rs if r.get("observed")]
        for r in obs:
            if r.get("z") is None:
                raise ValueError(f"{r.get('id')} {r['year']}-{m:02d}: месяц наблюдён, а z нет")
        gaps = [r for r in rs if not r.get("observed")]
        bad = [r for r in gaps if r.get("gap_reason") not in GAP_TYPES]
        if bad:
            raise ValueError(f"{bad[0].get('id')} {bad[0]['year']}-{m:02d}: тип пропуска {bad[0].get('gap_reason')!r}")
        zs = [float(r["z"]) for r in obs]
        zx = [float(r["z_max"]) for r in obs if r.get("z_max") is not None]
        in_abs = (lambda r: True) if abs_years is None else (lambda r: abs_years[0] <= int(r["year"]) <= abs_years[1])
        ex = [float(r["exc"]) for r in obs if r.get("exc") is not None and in_abs(r)]
        rec = {"month": m, "n_years": len(rs), "n_observed": len(obs),
               "years_observed": sorted(int(r["year"]) for r in obs),
               "gap_coverage": sum(1 for r in gaps if r["gap_reason"] == GAP_COVERAGE),
               "gap_outside_illumination": sum(1 for r in gaps if r["gap_reason"] == GAP_OUTSIDE),
               "z_med": _rnd(_median(zs)), "z_lo": _rnd(min(zs) if zs else None), "z_hi": _rnd(max(zs) if zs else None),
               "zcell_max_med": _rnd(_median(zx)),
               "exc_med": _rnd(_median(ex)), "exc_lo": _rnd(min(ex) if ex else None),
               "exc_hi": _rnd(max(ex) if ex else None)}
        if abs_years is not None:
            # сезон после шва продукта: отдельная серия, в exc_* выше не входит (решение 2026-09-26, п. 5)
            late = [r for r in rs if int(r["year"]) > abs_years[1]]
            lobs = [r for r in late if r.get("observed")]
            lex = [float(r["exc"]) for r in lobs if r.get("exc") is not None]
            rec.update({"exc_years": [abs_years[0], abs_years[1]], "n_observed_exc": len(ex),
                        "after_break": {"years": sorted({int(r["year"]) for r in late}), "n_observed": len(lobs),
                                        "years_observed": sorted(int(r["year"]) for r in lobs),
                                        "gap_coverage": sum(1 for r in late if not r.get("observed") and r["gap_reason"] == GAP_COVERAGE),
                                        "gap_outside_illumination": sum(1 for r in late if not r.get("observed")
                                                                        and r["gap_reason"] == GAP_OUTSIDE),
                                        "exc_med": _rnd(_median(lex)), "exc_lo": _rnd(min(lex) if lex else None),
                                        "exc_hi": _rnd(max(lex) if lex else None)}})
        out.append(rec)
    return out


def gap_totals(summary: list[dict]) -> dict:
    """Итог по всем месяцам периода: наблюдённых месяцев и пропусков по типам, числом и долей."""
    n = sum(s["n_years"] for s in summary)
    obs = sum(s["n_observed"] for s in summary)
    cov = sum(s["gap_coverage"] for s in summary)
    out_ = sum(s["gap_outside_illumination"] for s in summary)
    if obs + cov + out_ != n:
        raise ValueError("сумма наблюдённых месяцев и пропусков не равна числу месяцев")
    share = (lambda k: round(k / n, 3) if n else None)
    return {"months": n, "observed": obs, "gap_coverage": cov, "gap_outside_illumination": out_,
            "observed_share": share(obs), "gap_coverage_share": share(cov), "gap_outside_illumination_share": share(out_)}


def type_cycle(fields: dict[str, dict], summaries: dict[str, list[dict]],
               min_years: int = LOW_SUPPORT_YEARS) -> list[dict]:
    """Медианный сезонный ход по типам источников: по каждому полю типа медиана z в месяце (если месяц
    наблюдён не меньше min_years лет), по типу медиана этих значений и число полей. Типы по убыванию
    числа полей, затем по имени."""
    by_type: dict[str, list[str]] = {}
    for fid, p in fields.items():
        by_type.setdefault(str(p.get("source_type") or "unattributed"), []).append(fid)
    out = []
    for t, ids in sorted(by_type.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        months = []
        for i, m in enumerate(MONTHS):
            vals = [summaries[f][i]["z_med"] for f in ids
                    if summaries[f][i]["n_observed"] >= min_years and summaries[f][i]["z_med"] is not None]
            months.append({"month": m, "z_med": _rnd(_median(vals)), "n_fields": len(vals)})
        ru = next((fields[f].get("source_type_ru") for f in ids if fields[f].get("source_type_ru")), t)
        out.append({"type": t, "type_ru": ru, "n_fields": len(ids), "months": months})
    return out


# ---------------------------------------------------------------- отчёт


def fmt(v: float | None, nd: int = 1) -> str:
    """Число с nd знаками; округлённый ноль без знака минус."""
    if v is None:
        return ""
    v = round(float(v), nd)
    return f"{(0.0 if v == 0 else v):.{nd}f}"


def gap_cell(s: dict) -> str:
    """Ячейка таблицы для месяца без наблюдений: «нет» и число лет пропуска по типам (о: по обеспеченности,
    н: вне окна освещённости)."""
    parts = []
    if s["gap_coverage"]:
        parts.append(f"о{s['gap_coverage']}")
    if s["gap_outside_illumination"]:
        parts.append(f"н{s['gap_outside_illumination']}")
    return "нет" + (f" ({' '.join(parts)})" if parts else "")


def z_cell(s: dict) -> str:
    """Медиана z и число наблюдённых лет; звёздочка при числе лет меньше LOW_SUPPORT_YEARS."""
    if not s["n_observed"]:
        return gap_cell(s)
    star = "*" if s["n_observed"] < LOW_SUPPORT_YEARS else ""
    return f"{fmt(s['z_med'])} ({s['n_observed']}){star}"


def range_cell(s: dict, lo: str, hi: str, nd: int = 1) -> str:
    if not s["n_observed"]:
        return gap_cell(s)
    return f"{fmt(s[lo], nd)} / {fmt(s[hi], nd)}"


def exc_cell(s: dict) -> str:
    """Ячейка exc: медиана по годам (минимум / максимум). При делении по шву продукта (ключ n_observed_exc) ещё
    число лет сопоставимого периода; месяц, наблюдённый только после шва: «только» и годы после шва."""
    if not s["n_observed"]:
        return gap_cell(s)
    if "n_observed_exc" not in s:
        return f"{fmt(s['exc_med'])} ({fmt(s['exc_lo'])} / {fmt(s['exc_hi'])})"
    if not s["n_observed_exc"]:
        return "только " + ", ".join(str(y) for y in s["after_break"]["years_observed"])
    return f"{fmt(s['exc_med'])} ({fmt(s['exc_lo'])} / {fmt(s['exc_hi'])}; {s['n_observed_exc']})"


def after_cell(s: dict) -> str:
    """Ячейка серии после шва продукта: exc одного года; при нескольких годах медиана (минимум / максимум; лет);
    месяц без наблюдений: «нет» и пропуски по типам."""
    a = s["after_break"]
    if not a["n_observed"]:
        return gap_cell(a)
    if a["n_observed"] == 1:
        return fmt(a["exc_med"])
    return f"{fmt(a['exc_med'])} ({fmt(a['exc_lo'])} / {fmt(a['exc_hi'])}; {a['n_observed']})"


def years_text(ys: list[int]) -> str:
    """Годы словом: 2025 или 2025-2026."""
    return "" if not ys else (str(ys[0]) if len(ys) == 1 else f"{ys[0]}-{ys[-1]}")


def nodash(s: str) -> str:
    """Длинное и короткое тире в именах объектов каталога заменяются дефисом (правило оформления отчётов)."""
    return s.replace(EM_DASH, "-").replace(EN_DASH, "-")


def short_refs(names: list[str], limit: int = 3) -> str:
    uniq = list(dict.fromkeys(names))
    head = "; ".join(nodash(n).replace("|", "/") for n in uniq[:limit])
    return head + (f" и ещё {len(uniq) - limit}" if len(uniq) > limit else "")


def source_label(p: dict) -> str:
    return nodash(str(p.get("object_name") or p.get("id"))).replace("|", "/")


def month_header(first: list[str]) -> list[str]:
    cols = first + [str(m) for m in MONTHS]
    return ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]


def gas_lines(res: dict) -> list[str]:
    """Раздел отчёта по одному газу."""
    gas, fields, summ = res["gas"], res["fields"], res["summaries"]
    sel = res["selected"]
    pb = res.get("product_break")
    cat_hash = res["provenance"]["sources"].get("catalog_hash")
    lines = [f"## {GAS_RU[gas]}", "",
             f"Каталог `{res['provenance']['sources']['file']}`"
             + (f" (catalog_hash `{cat_hash[:12]}`, атрибуция и типы по этому файлу)" if cat_hash else "")
             + f": полей {len(fields)}; ряды "
             f"`{res['provenance']['series']['file']}` (метка: слои {res['provenance']['series']['stamp']['layers_version']}, "
             f"catalog_hash `{res['provenance']['series']['stamp']['catalog_hash'][:12]}`, правило рядов "
             f"`{res['provenance']['series']['stamp']['series_rule']}`). Кандидатов в известные источники "
             f"{len(res['candidates'])} (сопоставленных с внешним каталогом {res['n_matched']}, эталон 1), выбрано {len(sel)}.", ""]
    if pb:
        y0, y1 = pb["comparable_years"]
        after = years_text(pb["after_years"])
        lines += [f"**Шов продукта {GAS_RU[gas]}:** с {pb['date']} {GAS_RU[gas]} считается процессором L2 {pb['version']} "
                  f"(пометка `product_break` каталога источников и версия процессора месяца `{pb['processor_column']}` в рядах, "
                  f"`mark_product_versions.py`; решение архитектора 2026-09-26, п. 5). Сезон {after} посчитан другой версией "
                  f"продукта (процессоры {', '.join(pb['processors_after'])}; наблюдённых записей рядов после шва "
                  f"{pb['observed_rows_after']} из {pb['observed_rows']}). Абсолютное превышение exc (мкмоль/м²) ниже дано за "
                  f"{y0}-{y1}, сезон {after} отдельной таблицей и с ней не сравнивается. z и z_max даны за весь период "
                  f"{YEARS[0]}-{YEARS[1]}: ограничение решения записано для абсолютной динамики в мкмоль/м²; наблюдённые месяцы "
                  f"сезона {after} в z входят и в json перечислены (`after_break.years_observed`).", ""]
    lines += ["### Выбранные источники", "",
              "| № | id | объект | положение | тип | ячеек | ярус | уверенность | внешние источники | годы активности | "
              "наблюдено / о / н из 84 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, c in enumerate(sel, 1):
        p = fields[c["id"]]
        g = res["gap_totals"][c["id"]]
        yrs = p.get("years_active") or []
        refs = short_refs(c["refs"]) if c["refs"] else ("внешний эталон" if c["group"] == "reference" else "")
        lines.append(f"| {k} | {c['id']} | {source_label(p)} | {POS_RU.get(p.get('position'), p.get('position'))} | "
                     f"{p.get('source_type_ru') or p.get('source_type')} | {p['cells']} | {p.get('tier')} | {p.get('confidence')} | "
                     f"{refs} | {len(yrs)}: {', '.join(str(y) for y in yrs)} | "
                     f"{g['observed']} / {g['gap_coverage']} / {g['gap_outside_illumination']} |")
    lines += ["", "Медиана z поля по годам и число наблюдённых лет (в скобках); месяц без наблюдений: «нет» и число "
              "лет пропуска по типам (о: по обеспеченности, н: вне окна освещённости); * медиана меньше чем по "
              f"{LOW_SUPPORT_YEARS} годам.", ""]
    lines += month_header(["источник"])
    for c in sel:
        lines.append(f"| {source_label(fields[c['id']])} | " + " | ".join(z_cell(s) for s in summ[c["id"]]) + " |")
    lines += ["", "Размах z поля по годам (минимум / максимум):", ""]
    lines += month_header(["источник"])
    for c in sel:
        lines.append(f"| {source_label(fields[c['id']])} | " +
                     " | ".join(range_cell(s, "z_lo", "z_hi") for s in summ[c["id"]]) + " |")
    lines += ["", "Медиана по годам максимума z по ячейкам поля (z_max; по нему считаются годы активности):", ""]
    lines += month_header(["источник"])
    for c in sel:
        lines.append(f"| {source_label(fields[c['id']])} | " +
                     " | ".join(fmt(s["zcell_max_med"]) if s["n_observed"] else gap_cell(s) for s in summ[c["id"]]) + " |")
    if pb:
        y0, y1 = pb["comparable_years"]
        after = years_text(pb["after_years"])
        lines += ["", f"Превышение exc, мкмоль/м², среднее по полю, за {y0}-{y1} (до шва продукта): медиана по годам "
                      f"(минимум / максимум; число наблюдённых лет {y0}-{y1}); месяц, наблюдённый только в сезоне {after}: "
                      f"«только {after}»:", ""]
    else:
        lines += ["", "Превышение exc, мкмоль/м², среднее по полю: медиана по годам (минимум / максимум):", ""]
    lines += month_header(["источник"])
    for c in sel:
        lines.append(f"| {source_label(fields[c['id']])} | " + " | ".join(exc_cell(s) for s in summ[c["id"]]) + " |")
    if pb:
        lines += ["", f"### Сезон {after}: другая версия продукта (процессор L2 {pb['version']} с {pb['date']})", "",
                  f"Превышение exc, мкмоль/м², среднее по полю, по месяцам сезона {after} (при одном годе значение месяца); "
                  f"с таблицей {y0}-{y1} не сравнивается (решение архитектора 2026-09-26, п. 5). Месяц без наблюдений: «нет» "
                  "и пропуски по типам.", ""]
        lines += month_header(["источник"])
        for c in sel:
            lines.append(f"| {source_label(fields[c['id']])} | " + " | ".join(after_cell(s) for s in summ[c["id"]]) + " |")
    # не выбранные по id (с 1.1): при --include срез candidates[len(sel):] терял кандидатов перед добавленными
    # полями и повторял сами добавленные поля среди остальных
    sel_ids = {c["id"] for c in sel}
    rest = [c for c in res["candidates"] if c["id"] not in sel_ids]
    if rest:
        lines += ["", f"Остальные кандидаты ({len(rest)}): медиана z (число наблюдённых лет), обозначения те же.", ""]
        lines += month_header(["id", "объект", "положение", "ячеек"])
        for c in rest:
            p = fields[c["id"]]
            lines.append(f"| {c['id']} | {source_label(p)} | {POS_RU.get(p.get('position'), p.get('position'))} | {p['cells']} | " +
                         " | ".join(z_cell(s) for s in summ[c["id"]]) + " |")
    lines += ["", f"### Медианный сезонный ход по типам (все поля каталога, {len(fields)})", "",
              f"Медиана по полям типа от медианы z поля в месяце; поле входит, если месяц наблюдён не меньше чем в "
              f"{LOW_SUPPORT_YEARS} годах; в скобках число таких полей.", ""]
    lines += month_header(["тип", "полей"])
    for t in res["type_cycle"]:
        cells = [(f"{fmt(m['z_med'])} ({m['n_fields']})" if m["n_fields"] else "нет (0)") for m in t["months"]]
        lines.append(f"| {t['type_ru']} | {t['n_fields']} | " + " | ".join(cells) + " |")
    lines += ["", f"Рисунок: `fig_seasonal_{gas}.png`.", ""]
    return lines


def seam_method_line(results: list[dict]) -> str:
    """Пункт метода о шве продукта: у каких газов деление и откуда, у каких нет."""
    with_pb = [r for r in results if r.get("product_break")]
    without = [GAS_RU[r["gas"]] for r in results if not r.get("product_break")]
    parts = []
    for r in with_pb:
        pb = r["product_break"]
        y0, y1 = pb["comparable_years"]
        parts.append(f"У {GAS_RU[r['gas']]} с {pb['date']} процессор L2 {pb['version']}: абсолютные статистики exc за "
                     f"{y0}-{y1}, сезон {years_text(pb['after_years'])} отдельной таблицей и отдельными ключами json "
                     "(`months[].after_break`), с прежними не сравнивается")
    return ("5. Шов продукта (решение архитектора 2026-09-26, п. 5, `docs/DNA_v3_interview.md`; ревью Астры 2026-10-10, P1 "
            "№10): деление по пометке `product_break` каталога источников и версии процессора месяца `l2_processor` в рядах "
            "(обе пишет `mark_product_versions.py`), год в коде не зашит; наблюдённый месяц сопоставимых лет с процессором "
            "шва или месяц после них с прежним процессором остановил бы расчёт. "
            + ("; ".join(parts) + ". " if parts else "")
            + "z и z_max за весь период: ограничение решения записано для абсолютной динамики в мкмоль/м², сезон после "
            "шва в z помечен в тексте и в json (`after_break.years_observed`)."
            + (f" У {', '.join(without)} пометки шва нет, деления нет." if without else ""))


def changes_vs_previous(prev: dict, results: list[dict]) -> dict:
    """Что изменилось относительно прежнего seasonal_cycle.json по газам: выбор источников, состав типов и
    медианный ход по типам, свойства выбранных полей (тип, уверенность, флаги, имя), статистики z (число лет,
    пропуски, z, z_max) и exc по месяцам у кандидатов, общих с прежним прогоном."""
    out = {"run_date": (prev.get("provenance") or {}).get("run_date"),
           "script_sha256": (prev.get("provenance") or {}).get("script_sha256"), "gases": {}}
    for res in results:
        gas = res["gas"]
        old = (prev.get("gases") or {}).get(gas)
        if old is None:
            out["gases"][gas] = None
            continue
        old_c = {c["id"]: c for c in old["candidates"]}
        new_sel = [c["id"] for c in res["selected"]]
        # прежний выбор восстанавливается по параметрам прогона (первые n кандидатов и --include), как в
        # select_with_includes: признак selected в json до версии 1.1 отмечал первые n кандидатов без добавленных
        par = (prev.get("provenance") or {}).get("parameters") or {}
        head = [c["id"] for c in old["candidates"]][:int(par.get("n_sources", N_SOURCES))]
        old_sel = head + [i for i in par.get("include", []) if i.startswith(gas) and i not in head]
        # таблица «Остальные кандидаты» прежнего отчёта: срез candidates[len(selected):] (до версии 1.1)
        old_rest = [c["id"] for c in old["candidates"]][len(old_sel):]
        new_rest = [c["id"] for c in res["candidates"] if c["id"] not in set(new_sel)]
        types_old = {t["type"]: t["n_fields"] for t in old["type_cycle"]}
        types_new = {t["type"]: t["n_fields"] for t in res["type_cycle"]}
        months_old = {t["type"]: t["months"] for t in old["type_cycle"]}
        type_cells = sum(1 for t in res["type_cycle"] for i, m in enumerate(t["months"])
                         if months_old.get(t["type"]) is None or months_old[t["type"]][i] != m)
        props = []
        for fid in new_sel:
            if fid not in old_c:
                continue
            p_old, p_new = old_c[fid]["field"], res["fields"][fid]
            diff = [k for k in ("source_type", "confidence", "artefact_flags", "object_name")
                    if (nodash(v) if isinstance(v := p_new.get(k), str) else v) != p_old.get(k)]
            if diff:
                props.append({"id": fid, "keys": diff, "old": {k: p_old.get(k) for k in diff},
                              "new": {k: p_new.get(k) for k in diff}})
        z_cells = exc_cells = n_cells = 0
        for c in res["candidates"]:
            if c["id"] not in old_c:
                continue
            for s_new, s_old in zip(res["summaries"][c["id"]], old_c[c["id"]]["months"]):
                n_cells += 1
                z_cells += any(s_new.get(k) != s_old.get(k) for k in Z_KEYS)
                exc_cells += any(s_new.get(k) != s_old.get(k) for k in EXC_KEYS)
        out["gases"][gas] = {
            "selected_same": new_sel == old_sel, "selected_old": old_sel, "selected_new": new_sel,
            "rest_added": [i for i in new_rest if i not in old_rest], "rest_removed": [i for i in old_rest if i not in new_rest],
            "candidates_old": len(old_c), "candidates_new": len(res["candidates"]),
            "types_old": types_old, "types_new": types_new,
            "type_months_changed": type_cells, "type_months_total": sum(len(t["months"]) for t in res["type_cycle"]),
            "selected_props_changed": props, "candidate_months": n_cells, "z_months_changed": z_cells,
            "exc_months_changed": exc_cells}
    return out


def changes_lines(ch: dict, results: list[dict]) -> list[str]:
    """Раздел отчёта об изменениях относительно прежнего прогона (числа из changes_vs_previous)."""
    lines = [f"## Изменения относительно прогона {ch.get('run_date')} (скрипт sha256 `{str(ch.get('script_sha256'))[:12]}`)", ""]
    for res in results:
        gas = res["gas"]
        g = ch["gases"].get(gas)
        if g is None:
            lines.append(f"- {GAS_RU[gas]}: в прежнем прогоне газа нет.")
            continue
        pb = res.get("product_break")
        why_exc = (f"шов продукта: абсолютные статистики exc теперь за {pb['comparable_years'][0]}-{pb['comparable_years'][1]}, "
                   f"сезон {years_text(pb['after_years'])} отдельно" if pb else "деления по шву нет")
        lines.append(f"- {GAS_RU[gas]}: выбор источников {'прежний' if g['selected_same'] else 'изменился'} "
                     f"({len(g['selected_new'])}; кандидатов {g['candidates_old']} -> {g['candidates_new']}). Месяцы кандидатов "
                     f"с изменившимися z, z_max, числом лет или пропусками: {g['z_months_changed']} из {g['candidate_months']}; "
                     f"с изменившимися exc: {g['exc_months_changed']} из {g['candidate_months']} ({why_exc}).")
        changed_types = sorted(set(g["types_old"]) | set(g["types_new"]),
                               key=lambda t: (-g["types_new"].get(t, 0), t))
        moved = [f"{t} {g['types_old'].get(t, 0)} -> {g['types_new'].get(t, 0)}" for t in changed_types
                 if g["types_old"].get(t, 0) != g["types_new"].get(t, 0)]
        lines.append("  Состав типов (полей): " + ("; ".join(moved) if moved else "прежний")
                     + f"; ячеек медианного хода по типам изменилось {g['type_months_changed']} из {g['type_months_total']}"
                     + (" (атрибуция каталога обновлялась после прежнего прогона)." if moved else "."))
        if g["rest_added"] or g["rest_removed"]:
            lines.append("  Таблица «Остальные кандидаты» теперь без выбранных полей (исправлен отбор при --include): "
                         f"добавлены {', '.join(g['rest_added']) or 'нет'}, убраны {', '.join(g['rest_removed']) or 'нет'}.")
        if g["selected_props_changed"]:
            lines.append("  Свойства выбранных полей по каталогу: " + "; ".join(
                f"{p['id']} " + ", ".join(f"{k} {p['old'][k]} -> {p['new'][k]}" for k in p["keys"])
                for p in g["selected_props_changed"]) + ".")
    lines.append("")
    return lines


def report_lines(results: list[dict], prov: dict, changes: dict | None = None) -> list[str]:
    lines = ["# Сезонный ход известных источников (каталог 3.5.0, 2019-2025)", "",
             f"Дата прогона: {prov['run_date']}. Скрипт `src/py/v3/seasonal_cycle.py` (версия {SCRIPT_VERSION}, sha256 "
             f"`{prov['script_sha256'][:12]}`), тесты `tests/sanity/test_seasonal_cycle.py`; происхождение и все числа в "
             "`seasonal_cycle.json`. Задача 5.9 change `no2-so2-monthly-layers-v340`; каркас статьи, разделы 3.3, 3.4, 4.3 и рис. 3.", "",
             "## Метод", "",
             "1. Кандидаты в известные источники: поля каталога (level = field), сопоставленные с внешним каталогом "
             "(`reference_comparison.json`: внешний источник внутри полигона поля или ближайшее поле не дальше "
             f"{MATCH_RADIUS_KM} км, признак match_any; NO₂ Beirle et al., 2023, SO₂ Fioletov et al., 2023), и наибольшее поле "
             "внешнего эталона (Норильск). Порядок выбора: эталон, поля равнины по убыванию числа ячеек, поля буфера по "
             f"убыванию числа ячеек; берутся первые {prov['parameters']['n_sources']}. Внешние каталоги здесь справочные "
             "(vs reference, не vs ground truth); поле с несколькими объектами названо по атрибуции каталога и не приписано одному объекту.",
             "2. По каждому полю и календарному месяцу за 2019-2025 гг. (7 лет): число лет с наблюдённым месяцем; "
             "число лет пропуска по типам (по обеспеченности; вне окна освещённости, правило SPA, DNA v3 §2.3 в редакции 3.2); "
             "медиана, минимум и максимум по годам z поля (среднее по годным ячейкам поля); медиана по годам z_max "
             "(максимум по ячейкам поля); медиана, минимум и максимум превышения exc (мкмоль/м², среднее по полю; у газа "
             "со швом продукта только за сопоставимые годы, п. 5). "
             "Пропуски не заполняются и в статистики не входят (DNA v3 §3.2).",
             "3. Годы активности взяты из каталога (`years_active`: окна из трёх подряд наблюдённых месяцев внутри "
             "календарного года по z_max не ниже z_min), не пересчитывались.",
             "4. Медианный сезонный ход по типам: по всем полям каталога, тип по атрибуции читаемого файла источников "
             "(catalog_hash в разделе газа).",
             seam_method_line(results), "",
             "z есть нормированное превышение (v − M) / (1,4826 · S) по чистому кольцу (DNA v3 §7 в редакции 3.2), не число "
             "стандартных отклонений и не p-значение. Значения NO₂ и SO₂ между собой не сравниваются (DNA v3 §6.3). Сезонные "
             "сравнения корректны только при сопоставимой обеспеченности: число наблюдённых лет приводится в каждой ячейке. "
             "Причины сезонного хода здесь не обсуждаются.", ""]
    if changes:
        lines += changes_lines(changes, results)
    for res in results:
        lines += gas_lines(res)
    lines += ["## Происхождение", "", "| файл | sha256 |", "|---|---|"]
    for name, sha in prov["inputs"].items():
        lines.append(f"| {name} | `{sha}` |")
    lines.append("")
    return lines


# ---------------------------------------------------------------- рисунок

COLOR_SERIES = "#2a78d6"   # категориальный слот 1 эталонной палитры (skill dataviz)
COLOR_COVERAGE = "#c3c2b7"  # пропуск по обеспеченности: светлый нейтральный
COLOR_OUTSIDE = "#52514e"   # пропуск вне окна освещённости: тёмный нейтральный и штриховка
COLOR_TEXT = "#0b0b0b"
COLOR_MUTED = "#52514e"


def plot_gas(res: dict, path: Path) -> None:
    """Один рисунок на газ: панель на источник (медиана z по годам, размах минимум-максимум) и полоса под
    панелью с числом лет по типам месяца (наблюдён, пропуск по обеспеченности, вне окна освещённости)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    sel, fields, summ = res["selected"], res["fields"], res["summaries"]
    ncol = 5
    nrow = (len(sel) + ncol - 1) // ncol
    fig = plt.figure(figsize=(3.3 * ncol, 3.6 * nrow + 0.9), dpi=110)
    outer = fig.add_gridspec(nrow, ncol, hspace=0.42, wspace=0.28)
    xs = list(MONTHS)
    n_years = YEARS[1] - YEARS[0] + 1
    for k, c in enumerate(sel):
        r, col = divmod(k, ncol)
        inner = outer[r, col].subgridspec(2, 1, height_ratios=[4, 1], hspace=0.1)
        ax = fig.add_subplot(inner[0])
        sx = fig.add_subplot(inner[1], sharex=ax)
        s = summ[c["id"]]
        med = [v["z_med"] if v["n_observed"] else float("nan") for v in s]
        for v in s:
            if v["n_observed"]:
                ax.vlines(v["month"], v["z_lo"], v["z_hi"], color=COLOR_SERIES, alpha=0.35, linewidth=5, zorder=1)
        ax.plot(xs, med, color=COLOR_SERIES, linewidth=2, zorder=2)
        strong = [(v["month"], v["z_med"]) for v in s if v["n_observed"] >= LOW_SUPPORT_YEARS]
        weak = [(v["month"], v["z_med"]) for v in s if 0 < v["n_observed"] < LOW_SUPPORT_YEARS]
        if strong:
            ax.plot(*zip(*strong), "o", color=COLOR_SERIES, markersize=5, zorder=3)
        if weak:
            ax.plot(*zip(*weak), "o", markerfacecolor="white", markeredgecolor=COLOR_SERIES, markersize=5, zorder=3)
        ax.axhline(0, color=COLOR_MUTED, linewidth=0.6, zorder=0)
        ax.grid(axis="y", color="#e4e3df", linewidth=0.6)
        ax.tick_params(labelbottom=False, labelsize=8, colors=COLOR_MUTED)
        p = fields[c["id"]]
        name = source_label(p)
        if len(name) > 28:
            name = name[:27] + "…"
        ax.set_title(f"{name}\n{c['id']}, {POS_RU.get(p.get('position'))}, {p['cells']} яч.", fontsize=8.5,
                     color=COLOR_TEXT, loc="left")
        if col == 0:
            ax.set_ylabel("z поля", fontsize=8.5, color=COLOR_TEXT)
        obs = [v["n_observed"] for v in s]
        cov = [v["gap_coverage"] for v in s]
        out_ = [v["gap_outside_illumination"] for v in s]
        sx.bar(xs, obs, color=COLOR_SERIES, width=0.8, edgecolor="white", linewidth=0.5)
        sx.bar(xs, cov, bottom=obs, color=COLOR_COVERAGE, width=0.8, edgecolor="white", linewidth=0.5)
        sx.bar(xs, out_, bottom=[a + b for a, b in zip(obs, cov)], color=COLOR_OUTSIDE, width=0.8,
               edgecolor="white", linewidth=0.5, hatch="///")
        sx.set_ylim(0, n_years)
        sx.set_yticks([0, n_years])
        sx.set_xticks(xs)
        sx.tick_params(labelsize=7.5, colors=COLOR_MUTED)
        if col == 0:
            sx.set_ylabel("лет", fontsize=8, color=COLOR_TEXT)
        if r == nrow - 1 or k + ncol >= len(sel):
            sx.set_xlabel("месяц", fontsize=8, color=COLOR_TEXT)
        for a in (ax, sx):
            for sp in ("top", "right"):
                a.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                a.spines[sp].set_color("#b5b4ad")
    handles = [Line2D([], [], color=COLOR_SERIES, marker="o", linewidth=2, markersize=5,
                      label="медиана z по годам"),
               Line2D([], [], color=COLOR_SERIES, marker="o", markerfacecolor="white", linewidth=0, markersize=5,
                      label=f"медиана меньше чем по {LOW_SUPPORT_YEARS} годам"),
               Line2D([], [], color=COLOR_SERIES, alpha=0.35, linewidth=5, label="размах по годам (минимум, максимум)"),
               Patch(facecolor=COLOR_SERIES, label="месяц наблюдён"),
               Patch(facecolor=COLOR_COVERAGE, label="пропуск по обеспеченности"),
               Patch(facecolor=COLOR_OUTSIDE, hatch="///", edgecolor="white", label="пропуск вне окна освещённости")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    pb = res.get("product_break")
    seam = (f"; сезон {years_text(pb['after_years'])}: другая версия продукта (L2 {pb['version']} с {pb['date']})"
            if pb else "")
    fig.suptitle(f"{GAS_RU[res['gas']]}: сезонный ход известных источников, каталог 3.5.0, {YEARS[0]}-{YEARS[1]} гг.{seam}",
                 fontsize=11, color=COLOR_TEXT, x=0.01, ha="left", y=0.995)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.9, bottom=0.13)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- запуск


def sha256_text(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_with_includes(cands: list[dict], fields: dict, n: int, include: tuple[str, ...] = ()) -> list[dict]:
    """Первые n кандидатов плюс поля из include (решение архитектора 2026-10-07, п. 9: к десяти источникам
    добавляются Кузбасс и Рефтинская ГРЭС). Поле из include, не попавшее в кандидаты (не сопоставлено с
    внешними каталогами), добавляется с group по положению и пустым refs; неизвестный id даёт ошибку."""
    selected = list(cands[:n])
    have = {c["id"] for c in selected}
    by_id = {c["id"]: c for c in cands}
    for fid in include:
        if fid in have:
            continue
        if fid in by_id:
            selected.append(by_id[fid])
        elif fid in fields:
            pos = fields[fid].get("position")
            selected.append({"id": fid, "group": "reference" if pos == "external_reference" else str(pos), "refs": []})
        else:
            raise SystemExit(f"--include: поля {fid} нет в каталоге")
        have.add(fid)
    return selected


def run_gas(gas: str, cat: Path, refdoc: dict, n: int, include: tuple[str, ...] = ()) -> tuple[dict, dict]:
    """Расчёт по одному газу со сверками входов. Возвращает результат и sha256 прочитанных файлов."""
    src_path = cat / f"sources_{gas}_{PERIOD}.geojson"
    ser_path = cat / f"monthly_{gas}_{PERIOD}.json"
    src = json.loads(src_path.read_text(encoding="utf-8"))
    stamp = v3lib.series_stamp(src)
    rows = v3lib.load_series(ser_path, stamp, must_exist=True,
                             expect_ids={f["properties"]["id"] for f in src["features"]},
                             expect_months=v3lib.period_months(YEARS),
                             accept_catalog_hashes=v3lib.accepted_catalog_hashes(src.get("config") or {}))
    shas = {src_path.name: sha256_text(src_path), ser_path.name: sha256_text(ser_path)}
    g = refdoc["gases"][gas]
    if g.get("status") != "ok":
        raise SystemExit(f"{gas}: сопоставление с внешним каталогом в статусе {g.get('status')}")
    if g["ours"].get("file_sha256") != shas[src_path.name]:
        raise SystemExit(f"{gas}: reference_comparison.json сделан по другому {src_path.name} "
                         f"({str(g['ours'].get('file_sha256'))[:12]} против {shas[src_path.name][:12]})")
    radius = (refdoc.get("radii_km") or [MATCH_RADIUS_KM])[0]
    if float(radius) != float(MATCH_RADIUS_KM):
        raise SystemExit(f"радиус match_any в сопоставлении {radius} км, ожидается {MATCH_RADIUS_KM}")
    fields = {f["properties"]["id"]: f["properties"] for f in src["features"] if f["properties"].get("level") == "field"}
    matched = matched_fields(g["refs"])
    cands = candidate_sources(fields, matched)
    series = group_series(rows, "field")
    if set(series) != set(fields):
        raise SystemExit(f"{gas}: набор рядов не совпал с полями каталога")
    # шов продукта: пометка каталога и версии процессора рядов (решение 2026-09-26, п. 5; Астра 2026-10-10, P1 №10)
    pb = product_break(src, rows, gas)
    abs_years = tuple(pb["comparable_years"]) if pb else None
    summaries = {fid: month_summary(series[fid], abs_years=abs_years) for fid in sorted(fields)}
    res = {"gas": gas, "fields": fields, "candidates": cands, "selected": select_with_includes(cands, fields, n, include),
           "n_matched": len(matched), "product_break": pb,
           "summaries": summaries, "gap_totals": {fid: gap_totals(s) for fid, s in summaries.items()},
           "type_cycle": type_cycle(fields, summaries),
           "provenance": {"sources": {"file": src_path.name, "sha256": shas[src_path.name],
                                      "catalog_hash": (src.get("config") or {}).get("catalog_hash")},
                          "series": {"file": ser_path.name, "sha256": shas[ser_path.name], "stamp": stamp}}}
    sel = ", ".join(f"{c['id']} {source_label(fields[c['id']])}" for c in res["selected"])
    print(f"{gas}: полей {len(fields)}, сопоставленных {len(matched)}, кандидатов {len(cands)}; выбрано: {sel}", flush=True)
    print(f"{gas}: шов продукта " + (f"{pb['version']} с {pb['date']}, exc за {pb['comparable_years'][0]}-{pb['comparable_years'][1]}, "
                                     f"после шва {years_text(pb['after_years'])} отдельно" if pb else "не помечен, деления нет"), flush=True)
    return res, shas


def json_result(res: dict) -> dict:
    """Результат по газу для json: свойства выбранных полей в сокращённом виде, сводки всех кандидатов."""
    keep = ("id", "object_name", "position", "source_type", "source_type_ru", "cells", "tier", "confidence",
            "lon", "lat", "years_active", "n_years_active", "n_months_observed", "z_period_median", "z_max_period_median",
            "exc_period_median", "artefact_flags")
    fields = res["fields"]
    # выбранные по id: при --include первые len(selected) кандидатов не совпадают с выбором (до версии 1.1 так и
    # отмечалось, и добавленные Кузбасс и Рефтинская ГРЭС шли невыбранными)
    sel_ids = {c["id"] for c in res["selected"]}
    return {"gas": res["gas"], "provenance": res["provenance"], "product_break": res.get("product_break"),
            "n_fields": len(fields), "n_matched": res["n_matched"],
            "candidates": [{**c, "selected": c["id"] in sel_ids, "rank": k + 1,
                            "field": {kk: (nodash(v) if isinstance(v := fields[c["id"]].get(kk), str) else v) for kk in keep},
                            "gap_totals": res["gap_totals"][c["id"]], "months": res["summaries"][c["id"]]}
                           for k, c in enumerate(res["candidates"])],
            "type_cycle": res["type_cycle"]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalog-dir", default=None, help="папка входов каталога 3.5.0 (по умолчанию v3lib.catalog_dir)")
    ap.add_argument("--out-dir", default=None, help="папка отчёта и рисунков (по умолчанию папка каталога 3.5.0 репозитория)")
    ap.add_argument("--n", type=int, default=N_SOURCES, help="число источников на газ в рисунке и главных таблицах")
    ap.add_argument("--include", default="NO2-F001,NO2-F003",
                    help="id полей, добавляемых сверх --n (решение архитектора 2026-10-07, п. 9: Кузбасс NO2-F001 и "
                         "Рефтинская ГРЭС NO2-F003); пусто = без добавлений")
    ap.add_argument("--previous", default=None,
                    help="прежний seasonal_cycle.json (копия до перезаписи): в отчёт и json добавляются изменения")
    args = ap.parse_args()
    prev = json.loads(Path(args.previous).read_text(encoding="utf-8")) if args.previous else None
    include_all = tuple(x.strip() for x in args.include.split(",") if x.strip())
    if v3lib.ALGORITHM_VERSION != LAYERS:
        raise SystemExit(f"читаются слои {v3lib.ALGORITHM_VERSION}, скрипт написан для каталога {LAYERS}")
    t0 = time.time()
    cat = Path(args.catalog_dir) if args.catalog_dir else v3lib.catalog_dir(LAYERS)
    out = Path(args.out_dir) if args.out_dir else v3lib.catalog_dir(LAYERS)
    ref_path = cat / "reference_comparison.json"
    refdoc = json.loads(ref_path.read_text(encoding="utf-8"))
    inputs = {ref_path.name: sha256_text(ref_path)}
    results = []
    for gas in GASES:
        res, shas = run_gas(gas, cat, refdoc, args.n, tuple(i for i in include_all if i.startswith(gas)))
        inputs.update(shas)
        results.append(res)
        fig = out / f"fig_seasonal_{gas}.png"
        plot_gas(res, fig)
        print(f"  рисунок -> {fig.name} ({fig.stat().st_size // 1024} КБ)", flush=True)
    prov = {"run_date": time.strftime("%Y-%m-%d"), "script": "src/py/v3/seasonal_cycle.py", "script_version": SCRIPT_VERSION,
            "script_sha256": sha256_text(Path(__file__)), "layers_version": LAYERS, "period": PERIOD,
            "baseline": "vs reference, не vs ground truth (CLAUDE.md §3.1)", "inputs": inputs,
            "parameters": {"n_sources": args.n, "include": list(include_all), "match_radius_km": MATCH_RADIUS_KM,
                           "low_support_years": LOW_SUPPORT_YEARS,
                           "selection": "external_reference largest field, then matched (match_any) inside_region by cells desc, "
                                        "then matched buffer by cells desc",
                           "z": "field mean of cell z over valid cells (series column z)",
                           "zcell_max": "field max of cell z (series column z_max)",
                           "exc": "field mean exceedance, umol/m2 (series column exc); for a gas with product_break only "
                                  "comparable years (months[].exc_years), the season after the break in months[].after_break",
                           "product_break": "sources member product_break + series column l2_processor (mark_product_versions.py); "
                                            f"required for {list(PRODUCT_BREAK_REQUIRED)}; z and z_max over the whole period",
                           "gap_types": list(GAP_TYPES), "type_cycle": f"median over fields of per-field monthly median z, "
                                                                        f"field included if observed in >= {LOW_SUPPORT_YEARS} years"}}
    changes = changes_vs_previous(prev, results) if prev is not None else None
    md = out / "seasonal_cycle.md"
    md.write_text("\n".join(report_lines(results, prov, changes)) + "\n", encoding="utf-8")
    doc = {"provenance": prov, "gases": {r["gas"]: json_result(r) for r in results}}
    if changes is not None:
        doc["changes_vs_previous"] = changes
    (out / "seasonal_cycle.json").write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"записано -> {md} и seasonal_cycle.json; {time.time() - t0:.0f} с", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
