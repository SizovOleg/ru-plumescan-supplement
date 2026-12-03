"""Контроль укорочения ряда SO₂: каталоги по критерию ячейки за 2019-2024 и 2020-2025 против 3.5.0 (2019-2025).

Задача 2.13 change no2-so2-article-v3 (решение архитектора 2026-12-01, п. 12). Каталог 2019-2024 (задача 2.11)
теряет поля 3.5.0 и по шву продукта 2024-11-16, и по простому укорочению ряда с семи лет до шести (при выбросе любого
года wmax падает в ячейках, где этот год входил в два наибольших годовых максимума). Второй шестилетний вариант
выбрасывает 2019 г.; сравнение двух вариантов показывает, насколько потери при выбросе 2025 г. отличаются от потерь при
выбросе 2019 г. Причины не трактуются, только числа; контрольный год один (2019), это не распределение по годам.

Вход: отчёты `sensitivity_so2_2019_2024.py` (версия 1.1) docs/v3/catalog_v350/sensitivity_so2_2019-2024.json и
sensitivity_so2_2020-2025.json. Сверки (отказ при расхождении): оба отчёта той же версии скрипта, что лежит в
репозитории (sha256 файла), один каталог 3.5.0 и одни файлы 2019-2025 на входе, одни пороги. Без GEE.
Выход: docs/v3/catalog_v350/shortening_control_so2.json и .md.

Использование:
    python src/py/v3/shortening_control_so2.py --dry
    python src/py/v3/shortening_control_so2.py [--out-dir DIR]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402

LAYERS = "3.5.0"
SCRIPT_VERSION = "1.0"
OUT_NAME = "shortening_control_so2"
PERIODS = ("2019-2024", "2020-2025")
SOURCE_SCRIPT = Path(__file__).resolve().parent / "sensitivity_so2_2019_2024.py"
POSITIONS = ("inside_region", "buffer", "external_reference")
POS_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TIERS = ("catalogue", "candidate")
TIER_RU = {"catalogue": "каталог", "candidate": "кандидат"}
STATUS_RU = {"same": "то же", "merged": "слияние", "split": "разделение", "changed": "изменилось",
             "disappeared": "исчезло"}
# входы 2019-2025, которые у обоих отчётов обязаны совпасть
OLD_INPUTS = ("pers_SO2_2019-2025.tif", "pers_SO2_2019-2025_neg.tif", "sources_SO2_2019-2025.geojson",
              "null_control_SO2_2019-2025.json", "null_control_SO2_2019-2025_check.json", "zapsib_boundary.geojson")


# ---------------------------------------------------------------- чистые функции


def disappeared(doc: dict) -> list[dict]:
    """Поля 3.5.0 без общей ячейки с полями варианта (статус «исчезло»)."""
    return [a for a in doc["base_fields"] if a["status"] == "disappeared"]


def group_counts(rows: list[dict]) -> dict:
    """Число полей всего, по положению и по ярусу."""
    return {"total": len(rows), "by_position": {p: sum(1 for a in rows if a["position"] == p) for p in POSITIONS},
            "by_tier": {t: sum(1 for a in rows if a["tier"] == t) for t in TIERS}}


def variant_summary(doc: dict) -> dict:
    """Числа одного варианта для таблицы сравнения."""
    cn = doc["counts_new"]["positive"]
    comp = doc["composition"]
    ri = doc["ratio_inside_new"]
    return {"period": doc["period_new"], "control_year": doc["control_year"],
            "fields": {"total": cn["total"], **{p: cn[p]["total"] for p in POSITIONS},
                       "catalogue": sum(cn[p]["catalogue"] for p in POSITIONS),
                       "candidate": sum(cn[p]["candidate"] for p in POSITIONS)},
            "ratio_inside": {"negative": ri["negative"], "positive": ri["positive"], "ratio": ri["ratio"], "ci95": ri["ci95"]},
            "threshold_by_rule": doc["sweep_new"]["threshold_by_rule"],
            "mutual": {"total": comp["base"], **{p: comp["by_position"][p] for p in POSITIONS},
                       "catalogue": comp["tier_catalogue"]},
            "any_overlap": {"total": comp["any_overlap"], **{p: comp["any_overlap_by_position"][p] for p in POSITIONS}},
            "status": dict(doc["base_status"]), "disappeared": group_counts(disappeared(doc)),
            "cells_ge_zmin": doc["cells_ge_zmin"], "wmax_violations": {s: doc["raster_consistency"][s]["wmax_new_gt_old"]
                                                                       for s in ("positive", "negative")}}


def set_overlap(a: set[str], b: set[str]) -> dict:
    """Пересечение двух множеств id: в обоих, только в первом, только во втором."""
    return {"both": sorted(a & b), "only_first": sorted(a - b), "only_second": sorted(b - a),
            "n_both": len(a & b), "n_only_first": len(a - b), "n_only_second": len(b - a), "n_union": len(a | b)}


def loss_by_control_year(doc: dict) -> dict:
    """Потери у полей 3.5.0 с контрольным годом в годах активности и без него: исчезло и без взаимной пары, доли."""
    y = doc["control_year"]
    out = {}
    for key, sel in (("with", lambda a: y in (a.get("years_active") or [])),
                     ("without", lambda a: y not in (a.get("years_active") or []))):
        rows = [a for a in doc["base_fields"] if sel(a)]
        n = len(rows)
        d = sum(1 for a in rows if a["status"] == "disappeared")
        nm = sum(1 for a in rows if not a["mutual"])
        out[key] = {"n": n, "disappeared": d, "disappeared_share": d / n if n else None,
                    "no_mutual": nm, "no_mutual_share": nm / n if n else None}
    out["control_year"] = y
    return out


def dependent_fate(doc: dict) -> list[dict]:
    """Поля ровно с двумя активными годами, один из которых контрольный, и их исход в варианте."""
    y = doc["control_year"]
    nt = "_".join(doc["period_new"].split("-"))
    return [{"id": a["id"], "position": a["position"], "cells": a["cells"], "tier": a["tier"],
             "years_active": a["years_active"], "status": a["status"], "mutual": a["mutual"],
             "cells_ge_zmin_2019_2025": a.get("cells_ge_zmin_2019_2025"), "cells_ge_zmin_new": a.get(f"cells_ge_zmin_{nt}"),
             "wmax_max": a.get("wmax_max"), "wmax_max_new": a.get(f"wmax_max_{nt}"),
             "object_name": a.get("object_name"), "source_type_ru": a.get("source_type_ru")}
            for a in doc.get(f"dependent_{y}", [])]


def check_pair(docs: list[dict], script_sha: str) -> None:
    """Оба отчёта одного скрипта (sha256 файла в репозитории), одного каталога 3.5.0, одних входов и порогов."""
    for d in docs:
        if d["provenance"]["script_sha256"] != script_sha:
            raise SystemExit(f"{d['period_new']}: отчёт сделан другой версией скрипта "
                             f"({d['provenance']['script_sha256'][:12]} против {script_sha[:12]}): перегенерировать")
        if d.get("control_year") is None:
            raise SystemExit(f"{d['period_new']}: в отчёте нет контрольного года (нужна версия 1.1)")
    a, b = docs
    for key in ("thresholds", "confidence_rule", "min_dist_km", "h_depth", "tier_min_cells", "false_max"):
        if a[key] != b[key]:
            raise SystemExit(f"разные параметры {key}: {a[key]} и {b[key]}")
    if a["provenance"]["catalog_old"] != b["provenance"]["catalog_old"]:
        raise SystemExit("отчёты сделаны по разным каталогам 3.5.0")
    for name in OLD_INPUTS:
        if a["provenance"]["inputs"].get(name) != b["provenance"]["inputs"].get(name):
            raise SystemExit(f"вход {name} у отчётов различается")
    if [x["id"] for x in a["base_fields"]] != [x["id"] for x in b["base_fields"]]:
        raise SystemExit("наборы полей 3.5.0 у отчётов различаются")


# ---------------------------------------------------------------- отчёт


def pct(v: float | None, nd: int = 1) -> str:
    return "?" if v is None else f"{100 * v:.{nd}f} %".replace(".", ",")


def num(v, nd: int = 1) -> str:
    return "?" if v is None else f"{v:.{nd}f}".replace(".", ",")


def share(g: dict) -> str:
    return f"{pct(g['share'], 0)} ({g['matched']}/{g['n']})" if g["n"] else "нет полей"


def ci(c: list) -> str:
    return "?" if c[0] is None else f"{pct(c[0])} - {pct(c[1])}"


def report_lines(doc: dict) -> list[str]:
    va, vb = doc["variants"]
    pa, pb = va["period"], vb["period"]
    base = doc["base_3_5_0"]
    ov = doc["disappeared_overlap"]
    la, lb = doc["loss_by_control_year"]
    prov = doc["provenance"]

    def row(label: str, f) -> str:
        return f"| {label} | {f(va)} | {f(vb)} |"

    L = ["# Контроль укорочения ряда SO₂: каталоги 2019-2024 и 2020-2025 против 3.5.0", "",
         f"Дата прогона: {prov['run_date']}. Скрипт `src/py/v3/{OUT_NAME}.py` (версия {SCRIPT_VERSION}, sha256 "
         f"`{prov['script_sha256'][:12]}`); все числа и происхождение в `{OUT_NAME}.json`. Задача 2.13 change "
         "`no2-so2-article-v3`, решение архитектора 2026-12-01, п. 12. Варианты посчитаны одним скриптом "
         f"`sensitivity_so2_2019_2024.py` (версия {prov['source_script_version']}, sha256 `{prov['source_script_sha256'][:12]}`), "
         "отчёты `sensitivity_so2_2019-2024.md` и `sensitivity_so2_2020-2025.md`.", "",
         "Оба варианта: критерий ячейки 3.5.0 (окно из трёх наблюдённых месяцев внутри года, второй по величине годовой "
         "максимум, не меньше двух лет), шесть лет вместо семи, параметры 3.5.0 без перекалибровки (z_min 1,8, поле от 4 "
         "ячеек, водораздел 30 км и 1,0, t 1,9). В 2019-2024 выброшен 2025 г. (с ним уходит шов продукта 2024-11-16), в "
         "2020-2025 выброшен 2019 г. (шов остаётся). Только числа, причины не трактуются. **Контрольный год один (2019): "
         "это одно сравнение, а не распределение потерь по выброшенному году.**", "",
         "## Сравнение", "",
         f"| мера | {pa} (без 2025 г.) | {pb} (без 2019 г.) |", "|---|---|---|",
         row("полей всего (3.5.0: " + str(base["total"]) + ")", lambda v: v["fields"]["total"]),
         row(f"на равнине (3.5.0: {base['inside_region']})", lambda v: v["fields"]["inside_region"]),
         row(f"в буфере (3.5.0: {base['buffer']})", lambda v: v["fields"]["buffer"]),
         row(f"в эталоне (3.5.0: {base['external_reference']})", lambda v: v["fields"]["external_reference"]),
         row(f"ярус «каталог» / «кандидат» (3.5.0: {base['catalogue']} / {base['candidate']})",
             lambda v: f"{v['fields']['catalogue']} / {v['fields']['candidate']}"),
         row("R равнины при 1,8 (интервал 95 %); 3.5.0: " + doc["base_ratio_text"],
             lambda v: f"{v['ratio_inside']['negative']} / {v['ratio_inside']['positive']} = {pct(v['ratio_inside']['ratio'])} "
                       f"({ci(v['ratio_inside']['ci95'])})"),
         row("порог по правилу 5 % (3.5.0: 1,8)", lambda v: num(v["threshold_by_rule"])),
         row("взаимная пара: всего", lambda v: share(v["mutual"]["total"])),
         row("взаимная пара: равнина", lambda v: share(v["mutual"]["inside_region"])),
         row("взаимная пара: буфер", lambda v: share(v["mutual"]["buffer"])),
         row("взаимная пара: эталон", lambda v: share(v["mutual"]["external_reference"])),
         row("взаимная пара: ярус «каталог»", lambda v: share(v["mutual"]["catalogue"])),
         row("любое пересечение: всего", lambda v: share(v["any_overlap"]["total"])),
         row("любое пересечение: равнина", lambda v: share(v["any_overlap"]["inside_region"])),
         row("любое пересечение: буфер", lambda v: share(v["any_overlap"]["buffer"])),
         row("любое пересечение: эталон", lambda v: share(v["any_overlap"]["external_reference"])),
         row("статусы полей 3.5.0: то же / слияние / разделение / изменилось / исчезло",
             lambda v: " / ".join(str(v["status"].get(k, 0)) for k in ("same", "merged", "split", "changed", "disappeared"))),
         row("исчезло: всего", lambda v: v["disappeared"]["total"]),
         row("исчезло: равнина / буфер / эталон",
             lambda v: " / ".join(str(v["disappeared"]["by_position"][p]) for p in POSITIONS)),
         row("исчезло: ярус «каталог» / «кандидат»",
             lambda v: f"{v['disappeared']['by_tier']['catalogue']} / {v['disappeared']['by_tier']['candidate']}"),
         row("ячеек с wmax не ниже 1,8 (3.5.0: " + str(base["cells_ge_zmin"]) + ")",
             lambda v: v["cells_ge_zmin"]["positive"]["new"]),
         row("из них вне ячеек 3.5.0 (вложенность)", lambda v: v["cells_ge_zmin"]["positive"]["new_not_in_old"]),
         row("ячеек с wmax выше, чем в 3.5.0 (полож. / отриц.)",
             lambda v: f"{v['wmax_violations']['positive']} / {v['wmax_violations']['negative']}"),
         row("отрицательный растр: ячеек не ниже 1,8 (3.5.0: " + str(base["cells_ge_zmin_negative"]) + ")",
             lambda v: v["cells_ge_zmin"]["negative"]["new"]), "",
         "## Пересечение множеств исчезнувших полей 3.5.0", "",
         f"Исчезают в обоих вариантах {ov['n_both']}, только без 2025 г. ({pa}) {ov['n_only_first']}, только без 2019 г. "
         f"({pb}) {ov['n_only_second']}; объединение {ov['n_union']} из {base['total']}.", "",
         "| множество | всего | равнина / буфер / эталон | ярус «каталог» / «кандидат» |", "|---|---|---|---|"]
    for key, lab in (("both", "в обоих"), ("only_first", f"только в {pa}"), ("only_second", f"только в {pb}")):
        g = doc["disappeared_overlap_groups"][key]
        L.append(f"| {lab} | {g['total']} | " + " / ".join(str(g["by_position"][p]) for p in POSITIONS)
                 + f" | {g['by_tier']['catalogue']} / {g['by_tier']['candidate']} |")
    L += ["", f"id в обоих: {', '.join(ov['both']) or 'нет'}.", "",
          f"id только в {pa}: {', '.join(ov['only_first']) or 'нет'}.", "",
          f"id только в {pb}: {', '.join(ov['only_second']) or 'нет'}.", "",
          "## Потери у полей с выброшенным годом в годах активности", "",
          "Годы активности поля 3.5.0 (правило 2.6 методики, по полю); доля от полей группы.", "",
          "| вариант | выброшенный год | группа | полей | исчезло (доля) | без взаимной пары (доля) |", "|---|---|---|---|---|---|"]
    for v, lb_ in ((va, la), (vb, lb)):
        for key, lab in (("with", "год в годах активности"), ("without", "года нет в годах активности")):
            g = lb_[key]
            L.append(f"| {v['period']} | {lb_['control_year']} | {lab} | {g['n']} | {g['disappeared']} "
                     f"({pct(g['disappeared_share'])}) | {g['no_mutual']} ({pct(g['no_mutual_share'])}) |")
    L += ["", "## Поля ровно с двумя активными годами, один из которых выброшенный", ""]
    for v, dep in zip((va, vb), doc["dependent"], strict=True):
        L += [f"{v['period']} (выброшен {v['control_year']} г.), полей: {len(dep)}.", ""]
        if dep:
            L += ["| id 3.5.0 | положение | ячеек | ярус | годы активности | тип, название | исход | ячеек с wmax не ниже 1,8: 3.5.0 / вариант | wmax max: 3.5.0 / вариант |",
                  "|---|---|---|---|---|---|---|---|---|"]
            L += [f"| {a['id']} | {POS_RU.get(a['position'])} | {a['cells']} | {TIER_RU.get(a['tier'], a['tier'])} | "
                  f"{', '.join(map(str, a['years_active'] or []))} | {a.get('source_type_ru')}, {a.get('object_name')} | "
                  f"{STATUS_RU.get(a['status'], a['status'])} | {a['cells_ge_zmin_2019_2025']} / {a['cells_ge_zmin_new']} | "
                  f"{num(a['wmax_max'], 2)} / {num(a['wmax_max_new'], 2)} |" for a in dep]
            L.append("")
            L.append("Исходы: " + ", ".join(f"{STATUS_RU.get(k, k)} {n}" for k, n in Counter(a["status"] for a in dep).items()) + ".")
            L.append("")
    L += ["## Оговорки", "",
          "1. Контрольный год один (2019); выброс других лет (2020-2024) не считался, поэтому разница двух вариантов не "
          "является оценкой разброса потерь по годам.",
          "2. Оба варианта сегментированы `segment.segment` с параметрами 3.5.0 без перекалибровки; флаги артефактов, "
          "атрибуция и уверенность после флагов для полей вариантов не считались, атрибуция в списках из 3.5.0.",
          "3. «Исчезло» означает поле 3.5.0 без единой общей ячейки с полями варианта; сжатое или распавшееся поле "
          "считается сохранившимся по мере «любое пересечение».", "",
          "## Происхождение", "",
          "| файл | sha256 | скрипт отчёта (sha256) | дата |", "|---|---|---|---|"]
    for k, v in prov["inputs"].items():
        L.append(f"| {k} | `{v['sha256']}` | `{v['script_sha256'][:12]}` | {v['run_date']} |")
    L += ["", f"Команда: `{prov['command']}`.", ""]
    return L


# ---------------------------------------------------------------- главный ход


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=None, help="папка отчёта (по умолчанию папка каталога 3.5.0)")
    ap.add_argument("--dry", action="store_true", help="проверить наличие входов и напечатать выходы")
    args = ap.parse_args()
    cat = v3lib.catalog_dir(LAYERS)
    out_dir = Path(args.out_dir) if args.out_dir else cat
    paths = [cat / f"sensitivity_so2_{p}.json" for p in PERIODS]
    if args.dry:
        print("входы:", [(p.name, p.exists()) for p in paths], "| выход:", out_dir / f"{OUT_NAME}.md", "и .json")
        return 0
    missing = [p.name for p in paths if not p.exists()]
    if missing:
        raise SystemExit(f"нет входов: {missing}")
    docs = [json.loads(p.read_text(encoding="utf-8")) for p in paths]
    script_sha = v3lib.file_sha256(SOURCE_SCRIPT)
    check_pair(docs, script_sha)
    if [d["control_year"] for d in docs] != [2025, 2019]:
        raise SystemExit(f"контрольные годы {[d['control_year'] for d in docs]}, ожидаются 2025 и 2019")
    a, b = docs
    co = a["counts_old_catalogue"]
    r_old = next(r for r in a["sweep_old"]["rows"] if abs(r["z_min"] - a["thresholds"]["z_min"]) < 1e-9)
    base = {"total": co["total"], **{p: co[p]["total"] for p in POSITIONS},
            "catalogue": sum(co[p]["catalogue"] for p in POSITIONS), "candidate": sum(co[p]["candidate"] for p in POSITIONS),
            "cells_ge_zmin": a["cells_ge_zmin"]["positive"]["old"], "cells_ge_zmin_negative": a["cells_ge_zmin"]["negative"]["old"]}
    if (b["cells_ge_zmin"]["positive"]["old"], b["cells_ge_zmin"]["negative"]["old"]) != \
            (base["cells_ge_zmin"], base["cells_ge_zmin_negative"]):
        raise SystemExit("число ячеек 3.5.0 не ниже z_min у отчётов различается")
    gone_a, gone_b = ({x["id"] for x in disappeared(d)} for d in docs)
    ov = set_overlap(gone_a, gone_b)
    by_id = {x["id"]: x for x in a["base_fields"]}
    out = {"layers_version": LAYERS, "periods": list(PERIODS),
           "variants": [variant_summary(d) for d in docs], "base_3_5_0": base,
           "base_ratio_text": f"{r_old['inside_neg']} / {r_old['inside_pos']} = {pct(r_old['ratio_inside'])} ({ci(r_old['ci95'])})",
           "disappeared_overlap": ov,
           "disappeared_overlap_groups": {k: group_counts([by_id[i] for i in ov[k]]) for k in ("both", "only_first", "only_second")},
           "loss_by_control_year": [loss_by_control_year(d) for d in docs],
           "dependent": [dependent_fate(d) for d in docs],
           "caveat": "контрольный год один (2019): одно сравнение, а не распределение потерь по выброшенному году"}
    out["provenance"] = {"run_date": time.strftime("%Y-%m-%d"), "script_version": SCRIPT_VERSION,
                         "script_sha256": v3lib.file_sha256(Path(__file__)),
                         "source_script_sha256": script_sha, "source_script_version": a["provenance"]["script_version"],
                         "command": f"python src/py/v3/{OUT_NAME}.py " + " ".join(sys.argv[1:]),
                         "params_hash": a["provenance"]["params_hash"],
                         "inputs": {p.name: {"sha256": v3lib.file_sha256(p), "script_sha256": d["provenance"]["script_sha256"],
                                             "run_date": d["provenance"]["run_date"]} for p, d in zip(paths, docs, strict=True)}}
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_dir / f"{OUT_NAME}.json.tmp"
    tmp.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    os.replace(tmp, out_dir / f"{OUT_NAME}.json")
    (out_dir / f"{OUT_NAME}.md").write_text("\n".join(report_lines(out)) + "\n", encoding="utf-8")
    va, vb = out["variants"]
    print(f"{va['period']}: полей {va['fields']['total']}, исчезло {va['disappeared']['total']}; {vb['period']}: полей "
          f"{vb['fields']['total']}, исчезло {vb['disappeared']['total']}; в обоих {ov['n_both']}, только в первом "
          f"{ov['n_only_first']}, только во втором {ov['n_only_second']} -> {OUT_NAME}.md и .json", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
