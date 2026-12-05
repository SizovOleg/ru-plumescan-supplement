"""Таблица версий процессора L2 в коллекциях L3 NO₂ и SO₂ по месяцам (решение архитектора 2026-09-26, п. 5).

Шов продукта SO₂ (процессор 02.07 с 2024-11-16, `docs/v3/so2_processor_break_2024-11-16.md`)
был найден по одному пролёту. Здесь по всем гранулам коллекций `COPERNICUS/S5P/OFFL/L3_NO2`
и `L3_SO2`, чей след задевает прямоугольник 60-95° в. д., 50-75° с. ш., собираются свойства
`PROCESSOR_VERSION` и `ALGORITHM_VERSION`:

    по месяцам      число гранул каждой версии, преобладающая версия и её доля;
    по версиям      первая и последняя гранула, число гранул;
    смены версии    переходы в упорядоченном по времени ряду гранул (первая гранула новой
                    версии и последняя гранула прежней).

Только чтение из GEE (reduceColumns по годам), ассеты не создаются.
Выход: docs/v3/l2_processor_versions.json и .md.

Использование:
    python -X utf8 src/py/v3/l2_processor_versions.py [--years 2019-2025] [--gases NO2,SO2]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import ee

_REPO_ROOT = Path(__file__).resolve().parents[3]
PID = "nodal-thunder-481307-u1"
COLLECTIONS = {"NO2": "COPERNICUS/S5P/OFFL/L3_NO2", "SO2": "COPERNICUS/S5P/OFFL/L3_SO2"}
REGION_BOX = (60.0, 50.0, 95.0, 75.0)  # запад 60° в. д., юг 50° с. ш., восток 95° в. д., север 75° с. ш.
PROPS = ["system:time_start", "ORBIT", "PROCESSOR_VERSION", "ALGORITHM_VERSION"]
OUT_JSON = _REPO_ROOT / "docs" / "v3" / "l2_processor_versions.json"
OUT_MD = _REPO_ROOT / "docs" / "v3" / "l2_processor_versions.md"


def utc(ms: int) -> str:
    return datetime.fromtimestamp(ms / 1000, tz=timezone.utc).strftime("%Y-%m-%d %H:%M")


def fetch_year(cid: str, year: int, region: ee.Geometry) -> tuple[int, list[list]]:
    """Все гранулы года над районом: (число гранул в коллекции, строки [время, орбита, процессор, алгоритм]).

    reduceColumns пропускает гранулы, у которых нет хотя бы одного свойства, поэтому число
    гранул возвращается отдельно и сверяется с числом строк."""
    coll = ee.ImageCollection(cid).filterDate(f"{year}-01-01", f"{year + 1}-01-01").filterBounds(region)
    res = ee.Dictionary({"n": coll.size(),
                         "rows": coll.reduceColumns(ee.Reducer.toList(len(PROPS)), PROPS).get("list")}).getInfo()
    return int(res["n"]), res["rows"]


def summarize(rows: list[list], n_total: int) -> dict:
    """Сводка по месяцам, версиям и сменам версии для одной коллекции."""
    rows = sorted(rows, key=lambda r: (r[0], r[1]))
    months: dict[str, dict] = {}
    for t, _orbit, proc, alg in rows:
        ym = utc(t)[:7]
        m = months.setdefault(ym, {"n": 0, "processor": Counter(), "algorithm": Counter()})
        m["n"] += 1
        m["processor"][proc] += 1
        m["algorithm"][alg] += 1
    for m in months.values():
        dom, dom_n = m["processor"].most_common(1)[0]
        alg, _ = m["algorithm"].most_common(1)[0]
        m.update({"processor": dict(sorted(m["processor"].items())), "algorithm": dict(sorted(m["algorithm"].items())),
                  "dominant_processor": dom, "dominant_share": round(dom_n / m["n"], 3), "dominant_algorithm": alg})
    spans: dict[str, dict] = {}
    for t, _orbit, proc, alg in rows:
        s = spans.setdefault(proc, {"first_utc": utc(t), "last_utc": utc(t), "n": 0, "algorithm": Counter()})
        s["last_utc"] = utc(t)
        s["n"] += 1
        s["algorithm"][alg] += 1
    for s in spans.values():
        s["algorithm"] = dict(sorted(s["algorithm"].items()))
    changes = []
    for prev, cur in zip(rows, rows[1:]):
        if prev[2] != cur[2]:
            changes.append({"from": prev[2], "to": cur[2], "last_old_utc": utc(prev[0]), "first_new_utc": utc(cur[0]),
                            "orbit": cur[1], "algorithm_from": prev[3], "algorithm_to": cur[3]})
    orbits = Counter(r[1] for r in rows)
    return {"n_granules": n_total, "n_rows": len(rows), "n_without_version": n_total - len(rows),
            "n_orbits_duplicated": sum(1 for c in orbits.values() if c > 1),
            "months": dict(sorted(months.items())), "versions": spans, "changes": changes}


def markdown(result: dict) -> str:
    """Отчёт: смены версий и помесячная таблица преобладающих версий по обоим газам."""
    lines = ["# Версии процессора L2 в коллекциях L3 NO₂ и SO₂, 2019-2025", "",
             f"**Дата замера:** {result['date']}. **Сценарий:** `src/py/v3/l2_processor_versions.py`. "
             f"**Район:** гранулы, чей след задевает {REGION_BOX[0]:.0f}-{REGION_BOX[2]:.0f}° в. д., "
             f"{REGION_BOX[1]:.0f}-{REGION_BOX[3]:.0f}° с. ш. Свойства гранул `PROCESSOR_VERSION` и "
             "`ALGORITHM_VERSION`; преобладающая версия месяца: по числу гранул.", ""]
    for gas, r in result["gases"].items():
        lines += [f"## {gas}: `{r['collection']}`", "",
                  f"Гранул {r['n_granules']}, без версии {r['n_without_version']}, "
                  f"орбит с повторными гранулами {r['n_orbits_duplicated']}.", "",
                  "| версия процессора | алгоритм | первая гранула (UTC) | последняя гранула (UTC) | гранул |",
                  "|---|---|---|---|---|"]
        for v, s in sorted(r["versions"].items(), key=lambda kv: kv[1]["first_utc"]):
            lines.append(f"| {v} | {', '.join(s['algorithm'])} | {s['first_utc']} | {s['last_utc']} | {s['n']} |")
        lines += ["", f"Смен версии в ряду гранул по времени: {len(r['changes'])}.", ""]
        if r["changes"]:
            lines += ["| с версии | на версию | последняя гранула прежней (UTC) | первая гранула новой (UTC) | орбита |",
                      "|---|---|---|---|---|"]
            for c in r["changes"][:40]:
                lines.append(f"| {c['from']} | {c['to']} | {c['last_old_utc']} | {c['first_new_utc']} | {c['orbit']} |")
            if len(r["changes"]) > 40:
                lines.append(f"| ... | ... | ещё {len(r['changes']) - 40} | | |")
            lines.append("")
        lines += ["| месяц | гранул | преобладающая версия | доля | все версии (гранул) | алгоритм |", "|---|---|---|---|---|---|"]
        for ym, m in r["months"].items():
            allv = ", ".join(f"{v} ({n})" for v, n in m["processor"].items())
            lines.append(f"| {ym} | {m['n']} | {m['dominant_processor']} | {m['dominant_share']:.2f} | {allv} | "
                         f"{', '.join(m['algorithm'])} |")
        lines.append("")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--gases", default="NO2,SO2")
    args = ap.parse_args()
    y0, y1 = (int(x) for x in args.years.split("-"))
    ee.Initialize(project=PID)
    region = ee.Geometry.Rectangle(list(REGION_BOX))
    result = {"date": time.strftime("%Y-%m-%d"), "region_box": list(REGION_BOX), "years": [y0, y1],
              "properties": PROPS[2:], "gases": {}}
    for gas in args.gases.split(","):
        cid = COLLECTIONS[gas]
        rows, n_total = [], 0
        for y in range(y0, y1 + 1):
            t0 = time.time()
            n, part = fetch_year(cid, y, region)
            n_total += n
            rows += part
            print(f"{gas} {y}: гранул {n}, строк {len(part)}, {time.time() - t0:.0f} с", flush=True)
        result["gases"][gas] = {"collection": cid, **summarize(rows, n_total)}
        r = result["gases"][gas]
        print(f"{gas}: версии {sorted(r['versions'])}, смен {len(r['changes'])}", flush=True)
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")
    OUT_MD.write_text(markdown(result), encoding="utf-8")
    print(f"-> {OUT_JSON.name}, {OUT_MD.name}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
