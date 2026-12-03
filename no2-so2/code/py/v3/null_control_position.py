"""Нулевой контроль каталога с разбором по положению (равнина / буфер / эталон).

Сегментирует растр устойчивости и его отрицательную копию тем же водоразделом, что и
каталог, и считает доли ложных ядер отдельно внутри равнины и в буфере 300 км.
Правило DNA v3: внутри равнины доля ложных ≤ 5 %.

Доля здесь: отношение числа отрицательных полей к числу положительных при том же пороге. Это
нижняя оценка доли не-источников, а не верхняя граница ложных: односторонние положительные
структуры (дым, рельеф) нулевой контроль не видит. Поэтому в отчёте ещё интервал Пуассона
(Гарвуд, 95 %) для числа отрицательных полей и разбивка по размеру поля.

Отчёт несёт происхождение пары растров (манифесты, sha256 файлов, params_hash, config_id,
algorithm_version, run_id; CLAUDE.md §3.3, ревью Астры 2026-09-30, A-P1-1).

Режим --check (заключительный контроль сборки, ревью A-P0-1): одна комбинация, принятая для
читаемой версии слоёв (segment.THRESHOLDS), отчёт с суффиксом _check и код выхода 1, если
доля внутри равнины выше FALSE_MAX.

Вход: {catalog_dir}/pers_{gas}_{period}.tif и ..._neg.tif.
Выход: {report_dir}/null_control_{gas}_{period}[_check].md и .json.

Использование:
    python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025
    python src/py/v3/null_control_position.py --gas SO2 --years 2021 --combos "2/4/1.5,2.5/4/1.5"
    python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025 --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

from scipy import stats as sps
from shapely.geometry import Point, shape

import segment as seg

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
DOCS = v3lib.report_dir()  # отчёты по версии читаемых слоёв
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
NORILSK = (88.20, 69.35)
DEFAULT_COMBOS = {"NO2": ["3/4/-", "3/8/-", "3.5/4/-", "4/4/-"],
                  "SO2": ["2/4/1.5", "2/8/1.5", "2.5/4/1.5", "3/4/1.5"]}
FALSE_MAX = 0.05  # правило DNA v3 (поправки 2026-09-14, §5): внутри равнины не выше 5 %
# классы размера поля в ячейках 2,75 км: полуинтервалы [от, до)
SIZE_CLASSES = (("4-7", 4, 8), ("8-15", 8, 16), ("16-50", 16, 51), (">50", 51, 10**9))


def position(lon: float, lat: float, zapsib) -> str:
    if zapsib is not None and zapsib.contains(Point(lon, lat)):
        return "inside_region"
    if abs(lon - NORILSK[0]) < 1.5 and abs(lat - NORILSK[1]) < 0.8:
        return "external_reference"
    return "buffer"


def count_by_position(bands, tr, crs, gas: str, zapsib) -> dict:
    """Сегментирует растр текущими порогами и считает поля по положению, внутри равнины ещё по размеру."""
    res = seg.segment(bands, tr, crs, gas)
    out = {"inside_region": 0, "buffer": 0, "external_reference": 0, "total": 0,
           "inside_by_size": {c: 0 for c, _, _ in SIZE_CLASSES}}
    for rec in res["fields"]:
        pos = position(rec["lon"], rec["lat"], zapsib)
        out[pos] += 1
        out["total"] += 1
        if pos == "inside_region":
            for c, lo, hi in SIZE_CLASSES:
                if lo <= rec["cells"] < hi:
                    out["inside_by_size"][c] += 1
    return out


def share_interval(k: int, n: int) -> list:
    """Интервал 95 % для k/n: точный интервал Пуассона (Гарвуд) для k, делённый на n."""
    if n <= 0:
        return [None, None]
    lo = 0.0 if k == 0 else sps.chi2.ppf(0.025, 2 * k) / 2
    hi = sps.chi2.ppf(0.975, 2 * k + 2) / 2
    return [round(lo / n, 4), round(hi / n, 4)]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--combos", default=None, help="через запятую z_min/min_cells/zmed_min, '-' = без порога медианы")
    ap.add_argument("--check", action="store_true",
                    help="заключительный контроль: принятый порог читаемой версии, код 1 при доле выше FALSE_MAX")
    args = ap.parse_args()
    period = args.years if "-" in args.years else f"{args.years}-{args.years}"
    if args.check:
        if args.combos:
            raise SystemExit("--check берёт принятый порог из segment.THRESHOLDS, --combos с ним не задаётся")
        seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
        t = seg.THRESHOLDS[args.gas]
        zmed = "-" if t["zmed_min"] is None else f"{t['zmed_min']:g}"
        combos = [f"{t['z_min']:g}/{t['min_cells']}/{zmed}"]
    else:
        combos = (args.combos.split(",") if args.combos else DEFAULT_COMBOS[args.gas])

    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"]) \
        if ZAPSIB_GEOJSON.exists() else None
    pos_tif, neg_tif = CAT / f"pers_{args.gas}_{period}.tif", CAT / f"pers_{args.gas}_{period}_neg.tif"
    years = [int(x) for x in period.split("-")]
    # оба растра по одним слоям, один газ и период, разные знаки (ревью Н6)
    m_pos, m_neg = v3lib.check_raster_pair(pos_tif, neg_tif, {"layers_version": v3lib.ALGORITHM_VERSION,
                                                              "gas": args.gas, "years": years})
    # снимок настроек контроля: наборы порогов, режим, сегментация, правило; его хэш входит в run_id,
    # чтобы отчёты разных наборов на одной паре растров различались (проверка Астры 2026-09-30, п. 2)
    snapshot = {"combos": combos, "check": args.check, "min_dist_km": seg.MIN_DIST_KM, "h_depth": seg.H_DEPTH,
                "false_max": FALSE_MAX, "size_classes": [list(c) for c in SIZE_CLASSES],
                "region": ZAPSIB_GEOJSON.name if zapsib is not None else None,
                # граница равнины входит в снимок хэшем, а не только именем (ревью Астры 2026-10-06, Д3)
                "region_sha256": v3lib.file_sha256(ZAPSIB_GEOJSON) if zapsib is not None else None}
    snap_sha8 = hashlib.sha256(json.dumps(snapshot, sort_keys=True).encode("utf-8")).hexdigest()[:8]
    prov = {k: m_pos.get(k) for k in v3lib.PAIR_KEYS}
    prov.update({"layers_version": v3lib.ALGORITHM_VERSION, "control": snapshot, "control_sha8": snap_sha8,
                 "run_id": f"{prov.get('config_id')}_{args.gas}_{period}_{str(prov.get('params_hash'))[:8]}_null{snap_sha8}",
                 "rasters": {pos_tif.name: {"sha256": sha256(pos_tif), "manifest": m_pos},
                             neg_tif.name: {"sha256": sha256(neg_tif), "manifest": m_neg}}})
    pos_bands, tr, crs = seg.load(pos_tif)
    neg_bands, _, _ = seg.load(neg_tif)

    saved = seg.THRESHOLDS.get(args.gas)  # для слоёв без подобранных порогов набора ещё нет
    rows = []
    for combo in combos:
        z_s, c_s, m_s = combo.split("/")
        thr = {"z_min": float(z_s), "min_cells": int(c_s), "zmed_min": None if m_s == "-" else float(m_s)}
        seg.THRESHOLDS[args.gas] = thr
        t0 = time.time()
        p = count_by_position(pos_bands, tr, crs, args.gas, zapsib)
        n = count_by_position(neg_bands, tr, crs, args.gas, zapsib)
        rows.append({"threshold": thr, "positive": p, "negative": n,
                     # точное отношение для решения; округлённое только для чтения
                     "false_share_inside_exact": (n["inside_region"] / p["inside_region"]) if p["inside_region"] else None,
                     "false_share_inside": round(n["inside_region"] / max(1, p["inside_region"]), 3),
                     "false_share_inside_ci95": share_interval(n["inside_region"], p["inside_region"]),
                     "false_share_buffer": round(n["buffer"] / max(1, p["buffer"]), 3),
                     "false_share_total": round(n["total"] / max(1, p["total"]), 3),
                     # точные отношения буфера и всего: для печати с одним знаком, чтобы 1/184 не выглядело как 0 %
                     "false_share_buffer_exact": (n["buffer"] / p["buffer"]) if p["buffer"] else None,
                     "false_share_total_exact": (n["total"] / p["total"]) if p["total"] else None,
                     "seconds": round(time.time() - t0)})
        print(f"z≥{thr['z_min']} ядро≥{thr['min_cells']} медиана {thr['zmed_min']}: "
              f"равнина {p['inside_region']}/{n['inside_region']} ({(rows[-1]['false_share_inside_exact'] or 0):.1%}), "
              f"буфер {p['buffer']}/{n['buffer']} ({(rows[-1]['false_share_buffer_exact'] or 0):.1%}), "
              f"всего {p['total']}/{n['total']} ({(rows[-1]['false_share_total_exact'] or 0):.1%}), {rows[-1]['seconds']} с", flush=True)
    if saved is None:
        seg.THRESHOLDS.pop(args.gas, None)
    else:
        seg.THRESHOLDS[args.gas] = saved

    def pct(v) -> str:
        return "?" if v is None else f"{100 * v:.1f} %"

    lines = [f"# Нулевой контроль по положению: {args.gas} {period}" + (" (заключительный контроль)" if args.check else ""), "",
             "Тот же водораздел на растре устойчивости и на его отрицательной копии (−z). "
             "Доля ложных = число отрицательных полей к числу положительных при том же пороге; это нижняя "
             "оценка доли не-источников, односторонних положительных артефактов она не видит. "
             f"Правило DNA v3: внутри равнины ≤ {FALSE_MAX:.0%}. Расстояние между пиками {seg.MIN_DIST_KM:g} км, "
             f"седловина {seg.H_DEPTH:g}. Интервал: Пуассон (Гарвуд) 95 % для числа отрицательных полей.", "",
             f"Происхождение: слои {prov['layers_version']}, params_hash `{str(prov.get('params_hash'))[:8]}`, "
             f"config_id `{prov.get('config_id')}`, режим {prov.get('mode')}, лет не менее {prov.get('min_years')}, "
             f"run_id `{prov['run_id']}`; sha256 растров: "
             + ", ".join(f"{k} `{v['sha256'][:12]}`" for k, v in prov["rasters"].items()) + ".", "",
             "| порог | равнина: полож. / отриц. | интервал | буфер: полож. / отриц. | всего: полож. / отриц. |",
             "|---|---|---|---|---|"]
    for r in rows:
        t = r["threshold"]
        lab = f"z ≥ {t['z_min']:g}, ядро ≥ {t['min_cells']}" + (f", медиана z ≥ {t['zmed_min']:g}" if t["zmed_min"] else "")
        lo, hi = r["false_share_inside_ci95"]
        share_b = r.get("false_share_buffer_exact", r["false_share_buffer"])
        share_t = r.get("false_share_total_exact", r["false_share_total"])
        lines.append(f"| {lab} | {r['positive']['inside_region']} / {r['negative']['inside_region']} "
                     f"({r['false_share_inside']:.1%}) | {pct(lo)} - {pct(hi)} | {r['positive']['buffer']} / "
                     f"{r['negative']['buffer']} ({(share_b or 0):.1%}) | {r['positive']['total']} / "
                     f"{r['negative']['total']} ({(share_t or 0):.1%}) |")
    lines += ["", "Внутри равнины по размеру поля (ячеек 2,75 км), положительных / отрицательных:", "",
              "| порог | " + " | ".join(c for c, _, _ in SIZE_CLASSES) + " |",
              "|---|" + "---|" * len(SIZE_CLASSES)]
    for r in rows:
        t = r["threshold"]
        cells = [f"{r['positive']['inside_by_size'][c]} / {r['negative']['inside_by_size'][c]}" for c, _, _ in SIZE_CLASSES]
        lines.append(f"| z ≥ {t['z_min']:g}, ядро ≥ {t['min_cells']} | " + " | ".join(cells) + " |")
    verdict = None
    if args.check:
        # решение по точному отношению; без границы равнины или без положительных полей на ней контроль
        # не выполнен и успехом не считается (проверка Астры 2026-09-30, п. 1)
        exact = rows[0]["false_share_inside_exact"]
        if zapsib is None or exact is None:
            verdict = "failed"
            why = "граница равнины не прочитана" if zapsib is None else "на равнине нет положительных полей"
            lines += ["", f"**Заключительный контроль:** не выполнен ({why}), сборка не принимается."]
        else:
            verdict = "ok" if exact <= FALSE_MAX else "failed"
            lines += ["", f"**Заключительный контроль:** доля внутри равнины {exact:.2%} "
                          f"({rows[0]['negative']['inside_region']} / {rows[0]['positive']['inside_region']}) при правиле "
                          f"≤ {FALSE_MAX:.0%}: "
                          + ("правило выполнено." if verdict == "ok" else "ПРАВИЛО НАРУШЕНО, сборка не принимается.")]
    suffix = "_check" if args.check else ""
    md = DOCS / f"null_control_{args.gas}_{period}{suffix}.md"
    md.parent.mkdir(parents=True, exist_ok=True)
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (DOCS / f"null_control_{args.gas}_{period}{suffix}.json").write_text(
        json.dumps({"gas": args.gas, "period": period, "provenance": prov, "false_max": FALSE_MAX,
                    "size_classes": [list(c) for c in SIZE_CLASSES], "check": args.check, "verdict": verdict,
                    "rows": rows, "build_date": time.strftime("%Y-%m-%d")},
                   ensure_ascii=False, indent=1), encoding="utf-8")
    print("записано ->", md.name)
    if verdict == "failed":
        print(f"заключительный контроль не пройден: {rows[0]['negative']['inside_region']} / "
              f"{rows[0]['positive']['inside_region']} на равнине при правиле ≤ {FALSE_MAX:.0%}", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
