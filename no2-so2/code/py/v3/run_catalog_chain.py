"""Полная цепочка сборки каталога для газа и периода одной командой (после экспорта слоёв).

    catalog_build (pers, segment, monthly, sources) → attribute → flag_artefacts →
    mark_product_versions → catalog_plot → нулевой контроль (catalog_build --negate + proto_threshold_stats)

Каждый шаг — отдельный процесс с журналом в docs/v3/chain_{gas}_{period}.log; при сбое
цепочка останавливается с ненулевым кодом, уже сделанные шаги можно пропустить (--from).

Шаг mark (решение архитектора 2026-09-26, п. 5) возвращает пометку версии продукта L2, которую
стирает пересборка: segment переписывает sources без `product_break`, monthly дописывает записи
без `l2_processor`. Он стоит после build (пересборка месячных записей) и после flags (последний
шаг, переписывающий sources); повторный прогон файлы не меняет.

Использование:
    python src/py/v3/run_catalog_chain.py --gas NO2 --years 2019-2025 [--from attribute] [--no-null]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
V3 = _REPO_ROOT / "src" / "py" / "v3"
sys.path.insert(0, str(V3))
import v3lib  # noqa: E402
STEPS = ["build", "attribute", "flags", "mark", "plot", "null"]


def run(cmd: list[str], log) -> int:
    log.write(f"\n$ {' '.join(cmd)}\n"); log.flush()
    p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=_REPO_ROOT)
    return p.returncode


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--from", dest="start", default="build", choices=STEPS)
    ap.add_argument("--no-null", action="store_true")
    # годовой режим держит в памяти семь годовых конвейеров сразу: на сетке 3x3 GEE отдаёт
    # "User memory limit exceeded", на 5x5 проходит
    ap.add_argument("--tiles", type=int, default=5)
    ap.add_argument("--mode", default="yearly", choices=["yearly", "period"])
    ap.add_argument("--min-years", type=int, default=2)
    args = ap.parse_args(argv)
    period = args.years if "-" in args.years else f"{args.years}-{args.years}"
    log_path = _REPO_ROOT / "docs" / "v3" / f"chain_{args.gas}_{period}.log"
    py = [sys.executable, "-X", "utf8"]
    plan = {
        "build": py + [str(V3 / "catalog_build.py"), "--gas", args.gas, "--years", args.years, "--steps", "pers,segment,monthly,sources", "--tiles", str(args.tiles),
                            "--mode", args.mode, "--min-years", str(args.min_years)],
        "attribute": py + [str(V3 / "attribute.py"), "--gas", args.gas, "--years", args.years],
        "flags": py + [str(V3 / "flag_artefacts.py"), "--gas", args.gas, "--years", args.years],
        "mark": py + [str(V3 / "mark_product_versions.py"), "--gases", args.gas, "--years", period],
        "plot": py + [str(V3 / "catalog_plot.py"), "--gas", args.gas, "--years", args.years, "--top", "40"],
        "null": py + [str(V3 / "catalog_build.py"), "--gas", args.gas, "--years", args.years, "--steps", "pers", "--negate", "--tiles", str(args.tiles),
                       "--mode", args.mode, "--min-years", str(args.min_years)],
    }
    with log_path.open("a", encoding="utf-8") as log:
        log.write(f"\n=== цепочка {args.gas} {period}, старт {time.strftime('%Y-%m-%d %H:%M')} ===\n")
        started = False
        for step in STEPS:
            if step == args.start:
                started = True
            if not started or (step == "null" and args.no_null):
                continue
            t0 = time.time()
            rc = run(plan[step], log)
            log.write(f"--- {step}: код {rc}, {time.time()-t0:.0f} с ---\n"); log.flush()
            print(f"{step}: код {rc}, {time.time()-t0:.0f} с", flush=True)
            if rc != 0:
                print("ОСТАНОВ на шаге", step); return rc
        if not args.no_null:
            cat = v3lib.catalog_dir()
            rc = run(py + [str(V3 / "proto_threshold_stats.py"), "--gas", args.gas,
                           "--pos", str(cat / f"pers_{args.gas}_{period}.tif"), "--neg", str(cat / f"pers_{args.gas}_{period}_neg.tif")], log)
            print(f"threshold stats: код {rc}", flush=True)
            if rc != 0:  # ошибка заключительного шага тоже останавливает цепочку (ревью Н8)
                print("ОСТАНОВ на шаге threshold stats"); return rc
    print("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
