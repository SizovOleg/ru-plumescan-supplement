"""Статистика для выбора порогов: положительные ядра против нулевого контроля (−z).

Читает pers_{region}_{gas}_{year}.tif и pers_..._neg.tif и для сетки параметров
(z_min × минимальное ядро × минимальная медиана z за период) считает число ядер
на прямых и инвертированных данных. Отношение neg/pos — оценка доли ложных ядер
(шум симметричен относительно нуля, источники — нет). Без обращения к GEE.

Использование: python src/py/v3/proto_threshold_stats.py --gas NO2 [--region omsk_pavlodar --year 2021]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

from proto_persistence import BANDS
import v3lib  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = _REPO_ROOT / "docs" / "v3" / "proto"
ZMINS = (2.0, 2.5, 3.0, 3.5, 4.0)
MIN_CELLS = (1, 2, 4, 8)
ZMED_MIN = (None, 1.0, 1.5, 2.0)


def load(path: Path) -> dict:
    with rasterio.open(path) as ds:
        data = ds.read().astype(float); nodata = ds.nodata
    if nodata is not None:
        data[data == nodata] = np.nan
    return {n: data[i] for i, n in enumerate(BANDS)}


def cores(b: dict, z_min: float, min_cells: int, zmed_min: float | None) -> tuple[int, int]:
    """(число ядер, число ячеек в них) при условиях на wmax, размер ядра и медиану z ядра."""
    hit = ~np.isnan(b["wmax"]) & (b["wmax"] >= z_min)
    labels, n = ndimage.label(hit, structure=np.ones((3, 3), int))
    if n == 0:
        return 0, 0
    idx = np.arange(1, n + 1)
    sizes = ndimage.sum(hit, labels, idx)
    zmed = ndimage.mean(np.nan_to_num(b["z_med"], nan=-99), labels, idx)
    keep = sizes >= min_cells
    if zmed_min is not None:
        keep &= zmed >= zmed_min
    return int(keep.sum()), int(sizes[keep].sum())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--region", default="omsk_pavlodar")
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--year", type=int, default=2021)
    ap.add_argument("--pos", default=None, help="явный путь к растру устойчивости (например, каталог по всей области)")
    ap.add_argument("--neg", default=None, help="явный путь к растру нулевого контроля")
    args = ap.parse_args()
    pos_path = Path(args.pos) if args.pos else OUT_DIR / f"pers_{args.region}_{args.gas}_{args.year}.tif"
    neg_path = Path(args.neg) if args.neg else OUT_DIR / f"pers_{args.region}_{args.gas}_{args.year}_neg.tif"
    # пара растров по одним слоям и одному критерию, одна сетка (ревью Астры 2026-09-27, Р3)
    v3lib.check_raster_pair(pos_path, neg_path, {"layers_version": v3lib.ALGORITHM_VERSION, "gas": args.gas})
    pos = load(pos_path)
    neg = load(neg_path)
    if args.pos:
        args.region = Path(args.pos).stem.replace("pers_", "")
    import json
    print(f"{args.gas} {args.year} {args.region}: ядра на прямых данных / на −z (доля ложных ≈ neg/pos)")
    header = "z_min | ядро ≥ | " + " | ".join("z_med любая" if z is None else f"z_med ≥ {z}" for z in ZMED_MIN)
    print(header); print("-" * len(header))
    md = ["| z_min | ядро ≥ | " + " | ".join("медиана z любая" if z is None else f"медиана z ≥ {z}" for z in ZMED_MIN) + " |",
          "|---|---|" + "---|" * len(ZMED_MIN)]
    rows = []
    for zm in ZMINS:
        for mc in MIN_CELLS:
            cells, mdc = [], []
            for zmed in ZMED_MIN:
                p, _ = cores(pos, zm, mc, zmed); q, _ = cores(neg, zm, mc, zmed)
                fdr = "—" if p == 0 else f"{q/p:.0%}"
                cells.append(f"{p:4d} / {q:3d} ({fdr})"); mdc.append(f"{p} / {q} ({fdr})")
                rows.append({"z_min": zm, "min_cells": mc, "zmed_min": zmed, "cores_pos": p, "cores_neg": q,
                             "false_share": None if p == 0 else q / p})
            print(f"{zm:5.1f} | {mc:6d} | " + " | ".join(cells))
            md.append(f"| {zm:g} | {mc} | " + " | ".join(mdc) + " |")
    stem = OUT_DIR / f"thresholds_{args.region}_{args.gas}_{args.year}"
    stem.with_suffix(".json").write_text(json.dumps({"gas": args.gas, "year": args.year, "region": args.region,
                                                     "method": "cores on +z vs cores on -z (negative control); false_share = neg/pos",
                                                     "rows": rows}, ensure_ascii=False, indent=1), encoding="utf-8")
    stem.with_suffix(".md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("записано ->", stem.with_suffix(".json").name, stem.with_suffix(".md").name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
