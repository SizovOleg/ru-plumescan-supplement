"""Пространственное сопоставление каталогов двух версий слоёв (ревью Астры 2026-10-06, действие 5).

Идентификаторы полей назначаются заново по размеру при каждой сборке (segment.segment), поэтому сравнение
по id или ближайшим центроидам пропускает слияния и разделения. Здесь поля (level = "field") двух версий
сопоставляются по пересечению полигонов в метрах проекции слоёв (EPSG:6931): для каждой пары с общей
площадью считаются доли пересечения от площади каждого поля, и каждому полю присваивается статус.

Статусы поля новой версии: «то же» (взаимная доля не меньше MATCH_SHARE с одним полем старой версии),
«слияние» (в него вошли не меньше двух старых полей долей не меньше MATCH_SHARE каждое), «разделение»
(оно одно из не меньше двух новых полей, вложенных в одно старое), «изменилось» (пересечение есть, но доли
меньше MATCH_SHARE), «появилось» (общих ячеек со старыми полями нет). У старого поля те же статусы и
«исчезло». Отдельно считается критерий «без общей ячейки» (любое пересечение площадью больше нуля).

Вход: sources_{gas}_{period}.geojson в папках каталогов версий (v3lib.catalog_dir), только записи
level = "field". Выход: {папка новой версии}/compare_{new}_vs_{old}.md и .json, таблица соответствия
id compare_{new}_vs_{old}_ids_{gas}.csv (новый id, статус, старые id с долями). Без GEE.

Использование:
    python src/py/v3/compare_catalog_versions.py --new 3.5.0 --old 3.4.0 [--gases NO2,SO2] [--period 2019-2025]
    python src/py/v3/compare_catalog_versions.py --new 3.5.0 --old 3.3.0 --new-dir docs/v3/catalog_v350_run1
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform as shp_transform
from shapely.strtree import STRtree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402

MATCH_SHARE = 0.5  # взаимная доля пересечения, при которой поля считаются одним и тем же
POSITIONS = ("inside_region", "buffer", "external_reference")
POS_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
STATUS_ORDER = ("same", "merged", "split", "changed", "appeared", "disappeared")
STATUS_RU = {"same": "то же", "merged": "слияние", "split": "разделение", "changed": "изменилось",
             "appeared": "появилось", "disappeared": "исчезло"}
_TO_M = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True)


@dataclass
class Fld:
    """Поле каталога: свойства записи и полигон в метрах проекции."""
    idx: int
    id: str
    position: str
    cells: int
    tier: str
    confidence: str
    lon: float
    lat: float
    name: str
    wmax: float | None
    geom: object
    area: float
    overlaps: dict = field(default_factory=dict)  # idx другого каталога -> площадь пересечения, м²
    status: str = ""


def version_tag(version: str) -> str:
    return "v" + version.replace(".", "")


def load_fields(path: Path) -> tuple[list[Fld], dict]:
    """Поля level = "field" из файла источников с полигонами в EPSG:6931."""
    doc = json.loads(path.read_text(encoding="utf-8"))
    out: list[Fld] = []
    for f in doc["features"]:
        p = f["properties"]
        if p.get("level", "field") != "field":
            continue
        g = shp_transform(_TO_M.transform, shape(f["geometry"]))
        out.append(Fld(idx=len(out), id=str(p.get("id")), position=p.get("position", ""), cells=int(p.get("cells") or 0),
                       tier=str(p.get("tier")), confidence=str(p.get("confidence")), lon=float(p.get("lon")),
                       lat=float(p.get("lat")), name=str(p.get("object_name") or p.get("source_type") or ""),
                       wmax=p.get("wmax_max"), geom=g, area=float(g.area)))
    prov = {"file": path.name, "sha256": v3lib.file_sha256(path), "records": len(doc["features"]), "fields": len(out),
            "config": {k: doc.get("config", {}).get(k) for k in ("z_min", "min_cells", "confidence_z_min", "catalog_hash")},
            "params_hash": (doc["features"][0]["properties"].get("params_hash") if doc["features"] else None),
            "algorithm_version": (doc["features"][0]["properties"].get("algorithm_version") if doc["features"] else None)}
    return out, prov


def intersect(new: list[Fld], old: list[Fld]) -> None:
    """Площади пересечений всех пар полей с общей площадью больше нуля (STRtree по старым полям)."""
    tree = STRtree([o.geom for o in old])
    for n in new:
        for j in tree.query(n.geom, predicate="intersects"):
            a = n.geom.intersection(old[int(j)].geom).area
            if a > 0:
                n.overlaps[int(j)] = a
                old[int(j)].overlaps[n.idx] = a


def assign_status(new: list[Fld], old: list[Fld]) -> None:
    """Статусы по взаимным долям пересечения (см. шапку модуля)."""
    def shares(a: Fld, b: Fld, inter: float) -> tuple[float, float]:
        return inter / a.area if a.area else 0.0, inter / b.area if b.area else 0.0

    # старые поля, вложенные в новое (доля старого >= MATCH_SHARE), и новые, вложенные в старое
    old_in_new: dict[int, list[int]] = defaultdict(list)
    new_in_old: dict[int, list[int]] = defaultdict(list)
    for n in new:
        for j, inter in n.overlaps.items():
            s_new, s_old = shares(n, old[j], inter)
            if s_old >= MATCH_SHARE:
                old_in_new[n.idx].append(j)
            if s_new >= MATCH_SHARE:
                new_in_old[j].append(n.idx)
    for n in new:
        if not n.overlaps:
            n.status = "appeared"
            continue
        mutual = [j for j in old_in_new.get(n.idx, []) if n.idx in new_in_old.get(j, [])]
        if len(old_in_new.get(n.idx, [])) >= 2:
            n.status = "merged"
        elif any(len(new_in_old.get(j, [])) >= 2 for j in n.overlaps if n.idx in new_in_old.get(j, [])):
            n.status = "split"
        elif mutual:
            n.status = "same"
        else:
            n.status = "changed"
    for o in old:
        if not o.overlaps:
            o.status = "disappeared"
            continue
        mutual = [i for i in new_in_old.get(o.idx, []) if o.idx in old_in_new.get(i, [])]
        if len(new_in_old.get(o.idx, [])) >= 2:
            o.status = "split"
        elif any(len(old_in_new.get(i, [])) >= 2 for i in o.overlaps if o.idx in old_in_new.get(i, [])):
            o.status = "merged"
        elif mutual:
            o.status = "same"
        else:
            o.status = "changed"


def table_counts(fields: list[Fld]) -> dict:
    out: dict = {}
    for pos in POSITIONS:
        c = Counter(f.status for f in fields if f.position == pos)
        out[pos] = {s: c.get(s, 0) for s in STATUS_ORDER}
        out[pos]["total"] = sum(c.values())
    return out


def fmt_field(f: Fld, other: list[Fld] | None = None) -> str:
    """Строка таблицы с полем; для сопоставленных полей список партнёров с долями."""
    partners = ""
    if other is not None and f.overlaps:
        parts = []
        for j, inter in sorted(f.overlaps.items(), key=lambda kv: -kv[1]):
            parts.append(f"{other[j].id} ({inter / f.area:.0%} / {inter / other[j].area:.0%})")
        partners = "; ".join(parts[:4])
    w = f"{f.wmax:.2f}" if isinstance(f.wmax, (int, float)) else ""
    return (f"| {f.id} | {f.lon:.2f} | {f.lat:.2f} | {f.cells} | {f.tier} | {f.confidence} | {f.name[:40]} | {w} | "
            f"{STATUS_RU.get(f.status, f.status)} | {partners} |")


def compare_gas(gas: str, period: str, new_dir: Path, old_dir: Path, new_v: str, old_v: str) -> dict:
    t0 = time.time()
    new, prov_new = load_fields(new_dir / f"sources_{gas}_{period}.geojson")
    old, prov_old = load_fields(old_dir / f"sources_{gas}_{period}.geojson")
    intersect(new, old)
    assign_status(new, old)
    any_overlap_new = {pos: sum(1 for f in new if f.position == pos and f.overlaps) for pos in POSITIONS}
    any_overlap_old = {pos: sum(1 for f in old if f.position == pos and f.overlaps) for pos in POSITIONS}
    res = {"gas": gas, "period": period, "new": {"version": new_v, "dir": str(new_dir), **prov_new},
           "old": {"version": old_v, "dir": str(old_dir), **prov_old},
           "match_share": MATCH_SHARE, "counts_new": table_counts(new), "counts_old": table_counts(old),
           "no_common_cell": {pos: {"appeared": table_counts(new)[pos]["total"] - any_overlap_new[pos],
                                    "disappeared": table_counts(old)[pos]["total"] - any_overlap_old[pos]} for pos in POSITIONS},
           "tier_confidence_new": {s: dict(Counter(f"{f.tier}/{f.confidence}" for f in new if f.status == s)) for s in STATUS_ORDER},
           "ids": [{"new_id": n.id, "status": n.status, "position": n.position, "cells": n.cells,
                    "old": [{"old_id": old[j].id, "share_new": round(inter / n.area, 3), "share_old": round(inter / old[j].area, 3)}
                            for j, inter in sorted(n.overlaps.items(), key=lambda kv: -kv[1])]} for n in new],
           "old_unmatched": [{"old_id": o.id, "status": o.status, "position": o.position, "cells": o.cells, "lon": o.lon, "lat": o.lat,
                              "tier": o.tier, "confidence": o.confidence, "name": o.name}
                             for o in old if o.status == "disappeared"],
           "seconds": round(time.time() - t0, 1)}
    return {"result": res, "new": new, "old": old}


def write_ids_csv(path: Path, new: list[Fld], old: list[Fld]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["new_id", "status", "position", "cells", "old_ids", "share_new", "share_old"])
        for n in new:
            pairs = sorted(n.overlaps.items(), key=lambda kv: -kv[1])
            w.writerow([n.id, n.status, n.position, n.cells, ";".join(old[j].id for j, _ in pairs),
                        ";".join(f"{inter / n.area:.3f}" for _, inter in pairs),
                        ";".join(f"{inter / old[j].area:.3f}" for j, inter in pairs)])


def report_lines(runs: list[dict], new_v: str, old_v: str) -> list[str]:
    lines = [f"# Сопоставление каталогов {new_v} и {old_v} по пересечению полей", "",
             f"Дата: {time.strftime('%Y-%m-%d')}. Поля level = field, полигоны в EPSG:6931; поле «то же», если взаимная доля "
             f"пересечения не меньше {MATCH_SHARE:.0%}; «слияние» и «разделение» по вложенности (доля от площади вложенного "
             "поля не меньше той же величины); «изменилось» при меньших долях; «появилось» и «исчезло» без общей площади. "
             "Критерий «без общей ячейки» приводится отдельно (как в ревью Астры 2026-10-06). Id назначаются заново при "
             "каждой сборке, таблица соответствия в csv рядом.", ""]
    for run in runs:
        r, new, old = run["result"], run["new"], run["old"]
        lines += [f"## {r['gas']} {r['period']}", "",
                  f"Происхождение: {new_v} `{r['new']['file']}` sha256 `{r['new']['sha256'][:12]}`, params_hash "
                  f"`{str(r['new']['params_hash'])[:8]}`, z_min {r['new']['config']['z_min']}, полей {r['new']['fields']}; "
                  f"{old_v} `{r['old']['file']}` sha256 `{r['old']['sha256'][:12]}`, params_hash `{str(r['old']['params_hash'])[:8]}`, "
                  f"z_min {r['old']['config']['z_min']}, полей {r['old']['fields']}.", "",
                  f"Поля {new_v} по статусу (положение: всего, то же, слияние, разделение, изменилось, появилось):", "",
                  "| положение | всего | то же | слияние | разделение | изменилось | появилось |", "|---|---|---|---|---|---|---|"]
        for pos in POSITIONS:
            c = r["counts_new"][pos]
            lines.append(f"| {POS_RU[pos]} | {c['total']} | {c['same']} | {c['merged']} | {c['split']} | {c['changed']} | {c['appeared']} |")
        lines += ["", f"Поля {old_v} по статусу:", "",
                  "| положение | всего | то же | слияние | разделение | изменилось | исчезло |", "|---|---|---|---|---|---|---|"]
        for pos in POSITIONS:
            c = r["counts_old"][pos]
            lines.append(f"| {POS_RU[pos]} | {c['total']} | {c['same']} | {c['merged']} | {c['split']} | {c['changed']} | {c['disappeared']} |")
        nc = r["no_common_cell"]
        lines += ["", "Без общей ячейки (появилось в новой / исчезло из старой): " +
                  ", ".join(f"{POS_RU[p]} {nc[p]['appeared']} / {nc[p]['disappeared']}" for p in POSITIONS) + ".", ""]
        tc = r["tier_confidence_new"]
        lines += ["Появившиеся поля по ярусу/уверенности: " + (", ".join(f"{k} {v}" for k, v in sorted(tc["appeared"].items())) or "нет") + ".", ""]
        plain_new = [f for f in new if f.position == "inside_region" and f.status in ("appeared", "changed", "merged", "split")]
        plain_old = [f for f in old if f.position == "inside_region" and f.status in ("disappeared", "changed")]
        lines += [f"Равнина, поля {new_v} не «то же» ({len(plain_new)}):", "",
                  "| id | долгота | широта | ячеек | ярус | уверенность | объект | wmax | статус | партнёры (доля своя / доля партнёра) |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        lines += [fmt_field(f, old) for f in sorted(plain_new, key=lambda f: (f.status, -f.cells))]
        lines += ["", f"Равнина, поля {old_v} исчезнувшие или изменившиеся ({len(plain_old)}):", "",
                  "| id | долгота | широта | ячеек | ярус | уверенность | объект | wmax | статус | партнёры (доля своя / доля партнёра) |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        lines += [fmt_field(f, new) for f in sorted(plain_old, key=lambda f: (f.status, -f.cells))]
        buf_new = sorted([f for f in new if f.position == "buffer" and f.status == "appeared"], key=lambda f: -f.cells)
        lines += ["", f"Буфер, появившиеся поля {new_v} ({len(buf_new)}), первые 25 по размеру:", "",
                  "| id | долгота | широта | ячеек | ярус | уверенность | объект | wmax | статус | партнёры |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        lines += [fmt_field(f) for f in buf_new[:25]]
        lines.append("")
    return lines


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--new", default=v3lib.ALGORITHM_VERSION, help="версия слоёв нового каталога")
    ap.add_argument("--old", required=True, help="версия слоёв старого каталога")
    ap.add_argument("--new-dir", default=None, help="папка нового каталога, если не v3lib.catalog_dir(new)")
    ap.add_argument("--old-dir", default=None)
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--period", default="2019-2025")
    ap.add_argument("--out", default=None, help="путь отчёта md; по умолчанию в папке нового каталога")
    args = ap.parse_args()
    new_dir = Path(args.new_dir) if args.new_dir else v3lib.catalog_dir(args.new)
    old_dir = Path(args.old_dir) if args.old_dir else v3lib.catalog_dir(args.old)
    out = Path(args.out) if args.out else v3lib.catalog_dir(args.new) / f"compare_{version_tag(args.new)}_vs_{version_tag(args.old)}.md"
    runs = []
    for gas in args.gases.split(","):
        run = compare_gas(gas, args.period, new_dir, old_dir, args.new, args.old)
        runs.append(run)
        r = run["result"]
        write_ids_csv(out.with_name(f"{out.stem}_ids_{gas}.csv"), run["new"], run["old"])
        cn, co, nc = r["counts_new"]["inside_region"], r["counts_old"]["inside_region"], r["no_common_cell"]["inside_region"]
        print(f"{gas}: равнина {args.new} {cn['total']} полей (то же {cn['same']}, слияние {cn['merged']}, разделение {cn['split']}, "
              f"изменилось {cn['changed']}, появилось {cn['appeared']}); {args.old} {co['total']} (исчезло {co['disappeared']}); "
              f"без общей ячейки {nc['appeared']} / {nc['disappeared']}; буфер появилось "
              f"{r['counts_new']['buffer']['appeared']}, исчезло {r['counts_old']['buffer']['disappeared']}; {r['seconds']} с", flush=True)
    out.write_text("\n".join(report_lines(runs, args.new, args.old)) + "\n", encoding="utf-8")
    out.with_suffix(".json").write_text(json.dumps([run["result"] for run in runs], ensure_ascii=False, indent=1), encoding="utf-8")
    print("записано ->", out, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
