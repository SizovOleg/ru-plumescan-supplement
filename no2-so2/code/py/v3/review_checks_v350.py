"""Точечные замеры по каталогу 3.5.0 для разбора рецензии Carbon (2026-12-03).

Задача 3.3 change `openspec/changes/no2-so2-article-v3`. Скрипт ничего не пересчитывает в методике и не меняет
каталог: читает готовые файлы 3.5.0 и складывает счётчики, которых нет в `article_numbers_v350.py`.

Что считает:
    1. площадь равнины и области расчёта (EPSG:6931);
    2. положение внешнего эталона: расстояние от Норильска и от центроидов полей эталона до границы равнины,
       ярус, уверенность и наибольшее связное ядро на уровне t этих полей (правило буфера к ним не применяется);
    3. положительные и отрицательные поля нулевого контроля по широтным поясам центроида (поля до водораздела при
       принятых порогах, как в `null_control_position.py`; сверка с отчётом контроля, иначе отказ);
    4. число наблюдённых месяцев поля в году и число окон из трёх наблюдённых месяцев по поясам;
    5. перекрёстные счётчики каталога: тип «город» по основанию атрибуции, поля ровно с двумя активными годами по
       ярусу и типу, доля объектной атрибуции без смежности, типы по положению, доля буфера в полях и ячейках,
       площадь, ярус и уверенность полей по положению;
    6. записи и события эпизодов по положению поля и ярусу приёмки (версия 1.1).

Сегментация в п. 3 повторяет счёт полей контроля без импорта `segment.py` (он тянет модули GEE): связные по восьми
соседям области wmax >= z_min размером не менее min_cells, центроид по среднему положению ячеек.

Входы: docs/v3/catalog_v350/sources_{gas}_2019-2025.geojson, monthly_{gas}_2019-2025.csv,
pers_{gas}_2019-2025.tif и _neg.tif (вне git), null_control_{gas}_2019-2025_check.json,
supplement/data/zapsib_boundary.geojson, docs/v3/episodes_v350/episodes_{gas}_2019-2025.csv. Выход: docs/v3/catalog_v350/review_checks_v350.{md,json}.

Использование (без аргументов, GEE не нужен):
    PYTHONIOENCODING=utf-8 python src/py/v3/review_checks_v350.py
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from scipy import ndimage
from shapely.geometry import Point, shape
from shapely.geometry.base import BaseGeometry
from shapely.ops import transform as shp_transform

SCRIPT_VERSION = "1.1"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
EPISODES = _REPO_ROOT / "docs" / "v3" / "episodes_v350"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
GASES = ("NO2", "SO2")
BUFFER_KM = 300.0
NORILSK = (88.20, 69.35)  # то же положение, что в catalog_build.py
NORILSK_HALF = (1.5, 0.8)  # полуширина рамки эталона по долготе и широте, градусы (catalog_build.position)
LAT_BELTS = ((0.0, 55.0, "< 55°"), (55.0, 60.0, "55-60°"), (60.0, 65.0, "60-65°"), (65.0, 70.0, "65-70°"),
             (70.0, 90.0, ">= 70°"))  # как в article_numbers_v350.py
POSITIONS = ("inside_region", "buffer", "external_reference")
POSITION_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TO_EASE = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
OBJECT_BASES = ("inside_polygon", "within_15km_of_peak", "urban_overlap")  # атрибуция без смежности


def sha256(path: Path) -> str:
    """sha256 файла для записи происхождения."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def belt(lat: float) -> str:
    """Широтный пояс центроида."""
    for lo, hi, name in LAT_BELTS:
        if lo <= lat < hi:
            return name
    raise ValueError(f"широта вне поясов: {lat}")


def position(lon: float, lat: float, zapsib: BaseGeometry) -> str:
    """Положение по тому же правилу, что catalog_build.position."""
    if zapsib.contains(Point(lon, lat)):
        return "inside_region"
    if abs(lon - NORILSK[0]) < NORILSK_HALF[0] and abs(lat - NORILSK[1]) < NORILSK_HALF[1]:
        return "external_reference"
    return "buffer"


def load_fields(gas: str) -> tuple[list[dict], dict]:
    """Свойства полей газа (без подъядер) и происхождение каталога."""
    doc = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    fields = [f["properties"] for f in doc["features"] if f["properties"]["level"] == "field"]
    prov = {k: fields[0].get(k) for k in ("params_hash", "catalog_hash", "config_id", "algorithm_version", "run_id")}
    return fields, prov


def distance_to_plain_km(lon: float, lat: float, zapsib: BaseGeometry) -> float:
    """Расстояние от точки до равнины, км: азимутальная равнопромежуточная проекция с центром в точке."""
    tr = Transformer.from_crs("EPSG:4326", f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84", always_xy=True)
    return shp_transform(tr.transform, zapsib).distance(Point(0.0, 0.0)) / 1000.0


def reference_block(fields: list[dict], zapsib: BaseGeometry) -> list[dict]:
    """Поля внешнего эталона: расстояние до равнины, ярус, уверенность, ядро на уровне t."""
    out = []
    for p in fields:
        if p["position"] != "external_reference":
            continue
        out.append({"id": p["id"], "tier": p["tier"], "cells": p["cells"], "confidence": p["confidence"],
                    "confidence_z_min": p.get("confidence_z_min"), "core_above_confidence_z": p.get("core_above_confidence_z"),
                    "distance_to_plain_km": round(distance_to_plain_km(p["lon"], p["lat"], zapsib), 1),
                    "artefact_flags": p.get("artefact_flags"), "attribution_basis": p.get("attribution_basis")})
    return out


def components(path: Path, z_min: float, min_cells: int, zapsib: BaseGeometry) -> list[dict]:
    """Поля до водораздела на растре устойчивости: центроид, положение, число ячеек."""
    with rasterio.open(path) as ds:
        wmax = ds.read(1).astype(float)
        tr, crs = ds.transform, ds.crs
    wmax[~np.isfinite(wmax)] = np.nan
    hit = ~np.isnan(wmax) & (wmax >= z_min)
    labels, n = ndimage.label(hit, structure=np.ones((3, 3), int))
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    out = []
    for lab, sl in enumerate(ndimage.find_objects(labels), start=1):
        sel = labels[sl] == lab
        cells = int(sel.sum())
        if cells < min_cells:
            continue
        rows, cols = np.nonzero(sel)
        x, y = tr * (cols.mean() + sl[1].start + 0.5, rows.mean() + sl[0].start + 0.5)
        lon, lat = to_ll.transform(x, y)
        lon, lat = round(lon, 4), round(lat, 4)
        out.append({"lon": lon, "lat": lat, "cells": cells, "position": position(lon, lat, zapsib)})
    assert n >= len(out)
    return out


def null_by_belt(gas: str, zapsib: BaseGeometry) -> dict:
    """Положительные и отрицательные поля по поясам и положению; сверка с отчётом нулевого контроля."""
    check = json.loads((CAT / f"null_control_{gas}_2019-2025_check.json").read_text(encoding="utf-8"))
    row = check["rows"][0]
    z_min, min_cells = row["threshold"]["z_min"], row["threshold"]["min_cells"]
    if row["threshold"]["zmed_min"] is not None:
        raise SystemExit(f"{gas}: в контроле задан фильтр медианы, упрощённая сегментация его не повторяет")
    res: dict = {"z_min": z_min, "min_cells": min_cells, "belts": {}}
    for sign, suffix in (("positive", ""), ("negative", "_neg")):
        comps = components(CAT / f"pers_{gas}_2019-2025{suffix}.tif", z_min, min_cells, zapsib)
        got = Counter(c["position"] for c in comps)
        want = {k: row[sign][k] for k in POSITIONS}
        if {k: got.get(k, 0) for k in POSITIONS} != want:
            raise SystemExit(f"{gas} {sign}: счёт полей {dict(got)} не равен отчёту контроля {want}")
        for c in comps:
            cell = res["belts"].setdefault(belt(c["lat"]), {s: {k: 0 for k in POSITIONS} for s in ("positive", "negative")})
            cell[sign][c["position"]] += 1
    return res


def windows_by_belt(gas: str, fields: list[dict]) -> dict:
    """Наблюдённые месяцы поля в году и число окон из трёх наблюдённых месяцев (n - 2, не меньше нуля) по поясам."""
    lat = {p["id"]: p["lat"] for p in fields}
    n_obs: dict = defaultdict(int)
    with (CAT / f"monthly_{gas}_2019-2025.csv").open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["level"] != "field":
                continue
            key = (r["id"], int(r["year"]))
            n_obs[key] += r["observed"] == "True"
    by_belt: dict = defaultdict(list)
    for (fid, _year), n in n_obs.items():
        by_belt[belt(lat[fid])].append(n)
    out = {}
    for _, _, name in LAT_BELTS:
        arr = np.array(by_belt.get(name, []))
        if not len(arr):
            continue
        win = np.clip(arr - 2, 0, None)
        out[name] = {"field_years": int(len(arr)), "months_median": float(np.median(arr)),
                     "windows_median": float(np.median(win)), "windows_p10": float(np.quantile(win, 0.1)),
                     "windows_p90": float(np.quantile(win, 0.9)), "share_zero_windows": float((win == 0).mean()),
                     "share_one_window": float((win == 1).mean())}
    return out


def crosstabs(fields: list[dict]) -> dict:
    """Перекрёстные счётчики каталога для текста статьи."""
    n = len(fields)
    city = Counter(p["attribution_basis"] for p in fields if p["source_type"] == "city")
    two = [p for p in fields if p["n_years_active"] == 2]
    obj = [p for p in fields if p["attribution_basis"] in OBJECT_BASES]
    type_pos: dict = defaultdict(lambda: {k: 0 for k in POSITIONS})
    for p in fields:
        type_pos[p["source_type"]][p["position"]] += 1
    pos_n = Counter(p["position"] for p in fields)
    pos_cells: Counter = Counter()
    for p in fields:
        pos_cells[p["position"]] += p["cells"]
    cells = sum(pos_cells.values())
    by_pos = {}
    for k in POSITIONS:
        sel = [p for p in fields if p["position"] == k]
        by_pos[k] = {"fields": len(sel), "cells": sum(p["cells"] for p in sel),
                     "area_km2": round(sum(p["area_km2"] for p in sel), 1),
                     "tier": dict(Counter(p["tier"] for p in sel)),
                     "confidence": dict(Counter(p["confidence"] for p in sel))}
    return {
        "by_position": by_pos,
        "n_fields": n,
        "city_by_basis": dict(city),
        "two_years": {"n": len(two), "by_tier": dict(Counter(p["tier"] for p in two)),
                      "unattributed": sum(p["source_type"] == "unattributed" for p in two),
                      "by_position": dict(Counter(p["position"] for p in two))},
        "object_attribution": {"n": len(obj), "share": len(obj) / n,
                               "by_position": {k: {"n": sum(p["position"] == k for p in obj), "of": pos_n[k]}
                                               for k in POSITIONS}},
        "type_by_position": {k: v for k, v in sorted(type_pos.items())},
        "buffer_share": {"fields": pos_n["buffer"] / n, "cells": pos_cells["buffer"] / cells,
                         "fields_n": pos_n["buffer"], "cells_n": pos_cells["buffer"], "cells_total": cells},
    }


def episodes_by_position(gas: str) -> dict:
    """Записи и события эпизодов по положению поля и ярусу приёмки.

    Событие отнесено к равнине, если хотя бы одна его запись принадлежит полю внутри равнины; событие в выборке
    без пожара и аэрозоля (`in_quota`), только если в ней все его записи (как в `episodes_build`)."""
    path = EPISODES / f"episodes_{gas}_2019-2025.csv"
    with path.open(encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["sign"] == "positive"]
    records = {k: dict(Counter(r["acceptance_tier"] for r in rows if r["position"] == k)) for k in POSITIONS}
    events: dict = defaultdict(list)
    for r in rows:
        events[r["event_id"]].append(r)
    out_events = {}
    for name, keep in (("all", lambda rs: True),
                       ("with_plain_field", lambda rs: any(r["position"] == "inside_region" for r in rs)),
                       ("reference_only", lambda rs: all(r["position"] == "external_reference" for r in rs))):
        sel = [rs for rs in events.values() if keep(rs)]
        out_events[name] = {
            "events": len(sel),
            "reliable": sum(any(r["acceptance_tier"] == "reliable" for r in rs) for rs in sel),
            "in_quota": sum(all(r["in_quota"] == "True" for r in rs) for rs in sel),
        }
    return {"records": len(rows), "records_by_position": records, "events": out_events, "sha256": sha256(path)}


def fmt(v: float, digits: int = 1) -> str:
    """Число с запятой как десятичным разделителем."""
    return f"{v:.{digits}f}".replace(".", ",")


def main() -> None:
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    plain_ease = shp_transform(TO_EASE, zapsib)
    result: dict = {
        "script": "src/py/v3/review_checks_v350.py", "script_version": SCRIPT_VERSION,
        "run_date": date.today().isoformat(),
        "plain_km2": plain_ease.area / 1e6, "domain_km2": plain_ease.buffer(BUFFER_KM * 1000.0).area / 1e6,
        "norilsk_distance_to_plain_km": round(distance_to_plain_km(*NORILSK, zapsib), 1),
        "norilsk_box": {"center": list(NORILSK), "half_deg": list(NORILSK_HALF)},
        "inputs": {"zapsib_boundary.geojson": sha256(ZAPSIB_GEOJSON)}, "gases": {},
    }
    for gas in GASES:
        fields, prov = load_fields(gas)
        for name in (f"sources_{gas}_2019-2025.geojson", f"monthly_{gas}_2019-2025.csv", f"pers_{gas}_2019-2025.tif",
                     f"pers_{gas}_2019-2025_neg.tif", f"null_control_{gas}_2019-2025_check.json"):
            result["inputs"][name] = sha256(CAT / name)
        result["gases"][gas] = {**prov, "reference_fields": reference_block(fields, zapsib),
                                "null_by_belt": null_by_belt(gas, zapsib), "windows_by_belt": windows_by_belt(gas, fields),
                                "crosstabs": crosstabs(fields), "episodes": episodes_by_position(gas)}
        result["inputs"][f"episodes_{gas}_2019-2025.csv"] = result["gases"][gas]["episodes"]["sha256"]
        print(f"{gas}: счёт полей контроля совпал с отчётом", flush=True)

    lines = [
        "# Точечные замеры по каталогу 3.5.0 для разбора рецензии (2026-12-03)",
        "",
        f"Скрипт `src/py/v3/review_checks_v350.py` {SCRIPT_VERSION}, прогон {result['run_date']}. Каталог и слои не менялись.",
        "",
        f"Площадь равнины {fmt(result['plain_km2'] / 1e6, 2)} млн км², области расчёта (равнина плюс {BUFFER_KM:g} км) "
        f"{fmt(result['domain_km2'] / 1e6, 2)} млн км² (EPSG:6931).",
        "",
        f"Норильск ({NORILSK[0]}° в. д., {NORILSK[1]}° с. ш.) удалён от границы равнины на "
        f"{fmt(result['norilsk_distance_to_plain_km'])} км, то есть лежит внутри буфера {BUFFER_KM:g} км; внешний эталон "
        f"выделен рамкой: долгота в пределах {NORILSK_HALF[0]}° и широта в пределах {NORILSK_HALF[1]}° от этой точки "
        "(`src/py/v3/catalog_build.py`, функция `position`).",
        "",
    ]
    for gas in GASES:
        g = result["gases"][gas]
        c = g["crosstabs"]
        lines += [
            f"## {gas}",
            "",
            f"`params_hash` `{str(g['params_hash'])[:8]}`, `catalog_hash` `{str(g['catalog_hash'])[:8]}`, `config_id` "
            f"`{g['config_id']}`, версия {g['algorithm_version']}.",
            "",
            "### Поля внешнего эталона",
            "",
            "| поле | ярус | ячеек | уверенность | уровень t | ядро на уровне t, ячеек | до равнины, км | основание | флаги |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for r in g["reference_fields"]:
            lines.append(f"| {r['id']} | {r['tier']} | {r['cells']} | {r['confidence']} | {r['confidence_z_min']} | "
                         f"{r['core_above_confidence_z']} | {fmt(r['distance_to_plain_km'])} | {r['attribution_basis']} | "
                         f"{r['artefact_flags'] or ''} |")
        nb = g["null_by_belt"]
        lines += ["", f"### Нулевой контроль по поясам (z_min {nb['z_min']:g}, не менее {nb['min_cells']} ячеек)", "",
                  "| пояс | равнина: положительных / отрицательных | буфер: положительных / отрицательных | "
                  "эталон: положительных / отрицательных |", "|---|---|---|---|"]
        for _, _, name in LAT_BELTS:
            b = nb["belts"].get(name)
            if b is None:
                continue
            lines.append("| " + name + " | " + " | ".join(
                f"{b['positive'][k]} / {b['negative'][k]}" for k in POSITIONS) + " |")
        lines += ["", "### Наблюдённые месяцы и окна в году по поясам (поле × год)", "",
                  "| пояс | поле-лет | наблюдённых месяцев, медиана | окон из трёх месяцев, медиана (10-90 %) | "
                  "доля поле-лет без окна | с одним окном |", "|---|---|---|---|---|---|"]
        for name, w in g["windows_by_belt"].items():
            lines.append(f"| {name} | {w['field_years']} | {w['months_median']:g} | {w['windows_median']:g} "
                         f"({w['windows_p10']:g}-{w['windows_p90']:g}) | {fmt(100 * w['share_zero_windows'])} % | "
                         f"{fmt(100 * w['share_one_window'])} % |")
        oa = c["object_attribution"]
        lines += [
            "", "### Перекрёстные счётчики", "",
            f"- тип «город» по основанию атрибуции: {c['city_by_basis']};",
            f"- полей ровно с двумя активными годами {c['two_years']['n']}: по ярусу {c['two_years']['by_tier']}, "
            f"неатрибутированных {c['two_years']['unattributed']}, по положению {c['two_years']['by_position']};",
            f"- объектная атрибуция (полигон, 15 км от пика, застройка; без смежности): {oa['n']} из {c['n_fields']} "
            f"({fmt(100 * oa['share'])} %); по положению: " + ", ".join(
                f"{POSITION_RU[k]} {v['n']} из {v['of']}" for k, v in oa["by_position"].items()) + ";",
            f"- в буфере {c['buffer_share']['fields_n']} полей ({fmt(100 * c['buffer_share']['fields'])} %) и "
            f"{c['buffer_share']['cells_n']} из {c['buffer_share']['cells_total']} ячеек "
            f"({fmt(100 * c['buffer_share']['cells'])} %).",
            "", "| тип | равнина | буфер | эталон |", "|---|---|---|---|",
        ]
        for t, v in c["type_by_position"].items():
            lines.append(f"| {t} | {v['inside_region']} | {v['buffer']} | {v['external_reference']} |")
        lines += ["", "| положение | полей | ячеек | площадь, км² | ярус | уверенность |", "|---|---|---|---|---|---|"]
        for k in POSITIONS:
            v = c["by_position"][k]
            lines.append(f"| {POSITION_RU[k]} | {v['fields']} | {v['cells']} | {fmt(v['area_km2'])} | {v['tier']} | "
                         f"{v['confidence']} |")
        ep = g["episodes"]
        lines += ["", "### Эпизоды по положению поля", "",
                  f"Записей {ep['records']}; по положению и ярусу приёмки: " + "; ".join(
                      f"{POSITION_RU[k]} {ep['records_by_position'][k]}" for k in POSITIONS) + ".", "",
                  "| события | всего | из них яруса «надёжные» | в выборке без пожара и аэрозоля |", "|---|---|---|---|"]
        for name, label in (("all", "все"), ("with_plain_field", "с записью у поля внутри равнины"),
                            ("reference_only", "только у полей эталона")):
            e = ep["events"][name]
            lines.append(f"| {label} | {e['events']} | {e['reliable']} | {e['in_quota']} |")
        lines.append("")
    lines += ["## Входы (sha256)", ""]
    lines += [f"- `{name}`: `{digest}`" for name, digest in result["inputs"].items()]
    (CAT / "review_checks_v350.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=1, allow_nan=False), encoding="utf-8")
    (CAT / "review_checks_v350.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("записано -> docs/v3/catalog_v350/review_checks_v350.md и .json", flush=True)


if __name__ == "__main__":
    main()
