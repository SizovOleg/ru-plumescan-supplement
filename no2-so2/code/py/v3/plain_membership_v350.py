"""Принадлежность полей каталога 3.5.0 Западно-Сибирской равнине по доле площади (правило статьи 2026-12-05).

Задача 3.8 change `openspec/changes/no2-so2-article-v3`; решение автора 2026-12-05, п. 6 записи того же дня в
`docs/DNA_v3_interview.md`: поле относится к равнине, если внутри неё лежит не менее трети его площади;
акватория Обской губы считается равниной. Правило заменяет в результатах и обсуждении статьи отнесение по
центроиду (`position = inside_region`), при котором крупные пограничные поля (Новосибирск, Рефтинская ГРЭС,
Сабетта) попадали в буфер.

Каталог не меняется: признак `position` в файлах 3.5.0 и в ассетах остаётся прежним. Скрипт читает готовые
полигоны полей и пишет отдельную производную таблицу принадлежности.

Правило:
    равнина с акваторией = полигон равнины (`supplement/data/zapsib_boundary.geojson`) плюс акватория губы;
    поле относится к равнине, если площадь пересечения его полигона с равниной и акваторией составляет не менее
    `SHARE_MIN` площади полигона (площади в равновеликой проекции EPSG:6931);
    остальные поля сохраняют класс каталога (буфер либо внешний эталон).

Акватория губы (толкование исполнителя, записано в журнале решений): Обская губа вместе с Тазовской. Контур
строится от самой границы равнины, чтобы не оставлять щелей у берега: морфологическое замыкание полигона
равнины (буфер наружу и обратно на `CLOSING_KM`) заполняет заливы уже `2 * CLOSING_KM`; из заполненного берётся
связная часть, содержащая точку `BAY_SEED` в Обской губе. Гыданская губа и Енисейский залив в неё не входят
(отдельные части). Чувствительность к радиусу замыкания и к порогу доли приводится в отчёте.

Входы: docs/v3/catalog_v350/sources_{gas}_2019-2025.geojson; supplement/data/zapsib_boundary.geojson.
Выходы: docs/v3/catalog_v350/plain_membership_v350.json, .csv и .md; plain_ob_bay_water_v350.geojson.

Использование (без аргументов, GEE не нужен):
    PYTHONIOENCODING=utf-8 python src/py/v3/plain_membership_v350.py
"""

from __future__ import annotations

import csv
import json
import sys
from datetime import date
from pathlib import Path
from typing import Any

from pyproj import Transformer
from shapely.geometry import Point, box, mapping, shape
from shapely.ops import transform as shp_transform
from shapely.prepared import prep

sys.path.insert(0, str(Path(__file__).resolve().parent))
import article_numbers_v350 as an  # noqa: E402
import co_occurrence_v350 as co  # noqa: E402

SCRIPT_VERSION = "1.0"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
OUT_JSON = CAT / "plain_membership_v350.json"
OUT_CSV = CAT / "plain_membership_v350.csv"
OUT_MD = CAT / "plain_membership_v350.md"
OUT_BAY = CAT / "plain_ob_bay_water_v350.geojson"
GASES = ("NO2", "SO2")
INSIDE = "inside_region"
SHARE_MIN = 1.0 / 3.0  # порог доли площади (решение автора 2026-12-05)
SHARE_SENSITIVITY = (0.20, 0.25, 0.30, 1.0 / 3.0, 0.40, 0.50)
CLOSING_KM = 40.0  # радиус замыкания: заполняет заливы уже 80 км
CLOSING_SENSITIVITY_KM = (30.0, 40.0, 50.0)
BAY_WINDOW = (66.0, 65.5, 82.0, 74.0)  # окно построения акватории, градусы (запад, юг, восток, север)
BAY_WINDOW_MARGIN_KM = 200.0
BAY_SEED = (73.0, 69.0)  # точка в средней части Обской губы, градусы
FROM_EASE = Transformer.from_crs("EPSG:6931", "EPSG:4326", always_xy=True).transform
CLASS_RU = {"plain": "равнина", "buffer": "буфер", "external_reference": "эталон"}


def fail(msg: str) -> None:
    """Останов с сообщением: расхождение самопроверки или входов."""
    raise SystemExit(f"plain_membership_v350: {msg}")


def load_plain_ease() -> Any:
    """Полигон равнины в EPSG:6931."""
    doc = json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))
    return shp_transform(co.TO_EASE, shape(doc["features"][0]["geometry"]))


def ob_bay_water(plain_ease: Any, closing_km: float = CLOSING_KM) -> Any:
    """Акватория Обской губы с Тазовской в EPSG:6931: связная часть замыкания полигона равнины с точкой BAY_SEED."""
    window = shp_transform(co.TO_EASE, box(*BAY_WINDOW).segmentize(0.1))
    local = plain_ease.intersection(window.buffer(BAY_WINDOW_MARGIN_KM * 1000.0))
    r = closing_km * 1000.0
    filled = local.buffer(r).buffer(-r).difference(local).intersection(window)
    seed = Point(*co.TO_EASE(*BAY_SEED))
    parts = [g for g in getattr(filled, "geoms", [filled]) if g.geom_type == "Polygon" and g.contains(seed)]
    if len(parts) != 1:
        fail(f"акватория губы: частей с затравкой {len(parts)} при замыкании {closing_km} км")
    return parts[0]


def plain_with_bay(plain_ease: Any | None = None, closing_km: float = CLOSING_KM) -> Any:
    """Равнина вместе с акваторией губы в EPSG:6931."""
    plain_ease = load_plain_ease() if plain_ease is None else plain_ease
    return plain_ease.union(ob_bay_water(plain_ease, closing_km))


def area_share(geom: Any, region: Any, region_prep: Any | None = None) -> float:
    """Доля площади полигона (EPSG:6931), лежащая внутри области."""
    region_prep = prep(region) if region_prep is None else region_prep
    if region_prep.contains(geom):
        return 1.0
    if not region_prep.intersects(geom):
        return 0.0
    return geom.intersection(region).area / geom.area


def article_class(share: float, position: str, share_min: float = SHARE_MIN) -> str:
    """Класс поля в статье: равнина по доле площади, иначе класс каталога (буфер или эталон)."""
    if share >= share_min:
        return "plain"
    return "external_reference" if position == "external_reference" else "buffer"


def membership_rows(gas: str, plain_ease: Any, region: Any) -> list[dict]:
    """Строки таблицы принадлежности для полей газа (без подъядер)."""
    props = {f["properties"]["id"]: f["properties"] for f in json.loads(
        (CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))["features"]}
    region_prep, plain_prep = prep(region), prep(plain_ease)
    rows = []
    for f in co.load_fields(gas):
        p = props[f["id"]]
        share = area_share(f["geom"], region, region_prep)
        share_land = area_share(f["geom"], plain_ease, plain_prep)
        rows.append({
            "id": f["id"], "gas": gas, "name": an.dash(f["name"] or ""), "tier": f["tier"], "type": f["type"],
            "cells": p["cells"], "area_km2": round(p["area_km2"], 1), "position_catalog": f["position"],
            "centroid_inside_plain": plain_prep.contains(f["geom"].centroid),
            "peak_inside_plain": plain_prep.contains(Point(*f["peak_xy"])),
            "share_plain": round(share_land, 4), "share_plain_with_bay": round(share, 4),
            "class_article": article_class(share, f["position"]),
            "artefact_flags": list(p.get("artefact_flags") or []),
        })
    return rows


def load_membership() -> dict:
    """Готовая таблица принадлежности: {газ: {id поля: строка}}; для скриптов чисел и рисунков."""
    doc = json.loads(OUT_JSON.read_text(encoding="utf-8"))
    return {gas: {r["id"]: r for r in doc["gases"][gas]["rows"]} for gas in GASES}


def plain_ids(gas: str) -> set[str]:
    """Идентификаторы полей газа, отнесённых к равнине по правилу статьи."""
    return {i for i, r in load_membership()[gas].items() if r["class_article"] == "plain"}


def pct(x: float) -> str:
    """Доля в процентах с одним знаком и запятой."""
    return an.num(100.0 * x) + " %"


def main() -> None:
    plain_ease = load_plain_ease()
    bay = ob_bay_water(plain_ease)
    region = plain_ease.union(bay)
    bay_ll = shp_transform(FROM_EASE, bay)
    bay_sens = {str(int(k)): round(ob_bay_water(plain_ease, k).area / 1e6) for k in CLOSING_SENSITIVITY_KM}
    regions_sens = {k: plain_ease.union(ob_bay_water(plain_ease, k)) for k in CLOSING_SENSITIVITY_KM}

    result: dict = {
        "script_version": SCRIPT_VERSION, "date": date.today().isoformat(),
        "decision": "docs/DNA_v3_interview.md, запись 2026-12-05, п. 6",
        "rule": {"share_min": round(SHARE_MIN, 6), "projection": "EPSG:6931",
                 "region": "West Siberian Plain polygon plus the water area of the Ob Bay with the Taz Bay",
                 "bay": {"closing_km": CLOSING_KM, "window_deg": list(BAY_WINDOW), "seed_deg": list(BAY_SEED),
                         "area_km2": round(bay.area / 1e6), "area_km2_by_closing_km": bay_sens}},
        "plain_area_km2": round(plain_ease.area / 1e6),
        "inputs_sha256": {"zapsib_boundary.geojson": an.sha256(ZAPSIB_GEOJSON)}, "provenance": {}, "gases": {}}
    lines = [
        "# Каталог 3.5.0: принадлежность полей равнине по доле площади", "",
        f"Скрипт `src/py/v3/plain_membership_v350.py` версии {SCRIPT_VERSION}, {result['date']}. Задача 3.8 change "
        "`no2-so2-article-v3`, решение автора 2026-12-05: поле относится к равнине, если внутри неё лежит не менее "
        "трети его площади; акватория Обской губы считается равниной. Каталог не менялся: признак `position` "
        "(отнесение по центроиду) в данных остаётся, эта таблица производная.", "",
        "## Правило", "",
        f"Площади считаются в EPSG:6931. Равнина: полигон `supplement/data/zapsib_boundary.geojson` "
        f"({an.num(plain_ease.area / 1e12, 3)} млн км² в этой проекции) и акватория Обской губы с Тазовской "
        f"({an.num(bay.area / 1e9, 1)} тыс. км²). Акватория построена от границы равнины: замыкание полигона с "
        f"радиусом {an.num(CLOSING_KM, 0)} км, связная часть с точкой {BAY_SEED[0]}° в. д., {BAY_SEED[1]}° с. ш.; при "
        "радиусах " + ", ".join(f"{k} км {an.num(v / 1000, 1)} тыс. км²" for k, v in bay_sens.items())
        + f". Поле относится к равнине при доле площади не менее {an.num(SHARE_MIN, 3)}; прочие поля сохраняют класс "
        "каталога (буфер или внешний эталон).", ""]

    csv_rows: list[dict] = []
    for gas in GASES:
        gj = CAT / f"sources_{gas}_2019-2025.geojson"
        result["inputs_sha256"][gj.name] = an.sha256(gj)
        rows = membership_rows(gas, plain_ease, region)
        csv_rows += rows
        fields = co.load_fields(gas)
        result["provenance"][gas] = {k: fields[0].get(k) for k in ("params_hash", "config_id", "algorithm_version",
                                                                    "catalog_hash")}
        # самопроверка: признак каталога совпадает с положением центроида
        wrong = [r["id"] for r in rows if r["centroid_inside_plain"] != (r["position_catalog"] == INSIDE)]
        if wrong:
            fail(f"{gas}: признак position расходится с положением центроида у {wrong[:5]}")
        plain = [r for r in rows if r["class_article"] == "plain"]
        old = [r for r in rows if r["position_catalog"] == INSIDE]
        added = sorted((r for r in plain if r["position_catalog"] != INSIDE), key=lambda r: -r["cells"])
        dropped = [r for r in old if r["class_article"] != "plain"]
        crossing = sorted((r for r in plain if r["share_plain_with_bay"] < 0.9995), key=lambda r: r["share_plain_with_bay"])
        left_out = sorted((r for r in rows if r["class_article"] != "plain" and r["share_plain_with_bay"] > 0),
                          key=lambda r: -r["share_plain_with_bay"])
        by_bay = [r for r in added if r["share_plain"] < SHARE_MIN]
        sens_share = {f"{t:.3f}": sum(r["share_plain_with_bay"] >= round(t, 4) for r in rows)
                      for t in SHARE_SENSITIVITY}
        geoms = {f["id"]: f["geom"] for f in fields}
        sens_closing = {}
        for k, reg in regions_sens.items():
            reg_prep = prep(reg)
            sens_closing[str(int(k))] = sum(area_share(geoms[r["id"]], reg, reg_prep) >= SHARE_MIN for r in rows)
        g = {"fields": len(rows), "plain": len(plain), "plain_by_centroid": len(old),
             "plain_cells": sum(r["cells"] for r in plain), "plain_cells_by_centroid": sum(r["cells"] for r in old),
             "added": [r["id"] for r in added], "added_cells": sum(r["cells"] for r in added),
             "added_by_bay_only": [r["id"] for r in by_bay], "dropped": [r["id"] for r in dropped],
             "plain_crossing_boundary": len(crossing), "left_out_touching": len(left_out),
             "plain_by_share_min": sens_share, "plain_by_closing_km": sens_closing,
             "min_share_among_plain": min(r["share_plain_with_bay"] for r in plain),
             "max_share_among_left_out": max((r["share_plain_with_bay"] for r in left_out), default=0.0),
             "rows": rows}
        result["gases"][gas] = g

        head = ["id", "имя", "размер", "тип", "ячеек", "доля в равнине", "доля с акваторией", "центроид внутри",
                "пик внутри", "класс каталога", "флаги"]

        def row(r: dict) -> list[object]:
            return [r["id"], r["name"], r["tier"], r["type"], r["cells"], pct(r["share_plain"]),
                    pct(r["share_plain_with_bay"]), "да" if r["centroid_inside_plain"] else "нет",
                    "да" if r["peak_inside_plain"] else "нет", an.POS_RU[r["position_catalog"]],
                    ", ".join(r["artefact_flags"]) or "нет"]

        lines += [
            f"## {gas}", "",
            f"Полей {len(rows)}. По центроиду к равнине относилось {len(old)} ({g['plain_cells_by_centroid']} ячеек), по "
            f"доле площади относится {len(plain)} ({g['plain_cells']} ячеек): добавлено {len(added)} "
            f"({g['added_cells']} ячеек), исключено {len(dropped)}. Из добавленных {len(by_bay)} проходят порог только "
            f"с акваторией губы. Наименьшая доля среди полей равнины {pct(g['min_share_among_plain'])}, наибольшая "
            f"среди оставшихся вне её {pct(g['max_share_among_left_out'])}.", "",
            "Чувствительность к порогу доли (число полей равнины): "
            + "; ".join(f"{an.num(float(t), 2)}: {n}" for t, n in sens_share.items()) + ". К радиусу замыкания: "
            + "; ".join(f"{k} км: {n}" for k, n in sens_closing.items()) + ".", "",
            "Добавленные поля (по центроиду были в буфере):", "", an.table(head, [row(r) for r in added]), "",
            "Поля равнины, полигон которых выходит за её границу:", "", an.table(head, [row(r) for r in crossing]), "",
            "Поля вне равнины, полигон которых её задевает:", "", an.table(head, [row(r) for r in left_out]), ""]

    lines += ["## Происхождение", "",
              an.table(["газ", "config_id", "params_hash", "algorithm_version", "catalog_hash"],
                       [[g_, p["config_id"], p["params_hash"], p["algorithm_version"], p["catalog_hash"]]
                        for g_, p in result["provenance"].items()]), "",
              "sha256 входов:", ""] + [f"- `{k}`: `{v}`" for k, v in sorted(result["inputs_sha256"].items())] + [""]

    OUT_JSON.write_text(an.dash(json.dumps(result, ensure_ascii=False, indent=1)) + "\n", encoding="utf-8",
                        newline="\n")
    OUT_MD.write_text(an.dash("\n".join(lines)), encoding="utf-8", newline="\n")
    with open(OUT_CSV, "w", encoding="utf-8", newline="") as fh:
        cols = ["id", "gas", "name", "tier", "type", "cells", "area_km2", "position_catalog", "centroid_inside_plain",
                "peak_inside_plain", "share_plain", "share_plain_with_bay", "class_article", "artefact_flags"]
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in csv_rows:
            w.writerow({**r, "artefact_flags": ";".join(r["artefact_flags"])})
    bay_doc = {"type": "FeatureCollection", "name": "plain_ob_bay_water_v350", "features": [{
        "type": "Feature",
        "properties": {"name": "Ob Bay with Taz Bay water area", "name_ru": "Акватория Обской губы с Тазовской",
                       "closing_km": CLOSING_KM, "area_km2": round(bay.area / 1e6),
                       "provenance_ru": "Построено скриптом plain_membership_v350.py замыканием полигона равнины",
                       "script_version": SCRIPT_VERSION},
        "geometry": json.loads(json.dumps(mapping(bay_ll), default=float))}]}
    OUT_BAY.write_text(json.dumps(bay_doc, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(f"готово: {OUT_MD.name} ({len(lines)} строк), {OUT_JSON.name}, {OUT_CSV.name}, {OUT_BAY.name}")
    for gas in GASES:
        g = result["gases"][gas]
        print(f"{gas}: равнина {g['plain_by_centroid']} -> {g['plain']}, добавлено {g['added']}, исключено {g['dropped']}")


if __name__ == "__main__":
    main()
