"""Случайное ожидание совпадений внешних каталогов с полями каталога 3.5.0.

Задача 3.3 change `openspec/changes/no2-so2-article-v3` (разбор рецензии Carbon 2026-12-03, замечание 2): критерий
«найден» сопоставления с внешними каталогами (`compare_reference_catalogs.py`) принимает точку внешнего источника,
если она лежит внутри полигона поля либо центроид или пик поля находится не дальше 25 км. Поля NO₂ занимают около
290 тыс. км², поэтому часть попаданий возможна случайно. Здесь считается справочный случайный уровень тем же
приёмом, что в совместной встречаемости газов (`co_occurrence_v350.py`): весь набор внешних источников сдвигается
жёстким переносом (расстояние 150-400 км, направление случайное, затравка фиксирована), и среди сдвинутых точек,
оставшихся в области расчёта, считается доля удовлетворяющих критерию. Жёсткий перенос сохраняет взаимное
расположение источников (их скопления на юге области), а сдвиг на 150-400 км оставляет набор в той же широтной
зоне.

Скрипт ничего не пересчитывает в методике: читает готовые geojson каталога 3.5.0 (только уровень «поле») и точки
внешних каталогов из `reference_comparison.json` (те же 38 и 24 источника в области расчёта). При нулевом сдвиге
счёт обязан совпасть с отчётом сопоставления, иначе отказ.

Меры:
    polygon   точка внутри полигона поля;
    near25    центроид или пик поля не дальше 25 км (геодезически, WGS84);
    found     polygon или near25 (критерий «найден» отчёта сопоставления).
Дополнительно считается площадь зоны приёмки: объединение полигонов полей и объединение полигонов с кругами 25 км
вокруг центроидов и пиков (в плоскости EPSG:6931, проекция равновеликая), в пределах области расчёта.

Сравнение идёт с внешним каталогом как с результатом другого метода, а не с истинным распределением источников
(vs reference, не vs ground truth).

Входы: docs/v3/catalog_v350/sources_{NO2,SO2}_2019-2025.geojson, docs/v3/catalog_v350/reference_comparison.json,
supplement/data/zapsib_boundary.geojson. Выход: docs/v3/catalog_v350/reference_chance_v350.{md,json}.

Использование (без аргументов, GEE не нужен):
    PYTHONIOENCODING=utf-8 python src/py/v3/reference_chance_v350.py
"""

from __future__ import annotations

import hashlib
import json
import math
from datetime import date
from pathlib import Path

import numpy as np
from pyproj import Geod, Transformer
from shapely import STRtree
from shapely.geometry import Point, shape
from shapely.geometry.base import BaseGeometry
from shapely.ops import transform as shp_transform
from shapely.ops import unary_union

SCRIPT_VERSION = "1.0"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
REFERENCE_JSON = CAT / "reference_comparison.json"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
GASES = ("NO2", "SO2")
REFERENCE_NAME = {"NO2": "Beirle et al., 2023 (NOx)", "SO2": "Fioletov et al., 2023 (SO2)"}
RADIUS_KM = 25.0  # основной радиус сопоставления (`compare_reference_catalogs.py`, DEFAULT_RADII)
BUFFER_KM = 300.0  # буфер области расчёта, как в catalog_build.py
SHIFT_KM = (150.0, 400.0)  # диапазон жёсткого сдвига, как в co_occurrence_v350.py
N_SHIFTS = 1000
SEED = 20261203
GEOD = Geod(ellps="WGS84")
TO_EASE = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
FROM_EASE = Transformer.from_crs("EPSG:6931", "EPSG:4326", always_xy=True).transform
MEASURES = ("polygon", "near25", "found")
MEASURE_RU = {"polygon": "точка внутри полигона поля", "near25": "центроид или пик поля не дальше 25 км",
              "found": "найден (полигон или 25 км)"}
OBSERVED_KEYS = {"polygon": "hit_polygon", "near25": "hit_25km", "found": "hit_any"}


def sha256(path: Path) -> str:
    """sha256 файла для записи происхождения."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_fields(gas: str) -> dict:
    """Поля газа (без подъядер): полигоны в EPSG:6931, центроиды и пики в градусах, происхождение каталога."""
    doc = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    geoms: list[BaseGeometry] = []
    anchors_lon: list[float] = []
    anchors_lat: list[float] = []
    prov: dict = {}
    for feat in doc["features"]:
        p = feat["properties"]
        if p["level"] != "field":
            continue
        geoms.append(shp_transform(TO_EASE, shape(feat["geometry"])))
        anchors_lon += [p["lon"], p["peak_lon"]]
        anchors_lat += [p["lat"], p["peak_lat"]]
        if not prov:
            prov = {k: p.get(k) for k in ("params_hash", "catalog_hash", "config_id", "algorithm_version", "run_id")}
    return {"geoms": geoms, "tree": STRtree(geoms), "anchors_lon": np.array(anchors_lon),
            "anchors_lat": np.array(anchors_lat), "n_fields": len(geoms), "provenance": prov}


def load_refs(gas: str, doc: dict) -> dict:
    """Точки внешнего каталога в области расчёта и счёт отчёта сопоставления (для сверки нулевого сдвига)."""
    g = doc["gases"][gas]
    refs = g["refs"]
    xy = np.array([TO_EASE(r["lon"], r["lat"]) for r in refs])
    observed = {m: int(g["recall_total"][OBSERVED_KEYS[m]]) for m in MEASURES}
    return {"xy": xy, "n": len(refs), "observed": observed, "reference_sha256": g["reference"]["sha256"]}


def domain_ease() -> tuple[BaseGeometry, BaseGeometry]:
    """Равнина и область расчёта (равнина плюс 300 км) в EPSG:6931."""
    geom = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    plain = shp_transform(TO_EASE, geom)
    return plain, plain.buffer(BUFFER_KM * 1000.0)


def hits(xy: np.ndarray, fields: dict) -> dict:
    """Число точек по каждой мере для набора точек в EPSG:6931."""
    lon, lat = FROM_EASE(xy[:, 0], xy[:, 1])
    n_poly = n_near = n_found = 0
    for i in range(len(xy)):
        inside = len(fields["tree"].query(Point(xy[i, 0], xy[i, 1]), predicate="intersects")) > 0
        k = len(fields["anchors_lon"])
        _, _, d = GEOD.inv(np.full(k, lon[i]), np.full(k, lat[i]), fields["anchors_lon"], fields["anchors_lat"])
        near = bool((np.asarray(d) <= RADIUS_KM * 1000.0).any())
        n_poly += inside
        n_near += near
        n_found += inside or near
    return {"polygon": n_poly, "near25": n_near, "found": n_found}


def shifted(refs: dict, fields: dict, dom: BaseGeometry) -> dict:
    """Случайный уровень: доли сдвинутых точек, остающихся в области расчёта, по каждой мере."""
    rng = np.random.default_rng(SEED)
    rates: dict = {m: [] for m in MEASURES}
    kept: list[int] = []
    for _ in range(N_SHIFTS):
        dist = rng.uniform(*SHIFT_KM) * 1000.0
        ang = rng.uniform(0.0, 2.0 * math.pi)
        xy = refs["xy"] + np.array([dist * math.cos(ang), dist * math.sin(ang)])
        keep = np.array([dom.contains(Point(x, y)) for x, y in xy])
        if not keep.any():
            continue
        kept.append(int(keep.sum()))
        h = hits(xy[keep], fields)
        for m in MEASURES:
            rates[m].append(h[m] / int(keep.sum()))
    out: dict = {"n_shifts": len(kept), "points_in_domain_median": float(np.median(kept)),
                 "points_in_domain_min": int(min(kept))}
    for m in MEASURES:
        arr = np.array(rates[m])
        obs = refs["observed"][m] / refs["n"]
        out[m] = {"mean": float(arr.mean()), "median": float(np.median(arr)), "p05": float(np.quantile(arr, 0.05)),
                  "p95": float(np.quantile(arr, 0.95)), "max": float(arr.max()),
                  "share_shifts_ge_observed": float((arr >= obs - 1e-12).mean())}
    return out


def acceptance_area(fields: dict, dom: BaseGeometry) -> dict:
    """Площадь зоны приёмки в области расчёта: полигоны полей и полигоны с кругами 25 км у центроидов и пиков."""
    polys = unary_union(fields["geoms"]).intersection(dom)
    ax, ay = TO_EASE(fields["anchors_lon"], fields["anchors_lat"])
    circles = unary_union([Point(x, y).buffer(RADIUS_KM * 1000.0) for x, y in zip(ax, ay)])
    zone = unary_union([polys, circles]).intersection(dom)
    return {"polygons_km2": polys.area / 1e6, "zone_km2": zone.area / 1e6}


def fmt(v: float, digits: int = 1) -> str:
    """Число с запятой как десятичным разделителем."""
    return f"{v:.{digits}f}".replace(".", ",")


def main() -> None:
    ref_doc = json.loads(REFERENCE_JSON.read_text(encoding="utf-8"))
    plain, dom = domain_ease()
    dom_km2, plain_km2 = dom.area / 1e6, plain.area / 1e6
    result: dict = {
        "script": "src/py/v3/reference_chance_v350.py", "script_version": SCRIPT_VERSION,
        "run_date": date.today().isoformat(), "baseline": "vs reference, не vs ground truth",
        "radius_km": RADIUS_KM, "buffer_km": BUFFER_KM, "shift_km": list(SHIFT_KM), "n_shifts": N_SHIFTS,
        "seed": SEED, "domain_km2": dom_km2, "plain_km2": plain_km2,
        "inputs": {"reference_comparison.json": sha256(REFERENCE_JSON),
                   "zapsib_boundary.geojson": sha256(ZAPSIB_GEOJSON)},
        "gases": {},
    }
    for gas in GASES:
        path = CAT / f"sources_{gas}_2019-2025.geojson"
        result["inputs"][path.name] = sha256(path)
        fields = load_fields(gas)
        refs = load_refs(gas, ref_doc)
        zero = hits(refs["xy"], fields)
        if zero != refs["observed"]:
            raise SystemExit(f"{gas}: счёт при нулевом сдвиге {zero} не равен отчёту сопоставления {refs['observed']}")
        area = acceptance_area(fields, dom)
        result["gases"][gas] = {
            "reference": REFERENCE_NAME[gas], "reference_sha256": refs["reference_sha256"],
            "n_refs_domain": refs["n"], "n_fields": fields["n_fields"], "observed": refs["observed"],
            "shifted": shifted(refs, fields, dom), "area": area,
            "area_share_domain": {k: v / dom_km2 for k, v in area.items()}, **fields["provenance"],
        }
        print(f"{gas}: нулевой сдвиг совпал с отчётом сопоставления {zero}", flush=True)

    lines = [
        "# Случайное ожидание совпадений внешних каталогов с полями каталога 3.5.0",
        "",
        f"Скрипт `src/py/v3/reference_chance_v350.py` {SCRIPT_VERSION}, прогон {result['run_date']}. Сравнение с внешним "
        "каталогом как с результатом другого метода, а не с истинным распределением источников.",
        "",
        f"Метод: набор внешних источников в области расчёта сдвигается жёстким переносом на {SHIFT_KM[0]:g}-"
        f"{SHIFT_KM[1]:g} км в случайном направлении ({N_SHIFTS} сдвигов, затравка {SEED}); среди сдвинутых точек, "
        "оставшихся в области расчёта, считается доля удовлетворяющих мере. При нулевом сдвиге счёт совпал с "
        "`reference_comparison.json`.",
        "",
        f"Область расчёта (равнина плюс {BUFFER_KM:g} км) {fmt(dom_km2 / 1e6, 2)} млн км², равнина "
        f"{fmt(plain_km2 / 1e6, 2)} млн км² (EPSG:6931).",
        "",
    ]
    for gas in GASES:
        g = result["gases"][gas]
        s = g["shifted"]
        lines += [
            f"## {gas}: {g['reference']}",
            "",
            f"Источников в области расчёта {g['n_refs_domain']}, полей {g['n_fields']}; `params_hash` "
            f"`{str(g['params_hash'])[:8]}`, `catalog_hash` `{str(g['catalog_hash'])[:8]}`, `config_id` "
            f"`{g['config_id']}`, версия {g['algorithm_version']}.",
            "",
            f"Площадь полигонов полей в области расчёта {fmt(g['area']['polygons_km2'] / 1e3)} тыс. км² "
            f"({fmt(100 * g['area_share_domain']['polygons_km2'])} % области), зоны приёмки (полигоны и круги "
            f"{RADIUS_KM:g} км у центроидов и пиков) {fmt(g['area']['zone_km2'] / 1e3)} тыс. км² "
            f"({fmt(100 * g['area_share_domain']['zone_km2'])} %).",
            "",
            f"Сдвигов с точками в области {s['n_shifts']}; точек в области после сдвига: медиана "
            f"{s['points_in_domain_median']:g}, минимум {s['points_in_domain_min']}.",
            "",
            "| мера | наблюдено | случайный уровень: среднее | медиана | 5-95 % | в пересчёте на число источников "
            "(среднее; 5-95 %) | доля сдвигов не ниже наблюдённого |",
            "|---|---|---|---|---|---|---|",
        ]
        n = g["n_refs_domain"]
        for m in MEASURES:
            r = s[m]
            lines.append(
                f"| {MEASURE_RU[m]} | {g['observed'][m]} из {n} ({fmt(100 * g['observed'][m] / n)} %) | "
                f"{fmt(100 * r['mean'])} % | {fmt(100 * r['median'])} % | {fmt(100 * r['p05'])}-{fmt(100 * r['p95'])} % | "
                f"{fmt(r['mean'] * n)} ({fmt(r['p05'] * n)}-{fmt(r['p95'] * n)}) | {fmt(100 * r['share_shifts_ge_observed'])} % |")
        lines.append("")
    lines += [
        "## Оговорки",
        "",
        "- Случайный уровень справочный: сдвиг сохраняет взаимное расположение источников, но не их привязку к "
        "городам и промышленным узлам; это не проверка значимости отдельного совпадения.",
        "- Расстояние сдвига задано в плоскости EPSG:6931 (искажение длин в области расчёта до нескольких процентов); "
        "расстояние до центроидов и пиков геодезическое.",
        "- Точки, вышедшие при сдвиге за область расчёта, не учитываются; доля считается от оставшихся.",
        "",
        "## Входы (sha256)",
        "",
    ]
    lines += [f"- `{name}`: `{digest}`" for name, digest in result["inputs"].items()]
    (CAT / "reference_chance_v350.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=1, allow_nan=False), encoding="utf-8")
    (CAT / "reference_chance_v350.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("записано -> docs/v3/catalog_v350/reference_chance_v350.md и .json", flush=True)


if __name__ == "__main__":
    main()
