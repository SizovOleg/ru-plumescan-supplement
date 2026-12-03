"""Совместная встречаемость полей NO₂ и SO₂ каталога 3.5.0 (каркас статьи 3.6).

Задача 2.9 change `openspec/changes/no2-so2-article-v3`; правило по решению архитектора 2026-12-01, п. 8
(`docs/DNA_v3_interview.md`): поля двух газов образуют пару, если их полигоны пересекаются (EPSG:6931) или
пики лежат не дальше 25 км (геодезическое расстояние, WGS84); контроль 50 км. Радиус тот же, что в
сопоставлении с внешними каталогами (`compare_reference_catalogs.py`, DEFAULT_RADII).

Скрипт ничего не пересчитывает в методике: читает готовые geojson каталога 3.5.0 (только уровень «поле»,
подъядра не считаются) и складывает счётчики по положению, ярусу и типу каждой стороны.

Справочный случайный уровень. Полей SO₂ много, и в буфере они покрывают большую долю площади, поэтому доля
полей NO₂ с парой сама по себе не говорит о связи газов. Для сравнения весь набор полей NO₂ сдвигается
жёстким переносом (расстояние 150-400 км, направление случайное, 200 повторов, затравка фиксирована) и считается
доля сдвинутых полей с парой среди тех, чей центроид остаётся в области расчёта. В сдвиге расстояние между пиками
меряется в плоскости EPSG:6931 (приближение для справочной величины), в основном счёте геодезически.

Входы: docs/v3/catalog_v350/sources_{NO2,SO2}_2019-2025.geojson, граница равнины
supplement/data/zapsib_boundary.geojson. Выход: docs/v3/catalog_v350/co_occurrence_v350.{md,json}.

Использование (без аргументов, GEE не нужен):
    PYTHONIOENCODING=utf-8 python src/py/v3/co_occurrence_v350.py
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import numpy as np
from pyproj import Geod, Transformer
from shapely import STRtree
from shapely.affinity import translate
from shapely.geometry import Point, shape
from shapely.ops import transform as shp_transform

SCRIPT_VERSION = "1.0"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
GASES = ("NO2", "SO2")
RADII_KM = (25.0, 50.0)  # основной радиус и контроль (решение 2026-12-01, п. 8)
BUFFER_KM = 300.0  # буфер области расчёта, как в catalog_build.py
SHIFT_KM = (150.0, 400.0)  # диапазон жёсткого сдвига для случайного уровня
N_SHIFTS = 200
SEED = 20261201
GEOD = Geod(ellps="WGS84")
TO_EASE = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
POSITIONS = ("inside_region", "buffer", "external_reference")
POSITION_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TIER_RU = {"catalogue": "каталог", "candidate": "кандидат"}


def sha256(path: Path) -> str:
    """sha256 файла для записи происхождения."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_fields(gas: str) -> list[dict]:
    """Поля газа (без подъядер) с геометрией в EPSG:6931 и пиком в градусах и в метрах проекции."""
    doc = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    out = []
    for feat in doc["features"]:
        p = feat["properties"]
        if p["level"] != "field":
            continue
        geom = shp_transform(TO_EASE, shape(feat["geometry"]))
        px, py = TO_EASE(p["peak_lon"], p["peak_lat"])
        out.append({
            "id": p["id"], "position": p["position"], "tier": p["tier"], "type": p["source_type"],
            "type_ru": p.get("source_type_ru") or p["source_type"], "name": p.get("object_name"),
            "peak_lon": p["peak_lon"], "peak_lat": p["peak_lat"], "peak_xy": (px, py), "geom": geom,
            "catalog_hash": p.get("catalog_hash"), "params_hash": p.get("params_hash"),
            "config_id": p.get("config_id"), "algorithm_version": p.get("algorithm_version"),
        })
    return out


def domain_ease():
    """Область расчёта (равнина плюс 300 км) в EPSG:6931."""
    geom = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    return shp_transform(TO_EASE, geom).buffer(BUFFER_KM * 1000.0)


def geod_km(a: dict, b: dict) -> float:
    """Геодезическое расстояние между пиками двух полей, км."""
    _, _, d = GEOD.inv(a["peak_lon"], a["peak_lat"], b["peak_lon"], b["peak_lat"])
    return d / 1000.0


def pairs(left: list[dict], right: list[dict], radius_km: float) -> list[tuple[int, int, str, float]]:
    """Пары (i, j, основание, расстояние пиков): основание «polygon» при пересечении, иначе «peak»."""
    tree = STRtree([f["geom"] for f in right])
    out = []
    for i, a in enumerate(left):
        hit = set(int(j) for j in tree.query(a["geom"], predicate="intersects"))
        # кандидаты по пикам: всё, что лежит в квадрате радиуса с запасом (проекция не изометрична)
        near = tree.query(Point(a["peak_xy"]).buffer(radius_km * 1000.0 * 1.5))
        for j in set(int(k) for k in near) | hit:
            b = right[j]
            d = geod_km(a, b)
            if j in hit:
                out.append((i, j, "polygon", d))
            elif d <= radius_km:
                out.append((i, j, "peak", d))
    return out


def side_counts(fields: list[dict], matched: set[int]) -> dict:
    """Поля стороны с парой и без по положению, ярусу и типу."""
    res: dict = {"total": len(fields), "matched": len(matched)}
    for key in ("position", "tier", "type"):
        tot: Counter = Counter(f[key] for f in fields)
        hit: Counter = Counter(fields[i][key] for i in matched)
        res[key] = {k: {"total": tot[k], "matched": hit[k]} for k in sorted(tot)}
    return res


def shifted_rate(moving: list[dict], fixed: list[dict], dom, radius_km: float) -> dict:
    """Справочный случайный уровень: доля сдвинутых полей одного газа с парой другого (сдвиг всего набора)."""
    rng = np.random.default_rng(SEED)
    tree = STRtree([f["geom"] for f in fixed])
    so2_xy = np.array([f["peak_xy"] for f in fixed])
    rates = []
    for _ in range(N_SHIFTS):
        dist = rng.uniform(*SHIFT_KM) * 1000.0
        ang = rng.uniform(0.0, 2.0 * math.pi)
        dx, dy = dist * math.cos(ang), dist * math.sin(ang)
        n_in = n_hit = 0
        for a in moving:
            g = translate(a["geom"], dx, dy)
            if not dom.contains(g.centroid):
                continue
            n_in += 1
            px, py = a["peak_xy"][0] + dx, a["peak_xy"][1] + dy
            if len(tree.query(g, predicate="intersects")):
                n_hit += 1
                continue
            d = np.hypot(so2_xy[:, 0] - px, so2_xy[:, 1] - py)
            if (d <= radius_km * 1000.0).any():
                n_hit += 1
        if n_in:
            rates.append(n_hit / n_in)
    arr = np.array(rates)
    return {"n_shifts": len(rates), "median": float(np.median(arr)), "p05": float(np.quantile(arr, 0.05)),
            "p95": float(np.quantile(arr, 0.95))}


def pct(k: int, n: int) -> str:
    """Доля в процентах с запятой."""
    return "-" if n == 0 else f"{100.0 * k / n:.1f}".replace(".", ",") + " %"


def fmt(share: float, unit: str = " %") -> str:
    """Доля (0-1) в процентах с одним знаком и запятой."""
    return f"{share * 100:.1f}".replace(".", ",") + unit


def table(side: dict, key: str, labels: dict | None = None) -> list[str]:
    """Строки таблицы «с парой / всего» по ключу."""
    rows = []
    for k, v in sorted(side[key].items(), key=lambda kv: -kv[1]["total"]):
        name = (labels or {}).get(k, k)
        rows.append(f"| {name} | {v['total']} | {v['matched']} | {pct(v['matched'], v['total'])} |")
    return rows


def main() -> None:
    fields = {g: load_fields(g) for g in GASES}
    dom = domain_ease()
    inputs = {f"sources_{g}_2019-2025.geojson": sha256(CAT / f"sources_{g}_2019-2025.geojson") for g in GASES}
    inputs["zapsib_boundary.geojson"] = sha256(ZAPSIB_GEOJSON)
    prov = {g: {k: fields[g][0][k] for k in ("params_hash", "config_id", "algorithm_version", "catalog_hash")}
            for g in GASES}
    type_ru = {}
    for g in GASES:
        for f in fields[g]:
            type_ru.setdefault(f["type"], f["type_ru"])

    result: dict = {"script_version": SCRIPT_VERSION, "date": date.today().isoformat(), "inputs_sha256": inputs,
                    "provenance": prov, "rule": "polygon intersection (EPSG:6931) or geodesic peak distance <= R",
                    "radii_km": list(RADII_KM), "by_radius": {}}
    for r in RADII_KM:
        pr = pairs(fields["NO2"], fields["SO2"], r)
        m_no2 = {i for i, _, _, _ in pr}
        m_so2 = {j for _, j, _, _ in pr}
        basis = Counter(b for _, _, b, _ in pr)
        partners: dict[str, list[str]] = defaultdict(list)
        for i, j, b, d in pr:
            partners[fields["NO2"][i]["id"]].append(f"{fields['SO2'][j]['id']} ({b}, {d:.1f} км)")
        result["by_radius"][str(int(r))] = {
            "pairs": len(pr), "pairs_by_basis": dict(basis),
            # пересечение крупных полей (Кузбасс, Норильск) даёт пары с далёкими пиками: счёт для оговорки
            "polygon_pairs_peak_gt_50km": sum(1 for _, _, b, d in pr if b == "polygon" and d > 50.0),
            "NO2": side_counts(fields["NO2"], m_no2), "SO2": side_counts(fields["SO2"], m_so2),
            "shifted_NO2_rate": shifted_rate(fields["NO2"], fields["SO2"], dom, r),
            "shifted_SO2_rate": shifted_rate(fields["SO2"], fields["NO2"], dom, r),
            "partners_of_NO2": dict(partners),
        }
    (CAT / "co_occurrence_v350.json").write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")

    lines = [
        "# Совместная встречаемость полей NO₂ и SO₂ (каталог 3.5.0)", "",
        f"Скрипт `src/py/v3/co_occurrence_v350.py` версии {SCRIPT_VERSION}, {result['date']}. Задача 2.9 change "
        "`no2-so2-article-v3`, правило по решению архитектора 2026-12-01, п. 8: пара полей двух газов, если полигоны "
        "пересекаются (EPSG:6931) или пики лежат не дальше R (геодезически); R = 25 км, контроль 50 км. Считаются только "
        "поля (подъядра нет). Сторона пары считается по своему газу: положение, ярус и тип поля NO₂ для строки NO₂, "
        "поля SO₂ для строки SO₂.", "",
        "Происхождение: " + "; ".join(
            f"{g} params_hash {prov[g]['params_hash'][:8]}…, catalog_hash {str(prov[g]['catalog_hash'])[:8]}…, "
            f"config_id {prov[g]['config_id']}, algorithm_version {prov[g]['algorithm_version']}" for g in GASES) + ".",
        "sha256 входов: " + "; ".join(f"`{k}` {v[:12]}…" for k, v in inputs.items()) + ".", "",
    ]
    for r in RADII_KM:
        res = result["by_radius"][str(int(r))]
        sh, sh2 = res["shifted_NO2_rate"], res["shifted_SO2_rate"]
        lines += [
            f"## R = {int(r)} км" + (" (основной)" if r == RADII_KM[0] else " (контроль)"), "",
            f"Пар полей: {res['pairs']} (по пересечению полигонов {res['pairs_by_basis'].get('polygon', 0)}, только по "
            f"пикам {res['pairs_by_basis'].get('peak', 0)}; пар по пересечению с пиками дальше 50 км "
            f"{res['polygon_pairs_peak_gt_50km']}, это пересечения крупных полей). Полей NO₂ с парой SO₂: "
            f"{res['NO2']['matched']} из "
            f"{res['NO2']['total']} ({pct(res['NO2']['matched'], res['NO2']['total'])}); полей SO₂ с парой NO₂: "
            f"{res['SO2']['matched']} из {res['SO2']['total']} ({pct(res['SO2']['matched'], res['SO2']['total'])}).", "",
            "Справочный случайный уровень (весь набор полей одного газа сдвинут на 150-400 км при неподвижном другом, "
            f"по {sh['n_shifts']} и {sh2['n_shifts']} повторов): доля полей NO₂ с парой SO₂ медиана "
            f"{fmt(sh['median'])}, 5-95 % {fmt(sh['p05'], '')}-{fmt(sh['p95'])}; доля полей SO₂ с парой NO₂ медиана "
            f"{fmt(sh2['median'])}, 5-95 % {fmt(sh2['p05'], '')}-{fmt(sh2['p95'])}.", "",
        ]
        for g in GASES:
            lines += [f"### {g}: по положению", "", "| положение | полей | с парой | доля |", "|---|---|---|---|"]
            lines += table(res[g], "position", POSITION_RU)
            lines += ["", f"### {g}: по ярусу", "", "| ярус | полей | с парой | доля |", "|---|---|---|---|"]
            lines += table(res[g], "tier", TIER_RU)
            lines += ["", f"### {g}: по типу", "", "| тип | полей | с парой | доля |", "|---|---|---|---|"]
            lines += table(res[g], "type", type_ru)
            lines.append("")
    lines += ["Пары по полям NO₂ (id поля SO₂, основание, расстояние пиков) в `co_occurrence_v350.json`, член "
              "`by_radius.<R>.partners_of_NO2`.", ""]
    (CAT / "co_occurrence_v350.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
