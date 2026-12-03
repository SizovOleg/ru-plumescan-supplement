"""Появившиеся и исчезнувшие поля каталога 3.5.0 по годам активности (каркас статьи 3.5, DNA v3 §10).

Задача 2.10 change `openspec/changes/no2-so2-article-v3`; правило по решению архитектора 2026-12-01, п. 11
(`docs/DNA_v3_interview.md`). Статус года поля:
  активен      год входит в `years_active` (окно из трёх подряд наблюдённых месяцев года с медианой z_max не
               ниже z_min; то же правило, что `catalog_build.years_active_within_year`);
  неактивен    в году не меньше трёх наблюдённых месяцев с z_max (окно есть), но год не активен;
  неизвестен   наблюдённых месяцев меньше трёх: ненаблюдённый год неактивным не считается.
Появился: 2019 и 2020 неактивны (оба известны) и активен не меньше чем в двух годах из 2023-2025.
Исчез: активен не меньше чем в двух годах из 2019-2021, 2024 и 2025 неактивны (оба известны).
У SO₂ 2025 г. дан другой версией продукта (шов 2024-11-16), поэтому для SO₂ дополнительно считается статус при
2025 г., объявленном неизвестным; поле, у которого статус от этого меняется, помечается «зависит от 2025 г.».
Причины появления и исчезновения не трактуются.

Проверка согласованности: годы активности пересчитываются по CSV рядов тем же правилом и сверяются с
`years_active` geojson; при расхождении скрипт останавливается.

Входы: docs/v3/catalog_v350/sources_{gas}_2019-2025.geojson, monthly_{gas}_2019-2025.csv.
Выход: docs/v3/catalog_v350/appear_disappear_v350.{md,json}.

Использование (без аргументов, GEE не нужен):
    PYTHONIOENCODING=utf-8 python src/py/v3/appear_disappear_v350.py
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import numpy as np

SCRIPT_VERSION = "1.0"
_REPO_ROOT = Path(__file__).resolve().parents[3]
CAT = _REPO_ROOT / "docs" / "v3" / "catalog_v350"
GASES = ("NO2", "SO2")
YEARS = tuple(range(2019, 2026))
K = 3  # длина окна, как в catalog_build.K
EARLY_OFF = (2019, 2020)  # «появился»: эти годы неактивны
LATE_ON = (2023, 2024, 2025)  # и не меньше MIN_ON из этих активны
EARLY_ON = (2019, 2020, 2021)  # «исчез»: не меньше MIN_ON из этих активны
LATE_OFF = (2024, 2025)  # и эти неактивны
MIN_ON = 2
SEAM_YEAR = 2025  # год после шва продукта SO₂
POSITION_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TIER_RU = {"catalogue": "каталог", "candidate": "кандидат"}
STATUS_RU = {"active": "активен", "inactive": "неактивен", "unknown": "неизвестен"}


def sha256(path: Path) -> str:
    """sha256 файла для записи происхождения."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_series(gas: str) -> dict[str, list[tuple[int, int, float]]]:
    """Наблюдённые месяцы с z_max по полям: {id: [(год, месяц, z_max), ...]} в порядке времени."""
    out: dict[str, list[tuple[int, int, float]]] = defaultdict(list)
    with (CAT / f"monthly_{gas}_2019-2025.csv").open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["level"] != "field" or r["observed"] != "True" or r["z_max"] in ("", None):
                continue
            out[r["id"]].append((int(r["year"]), int(r["month"]), float(r["z_max"])))
    for v in out.values():
        v.sort()
    return out


def year_status(obs: list[tuple[int, int, float]], z_min: float) -> dict[int, str]:
    """Статус каждого года периода: active / inactive / unknown (правило в шапке модуля)."""
    by_year: dict[int, list[float]] = defaultdict(list)
    for y, _, z in obs:
        by_year[y].append(z)
    st = {}
    for y in YEARS:
        zs = by_year.get(y, [])
        if len(zs) < K:
            st[y] = "unknown"
        elif any(float(np.median(zs[i:i + K])) >= z_min for i in range(len(zs) - K + 1)):
            st[y] = "active"
        else:
            st[y] = "inactive"
    return st


def classify(st: dict[int, str]) -> str | None:
    """«appeared», «disappeared» или None по статусам лет."""
    if all(st[y] == "inactive" for y in EARLY_OFF) and sum(st[y] == "active" for y in LATE_ON) >= MIN_ON:
        return "appeared"
    if sum(st[y] == "active" for y in EARLY_ON) >= MIN_ON and all(st[y] == "inactive" for y in LATE_OFF):
        return "disappeared"
    return None


def main() -> None:
    result: dict = {"script_version": SCRIPT_VERSION, "date": date.today().isoformat(),
                    "rule": {"appeared": f"inactive {EARLY_OFF}, active >= {MIN_ON} of {LATE_ON}",
                             "disappeared": f"active >= {MIN_ON} of {EARLY_ON}, inactive {LATE_OFF}",
                             "unknown_year": f"fewer than {K} observed months with z_max",
                             "so2_seam": f"status recomputed with {SEAM_YEAR} unknown; change -> depends_on_2025"},
                    "inputs_sha256": {}, "provenance": {}, "gases": {}}
    lines = ["# Появившиеся и исчезнувшие поля (каталог 3.5.0)", "",
             f"Скрипт `src/py/v3/appear_disappear_v350.py` версии {SCRIPT_VERSION}, {result['date']}. Задача 2.10 "
             "change `no2-so2-article-v3`, правило по решению архитектора 2026-12-01, п. 11. Год поля активен по правилу "
             "каталога (окно из трёх подряд наблюдённых месяцев года с медианой z_max не ниже z_min), неактивен, если окно "
             "есть, но год не активен, и неизвестен при меньше чем трёх наблюдённых месяцах. Появился: 2019 и 2020 "
             "неактивны и активен не меньше чем в двух годах из 2023-2025. Исчез: активен не меньше чем в двух годах из "
             "2019-2021, 2024 и 2025 неактивны. У SO₂ статус пересчитан при 2025 г., объявленном неизвестным (шов "
             "продукта 2024-11-16); поле, у которого статус от этого меняется, помечено. Причины не трактуются.", ""]
    for gas in GASES:
        gj = CAT / f"sources_{gas}_2019-2025.geojson"
        csv_path = CAT / f"monthly_{gas}_2019-2025.csv"
        result["inputs_sha256"][gj.name] = sha256(gj)
        result["inputs_sha256"][csv_path.name] = sha256(csv_path)
        doc = json.loads(gj.read_text(encoding="utf-8"))
        fields = [f["properties"] for f in doc["features"] if f["properties"]["level"] == "field"]
        p0 = fields[0]
        result["provenance"][gas] = {k: p0.get(k) for k in ("params_hash", "config_id", "algorithm_version",
                                                             "catalog_hash", "z_min")}
        series = load_series(gas)
        rows, unknown_counts = [], Counter()
        for p in fields:
            st = year_status(series.get(p["id"], []), p["z_min"])
            recomputed = [y for y in YEARS if st[y] == "active"]
            if recomputed != list(p["years_active"]):
                raise SystemExit(f"{p['id']}: годы активности по CSV {recomputed} не совпадают с geojson "
                                 f"{p['years_active']}")
            for y in YEARS:
                unknown_counts[y] += st[y] == "unknown"
            cls = classify(st)
            dep = False
            if gas == "SO2":
                st_no_seam = {**st, SEAM_YEAR: "unknown"}
                dep = classify(st_no_seam) != cls
            if cls or dep:
                rows.append({"id": p["id"], "class": cls, "depends_on_2025": dep, "position": p["position"],
                             "tier": p["tier"], "type": p["source_type"], "type_ru": p.get("source_type_ru"),
                             "name": p.get("object_name"), "years_active": p["years_active"],
                             "status": {str(y): st[y] for y in YEARS}})
        counts = Counter(r["class"] for r in rows if r["class"])
        robust = Counter(r["class"] for r in rows if r["class"] and not r["depends_on_2025"])
        by_pos = {c: Counter(r["position"] for r in rows if r["class"] == c) for c in ("appeared", "disappeared")}
        result["gases"][gas] = {"fields": len(fields), "appeared": counts["appeared"],
                                "disappeared": counts["disappeared"], "not_depending_on_2025": dict(robust),
                                "by_position": {c: dict(v) for c, v in by_pos.items()},
                                "unknown_years": {str(y): unknown_counts[y] for y in YEARS}, "rows": rows}
        lines += [f"## {gas}", "",
                  f"Полей {len(fields)}; появилось {counts['appeared']}, исчезло {counts['disappeared']}."
                  + (f" Без опоры на 2025 г. (2025 неизвестен): появилось {robust['appeared']}, исчезло "
                     f"{robust['disappeared']}." if gas == "SO2" else ""),
                  "Полей с неизвестным годом: " + ", ".join(f"{y} {unknown_counts[y]}" for y in YEARS) + ".", "",
                  "| поле | статус | зависит от 2025 г. | положение | ярус | тип | объект | годы активности | "
                  "2019-2025 |", "|---|---|---|---|---|---|---|---|---|"]
        cls_ru = {"appeared": "появился", "disappeared": "исчез", None: "нет"}
        for r in sorted(rows, key=lambda r: (str(r["class"]), r["id"])):
            seq = " ".join({"active": "А", "inactive": "н", "unknown": "?"}[r["status"][str(y)]] for y in YEARS)
            lines.append(f"| {r['id']} | {cls_ru[r['class']]} | {'да' if r['depends_on_2025'] else 'нет'} | "
                         f"{POSITION_RU.get(r['position'], r['position'])} | {TIER_RU.get(r['tier'], r['tier'])} | "
                         f"{r['type_ru'] or r['type']} | {r['name'] or '-'} | "
                         f"{', '.join(str(y) for y in r['years_active'])} | {seq} |")
        lines += ["", "Обозначения ряда 2019-2025: А активен, н неактивен, ? неизвестен.", ""]
    lines += ["Оговорка: правило не отличает изменение источника от изменения продукта. Внутри периода у NO₂ смены "
              "версии процессора L2 (14 смен, ступени фона в `article/v3_sources/numbers_v350.md` 3.4-3.5), у SO₂ шов "
              "2024-11-16; число активных полей по годам в `numbers_v350.md` 3.5.", ""]
    lines.append("sha256 входов: " + "; ".join(f"`{k}` {v[:12]}…" for k, v in result["inputs_sha256"].items()) + ".")
    lines.append("Происхождение: " + "; ".join(
        f"{g} params_hash {str(v['params_hash'])[:8]}…, catalog_hash {str(v['catalog_hash'])[:8]}…, z_min {v['z_min']}"
        for g, v in result["provenance"].items()) + ".")
    (CAT / "appear_disappear_v350.json").write_text(json.dumps(result, ensure_ascii=False, indent=1),
                                                    encoding="utf-8")
    (CAT / "appear_disappear_v350.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
