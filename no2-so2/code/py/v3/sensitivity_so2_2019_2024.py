"""Каталог SO₂ за шестилетний период по критерию ячейки против каталога 3.5.0 (2019-2025).

Задачи change no2-so2-article-v3: 2.11, проверка А (2019-2024, решение архитектора 2026-12-01, п. 7; каркас статьи,
раздел 4.5, строка «шов SO₂») и 2.13, контроль укорочения ряда (2020-2025, решение 2026-12-01, п. 12). Период задаёт
--years-new (по умолчанию 2019-2024); выброшенный относительно 3.5.0 год (2025 или 2019) называется контрольным.

Критерий устойчивости тот же, что у 3.5.0 (окно K = 3 наблюдённых месяца внутри года, ячейка устойчива на уровне z,
если годовой максимум окна не ниже z хотя бы в двух годах; wmax = второй по величине годовой максимум), но лет шесть.
У 2019-2024 шов продукта SO₂ 2024-11-16 уходит вместе с 2025 г. (ноябрь и декабрь 2024 г. SO₂ закрыты окном угла Солнца
60°, проверка --gee-seam-check); у 2020-2025 шов остаётся, выброшен 2019 г. Растры строит штатный код
(`catalog_build.py --gas SO2 --years ПЕРИОД --steps pers`, с `--negate` отрицательный), развёртку и заключительный
нулевой контроль штатный `null_control_position.py` (отчёты `null_control_SO2_ПЕРИОД.json` и `_check.json`). Этот
скрипт не пишет каталог и в GEE обращается только при --gee-seam-check: он сегментирует растр периода тем же
`segment.segment` с порогами 3.5.0 (z_min 1,8, поле от 4 ячеек, водораздел 30 км и седловина 1,0), считает поля по
положению и ярусу, сводит нулевой контроль по сетке 1,2-2,6 и сравнивает состав с каталогом 3.5.0 SO₂ обеими мерами
пакета чувствительности (`sensitivity_v350.composition`: взаимная доля пересечения не меньше 50 % и любое пересечение;
статусы `compare_catalog_versions`).

Сверки (отказ при расхождении): пара растров периода по манифестам (`v3lib.check_raster_pair`); число полей по
положению на обоих растрах при 1,8 совпадает с заключительным контролем `_check.json`; сетка растров та же, что у 3.5.0.
Диагностика без отказа: wmax периода не выше wmax 2019-2025 в каждой ячейке (второй по величине максимум подмножества
лет не больше, чем у всего набора), число лет с покрытием меньше не более чем на один, ячейки не ниже z_min периода
вложены в ячейки 3.5.0.

Версии: 1.0 (2026-12-01, только 2019-2024); 1.1 (2026-12-01, параметр периода, контрольный год вместо 2025 в именах
ключей и текстах, число ячеек не ниже z_min, правки ruff). Ключи json версии 1.0 у 2019-2024 сохранены.

Вход (не меняется): docs/v3/catalog_v350/pers_SO2_ПЕРИОД.tif и _neg.tif с манифестами, null_control_SO2_ПЕРИОД.json
и _check.json; для сравнения pers_SO2_2019-2025.tif и _neg.tif, sources_SO2_2019-2025.geojson,
null_control_SO2_2019-2025.json и _check.json; граница supplement/data/zapsib_boundary.geojson.
Выход: docs/v3/catalog_v350/sensitivity_so2_ПЕРИОД.json и .md. Файлы 2019-2025 только читаются.

Использование:
    python src/py/v3/sensitivity_so2_2019_2024.py --dry [--years-new 2020-2025]
    python src/py/v3/sensitivity_so2_2019_2024.py --gee-seam-check            # 2019-2024
    python src/py/v3/sensitivity_so2_2019_2024.py --years-new 2020-2025
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_catalog_versions as ccv  # noqa: E402
import confidence_calibrate as cc  # noqa: E402
import sensitivity_v350 as sv  # noqa: E402  мера состава и обход ee.Initialize при импорте segment
import v3lib  # noqa: E402

# ячейки полей 3.5.0 по полигонам со сверкой числа ячеек с cells записи
from s_vs_mad_sample import field_raster  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
LAYERS = "3.5.0"
GAS = "SO2"
NEW, OLD = (2019, 2024), (2019, 2025)
SCRIPT_VERSION = "1.1"
POSITIONS = ("inside_region", "buffer", "external_reference")
POS_RU = {"inside_region": "равнина", "buffer": "буфер", "external_reference": "эталон"}
TIER_MIN_CELLS = 8
FALSE_MAX = 0.05
# постановка задачи по контрольному году: номер задачи, решение и строка каркаса
TASK = {2025: "Задача 2.11 change `no2-so2-article-v3`, решение архитектора 2026-12-01, п. 7; каркас статьи, раздел 4.5 "
              "(строка «шов SO₂»).",
        2019: "Задача 2.13 change `no2-so2-article-v3`, решение архитектора 2026-12-01, п. 12 (контроль укорочения ряда "
              "SO₂: тот же каталог без 2019 г.); каркас статьи, раздел 4.5."}


def period(years: tuple[int, int]) -> str:
    return f"{years[0]}-{years[1]}"


def parse_period(text: str) -> tuple[int, int]:
    """«2020-2025» -> (2020, 2025); период обязан лежать внутри 2019-2025 и быть непустым."""
    y0, y1 = (int(x) for x in text.split("-"))
    if not (OLD[0] <= y0 <= y1 <= OLD[1]):
        raise SystemExit(f"период {text} вне {period(OLD)}")
    return y0, y1


def out_name(new: tuple[int, int]) -> str:
    return f"sensitivity_so2_{period(new)}"


OUT_NAME = out_name(NEW)


def dropped_years(new: tuple[int, int]) -> list[int]:
    """Годы 3.5.0 (2019-2025), которых нет в периоде new."""
    return sorted(set(range(OLD[0], OLD[1] + 1)) - set(range(new[0], new[1] + 1)))


def control_year(new: tuple[int, int]) -> int | None:
    """Контрольный (выброшенный) год, если он один; иначе None (самопроверка 2019-2025 или период короче)."""
    d = dropped_years(new)
    return d[0] if len(d) == 1 else None


def id_label(new: tuple[int, int]) -> int:
    """Метка в id полей периода: последний год, если он отличается от 3.5.0 (2019-2024 -> 2024, как в версии 1.0),
    иначе первый (2020-2025 -> 2020)."""
    return new[1] if new[1] != OLD[1] else new[0]


def tag(years: tuple[int, int]) -> str:
    """Суффикс ключей записи: 2019_2024 (как в версии 1.0)."""
    return f"{years[0]}_{years[1]}"


def tier_of(cells: int) -> str:
    return "candidate" if int(cells) < TIER_MIN_CELLS else "catalogue"


def count_by(recs: list[dict]) -> dict:
    """Поля по положению и ярусу."""
    out = {p: {"catalogue": 0, "candidate": 0} for p in POSITIONS}
    for r in recs:
        out[r["position"]][tier_of(r["cells"])] += 1
    for p in POSITIONS:
        out[p]["total"] = out[p]["catalogue"] + out[p]["candidate"]
    out["total"] = sum(out[p]["total"] for p in POSITIONS)
    return out


def threshold_by_rule(rows: list[dict]) -> float | None:
    """Наименьший z сетки, при котором отношение на равнине не выше 5 % по точечной оценке (правило 3.5.0)."""
    ok = [float(r["threshold"]["z_min"]) for r in rows
          if r.get("false_share_inside_exact") is not None and r["false_share_inside_exact"] <= FALSE_MAX]
    return min(ok) if ok else None


def raster_consistency(new: dict, old: dict) -> dict:
    """Диагностика пары растров: wmax подмножества лет не выше, число лет с покрытием меньше на 0 или 1."""
    wn, wo = new["wmax"], old["wmax"]
    both = np.isfinite(wn) & np.isfinite(wo)
    d = wn[both] - wo[both]
    on, oo = new["n_obs"], old["n_obs"]
    ob = np.isfinite(on) & np.isfinite(oo)
    dn = (oo - on)[ob]
    keys, vals = np.unique(dn, return_counts=True)
    return {"cells_both": int(both.sum()), "wmax_new_gt_old": int(np.sum(d > 1e-5)),
            "wmax_new_gt_old_max": float(d.max()) if d.size else None,
            "wmax_equal": int(np.sum(np.abs(d) <= 1e-5)), "wmax_lower": int(np.sum(d < -1e-5)),
            "defined_old_only": int(np.sum(np.isfinite(wo) & ~np.isfinite(wn))),
            "defined_new_only": int(np.sum(np.isfinite(wn) & ~np.isfinite(wo))),
            "n_obs_drop": {str(int(k)): int(v) for k, v in zip(keys, vals, strict=True)}}


def cells_above(new: dict, old: dict, z_min: float) -> dict:
    """Ячейки с wmax не ниже z_min в периоде и в 3.5.0 и вложенность: ячеек выше порога только в периоде."""
    an = np.nan_to_num(new["wmax"], nan=-99.0) >= z_min
    ao = np.nan_to_num(old["wmax"], nan=-99.0) >= z_min
    return {"new": int(an.sum()), "old": int(ao.sum()), "new_not_in_old": int(np.sum(an & ~ao)),
            "old_not_in_new": int(np.sum(ao & ~an))}


def seam_check() -> dict:
    """Наблюдённые ячейки (полоса observed) и ячейки с z слоёв SO₂ 2024-10, 2024-11 и 2024-12 в области: после шва
    продукта 2024-11-16 в набор 2019-2024 могли бы войти только ноябрь и декабрь 2024 г."""
    import ee
    from coverage_census import study_area  # noqa: PLC0415  модуль инициализирует ee при импорте
    ee.Initialize(project=v3lib.PID)
    area = study_area()
    out = {}
    for m in (10, 11, 12):
        im = ee.Image(f"{v3lib.monthly_collection(GAS, LAYERS)}/{GAS}_2024_{m:02d}")
        s = (im.select("observed").unmask(0).rename("observed")
             .addBands(im.select("z").mask().gt(0).unmask(0).rename("with_z"))
             .addBands(im.select("n").unmask(0).gt(0).rename("with_orbits"))
             .reduceRegion(ee.Reducer.sum(), area, v3lib.WORK_SCALE_M, crs=v3lib.CRS, maxPixels=int(1e9)).getInfo())
        out[f"2024-{m:02d}"] = {k: int(round(v)) for k, v in s.items()}
    return out


def fld_from_record(rec: dict, idx: int) -> ccv.Fld:
    """Поле сегментации как ccv.Fld: полигон EPSG:4326 переводится в EPSG:6931 тем же преобразованием, что
    compare_catalog_versions.load_fields применяет к полигонам каталога."""
    from shapely.geometry import shape
    from shapely.ops import transform as shp_transform
    g = shp_transform(ccv._TO_M.transform, shape(rec["geometry"]))
    return ccv.Fld(idx=idx, id=rec["id"], position=rec["position"], cells=int(rec["cells"]), tier=tier_of(rec["cells"]),
                   confidence=rec.get("confidence", ""), lon=float(rec["lon"]), lat=float(rec["lat"]), name="",
                   wmax=rec.get("wmax_max"), geom=g, area=float(g.area))


def plain(s):
    """Названия из реестра без длинного и короткого тире (правило текстов проекта): тире заменяется дефисом."""
    return s.replace(chr(0x2013), "-").replace(chr(0x2014), "-") if isinstance(s, str) else s


def attribution(p: dict) -> dict:
    """Свойства записи 3.5.0 для таблиц: положение, ярус, уверенность, тип и основание атрибуции, объекты, флаги, годы.
    Названия объектов и полей приводятся с дефисом вместо тире (plain)."""
    objs = p.get("objects") or []
    names = [plain(o.get("name") if isinstance(o, dict) else str(o)) for o in objs][:3]
    return {"id": p["id"], "lon": p["lon"], "lat": p["lat"], "cells": p["cells"], "position": p.get("position"),
            "tier": p.get("tier"), "confidence": p.get("confidence"), "wmax_max": p.get("wmax_max"),
            "source_type": p.get("source_type"), "source_type_ru": plain(p.get("source_type_ru")),
            "object_name": plain(p.get("object_name")), "objects": names, "attribution_basis": p.get("attribution_basis"),
            "attributed_via": p.get("attributed_via"), "artefact_flags": p.get("artefact_flags") or [],
            "years_active": p.get("years_active"), "n_years_active": p.get("n_years_active")}


def dependent_on(base_rows: list[dict], year: int | None) -> list[dict]:
    """Поля ровно с двумя активными годами, один из которых year (numbers_v350.md 3.5: для 2025 это F166, F199, F283)."""
    if year is None:
        return []
    return [a for a in base_rows if a.get("n_years_active") == 2 and year in (a.get("years_active") or [])]


def by_year_activity(base_rows: list[dict], year: int | None) -> tuple[dict, dict]:
    """Исход полей 3.5.0 с контрольным годом в годах активности и без него: число, взаимная пара, статусы."""
    if year is None:
        return {}, {}
    with_y = [a for a in base_rows if year in (a.get("years_active") or [])]
    ids = {a["id"] for a in with_y}
    without = [a for a in base_rows if a["id"] not in ids]

    def grp(rows: list[dict]) -> dict:
        return {"n": len(rows), "status": dict(Counter(a["status"] for a in rows)),
                "mutual": sum(1 for a in rows if a["mutual"])}

    return grp(with_y), grp(without)


def pct(v: float | None, nd: int = 1) -> str:
    return "?" if v is None else f"{100 * v:.{nd}f} %".replace(".", ",")


def num(v, nd: int = 1) -> str:
    return "?" if v is None else f"{v:.{nd}f}".replace(".", ",")


def share(g: dict) -> str:
    return f"{pct(g['share'], 0)} ({g['matched']}/{g['n']})" if g["n"] else "нет полей"


def ci(c: list) -> str:
    return "?" if c[0] is None else f"{pct(c[0])} - {pct(c[1])}"


def pos_tier(c: dict, p: str) -> str:
    return f"{c[p]['total']} ({c[p]['catalogue']} / {c[p]['candidate']})"


def field_row(a: dict, nt: str) -> str:
    objs = "; ".join(x for x in (a.get("objects") or []) if x) or "-"
    via = f", через {a['attributed_via']}" if a.get("attributed_via") else ""
    flags = ", ".join(a.get("artefact_flags") or []) or "-"
    years = ", ".join(str(y) for y in (a.get("years_active") or [])) or "-"
    return (f"| {a['id']} | {num(a['lon'], 2)} | {num(a['lat'], 2)} | {POS_RU.get(a['position'], a['position'])} | "
            f"{a['cells']} | {a['tier']} | {a['confidence']} | {a.get('source_type_ru') or a.get('source_type')} "
            f"({a.get('attribution_basis')}{via}) | {a.get('object_name') or '-'} | {objs} | {flags} | {years} | "
            f"{num(a.get('wmax_max'), 2)} / {num(a.get('wmax_max_' + nt), 2)} | "
            f"{a.get('cells_ge_zmin_' + tag(OLD))} / {a.get('cells_ge_zmin_' + nt)} |")


def field_head(pn: str) -> tuple[str, str]:
    return ("| id 3.5.0 | долгота | широта | положение | ячеек | ярус | уверенность | тип (основание) | название | объекты "
            f"(до трёх) | флаги | годы активности 3.5.0 | wmax max 2019-2025 / {pn} | ячеек с wmax не ниже 1,8: 2019-2025 / "
            f"{pn} |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")


def seam_text(seam: dict | None, new: tuple[int, int] = NEW) -> str:
    """Фраза о шве: для периода до 2024 г. по замеру наблюдённости слоёв SO₂ 2024-10..12 (вывод зависит от чисел, а не
    задан заранее), для периода с 2025 г. констатация, что продукт после шва в наборе."""
    if new[1] == OLD[1]:
        return ("2025 г. (продукт после шва) в наборе, выброшен " + ", ".join(map(str, dropped_years(new)))
                + " г.; замер наблюдённости ноября и декабря 2024 г. для этого периода не нужен.")
    if not seam:
        return "проверка наблюдённости ноября и декабря 2024 г. не запускалась."
    nums = ", ".join(f"{k}: {v['observed']} ({v['with_z']}, {v['with_orbits']})" for k, v in seam.items())
    after = sum(seam[k]["observed"] for k in ("2024-11", "2024-12") if k in seam)
    head = f"наблюдённых ячеек в слоях SO₂ (в скобках ячеек с z и ячеек хотя бы с одним годным пролётом) {nums}; "
    if after == 0:
        return head + f"в ноябре и декабре 2024 г. наблюдённых ячеек нет, продукт после шва в набор {period(new)} не входит."
    return head + (f"в ноябре и декабре 2024 г. есть {after} наблюдённых ячеек: продукт после шва может входить в набор "
                   "(в ноябре и до шва, и после).")


def forks(pn: str) -> list[str]:
    return [
        f"Сегментация {pn} сделана `segment.segment` внутри этого скрипта, а не шагом `catalog_build --steps segment`: "
        f"шаг segment писал бы `sources_SO2_{pn}.geojson` как каталог (с флагами, атрибуцией и рядами, которых у этой "
        "проверки нет); поля, водораздел и положение те же. Флаги артефактов, атрибуция и уверенность после флагов для "
        f"полей {pn} не считались, поэтому сравнение идёт по полям до флагов.",
        f"Уровень «уверенный» t 1,9 и порог z_min 1,8 взяты из 3.5.0 без перекалибровки на {pn} (задача: те же "
        "параметры); развёртка показывает, сменился бы порог по правилу 5 %.",
        f"Пропавшим считается поле 3.5.0 без единой общей ячейки с полями {pn} (критерий «без общей ячейки» "
        "`compare_catalog_versions`); поле, которое сжалось или распалось, считается сохранившимся по мере «любое "
        "пересечение» и не сохранившимся по мере «взаимная пара».",
    ]


STATUS_RU = {"same": "то же", "merged": "слияние", "split": "разделение", "changed": "изменилось",
             "appeared": "появилось", "disappeared": "исчезло"}


def report_lines(doc: dict) -> list[str]:
    prov = doc["provenance"]
    new = tuple(int(x) for x in doc["period_new"].split("-"))
    pn, nt, cy = doc["period_new"], tag(new), control_year(new)
    cn, co = doc["counts_new"], doc["counts_old_catalogue"]
    comp, swn, swo = doc["composition"], doc["sweep_new"], doc["sweep_old"]
    ri = doc["ratio_inside_new"]
    r_old = next(r for r in swo["rows"] if abs(r["z_min"] - doc["thresholds"]["z_min"]) < 1e-9)
    gone = [a for a in doc["base_fields"] if a["status"] == "disappeared"]
    no_pair = [a for a in doc["base_fields"] if a["status"] != "disappeared" and not a["mutual"]]
    appeared = [v for v in doc["new_fields"] if v["status"] == "appeared"]
    rc = doc["raster_consistency"]
    thr_new, thr_old = swn["threshold_by_rule"], swo["threshold_by_rule"]
    dep = doc.get(f"dependent_{cy}", [])
    ya_with, ya_without = doc.get(f"years_active_with_{cy}", {}), doc.get(f"years_active_without_{cy}", {})
    head = field_head(pn)
    L = [f"# Каталог SO₂ за {pn} по критерию ячейки против каталога 3.5.0", "",
         f"Дата прогона: {prov['run_date']}. Скрипт `{prov['script']}` (версия {prov['script_version']}, sha256 "
         f"`{prov['script_sha256'][:12]}`); все числа и происхождение в `{out_name(new)}.json`. "
         + TASK.get(cy, "Самопроверка конвейера.") + f" Время счёта {prov['seconds_total']} с.", "",
         "## Сводка", "",
         f"- Полей SO₂ за {pn} при пороге 3.5.0 (z_min {num(doc['thresholds']['z_min'])}, от {doc['thresholds']['min_cells']} "
         f"ячеек): {cn['positive']['total']} против {co['total']} в 3.5.0; равнина {pos_tier(cn['positive'], 'inside_region')} "
         f"против {pos_tier(co, 'inside_region')}, буфер {pos_tier(cn['positive'], 'buffer')} против {pos_tier(co, 'buffer')}, "
         f"эталон {cn['positive']['external_reference']['total']} против {co['external_reference']['total']} (в скобках ярус "
         "«каталог» / «кандидат»).",
         f"- Нулевой контроль на равнине при z_min {num(doc['thresholds']['z_min'])}: {ri['negative']} / {ri['positive']} = "
         f"{pct(ri['ratio'])} (интервал 95 % {ci(ri['ci95'])}); у 3.5.0 {r_old['inside_neg']} / {r_old['inside_pos']} = "
         f"{pct(r_old['ratio_inside'])} ({ci(r_old['ci95'])}).",
         f"- Порог по правилу 5 % на сетке 1,2-2,6: {num(thr_new)} (у 3.5.0 {num(thr_old)}): "
         + ("не сменился бы." if thr_new == thr_old else "СМЕНИЛСЯ БЫ.") + " Правило «не отвергнуто по точечной оценке», "
         "интервал приводится отдельно.",
         f"- Состав против 3.5.0 SO₂ ({comp['base']['n']} полей): взаимную пару (доля пересечения не меньше 50 % от площади "
         f"каждого поля) сохраняют {share(comp['base'])}, любое пересечение {share(comp['any_overlap'])}; на равнине "
         f"{share(comp['by_position']['inside_region'])} и {share(comp['any_overlap_by_position']['inside_region'])}, в буфере "
         f"{share(comp['by_position']['buffer'])} и {share(comp['any_overlap_by_position']['buffer'])}; ярус «каталог» по "
         f"взаимной паре {share(comp['tier_catalogue'])}.",
         f"- Пропали (ни одной общей ячейки с полями {pn}): {len(gone)} полей 3.5.0 (равнина "
         f"{sum(1 for a in gone if a['position'] == 'inside_region')}, буфер {sum(1 for a in gone if a['position'] == 'buffer')}, "
         f"эталон {sum(1 for a in gone if a['position'] == 'external_reference')}); без взаимной пары, но с пересечением "
         f"{len(no_pair)}. Из пропавших ярус «каталог» {sum(1 for a in gone if a['tier'] == 'catalogue')} ("
         + ", ".join(f"{a['id']} {a.get('object_name')}" for a in gone if a["tier"] == "catalogue")
         + f"), остальные кандидаты 4-7 ячеек. Появились (без общей ячейки с 3.5.0): {len(appeared)}.",
         f"- Поля ровно с двумя активными годами, один из которых {cy}: "
         + ("; ".join(f"{a['id']} ({POS_RU.get(a['position'])}, {a['cells']} ячеек, годы "
                      f"{', '.join(map(str, a['years_active'] or []))}): {STATUS_RU.get(a['status'], a['status'])}, ячеек с wmax "
                      f"не ниже 1,8 было {a['cells_ge_zmin_' + tag(OLD)]}, стало {a['cells_ge_zmin_' + nt]}, наибольший wmax "
                      f"{num(a['wmax_max'], 2)} -> {num(a['wmax_max_' + nt], 2)}" for a in dep) or "нет") + ".", "",
         "## Метод", "",
         f"1. Растры: штатный `catalog_build.py --gas SO2 --years {pn} --steps pers --tiles 5 --mode yearly --min-years 2` и "
         "то же с `--negate` (годы качаются из GEE по одному, wmax = второй по величине годовой максимум окна из трёх "
         "наблюдённых месяцев; с 2019-2025 отличается только набором лет). Шов SO₂ 2024-11-16: "
         + seam_text(doc.get("seam_check_gee"), new),
         f"2. Нулевой контроль: штатный `null_control_position.py --gas SO2 --years {pn} --combos 1.2/4/-,...,2.6/4/-` "
         "(развёртка) и `--check` (заключительный контроль при 1,8); единица счёта поля от 4 ячеек до водораздела, "
         "интервал Гарвуда 95 % по числу отрицательных полей; правило: наименьший z сетки с отношением на равнине не выше "
         "5 % по точечной оценке.",
         "3. Поля: `segment.segment` с порогами 3.5.0 (как `catalog_build.step_segment`), положение по центроиду и границе "
         "`zapsib_boundary.geojson` (`null_control_position.position`), ярус: кандидат 4-7 ячеек, каталог от 8. Числа по "
         f"положению на обоих растрах сверены с `null_control_SO2_{pn}_check.json` (отказ при расхождении).",
         f"4. Состав: мера пакета чувствительности (`sensitivity_v350.composition`): доля полей 3.5.0 с полем {pn} при "
         "взаимной доле пересечения не меньше 50 % и доля с любым пересечением; статусы `compare_catalog_versions` "
         "(то же, слияние, разделение, изменилось, исчезло); полигоны в EPSG:6931. Атрибуция пропавших полей из "
         "`sources_SO2_2019-2025.geojson`.", "",
         f"## Растры {pn} против 2019-2025", "",
         f"Сетка та же (1139 × 1039 ячеек 2750 м, EPSG:6931), params_hash слоёв `{str(prov['params_hash'])[:8]}` у обеих пар. "
         f"Второй по величине максимум подмножества лет не больше, чем у всего набора, поэтому wmax {pn} обязан быть "
         "не выше wmax 2019-2025 в каждой ячейке, а число лет с покрытием меньше на 0 или 1:", "",
         f"| растр | ячеек с wmax в обоих | wmax ниже | равен | выше (нарушение) | только в 2019-2025 | только в {pn} | число лет: снижение на 0 / 1 |",
         "|---|---|---|---|---|---|---|---|"]
    for sign, lab in (("positive", "положительный"), ("negative", "отрицательный")):
        c = rc[sign]
        L.append(f"| {lab} | {c['cells_both']} | {c['wmax_lower']} | {c['wmax_equal']} | {c['wmax_new_gt_old']} | "
                 f"{c['defined_old_only']} | {c['defined_new_only']} | {c['n_obs_drop'].get('0', 0)} / {c['n_obs_drop'].get('1', 0)} |")
    ca = doc.get("cells_ge_zmin")
    if ca:
        L += ["", f"Ячеек с wmax не ниже {num(doc['thresholds']['z_min'])}: положительный растр {ca['positive']['new']} ({pn}) "
                  f"против {ca['positive']['old']} (2019-2025), из них только в {pn} {ca['positive']['new_not_in_old']}; "
                  f"отрицательный {ca['negative']['new']} против {ca['negative']['old']}, только в {pn} "
                  f"{ca['negative']['new_not_in_old']}."]
    L += ["", f"Отсюда при неизменном пороге множество ячеек выше порога {pn} вложено в множество 2019-2025: новое поле "
              "может только сжаться, распасться или исчезнуть, появиться вне полей 3.5.0 оно не может.", "",
          "## Поля по положению и ярусу (z_min 1,8, от 4 ячеек)", "",
          "| набор | равнина (каталог / кандидат) | буфер | эталон | всего | подъядер | уверенных полей буфера до флагов |",
          "|---|---|---|---|---|---|---|",
          f"| {pn} | {pos_tier(cn['positive'], 'inside_region')} | {pos_tier(cn['positive'], 'buffer')} | "
          f"{cn['positive']['external_reference']['total']} | {cn['positive']['total']} | {sum(doc['subcores_new'].values())} | "
          f"{doc['confident_buffer_new_before_flags']} |",
          f"| 3.5.0 (2019-2025) | {pos_tier(co, 'inside_region')} | {pos_tier(co, 'buffer')} | {co['external_reference']['total']} | "
          f"{co['total']} | см. каталог | {doc['confident_buffer_old_before_flags']} |",
          f"| {pn}, отрицательный растр | {pos_tier(cn['negative'], 'inside_region')} | {pos_tier(cn['negative'], 'buffer')} | "
          f"{cn['negative']['external_reference']['total']} | {cn['negative']['total']} | - | - |", "",
          "Уверенность до флагов по правилу 3.5.0 (ядро не меньше 4 ячеек при t 1,9); флаги артефактов и атрибуция для полей "
          f"{pn} не считались.", "",
          "## Нулевой контроль: развёртка 1,2-2,6", "",
          f"Отчёты `{swn['file']}` (run_id `{swn['run_id']}`) и `{swo['file']}` (run_id `{swo['run_id']}`).", "",
          f"| z | {pn}: равнина полож. / отриц. (R) | интервал | буфер полож. / отриц. | всего | 3.5.0: равнина полож. / отриц. (R) | интервал | буфер | всего |",
          "|---|---|---|---|---|---|---|---|---|"]
    old_by = {r["z_min"]: r for r in swo["rows"]}
    for r in swn["rows"]:
        o = old_by.get(r["z_min"])
        mark = " **(правило)**" if thr_new is not None and abs(r["z_min"] - thr_new) < 1e-9 else ""
        L.append(f"| {num(r['z_min'])}{mark} | {r['inside_pos']} / {r['inside_neg']} ({pct(r['ratio_inside'])}) | {ci(r['ci95'])} | "
                 f"{r['buffer_pos']} / {r['buffer_neg']} | {r['total_pos']} / {r['total_neg']} | "
                 + (f"{o['inside_pos']} / {o['inside_neg']} ({pct(o['ratio_inside'])}) | {ci(o['ci95'])} | {o['buffer_pos']} / "
                    f"{o['buffer_neg']} | {o['total_pos']} / {o['total_neg']} |" if o else "| | | |"))
    r18 = next(r for r in swn["rows"] if abs(r["z_min"] - doc["thresholds"]["z_min"]) < 1e-9)
    L += ["", f"Классы размера на равнине при 1,8, положительных / отрицательных ({pn}; 3.5.0):", "",
          "| набор | " + " | ".join(r18["inside_by_size_pos"]) + " |", "|---|" + "---|" * len(r18["inside_by_size_pos"]),
          f"| {pn} | " + " | ".join(f"{r18['inside_by_size_pos'][k]} / {r18['inside_by_size_neg'][k]}" for k in r18["inside_by_size_pos"]) + " |",
          "| 3.5.0 | " + " | ".join(f"{r_old['inside_by_size_pos'][k]} / {r_old['inside_by_size_neg'][k]}" for k in r_old["inside_by_size_pos"]) + " |",
          "", "Отношение есть диагностическая оценка доли не-источников при симметрии шума, не доля ложных; контроль слеп к "
              "односторонним положительным структурам.", "",
          "## Состав против 3.5.0 SO₂", "",
          "| мера | всего | равнина | буфер | эталон | ярус «каталог» |", "|---|---|---|---|---|---|",
          f"| взаимная пара не меньше 50 % | {share(comp['base'])} | {share(comp['by_position']['inside_region'])} | "
          f"{share(comp['by_position']['buffer'])} | {share(comp['by_position']['external_reference'])} | {share(comp['tier_catalogue'])} |",
          f"| любое пересечение | {share(comp['any_overlap'])} | {share(comp['any_overlap_by_position']['inside_region'])} | "
          f"{share(comp['any_overlap_by_position']['buffer'])} | {share(comp['any_overlap_by_position']['external_reference'])} | - |", "",
          "Статусы полей 3.5.0 (то же / слияние / разделение / изменилось / исчезло): "
          + " / ".join(str(doc["base_status"].get(k, 0)) for k in ("same", "merged", "split", "changed", "disappeared"))
          + f". Полей {pn} {comp['variant']['n']}, без взаимной пары {comp['variant']['unmatched']}; статусы полей "
            f"{pn}: " + ", ".join(f"{STATUS_RU.get(k, k)} {v}" for k, v in sorted(comp["status_variant"].items())) + ".", "",
          "Пропавшие поля 3.5.0 по типу источника и уверенности: "
          + ", ".join(f"{k} {v}" for k, v in Counter(f"{a.get('source_type_ru')}" for a in gone).most_common()) + "; "
          + ", ".join(f"{k} {v}" for k, v in Counter(f"{a['tier']}/{a['confidence']}" for a in gone).most_common()) + "; "
          "по числу активных лет 3.5.0: " + ", ".join(f"{k} лет {v}" for k, v in sorted(Counter(a.get('n_years_active') for a in gone).items())) + ".",
          f"Для сравнения у всех {len(doc['base_fields'])} полей 3.5.0: "
          + ", ".join(f"{k} лет {v}" for k, v in sorted(Counter(a.get('n_years_active') for a in doc['base_fields']).items())) + ".",
          "Годы активности поля (по максимуму z в поле за месяц, 2.6 методики) и критерий ячейки (2.4) не тождественны: "
          f"поле с семью активными годами пропадает, если в {pn} гг. меньше четырёх связных ячеек сохраняют второй "
          "по величине годовой максимум окна не ниже 1,8 (наибольший wmax поля может остаться выше порога).", ""]
    if ya_with:
        L += [f"Поля 3.5.0 с {cy} г. в годах активности ({ya_with['n']}): взаимная пара у {ya_with['mutual']}, статусы "
              f"{ya_with['status']}; без {cy} г. ({ya_without['n']}): взаимная пара у {ya_without['mutual']}, статусы "
              f"{ya_without['status']}.", ""]
    L += [f"### Пропавшие поля 3.5.0 ({len(gone)}), с атрибуцией 3.5.0", "", *head]
    order = {"inside_region": 0, "external_reference": 1, "buffer": 2}
    L += [field_row(a, nt) for a in sorted(gone, key=lambda a: (order.get(a["position"], 3), -a["cells"]))]
    L += ["", f"### Поля 3.5.0 без взаимной пары, но с пересечением ({len(no_pair)})", "",
          f"| id 3.5.0 | положение | ячеек | ярус | тип | название | статус | ячеек 3.5.0 с wmax не ниже 1,8 в {pn} | партнёры {pn} (доля своя / партнёра) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for a in sorted(no_pair, key=lambda a: (order.get(a["position"], 3), -a["cells"])):
        parts = "; ".join(f"{p['id']} ({pct(p['share_own'], 0)} / {pct(p['share_other'], 0)})" for p in a["partners"][:4])
        L.append(f"| {a['id']} | {POS_RU.get(a['position'])} | {a['cells']} | {a['tier']} | {a.get('source_type_ru')} | "
                 f"{a.get('object_name') or '-'} | {STATUS_RU.get(a['status'], a['status'])} | {a['cells_ge_zmin_' + nt]} | {parts} |")
    L += ["", f"### Появившиеся поля {pn} ({len(appeared)})", ""]
    if appeared:
        L += [f"| id {pn} | долгота | широта | положение | ячеек | ярус | wmax max |", "|---|---|---|---|---|---|---|"]
        L += [f"| {v['id']} | {num(v['lon'], 2)} | {num(v['lat'], 2)} | {POS_RU.get(v['position'])} | {v['cells']} | {v['tier']} | "
              f"{num(v['wmax_max'], 2)} |" for v in appeared]
    else:
        L.append(f"Нет: каждое поле {pn} пересекается с полем 3.5.0 (следует из вложенности множеств ячеек выше порога).")
    note = " (`numbers_v350.md` 3.5: F166, F199, F283)" if cy == 2025 else ""
    L += ["", f"### Поля ровно с двумя активными годами, один из которых {cy}{note} ({len(dep)})", ""]
    if dep:
        L += [*head, *[field_row(a, nt) for a in dep], "",
              "Исход: " + "; ".join(f"{a['id']} {STATUS_RU.get(a['status'], a['status'])}, ячеек с wmax не ниже 1,8 "
                                    f"{a['cells_ge_zmin_' + tag(OLD)]} -> {a['cells_ge_zmin_' + nt]}"
                                    + (", партнёры " + ", ".join(p['id'] for p in a['partners']) if a['partners'] else "")
                                    for a in dep) + "."]
    else:
        L.append("Нет.")
    L += ["", "## Развилки и оговорки", ""] + [f"{i}. {t}" for i, t in enumerate(forks(pn), 1)]
    L += ["", "## Происхождение", "",
          f"Слои 3.5.0, params_hash `{prov['params_hash']}`, config_id `{prov['config_id']}`; каталог 3.5.0 catalog_hash "
          f"`{prov['catalog_old']['catalog_hash']}`, segmentation_hash `{prov['catalog_old']['segmentation_hash']}`. Команды "
          "запуска: " + "; ".join(f"`{c}`" for c in doc.get("commands", [])) + ".", "",
          f"Config проверки: пороги {json.dumps(doc['thresholds'], ensure_ascii=False)}, водораздел min_dist_km "
          f"{doc['min_dist_km']:g}, h_depth {doc['h_depth']:g}, ярус «каталог» от {doc['tier_min_cells']} ячеек, правило "
          f"уверенности {json.dumps(doc['confidence_rule'], ensure_ascii=False)}, правило нулевого контроля не выше "
          f"{pct(doc['false_max'], 0)}; критерий устойчивости из манифестов растров: режим "
          f"{prov['manifest_pos_new'].get('mode')}, лет не меньше {prov['manifest_pos_new'].get('min_years')}, годы "
          f"{prov['manifest_pos_new'].get('years')}, сборка {prov['manifest_pos_new'].get('build_date')}.", "",
          "| файл | sha256 |", "|---|---|"]
    L += [f"| {k} | `{v}` |" for k, v in prov["inputs"].items()]
    L.append("")
    return L


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=None, help="папка отчёта (по умолчанию папка каталога 3.5.0)")
    ap.add_argument("--dry", action="store_true", help="проверить наличие входов и напечатать выходы без расчёта")
    ap.add_argument("--years-new", default=period(NEW),
                    help="годы проверяемой пары растров: 2019-2024 (задача 2.11), 2020-2025 (задача 2.13); "
                         "самопроверка 2019-2025 даёт все поля «то же» и пишется только в другую папку")
    ap.add_argument("--gee-seam-check", action="store_true",
                    help="сосчитать в GEE наблюдённые ячейки слоёв SO₂ 2024-11 и 2024-12 (шов 2024-11-16)")
    args = ap.parse_args()
    t_start = time.time()
    if v3lib.ALGORITHM_VERSION != LAYERS:
        raise SystemExit(f"читаются слои {v3lib.ALGORITHM_VERSION}, проверка написана для {LAYERS}")
    new = parse_period(args.years_new)
    pn, nt, cy = period(new), tag(new), control_year(new)
    cat = v3lib.catalog_dir(LAYERS)
    out_dir = Path(args.out_dir) if args.out_dir else cat
    f = {"pos_new": cat / f"pers_{GAS}_{pn}.tif", "neg_new": cat / f"pers_{GAS}_{pn}_neg.tif",
         "null_new": cat / f"null_control_{GAS}_{pn}.json", "check_new": cat / f"null_control_{GAS}_{pn}_check.json",
         "pos_old": cat / f"pers_{GAS}_{period(OLD)}.tif", "neg_old": cat / f"pers_{GAS}_{period(OLD)}_neg.tif",
         "src_old": cat / f"sources_{GAS}_{period(OLD)}.geojson", "null_old": cat / f"null_control_{GAS}_{period(OLD)}.json",
         "check_old": cat / f"null_control_{GAS}_{period(OLD)}_check.json", "region": ZAPSIB_GEOJSON}
    for k in ("pos_new", "neg_new"):
        f[f"{k}_manifest"] = v3lib.manifest_path(f[k])
    missing = [str(p) for p in f.values() if not p.exists()]
    out_json, out_md = out_dir / f"{out_name(new)}.json", out_dir / f"{out_name(new)}.md"
    if pn == period(OLD) and out_dir.resolve() == cat.resolve():
        raise SystemExit("самопроверка 2019-2025 пишется только в другую папку (--out-dir): файлы 2019-2025 не трогаются")
    if args.dry:
        print("нет входов:" if missing else "входы на месте", missing)
        print("выход:", out_json, out_md, "| контрольный год:", cy)
        return 0
    if missing:
        raise SystemExit(f"нет входов: {missing}")
    seg, ncp = sv.local_modules()
    from shapely.geometry import shape
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    shas_before = {k: v3lib.file_sha256(p) for k, p in f.items()}

    m_pos, m_neg = v3lib.check_raster_pair(f["pos_new"], f["neg_new"], {"layers_version": LAYERS, "gas": GAS,
                                                                        "years": list(new)})
    mo_pos, _ = v3lib.check_raster_pair(f["pos_old"], f["neg_old"], {"layers_version": LAYERS, "gas": GAS, "years": list(OLD)})
    if m_pos.get("params_hash") != mo_pos.get("params_hash"):
        raise SystemExit(f"растры {pn} и 2019-2025 построены по слоям с разным params_hash")
    thr = dict(seg.THRESHOLDS_BY_LAYERS[LAYERS][GAS])
    conf = dict(seg.CONFIDENCE_BY_LAYERS[LAYERS][GAS])
    seg.THRESHOLDS[GAS] = thr  # пороги 3.5.0 (рабочий набор и так 3.5.0; явная фиксация для отчёта)
    bands, tr, crs = {}, None, None
    for k in ("pos_new", "neg_new", "pos_old", "neg_old"):
        b, t, c = seg.load(f[k])
        if tr is not None and (t != tr or c != crs or b["wmax"].shape != bands["pos_new"]["wmax"].shape):
            raise SystemExit(f"{f[k].name}: сетка не совпала с {f['pos_new'].name}")
        bands[k], tr, crs = b, t, c
    consistency = {"positive": raster_consistency(bands["pos_new"], bands["pos_old"]),
                   "negative": raster_consistency(bands["neg_new"], bands["neg_old"])}
    above = {"positive": cells_above(bands["pos_new"], bands["pos_old"], thr["z_min"]),
             "negative": cells_above(bands["neg_new"], bands["neg_old"], thr["z_min"])}

    # сегментация периода тем же segment.segment, что в catalog_build.step_segment
    t0 = time.time()
    res = {s: seg.segment(bands[f"{s}_new"], tr, crs, GAS) for s in ("pos", "neg")}
    label = id_label(new)
    for s in ("pos", "neg"):
        for rec in res[s]["fields"] + res[s]["subcores"]:
            rec["position"] = ncp.position(rec["lon"], rec["lat"], zapsib)
            rec["tier"] = tier_of(rec["cells"])
            # id полей периода с меткой набора, чтобы не путать с id каталога 3.5.0 (нумерация по размеру своя)
            rec["id"] = rec["id"].replace(f"{GAS}-F", f"{GAS}-{label}-F")
            if rec.get("parent"):
                rec["parent"] = rec["parent"].replace(f"{GAS}-F", f"{GAS}-{label}-F")
        for rec in res[s]["fields"]:
            rec["confidence"] = seg.base_confidence(rec, conf)
    seconds_seg = round(time.time() - t0, 1)
    counts = {"positive": count_by(res["pos"]["fields"]), "negative": count_by(res["neg"]["fields"])}
    n_pi, n_ni = counts["positive"]["inside_region"]["total"], counts["negative"]["inside_region"]["total"]
    ratio_inside = {"negative": n_ni, "positive": n_pi, "ratio": (n_ni / n_pi) if n_pi else None,
                    "ci95": cc.share_interval(n_ni, n_pi)}
    subcores = Counter(r["position"] for r in res["pos"]["subcores"])
    conf_buf = sum(1 for r in res["pos"]["fields"] if r["position"] == "buffer" and r["confidence"] == "confident")
    seam = seam_check() if args.gee_seam_check else None

    # сверка с заключительным контролем периода (тот же код null_control_position, порог 3.5.0)
    chk = json.loads(f["check_new"].read_text(encoding="utf-8"))
    if chk["provenance"]["rasters"].get(f["pos_new"].name, {}).get("sha256") != shas_before["pos_new"] or \
            chk["provenance"]["rasters"].get(f["neg_new"].name, {}).get("sha256") != shas_before["neg_new"]:
        raise SystemExit(f"{f['check_new'].name}: контроль сделан по другим растрам")
    row = chk["rows"][0]
    if (float(row["threshold"]["z_min"]), int(row["threshold"]["min_cells"])) != (thr["z_min"], thr["min_cells"]):
        raise SystemExit(f"{f['check_new'].name}: порог {row['threshold']}, ожидается {thr}")
    for sign in ("positive", "negative"):
        for p in POSITIONS:
            if row[sign][p] != counts[sign][p]["total"]:
                raise SystemExit(f"{sign} {p}: сегментация {counts[sign][p]['total']}, контроль {row[sign][p]}")

    # развёртка нулевого контроля периода и 2019-2025 (отчёты null_control_position)
    def sweep(path: Path) -> dict:
        d = json.loads(path.read_text(encoding="utf-8"))
        rows = []
        for r in d["rows"]:
            rows.append({"z_min": float(r["threshold"]["z_min"]), "min_cells": int(r["threshold"]["min_cells"]),
                         "inside_pos": r["positive"]["inside_region"], "inside_neg": r["negative"]["inside_region"],
                         "ratio_inside": r.get("false_share_inside_exact"), "ci95": r["false_share_inside_ci95"],
                         "buffer_pos": r["positive"]["buffer"], "buffer_neg": r["negative"]["buffer"],
                         "ref_pos": r["positive"]["external_reference"], "ref_neg": r["negative"]["external_reference"],
                         "total_pos": r["positive"]["total"], "total_neg": r["negative"]["total"],
                         "inside_by_size_pos": r["positive"]["inside_by_size"],
                         "inside_by_size_neg": r["negative"]["inside_by_size"], "seconds": r.get("seconds")})
        return {"file": path.name, "run_id": d["provenance"].get("run_id"), "build_date": d.get("build_date"),
                "combos": d["provenance"]["control"]["combos"], "rows": rows,
                "threshold_by_rule": threshold_by_rule(d["rows"])}

    sw_new, sw_old = sweep(f["null_new"]), sweep(f["null_old"])
    r18 = next((r for r in sw_new["rows"] if abs(r["z_min"] - thr["z_min"]) < 1e-9), None)
    if r18 is None or (r18["inside_pos"], r18["inside_neg"]) != (n_pi, n_ni):
        raise SystemExit(f"развёртка {pn} при 1,8 не совпала с сегментацией")

    # состав против 3.5.0 SO₂: обе меры пакета чувствительности и статусы compare_catalog_versions
    base, base_prov = ccv.load_fields(f["src_old"])
    var = [fld_from_record(r, i) for i, r in enumerate(res["pos"]["fields"])]
    comp = sv.composition(base, var)
    src_old = json.loads(f["src_old"].read_text(encoding="utf-8"))
    props_old = {x["properties"]["id"]: x["properties"] for x in src_old["features"] if x["properties"].get("level") == "field"}

    def partners(fl: ccv.Fld, other: list) -> list:
        return [{"id": other[j].id, "share_own": round(inter / fl.area, 3), "share_other": round(inter / other[j].area, 3)}
                for j, inter in sorted(fl.overlaps.items(), key=lambda kv: -kv[1])]

    base_rows = []
    for b in base:
        a = attribution(props_old[b.id])
        a.update({"status": b.status, "mutual": sv.is_mutual(b, var, ccv.MATCH_SHARE), "any_overlap": bool(b.overlaps),
                  "partners": partners(b, var)})
        base_rows.append(a)
    var_rows = []
    for v in var:
        var_rows.append({"id": v.id, "lon": v.lon, "lat": v.lat, "cells": v.cells, "position": v.position, "tier": v.tier,
                         "wmax_max": v.wmax, "status": v.status, "mutual": sv.is_mutual(v, base, ccv.MATCH_SHARE),
                         "partners": partners(v, base)})
    # поля 3.5.0 по ячейкам растра: наибольший wmax и ячейки не ниже z_min в периоде и в 2019-2025
    lab, recs = field_raster(f["src_old"], list(tr)[:6], bands["pos_new"]["wmax"].shape)
    rec_idx = {r["id"]: i for i, r in enumerate(recs, 1)}
    for a in base_rows:
        sel = lab == rec_idx[a["id"]]
        wn, wo = bands["pos_new"]["wmax"][sel], bands["pos_old"]["wmax"][sel]
        a["wmax_max_" + nt] = None if not np.isfinite(wn).any() else round(float(np.nanmax(wn)), 2)
        a["cells_ge_zmin_" + nt] = int(np.sum(np.nan_to_num(wn, nan=-99) >= thr["z_min"]))
        a["cells_ge_zmin_" + tag(OLD)] = int(np.sum(np.nan_to_num(wo, nan=-99) >= thr["z_min"]))
    by_status = Counter(a["status"] for a in base_rows)
    ya_with, ya_without = by_year_activity(base_rows, cy)

    doc = {"gas": GAS, "layers_version": LAYERS, "period_new": pn, "period_old": period(OLD),
           "thresholds": thr, "confidence_rule": conf, "min_dist_km": seg.MIN_DIST_KM, "h_depth": seg.H_DEPTH,
           "tier_min_cells": TIER_MIN_CELLS, "false_max": FALSE_MAX,
           "raster_consistency": consistency, "seconds_segment": seconds_seg,
           "counts_new": counts, "counts_old_catalogue": count_by([{"position": p["position"], "cells": p["cells"]}
                                                                   for p in props_old.values()]),
           "subcores_new": dict(subcores), "confident_buffer_new_before_flags": conf_buf,
           "confident_buffer_old_before_flags": sum(1 for p in props_old.values() if p.get("position") == "buffer"
                                                    and int(p.get("core_above_confidence_z") or 0) >= conf["min_cells"]),
           "seam_check_gee": seam,
           "ratio_inside_new": ratio_inside, "null_check_new": {"file": f["check_new"].name, "verdict": chk.get("verdict"),
                                                                "run_id": chk["provenance"].get("run_id")},
           "sweep_new": sw_new, "sweep_old": sw_old,
           "composition": comp, "base_status": dict(by_status),
           "base_fields": base_rows, "new_fields": var_rows,
           "control_year": cy, "id_label": label, "cells_ge_zmin": above}
    if cy is not None:  # имена ключей версии 1.0 у 2019-2024: dependent_2025, years_active_with_2025, _without_2025
        doc[f"dependent_{cy}"] = dependent_on(base_rows, cy)
        doc[f"years_active_with_{cy}"] = ya_with
        doc[f"years_active_without_{cy}"] = ya_without
    shas_after = {k: v3lib.file_sha256(p) for k, p in f.items()}
    if shas_after != shas_before:
        raise SystemExit(f"входы изменились за время расчёта: {[k for k in f if shas_after[k] != shas_before[k]]}")
    doc["provenance"] = {"run_date": time.strftime("%Y-%m-%d"), "script": "src/py/v3/sensitivity_so2_2019_2024.py",
                         "script_version": SCRIPT_VERSION, "script_sha256": v3lib.file_sha256(Path(__file__)),
                         "command": "python src/py/v3/sensitivity_so2_2019_2024.py " + " ".join(sys.argv[1:]),
                         "params_hash": m_pos.get("params_hash"), "config_id": m_pos.get("config_id"),
                         "manifest_pos_new": m_pos, "manifest_neg_new": m_neg,
                         "catalog_old": {"file": f["src_old"].name, "catalog_hash": (src_old.get("config") or {}).get("catalog_hash"),
                                         "segmentation_hash": (src_old.get("config") or {}).get("segmentation_hash"),
                                         "fields": base_prov["fields"]},
                         "inputs": {p.name: shas_before[k] for k, p in f.items()},
                         "seconds_total": round(time.time() - t_start, 1)}
    doc["commands"] = [
        f"python src/py/v3/catalog_build.py --gas SO2 --steps pers --years {pn} --tiles 5 --mode yearly --min-years 2",
        f"python src/py/v3/catalog_build.py --gas SO2 --steps pers --years {pn} --tiles 5 --mode yearly --min-years 2 --negate",
        f"python src/py/v3/null_control_position.py --gas SO2 --years {pn} --combos {','.join(sw_new['combos'])}",
        f"python src/py/v3/null_control_position.py --gas SO2 --years {pn} --check",
        doc["provenance"]["command"]]
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_json.with_name(out_json.name + ".tmp")
    tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    os.replace(tmp, out_json)
    out_md.write_text("\n".join(report_lines(doc)) + "\n", encoding="utf-8")
    print(f"поля {pn}: {counts['positive']['total']} (равнина {n_pi}, отриц. {n_ni}); статусы базы {dict(by_status)}; "
          f"взаимная {comp['base']['matched']}/{comp['base']['n']}, любое {comp['any_overlap']['matched']}/{comp['any_overlap']['n']}"
          f" -> {out_json.name}, {out_md.name}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
