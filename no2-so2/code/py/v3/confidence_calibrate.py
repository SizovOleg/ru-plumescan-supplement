"""Калибровка уровня «уверенный» для полей буфера при фиксированных полях.

Решение архитектора 2026-09-30, вечер, п. 7 (docs/DNA_v3_interview.md); протокол ревью Астры
2026-09-30, раздел 3 (docs/v3/catalog_v340/astra_review_2026-09-30.md).

Класс «уверенный» в буфере определяется связным ядром сильных ячеек: наибольшая 8-связная
компонента ячеек поля с wmax >= confidence_z_min должна содержать не меньше confidence_min_cells
ячеек. Нынешнее правило (segment.stats: cells_z4 = число ячеек с wmax >= 4,0 в любом месте поля;
flag_artefacts.base_confidence и catalog_build.step_segment: cells_z4 >= 4) связности не проверяет.

Протокол:
  1. Положительный и отрицательный растры устойчивости сегментируются один раз при утверждённом
     z_min читаемой версии слоёв (segment.THRESHOLDS): поля фиксированы.
  2. Внутри полей перебирается только уровень t = confidence_z_min по сетке GRID_STEP
     от z_min до z_min + GRID_SPAN.
  3. Для буфера считается R(t) = (отрицательных полей буфера с ядром(t) >= 4) /
     (положительных полей буфера с ядром(t) >= 4) с интервалом Гарвуда 95 % (как в нулевом
     контроле); равнина и внешний эталон для сведения.
  4. Для сравнения те же числа по нынешнему правилу (сумма ячеек с wmax >= 4,0 без связности)
     и по правилу суммы на всей сетке.

Поля получаются той же разметкой, что в segment.segment до водораздела (8-связность ячеек
wmax >= z_min, не меньше min_cells). Совпадение с segment.segment (число полей, ячейки,
центроиды, cells_z4) и с числами заключительного нулевого контроля (null_control_*_check.json)
проверяется при каждом запуске; отказ при расхождении.

Вход: {catalog_dir}/pers_{gas}_{period}.tif и ..._neg.tif (полосы proto_persistence.BANDS),
граница равнины supplement/data/zapsib_boundary.geojson, отчёт null_control_{gas}_{period}_check.json,
для сведения sources_{gas}_{period}.geojson (имена полей и флаги артефактов).
Выход: {report_dir}/confidence_calibration_trial.md. Без обращения к GEE.

Использование:
    python src/py/v3/confidence_calibrate.py [--gases NO2,SO2] [--years 2019-2025] [--out ...]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
from pyproj import Transformer
from scipy import ndimage
from scipy import stats as sps

import confidence_rules  # правило понижения по флагам без GEE, общее с flag_artefacts (Астра 2026-10-10, P1 №9)

_REPO_ROOT = Path(__file__).resolve().parents[3]
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
CONFIDENCE_MIN_CELLS = 4  # минимум ячеек в связном ядре сильных ячеек (формулировка архитектора 2026-09-06)
CONNECTIVITY = 8  # связность ядра: 8 соседей, как у полей в segment.segment
GRID_STEP = 0.1
GRID_SPAN = 3.0
CURRENT_Z = 4.0  # уровень нынешнего правила: segment.stats считает cells_z4 по wmax >= 4,0
RATIO_MAX = 0.05  # правило DNA v3 для нулевого контроля: не выше 5 %
RULE_VERSION = "core-trial-2026-10-05"  # версия правила на время калибровки; рабочую назначает архитектор
STRUCTURE_8 = np.ones((3, 3), int)
POSITIONS = ("buffer", "inside_region", "external_reference")
SIGNS = ("positive", "negative")
RULES = ("core", "sum")


@dataclass
class FieldRec:
    """Поле при фиксированной сегментации: маска и wmax в рамке поля, центроид (как segment.stats),
    положение относительно равнины, знак растра, понижение по флагам (только у положительных полей
    с записью в каталоге)."""
    label: int
    cells: int
    mask: np.ndarray
    w: np.ndarray
    lon: float
    lat: float
    position: str = "buffer"
    sign: str = "positive"
    downgraded: bool = False

    def strong(self, t: float) -> np.ndarray:
        """Сильные ячейки поля на уровне t (NaN вне охвата сравнение не проходит)."""
        with np.errstate(invalid="ignore"):
            return self.mask & (self.w >= t)

    def cells_above(self, t: float) -> int:
        """Нынешнее правило: число сильных ячеек в любом месте поля (segment.stats, cells_z4 при t = 4,0)."""
        return int(self.strong(t).sum())

    def core_above(self, t: float) -> int:
        """Размер наибольшего связного ядра сильных ячеек."""
        return core_size(self.strong(t))


def label_fields(wmax: np.ndarray, z_min: float, min_cells: int,
                 z_med: np.ndarray | None = None, zmed_min: float | None = None) -> tuple[np.ndarray, int]:
    """Разметка полей как в segment.segment до водораздела: 8-связные области ячеек wmax >= z_min
    размером не меньше min_cells (при zmed_min ещё средняя медиана z области). Возвращает метки
    (0 вне полей, метки ndimage.label сохранены) и число полей."""
    with np.errstate(invalid="ignore"):
        hit = ~np.isnan(wmax) & (wmax >= z_min)
    labels, n = ndimage.label(hit, structure=STRUCTURE_8)
    if n == 0:
        return labels, 0
    idx = np.arange(1, n + 1)
    sizes = ndimage.sum(hit, labels, idx)
    keep = sizes >= min_cells
    if zmed_min is not None:
        if z_med is None:
            raise ValueError("порог медианы z задан, а полоса z_med не передана")
        zmed = ndimage.mean(np.nan_to_num(z_med, nan=-99), labels, idx)
        keep &= zmed >= zmed_min
    kept = idx[keep]
    return np.where(np.isin(labels, kept), labels, 0), int(len(kept))


def core_size(strong: np.ndarray) -> int:
    """Размер наибольшей 8-связной компоненты булевой маски (0, если маска пуста)."""
    lab, n = ndimage.label(strong, structure=STRUCTURE_8)
    if n == 0:
        return 0
    return int(np.bincount(lab.ravel())[1:].max())


def extract_fields(wmax: np.ndarray, labels: np.ndarray, tr, crs, position_fn: Callable[[float, float], str],
                   sign: str) -> list[FieldRec]:
    """Записи полей по разметке: рамка поля, маска, wmax в рамке, центроид как в segment.stats
    (среднее индексов ячеек + 0,5, затем в EPSG:4326, округление до 4 знаков) и положение
    по округлённым координатам, как у catalog_build и null_control_position."""
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    out = []
    for lab, sl in enumerate(ndimage.find_objects(labels), start=1):
        if sl is None:
            continue
        mask = labels[sl] == lab
        rows, cols = np.nonzero(mask)
        rows, cols = rows + sl[0].start, cols + sl[1].start
        x, y = tr * (cols.mean() + 0.5, rows.mean() + 0.5)
        lon, lat = to_ll.transform(x, y)
        lon, lat = round(float(lon), 4), round(float(lat), 4)
        out.append(FieldRec(label=lab, cells=int(mask.sum()), mask=mask, w=wmax[sl], lon=lon, lat=lat,
                            position=position_fn(lon, lat), sign=sign))
    return out


def field_key(lon: float, lat: float, cells: int) -> tuple[float, float, int]:
    """Ключ соответствия поля между разметками: центроид (4 знака) и число ячеек."""
    return (round(float(lon), 4), round(float(lat), 4), int(cells))


def count_fields(fields: list[FieldRec]) -> dict:
    """Число полей по знаку и положению (для сверки с нулевым контролем)."""
    out = {s: {p: 0 for p in POSITIONS} for s in SIGNS}
    for rec in fields:
        out[rec.sign][rec.position] += 1
    return out


def is_confident(rec: FieldRec, t: float, min_cells: int, rule: str) -> bool:
    """«Уверенный» на уровне t: связное ядро (rule = core) или сумма ячеек без связности (rule = sum)."""
    if rule == "core":
        return rec.core_above(t) >= min_cells
    if rule == "sum":
        return rec.cells_above(t) >= min_cells
    raise ValueError(f"неизвестное правило {rule!r}, ожидается одно из {RULES}")


def count_confident(fields: list[FieldRec], t: float, min_cells: int, rule: str) -> dict:
    """Число уверенных полей по знаку и положению при уровне t; у положительных полей буфера ещё число
    оставшихся уверенными после понижения по флагам (positive_after_flags)."""
    out = {s: {p: 0 for p in POSITIONS} for s in SIGNS}
    out["positive_after_flags"] = {p: 0 for p in POSITIONS}
    for rec in fields:
        if is_confident(rec, t, min_cells, rule):
            out[rec.sign][rec.position] += 1
            if rec.sign == "positive" and not rec.downgraded:
                out["positive_after_flags"][rec.position] += 1
    return out


def share_interval(k: int, n: int) -> list:
    """Интервал 95 % для k/n: точный интервал Пуассона (Гарвуд) для k, делённый на n.
    Та же формула, что null_control_position.share_interval (тот модуль тянет Earth Engine при
    импорте, поэтому формула повторена здесь и сверяется тестом на шов)."""
    if n <= 0:
        return [None, None]
    lo = 0.0 if k == 0 else sps.chi2.ppf(0.025, 2 * k) / 2
    hi = sps.chi2.ppf(0.975, 2 * k + 2) / 2
    return [round(lo / n, 4), round(hi / n, 4)]


def ratio_row(counts: dict, position: str) -> dict:
    """Отношение отрицательных уверенных полей к положительным в данном положении с интервалом."""
    pos, neg = counts["positive"][position], counts["negative"][position]
    return {"positive": pos, "negative": neg, "positive_after_flags": counts["positive_after_flags"][position],
            "ratio": (neg / pos) if pos else None, "ci95": share_interval(neg, pos)}


def level_grid(z_min: float, step: float = GRID_STEP, span: float = GRID_SPAN) -> list[float]:
    """Сетка уровней от z_min до z_min + span включительно с шагом step, без накопления ошибки float."""
    n = int(round(span / step))
    return [round(z_min + k * step, 6) for k in range(n + 1)]


def sweep(fields: list[FieldRec], levels: list[float], min_cells: int, rule: str) -> list[dict]:
    """Развёртка уровня t при фиксированных полях: на каждом уровне числа уверенных полей и отношения
    по положениям."""
    rows = []
    for t in levels:
        c = count_confident(fields, t, min_cells, rule)
        rows.append({"t": t, "rule": rule, "min_cells": min_cells, "counts": c,
                     **{p: ratio_row(c, p) for p in POSITIONS}})
    return rows


def recommend(rows: list[dict], ratio_max: float = RATIO_MAX, position: str = "buffer",
              z_min: float | None = None) -> dict:
    """Наименьший уровень сетки, при котором отношение в данном положении не выше ratio_max (first);
    то же среди уровней строго выше z_min (first_above_z_min: при t = z_min уверенным становится каждое
    поле, класс пуст по смыслу); наименьший уровень, с которого правило держится на всех уровнях выше
    (stable_from); наименьший уровень, где и верхняя граница интервала не выше ratio_max (first_upper_ok).
    Уровни без положительных уверенных полей (отношение не определено) не считаются ни проходящими,
    ни нарушающими."""
    informative = [r for r in rows if r[position]["ratio"] is not None]
    passing = [r["t"] for r in informative if r[position]["ratio"] <= ratio_max]
    above = [t for t in passing if z_min is None or t > z_min + 1e-9]
    upper_ok = [r["t"] for r in informative if r[position]["ci95"][1] is not None and r[position]["ci95"][1] <= ratio_max]
    stable = None
    for i, r in enumerate(informative):
        if all(x[position]["ratio"] <= ratio_max for x in informative[i:]):
            stable = r["t"]
            break
    return {"first": passing[0] if passing else None, "first_above_z_min": above[0] if above else None,
            "stable_from": stable, "first_upper_ok": upper_ok[0] if upper_ok else None,
            "last_informative": informative[-1]["t"] if informative else None}


def check_against_segment(recs: list[FieldRec], seg_fields: list[dict], what: str) -> int:
    """Шов с segment.segment: тот же набор полей (центроид и ячейки) и тот же cells_z4 у каждого.
    Возвращает число сверенных полей; отказ при любом расхождении."""
    mine = {field_key(r.lon, r.lat, r.cells): r for r in recs}
    theirs = {field_key(f["lon"], f["lat"], f["cells"]): f for f in seg_fields}
    if set(mine) != set(theirs):
        only_mine, only_theirs = sorted(set(mine) - set(theirs)), sorted(set(theirs) - set(mine))
        raise SystemExit(f"{what}: поля не совпали с segment.segment: только здесь {only_mine[:5]}, "
                         f"только там {only_theirs[:5]} (всего {len(mine)} и {len(theirs)})")
    # segment.stats пишет сумму сильных ячеек на уровне своего правила (cells_above_confidence_z; у архивов
    # 3.3.0 и 3.4.0 это прежний cells_z4 при 4,0); сверяем на том же уровне
    def theirs_level(f: dict) -> float:
        return float(f.get("confidence_z_min", CURRENT_Z))

    def theirs_cells(f: dict) -> int | None:
        return f.get("cells_above_confidence_z", f.get("cells_z4"))

    bad = [(k, mine[k].cells_above(theirs_level(theirs[k])), theirs_cells(theirs[k])) for k in mine
           if mine[k].cells_above(theirs_level(theirs[k])) != theirs_cells(theirs[k])]
    if bad:
        raise SystemExit(f"{what}: число сильных ячеек не совпало с segment.stats у {len(bad)} полей, например {bad[:3]}")
    # у версий с правилом «ядро» stats пишет и размер связного ядра на своём уровне: сверяем и его
    # (ревью Астры 2026-10-06, Д1: калибровка и производственные поля должны иметь одно ядро)
    bad_core = [(k, mine[k].core_above(theirs_level(theirs[k])), theirs[k]["core_above_confidence_z"]) for k in mine
                if theirs[k].get("core_above_confidence_z") is not None
                and mine[k].core_above(theirs_level(theirs[k])) != theirs[k]["core_above_confidence_z"]]
    if bad_core:
        raise SystemExit(f"{what}: размер ядра не совпал с segment.stats у {len(bad_core)} полей, например {bad_core[:3]}")
    return len(mine)


def check_against_null_control(fields: list[FieldRec], doc: dict, thr: dict, what: str) -> dict:
    """Сверка числа полей по положению с заключительным нулевым контролем той же пары растров
    при том же пороге (catalog_build.required_null_check берёт тот же отчёт)."""
    row = doc["rows"][0]
    got_thr = row["threshold"]
    if (float(got_thr["z_min"]), int(got_thr["min_cells"]), got_thr["zmed_min"]) != \
            (float(thr["z_min"]), int(thr["min_cells"]), thr["zmed_min"]):
        raise SystemExit(f"{what}: контроль сделан при пороге {got_thr}, здесь {thr}")
    got = count_fields(fields)
    expect = {s: {p: row[s][p] for p in POSITIONS} for s in SIGNS}
    if got != expect:
        raise SystemExit(f"{what}: число полей {got} не совпало с нулевым контролем {expect}")
    return expect


def apply_catalog_flags(fields: list[FieldRec], src: dict, expect_params_hash: str | None) -> dict:
    """Имена полей каталога и понижение по флагам для положительных полей по единому правилу
    confidence_rules.downgraded (то же, что ставит уверенность в flag_artefacts: regional_bias всегда; прочие
    флаги у записей без объекта и у смежных полей). Соответствие по центроиду и числу ячеек; у каталога
    должен быть тот же params_hash слоёв, что у растра. Возвращает ключ -> запись каталога."""
    feats = [f["properties"] for f in src["features"] if f["properties"].get("level") == "field"]
    if feats and expect_params_hash and feats[0].get("params_hash") != expect_params_hash:
        raise SystemExit(f"каталог собран по слоям params_hash {str(feats[0].get('params_hash'))[:8]}, "
                         f"растр {str(expect_params_hash)[:8]}")
    by_key = {field_key(p["lon"], p["lat"], p["cells"]): p for p in feats}
    matched = 0
    for rec in fields:
        if rec.sign != "positive":
            continue
        p = by_key.get(field_key(rec.lon, rec.lat, rec.cells))
        if p is None:
            raise SystemExit(f"поле {rec.lon} {rec.lat} ({rec.cells} яч.) не найдено в каталоге")
        matched += 1
        rec.downgraded = confidence_rules.downgraded(p)
    if matched != len(feats):
        raise SystemExit(f"в каталоге {len(feats)} полей, сопоставлено {matched}")
    return by_key


def check_after_flags(fields: list[FieldRec], catalog: dict, t: float, min_cells: int, what: str) -> int:
    """Шов с каталогом после флагов: положительные поля буфера, уверенные по ядру на уровне t каталога и не
    пониженные (apply_catalog_flags), поимённо те же, что поля буфера каталога с confidence = confident.
    Совпадения одного числа мало (расхождения могут взаимно погаситься). Возвращает их число; отказ при
    расхождении."""
    mine = {field_key(r.lon, r.lat, r.cells) for r in fields if r.sign == "positive" and r.position == "buffer"
            and is_confident(r, t, min_cells, "core") and not r.downgraded}
    theirs = {k for k, p in catalog.items() if p.get("position") == "buffer" and p.get("confidence") == "confident"}
    if mine != theirs:
        name = lambda keys: sorted(str(catalog.get(k, {}).get("id", k)) for k in keys)[:8]  # noqa: E731
        raise SystemExit(f"{what}: уверенные поля буфера после флагов ({len(mine)}) не совпали с каталогом "
                         f"({len(theirs)}): лишние {name(mine - theirs)}, нет {name(theirs - mine)}")
    return len(mine)


def disagreements(fields: list[FieldRec], t: float, min_cells: int, catalog: dict) -> list[dict]:
    """Поля, уверенные по сумме ячеек, но не по связному ядру на уровне t (обратное невозможно:
    ядро не больше суммы)."""
    out = []
    for rec in fields:
        s, c = rec.cells_above(t), rec.core_above(t)
        if s >= min_cells > c:
            p = catalog.get(field_key(rec.lon, rec.lat, rec.cells), {}) if rec.sign == "positive" else {}
            out.append({"sign": rec.sign, "position": rec.position, "id": p.get("id"), "name": p.get("object_name"),
                        "cells": rec.cells, "lon": rec.lon, "lat": rec.lat, "cells_above": s, "core_above": c,
                        "wmax_max": round(float(np.nanmax(rec.w[rec.mask])), 2)})
    return out


def run_gas(gas: str, years: tuple[int, int], zapsib, min_cells: int = CONFIDENCE_MIN_CELLS) -> dict:
    """Протокол для одного газа на паре растров читаемой версии слоёв; все сверки внутри."""
    import segment as seg  # noqa: E402  (тянет инициализацию Earth Engine, вычислений в GEE нет)
    import v3lib  # noqa: E402
    from null_control_position import position  # noqa: E402

    seg.assert_thresholds_for(v3lib.ALGORITHM_VERSION)
    thr = dict(seg.THRESHOLDS[gas])
    period = f"{years[0]}-{years[1]}"
    cat, docs = v3lib.catalog_dir(), v3lib.report_dir()
    pos_tif, neg_tif = cat / f"pers_{gas}_{period}.tif", cat / f"pers_{gas}_{period}_neg.tif"
    m_pos, m_neg = v3lib.check_raster_pair(pos_tif, neg_tif, {"layers_version": v3lib.ALGORITHM_VERSION,
                                                              "gas": gas, "years": list(years)})
    rep = docs / f"null_control_{gas}_{period}_check.json"
    if not rep.exists():
        raise SystemExit(f"нет {rep.name}: сначала null_control_position --check при принятом пороге")
    doc = json.loads(rep.read_text(encoding="utf-8"))
    if doc.get("verdict") != "ok":
        raise SystemExit(f"{rep.name}: заключительный контроль не пройден ({doc.get('verdict')})")
    shas = {}
    for tif in (pos_tif, neg_tif):
        shas[tif.name] = v3lib.file_sha256(tif)
        if (doc["provenance"]["rasters"].get(tif.name) or {}).get("sha256") != shas[tif.name]:
            raise SystemExit(f"{rep.name}: контроль сделан по другому {tif.name}")

    t0 = time.time()
    fields: list[FieldRec] = []
    checked = {}
    for sign, tif in (("positive", pos_tif), ("negative", neg_tif)):
        b, tr, crs = seg.load(tif)
        labels, _ = label_fields(b["wmax"], thr["z_min"], thr["min_cells"], b["z_med"], thr["zmed_min"])
        recs = extract_fields(b["wmax"], labels, tr, crs, lambda lon, lat: position(lon, lat, zapsib), sign)
        with warnings.catch_warnings():
            # segment.stats усредняет полосу clean, пустую у полей вне охвата маски: предупреждение numpy
            # «Mean of empty slice» относится к сверочному вызову, не к калибровке
            warnings.simplefilter("ignore", RuntimeWarning)
            seg_fields = seg.segment(b, tr, crs, gas)["fields"]
        checked[sign] = check_against_segment(recs, seg_fields, f"{gas} {sign}")
        fields += recs
    expect = check_against_null_control(fields, doc, thr, gas)
    src_path = cat / f"sources_{gas}_{period}.geojson"
    catalog = {}
    after_check = None
    if src_path.exists():
        catalog = apply_catalog_flags(fields, json.loads(src_path.read_text(encoding="utf-8")), m_pos.get("params_hash"))
        conf = seg.CONFIDENCE.get(gas) or {}
        if conf.get("rule") == "core":  # уровень каталога по правилу ядра: колонка «после флагов» сверяется поимённо
            after_check = {"t": float(conf["z"]), "min_cells": int(conf["min_cells"]),
                           "buffer_confident": check_after_flags(fields, catalog, float(conf["z"]), int(conf["min_cells"]), gas),
                           "rule": confidence_rules.DOWNGRADE_TEXT}

    levels = level_grid(thr["z_min"])
    rows = {rule: sweep(fields, levels, min_cells, rule) for rule in RULES}
    current = count_confident(fields, CURRENT_Z, min_cells, "sum")
    current_row = {"t": CURRENT_Z, "rule": "sum", "min_cells": min_cells, "counts": current,
                   **{p: ratio_row(current, p) for p in POSITIONS}}
    snapshot = {"rule_version": RULE_VERSION, "levels": levels, "min_cells": min_cells, "connectivity": CONNECTIVITY,
                "current_rule": {"z": CURRENT_Z, "min_cells": min_cells, "connectivity": None},
                "thresholds": thr, "ratio_max": RATIO_MAX, "region": ZAPSIB_GEOJSON.name if zapsib is not None else None}
    snap_sha8 = hashlib.sha256(json.dumps(snapshot, sort_keys=True).encode("utf-8")).hexdigest()[:8]
    prov = {k: m_pos.get(k) for k in v3lib.PAIR_KEYS}
    prov.update({"layers_version": v3lib.ALGORITHM_VERSION, "control": snapshot, "control_sha8": snap_sha8,
                 "run_id": f"{prov.get('config_id')}_{gas}_{period}_{str(prov.get('params_hash'))[:8]}_conf{snap_sha8}",
                 "rasters": {k: {"sha256": v} for k, v in shas.items()}, "null_check": rep.name,
                 "null_check_run_id": doc["provenance"].get("run_id"), "catalog": src_path.name if catalog else None})
    out = {"gas": gas, "period": period, "thresholds": thr, "min_cells": min_cells, "levels": levels,
           "fields": expect, "checked_against_segment": checked, "rows": rows, "current": current_row,
           "flags_applied": bool(catalog),  # без каталога колонка «после флагов» не рассчитана (Астра 2026-10-06)
           "after_flags_check": after_check,
           "disagreements_current": disagreements(fields, CURRENT_Z, min_cells, catalog),
           "recommend": {p: recommend(rows["core"], position=p, z_min=thr["z_min"]) for p in ("buffer", "inside_region")},
           "recommend_sum": recommend(rows["sum"], position="buffer", z_min=thr["z_min"]),
           "provenance": prov, "seconds": round(time.time() - t0)}
    r = out["recommend"]["buffer"]
    print(f"{gas}: поля {expect}; сетка {levels[0]:.1f}-{levels[-1]:.1f}; первый t с R <= {pct(RATIO_MAX, 0)} в буфере: "
          f"{fmt_level(r['first'])}, строго выше z_min {fmt_level(r['first_above_z_min'])}, устойчиво с "
          f"{fmt_level(r['stable_from'])}, верхняя граница интервала тоже не выше с {fmt_level(r['first_upper_ok'])}; "
          f"{out['seconds']} с", flush=True)
    return out


def pct(v: float | None, nd: int = 1) -> str:
    return "?" if v is None else f"{100 * v:.{nd}f} %"


def fmt_level(v: float | None) -> str:
    return "нет" if v is None else f"{v:.1f}"


def fmt_row(r: dict, label: str | None = None, flags_known: bool = True) -> str:
    """Строка таблицы развёртки: буфер, равнина, после флагов; первая колонка уровень или подпись правила."""
    b, i = r["buffer"], r["inside_region"]
    lo, hi = b["ci95"]
    return (f"| {label if label is not None else fmt_level(r['t'])} | {b['positive']} | {b['negative']} | {pct(b['ratio'])} | "
            f"{pct(lo)} - {pct(hi)} | {i['positive']} / {i['negative']} ({pct(i['ratio'])}) | "
            f"{b['positive_after_flags'] if flags_known else 'не рассчитано'} |")


def report_lines(results: list[dict]) -> list[str]:
    """Отчёт в формате markdown (русский, без тире)."""
    version = results[0]["provenance"]["layers_version"] if results else v3lib.ALGORITHM_VERSION
    # заголовок и статус прогона по версии слоёв из происхождения, не зашиты (ревью Астры 2026-10-06, P2)
    status = ("Растры 3.4.0 остаются архивом (п. 2 того же решения), поэтому это проверка протокола и порядок "
              "величин; рабочее число подбирается заново на растрах слоёв 3.5.0."
              if version == "3.4.0" else
              f"Рабочий прогон на растрах слоёв {version}; уровень утверждает архитектор, принятый набор хранится в "
              "`segment.CONFIDENCE_BY_LAYERS` и входит в блок правила config каталога.")
    thr_text = "; ".join(f"{r['gas']} {r['thresholds']['z_min']:.1f}".replace(".", ",") for r in results)
    flags_any = any(r["provenance"].get("catalog") for r in results)
    lines = [f"# Калибровка уровня «уверенный» в буфере при фиксированных полях (слои {version}"
             + (", пробный прогон" if version == "3.4.0" else "") + ")", "",
             f"Дата прогона: {time.strftime('%Y-%m-%d')}. Решение архитектора 2026-09-30 (вечер), п. 7: класс "
             "«уверенный» в буфере определяется связным ядром сильных ячеек, уровень калибруется нулевым "
             f"контролем при фиксированных полях (протокол ревью Астры 2026-09-30, раздел 3). {status} "
             "Скрипт `src/py/v3/confidence_calibrate.py`, тесты `tests/sanity/test_confidence_calibrate.py`.", "",
             "## Протокол", "",
             "1. Положительный и отрицательный растры устойчивости сегментируются один раз при утверждённом z_min "
             f"слоёв {version} ({thr_text}; ядро не меньше 4 ячеек, без фильтра медианы): поля фиксированы. "
             "Разметка повторяет `segment.segment` до водораздела (8-связность ячеек wmax >= z_min); совпадение "
             "с `segment.segment` по числу полей, ячейкам, центроидам и `cells_z4` и с числами заключительного "
             "нулевого контроля проверено при прогоне (отказ при расхождении).",
             f"2. Внутри полей перебирается только уровень t = confidence_z_min по сетке с шагом {GRID_STEP:.1f} от z_min до "
             f"z_min + {GRID_SPAN:.1f} ({int(round(GRID_SPAN / GRID_STEP)) + 1} уровень). Поле уверенное, если наибольшая "
             f"{CONNECTIVITY}-связная компонента ячеек поля с wmax >= t содержит не меньше {CONFIDENCE_MIN_CELLS} ячеек "
             "(правило «ядро»). При t = z_min ядро совпадает с самим полем (поле по построению связное и не меньше "
             "4 ячеек), и уверенным становится каждое поле: этот уровень показывает лишь долю ложных среди полей.",
             "3. R(t) = (отрицательных полей буфера, уверенных при t) / (положительных полей буфера, уверенных при t); "
             "интервал 95 % Пуассона (Гарвуд) для числа отрицательных полей, делённый на число положительных, как в "
             "нулевом контроле; при малом числе положительных полей верхняя граница может превышать 100 %. Равнина "
             "для сведения.",
             f"4. Для сравнения нынешнее правило: сумма ячеек с wmax >= {CURRENT_Z:.1f} в любом месте поля не меньше "
             f"{CONFIDENCE_MIN_CELLS} (`cells_z4`, без связности), и то же правило суммы на всей сетке.",
             "5. Колонка «после флагов»: положительные поля буфера, оставшиеся уверенными после понижения по "
             "флагам артефактов каталога по тому же правилу, что ставит уверенность каталога "
             f"(`confidence_rules.downgraded`, с 2026-10-11 одно определение с `flag_artefacts`: `{confidence_rules.DOWNGRADE_TEXT}`). "
             "У отрицательных полей флагов нет (ковариаты для них не считались), поэтому "
             "отношение после флагов не определено и не приводится."
             + ("" if flags_any else " Каталога этой версии ещё нет, флаги не применялись: в колонке «не рассчитано»."), "",
             "R есть отношение чисел полей, а не вероятность ошибки отдельного поля; это нижняя оценка доли "
             "не-источников, односторонние положительные артефакты (дым, рельеф) зеркальный контроль не видит.", ""]
    for res in results:
        gas, thr, prov = res["gas"], res["thresholds"], res["provenance"]
        f = res["fields"]
        flags_known = bool(prov.get("catalog"))  # без каталога понижение по флагам не применялось
        lines += [f"## {gas} {res['period']}", "",
                  f"Происхождение: слои {prov['layers_version']}, params_hash `{str(prov.get('params_hash'))[:8]}`, "
                  f"config_id `{prov.get('config_id')}`, режим {prov.get('mode')}, лет не менее {prov.get('min_years')}, "
                  f"run_id `{prov['run_id']}`; sha256 растров: "
                  + ", ".join(f"{k} `{v['sha256'][:12]}`" for k, v in prov["rasters"].items())
                  + f"; заключительный контроль `{prov['null_check']}` (run_id `{prov['null_check_run_id']}`)"
                  + (f"; имена и флаги из `{prov['catalog']}`" if prov.get("catalog") else "") + ".", "",
                  f"Поля при z >= {thr['z_min']:.1f}, ядро >= {thr['min_cells']} (положительных / отрицательных): "
                  f"равнина {f['positive']['inside_region']} / {f['negative']['inside_region']}, "
                  f"буфер {f['positive']['buffer']} / {f['negative']['buffer']}, "
                  f"эталон {f['positive']['external_reference']} / {f['negative']['external_reference']}; "
                  f"совпадает с `null_control_{gas}_{res['period']}_check.md` и с `segment.segment` "
                  f"({res['checked_against_segment']['positive']} + {res['checked_against_segment']['negative']} полей сверено)."
                  + (f" Колонка «после флагов» сверена с каталогом поимённо: при t = {res['after_flags_check']['t']:.1f} "
                     f"уверенных полей буфера после флагов {res['after_flags_check']['buffer_confident']}, те же поля, что "
                     "с confidence = confident в каталоге." if res.get("after_flags_check") else ""), "",
                  f"### Правило «ядро»: {CONNECTIVITY}-связная компонента ячеек wmax >= t не меньше {res['min_cells']} ячеек", "",
                  "| t | буфер: полож. уверенных | буфер: отриц. уверенных | R | интервал 95 % | равнина: полож. / отриц. (R) | буфер полож. после флагов |",
                  "|---|---|---|---|---|---|---|"]
        lines += [fmt_row(r, flags_known=flags_known) for r in res["rows"]["core"]]
        cur = res["current"]
        lines += ["", f"Нынешнее правило (сумма ячеек с wmax >= {CURRENT_Z:.1f} не меньше {res['min_cells']}, без связности, `cells_z4`):", "",
                  "| правило | буфер: полож. уверенных | буфер: отриц. уверенных | R | интервал 95 % | равнина: полож. / отриц. (R) | буфер полож. после флагов |",
                  "|---|---|---|---|---|---|---|",
                  fmt_row(cur, f"сумма >= {res['min_cells']} при {CURRENT_Z:.1f} (нынешнее)", flags_known)]
        core_at_current = next((r for r in res["rows"]["core"] if abs(r["t"] - CURRENT_Z) < 1e-9), None)
        if core_at_current is not None:
            lines.append(fmt_row(core_at_current, f"ядро >= {res['min_cells']} при {CURRENT_Z:.1f}", flags_known))
        dis = res["disagreements_current"]
        lines += ["", f"Поля, уверенные по сумме при {CURRENT_Z:.1f}, но не по ядру (ядро не больше суммы, обратных случаев нет): "
                  f"{len(dis)}" + (":" if dis else ".")]
        if dis:
            lines += ["", f"| знак | положение | поле | объект | ячеек | wmax макс. | ячеек >= {CURRENT_Z:.1f} | ядро >= {CURRENT_Z:.1f} |",
                      "|---|---|---|---|---|---|---|---|"]
            for d in sorted(dis, key=lambda d: (d["sign"], d["position"], -d["cells"])):
                lines.append(f"| {d['sign']} | {d['position']} | {d['id'] or '?'} | {d['name'] or ''} | {d['cells']} | "
                             f"{d['wmax_max']:.2f} | {d['cells_above']} | {d['core_above']} |")
        lines += ["", "### Сравнение правил в буфере по сетке (полож. / отриц., R)", "",
                  "| t | ядро | сумма |", "|---|---|---|"]
        for rc, rs in zip(res["rows"]["core"], res["rows"]["sum"]):
            bc, bs = rc["buffer"], rs["buffer"]
            lines.append(f"| {fmt_level(rc['t'])} | {bc['positive']} / {bc['negative']} ({pct(bc['ratio'])}) | "
                         f"{bs['positive']} / {bs['negative']} ({pct(bs['ratio'])}) |")
        rb, ri, rs_ = res["recommend"]["buffer"], res["recommend"]["inside_region"], res["recommend_sum"]
        lines += ["", f"Правило «ядро», буфер: первый уровень сетки с R <= {pct(RATIO_MAX, 0)}: {fmt_level(rb['first'])}, "
                  f"первый строго выше z_min: {fmt_level(rb['first_above_z_min'])}; правило держится на всех уровнях с "
                  f"положительными уверенными полями начиная с {fmt_level(rb['stable_from'])} (последний такой уровень "
                  f"{fmt_level(rb['last_informative'])}); первый уровень, где и верхняя граница интервала не выше {pct(RATIO_MAX, 0)}: "
                  f"{fmt_level(rb['first_upper_ok'])}. Равнина: первый уровень {fmt_level(ri['first'])}, устойчиво с "
                  f"{fmt_level(ri['stable_from'])}. Правило «сумма», буфер: первый уровень {fmt_level(rs_['first'])}, строго выше "
                  f"z_min {fmt_level(rs_['first_above_z_min'])}, устойчиво с {fmt_level(rs_['stable_from'])}."]
        lines.append("")
    lines += ["## Рекомендация (решение за архитектором)", ""]
    for res in results:
        rb = res["recommend"]["buffer"]
        cur = res["current"]["buffer"]
        z_min = res["thresholds"]["z_min"]
        if rb["first"] is None:
            lines.append(f"- {res['gas']}: ни один уровень сетки не даёт R <= {pct(RATIO_MAX, 0)} в буфере при наличии "
                         f"положительных уверенных полей; нужен уровень вне сетки или другое правило.")
            continue
        parts = []
        for key, what in (("first", "наименьший уровень сетки с R не выше"), ("first_above_z_min", "наименьший уровень строго выше z_min с R не выше")):
            t = rb[key]
            if t is None or (key == "first_above_z_min" and abs(t - rb["first"]) < 1e-9):
                continue
            b = next(r for r in res["rows"]["core"] if abs(r["t"] - t) < 1e-9)["buffer"]
            lo, hi = b["ci95"]
            parts.append(f"{what} {pct(RATIO_MAX, 0)}: confidence_z_min = {t:.1f} (z_min + {t - z_min:.1f}), уверенных полей "
                         f"буфера {b['positive']} положительных / {b['negative']} отрицательных, R = {pct(b['ratio'])}, "
                         f"интервал {pct(lo)} - {pct(hi)}")
        if rb["first_upper_ok"] is not None:
            b = next(r for r in res["rows"]["core"] if abs(r["t"] - rb["first_upper_ok"]) < 1e-9)["buffer"]
            parts.append(f"верхняя граница интервала не выше {pct(RATIO_MAX, 0)} впервые при {rb['first_upper_ok']:.1f} "
                         f"({b['positive']} / {b['negative']}, интервал до {pct(b['ci95'][1])})")
        else:
            parts.append(f"уровня, где и верхняя граница интервала не выше {pct(RATIO_MAX, 0)}, на сетке нет")
        lines.append(f"- {res['gas']}: " + "; ".join(parts)
                     + (f"; правило держится при всех уровнях от {rb['stable_from']:.1f}" if rb["stable_from"] is not None else "")
                     + f". Нынешнее правило (сумма при {CURRENT_Z:.1f}): {cur['positive']} / {cur['negative']}, R = {pct(cur['ratio'])}.")
    lines += ["", "Предложение агента: взять наименьший уровень сетки строго выше z_min, при котором R в буфере не выше "
              f"{pct(RATIO_MAX, 0)} (уровень z_min сам по себе класса не образует). Интервал Гарвуда у малых чисел широк, "
              "поэтому выбор по точечной оценке означает «правило не отвергнуто», а не «доказано», как и для z_min "
              "(`thresholds_v340_check.md`). Какой уровень принять (первый проходящий, устойчивый, уровень с проходящей "
              "верхней границей или нынешний 4,0 как исторический консервативный), решает архитектор; числа будут "
              "пересчитаны на растрах 3.5.0 тем же скриптом.", "",
              "## Предлагаемый блок конфигурации каталога (в catalog_hash; не внесён, ждёт решения)", "",
              "```", "confidence_rule_version: core-<дата решения>", "confidence_z_min: <уровень по решению, по версии слоёв, как z_min>",
              f"confidence_min_cells: {CONFIDENCE_MIN_CELLS}", f"confidence_connectivity: {CONNECTIVITY}  (наибольшая связная компонента; null = сумма без связности)",
              f"confidence_downgrade: {confidence_rules.DOWNGRADE_TEXT}",
              "flags_version: flag_artefacts.FLAGS_VERSION; flag_thresholds, high_sza_flag_from, terrain_field_min_m: по газу", "```", "",
              "Изменения кода после решения: `segment.stats` вместо `cells_z4` пишет `cells_above_confidence_z` и "
              "`core_above_confidence_z` (размер связного ядра) при уровне из конфигурации; `flag_artefacts.base_confidence` "
              "и `catalog_build.step_segment` читают ядро; `flag_artefacts` сверяет блок правила с `config` файла источников "
              "перед перезаписью уверенности."]
    return lines


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--out", default=None, help="путь отчёта; по умолчанию {report_dir}/confidence_calibration_trial.md")
    args = ap.parse_args()
    import v3lib  # noqa: E402
    from shapely.geometry import shape  # noqa: E402

    years = tuple(int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"]) \
        if ZAPSIB_GEOJSON.exists() else None
    if zapsib is None:
        raise SystemExit(f"нет границы равнины {ZAPSIB_GEOJSON}: положение полей не определить")
    results = [run_gas(gas.strip(), years, zapsib) for gas in args.gases.split(",") if gas.strip()]
    out = Path(args.out) if args.out else v3lib.report_dir() / "confidence_calibration_trial.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(report_lines(results)) + "\n", encoding="utf-8")
    print("записано ->", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
