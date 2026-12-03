"""Пакет чувствительности каталога 3.5.0 к параметрам выделения полей (задача 5.9 change
no2-so2-monthly-layers-v340; каркас статьи article/v3_sources/outline.ru.md, раздел 4.5).

Растры устойчивости 3.5.0 (положительный и отрицательный) не пересчитываются: варьируются только параметры
локальной сегментации вокруг утверждённых (segment.THRESHOLDS_BY_LAYERS и CONFIDENCE_BY_LAYERS для 3.5.0):

- порог выделения z_min ± 0,2 и ± 0,4 (NO₂ 2,4-3,2; SO₂ 1,4-2,2; точка SO₂ 1,2 не считается: вне сетки ± 0,4,
  а в развёртке нулевого контроля занимает больше часа) при минимуме ячеек поля 4 и 8;
- уровень «уверенный» буфера t ± 0,1 и ± 0,2 вокруг 3,5 (NO₂) и 1,9 (SO₂) при фиксированных полях базового порога.

Единица счёта (DNA v3 §4.1 в редакции 3.2): исходные 8-связные поля ячеек wmax >= z_min от min_cells ячеек до
водораздела; подъядра отдельными полями не считаются, поэтому водораздел не выполняется. Разметка полей та же,
что в segment.segment до водораздела (confidence_calibrate.label_fields и extract_fields, центроид и положение
как у каталога через null_control_position.position); полигоны полей той же функцией segment.polygons_from_labels.

Для каждого варианта: число полей по положению (равнина, буфер, эталон) и ярусу (кандидат 4-7 ячеек, каталог от
8), отношение отрицательных полей к положительным на равнине с интервалом Гарвуда 95 % (как в нулевом контроле),
число уверенных полей буфера (связное ядро не меньше 4 ячеек при уровне t, до понижения по флагам) на обоих
растрах, устойчивость состава: доля полей базового каталога (sources_{gas}.geojson), у которых есть поле варианта
со взаимной долей пересечения не меньше 50 % (compare_catalog_versions.intersect и assign_status, полигоны в
EPSG:6931). Для вариантов уровня t: уверенные поля буфера на обоих растрах, после флагов каталога (понижение
единым правилом confidence_rules.downgraded, как в flag_artefacts; с версии 1.1, 2026-10-11), смена класса.

Сверки базового варианта (отказ при расхождении): поля и сильные ячейки совпадают с каталогом (segment.segment в
сборке каталога; confidence_calibrate.check_against_segment), числа по положению совпадают с заключительным
нулевым контролем (check_against_null_control), положения и ярусы совпадают с каталогом, каждое поле каталога
находит себя (взаимная доля не меньше 50 %), число уверенных полей буфера до флагов совпадает с каталогом, уверенные
поля буфера после флагов поимённо те же, что в каталоге (confidence_calibrate.check_after_flags).

Варианты min_years (и других параметров критерия устойчивости) требуют пересчёта растров на GEE и в пакет не
входят. Без обращения к GEE: segment при импорте тянет proto_persistence с ee.Initialize, на время импорта он
заменён заглушкой (local_modules), после импорта ee не инициализирован.

Ход выполнения печатается с flush; результат пишется в json после каждого варианта, --resume продолжает
прерванный запуск (входы и снимок параметров обязаны совпасть).

Вход (не меняется): {catalog_dir}/pers_{gas}_2019-2025.tif и _neg.tif с манифестами, sources_{gas}_2019-2025.geojson,
null_control_{gas}_2019-2025_check.json; граница равнины supplement/data/zapsib_boundary.geojson.
Выход: {out_dir}/sensitivity_v350.json и sensitivity_v350.md.

Использование:
    python src/py/v3/sensitivity_v350.py [--catalog-dir DIR] [--out-dir DIR] [--gases NO2,SO2] [--resume]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_catalog_versions as ccv  # noqa: E402  (импорт ee без инициализации)
import confidence_calibrate as cc  # noqa: E402
import confidence_rules  # noqa: E402  правило понижения по флагам, одно с flag_artefacts
import v3lib  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
LAYERS = "3.5.0"
YEARS = (2019, 2025)
PERIOD = f"{YEARS[0]}-{YEARS[1]}"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
Z_OFFSETS = (-0.4, -0.2, 0.0, 0.2, 0.4)
MIN_CELLS_SET = (4, 8)
T_OFFSETS = (-0.2, -0.1, 0.0, 0.1, 0.2)
EXCLUDED_Z = {"SO2": (1.2,)}  # по постановке задачи: точка развёртки SO₂ 1,2 считается больше часа
# ярус «кандидат» у полей меньше 8 ячеек: catalog_build.CANDIDATE_MIN_CELLS (модуль тянет GEE при импорте,
# поэтому значение сверяется тестом по тексту модуля и при каждом запуске с ярусами каталога)
TIER_MIN_CELLS = 8
POSITIONS = ("inside_region", "buffer", "external_reference")
TIERS = ("catalogue", "candidate")
SIGNS = ("positive", "negative")
FALSE_MAX = 0.05  # правило DNA v3 для отношения на равнине
SCRIPT_VERSION = "1.1"  # 1.1 (2026-10-11): понижение по флагам единым правилом confidence_rules, сверка поимённо
OUT_NAME = "sensitivity_v350"


def local_modules():
    """segment и null_control_position без обращения к GEE: proto_persistence при импорте вызывает
    ee.Initialize, на время импорта он заменён заглушкой и затем восстановлен; ee остаётся неинициализированным,
    поэтому любой случайный вызов GEE упадёт с ошибкой, а не пойдёт в сеть."""
    import ee
    real = ee.Initialize
    ee.Initialize = lambda *a, **k: None
    try:
        import null_control_position as ncp
        import segment as seg
    finally:
        ee.Initialize = real
    return seg, ncp


# ---------------------------------------------------------------- чистые функции


def variant_grid(base_z: float, base_t: float, base_cells: int = 4, z_offsets=Z_OFFSETS, cells_set=MIN_CELLS_SET,
                 t_offsets=T_OFFSETS, excluded_z=()) -> list[dict]:
    """Таблица вариантов: сначала базовый, затем поля (z_min x min_cells при базовом t), затем уровни t при
    фиксированных полях базового порога. id однозначен и входит в ключ результатов (--resume)."""
    def zid(z: float, c: int) -> str:
        return f"z{z:.1f}-c{c}"

    out = [{"id": zid(base_z, base_cells), "kind": "fields", "z_min": round(base_z, 6), "min_cells": base_cells,
            "t": round(base_t, 6), "dz": 0.0, "dt": 0.0, "base": True}]
    for c in cells_set:
        for dz in z_offsets:
            z = round(base_z + dz, 6)
            if any(abs(z - e) < 1e-9 for e in excluded_z) or (abs(dz) < 1e-9 and c == base_cells):
                continue
            out.append({"id": zid(z, c), "kind": "fields", "z_min": z, "min_cells": c, "t": round(base_t, 6),
                        "dz": round(dz, 6), "dt": 0.0, "base": False})
    for dt in t_offsets:
        t = round(base_t + dt, 6)
        out.append({"id": f"t{t:.1f}", "kind": "confidence", "z_min": round(base_z, 6), "min_cells": base_cells,
                    "t": t, "dz": 0.0, "dt": round(dt, 6), "base": abs(dt) < 1e-9})
    ids = [v["id"] for v in out]
    if len(ids) != len(set(ids)):
        raise ValueError(f"повтор id вариантов: {ids}")
    return out


def tier_of(cells: int) -> str:
    return "candidate" if int(cells) < TIER_MIN_CELLS else "catalogue"


def count_fields(recs: list) -> dict:
    """Число полей по положению и ярусу (recs: объекты с полями position и cells)."""
    out = {p: {t: 0 for t in TIERS} for p in POSITIONS}
    for r in recs:
        if r.position not in out:
            raise ValueError(f"неизвестное положение {r.position!r}")
        out[r.position][tier_of(r.cells)] += 1
    for p in POSITIONS:
        out[p]["total"] = out[p]["catalogue"] + out[p]["candidate"]
    out["total"] = sum(out[p]["total"] for p in POSITIONS)
    return out


def ratio(neg: int, pos: int) -> dict:
    """Отношение отрицательных к положительным с интервалом Гарвуда 95 % (confidence_calibrate.share_interval)."""
    return {"negative": int(neg), "positive": int(pos), "ratio": (neg / pos) if pos else None,
            "ci95": cc.share_interval(int(neg), int(pos)), "passes": (neg / pos <= FALSE_MAX) if pos else None}


def is_mutual(f, other: list, share: float) -> bool:
    """Есть ли у поля f партнёр со взаимной долей пересечения не меньше share (после ccv.intersect)."""
    return any(inter / f.area >= share and inter / other[j].area >= share for j, inter in f.overlaps.items()
               if f.area > 0 and other[j].area > 0)


def composition(base: list, var: list, share: float = ccv.MATCH_SHARE) -> dict:
    """Устойчивость состава: base и var списки ccv.Fld без пересечений (свежие). Доля полей базы с взаимным
    партнёром в варианте, по положению и для яруса «каталог»; поля варианта без партнёра; статусы
    compare_catalog_versions (то же, слияние, разделение, изменилось, появилось / исчезло)."""
    if any(f.overlaps for f in base) or any(f.overlaps for f in var):
        raise ValueError("composition ждёт поля без посчитанных пересечений")
    ccv.intersect(var, base)
    ccv.assign_status(var, base)
    mb = [is_mutual(b, var, share) for b in base]
    mv = [is_mutual(v, base, share) for v in var]

    def grp(sel: list[bool]) -> dict:
        n = len(sel)
        k = sum(sel)
        return {"n": n, "matched": k, "share": (k / n) if n else None}

    anyb = [bool(b.overlaps) for b in base]
    return {"match_share": share, "base": grp(mb),
            "by_position": {p: grp([m for m, b in zip(mb, base) if b.position == p]) for p in POSITIONS},
            "tier_catalogue": grp([m for m, b in zip(mb, base) if b.tier == "catalogue"]),
            # слабее взаимной доли: у поля базы есть хоть одно пересечение с полем варианта (критерий
            # «без общей ячейки» compare_catalog_versions, взятый наоборот)
            "any_overlap": grp(anyb),
            "any_overlap_by_position": {p: grp([a for a, b in zip(anyb, base) if b.position == p]) for p in POSITIONS},
            "variant": {"n": len(var), "unmatched": sum(1 for m in mv if not m)},
            "status_base": dict(Counter(b.status for b in base)), "status_variant": dict(Counter(v.status for v in var))}


def confidence_change(base_conf: list[bool], var_conf: list[bool]) -> dict:
    """Смена класса «уверенный» у тех же полей при другом уровне: стало уверенным, перестало."""
    if len(base_conf) != len(var_conf):
        raise ValueError("списки уверенности разной длины")
    return {"gained": sum(1 for a, b in zip(base_conf, var_conf) if b and not a),
            "lost": sum(1 for a, b in zip(base_conf, var_conf) if a and not b)}


def snapshot_hash(snapshot: dict) -> str:
    return hashlib.sha256(json.dumps(snapshot, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()


def check_resume(state: dict, snapshot: dict, inputs: dict) -> None:
    """Продолжать можно только тот же расчёт: те же параметры и те же файлы входа."""
    if state.get("snapshot_sha256") != snapshot_hash(snapshot):
        raise SystemExit("--resume: снимок параметров не совпал с прерванным запуском, начните без --resume")
    old = state.get("provenance", {}).get("inputs", {})
    diff = sorted(k for k in set(old) | set(inputs) if old.get(k) != inputs.get(k))
    if diff:
        raise SystemExit(f"--resume: входы изменились ({diff[:4]}), начните без --resume")


# ---------------------------------------------------------------- отчёт


def pct(v: float | None, nd: int = 1) -> str:
    return "?" if v is None else f"{100 * v:.{nd}f} %"


def ci_text(ci: list) -> str:
    lo, hi = ci
    return "?" if lo is None else f"{pct(lo)} - {pct(hi)}"


def share_text(g: dict) -> str:
    return f"{pct(g['share'], 0)} ({g['matched']}/{g['n']})" if g["n"] else "нет полей"


def variant_label(v: dict) -> str:
    return f"{v['z_min']:.1f}" + (" (база)" if v["base"] else "")


def fields_row(v: dict, r: dict) -> str:
    """Строка таблицы числа полей: по положению и ярусу, отношение на равнине, уверенные буфера."""
    c, n = r["counts"]["positive"], r["counts"]["negative"]
    rt = r["ratio_inside"]
    conf = r["confident_buffer"]
    deg = " †" if v["t"] <= v["z_min"] + 1e-9 else ""
    pos = lambda p: f"{c[p]['total']} ({c[p]['catalogue']} / {c[p]['candidate']})"  # noqa: E731
    return (f"| {variant_label(v)} | {v['min_cells']} | {pos('inside_region')} | {pos('buffer')} | "
            f"{c['external_reference']['total']} | {c['total']} | {n['inside_region']['total']} / "
            f"{c['inside_region']['total']} ({pct(rt['ratio'])}) | {ci_text(rt['ci95'])} | "
            f"{conf['positive']} / {conf['negative']}{deg} |")


def composition_row(v: dict, r: dict) -> str:
    """Строка таблицы устойчивости состава: взаимная доля, любое пересечение, статусы полей базы."""
    comp = r["composition"]
    st = comp["status_base"]
    return (f"| {variant_label(v)} | {v['min_cells']} | {share_text(comp['base'])} | "
            f"{share_text(comp['by_position']['inside_region'])} | {share_text(comp['by_position']['buffer'])} | "
            f"{share_text(comp['tier_catalogue'])} | {share_text(comp['any_overlap'])} | "
            f"{share_text(comp['any_overlap_by_position']['inside_region'])} | "
            + " / ".join(str(st.get(k, 0)) for k in ("same", "merged", "split", "changed", "disappeared"))
            + f" | {comp['variant']['n']} / {comp['variant']['unmatched']} |")


def conf_row(v: dict, r: dict) -> str:
    b = r["buffer"]
    label = f"{v['t']:.1f}" + (" (база)" if v["base"] else "")
    deg = " †" if v["t"] <= v["z_min"] + 1e-9 else ""
    ch = r["change_vs_base"]
    return (f"| {label}{deg} | {b['positive']} | {b['negative']} | {pct(b['ratio'])} | {ci_text(b['ci95'])} | "
            f"{r['positive_after_flags_buffer']} | +{ch['gained']} / -{ch['lost']} |")


def summary_lines(gas: str, grid: list[dict], res: dict) -> list[str]:
    """Сводка по газу: база и варианты z_min ± 0,2 при min_cells базы."""
    base = next(v for v in grid if v["base"] and v["kind"] == "fields")
    out = []
    for v in grid:
        if v["kind"] != "fields" or v["min_cells"] != base["min_cells"] or abs(abs(v["dz"]) - 0.2) > 1e-9:
            continue
        r, rb = res[v["id"]], res[base["id"]]
        ci, cb = r["counts"]["positive"]["inside_region"]["total"], rb["counts"]["positive"]["inside_region"]["total"]
        out.append(f"- {GAS_RU[gas]} z_min {v['z_min']:.1f} (база {base['z_min']:.1f}): полей на равнине {ci} "
                   f"(база {cb}), отношение на равнине {pct(r['ratio_inside']['ratio'])} (база {pct(rb['ratio_inside']['ratio'])}), "
                   f"поля базового каталога с парой {share_text(r['composition']['base'])}, с любым пересечением "
                   f"{share_text(r['composition']['any_overlap'])}.")
    tb = next(x for x in grid if x["kind"] == "confidence" and x["base"])
    for v in grid:
        if v["kind"] != "confidence" or abs(abs(v["dt"]) - 0.1) > 1e-9:
            continue
        r, rb = res[v["id"]], res[tb["id"]]
        out.append(f"- {GAS_RU[gas]} t {v['t']:.1f} (база {tb['t']:.1f}): уверенных полей буфера {r['buffer']['positive']} "
                   f"(база {rb['buffer']['positive']}), отрицательных {r['buffer']['negative']} (база {rb['buffer']['negative']}), "
                   f"после флагов {r['positive_after_flags_buffer']} (база {rb['positive_after_flags_buffer']})"
                   + ("; t не выше z_min, уверенно каждое поле буфера" if r["t_not_above_z_min"] else "") + ".")
    return out


def report_lines(doc: dict) -> list[str]:
    prov = doc["provenance"]
    lines = ["# Пакет чувствительности каталога 3.5.0 к параметрам выделения полей", "",
             f"Дата прогона: {prov['run_date']}. Скрипт `src/py/v3/sensitivity_v350.py` (версия {SCRIPT_VERSION}, sha256 "
             f"`{prov['script_sha256'][:12]}`), тесты `tests/sanity/test_sensitivity_v350.py`; все числа и происхождение в "
             f"`{OUT_NAME}.json`. Задача 5.9 change `no2-so2-monthly-layers-v340`; каркас статьи, раздел 4.5. "
             f"Время счёта {prov.get('seconds_total', '?')} с.", "", "## Сводка", ""]
    for gas, g in doc["gases"].items():
        lines += summary_lines(gas, g["grid"], g["results"])
    lines += ["", "## Метод", "",
              "1. Растры устойчивости 3.5.0 (положительный и отрицательная копия на −z) не пересчитываются; меняются только "
              "параметры локальной сегментации вокруг утверждённых (NO₂ z_min 2,8, SO₂ 1,8; поле не меньше 4 ячеек; уровень "
              "«уверенный» буфера NO₂ 3,5, SO₂ 1,9). Поле: 8-связная область ячеек wmax >= z_min не меньше min_cells ячеек, "
              "как в `segment.segment` до водораздела; единица счёта по DNA v3 §4.1 (редакция 3.2), подъядра не считаются. "
              "Центроид и положение (равнина, буфер, эталон) как у каталога (`null_control_position.position`, граница "
              "`zapsib_boundary.geojson`). Ярус: кандидат 4-7 ячеек, каталог от 8.",
              "2. Отношение на равнине: число отрицательных полей к числу положительных при тех же параметрах, интервал 95 % "
              "Пуассона (Гарвуд) для числа отрицательных полей, делённый на число положительных. Это нижняя оценка доли "
              "не-источников (контроль слеп к односторонним положительным структурам), не доля ложных обнаружений в строгом "
              "смысле.",
              "3. Уверенные поля буфера: наибольшая 8-связная компонента ячеек поля с wmax >= t не меньше 4 ячеек; в таблице "
              "вариантов порога при утверждённом t и до понижения по флагам, на положительном / отрицательном растре. "
              "† отмечает t не выше z_min: тогда ядро совпадает с полем и уверенным становится каждое поле буфера.",
              "4. Варианты уровня t: поля фиксированы при базовом пороге, меняется только t; «после флагов» есть положительные "
              "уверенные поля буфера, не пониженные флагами артефактов каталога по тому же правилу, что ставит уверенность "
              f"каталога (`confidence_rules.downgraded`, одно определение с `flag_artefacts`: `{confidence_rules.DOWNGRADE_TEXT}`); "
              "смена класса относительно утверждённого t считается до понижения по флагам.",
              f"5. Устойчивость состава: доля полей базового каталога (`sources_{{gas}}_{PERIOD}.geojson`, level = field), у "
              f"которых есть поле варианта со взаимной долей пересечения не меньше {100 * ccv.MATCH_SHARE:.0f} % (площадь пересечения "
              "не меньше половины площади каждого из двух полей; полигоны в EPSG:6931, `compare_catalog_versions.intersect`); "
              "отдельно по положению и для яруса «каталог». Взаимная доля строга: поле, которое при другом пороге сжалось "
              "или разделилось (выше порог) либо слилось с соседями (ниже порог), пары не находит, хотя место остаётся в "
              "каталоге; поэтому рядом приводится доля полей базы с любым пересечением и статусы `compare_catalog_versions` "
              "(слияние и разделение по вложенности с той же долей).",
              "6. Базовый вариант сверен с каталогом и заключительным нулевым контролем (раздел «Сверка» по газу); при "
              "расхождении запуск остановился бы.", "",
              "**Оговорки.** Варианты min_years (лет активности не меньше двух), длины окна K и режима критерия устойчивости "
              "требуют пересчёта растров устойчивости на GEE и в пакет не входят. Точка SO₂ z_min 1,2 не считалась (вне сетки "
              "± 0,4; в развёртке нулевого контроля занимает больше часа). Остальные строки раздела 4.5 каркаса (S против "
              "классического MAD, шов SO₂, карта обеспеченности, пространственная корреляция, исключение года, маска реестра) "
              "здесь не считались. Изменение числа полей не трактуется как изменение числа источников: поле может объединять "
              "несколько объектов.", ""]
    for gas, g in doc["gases"].items():
        grid, res = g["grid"], g["results"]
        base = next(v for v in grid if v["base"] and v["kind"] == "fields")
        lines += [f"## {GAS_RU[gas]}", "",
                  f"Растры `{g['provenance']['rasters_pos']}` / `_neg`, params_hash `{str(g['provenance']['params_hash'])[:8]}`, "
                  f"каталог `{g['provenance']['catalog']['file']}` (sha256 `{g['provenance']['catalog']['sha256'][:12]}`, полей "
                  f"{g['provenance']['catalog']['fields']}), заключительный контроль run_id `{g['provenance']['null_check_run_id']}`.", "",
                  f"### Порог выделения и минимум ячеек (уровень «уверенный» t = {base['t']:.1f})", "",
                  "Поля по положению: всего (каталог / кандидат); отношение на равнине: отрицательных / положительных; "
                  "уверенные буфера: положительный / отрицательный растр.", "",
                  "| z_min | ячеек от | равнина | буфер | эталон | всего | равнина: отриц. / полож. | интервал 95 % | "
                  "уверенных буфера |", "|" + "---|" * 9]
        for v in grid:
            if v["kind"] == "fields" and v["id"] in res:
                lines.append(fields_row(v, res[v["id"]]))
        lines += ["", f"Устойчивость состава относительно базового каталога ({g['provenance']['catalog']['fields']} полей): "
                      f"доля полей базы с полем варианта при взаимной доле пересечения не меньше {100 * ccv.MATCH_SHARE:.0f} % (всего, "
                      "равнина, буфер, ярус «каталог»); доля полей базы с любым пересечением (всего, равнина); статусы полей базы "
                      "по `compare_catalog_versions` (то же / слияние / разделение / изменилось / исчезло); полей варианта всего / "
                      "без взаимной пары.", "",
                  "| z_min | ячеек от | взаимная: всего | равнина | буфер | ярус «каталог» | любое пересечение: всего | "
                  "равнина | статусы базы | полей варианта / без пары |", "|" + "---|" * 10]
        for v in grid:
            if v["kind"] == "fields" and v["id"] in res:
                lines.append(composition_row(v, res[v["id"]]))
        lines += ["", f"### Уровень «уверенный» при фиксированных полях базового порога (z_min {base['z_min']:.1f}, от "
                      f"{base['min_cells']} ячеек)", "",
                  "| t | буфер: полож. уверенных | буфер: отриц. уверенных | отношение | интервал 95 % | полож. после флагов | "
                  "смена класса (стало / перестало) |", "|---|---|---|---|---|---|---|"]
        for v in grid:
            if v["kind"] == "confidence" and v["id"] in res:
                lines.append(conf_row(v, res[v["id"]]))
        chk = g.get("checks", {})
        lines += ["", "### Сверка базового варианта", ""] + [f"- {k}: {val}" for k, val in chk.items()] + [""]
    lines += ["## Происхождение", "", "| файл | sha256 |", "|---|---|"]
    lines += [f"| {k} | `{v}` |" for k, v in prov["inputs"].items()]
    lines.append("")
    return lines


# ---------------------------------------------------------------- расчёт


def write_state(path: Path, doc: dict) -> None:
    """Запись json через временный файл: прерывание не оставит обрезанный файл."""
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    os.replace(tmp, path)


def variant_flds(recs: list, polys: dict) -> list:
    """Поля варианта как ccv.Fld: полигон segment.polygons_from_labels (EPSG:4326) переводится в EPSG:6931 тем же
    преобразованием, что compare_catalog_versions.load_fields применяет к полигонам каталога."""
    from shapely.ops import transform as shp_transform
    out = []
    for r in recs:
        g = shp_transform(ccv._TO_M.transform, polys[r.label])
        out.append(ccv.Fld(idx=len(out), id=f"V{len(out) + 1:04d}", position=r.position, cells=r.cells,
                           tier=tier_of(r.cells), confidence="", lon=r.lon, lat=r.lat, name="", wmax=None,
                           geom=g, area=float(g.area)))
    return out


class GasRun:
    """Растры, каталог и базовые поля одного газа; расчёт вариантов."""

    def __init__(self, gas: str, cat: Path, zapsib, seg, ncp):
        self.gas, self.cat, self.zapsib, self.seg, self.ncp = gas, cat, zapsib, seg, ncp
        self.pos_tif, self.neg_tif = cat / f"pers_{gas}_{PERIOD}.tif", cat / f"pers_{gas}_{PERIOD}_neg.tif"
        self.src_path = cat / f"sources_{gas}_{PERIOD}.geojson"
        self.null_path = cat / f"null_control_{gas}_{PERIOD}_check.json"
        self.m_pos, self.m_neg = v3lib.check_raster_pair(self.pos_tif, self.neg_tif,
                                                         {"layers_version": LAYERS, "gas": gas, "years": list(YEARS)})
        self.shas = {p.name: v3lib.file_sha256(p) for p in (self.pos_tif, self.neg_tif, self.src_path, self.null_path)}
        self.null_doc = json.loads(self.null_path.read_text(encoding="utf-8"))
        if self.null_doc.get("verdict") != "ok":
            raise SystemExit(f"{self.null_path.name}: заключительный контроль не пройден")
        for tif in (self.pos_tif, self.neg_tif):
            if (self.null_doc["provenance"]["rasters"].get(tif.name) or {}).get("sha256") != self.shas[tif.name]:
                raise SystemExit(f"{self.null_path.name}: контроль сделан по другому {tif.name}")
        self.src = json.loads(self.src_path.read_text(encoding="utf-8"))
        self.catalog = [f["properties"] for f in self.src["features"] if f["properties"].get("level") == "field"]
        if {p.get("params_hash") for p in self.catalog} != {self.m_pos.get("params_hash")}:
            raise SystemExit(f"{self.src_path.name}: params_hash каталога не совпал с растром")
        self.thr = dict(seg.THRESHOLDS_BY_LAYERS[LAYERS][gas])
        self.conf = dict(seg.CONFIDENCE_BY_LAYERS[LAYERS][gas])
        cfg = self.src.get("config") or {}
        if (cfg.get("z_min"), cfg.get("min_cells"), cfg.get("confidence_z_min")) != \
                (self.thr["z_min"], self.thr["min_cells"], self.conf["z"]):
            raise SystemExit(f"{self.src_path.name}: параметры каталога {cfg.get('z_min')}/{cfg.get('min_cells')}/"
                             f"{cfg.get('confidence_z_min')} не совпали с segment для {LAYERS}")
        if self.conf.get("rule") != "core":
            raise SystemExit(f"{gas}: правило уверенности {self.conf.get('rule')}, пакет написан для правила core")
        self.bands = {}
        for sign, tif in (("positive", self.pos_tif), ("negative", self.neg_tif)):
            b, self.tr, self.crs = seg.load(tif)
            self.bands[sign] = b["wmax"]
        self.base_fields = None  # FieldRec базового порога обоих знаков (для уровней t)

    def position(self, lon: float, lat: float) -> str:
        return self.ncp.position(lon, lat, self.zapsib)

    def segment(self, z: float, c: int, sign: str):
        labels, _ = cc.label_fields(self.bands[sign], z, c)
        recs = cc.extract_fields(self.bands[sign], labels, self.tr, self.crs, self.position, sign)
        return labels, recs

    def run_fields(self, v: dict) -> dict:
        lab_p, pos = self.segment(v["z_min"], v["min_cells"], "positive")
        _, neg = self.segment(v["z_min"], v["min_cells"], "negative")
        cp, cn = count_fields(pos), count_fields(neg)
        conf = cc.count_confident(pos + neg, v["t"], self.conf["min_cells"], "core")
        var = variant_flds(pos, self.seg.polygons_from_labels(lab_p, self.tr, self.crs))
        base, _ = ccv.load_fields(self.src_path)
        comp = composition(base, var)
        out = {"counts": {"positive": cp, "negative": cn},
               "ratio_inside": ratio(cn["inside_region"]["total"], cp["inside_region"]["total"]),
               "ratio_buffer": ratio(cn["buffer"]["total"], cp["buffer"]["total"]),
               "confident_buffer": {"positive": conf["positive"]["buffer"], "negative": conf["negative"]["buffer"],
                                    **{k: val for k, val in ratio(conf["negative"]["buffer"], conf["positive"]["buffer"]).items()
                                       if k in ("ratio", "ci95")}},
               "t_not_above_z_min": v["t"] <= v["z_min"] + 1e-9, "composition": comp}
        if v["base"]:
            out["checks"] = self.check_base(pos, neg, base, comp, conf)
            self.base_fields = pos + neg
        return out

    def check_base(self, pos: list, neg: list, base_flds: list, comp: dict, conf: dict) -> dict:
        """Сверки базового варианта с каталогом и нулевым контролем; отказ при любом расхождении."""
        n_seg = cc.check_against_segment(pos, self.catalog, f"{self.gas} база")
        thr = {"z_min": self.thr["z_min"], "min_cells": self.thr["min_cells"], "zmed_min": self.thr["zmed_min"]}
        expect = cc.check_against_null_control(pos + neg, self.null_doc, thr, f"{self.gas} база")
        by_key = {cc.field_key(p["lon"], p["lat"], p["cells"]): p for p in self.catalog}
        bad_pos = [r for r in pos if by_key[cc.field_key(r.lon, r.lat, r.cells)].get("position") != r.position]
        bad_tier = [r for r in pos if by_key[cc.field_key(r.lon, r.lat, r.cells)].get("tier") != tier_of(r.cells)]
        if bad_pos or bad_tier:
            raise SystemExit(f"{self.gas} база: положение не совпало у {len(bad_pos)}, ярус у {len(bad_tier)} полей")
        if comp["base"]["matched"] != comp["base"]["n"] or comp["variant"]["unmatched"]:
            raise SystemExit(f"{self.gas} база: поля не нашли себя по пересечению: {comp['base']}, {comp['variant']}")
        cat_conf = sum(1 for p in self.catalog if p.get("position") == "buffer"
                       and int(p.get("core_above_confidence_z") or 0) >= self.conf["min_cells"])
        if conf["positive"]["buffer"] != cat_conf:
            raise SystemExit(f"{self.gas} база: уверенных полей буфера {conf['positive']['buffer']}, в каталоге {cat_conf}")
        return {"поля и сильные ячейки совпали с каталогом (segment.segment)": f"{n_seg} полей",
                "числа по положению совпали с заключительным нулевым контролем":
                    f"равнина {expect['positive']['inside_region']} / {expect['negative']['inside_region']}, буфер "
                    f"{expect['positive']['buffer']} / {expect['negative']['buffer']}, эталон "
                    f"{expect['positive']['external_reference']} / {expect['negative']['external_reference']} (полож. / отриц.)",
                "положение и ярус совпали с каталогом": f"{len(pos)} полей",
                "каждое поле каталога нашло себя (взаимная доля не меньше 50 %)": f"{comp['base']['matched']} из {comp['base']['n']}",
                "уверенных полей буфера до флагов совпало с каталогом": str(cat_conf)}

    def run_confidence(self, v: dict, base_t: float) -> dict:
        if self.base_fields is None:
            lab_p, pos = self.segment(self.thr["z_min"], self.thr["min_cells"], "positive")
            _, neg = self.segment(self.thr["z_min"], self.thr["min_cells"], "negative")
            self.base_fields = pos + neg
        if not hasattr(self, "_flags_applied"):
            cc.apply_catalog_flags(self.base_fields, self.src, self.m_pos.get("params_hash"))
            self._flags_applied = True
        c = cc.count_confident(self.base_fields, v["t"], self.conf["min_cells"], "core")
        buf = [r for r in self.base_fields if r.sign == "positive" and r.position == "buffer"]
        base_conf = [cc.is_confident(r, base_t, self.conf["min_cells"], "core") for r in buf]
        var_conf = [cc.is_confident(r, v["t"], self.conf["min_cells"], "core") for r in buf]
        out = {"buffer": ratio(c["negative"]["buffer"], c["positive"]["buffer"]),
               "positive_after_flags_buffer": c["positive_after_flags"]["buffer"],
               "change_vs_base": confidence_change(base_conf, var_conf),
               "t_not_above_z_min": v["t"] <= v["z_min"] + 1e-9}
        if v["base"]:
            # поимённая сверка с каталогом (единое правило понижения, Астра 2026-10-10, P1 №9), затем число
            by_key = {cc.field_key(p["lon"], p["lat"], p["cells"]): p for p in self.catalog}
            cat_after = cc.check_after_flags(self.base_fields, by_key, v["t"], self.conf["min_cells"], f"{self.gas} база")
            if out["positive_after_flags_buffer"] != cat_after:
                raise SystemExit(f"{self.gas} база: уверенных полей буфера после флагов {out['positive_after_flags_buffer']}, "
                                 f"в каталоге {cat_after}")
            out["checks"] = {"уверенных полей буфера после флагов совпало с каталогом (поимённо)": str(cat_after)}
        return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalog-dir", default=None, help="папка входов каталога 3.5.0 (по умолчанию v3lib.catalog_dir)")
    ap.add_argument("--out-dir", default=None, help="папка отчёта (по умолчанию папка каталога 3.5.0 репозитория)")
    ap.add_argument("--gases", default=",".join(GASES))
    ap.add_argument("--resume", action="store_true", help="продолжить прерванный запуск по json")
    args = ap.parse_args()
    t_start = time.time()
    if v3lib.ALGORITHM_VERSION != LAYERS:
        raise SystemExit(f"читаются слои {v3lib.ALGORITHM_VERSION}, пакет написан для {LAYERS}")
    seg, ncp = local_modules()
    from shapely.geometry import shape
    cat = Path(args.catalog_dir) if args.catalog_dir else v3lib.catalog_dir(LAYERS)
    out_dir = Path(args.out_dir) if args.out_dir else v3lib.catalog_dir(LAYERS)
    json_path, md_path = out_dir / f"{OUT_NAME}.json", out_dir / f"{OUT_NAME}.md"
    zapsib = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    gases = [g for g in args.gases.split(",") if g]
    runs = {g: GasRun(g, cat, zapsib, seg, ncp) for g in gases}
    grids = {g: variant_grid(seg.THRESHOLDS_BY_LAYERS[LAYERS][g]["z_min"], seg.CONFIDENCE_BY_LAYERS[LAYERS][g]["z"],
                             seg.THRESHOLDS_BY_LAYERS[LAYERS][g]["min_cells"], excluded_z=EXCLUDED_Z.get(g, ()))
             for g in gases}
    inputs = {ZAPSIB_GEOJSON.name: v3lib.file_sha256(ZAPSIB_GEOJSON)}
    for r in runs.values():
        inputs.update(r.shas)
    snapshot = {"layers_version": LAYERS, "period": PERIOD, "gases": gases, "grids": grids, "tier_min_cells": TIER_MIN_CELLS,
                "match_share": ccv.MATCH_SHARE, "confidence_rule": {g: seg.CONFIDENCE_BY_LAYERS[LAYERS][g] for g in gases},
                "thresholds": {g: seg.THRESHOLDS_BY_LAYERS[LAYERS][g] for g in gases}, "min_dist_km": seg.MIN_DIST_KM,
                "h_depth": seg.H_DEPTH, "false_max": FALSE_MAX, "excluded_z": EXCLUDED_Z,
                # правило понижения входит в снимок: json с прежним правилом не продолжается через --resume
                "downgrade_rule": confidence_rules.DOWNGRADE_TEXT}
    doc = None
    if args.resume and json_path.exists():
        doc = json.loads(json_path.read_text(encoding="utf-8"))
        check_resume(doc, snapshot, inputs)
        print(f"продолжение: готово вариантов {sum(len(g['results']) for g in doc['gases'].values())}", flush=True)
    if doc is None:
        doc = {"complete": False, "snapshot": snapshot, "snapshot_sha256": snapshot_hash(snapshot),
               "provenance": {"run_date": time.strftime("%Y-%m-%d"), "script": "src/py/v3/sensitivity_v350.py",
                              "script_version": SCRIPT_VERSION, "script_sha256": v3lib.file_sha256(Path(__file__)),
                              "layers_version": LAYERS, "inputs": inputs, "seconds_total": 0},
               "gases": {}}
    for g in gases:
        r = runs[g]
        gd = doc["gases"].setdefault(g, {"grid": grids[g], "results": {}, "checks": {}, "seconds": {}})
        gd["provenance"] = {"rasters_pos": r.pos_tif.name, "params_hash": r.m_pos.get("params_hash"),
                            "config_id": r.m_pos.get("config_id"), "manifest_pos": r.m_pos, "manifest_neg": r.m_neg,
                            "catalog": {"file": r.src_path.name, "sha256": r.shas[r.src_path.name], "fields": len(r.catalog),
                                        "catalog_hash": (r.src.get("config") or {}).get("catalog_hash")},
                            "null_check": r.null_path.name, "null_check_run_id": r.null_doc["provenance"].get("run_id")}
        base_t = seg.CONFIDENCE_BY_LAYERS[LAYERS][g]["z"]
        for k, v in enumerate(grids[g], 1):
            if v["id"] in gd["results"]:
                continue
            t0 = time.time()
            print(f"[{g}] {k}/{len(grids[g])} {v['id']}: считается", flush=True)
            res = r.run_fields(v) if v["kind"] == "fields" else r.run_confidence(v, base_t)
            gd["checks"].update(res.pop("checks", {}))
            gd["results"][v["id"]] = res
            gd["seconds"][v["id"]] = round(time.time() - t0, 1)
            # время счёта есть сумма времён записанных вариантов (после --resume без повторно посчитанных)
            doc["provenance"]["seconds_total"] = round(sum(sum(x["seconds"].get(i, 0) for i in x["results"])
                                                           for x in doc["gases"].values()), 1)
            write_state(json_path, doc)
            if v["kind"] == "fields":
                c = res["counts"]["positive"]
                print(f"[{g}] {v['id']}: равнина {c['inside_region']['total']} (отриц. "
                      f"{res['counts']['negative']['inside_region']['total']}, {pct(res['ratio_inside']['ratio'])}), буфер "
                      f"{c['buffer']['total']}, эталон {c['external_reference']['total']}; уверенных буфера "
                      f"{res['confident_buffer']['positive']}/{res['confident_buffer']['negative']}; состав "
                      f"{share_text(res['composition']['base'])}; {gd['seconds'][v['id']]} с", flush=True)
            else:
                b = res["buffer"]
                print(f"[{g}] {v['id']}: уверенных буфера {b['positive']}/{b['negative']} ({pct(b['ratio'])}), после флагов "
                      f"{res['positive_after_flags_buffer']}; {gd['seconds'][v['id']]} с", flush=True)
    doc["complete"] = all(len(doc["gases"][g]["results"]) == len(grids[g]) for g in gases)
    doc["provenance"]["wall_seconds_last_run"] = round(time.time() - t_start, 1)
    write_state(json_path, doc)
    md_path.write_text("\n".join(report_lines(doc)) + "\n", encoding="utf-8")
    print(f"записано -> {md_path} и {json_path.name}; счёт {doc['provenance']['seconds_total']} с, "
          f"запуск {doc['provenance']['wall_seconds_last_run']} с", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
