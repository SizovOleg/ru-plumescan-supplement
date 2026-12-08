"""Проверка части NO2/SO2: числа статьи и sha256 файлов против реестра чисел.

Скрипт проверяет опубликованные файлы части `no2-so2/` без доступа к Earth Engine:

1. sha256 файлов данных против значений, записанных в реестре чисел статьи (каталог,
   помесячные ряды, эпизоды, проверочные отчёты), и связь каталога с отчётом нулевого
   контроля через sha256 в шапке GeoJSON;
2. числа реестра чисел статьи по всей области расчёта (методика, валидация, дополнительные таблицы),
   пересчитанные по самим данным: состав каталога, типы и
   основания атрибуции, обеспеченность рядов, эпизоды, сопоставление с внешними каталогами,
   синтетический сигнал, чувствительность;
3. таблицы `data/tables/*.csv`: столбцы равнины табл. 1 против отчёта `checks/plain_only_v350.json`,
   дополнительные таблицы S9 (вся область расчёта, тот же файл) и S1-S8 против значений реестра чисел статьи, все
   против `tables_provenance.json`; развёртку каталога в CSV против GeoJSON;
4. sha256 кода против `code/MANIFEST.json` и против sha256 скриптов, записанных в отчётах
   (часть отчётов писалась на Windows по копии с CRLF, это учтено явно);
5. полные sha256 замороженных входов (якоря спецификации синхронизации 2026-12-03) и числа
   разбора рецензии из `checks/review_checks_v350.json` и `checks/reference_chance_v350.json`
   (площади, рамка Норильска, атрибуция без смежности, случайный уровень сдвигового контроля);
6. числа по полям равнины (результаты статьи): каждое значение отчёта `checks/plain_only_v350.json`
   против пересчёта по файлам пакета (поля по газам и размеру, уверенность, типы и атрибуция, флаги,
   годы, ряды, активный сезон, появившиеся и исчезнувшие поля, события и записи эпизодов по ярусам,
   выборка без помех); пары газов и ступени версий L2 на согласованность; правило отнесения поля к
   равнине, sha256 входов отчёта. Поля равнины берутся из таблицы принадлежности
   `checks/plain_membership_v350.csv`. Чисел равнины в коде нет, эталон только в отчётах;
7. таблица принадлежности: CSV против JSON, строки против каталога, класс поля против правила трети
   площади, сводка (поля равнины, добавленные и исключённые поля, чувствительность к порогу доли) против
   пересчёта по строкам, контур акватории губы; нулевой контроль при этом правиле
   (`checks/plain_null_control_v350.json`): числа полей против каталога, таблицы принадлежности и
   заключительного контроля каталога, отношения и интервалы 95% против чисел полей, выбор порога по
   правилу 5% (`same_threshold_choice`);
8. рисунки статьи в `figures/` против `figures/figures_provenance.json`: sha256 файлов рисунков, скриптов и
   входов, лежащих в пакете.

Запуск (из любого каталога):

    python no2-so2/code/py/supplement/verify_no2_so2.py

Код возврата 0: все проверки пройдены, 1: есть расхождения. Ключ `--write-code-manifest`
пересоздаёт `code/MANIFEST.json` (шаг упаковки, при проверке не используется).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import math
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[3]  # каталог no2-so2/
DATA = ROOT / "data"
CODE = ROOT / "code"

results: List[str] = []
failed = False


def check(label: str, actual: Any, expected: Any) -> None:
    global failed
    ok = actual == expected
    if not ok:
        failed = True
    mark = "OK  " if ok else "FAIL"
    suffix = "" if ok else f"   (expected {expected!r}, got {actual!r})"
    results.append(f"[{mark}] {label}: {actual}{suffix}")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_crlf(path: Path) -> str:
    """sha256 копии файла с окончаниями CRLF (как его видит checkout Windows с autocrlf)."""
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(raw.replace(b"\n", b"\r\n")).hexdigest()


def sha_lf(path: Path) -> str:
    """sha256 файла с окончаниями LF: для файлов части 1 без правил .gitattributes,
    чьи окончания строк зависят от настроек checkout (core.autocrlf)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


# --- 1. sha256 данных --------------------------------------------------------------------------

# Префиксы из реестра чисел статьи (numbers_v350.md, приложение А.8 и раздел 0).
REGISTRY_SHA = {
    "catalog/sources_NO2_2019-2025.geojson": "9910884bed1376a8",
    "catalog/sources_SO2_2019-2025.geojson": "1a60ced28af4607e",
    "series/monthly_NO2_2019-2025.csv": "4deb7e521607",
    "series/monthly_SO2_2019-2025.csv": "86437708a6a4",
    "episodes/episodes_NO2_2019-2025.csv": "eb04e721b841",
    "episodes/episodes_NO2_2019-2025.geojson": "0cba55bf3ca2",
    "episodes/episodes_SO2_2019-2025.csv": "b47bcc838736",
    "episodes/episodes_SO2_2019-2025.geojson": "3677ee3ffe2a",
    "checks/synthetic_v2_NO2_2021-2022.json": "462661a1a324",
    "checks/synthetic_v2_SO2_2021-2022.json": "b97e084c306c",
    "checks/sensitivity_v350.json": "5a0fe13db7d2",
}


def check_data_hashes() -> None:
    for rel, prefix in REGISTRY_SHA.items():
        check(f"sha256 {rel} (реестр)", sha(DATA / rel)[: len(prefix)], prefix)
    for gas in ("NO2", "SO2"):
        cfg = load_json(DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")["null_check"]
        check(f"sha256 checks/{cfg['file']} (шапка каталога {gas})",
              sha(DATA / "checks" / cfg["file"]), cfg["sha256"])
    prov = load_json(DATA / "tables" / "tables_provenance.json")
    bad_in = [k for k, v in prov["inputs"].items() if sha(DATA / k) != v]
    check("tables_provenance: входы таблиц не изменились", bad_in, [])
    bad_out = [k for k, v in prov["outputs"].items() if sha(DATA / "tables" / k) != v]
    check("tables_provenance: таблицы не изменились", bad_out, [])


# --- 2. числа по данным -----------------------------------------------------------------------

def fields_of(gas: str) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    fc = load_json(DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")
    props = [f["properties"] for f in fc["features"]]
    return props, [p for p in props if p["level"] == "field"]


def check_catalog() -> None:
    expected = {
        "NO2": dict(records=273, fields=243, subcores=30, pos=(137, 103, 3), tiers=(134, 109),
                    conf=(165, 78), types=dict(energy=35, metallurgy=4, refining=0,
                    flare=30, gas_field=2, coal=0, city=31, mixed=46, unattributed=95),
                    basis=dict(inside_polygon=72, within_15km_of_peak=7, urban_overlap=28, adjacent_field=41,
                               none=95), cells=38324, largest=("NO2-F001", 4329), area=289823,
                    all_years=74, all_years_cat=72),
        "SO2": dict(records=308, fields=297, subcores=11, pos=(109, 184, 4), tiers=(98, 199),
                    conf=(159, 138), types=dict(energy=25, metallurgy=14, refining=1,
                    flare=2, gas_field=1, coal=6, city=11, mixed=47, unattributed=190),
                    basis=dict(inside_polygon=17, within_15km_of_peak=24, urban_overlap=11, adjacent_field=55,
                               none=190), cells=8316, largest=("SO2-F001", 2344), area=62885,
                    all_years=92, all_years_cat=71),
    }
    for gas, e in expected.items():
        props, fields = fields_of(gas)
        check(f"{gas} записей (поля + сектора)", len(props), e["records"])
        check(f"{gas} полей", len(fields), e["fields"])
        check(f"{gas} секторов", sum(p["level"] == "subcore" for p in props), e["subcores"])
        check(f"{gas} id уникальны", len({p["id"] for p in props}), e["records"])
        # признак `position` каталога (центроид поля); числа равнины для статьи сверяет раздел 6
        check(f"{gas} признак position (центроид): равнина / буфер / эталон",
              tuple(sum(p["position"] == k for p in fields)
                    for k in ("inside_region", "buffer", "external_reference")), e["pos"])
        check(f"{gas} основных / малых (tier catalogue / candidate)",
              tuple(sum(p["tier"] == k for p in fields) for k in ("catalogue", "candidate")), e["tiers"])
        check(f"{gas} уверенных / вероятных",
              tuple(sum(p["confidence"] == k for p in fields) for k in ("confident", "probable")), e["conf"])
        check(f"{gas} типы источников", {k: sum(p["source_type"] == k for p in fields) for k in e["types"]},
              e["types"])
        check(f"{gas} основания атрибуции", dict(Counter(p["attribution_basis"] for p in fields)), e["basis"])
        check(f"{gas} ячеек в полях", sum(p["cells"] for p in fields), e["cells"])
        top = max(fields, key=lambda p: p["cells"])
        check(f"{gas} крупнейшее поле", (top["id"], top["cells"]), e["largest"])
        check(f"{gas} площадь полей, км2", round(sum(p["area_km2"] for p in fields)), e["area"])
        check(f"{gas} активны все 7 лет", sum(p["n_years_active"] == 7 for p in fields), e["all_years"])
        check(f"{gas} активны все 7 лет, основных",
              sum(p["n_years_active"] == 7 and p["tier"] == "catalogue" for p in fields), e["all_years_cat"])
        check(f"{gas} версия и пресет", {(p["algorithm_version"], p["config_id"]) for p in props},
              {("3.5.0", "v3-default")})
    _, so2 = fields_of("SO2")
    rb = [p for p in so2 if "regional_bias" in p["artefact_flags"]]
    check("SO2 флаг регионального смещения, полей", len(rb), 41)


def check_series() -> None:
    expected = {"NO2": (273 * 84, 20412, 15457, 4836, 119, 63), "SO2": (308 * 84, 24948, 11820, 4011, 9117, 42)}
    for gas, (n_all, n_f, obs, cov, ill, med) in expected.items():
        rows = read_csv(DATA / "series" / f"monthly_{gas}_2019-2025.csv")
        f = [r for r in rows if r["level"] == "field"]
        check(f"{gas} ряды: строк (записи x 84 месяца)", len(rows), n_all)
        check(f"{gas} ряды: поле-месяцев", len(f), n_f)
        check(f"{gas} ряды: наблюдено поле-месяцев", sum(r["observed"] == "True" for r in f), obs)
        check(f"{gas} ряды: пропуск по обеспеченности", sum(r["gap_reason"] == "coverage" for r in f), cov)
        check(f"{gas} ряды: пропуск вне окна освещённости",
              sum(r["gap_reason"] == "outside_illumination" for r in f), ill)
        per: Dict[str, int] = Counter()
        for r in f:
            per[r["id"]] += r["observed"] == "True"
        check(f"{gas} ряды: медиана наблюдённых месяцев на поле", statistics.median(per.values()), med)


def check_episodes() -> None:
    no2 = read_csv(DATA / "episodes" / "episodes_NO2_2019-2025.csv")
    check("NO2 эпизоды: записей", len(no2), 133)
    check("NO2 эпизоды: событий", len({r["event_id"] for r in no2}), 122)
    ev: Dict[str, List[Dict[str, str]]] = {}
    for r in no2:
        ev.setdefault(r["event_id"], []).append(r)
    check("NO2 эпизоды: событий в выборке без помех",
          sum(all(x["in_quota"] == "True" for x in rs) for rs in ev.values()), 52)
    check("NO2 эпизоды: записей в выборке без помех", sum(r["in_quota"] == "True" for r in no2), 54)
    check("NO2 эпизоды: ярус", dict(Counter(r["acceptance_tier"] for r in no2)), {"reliable": 133})
    check("NO2 эпизоды: пожар рядом", sum(r["fire_near"] == "True" for r in no2), 78)
    check("NO2 эпизоды: медиана z", round(statistics.median(float(r["z_rule"]) for r in no2), 1), 21.4)
    so2 = read_csv(DATA / "episodes" / "episodes_SO2_2019-2025.csv")
    src = [r for r in so2 if r["tier"] == "source"]
    ext = [r for r in so2 if r["tier"] == "external_reference"]
    check("SO2 эпизоды: записей у источников / у Норильска", (len(src), len(ext)), (56, 4))
    check("SO2 эпизоды: записей надёжные / только кандидаты",
          tuple(sum(r["acceptance_tier"] == k for r in src) for k in ("reliable", "candidate")), (12, 44))
    sev: Dict[str, List[Dict[str, str]]] = {}
    for r in src:
        sev.setdefault(r["event_id"], []).append(r)
    rel = sum(any(x["acceptance_tier"] == "reliable" for x in rs) for rs in sev.values())
    check("SO2 эпизоды: событий / надёжных", (len(sev), rel), (46, 10))
    check("SO2 эпизоды: событий в выборке без помех",
          sum(all(x["in_quota"] == "True" for x in rs) for rs in sev.values()), 40)
    check("SO2 эпизоды: записей Норильска надёжных", sum(r["acceptance_tier"] == "reliable" for r in ext), 3)
    for gas in ("NO2", "SO2"):
        gj = load_json(DATA / "episodes" / f"episodes_{gas}_2019-2025.geojson")
        rows = read_csv(DATA / "episodes" / f"episodes_{gas}_2019-2025.csv")
        check(f"{gas} эпизоды: GeoJSON и CSV одного состава",
              sorted(f["properties"]["episode_id"] for f in gj["features"]), sorted(r["episode_id"] for r in rows))


def check_reference() -> None:
    rc = load_json(DATA / "checks" / "reference_comparison.json")
    t = read_csv(DATA / "tables" / "tableS1_external_catalogues.csv")
    for gas, cat, exp in (("NO2", "beirle2023", (38, 38, 0, 38, 25, 32, 35, 217)),
                          ("SO2", "fioletov2023", (24, 16, 8, 12, 16, 19, 16, 271))):
        r = [x for x in t if x["catalogue"] == cat]
        got = (len(r), sum(x["status"] == "found" for x in r), sum(x["status"] == "near_threshold" for x in r),
               sum(x["inside_polygon"] == "true" for x in r), sum(x["match_25km"] == "true" for x in r),
               sum(x["match_50km"] == "true" for x in r), sum(x["match_25km_with_subcores"] == "true" for x in r),
               rc["gases"][gas]["ours_unmatched_total"])
        check(f"S1 {cat}: в области / найдено / группа 1-3 ячеек / в полигоне / 25 км / 50 км / 25 км с секторами / "
              f"полей без аналога", got, exp)
        q4 = [x for x in r if x["emission_quartile"].startswith("Q4")]
        check(f"S1 {cat}: верхний квартиль найден", (sum(x["status"] == "found" for x in q4), len(q4)),
              (10, 10) if gas == "NO2" else (6, 6))
    near = [x for x in t if x["status"] == "near_threshold"]
    check("S1 Fioletov, группа 1-3 ячеек: названия", sorted(x["name"] for x in near),
          sorted(["Rudny", "Middle-Ural", "Perm", "Karabash", "Sayanogorskiy", "Chebarkul", "Troitsk",
                  "Ufaleynikel"]))
    check("S1 группа 1-3 ячеек: wmax в 15 км, мин / макс",
          (min(float(x["window15km_wmax_max"]) for x in near), max(float(x["window15km_wmax_max"]) for x in near)),
          (1.86, 2.63))
    found = [float(x["emission_kt_yr"]) for x in t if x["catalogue"] == "fioletov2023" and x["status"] == "found"]
    check("S1 Fioletov: медиана эмиссии с группой 1-3 ячеек / найденных, кт/год",
          (round(statistics.median(float(x["emission_kt_yr"]) for x in near), 1), round(statistics.median(found), 1)),
          (18.0, 66.9))


# Один файл `table1_catalog_composition.csv` несёт две таблицы: столбцы `*_inside_region` дают табл. 1
# статьи (поля равнины), столбцы `*_computation_domain` дают дополнительную табл. S9 (вся область
# расчёта). Эталон столбцов равнины не вписан в код, а берётся из отчёта `checks/plain_only_v350.json`
# (раздел 6): при смене правила отнесения поля к равнине отчёт перезаписывается, и проверка показывает,
# совпадает ли с ним таблица.
def table1_plain_expected(key: str, g: Dict[str, Any]) -> str:
    """Значение строки табл. 1 для полей равнины по отчёту равнины одного газа."""
    if key in DOMAIN_ONLY:
        return ""
    if key == "fields_total":
        return str(g["fields"])
    if key.startswith("tier_"):
        return str(g["tier"].get(key[5:], 0))
    if key in ("confident", "probable"):
        return str(g["confidence"].get(key, 0))
    if key.startswith("type_"):
        return str(g["type"].get(key[5:], 0))
    if key == "area_thousand_km2":
        return f"{g['area_km2'] / 1000:.1f}"
    raise KeyError(key)


# Табл. S9 (вся область расчёта, NO2 и SO2) и строки файла в порядке сборщика; в рукописи итог «243 и 297:
# по положению центроида 137 и 109 внутри равнины, 103 и 184 в буфере, 3 и 4 у внешнего эталона». Строки
# буфера и эталона S9 идут по признаку каталога `position`; столбцы равнины табл. 1 по таблице принадлежности.
TABLE_S9 = {
    "fields_total": ("243", "297"),
    "fields_buffer": ("103", "184"),
    "fields_external_reference": ("3", "4"),
    "tier_catalogue": ("134", "98"),
    "tier_candidate": ("109", "199"),
    "confident": ("165", "159"),
    "probable": ("78", "138"),
    "type_energy": ("35", "25"),
    "type_metallurgy": ("4", "14"),
    "type_refining": ("0", "1"),
    "type_flare": ("30", "2"),
    "type_gas_field": ("2", "1"),
    "type_coal": ("0", "6"),
    "type_city": ("31", "11"),
    "type_mixed": ("46", "47"),
    "type_unattributed": ("95", "190"),
    "area_thousand_km2": ("289.8", "62.9"),
}
TABLE1_COLS = ("NO2_inside_region", "NO2_computation_domain", "SO2_inside_region", "SO2_computation_domain")
DOMAIN_ONLY = ("fields_buffer", "fields_external_reference")


def check_table1() -> None:
    rows = read_csv(DATA / "tables" / "table1_catalog_composition.csv")
    check("табл. 1 и S9: столбцы", list(rows[0].keys()), ["Показатель", *TABLE1_COLS])
    check("табл. 1 и S9: строки файла", [r["Показатель"] for r in rows], list(TABLE_S9))
    got = {r["Показатель"]: tuple(r[c] for c in TABLE1_COLS) for r in rows}
    pg = load_json(DATA / "checks" / "plain_only_v350.json")["gases"]
    for key in TABLE_S9:
        row = got.get(key, ("",) * 4)
        check(f"табл. 1: {key} поля равнины (отчёт равнины)", (row[0], row[2]),
              (table1_plain_expected(key, pg["NO2"]), table1_plain_expected(key, pg["SO2"])))
    for key, expected in TABLE_S9.items():
        row = got.get(key, ("",) * 4)
        check(f"табл. S9: {key} вся область расчёта", (row[1], row[3]), expected)
    # независимый пересчёт полей равнины по GeoJSON (вся область сверена в check_catalog)
    for i, gas in enumerate(("NO2", "SO2")):
        _, fields = fields_of(gas)
        ids = plain_ids(gas)
        ins = [p for p in fields if p["id"] in ids]
        recount = (len(ins), sum(p["tier"] == "catalogue" for p in ins), sum(p["confidence"] == "confident" for p in ins),
                   sum(p["source_type"] == "unattributed" for p in ins), f"{sum(p['area_km2'] for p in ins) / 1000:.1f}")
        table = tuple(got[k][2 * i] for k in ("fields_total", "tier_catalogue", "confident", "type_unattributed",
                                               "area_thousand_km2"))
        check(f"табл. 1: {gas} поля равнины по GeoJSON и таблице принадлежности (полей, основных, уверенных, "
              "неатрибут., площадь)",
              tuple(str(v) for v in recount), table)


def check_tables() -> None:
    check_table1()
    t2 = [(r["gas"], r["z"], r["events"], r["events_in_quota"], r["negative_events_in_quota"], r["ratio_pct"],
           r["ci95_lo_pct"], r["ci95_hi_pct"], r["tier"])
          for r in read_csv(DATA / "tables" / "tableS7_episode_threshold.csv")]
    check("S7 (перебор Z эпизодов) как в реестре чисел", t2, [
        ("NO2", "18", "109", "47", "2", "4.3", "0.5", "15.4", ""),
        ("NO2", "17", "122", "52", "2", "3.8", "0.5", "13.9", "reliable+candidate"),
        ("NO2", "16", "135", "58", "4", "6.9", "1.9", "17.7", ""),
        ("NO2", "15", "158", "72", "5", "6.9", "2.2", "16.2", ""),
        ("NO2", "14", "178", "85", "5", "5.9", "1.9", "13.7", ""),
        ("SO2", "20", "10", "8", "0", "0.0", "0.0", "46.1", "reliable"),
        ("SO2", "18", "10", "8", "2", "25.0", "3.0", "90.3", ""),
        ("SO2", "16", "16", "12", "4", "33.3", "9.1", "85.4", ""),
        ("SO2", "14", "23", "18", "5", "27.8", "9.0", "64.8", ""),
        ("SO2", "12", "46", "40", "8", "20.0", "8.6", "39.4", "candidate"),
        ("SO2", "10", "106", "92", "20", "21.7", "13.3", "33.6", "")])
    t3 = [(r["gas"], r["z_min"], r["inside_positive"], r["inside_negative"], r["inside_ratio_pct"],
           r["inside_ci95_lo_pct"], r["inside_ci95_hi_pct"], r["buffer_positive"], r["buffer_negative"])
          for r in read_csv(DATA / "tables" / "tableS8_null_control.csv")]
    check("S8 (нулевой контроль) как в реестре чисел", t3, [
        ("NO2", "2.2", "300", "58", "19.3", "14.7", "25.0", "212", "160"),
        ("NO2", "2.4", "223", "26", "11.7", "7.6", "17.1", "161", "98"),
        ("NO2", "2.6", "171", "11", "6.4", "3.2", "11.5", "122", "54"),
        ("NO2", "2.8", "137", "4", "2.9", "0.8", "7.5", "103", "29"),
        ("NO2", "3.0", "112", "3", "2.7", "0.5", "7.8", "78", "10"),
        ("NO2", "3.2", "93", "1", "1.1", "0.0", "6.0", "71", "4"),
        ("NO2", "3.4", "82", "1", "1.2", "0.0", "6.8", "54", "2"),
        ("NO2", "3.6", "76", "1", "1.3", "0.0", "7.3", "56", "1"),
        ("SO2", "1.2", "3067", "2840", "92.6", "89.2", "96.1", "2503", "2481"),
        ("SO2", "1.4", "985", "428", "43.5", "39.4", "47.8", "964", "485"),
        ("SO2", "1.6", "308", "25", "8.1", "5.2", "12.0", "371", "36"),
        ("SO2", "1.8", "109", "1", "0.9", "0.0", "5.1", "184", "1"),
        ("SO2", "2.0", "33", "0", "0.0", "0.0", "11.2", "127", "0"),
        ("SO2", "2.2", "9", "0", "0.0", "0.0", "41.0", "97", "0"),
        ("SO2", "2.4", "3", "0", "0.0", "0.0", "123.0", "52", "0"),
        ("SO2", "2.6", "2", "0", "0.0", "0.0", "184.4", "29", "0")])
    # S2: синтетический сигнал
    s2 = read_csv(DATA / "tables" / "tableS2_synthetic_signal.csv")
    for gas, amps, rec, full, mad in (("NO2", ("0", "3", "6", "12", "24"), (0, 0, 6, 11, 11), "12", (1.00, 1.54)),
                                      ("SO2", ("0", "80", "160", "320", "640", "1280"), (0, 0, 3, 11, 11, 11), "320",
                                       (41.92, 58.01))):
        g = [r for r in s2 if r["gas"] == gas]
        check(f"S2 {gas}: площадок", len({r["site"] for r in g}), 11)
        check(f"S2 {gas}: восстановлено по амплитудам {'/'.join(amps)}",
              tuple(sum(r["recovered"] == "true" for r in g if r["amplitude_umol_m2"] == a) for a in amps), rec)
        need = max(float(r["min_amplitude_recovered_umol_m2"]) for r in g)
        check(f"S2 {gas}: полное восстановление с A, мкмоль/м2", f"{need:g}", full)
        vals = [float(r["s_summer_umol_m2"]) for r in g]
        check(f"S2 {gas}: летний S на площадках, мин / макс", (round(min(vals), 2), round(max(vals), 2)), mad)
    # S3-S6: ключевые числа раздела 4
    s3 = {(r["gas"], r["z_min"], r["min_cells"]): r for r in read_csv(DATA / "tables" / "tableS3_sensitivity_threshold.csv")}
    check("S3 NO2 z_min 2.6 / 3.0: взаимная пара, %",
          (s3[("NO2", "2.6", "4")]["mutual_share_pct"], s3[("NO2", "3.0", "4")]["mutual_share_pct"]), ("66.3", "56.0"))
    check("S3 NO2 z_min 2.6 / 3.0: любое пересечение, %",
          (s3[("NO2", "2.6", "4")]["any_overlap_share_pct"], s3[("NO2", "3.0", "4")]["any_overlap_share_pct"]),
          ("100.0", "63.0"))
    check("S3 SO2 z_min 1.6 / 2.0: взаимная пара, %",
          (s3[("SO2", "1.6", "4")]["mutual_share_pct"], s3[("SO2", "2.0", "4")]["mutual_share_pct"]), ("30.0", "21.5"))
    check("S3 SO2 z_min 1.6 / 2.0: любое пересечение, %",
          (s3[("SO2", "1.6", "4")]["any_overlap_share_pct"], s3[("SO2", "2.0", "4")]["any_overlap_share_pct"]),
          ("100.0", "33.3"))
    s4 = {(r["gas"], r["t"]): r for r in read_csv(DATA / "tables" / "tableS4_confidence_level_buffer.csv")}
    check("S4 SO2 уверенных буфера после флагов при t 1.9 / 2.0",
          (s4[("SO2", "1.9")]["buffer_confident_after_flags"], s4[("SO2", "2.0")]["buffer_confident_after_flags"]),
          ("71", "41"))
    check("S4 NO2 t 3.5: уверенных буфера до флагов / отрицательных",
          (s4[("NO2", "3.5")]["buffer_confident_positive"], s4[("NO2", "3.5")]["buffer_confident_negative"]), ("37", "1"))
    s5 = {r["period"]: r for r in read_csv(DATA / "tables" / "tableS5_so2_seam_shortening.csv")}
    check("S5 полей 2019-2024 / 2020-2025 / 2019-2025",
          (s5["2019-2024"]["fields_total"], s5["2020-2025"]["fields_total"], s5["2019-2025"]["fields_total"]),
          ("253", "241", "297"))
    check("S5 взаимная пара, %", (s5["2019-2024"]["mutual_share_pct"], s5["2020-2025"]["mutual_share_pct"]),
          ("67.3", "61.6"))
    check("S5 отношение на равнине, %", (s5["2019-2024"]["inside_ratio_pct"], s5["2020-2025"]["inside_ratio_pct"]),
          ("1.3", "1.5"))
    check("S5 выпало полей", (s5["2019-2024"]["disappeared"], s5["2020-2025"]["disappeared"]), ("83", "103"))
    s6 = {r["gas"]: r for r in read_csv(DATA / "tables" / "tableS6_s_vs_mad.csv")}
    check("S6 S/MAD в ячейках полей NO2: медиана (5-95%)",
          (s6["NO2"]["s_over_mad_fields_median"], s6["NO2"]["s_over_mad_fields_q05"], s6["NO2"]["s_over_mad_fields_q95"]),
          ("0.87", "0.58", "1.07"))
    check("S6 S/MAD в ячейках полей SO2: медиана (5-95%)",
          (s6["SO2"]["s_over_mad_fields_median"], s6["SO2"]["s_over_mad_fields_q05"], s6["SO2"]["s_over_mad_fields_q95"]),
          ("0.99", "0.92", "1.02"))
    check("S6 сторону порога меняют, % (NO2 / SO2); из бывших выше порога NO2",
          (s6["NO2"]["other_side_share_pct"], s6["SO2"]["other_side_share_pct"], s6["NO2"]["dropped_share_of_above_pct"]),
          ("7.6", "0.8", "23.3"))


def check_catalog_csv() -> None:
    spec = importlib.util.spec_from_file_location("export_catalog_v3", CODE / "py" / "supplement" / "export_catalog_v3.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    for gas in ("NO2", "SO2"):
        fc = load_json(DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")
        cols = mod.columns(fc["features"])
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(cols)
        for f in fc["features"]:
            w.writerow([mod.cell(f["properties"].get(c)) for c in cols])
        check(f"{gas} CSV каталога совпадает с развёрткой GeoJSON",
              (DATA / "catalog" / f"catalog_{gas}_2019-2025.csv").read_bytes() == buf.getvalue().encode("utf-8"), True)


# --- 5. якоря и разбор рецензии (2026-12-03) ---------------------------------------------------

# Полные sha256 замороженных входов из спецификации синхронизации 2026-12-03 (раздел 4).
ANCHORS = {
    "../data/zapsib_boundary.geojson": "7c020c1f3d7d96afcaff25bbd6a6391be374aefd4a1fdfd03c39dba72fee25f2",
    "data/catalog/sources_NO2_2019-2025.geojson": "9910884bed1376a8e34e293ab27895fd487256ff9dbeda8c585fae1a18edc9b2",
    "data/catalog/sources_SO2_2019-2025.geojson": "1a60ced28af4607e720d3a13e70ab183f43a70b3ce957857951f07aa764bf743",
    "data/series/monthly_NO2_2019-2025.csv": "4deb7e52160767112cf894fd778b34d328d924779aeb785e7f5e96a26d72089a",
    "data/series/monthly_SO2_2019-2025.csv": "86437708a6a42ee29ba4ea142c9868d4398276e514c4e22bca010f6a41829b56",
    "data/episodes/episodes_NO2_2019-2025.csv": "eb04e721b8412aee614ec09ea4d5e918b7f37a7a98ad31269e6c6f229c1f14be",
    "data/episodes/episodes_SO2_2019-2025.csv": "b47bcc838736160532bfa2d7f7307eff80dae096572a338a05e089190bf9930a",
    "data/checks/reference_comparison.json": "6da8711f12d0bce1dad16597c46c5397f62aaa536ce79e1e39a50d99ab436d48",
}
# имя входа в шапках отчётов разбора рецензии -> файл пакета
REVIEW_INPUTS = {
    "zapsib_boundary.geojson": "../data/zapsib_boundary.geojson",
    "reference_comparison.json": "data/checks/reference_comparison.json",
    **{f"sources_{g}_2019-2025.geojson": f"data/catalog/sources_{g}_2019-2025.geojson" for g in ("NO2", "SO2")},
    **{f"monthly_{g}_2019-2025.csv": f"data/series/monthly_{g}_2019-2025.csv" for g in ("NO2", "SO2")},
    **{f"episodes_{g}_2019-2025.csv": f"data/episodes/episodes_{g}_2019-2025.csv" for g in ("NO2", "SO2")},
}


def r1(x: float) -> str:
    return f"{100.0 * x:.1f}"


def check_review() -> None:
    for rel, h in ANCHORS.items():
        check(f"якорь sha256 {rel}", sha((ROOT / rel).resolve()), h)
    rc = load_json(DATA / "checks" / "review_checks_v350.json")
    ch = load_json(DATA / "checks" / "reference_chance_v350.json")
    for name, rep in (("review_checks_v350.json", rc), ("reference_chance_v350.json", ch)):
        linked = {k: v for k, v in rep["inputs"].items() if k in REVIEW_INPUTS}
        bad = [k for k, v in linked.items() if sha((ROOT / REVIEW_INPUTS[k]).resolve()) != v]
        check(f"{name}: входы из пакета ({len(linked)}) совпадают по sha256", bad, [])
    # площади (EPSG:6931); в рукописи для равнины оставлено «около 2,90 млн км²» (решение автора)
    check("разбор: площадь равнины и области расчёта, млн км2",
          (f"{rc['plain_km2'] / 1e6:.2f}", f"{rc['domain_km2'] / 1e6:.2f}"), ("2.92", "5.69"))
    box = rc["norilsk_box"]
    check("разбор: рамка внешнего эталона (в.д., с.ш.) и расстояние до равнины, км",
          (round(box["center"][0] - box["half_deg"][0], 2), round(box["center"][0] + box["half_deg"][0], 2),
           round(box["center"][1] - box["half_deg"][1], 2), round(box["center"][1] + box["half_deg"][1], 2),
           rc["norilsk_distance_to_plain_km"]), (86.7, 89.7, 68.55, 70.15, 80.0))
    expect = {"NO2": ((107, "44.0", 64, 137), ("42.4", "51.0"), (22, 20, 16, 13), (44, 16)),
              "SO2": ((52, "17.5", 19, 109), ("62.0", "58.1"), (7, 7, 7, 1), (16, 13))}
    for gas, (attr, buf, two, ep) in expect.items():
        g = rc["gases"][gas]
        oa = g["crosstabs"]["object_attribution"]
        check(f"разбор {gas}: объектная или городская атрибуция без смежности (полей, %, по центроиду на равнине из)",
              (oa["n"], r1(oa["share"]), oa["by_position"]["inside_region"]["n"],
               oa["by_position"]["inside_region"]["of"]), attr)
        bs = g["crosstabs"]["buffer_share"]
        check(f"разбор {gas}: доля буфера в полях и ячейках, %", (r1(bs["fields"]), r1(bs["cells"])), buf)
        ty = g["crosstabs"]["two_years"]
        check(f"разбор {gas}: поля ровно с двумя активными годами (всего, малых, неатрибут., по центроиду на равнине)",
              (ty["n"], ty["by_tier"].get("candidate", 0), ty["unattributed"], ty["by_position"].get("inside_region", 0)),
              two)
        pe = g["episodes"]["events"]["with_plain_field"]
        check(f"разбор {gas}: события эпизодов у полей с центроидом на равнине (всего, в выборке без помех)",
              (pe["events"], pe["in_quota"]), ep)
        props, _ = fields_of(gas)
        check(f"разбор {gas}: params_hash и catalog_hash как в каталоге", (g["params_hash"], g["catalog_hash"]),
              (props[0]["params_hash"], props[0]["catalog_hash"]))
    nor = rc["gases"]["SO2"]["episodes"]
    check("разбор SO2: Норильск, записи и события (всего, надёжных)",
          (sum(nor["records_by_position"]["external_reference"].values()), nor["events"]["reference_only"]["events"],
           nor["events"]["reference_only"]["reliable"]), (4, 4, 3))
    # сдвиговый контроль внешних каталогов: 1000 жёстких сдвигов на 150-400 км
    check("сдвиги: число и диапазон, км", (ch["n_shifts"], ch["shift_km"]), (1000, [150.0, 400.0]))
    exp = {"NO2": ((38, 25, 38), ("9.7", "11.0", "16.7", "5.7", "28.6"), ("5.0", "10.9")),
           "SO2": ((12, 16, 16), ("0.7", "8.9", "8.9", "0.0", "21.7"), ("1.1", "6.5"))}
    for gas, (obs, shifted, area) in exp.items():
        g = ch["gases"][gas]
        o = g["observed"]
        check(f"сдвиги {gas}: наблюдено (в полигонах, в 25 км, найдено)", (o["polygon"], o["near25"], o["found"]), obs)
        s = g["shifted"]
        check(f"сдвиги {gas}: случайный уровень, % (полигоны, 25 км, найдено, 5-95% найдено)",
              (r1(s["polygon"]["mean"]), r1(s["near25"]["mean"]), r1(s["found"]["mean"]), r1(s["found"]["p05"]),
               r1(s["found"]["p95"])), shifted)
        check(f"сдвиги {gas}: доля сдвигов не хуже наблюдённого", s["found"]["share_shifts_ge_observed"], 0.0)
        a = g["area_share_domain"]
        check(f"сдвиги {gas}: площадь полигонов и зоны приёмки, % области", (r1(a["polygons_km2"]), r1(a["zone_km2"])),
              area)


# --- 6. числа по полям равнины (результаты статьи) ---------------------------------------------

# Эталон чисел равнины: отчёт `checks/plain_only_v350.json` скрипта `code/py/v3/plain_only_v350.py`. Чисел
# равнины в коде нет: каждое значение отчёта сверяется с пересчётом по файлам пакета, а то, что без
# геометрии не пересчитать (пары газов, сдвиги, ступени версий L2), проверяется на согласованность с
# пересчётом и с замороженными отчётами. При новой версии отчёта проверка проходит без правки кода, если
# не сменилось правило отнесения поля к равнине (см. `plain_ids`).
PLAIN_INPUTS = {
    **{f"sources_{g}_2019-2025.geojson": f"data/catalog/sources_{g}_2019-2025.geojson" for g in ("NO2", "SO2")},
    **{f"monthly_{g}_2019-2025.csv": f"data/series/monthly_{g}_2019-2025.csv" for g in ("NO2", "SO2")},
    **{f"episodes_{g}_2019-2025.{e}": f"data/episodes/episodes_{g}_2019-2025.{e}"
       for g in ("NO2", "SO2") for e in ("csv", "geojson")},
    **{n: f"data/checks/{n}" for n in ("seasonal_cycle.json", "product_break_check.json", "co_occurrence_v350.json",
                                        "appear_disappear_v350.json", "review_checks_v350.json",
                                        "plain_membership_v350.json")},
    "zapsib_boundary.geojson": "../data/zapsib_boundary.geojson",
}
# Правило отнесения поля к равнине, по которому пересчитывает эта проверка (член `scope` отчёта).
PLAIN_SCOPE = ("fields with at least one third of the polygon area inside the West Siberian Plain including the "
               "Ob Bay water area (plain_membership_v350)")
MEMBERSHIP_CSV = DATA / "checks" / "plain_membership_v350.csv"
_plain_cache: Dict[str, set] = {}


def plain_ids(gas: str) -> set:
    """Идентификаторы полей равнины по правилу `PLAIN_SCOPE`: класс `plain` таблицы принадлежности.

    Единственное место правила в проверке: сверки раздела 6 и табл. 1 берут множество отсюда, а сама
    таблица сверяется с каталогом и правилом трети площади в `check_membership`."""
    if gas not in _plain_cache:
        _plain_cache[gas] = {r["id"] for r in read_csv(MEMBERSHIP_CSV)
                             if r["gas"] == gas and r["class_article"] == "plain"}
    return _plain_cache[gas]


def event_quota(recs: List[Dict[str, str]]) -> str:
    """Выборка без помех для события: хоть одна запись вне неё делает событие вне выборки, иначе хоть
    одна неопределённая делает его неопределённым (правило сборки эпизодов)."""
    q = [r["in_quota"] for r in recs]
    if "False" in q:
        return "out"
    if "" in q:
        return "undetermined"
    return "in"


def check_plain() -> None:
    pj = load_json(DATA / "checks" / "plain_only_v350.json")
    check("равнина: правило отнесения поля в отчёте то же, что в пересчёте (`scope`)", pj["scope"], PLAIN_SCOPE)
    bad = [k for k, v in pj["inputs_sha256"].items() if k in PLAIN_INPUTS
           and sha((ROOT / PLAIN_INPUTS[k]).resolve()) != v]
    check(f"равнина: входы отчёта ({len(pj['inputs_sha256'])}) совпадают с файлами пакета по sha256", bad, [])
    check("равнина: все входы отчёта лежат в пакете", sorted(set(pj["inputs_sha256"]) - set(PLAIN_INPUTS)), [])
    rc = load_json(DATA / "checks" / "reference_comparison.json")
    co25 = load_json(DATA / "checks" / "co_occurrence_v350.json")["by_radius"]["25"]
    pb = load_json(DATA / "checks" / "product_break_check.json")
    adj = load_json(DATA / "checks" / "appear_disappear_v350.json")["gases"]
    pp = pj["pairs"]["polygon_pairs_peak_gt_50km"]
    check("равнина: пары с пиками дальше 50 км по всей области как в `co_occurrence_v350.json`",
          pp["all"], co25["polygon_pairs_peak_gt_50km"])
    check("равнина: такие пары у полей равнины не больше, чем по всей области (пар; пересекающихся пар)",
          (pp["both_inside"] <= pp["all"], pp["polygon_pairs_both_inside"] <= pp["polygon_pairs_all"]), (True, True))
    for gas in ("NO2", "SO2"):
        g, pr, ep = pj["gases"][gas], pj["pairs"][gas], pj["episodes"][gas]
        props, fields = fields_of(gas)
        check(f"равнина {gas}: params_hash и catalog_hash отчёта как в каталоге",
              (pj["provenance"][gas]["params_hash"], pj["provenance"][gas]["catalog_hash"]),
              (props[0]["params_hash"], props[0]["catalog_hash"]))
        ids = plain_ids(gas)
        ins = [p for p in fields if p["id"] in ids]

        def rc_(label: str, recount: Any, report: Any) -> None:
            check(f"равнина {gas}: {label} (пересчёт = отчёт)", recount, report)

        rc_("полей равнины, из всех", (len(ins), len(fields)), (g["fields"], g["fields_all"]))
        rc_("секторов у полей равнины", sum(p["level"] == "subcore" and p.get("parent") in ids for p in props),
            g["subcores"])
        rc_("ярусы размера", dict(Counter(p["tier"] for p in ins)), g["tier"])
        rc_("уверенность", dict(Counter(p["confidence"] for p in ins)), g["confidence"])
        rc_("ячеек в полях", sum(p["cells"] for p in ins), g["cells"])
        rc_("площадь полей, тыс. км2", f"{sum(p['area_km2'] for p in ins) / 1000:.1f}", f"{g['area_km2'] / 1000:.1f}")
        top = max(ins, key=lambda p: p["cells"])
        rc_("крупнейшее поле (id, ячеек, секторов)", (top["id"], top["cells"], sum(p.get("parent") == top["id"]
                                                                                    for p in props)),
            (g["largest"][0]["id"], g["largest"][0]["cells"], g["largest"][0]["n_subcores"]))
        rc_("типы источников", dict(Counter(p["source_type"] for p in ins)), g["type"])
        rc_("основания атрибуции", dict(Counter(p["attribution_basis"] for p in ins)), g["basis"])
        rc_("объектная или городская привязка без смежности",
            sum(p["attribution_basis"] in ("inside_polygon", "within_15km_of_peak", "urban_overlap") for p in ins),
            g["object_attribution"])
        rc_("с флагами артефактов", sum(bool(p.get("artefact_flags")) for p in ins), g["flags_any"])
        rc_("флаги по видам", dict(Counter(f for p in ins for f in p.get("artefact_flags") or [])), g["flags"])
        rc_("активны все 7 лет (всего, основных)",
            (sum(p["n_years_active"] == 7 for p in ins),
             sum(p["n_years_active"] == 7 and p["tier"] == "catalogue" for p in ins)),
            (g["years_active_7"], g["years_active_7_main"]))
        rc_("ровно два активных года (всего, с 2025 г.)",
            (sum(p["n_years_active"] == 2 for p in ins),
             sum(p["n_years_active"] == 2 and 2025 in p["years_active"] for p in ins)),
            (g["two_years"], g["two_years_with_2025"]))
        rows = [r for r in read_csv(DATA / "series" / f"monthly_{gas}_2019-2025.csv") if r["id"] in ids]
        per: Dict[str, int] = Counter()
        for r in rows:
            per[r["id"]] += r["observed"] == "True"
        s = g["series"]
        rc_("ряды: записей, наблюдено, пропуск по обеспеченности, вне окна освещённости, медиана месяцев",
            (len(rows), sum(r["observed"] == "True" for r in rows), sum(r["gap_reason"] == "coverage" for r in rows),
             sum(r["gap_reason"] == "outside_illumination" for r in rows), statistics.median(per.values())),
            (s["records"], s["observed"], s["gap_coverage"], s["gap_outside_illumination"], s["observed_months_median"]))
        # активный сезон по годам: наблюдённые месяцы сезона с z и z_max, активна запись с z_max не ниже z_min
        z_min = float(load_json(DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")["config"]["z_min"])
        check(f"равнина {gas}: z_min отчёта как в конфигурации каталога", pj["provenance"][gas]["z_min"], z_min)
        months = {str(m) for m in pb["season_months"][gas]}
        season = [r for r in rows if r["month"] in months and r["observed"] == "True" and r["z"] and r["z_max"]]
        rc_("активный сезон по годам (наблюдено, активно)",
            {y: (sum(r["year"] == y for r in season), sum(r["year"] == y and float(r["z_max"]) >= z_min
                                                         for r in season)) for y in g["season_by_year"]},
            {y: (v["n_observed"], v["n_active"]) for y, v in g["season_by_year"].items()})
        # появившиеся и исчезнувшие поля: строки отчёта по всей области, отобранные по полям равнины
        arows = [r for r in adj[gas]["rows"] if r["id"] in ids]
        rc_("появившиеся и исчезнувшие (всего, основных, с опорой на 2025 г.)",
            {c: (sum(r["class"] == c for r in arows), sum(r["class"] == c and r["tier"] == "catalogue" for r in arows),
                 sum(r["class"] == c and r["depends_on_2025"] for r in arows)) for c in ("appeared", "disappeared")},
            {c: (g["appear_disappear"][c]["n"], g["appear_disappear"][c]["main"],
                 g["appear_disappear"][c]["depends_on_2025"]) for c in ("appeared", "disappeared")})
        # пары газов (нужна геометрия): согласованность отчёта с пересчётом и с отчётом по всей области
        types = Counter(p["source_type"] for p in ins)
        check(f"равнина {gas}: пары: полей в счёте и по типам как в пересчёте",
              (pr["inside_total"], {k: v["total"] for k, v in pr["by_type"].items() if v["total"]}),
              (len(ins), dict(types)))
        check(f"равнина {gas}: пары: с парой = сумма по типам, все партнёры на равнине не больше",
              (pr["inside_matched"] == sum(v["matched"] for v in pr["by_type"].values()),
               pr["matched_with_all_partners_inside"] <= pr["inside_matched"],
               all(v["matched"] <= v["total"] for v in pr["by_type"].values())), (True, True, True))
        sh, sh_all = pr["shifted_rate_inside"], co25[f"shifted_{gas}_rate"]
        check(f"равнина {gas}: случайное ожидание пар: сдвигов как в `co_occurrence_v350.json`, 5% <= медиана <= 95%",
              (sh["n_shifts"], sh["p05"] <= sh["median"] <= sh["p95"]), (sh_all["n_shifts"], True))
        # ступени версий L2: по всей области против `product_break_check.json`, по равнине согласованность
        va, vs, pbs = g["version_steps_all_fields"], g["version_steps"], pb["gases"][gas]["version_steps"]
        done = [x["step"] for x in pbs["steps"] if x["step"] is not None]
        check(f"равнина {gas}: ступени L2 всей области как в `product_break_check.json` (смен, оценено, мин., макс.)",
              (va["changes"], va["steps_done"], va["step_min"], va["step_max"]),
              (len(pbs["steps"]), len(done), min(done), max(done)))
        check(f"равнина {gas}: ступени L2 равнины: те же смены, оценено не больше, вне 5-95% не больше оценённых",
              (vs["changes"] == va["changes"], vs["steps_done"] <= vs["changes"], len(vs["outside"]) <= vs["steps_done"]),
              (True, True, True))
        # эпизоды: положение поля в файлах эпизодов как в каталоге; событие у равнины, если хоть одна его
        # запись у поля равнины
        posmap = {p["id"]: p["position"] for p in fields}
        pos = [r for r in read_csv(DATA / "episodes" / f"episodes_{gas}_2019-2025.csv")
               if r["sign"] == "positive" and r["tier"] == "source"]
        check(f"равнина {gas}: положение поля в эпизодах как в каталоге",
              sorted({r["source_id"] for r in pos if r["position"] != posmap.get(r["source_id"])}), [])
        ev: Dict[str, List[Dict[str, str]]] = {}
        for r in pos:
            ev.setdefault(r["event_id"], []).append(r)
        iev = {k: rs for k, rs in ev.items() if any(r["source_id"] in ids for r in rs)}
        recs = [r for r in pos if r["source_id"] in ids]
        tier = {k: "reliable" if any(r["acceptance_tier"] == "reliable" for r in rs) else "candidate"
                for k, rs in iev.items()}
        quota = {k: event_quota(rs) for k, rs in iev.items()}
        rc_("событий и записей у полей равнины", (len(iev), len(recs)),
            (ep["inside"]["events"], ep["records_inside"]["records"]))
        rc_("событий по ярусам", dict(Counter(tier.values())), ep["inside"]["by_tier"])
        rc_("события по выборке без помех", dict(Counter(quota.values())), ep["inside"]["quota"])
        rc_("событий в выборке без помех по ярусам", dict(Counter(tier[k] for k in iev if quota[k] == "in")),
            ep["inside"]["in_quota_by_tier"])
        rc_("записей с пожаром рядом", sum(r["fire_near"] == "True" for r in recs), ep["records_inside"]["fire_near"])
        for t, rep in ep["records_inside_by_tier"].items():
            vals = [float(r["z_rule"]) for r in recs if r["acceptance_tier"] == t]
            rc_(f"записи яруса {t}: число и медиана нормированной величины",
                (len(vals), f"{statistics.median(vals):.1f}" if vals else None),
                (rep["records"], f"{rep['z_rule_median']:.1f}" if rep["records"] else None))
        # внешние каталоги: положение внешнего источника (точки) по контуру равнины; в отчёте равнины этих
        # чисел нет, поэтому сверяются два представления `reference_comparison.json`
        refs = rc["gases"][gas]["refs"]
        rin = [x for x in refs if x["position"] == "inside_region"]
        byp = {x["group"]: x for x in rc["gases"][gas]["recall_by_position"]}["inside_region"]
        check(f"равнина {gas}: внешние источники внутри равнины, в полигоне поля, найдено (список = сводка)",
              (len(rin), sum(x["match_polygon"] for x in rin), sum(x["match_any"] for x in rin)),
              (byp["n"], byp["hit_polygon"], byp["hit_any"]))


# --- 7. таблица принадлежности и нулевой контроль при правиле доли площади ---------------------

# Доли площади считает `code/py/v3/plain_membership_v350.py` (shapely, pyproj, EPSG:6931); без геометрии их
# не пересчитать, поэтому проверяется согласованность: CSV с JSON, строки с каталогом, класс с правилом,
# сводка с пересчётом по строкам и отчёт равнины со сводкой. Эталонных чисел в коде нет.
MEMBERSHIP_INPUTS = {
    "zapsib_boundary.geojson": "../data/zapsib_boundary.geojson",
    **{f"sources_{g}_2019-2025.geojson": f"data/catalog/sources_{g}_2019-2025.geojson" for g in ("NO2", "SO2")},
}


def csv_value(v: Any) -> str:
    """Значение строки JSON в записи CSV скрипта принадлежности."""
    if isinstance(v, list):
        return ";".join(v)
    return str(v)


def point_in_ring(x: float, y: float, ring: List[List[float]]) -> bool:
    """Точка внутри кольца (луч вдоль оси x); для проверки затравки акватории."""
    inside = False
    for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            inside = not inside
    return inside


def check_membership() -> None:
    mj = load_json(DATA / "checks" / "plain_membership_v350.json")
    pj = load_json(DATA / "checks" / "plain_only_v350.json")
    rule = mj["rule"]
    share_min = rule["share_min"]
    bad = [k for k, v in mj["inputs_sha256"].items() if sha((ROOT / MEMBERSHIP_INPUTS[k]).resolve()) != v]
    check(f"принадлежность: входы ({len(mj['inputs_sha256'])}) совпадают с файлами пакета по sha256", bad, [])
    check("принадлежность: правило в отчёте равнины то же (порог доли, акватория, версия скрипта)",
          pj["membership"], {"share_min": share_min, "bay": rule["bay"], "script_version": mj["script_version"]})
    # контур акватории
    bay = load_json(DATA / "checks" / "plain_ob_bay_water_v350.geojson")["features"]
    check("принадлежность: контур акватории: один полигон, площадь и радиус замыкания как в правиле",
          (len(bay), bay[0]["geometry"]["type"], bay[0]["properties"]["area_km2"], bay[0]["properties"]["closing_km"]),
          (1, "Polygon", rule["bay"]["area_km2"], rule["bay"]["closing_km"]))
    ring = bay[0]["geometry"]["coordinates"][0]
    lon0, lat0, lon1, lat1 = rule["bay"]["window_deg"][0], rule["bay"]["window_deg"][1], \
        rule["bay"]["window_deg"][2], rule["bay"]["window_deg"][3]
    in_window = all(lon0 <= x <= lon1 and lat0 <= y <= lat1 for x, y in ring)
    check("принадлежность: контур акватории в окне построения и содержит затравку",
          (in_window, point_in_ring(rule["bay"]["seed_deg"][0], rule["bay"]["seed_deg"][1], ring)), (True, True))
    csv_rows = read_csv(MEMBERSHIP_CSV)
    for gas in ("NO2", "SO2"):
        g = mj["gases"][gas]
        rows = g["rows"]
        props, fields = fields_of(gas)
        check(f"принадлежность {gas}: params_hash и catalog_hash как в каталоге",
              (mj["provenance"][gas]["params_hash"], mj["provenance"][gas]["catalog_hash"]),
              (props[0]["params_hash"], props[0]["catalog_hash"]))
        crows = [r for r in csv_rows if r["gas"] == gas]
        check(f"принадлежность {gas}: CSV совпадает с JSON по всем строкам и столбцам",
              [r["id"] for r, c in zip(rows, crows) if {k: csv_value(v) for k, v in r.items()} != c]
              + ([] if len(rows) == len(crows) else ["число строк"]), [])
        ids = [r["id"] for r in rows]
        check(f"принадлежность {gas}: каждое поле каталога ровно одной строкой",
              (len(ids) == len(set(ids)), sorted(ids) == sorted(p["id"] for p in fields)), (True, True))
        cat = {p["id"]: p for p in fields}
        mism = [r["id"] for r in rows if (r["position_catalog"], r["tier"], r["type"], r["cells"], r["area_km2"],
                                          r["artefact_flags"]) != (cat[r["id"]]["position"], cat[r["id"]]["tier"],
                                          cat[r["id"]]["source_type"], cat[r["id"]]["cells"],
                                          round(cat[r["id"]]["area_km2"], 1),
                                          list(cat[r["id"]].get("artefact_flags") or []))]
        check(f"принадлежность {gas}: положение, размер, тип, ячейки, площадь и флаги как в каталоге", mism, [])
        check(f"принадлежность {gas}: центроид внутри равнины тогда и только тогда, когда position = inside_region",
              [r["id"] for r in rows if r["centroid_inside_plain"] != (r["position_catalog"] == "inside_region")], [])
        check(f"принадлежность {gas}: доли в [0, 1], с акваторией не меньше, чем без неё",
              [r["id"] for r in rows if not 0 <= r["share_plain"] <= r["share_plain_with_bay"] <= 1], [])

        def article_class(r: Dict[str, Any]) -> str:
            if r["share_plain_with_bay"] >= share_min:
                return "plain"
            return "external_reference" if r["position_catalog"] == "external_reference" else "buffer"

        check(f"принадлежность {gas}: класс статьи по правилу (не менее {share_min} площади с акваторией, иначе "
              "класс каталога)", [r["id"] for r in rows if r["class_article"] != article_class(r)], [])
        plain = [r for r in rows if r["class_article"] == "plain"]
        old = [r for r in rows if r["position_catalog"] == "inside_region"]
        added = [r for r in plain if r["position_catalog"] != "inside_region"]
        dropped = [r for r in old if r["class_article"] != "plain"]
        left_out = [r for r in rows if r["class_article"] != "plain" and r["share_plain_with_bay"] > 0]
        check(f"принадлежность {gas}: полей равнины, добавлено, исключено (пересчёт по строкам = сводка)",
              (len(plain), len(added), len(dropped)), (g["plain"], len(g["added"]), len(g["dropped"])))
        check(f"принадлежность {gas}: полей всего, по центроиду, ячеек равнины, ячеек по центроиду, ячеек "
              "добавленных (пересчёт = сводка)",
              (len(rows), len(old), sum(r["cells"] for r in plain), sum(r["cells"] for r in old),
               sum(r["cells"] for r in added)),
              (g["fields"], g["plain_by_centroid"], g["plain_cells"], g["plain_cells_by_centroid"], g["added_cells"]))
        check(f"принадлежность {gas}: состав добавленных, добавленных только за счёт акватории, исключённых",
              (sorted(r["id"] for r in added), sorted(r["id"] for r in added if r["share_plain"] < share_min),
               sorted(r["id"] for r in dropped)),
              (sorted(g["added"]), sorted(g["added_by_bay_only"]), sorted(g["dropped"])))
        check(f"принадлежность {gas}: пересекают границу, задевают равнину вне её, мин. доля у равнины, макс. "
              "доля вне равнины",
              (sum(r["share_plain_with_bay"] < 0.9995 for r in plain), len(left_out),
               min(r["share_plain_with_bay"] for r in plain),
               max((r["share_plain_with_bay"] for r in left_out), default=0.0)),
              (g["plain_crossing_boundary"], g["left_out_touching"], g["min_share_among_plain"],
               g["max_share_among_left_out"]))
        # ключи сводки округлены до 3 знаков; порог 1/3 скрипт применяет как 0,3333
        thr = {k: round(share_min if abs(float(k) - share_min) < 0.001 else float(k), 4)
               for k in g["plain_by_share_min"]}
        check(f"принадлежность {gas}: число полей равнины при других порогах доли (пересчёт = сводка)",
              {k: sum(r["share_plain_with_bay"] >= t for r in rows) for k, t in thr.items()}, g["plain_by_share_min"])
        # отчёт равнины против таблицы принадлежности
        pg = pj["gases"][gas]
        add = [cat[r["id"]] for r in added]
        check(f"принадлежность {gas}: отчёт равнины: полей, по центроиду, ячеек по центроиду как в таблице",
              (pg["fields"], pg["fields_by_centroid"], pg["cells_by_centroid"]),
              (g["plain"], g["plain_by_centroid"], g["plain_cells_by_centroid"]))
        check(f"принадлежность {gas}: отчёт равнины: добавленные и исключённые поля как в таблице",
              (sorted(x["id"] for x in pg["added_by_area_rule"]), sorted(x["id"] for x in pg["dropped_by_area_rule"])),
              (sorted(g["added"]), sorted(g["dropped"])))
        check(f"принадлежность {gas}: отчёт равнины: уверенность, размер и флаги добавленных как в каталоге",
              (pg["added_confidence"], pg["added_tier"], pg["added_flags_any"]),
              (dict(Counter(p["confidence"] for p in add)), dict(Counter(p["tier"] for p in add)),
               sum(bool(p.get("artefact_flags")) for p in add)))


def poisson_cdf(k: int, lam: float) -> float:
    """P(X <= k) для пуассоновской величины со средним lam (члены ряда в логарифмах)."""
    if k < 0:
        return 0.0
    if lam <= 0:
        return 1.0
    log_term, total = -lam, 0.0
    for i in range(k + 1):
        if i:
            log_term += math.log(lam) - math.log(i)
        total += math.exp(log_term)
    return min(total, 1.0)


def garwood(k: int, n: int) -> List[float]:
    """Интервал 95% для k/n: точный интервал Пуассона (Гарвуд) для k, делённый на n, без округления.

    Нижняя граница: P(X >= k) = 0,025, верхняя: P(X <= k) = 0,025 (то же, что квантили хи-квадрат)."""
    def solve(target: float, kk: int) -> float:
        lo, hi = 0.0, kk + 20.0 * math.sqrt(kk + 1.0) + 20.0
        for _ in range(100):
            mid = (lo + hi) / 2
            if poisson_cdf(kk, mid) > target:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    low = 0.0 if k == 0 else solve(0.975, k - 1)
    return [low / n, solve(0.025, k) / n]


def ci_matches(got: List[float], reported: List[float]) -> bool:
    """Интервал отчёта есть округление пересчёта до 4 знаков."""
    return all(abs(a - b) <= 0.00005 + 1e-9 for a, b in zip(got, reported))


def check_plain_null_control() -> None:
    nj = load_json(DATA / "checks" / "plain_null_control_v350.json")
    mj = load_json(DATA / "checks" / "plain_membership_v350.json")
    check("нулевой контроль равнины: правило отнесения как в таблице принадлежности (порог, радиус, версия)",
          nj["rule"], {"share_min": mj["rule"]["share_min"], "closing_km": mj["rule"]["bay"]["closing_km"],
                       "membership_script_version": mj["script_version"]})
    for gas in ("NO2", "SO2"):
        g = nj["gases"][gas]
        props, fields = fields_of(gas)
        cfg = load_json(DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")["config"]
        ctl = load_json(DATA / "checks" / f"null_control_{gas}_2019-2025_check.json")
        sweep = load_json(DATA / "checks" / f"null_control_{gas}_2019-2025.json")["rows"]
        pfx = f"нулевой контроль равнины {gas}"
        check(f"{pfx}: провенанс как в каталоге (params_hash, config_id, версия)",
              (g["provenance"]["params_hash"], g["provenance"]["config_id"], g["provenance"]["algorithm_version"]),
              (props[0]["params_hash"], props[0]["config_id"], props[0]["algorithm_version"]))
        check(f"{pfx}: порог как в конфигурации каталога (z_min, min_cells, zmed_min)", g["threshold"],
              {k: cfg[k] for k in ("z_min", "min_cells", "zmed_min")})
        check(f"{pfx}: sha256 растров как в заключительном контроле каталога", g["rasters_sha256"],
              {k: v["sha256"] for k, v in ctl["provenance"]["rasters"].items()})
        ref = ctl["rows"][0]
        keys = ("inside_region", "buffer", "external_reference")
        check(f"{pfx}: положительные поля по центроиду как в каталоге и в заключительном контроле",
              (g["positive"]["total"], g["positive"]["by_centroid"]),
              (len(fields), dict(Counter(p["position"] for p in fields))))
        check(f"{pfx}: положительные и отрицательные по центроиду как в `null_control_{gas}_2019-2025_check.json`",
              (g["positive"]["by_centroid"], g["negative"]["by_centroid"]),
              ({k: ref["positive"][k] for k in keys}, {k: ref["negative"][k] for k in keys}))
        member = Counter(r["class_article"] for r in mj["gases"][gas]["rows"])
        check(f"{pfx}: положительные по доле площади как в таблице принадлежности", g["positive"]["by_area"],
              dict(member))
        neg = g["negative"]
        check(f"{pfx}: отрицательных всего = сумма по центроиду = сумма по доле площади; полей равнины в перечне",
              (neg["total"], sum(neg["by_centroid"].values()), sum(neg["by_area"].values()),
               len(g["negative_plain_fields"])),
              (ref["negative"]["total"], neg["total"], neg["total"], neg["by_area"]["plain"]))
        check(f"{pfx}: у отрицательных полей равнины доля площади не меньше порога",
              all(x["share_plain_with_bay"] >= mj["rule"]["share_min"] for x in g["negative_plain_fields"]), True)
        pos = g["positive"]
        for key, k, n in (("plain_by_area", neg["by_area"]["plain"], pos["by_area"]["plain"]),
                          ("plain_by_centroid", neg["by_centroid"]["inside_region"], pos["by_centroid"]["inside_region"]),
                          ("buffer_by_area", neg["by_area"]["buffer"], pos["by_area"]["buffer"])):
            check(f"{pfx}: отношение {key} = отрицательных / положительных ({k} / {n}), интервал 95% по Гарвуду",
                  (g[f"false_share_{key}"] == k / n, ci_matches(garwood(k, n), g[f"false_share_{key}_ci95"])),
                  (True, True))
        check(f"{pfx}: порог 5% как в заключительном контроле, отношение равнины в его пределах",
              (g["false_max"], g["within_rule"]),
              (ctl["false_max"], g["false_share_plain_by_area"] <= ctl["false_max"]))
        # сетка ниже принятого порога
        grid = g["lower_grid"]
        zs = [r["z_min"] for r in grid]
        check(f"{pfx}: сетка ниже порога: z_min убывают от принятого", (zs == sorted(zs, reverse=True),
                                                                       all(z < cfg["z_min"] for z in zs)), (True, True))
        by_z = {r["threshold"]["z_min"]: r for r in sweep if r["threshold"]["min_cells"] == cfg["min_cells"]}
        check(f"{pfx}: сетка по центроиду как в развёртке каталога `null_control_{gas}_2019-2025.json`",
              [(r["z_min"], r["by_centroid"]["positive"], r["by_centroid"]["negative"]) for r in grid],
              [(z, by_z[z]["positive"]["inside_region"], by_z[z]["negative"]["inside_region"]) if z in by_z
               else (z, None, None) for z in zs])
        bad_grid = []
        for r in grid:
            for rule_key in ("by_area", "by_centroid"):
                x = r[rule_key]
                if x["false_share"] != x["negative"] / x["positive"] or not ci_matches(
                        garwood(x["negative"], x["positive"]), x["ci95"]):
                    bad_grid.append((r["z_min"], rule_key))
        check(f"{pfx}: сетка: отношения и интервалы 95% по числам полей", bad_grid, [])
        check(f"{pfx}: выбор порога по правилу 5% тот же (`same_threshold_choice`: на всех шагах ниже отношение "
              "по доле площади выше 5%)",
              (g["same_threshold_choice"], all(r["by_area"]["false_share"] > g["false_max"] for r in grid)),
              (True, True))


# --- 8. рисунки статьи --------------------------------------------------------------------------

FIGURES = ("fig2_sources_map", "fig3_seasonal_cycle", "fig4_episodes_map", "fig5_reference_match")


def figure_input_path(path: str) -> Path | None:
    """Путь входа рисунка в пакете (в провенансе пути рабочего репозитория); None, если входа нет в пакете."""
    if path.startswith("supplement/no2-so2/"):
        return ROOT / path[len("supplement/no2-so2/"):]
    if path.startswith("supplement/data/"):
        return ROOT.parent / "data" / path[len("supplement/data/"):]
    if path.startswith("docs/v3/catalog_v350/"):
        return DATA / "checks" / Path(path).name
    return None


def check_figures() -> None:
    prov = load_json(ROOT / "figures" / "figures_provenance.json")["figures"]
    v3 = CODE / "py" / "v3"
    missing: List[str] = []
    for name in FIGURES:
        f = prov[name]
        check(f"рисунки: {name}: файлы рисунка (png, svg) как в провенансе",
              [o["path"] for o in f["outputs"] if sha(ROOT / "figures" / Path(o["path"]).name) != o["sha256"]], [])
        check(f"рисунки: {name}: скрипт и общий модуль как в провенансе, сверок с расхождением нет",
              (sha(v3 / Path(f["script"]).name), sha(v3 / "fig_v3_common.py"), f["checks_failed"]),
              (f["script_sha256"], f["common_module_sha256"], 0))
        bad, n_in, n_lf = [], 0, 0
        for i in f["inputs"]:
            p = figure_input_path(i["path"])
            if p is None:
                missing.append(i["path"])
                continue
            n_in += 1
            if sha(p) == i["sha256"]:
                continue
            if sha_lf(p) == i["sha256"]:
                n_lf += 1
                continue
            bad.append(i["path"])
        check(f"рисунки: {name}: входы в пакете ({n_in}, из них {n_lf} с CRLF в пакете) как в провенансе", bad, [])
    check("рисунки: входы вне пакета (подложка карт)", sorted(set(missing)),
          ["data/map_layers/admin1.geojson", "data/map_layers/rivers.geojson"])


# --- 4. код -----------------------------------------------------------------------------------

# sha256 скриптов, записанные в отчётах 3.5.0 (префикс, окончания строк копии, по которой считали).
REPORTED_SCRIPT_SHA = {
    "s_vs_mad_sample.py": ("6341bcee4ac4", "lf"),
    "sensitivity_so2_2019_2024.py": ("b8a388fb0d0f", "lf"),
    "seasonal_cycle.py": ("a689fea6da9f", "crlf"),
    "sensitivity_v350.py": ("2fb125b546fa", "crlf"),
    "shortening_control_so2.py": ("af7b8a6ae769", "crlf"),
}


def code_files() -> List[Path]:
    return sorted(p for p in (CODE / "py").rglob("*.py") if "__pycache__" not in p.parts)


def write_code_manifest() -> None:
    files = {p.relative_to(CODE).as_posix(): sha(p) for p in code_files()}
    dep = ROOT.parent / "code" / "py" / "rca" / "detection_ch4.py"
    manifest = {
        "note": "sha256 файлов кода части no2-so2 в том виде, как они опубликованы (LF); "
                "внешняя зависимость из части 1 считается с окончаниями LF при любом core.autocrlf",
        "files": files,
        "external_dependencies": {"../code/py/rca/detection_ch4.py": sha_lf(dep)},
    }
    (CODE / "MANIFEST.json").write_bytes((json.dumps(manifest, ensure_ascii=False, indent=1) + "\n").encode("utf-8"))
    print(f"code/MANIFEST.json: {len(files)} файлов")


def check_code() -> None:
    man = load_json(CODE / "MANIFEST.json")
    listed = set(man["files"])
    present = {p.relative_to(CODE).as_posix() for p in code_files()}
    check("код: состав совпадает с MANIFEST.json", sorted(present ^ listed), [])
    bad = [k for k, v in man["files"].items() if (CODE / k).exists() and sha(CODE / k) != v]
    check("код: sha256 совпадают с MANIFEST.json", bad, [])
    for rel, v in man["external_dependencies"].items():
        check(f"код: зависимость {rel}", sha_lf((ROOT / rel).resolve()), v)
    v3 = CODE / "py" / "v3"
    for name, (prefix, eol) in REPORTED_SCRIPT_SHA.items():
        got = sha(v3 / name) if eol == "lf" else sha_crlf(v3 / name)
        check(f"код: {name} против sha256 в отчёте ({eol})", got[: len(prefix)], prefix)
    sens = load_json(DATA / "checks" / "sensitivity_v350.json")["provenance"]
    check("код: sensitivity_v350.py против sha256 в sensitivity_v350.json (crlf)",
          sha_crlf(v3 / "sensitivity_v350.py"), sens["script_sha256"])
    sc = load_json(DATA / "checks" / "shortening_control_so2.json")["provenance"]
    check("код: shortening_control_so2.py против shortening_control_so2.json (crlf)",
          sha_crlf(v3 / "shortening_control_so2.py"), sc["script_sha256"])
    check("код: sensitivity_so2_2019_2024.py против shortening_control_so2.json (lf)",
          sha(v3 / "sensitivity_so2_2019_2024.py"), sc["source_script_sha256"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write-code-manifest", action="store_true", help="пересоздать code/MANIFEST.json")
    args = ap.parse_args()
    if args.write_code_manifest:
        write_code_manifest()
        return 0
    check_data_hashes()
    check_catalog()
    check_catalog_csv()
    check_series()
    check_episodes()
    check_reference()
    check_tables()
    check_review()
    check_plain()
    check_membership()
    check_plain_null_control()
    check_figures()
    check_code()
    print("\n".join(results))
    n_fail = sum(r.startswith("[FAIL]") for r in results)
    print(f"\n{len(results) - n_fail} из {len(results)} проверок пройдены")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
