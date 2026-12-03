"""Проверка части NO2/SO2: числа статьи и sha256 файлов против реестра чисел.

Скрипт проверяет опубликованные файлы части `no2-so2/` без доступа к Earth Engine:

1. sha256 файлов данных против значений, записанных в реестре чисел статьи (каталог,
   помесячные ряды, эпизоды, проверочные отчёты), и связь каталога с отчётом нулевого
   контроля через sha256 в шапке GeoJSON;
2. числа рукописи (разделы 3 и 4), пересчитанные по самим данным: состав каталога, типы и
   основания атрибуции, обеспеченность рядов, эпизоды, сопоставление с внешними каталогами,
   синтетический сигнал, чувствительность;
3. таблицы `data/tables/*.csv` против значений рукописи (редакция 2026-12-03: табл. 1 в пять
   столбцов, дополнительные таблицы S1-S8) и против `tables_provenance.json`, развёртку каталога
   в CSV против GeoJSON;
4. sha256 кода против `code/MANIFEST.json` и против sha256 скриптов, записанных в отчётах
   (часть отчётов писалась на Windows по копии с CRLF, это учтено явно);
5. полные sha256 замороженных входов (якоря спецификации синхронизации 2026-12-03) и числа
   разбора рецензии из `checks/review_checks_v350.json` и `checks/reference_chance_v350.json`
   (площади, рамка Норильска, атрибуция без смежности, случайный уровень сдвигового контроля).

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
                    conf=(165, 78), inside_tier=(84, 53), types=dict(energy=35, metallurgy=4, refining=0,
                    flare=30, gas_field=2, coal=0, city=31, mixed=46, unattributed=95),
                    basis=dict(inside_polygon=72, within_15km_of_peak=7, urban_overlap=28, adjacent_field=41,
                               none=95), cells=38324, largest=("NO2-F001", 4329), area=289823,
                    all_years=74, all_years_cat=72),
        "SO2": dict(records=308, fields=297, subcores=11, pos=(109, 184, 4), tiers=(98, 199),
                    conf=(159, 138), inside_tier=(25, 84), types=dict(energy=25, metallurgy=14, refining=1,
                    flare=2, gas_field=1, coal=6, city=11, mixed=47, unattributed=190),
                    basis=dict(inside_polygon=17, within_15km_of_peak=24, urban_overlap=11, adjacent_field=55,
                               none=190), cells=8316, largest=("SO2-F001", 2344), area=62885,
                    all_years=92, all_years_cat=71),
    }
    for gas, e in expected.items():
        props, fields = fields_of(gas)
        check(f"{gas} записей (поля + подъядра)", len(props), e["records"])
        check(f"{gas} полей", len(fields), e["fields"])
        check(f"{gas} подъядер", sum(p["level"] == "subcore" for p in props), e["subcores"])
        check(f"{gas} id уникальны", len({p["id"] for p in props}), e["records"])
        check(f"{gas} равнина / буфер / эталон",
              tuple(sum(p["position"] == k for p in fields)
                    for k in ("inside_region", "buffer", "external_reference")), e["pos"])
        check(f"{gas} ярус каталог / кандидат",
              tuple(sum(p["tier"] == k for p in fields) for k in ("catalogue", "candidate")), e["tiers"])
        check(f"{gas} ярус на равнине каталог / кандидат",
              tuple(sum(p["tier"] == k and p["position"] == "inside_region" for p in fields)
                    for k in ("catalogue", "candidate")), e["inside_tier"])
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
        check(f"{gas} активны все 7 лет, ярус каталог",
              sum(p["n_years_active"] == 7 and p["tier"] == "catalogue" for p in fields), e["all_years_cat"])
        check(f"{gas} версия и пресет", {(p["algorithm_version"], p["config_id"]) for p in props},
              {("3.5.0", "v3-default")})
    _, so2 = fields_of("SO2")
    rb = [p for p in so2 if "regional_bias" in p["artefact_flags"]]
    check("SO2 флаг регионального смещения: полей / на равнине",
          (len(rb), sum(p["position"] == "inside_region" for p in rb)), (41, 18))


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
    check("NO2 эпизоды: событий в основной выборке",
          sum(all(x["in_quota"] == "True" for x in rs) for rs in ev.values()), 52)
    check("NO2 эпизоды: записей в основной выборке", sum(r["in_quota"] == "True" for r in no2), 54)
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
    check("SO2 эпизоды: событий в основной выборке",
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
        check(f"S1 {cat}: в области / найдено / у порога / в полигоне / 25 км / 50 км / 25 км с подъядрами / "
              f"полей без аналога", got, exp)
        q4 = [x for x in r if x["emission_quartile"].startswith("Q4")]
        check(f"S1 {cat}: верхний квартиль найден", (sum(x["status"] == "found" for x in q4), len(q4)),
              (10, 10) if gas == "NO2" else (6, 6))
    near = [x for x in t if x["status"] == "near_threshold"]
    check("S1 Fioletov у порога: названия", sorted(x["name"] for x in near),
          sorted(["Rudny", "Middle-Ural", "Perm", "Karabash", "Sayanogorskiy", "Chebarkul", "Troitsk",
                  "Ufaleynikel"]))
    check("S1 у порога: wmax в 15 км, мин / макс",
          (min(float(x["window15km_wmax_max"]) for x in near), max(float(x["window15km_wmax_max"]) for x in near)),
          (1.86, 2.63))
    found = [float(x["emission_kt_yr"]) for x in t if x["catalogue"] == "fioletov2023" and x["status"] == "found"]
    check("S1 Fioletov: медиана эмиссии у порога / найденных, кт/год",
          (round(statistics.median(float(x["emission_kt_yr"]) for x in near), 1), round(statistics.median(found), 1)),
          (18.0, 66.9))


# Табл. 1 рукописи (редакция 2026-12-03, строки 63-76): NO2 внутри равнины, NO2 вся область,
# SO2 внутри равнины, SO2 вся область; пустая ячейка там, где показатель к равнине не относится.
MANUSCRIPT_TABLE1 = {
    "fields_total": ("137", "243", "109", "297"),
    "fields_buffer": ("", "103", "", "184"),
    "fields_external_reference": ("", "3", "", "4"),
    "tier_catalogue": ("84", "134", "25", "98"),
    "tier_candidate": ("53", "109", "84", "199"),
    "confident": ("128", "165", "87", "159"),
    "probable": ("9", "78", "22", "138"),
    "type_energy": ("16", "35", "10", "25"),
    "type_metallurgy": ("1", "4", "4", "14"),
    "type_refining": ("0", "0", "0", "1"),
    "type_flare": ("27", "30", "2", "2"),
    "type_gas_field": ("0", "2", "0", "1"),
    "type_coal": ("0", "0", "0", "6"),
    "type_city": ("11", "31", "3", "11"),
    "type_mixed": ("27", "46", "9", "47"),
    "type_unattributed": ("55", "95", "81", "190"),
    "area_thousand_km2": ("134.0", "289.8", "8.5", "62.9"),
}
TABLE1_COLS = ("NO2_inside_region", "NO2_computation_domain", "SO2_inside_region", "SO2_computation_domain")


def check_table1() -> None:
    rows = read_csv(DATA / "tables" / "table1_catalog_composition.csv")
    check("табл. 1: столбцы", list(rows[0].keys()), ["Показатель", *TABLE1_COLS])
    check("табл. 1: строки как в рукописи", [r["Показатель"] for r in rows], list(MANUSCRIPT_TABLE1))
    got = {r["Показатель"]: tuple(r[c] for c in TABLE1_COLS) for r in rows}
    for key, expected in MANUSCRIPT_TABLE1.items():
        check(f"табл. 1: {key} (рукопись)", got.get(key), expected)
    # независимый пересчёт внутри равнины по GeoJSON (вся область сверена в check_catalog)
    for i, gas in enumerate(("NO2", "SO2")):
        _, fields = fields_of(gas)
        ins =[p for p in fields if p["position"] == "inside_region"]
        recount = (len(ins), sum(p["tier"] == "catalogue" for p in ins), sum(p["confidence"] == "confident" for p in ins),
                   sum(p["source_type"] == "unattributed" for p in ins), f"{sum(p['area_km2'] for p in ins) / 1000:.1f}")
        table = tuple(got[k][2 * i] for k in ("fields_total", "tier_catalogue", "confident", "type_unattributed",
                                               "area_thousand_km2"))
        check(f"табл. 1: {gas} внутри равнины по GeoJSON (полей, основных, уверенных, неатрибут., площадь)",
              tuple(str(v) for v in recount), table)


def check_tables() -> None:
    check_table1()
    t2 = [(r["gas"], r["z"], r["events"], r["events_in_quota"], r["negative_events_in_quota"], r["ratio_pct"],
           r["ci95_lo_pct"], r["ci95_hi_pct"], r["tier"])
          for r in read_csv(DATA / "tables" / "tableS7_episode_threshold.csv")]
    check("S7 (перебор Z, до редакции 2026-12-03 табл. 2) как в рукописи", t2, [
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
    check("S8 (нулевой контроль, до редакции 2026-12-03 табл. 3) как в рукописи", t3, [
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
        check(f"разбор {gas}: объектная или городская атрибуция без смежности (полей, %, внутри равнины из)",
              (oa["n"], r1(oa["share"]), oa["by_position"]["inside_region"]["n"],
               oa["by_position"]["inside_region"]["of"]), attr)
        bs = g["crosstabs"]["buffer_share"]
        check(f"разбор {gas}: доля буфера в полях и ячейках, %", (r1(bs["fields"]), r1(bs["cells"])), buf)
        ty = g["crosstabs"]["two_years"]
        check(f"разбор {gas}: поля ровно с двумя активными годами (всего, малых, неатрибут., внутри равнины)",
              (ty["n"], ty["by_tier"].get("candidate", 0), ty["unattributed"], ty["by_position"].get("inside_region", 0)),
              two)
        pe = g["episodes"]["events"]["with_plain_field"]
        check(f"разбор {gas}: события эпизодов у полей равнины (всего, в выборке без помех)",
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
    check_code()
    print("\n".join(results))
    n_fail = sum(r.startswith("[FAIL]") for r in results)
    print(f"\n{len(results) - n_fail} из {len(results)} проверок пройдены")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
