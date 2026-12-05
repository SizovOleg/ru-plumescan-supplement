"""Таблица 1 статьи о каталоге NO2/SO2 (3.5.0) и дополнительные таблицы S1-S9 в CSV.

Источники (все, кроме S6, лежат в этом пакете):
- табл. 1 и S9: `data/catalog/sources_{gas}_2019-2025.geojson` (записи `level = field`) и таблица
  принадлежности `data/checks/plain_membership_v350.csv`; один файл из пяти столбцов: показатель, затем для
  каждого газа «поля равнины» (табл. 1 статьи: поля, у которых не менее трети площади лежит внутри равнины
  с акваторией Обской губы, `class_article = plain`) и «вся область расчёта» (дополнительная табл. S9:
  все поля; строки буфера и внешнего эталона по признаку каталога `position`, то есть по центроиду);
- S7 (перебор Z эпизодов; прежде табл. 2 статьи): `data/episodes/episodes_{gas}_2019-2025.geojson`, член
  `config.z_sweep` и `config.acceptance`;
- S8 (нулевой контроль; прежде табл. 3 статьи): `data/checks/null_control_{gas}_2019-2025.json`;
- S1: `data/checks/reference_comparison.json` (сопоставление с Beirle et al., 2023 и Fioletov et al., 2023);
- S2: `data/checks/synthetic_v2_{gas}_2021-2022.json` (синтетический сигнал);
- S3, S4: `data/checks/sensitivity_v350.json` (порог выделения, минимум ячеек, уровень t);
- S5: `data/checks/shortening_control_so2.json` и `sensitivity_v350.json` (каталоги SO2 без 2025 и без 2019 г.);
- S6: `s_vs_mad_sample.json` (S против классического MAD); файл не публикуется, потому что содержит
  локальные пути машины расчёта, поэтому S6 пересобирается только при `--s-vs-mad ПУТЬ`, иначе
  опубликованный `tableS6_s_vs_mad.csv` не трогается.

Ничего не пересчитывается: значения берутся из файлов как есть, проценты округляются до 0,1.

Запуск из корня части `no2-so2/`:

    python code/py/supplement/build_tables_v3.py [--data data] [--s-vs-mad ПУТЬ]

Скрипт пишет `data/tables/*.csv` (UTF-8, LF) и `data/tables/tables_provenance.json`
с sha256 входов и выходов.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence

VERSION = "1.2"
GASES = ("NO2", "SO2")
TYPE_ORDER = ("energy", "metallurgy", "refining", "flare", "gas_field", "coal", "city", "mixed",
              "unattributed")

inputs: Dict[str, str] = {}
outputs: Dict[str, str] = {}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> Any:
    inputs[path.as_posix()] = sha256(path)
    return json.loads(path.read_text(encoding="utf-8"))


def load_csv(path: Path) -> List[Dict[str, str]]:
    inputs[path.as_posix()] = sha256(path)
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def pct(value: Optional[float]) -> str:
    """Доля в процентах с одним знаком; пустая ячейка для отсутствующего значения."""
    if value is None:
        return ""
    return f"{100.0 * value:.1f}"


def ratio_pct(neg: int, pos: int) -> str:
    return pct(neg / pos) if pos else ""


def num(value: Any, nd: int = 4) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return f"{round(value, nd):g}" if abs(value) < 1e6 else f"{value:.{nd}f}"
    return str(value)


def write(path: Path, header: Sequence[str], rows: Iterable[Sequence[Any]]) -> None:
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    n = 0
    for row in rows:
        w.writerow(["" if v is None else v for v in row])
        n += 1
    path.write_bytes(buf.getvalue().encode("utf-8"))
    outputs[path.as_posix()] = sha256(path)
    print(f"{path.as_posix()}: {n} строк")


# --- табл. 1 ----------------------------------------------------------------------------------

TABLE1_HEADER = ["Показатель", "NO2_inside_region", "NO2_computation_domain", "SO2_inside_region",
                 "SO2_computation_domain"]
# строки «в буфере» и «у внешнего эталона» у полей равнины не имеют смысла: ячейка пустая, как в статье
DOMAIN_ONLY = ("fields_buffer", "fields_external_reference")


def plain_ids(data: Path, gas: str) -> set:
    """Поля равнины одного газа по таблице принадлежности (`class_article = plain`)."""
    rows = load_csv(data / "checks" / "plain_membership_v350.csv")
    return {r["id"] for r in rows if r["gas"] == gas and r["class_article"] == "plain"}


def composition(fields: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Счётчики табл. 1 по набору полей (записи `level = field`)."""
    s: Dict[str, Any] = {
        "fields_total": len(fields),
        "fields_buffer": sum(p["position"] == "buffer" for p in fields),
        "fields_external_reference": sum(p["position"] == "external_reference" for p in fields),
        "tier_catalogue": sum(p["tier"] == "catalogue" for p in fields),
        "tier_candidate": sum(p["tier"] == "candidate" for p in fields),
        "confident": sum(p["confidence"] == "confident" for p in fields),
        "probable": sum(p["confidence"] == "probable" for p in fields),
    }
    for t in TYPE_ORDER:
        s[f"type_{t}"] = sum(p["source_type"] == t for p in fields)
    s["area_thousand_km2"] = f"{sum(p['area_km2'] for p in fields) / 1000.0:.1f}"
    return s


def table1(data: Path, out: Path) -> None:
    cols: List[Dict[str, Any]] = []
    for gas in GASES:
        fc = load(data / "catalog" / f"sources_{gas}_2019-2025.geojson")
        fields = [f["properties"] for f in fc["features"] if f["properties"]["level"] == "field"]
        ids = plain_ids(data, gas)
        unknown = sorted(ids - {p["id"] for p in fields})
        if unknown:
            raise SystemExit(f"{gas}: полей таблицы принадлежности нет в каталоге: {unknown[:5]}")
        inside = composition([p for p in fields if p["id"] in ids])
        for k in DOMAIN_ONLY:
            inside[k] = ""
        cols += [inside, composition(fields)]
    keys = list(cols[1])
    write(out / "table1_catalog_composition.csv", TABLE1_HEADER,
          ([k] + [c[k] for c in cols] for k in keys))


# --- S7 (прежде табл. 2 статьи) ---------------------------------------------------------------

def table_s7(data: Path, out: Path) -> None:
    rows: List[List[Any]] = []
    for gas in GASES:
        cfg = load(data / "episodes" / f"episodes_{gas}_2019-2025.geojson")["config"]
        acc = cfg["acceptance"]
        for r in cfg["z_sweep"]["rows"]:
            z = r["z"]
            tier = []
            if z == acc["z_reliable"]:
                tier.append("reliable")
            if z == acc["z_candidate"]:
                tier.append("candidate")
            rows.append([gas, num(z), r["episodes"], r["episodes_quota"], r["episodes_quota_undetermined"],
                         r["negatives_quota"], ratio_pct(r["negatives_quota"], r["positives_quota"]),
                         pct(r["false_share_quota_lo"]), pct(r["false_share_quota_hi"]),
                         r["records"]["episodes"], r["records"]["episodes_quota"],
                         "+".join(tier)])
    write(out / "tableS7_episode_threshold.csv",
          ["gas", "z", "events", "events_in_quota", "events_quota_undetermined",
           "negative_events_in_quota", "ratio_pct", "ci95_lo_pct", "ci95_hi_pct",
           "records", "records_in_quota", "tier"], rows)


# --- S8 (прежде табл. 3 статьи) ---------------------------------------------------------------

ADOPTED_Z = {"NO2": 2.8, "SO2": 1.8}


def table_s8(data: Path, out: Path) -> None:
    rows: List[List[Any]] = []
    for gas in GASES:
        nc = load(data / "checks" / f"null_control_{gas}_2019-2025.json")
        for r in nc["rows"]:
            z = r["threshold"]["z_min"]
            pos, neg = r["positive"], r["negative"]
            lo, hi = r["false_share_inside_ci95"]
            rows.append([gas, f"{z:.1f}", num(abs(z - ADOPTED_Z[gas]) < 1e-9),
                         pos["inside_region"], neg["inside_region"],
                         ratio_pct(neg["inside_region"], pos["inside_region"]), pct(lo), pct(hi),
                         pos["buffer"], neg["buffer"], ratio_pct(neg["buffer"], pos["buffer"]),
                         pos["external_reference"], neg["external_reference"], pos["total"], neg["total"]])
    write(out / "tableS8_null_control.csv",
          ["gas", "z_min", "adopted", "inside_positive", "inside_negative", "inside_ratio_pct",
           "inside_ci95_lo_pct", "inside_ci95_hi_pct", "buffer_positive", "buffer_negative",
           "buffer_ratio_pct", "external_positive", "external_negative", "total_positive",
           "total_negative"], rows)


# --- S1 ---------------------------------------------------------------------------------------

def table_s1(data: Path, out: Path) -> None:
    rc = load(data / "checks" / "reference_comparison.json")
    names = {"NO2": "beirle2023", "SO2": "fioletov2023"}
    rows: List[List[Any]] = []
    for gas in GASES:
        g = rc["gases"][gas]
        for r in g["refs"]:
            near = r.get("nearest") or {}
            sub = r.get("nearest_subcore") or {}
            win = r.get("threshold_window") or {}
            rows.append([names[gas], gas, r["ref_id"], r["name"], r.get("type", ""), r.get("country", ""),
                         num(r["lon"], 5), num(r["lat"], 5), num(r["emission_kt_yr"], 2),
                         num(r.get("emission_kg_s"), 4), r["stratum"],
                         r["position"], r["threshold_status"], num(r["match_polygon"]),
                         r.get("inside_field") or "", near.get("id", ""), near.get("by", ""),
                         num(r.get("dist_km"), 1), num(r["match_25km"]), num(r["match_50km"]),
                         num(r["match_25km_subcores"]), r.get("inside_subcore") or "",
                         sub.get("id", ""), num(sub.get("dist_km"), 1),
                         win.get("wmax_max", ""), win.get("component_cells", ""),
                         win.get("cells_above", "")])
    write(out / "tableS1_external_catalogues.csv",
          ["catalogue", "gas", "ref_id", "name", "type", "country", "lon", "lat", "emission_kt_yr",
           "emission_kg_s", "emission_quartile", "position", "status", "inside_polygon", "inside_field_id",
           "nearest_field_id", "nearest_by", "dist_centroid_or_peak_km", "match_25km", "match_50km",
           "match_25km_with_subcores", "inside_subcore_id", "nearest_subcore_id",
           "nearest_subcore_dist_km", "window15km_wmax_max", "window15km_largest_component_cells",
           "window15km_cells_above_zmin"], rows)


# --- S2 ---------------------------------------------------------------------------------------

def table_s2(data: Path, out: Path) -> None:
    rows: List[List[Any]] = []
    for gas in GASES:
        sy = load(data / "checks" / f"synthetic_v2_{gas}_2021-2022.json")
        z_min = sy["config"]["segmentation"]["z_min"]
        for site in sy["config"]["sites"]:
            name = site["name"]
            bs = sy["analysis"]["by_site"][name]
            rs = sy["ring_spread"][name]
            transfer = next(iter(rs["transfer"].values()))
            a_star = z_min * rs["S_summer_median"] / transfer if transfer else None
            for amp, cell in bs["by_amplitude"].items():
                rows.append([gas, name, num(site["lon"], 3), num(site["lat"], 3), num(float(amp), 1),
                             num(cell["field"]), cell["field_cells"], num(cell["wmax_centre"], 3),
                             num(cell["field_touches_edge"]), num(cell["recovered"]),
                             num(bs["min_amplitude_recovered"], 1), num(rs["mad_summer_median"], 3),
                             num(rs["S_summer_median"], 3), num(transfer, 4), num(a_star, 1)])
    write(out / "tableS2_synthetic_signal.csv",
          ["gas", "site", "lon", "lat", "amplitude_umol_m2", "field_near_site", "field_cells",
           "wmax_site_cell", "field_touches_window_edge", "recovered", "min_amplitude_recovered_umol_m2",
           "s_summer_umol_m2", "sigma_summer_umol_m2", "peak_transfer", "a_star_umol_m2"], rows)


# --- S3, S4 -----------------------------------------------------------------------------------

def table_s3_s4(data: Path, out: Path) -> Dict[str, Any]:
    sens = load(data / "checks" / "sensitivity_v350.json")
    rows3: List[List[Any]] = []
    rows4: List[List[Any]] = []
    for gas in GASES:
        g = sens["gases"][gas]
        for item in g["grid"]:
            res = g["results"][item["id"]]
            if item["kind"] == "fields":
                pos = res["counts"]["positive"]
                neg = res["counts"]["negative"]
                ri, rb = res["ratio_inside"], res["ratio_buffer"]
                comp = res["composition"]
                rows3.append([gas, f"{item['z_min']:.1f}", item["min_cells"], num(item["base"]),
                              pos["inside_region"]["total"], pos["inside_region"]["catalogue"],
                              pos["inside_region"]["candidate"], neg["inside_region"]["total"],
                              ratio_pct(ri["negative"], ri["positive"]), pct(ri["ci95"][0]), pct(ri["ci95"][1]),
                              pos["buffer"]["total"], neg["buffer"]["total"],
                              ratio_pct(rb["negative"], rb["positive"]), pct(rb["ci95"][0]), pct(rb["ci95"][1]),
                              comp["base"]["n"], comp["base"]["matched"], pct(comp["base"]["share"]),
                              comp["any_overlap"]["matched"], pct(comp["any_overlap"]["share"]),
                              comp["tier_catalogue"]["n"], comp["tier_catalogue"]["matched"],
                              pct(comp["tier_catalogue"]["share"])])
            else:
                b = res["buffer"]
                ch = res["change_vs_base"]
                rows4.append([gas, f"{item['t']:.1f}", num(item["base"]), b["positive"], b["negative"],
                              ratio_pct(b["negative"], b["positive"]), pct(b["ci95"][0]), pct(b["ci95"][1]),
                              res["positive_after_flags_buffer"], ch["gained"], ch["lost"],
                              num(res["t_not_above_z_min"])])
    write(out / "tableS3_sensitivity_threshold.csv",
          ["gas", "z_min", "min_cells", "base", "inside_positive", "inside_positive_catalogue",
           "inside_positive_candidate", "inside_negative", "inside_ratio_pct", "inside_ci95_lo_pct",
           "inside_ci95_hi_pct", "buffer_positive", "buffer_negative", "buffer_ratio_pct",
           "buffer_ci95_lo_pct", "buffer_ci95_hi_pct", "base_fields", "mutual_matched", "mutual_share_pct",
           "any_overlap_matched", "any_overlap_share_pct", "base_catalogue_fields",
           "catalogue_mutual_matched", "catalogue_mutual_share_pct"], rows3)
    write(out / "tableS4_confidence_level_buffer.csv",
          ["gas", "t", "base", "buffer_confident_positive", "buffer_confident_negative", "ratio_pct",
           "ci95_lo_pct", "ci95_hi_pct", "buffer_confident_after_flags", "became_confident",
           "ceased_confident", "t_not_above_z_min"], rows4)
    return sens


# --- S5 ---------------------------------------------------------------------------------------

def table_s5(data: Path, out: Path, sens: Dict[str, Any]) -> None:
    sc = load(data / "checks" / "shortening_control_so2.json")
    base = sc["base_3_5_0"]
    bres = sens["gases"]["SO2"]["results"]["z1.8-c4"]["ratio_inside"]
    loss = {item["control_year"]: item for item in sc["loss_by_control_year"]}
    rows: List[List[Any]] = [[
        "2019-2025", "", base["total"], base["inside_region"], base["buffer"], base["external_reference"],
        base["catalogue"], base["candidate"], bres["negative"],
        ratio_pct(bres["negative"], bres["positive"]), pct(bres["ci95"][0]), pct(bres["ci95"][1]),
        "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", base["cells_ge_zmin"]]]
    for v in sc["variants"]:
        f, r, m, a, d = v["fields"], v["ratio_inside"], v["mutual"], v["any_overlap"], v["disappeared"]
        ly = loss[v["control_year"]]
        rows.append([
            v["period"], v["control_year"], f["total"], f["inside_region"], f["buffer"],
            f["external_reference"], f["catalogue"], f["candidate"], r["negative"],
            ratio_pct(r["negative"], r["positive"]), pct(r["ci95"][0]), pct(r["ci95"][1]),
            m["total"]["matched"], pct(m["total"]["share"]), a["total"]["matched"], pct(a["total"]["share"]),
            pct(m["inside_region"]["share"]), pct(m["buffer"]["share"]), pct(m["catalogue"]["share"]),
            d["total"], d["by_position"]["inside_region"], d["by_position"]["buffer"],
            d["by_position"]["external_reference"], d["by_tier"]["catalogue"],
            ly["with"]["n"], ly["with"]["disappeared"], ly["without"]["n"], ly["without"]["disappeared"],
            v["cells_ge_zmin"]["positive"]["new"]])
    write(out / "tableS5_so2_seam_shortening.csv",
          ["period", "excluded_year", "fields_total", "fields_inside_region", "fields_buffer",
           "fields_external_reference", "tier_catalogue", "tier_candidate", "inside_negative",
           "inside_ratio_pct", "inside_ci95_lo_pct", "inside_ci95_hi_pct", "mutual_matched_of_297",
           "mutual_share_pct", "any_overlap_matched_of_297", "any_overlap_share_pct",
           "mutual_share_inside_pct", "mutual_share_buffer_pct", "mutual_share_catalogue_pct",
           "disappeared", "disappeared_inside", "disappeared_buffer", "disappeared_external",
           "disappeared_catalogue", "fields_active_in_excluded_year", "disappeared_of_active",
           "fields_not_active_in_excluded_year", "disappeared_of_not_active", "cells_wmax_ge_zmin"], rows)


# --- S6 ---------------------------------------------------------------------------------------

def table_s6(path: Path, out: Path) -> None:
    sm = load(path)
    rows: List[List[Any]] = []
    for gas in GASES:
        g = sm["gases"][gas]["pooled"]
        a, f, zr = g["all"]["ratio_eff"], g["fields"]["ratio_eff"], g["z"]["ratio"]
        cr = g["z"]["crossing"]
        months = ";".join(f"{y}-{m:02d}" for y, m in sm["sample"][gas])
        rows.append([gas, months, num(a["q50"], 2), num(a["q05"], 2), num(a["q95"], 2),
                     num(f["q50"], 2), num(f["q05"], 2), num(f["q95"], 2), num(zr["q50"], 2),
                     f"{cr['z_min']:.1f}", cr["n"], cr["above_s"], cr["lost"], cr["gained"],
                     pct(cr["share_other_side"]), pct(cr["lost_share_of_above_s"]),
                     g["fields_above_s"], g["fields_lost_all"]])
    write(out / "tableS6_s_vs_mad.csv",
          ["gas", "sample_months", "s_over_mad_all_median", "s_over_mad_all_q05", "s_over_mad_all_q95",
           "s_over_mad_fields_median", "s_over_mad_fields_q05", "s_over_mad_fields_q95",
           "z_mad_over_z_s_fields_median", "z_min", "field_cell_months", "field_cell_months_above_zmin_s",
           "dropped_below_zmin", "raised_above_zmin", "other_side_share_pct",
           "dropped_share_of_above_pct", "fields_with_cell_month_above_zmin_s",
           "fields_without_cell_month_above_zmin_mad"], rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data", help="каталог data/ части no2-so2")
    ap.add_argument("--s-vs-mad", default=None, help="путь к s_vs_mad_sample.json (для S6)")
    args = ap.parse_args()
    data = Path(args.data)
    out = data / "tables"
    out.mkdir(parents=True, exist_ok=True)
    table1(data, out)
    table_s1(data, out)
    table_s2(data, out)
    sens = table_s3_s4(data, out)
    table_s5(data, out, sens)
    table_s7(data, out)
    table_s8(data, out)
    prov_path = out / "tables_provenance.json"
    prev: Dict[str, Any] = {}
    if prov_path.exists():
        prev = json.loads(prov_path.read_text(encoding="utf-8"))
    if args.s_vs_mad:
        src = Path(args.s_vs_mad)
        table_s6(src, out)
        s6_input = {"file": src.name, "sha256": inputs.pop(src.as_posix())}
    else:
        print("S6: --s-vs-mad не задан, tableS6_s_vs_mad.csv не пересобирается")
        s6 = out / "tableS6_s_vs_mad.csv"
        if s6.exists():
            outputs[s6.as_posix()] = sha256(s6)
        s6_input = prev.get("s6_input", {})
    prov = {
        "script": "code/py/supplement/build_tables_v3.py",
        "version": VERSION,
        "inputs": {Path(k).relative_to(data).as_posix(): v for k, v in sorted(inputs.items())},
        "s6_input": s6_input,
        "outputs": {Path(k).name: v for k, v in sorted(outputs.items())},
    }
    prov_path.write_bytes((json.dumps(prov, ensure_ascii=False, indent=1) + "\n").encode("utf-8"))
    print(f"{prov_path.as_posix()}: записан")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
