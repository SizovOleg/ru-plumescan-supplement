"""Рис. 5 третьей статьи (в статье рис. 4): сопоставление выделенных полей с внешними каталогами
точечных источников NOx (Beirle et al., 2023) и SO₂ (Fioletov et al., 2023, 2026) (подпись и первое
упоминание: итоговая редакция `article/v3_paper/review/manuscript_v3_final_2026-12-07.md`,
абзац «Внешние каталоги»). Сопоставление идёт с внешним каталогом как с эталоном сравнения, а не с истиной (CLAUDE.md §3.3).

По каждому газу горизонтальные полосы: доля внешних источников области расчёта по квартилям эмиссии и
в целом, разбитая на взаимоисключающие исходы: найден внутри полигона поля и не далее 25 км от пика или
центроида; найден внутри полигона, но дальше 25 км; найден вне полигона не далее 25 км; не найден, но в
15 км есть лишь группа из 1-3 ячеек выше z_min. Строка «случайный сдвиг»: доля найденных при 1000 сдвигах
внешних точек на 150-400 км (среднее и 5-95%). Под заголовком панели: число полей без внешнего аналога.

Вход: `supplement/no2-so2/data/checks/reference_comparison.json` (исходы по источникам, квартили),
`checks/reference_chance_v350.json` (случайный уровень, доли площади). Сверка с числами текста.

Использование (из корня репозитория):
    python src/py/v3/fig_v3_5_reference.py
"""

from __future__ import annotations

import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig_v3_common as C  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

STEM = "fig5_reference_match_300dpi"
COMPARISON = C.DATA / "checks" / "reference_comparison.json"
CHANCE = C.DATA / "checks" / "reference_chance_v350.json"
REF_NAME = {"NO2": "NOx, Beirle et al. (2023)", "SO2": "SO₂, Fioletov et al. (2023)"}

# исходы: ключ, подпись, заливка, цвет числа, штриховка
OUTCOMES = [
    ("poly25", "внутри полигона, до 25 км от пика или центроида", "#1f5a96", "white", None),
    ("poly", "внутри полигона, далее 25 км от пика и центроида", "#6f9fd3", "white", None),
    ("near25", "вне полигона, до 25 км от пика или центроида", "#b8d3ee", C.C_TEXT, None),
    ("miss", "не найден (группа из 1-3 ячеек)", "#e6e6e6", C.C_TEXT, "////"),
]
C_CHANCE = "#1a1a1a"


def outcome(r: dict) -> str:
    """Взаимоисключающий исход сопоставления одного внешнего источника."""
    if r["match_polygon"] and r["match_25km"]:
        return "poly25"
    if r["match_polygon"]:
        return "poly"
    if r["match_25km"]:
        return "near25"
    if r["threshold_status"] == "near_threshold":
        return "miss"
    return "other"


def quartile_labels(edges: list[float]) -> list[str]:
    """Подписи квартилей эмиссии снизу вверх (1-й ... 4-й), кт/год, десятичная запятая."""
    e = [C.fnum(x) for x in edges]
    return [f"до {e[0]}", f"{e[0]}-{e[1]}", f"{e[1]}-{e[2]}", f"более {e[2]}"]


def gas_stats(gas: str, cmp: dict, chance: dict, checks: C.Checks) -> dict:
    g = cmp["gases"][gas]
    refs = g["refs"]
    out = {"n": len(refs), "edges": g["quartile_edges_kt_yr"], "rows": {}, "refs": refs}
    strata = sorted({r["stratum"] for r in refs}, key=lambda s: int(s[1]))
    out["strata"] = strata
    for s in strata + ["all"]:
        rs = refs if s == "all" else [r for r in refs if r["stratum"] == s]
        out["rows"][s] = {k: sum(outcome(r) == k for r in rs) for k, *_ in OUTCOMES} | {"n": len(rs)}
    ch = chance["gases"][gas]
    out["chance"] = ch["shifted"]["found"]
    out["area_share"] = ch["area_share_domain"]
    out["unmatched"] = g["ours_unmatched_total"]
    out["n_fields"] = g["ours"]["n_fields"]
    checks.eq(f"{gas}: исходов вне четырёх классов", sum(outcome(r) == "other" for r in refs), 0)
    checks.eq(f"{gas}: внешних источников в области", len(refs), C.CONTROL[gas]["ref_n"])
    found = sum(r["match_any"] for r in refs)
    checks.eq(f"{gas}: найдено", found, C.CONTROL[gas]["ref_found"])
    checks.eq(f"{gas}: внутри полигона", sum(r["match_polygon"] for r in refs), C.CONTROL[gas]["ref_polygon"])
    checks.eq(f"{gas}: не далее 25 км", sum(r["match_25km"] for r in refs), C.CONTROL[gas]["ref_25km"])
    checks.eq(f"{gas}: не найдено, группа из 1-3 ячеек в 15 км", out["rows"]["all"]["miss"],
              C.CONTROL[gas]["ref_near_threshold"])
    checks.eq(f"{gas}: найденное совпадает с reference_chance_v350.json",
              (sum(r["match_polygon"] for r in refs), sum(r["match_25km"] for r in refs), found),
              (ch["observed"]["polygon"], ch["observed"]["near25"], ch["observed"]["found"]))
    top = out["rows"][strata[-1]]
    checks.eq(f"{gas}: верхний квартиль, найдено из всех", (top["n"] - top["miss"], top["n"]),
              {"NO2": (10, 10), "SO2": (6, 6)}[gas])
    return out


def draw_panel(fig: plt.Figure, ax: plt.Axes, st: dict, gas: str, letter: str, title_x: float) -> None:
    rows = st["rows"]
    labels_q = quartile_labels(st["edges"])
    # сверху вниз: все источники, случайный сдвиг, разрыв, квартили с 4-го по 1-й
    order = [("all", "все источники"), ("chance", "случайный сдвиг")]
    order += [(s, labels_q[i]) for i, s in reversed(list(enumerate(st["strata"])))]
    ys = [5.6, 4.7, 3.3, 2.3, 1.3, 0.3]
    h = 0.62
    for (key, _), y in zip(order, ys):
        if key == "chance":
            c = st["chance"]
            m, lo, hi = 100 * c["mean"], 100 * c["p05"], 100 * c["p95"]
            ax.plot([lo, hi], [y, y], color=C_CHANCE, lw=0.9, solid_capstyle="butt", zorder=3)
            for xv in (lo, hi):
                ax.plot([xv, xv], [y - 0.13, y + 0.13], color=C_CHANCE, lw=0.9, zorder=3)
            ax.plot([m], [y], marker="D", ms=3.8, color=C_CHANCE, mec="white", mew=0.6, zorder=4)
            ax.text(hi + 2.5, y, f"{C.fnum(m)}% ({C.fnum(lo)}-{C.fnum(hi)}%)", va="center", ha="left",
                    fontsize=6.4, color=C.C_TEXT)
            continue
        r = rows[key]
        left = 0.0
        for k, _, color, tcolor, hatch in OUTCOMES:
            cnt = r[k]
            if cnt == 0:
                continue
            w = 100.0 * cnt / r["n"]
            ax.barh(y, w, left=left, height=h, color=color, edgecolor="white", linewidth=0.6, hatch=hatch,
                    zorder=2)
            if hatch:
                # штриховка серым, граница белым зазором
                ax.barh(y, w, left=left, height=h, color="none", edgecolor="#9a9a9a", linewidth=0,
                        hatch=hatch, zorder=2.1)
            ax.text(left + w / 2, y, str(cnt), ha="center", va="center", fontsize=6.6, color=tcolor, zorder=3)
            left += w
        found = r["n"] - r["miss"]
        ax.text(101.5, y, f"{found} из {r['n']}", va="center", ha="left", fontsize=6.8,
                color=C.C_TEXT, fontweight="bold" if key == "all" else "normal")
    ax.set_yticks(ys)
    ax.set_yticklabels([lab for _, lab in order], fontsize=6.8)
    ax.set_ylim(-0.25, 6.15)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("доля внешних источников, %")
    ax.grid(axis="x", color=C.C_GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.text(0.0, ys[2] + 0.5, "квартили эмиссии, кт/год", ha="left", va="bottom", fontsize=6.4,
            color=C.C_TEXT2)
    ax.text(101.5, ys[0] + 0.5, "найдено", ha="left", va="bottom", fontsize=6.4, color=C.C_TEXT2)
    top = ax.get_position().y1
    fig.text(title_x, top + 0.045, f"{letter})", ha="left", va="bottom",
             fontsize=9.5, fontweight="bold", color=C.C_TEXT)


def main() -> int:
    C.setup_style()
    print("Рис. 5: сопоставление с внешними каталогами")
    checks = C.Checks("fig5")
    cmp = json.loads(COMPARISON.read_text(encoding="utf-8"))
    chance = json.loads(CHANCE.read_text(encoding="utf-8"))
    st = {gas: gas_stats(gas, cmp, chance, checks) for gas in C.GASES}

    # числа текста
    no2, so2 = st["NO2"], st["SO2"]
    pos = lambda refs, p: sum(r["position"] == p for r in refs)  # noqa: E731
    checks.eq("NO2: внутри равнины и в буфере", (pos(no2["refs"], "inside_region"), pos(no2["refs"], "buffer")),
              (17, 21))
    checks.eq("NO2: не далее 50 км", sum(r["match_50km"] for r in no2["refs"]), 32)
    checks.eq("NO2: только внутри полигона (дальше 25 км)", no2["rows"]["all"]["poly"], 13)
    checks.eq("NO2: из них не далее 25 км от пика сектора", cmp["gases"]["NO2"]["misses_via_subcores"], 10)
    so2_in = [r for r in so2["refs"] if r["position"] == "inside_region"]
    checks.eq("SO2: внутри равнины, найдено из всех", (sum(r["match_any"] for r in so2_in), len(so2_in)), (4, 6))
    checks.eq("SO2: доля найденных, %", round(100 * 16 / so2["n"]), 67)
    miss = [r for r in so2["refs"] if outcome(r) == "miss"]
    hit = [r for r in so2["refs"] if r["match_any"]]
    checks.eq("SO2: ненайденные только в двух нижних квартилях",
              sorted({r["stratum"] for r in miss}) == sorted(so2["strata"][:2]), True)
    checks.eq("SO2: наибольшая эмиссия ненайденных не выше 37,2 кт/год",
              max(r["emission_kt_yr"] for r in miss) <= 37.22, True)
    checks.eq("SO2: медиана эмиссии ненайденных и найденных, кт/год",
              (round(statistics.median(r["emission_kt_yr"] for r in miss), 1),
               round(statistics.median(r["emission_kt_yr"] for r in hit), 1)), (18.0, 66.9))
    nt = cmp["gases"]["SO2"]["near_threshold_refs"]
    checks.eq("SO2: wmax групп у ненайденных (мин, макс)",
              (round(min(x["window"]["wmax_max"] for x in nt), 2), round(max(x["window"]["wmax_max"] for x in nt), 2)),
              (1.86, 2.63))
    checks.eq("SO2: размер группы у ненайденных от 1 до 3 ячеек",
              all(1 <= x["window"]["component_cells"] <= 3 for x in nt), True)
    checks.eq("SO2: Троицкая ГРЭС (Troitsk) среди ненайденных, кт/год",
              [round(r["emission_kt_yr"], 1) for r in miss if r["name"] == "Troitsk"], [2.5])
    for gas, key, ctl in (("NO2", "found", (16.7, 5.7, 28.6)), ("SO2", "found", (8.9, 0.0, 21.7))):
        c = chance["gases"][gas]["shifted"][key]
        checks.eq(f"{gas}: случайный уровень найденных, % (среднее, 5%, 95%)",
                  (round(100 * c["mean"], 1), round(100 * c["p05"], 1), round(100 * c["p95"], 1)), ctl)
    c = chance["gases"]["NO2"]["shifted"]
    checks.eq("NO2: случайный уровень, полигоны и 25 км, %",
              (round(100 * c["polygon"]["mean"], 1), round(100 * c["polygon"]["p95"], 1),
               round(100 * c["near25"]["mean"], 1), round(100 * c["near25"]["p05"], 1),
               round(100 * c["near25"]["p95"], 1)), (9.7, 18.9, 11.0, 2.9, 21.6))
    checks.eq("доли площади полигонов и зон приёмки, % (NO2, SO2)",
              tuple(round(100 * st[g]["area_share"][k], 1) for g in C.GASES for k in ("polygons_km2", "zone_km2")),
              (5.0, 10.9, 1.1, 6.5))
    checks.eq("полей без внешнего аналога (NO2, SO2)", (no2["unmatched"], so2["unmatched"]), (217, 271))

    # ---------------------------------------------------------------- рисунок
    # сетка в мм: подписи строк 21, полосы 47, подписи «найдено» 14 на панель
    fig_w, fig_h = 170.0, 68.0
    fig = plt.figure(figsize=(fig_w * C.MM, fig_h * C.MM), dpi=300)
    lab_mm, bar_mm, right_mm, bottom_mm, plot_h_mm = 21.0, 47.0, 14.0, 23.0, 38.0
    for i, gas in enumerate(C.GASES):
        x0 = 2.0 + i * (lab_mm + bar_mm + right_mm + 2.0)
        ax = fig.add_axes([(x0 + lab_mm) / fig_w, bottom_mm / fig_h, bar_mm / fig_w, plot_h_mm / fig_h])
        draw_panel(fig, ax, st[gas], gas, "аб"[i], x0 / fig_w)
    h = [Patch(facecolor=col, edgecolor="#9a9a9a" if hatch else "white", hatch=hatch, linewidth=0.4, label=lab)
         for _, lab, col, _, hatch in OUTCOMES]
    h.append(Line2D([], [], color=C_CHANCE, lw=0.9, marker="D", ms=3.8, mec="white", mew=0.6,
                    label="случайный сдвиг (среднее и 5-95%)"))
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=2, fontsize=6.6, frameon=False,
               handlelength=2.0, columnspacing=1.8, labelspacing=0.35, borderaxespad=0.2)
    outs = C.save(fig, STEM)
    plt.close(fig)

    C.write_provenance(
        "fig5_reference_match", caption_no=5, script=Path(__file__),
        command="python src/py/v3/fig_v3_5_reference.py", inputs=[COMPARISON, CHANCE], outputs=outs,
        checks=checks,
        extra={"baseline": "vs reference, не vs ground truth (CLAUDE.md §3.3)",
               "outcome_rule": "poly25: match_polygon и match_25km; poly: только match_polygon; near25: только "
                               "match_25km; miss: threshold_status near_threshold",
               "rows": {g: st[g]["rows"] for g in C.GASES},
               "chance_found": {g: {k: round(st[g]["chance"][k], 4) for k in ("mean", "p05", "p95")}
                                for g in C.GASES}})
    print(f"  сверок с расхождением: {checks.n_fail}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
