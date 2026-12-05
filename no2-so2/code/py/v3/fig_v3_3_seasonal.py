"""Рис. 3 третьей статьи (в статье рис. 2): сезонный ход нормированного превышения NO₂ и SO₂ по типам
источников у полей внутри Западно-Сибирской равнины и абсолютное превышение SO₂ у Норильска (внешний
эталон) с выделением периода после перехода на алгоритм COBRA (подпись FIG_CAPTIONS[3] в
`article/v3_paper/review/build_v3_docx.py`; первое упоминание в разделе «Обеспеченность, сезонная и
межгодовая динамика» редакции «только по равнине» 2026-12-04, панель в упомянута в валидации).

Панели:
  а) NO₂, поля равнины (правило статьи: не менее трети площади поля внутри равнины с акваторией Обской
     губы, таблица `plain_membership_v350.json`): медиана по полям типа от медианы z поля в
     календарном месяце; поле входит в месяц, если месяц наблюдён не меньше чем в трёх годах (то же
     правило, что у `src/py/v3/seasonal_cycle.py`, ключ `type_cycle`); все шесть типов, представленных
     внутри равнины.
  б) SO₂, поля равнины: то же для типов из шести и более полей (как в тексте); ноябрь-февраль без
     наблюдений затенены. z берётся за весь период 2019-2025 гг., сезон 2025 г. после смены процессора
     входит в медианы (так считает и `seasonal_cycle.py`; ограничение решения 2026-09-26 касается
     абсолютных превышений).
  в) Норильск, поле SO2-F001 (внешний эталон, вне равнины; в статье относится к валидации): абсолютное
     превышение x − M в июне-августе по годам 2019-2024 гг., медиана этих лет и отдельно сезон 2025 г.
     (процессор L2 02.07, алгоритм COBRA, с 16.11.2024); 2025 г. с 2019-2024 гг. не объединяется.
Полый знак: месяц представлен менее чем тремя полями.

Вход (опубликованный пакет): `supplement/no2-so2/data/series/monthly_{gas}_2019-2025.csv`,
`supplement/no2-so2/data/catalog/catalog_{gas}_2019-2025.csv` (тип источника и положение поля), шапка
`catalog/sources_SO2_2019-2025.geojson` (пометка `product_break`). Сверка: расчёт по всем полям области
расчёта против `docs/v3/catalog_v350/seasonal_cycle.json`, расчёт по полям равнины против
`docs/v3/catalog_v350/plain_only_v350.json` (тот же каталог, sha256 входов записан там) и числа текста.

Использование (из корня репозитория):
    python src/py/v3/fig_v3_3_seasonal.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig_v3_common as C  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

STEM = "fig3_seasonal_cycle_300dpi"
SEASONAL_JSON = C.ROOT / "docs" / "v3" / "catalog_v350" / "seasonal_cycle.json"
LOW_SUPPORT_YEARS = 3          # поле входит в месяц при наблюдении не меньше чем в 3 годах
MIN_FIELDS_SO2 = 6             # типы SO₂ из шести и более полей (текст статьи)
NORILSK = "SO2-F001"
SEAM_YEAR = 2025               # первый полный сезон после смены процессора SO₂ 16.11.2024

MONTHS_RU = ["янв", "фев", "мар", "апр", "май", "июн", "июл", "авг", "сен", "окт", "ноя", "дек"]

# тип: подпись, цвет, знак, стиль линии (порядок цветов проверен валидатором палитры); в легенду и на
# панели попадают только типы, представленные полями внутри равнины
TYPES = {
    "energy": ("энергетика", "#257de0", "o", "-"),
    "city": ("город", "#f47230", "s", "-"),
    "mixed": ("смешанный", "#00b894", "D", "-"),
    "flare": ("факельный узел", "#f2a600", "^", "-"),
    "metallurgy": ("металлургия", "#ee7fac", "v", "-"),
    "gas_field": ("промысел", "#008a17", "P", "-"),
    "coal": ("угледобыча", "#6a4ce2", "X", "-"),
    "refining": ("переработка и нефтехимия", None, None, "-"),
    "unattributed": ("неатрибутированный", "#8c8c8c", "o", (0, (3, 1.6))),
}
C_SEAM = "#c0392b"             # сезон после перехода на COBRA
C_YEARS = "#b5b5b5"
# светлая подложка подписей панели в: серые линии отдельных лет под подписями не видны
LABEL_BOX = {"boxstyle": "round,pad=0.12", "facecolor": "white", "edgecolor": "none", "alpha": 0.92}


def type_cycle(gas: str, inside_only: bool) -> tuple[pd.DataFrame, dict[str, int]]:
    """Медиана по полям типа от медианы z поля в месяце; число полей типа. `inside_only`: только поля
    равнины по правилу статьи (так построен рисунок), иначе все поля области расчёта (для сверки расчёта)."""
    fields = C.load_fields_csv(gas)[["id", "source_type"]]
    if inside_only:
        fields = fields[fields["id"].isin(C.plain_ids(gas))]
    fields = fields[["id", "source_type"]]
    s = pd.read_csv(C.DATA / "series" / f"monthly_{gas}_2019-2025.csv")
    s = s[(s["level"] == "field") & (s["observed"] == True) & s["z"].notna()]  # noqa: E712
    g = s.groupby(["id", "month"])["z"].agg(["median", "count"]).reset_index()
    g = g[g["count"] >= LOW_SUPPORT_YEARS].merge(fields, on="id")
    # как в seasonal_cycle.py: медиана поля округляется до 3 знаков, затем медиана по типу и снова 3 знака
    g["median"] = g["median"].map(lambda v: round(float(v), 3))
    t = g.groupby(["source_type", "month"])["median"].agg(["median", "count"]).reset_index()
    t.columns = ["type", "month", "z_med", "n_fields"]
    t["z_med"] = t["z_med"].map(lambda v: round(float(v), 3))
    n_type = fields["source_type"].value_counts().to_dict()
    return t, n_type


def norilsk_exc(checks: C.Checks) -> tuple[pd.DataFrame, dict]:
    """Превышение поля Норильска по годам и месяцам; деление 2019-2024 / 2025 по процессору."""
    s = pd.read_csv(C.DATA / "series" / "monthly_SO2_2019-2025.csv", dtype={"l2_processor": str})
    n = s[(s["id"] == NORILSK) & (s["observed"] == True)].copy()  # noqa: E712
    after = n[n["year"] >= SEAM_YEAR]
    before = n[n["year"] < SEAM_YEAR]
    checks.eq("SO2: процессор 02.07 у всех наблюдённых месяцев Норильска 2025 г.",
              bool(after["l2_processor"].astype(str).str.startswith("02.07").all()), True)
    checks.eq("SO2: процессор 02.07 не встречается у Норильска до 2025 г.",
              bool(~before["l2_processor"].astype(str).str.startswith("02.07").any()), True)
    checks.eq("SO2: наблюдённые месяцы Норильска только июнь-август",
              sorted(n["month"].unique().tolist()), [6, 7, 8])
    med = before.groupby("month")["exc"].median().round(1).to_dict()
    v25 = after.set_index("month")["exc"].round(1).to_dict()
    return n, {"median_2019_2024": med, "season_2025": v25,
               "years_per_month_2019_2024": before.groupby("month")["year"].count().to_dict()}


def compare_with_json(gas: str, t: pd.DataFrame, checks: C.Checks, path: Path, what: str) -> None:
    """Сверка медиан по типам с ключом `type_cycle` отчёта (до трёх знаков)."""
    d = json.loads(path.read_text(encoding="utf-8"))
    ref = {}
    for tc in d["gases"][gas]["type_cycle"]:
        for m in tc["months"]:
            if m["z_med"] is not None:
                ref[(tc["type"], m["month"])] = (round(m["z_med"], 3), m["n_fields"])
    ours = {(r.type, int(r.month)): (round(float(r.z_med), 3), int(r.n_fields)) for r in t.itertuples()}
    diff = [k for k in set(ref) | set(ours) if ref.get(k) != ours.get(k)]
    checks.eq(f"{gas}, {what}: ячеек «тип, месяц», расходящихся с {path.name}", len(diff), 0)
    for k in sorted(diff)[:10]:
        print(f"    расхождение {k}: пакет {ours.get(k)}, {path.name} {ref.get(k)}")


def draw_types(ax: plt.Axes, t: pd.DataFrame, types: list[str]) -> None:
    for ty in types:
        label, color, marker, ls = TYPES[ty]
        sub = t[t["type"] == ty].sort_values("month")
        x, y, n = sub["month"].to_numpy(), sub["z_med"].to_numpy(), sub["n_fields"].to_numpy()
        # линия разрывается на месяцах без данных
        full = pd.Series(np.nan, index=range(1, 13))
        full.loc[x] = y
        ax.plot(full.index, full.values, color=color, lw=1.1, ls=ls, zorder=3)
        ms = 3.4 if ty != "unattributed" else 2.6
        solid = n >= LOW_SUPPORT_YEARS
        ax.plot(x[solid], y[solid], ls="none", marker=marker, ms=ms, mfc=color, mec=color, mew=0.6, zorder=4)
        ax.plot(x[~solid], y[~solid], ls="none", marker=marker, ms=ms, mfc="white", mec=color, mew=0.8,
                zorder=4)


def month_axis(ax: plt.Axes) -> None:
    ax.set_xlim(0.5, 12.5)
    ax.set_xticks(range(1, 13))
    ax.set_xticklabels(MONTHS_RU, fontsize=6.6)
    ax.grid(axis="y", color=C.C_GRID, lw=0.5, zorder=0)
    ax.yaxis.set_major_formatter(C.comma_formatter())


def main() -> int:
    C.setup_style()
    print("Рис. 3: сезонный ход")
    checks = C.Checks("fig3")
    plain = C.plain_control()
    # расчёт по всем полям области расчёта сверяется с прежним отчётом, рисунок строится по полям равнины
    for gas in C.GASES:
        t_all, _ = type_cycle(gas, inside_only=False)
        compare_with_json(gas, t_all, checks, SEASONAL_JSON, "все поля области расчёта")
    t_no2, n_no2 = type_cycle("NO2", inside_only=True)
    t_so2, n_so2 = type_cycle("SO2", inside_only=True)
    compare_with_json("NO2", t_no2, checks, C.PLAIN_JSON, "поля равнины")
    compare_with_json("SO2", t_so2, checks, C.PLAIN_JSON, "поля равнины")

    types_no2 = [ty for ty in TYPES if n_no2.get(ty, 0) > 0]
    types_so2 = [ty for ty in TYPES if n_so2.get(ty, 0) >= MIN_FIELDS_SO2]
    types_legend = [ty for ty in TYPES if n_no2.get(ty, 0) + n_so2.get(ty, 0) > 0]
    checks.eq("NO2: число типов, представленных внутри равнины", len(types_no2), 6)
    checks.eq("SO2: типы из шести и более полей равнины", types_so2, ["energy", "mixed", "unattributed"])
    checks.eq("типов каталога без строки легенды", sorted((set(n_no2) | set(n_so2)) - set(TYPES)), [])
    checks.eq("типов без цвета на панелях а и б", [ty for ty in types_no2 + types_so2 if TYPES[ty][1] is None], [])
    checks.eq("NO2: число полей по типам (plain_only_v350.json)", {ty: n_no2[ty] for ty in sorted(n_no2)},
              dict(sorted(plain["gases"]["NO2"]["type"].items())))
    checks.eq("SO2: число полей по типам (plain_only_v350.json)", {ty: n_so2[ty] for ty in sorted(n_so2)},
              dict(sorted(plain["gases"]["SO2"]["type"].items())))
    checks.eq("NO2: сумма чисел полей в легенде", sum(n_no2.get(ty, 0) for ty in types_legend),
              plain["gases"]["NO2"]["fields"])
    checks.eq("SO2: сумма чисел полей в легенде", sum(n_so2.get(ty, 0) for ty in types_legend),
              plain["gases"]["SO2"]["fields"])
    checks.eq("типизированных полей равнины в легенде (NO2, SO2)",
              (sum(n_no2.get(ty, 0) for ty in types_legend if ty != "unattributed"),
               sum(n_so2.get(ty, 0) for ty in types_legend if ty != "unattributed")), (88, 28))

    # числа текста редакции «только по равнине»: энергетика 3,3 в феврале против 1,1-1,3 летом, города 2,6
    # против 0,5-0,6, факельные узлы 2,8 в марте против 0,6-0,8, металлургия (одно поле) 2,6 в апреле
    def zm(t: pd.DataFrame, ty: str, m: int) -> float:
        return round(float(t[(t["type"] == ty) & (t["month"] == m)]["z_med"].iloc[0]), 1)

    def summer(t: pd.DataFrame, ty: str) -> tuple[float, float]:
        v = [zm(t, ty, m) for m in (6, 7, 8)]
        return (min(v), max(v))
    checks.eq("NO2: энергетика, февраль", zm(t_no2, "energy", 2), 3.3)
    checks.eq("NO2: энергетика, июнь-август (мин, макс)", summer(t_no2, "energy"), (1.1, 1.3))
    checks.eq("NO2: город, февраль", zm(t_no2, "city", 2), 2.6)
    checks.eq("NO2: город, июнь-август (мин, макс)", summer(t_no2, "city"), (0.5, 0.6))
    checks.eq("NO2: факельный узел, март", zm(t_no2, "flare", 3), 2.8)
    checks.eq("NO2: факельный узел, июнь-август (мин, макс)", summer(t_no2, "flare"), (0.6, 0.8))
    checks.eq("NO2: металлургия (одно поле), январь, март, апрель",
              [zm(t_no2, "metallurgy", m) for m in (1, 3, 4)], [2.5, 2.5, 2.6])
    peak = {ty: int(t_no2[t_no2["type"] == ty].sort_values("z_med").iloc[-1]["month"]) for ty in types_no2}
    checks.eq("NO2: типы с максимумом вне февраля-марта (тип: месяц)",
              {ty: m for ty, m in peak.items() if m not in (2, 3)}, {"metallurgy": 4})
    so2_rng = t_so2[t_so2["type"].isin(types_so2) & t_so2["month"].between(3, 10)]["z_med"].round(1)
    checks.eq("SO2: медианы z по типам от 6 полей, март-октябрь (мин, макс)",
              (float(so2_rng.min()), float(so2_rng.max())), (0.4, 0.8))
    checks.eq("SO2: месяцев ноябрь-февраль с данными", int(t_so2[t_so2["month"].isin([11, 12, 1, 2])].shape[0]), 0)

    nor, nor_stats = norilsk_exc(checks)
    checks.eq("SO2: Норильск, медиана 2019-2024 гг., июнь-август",
              [nor_stats["median_2019_2024"][m] for m in (6, 7, 8)], [195.7, 222.1, 244.6])
    checks.eq("SO2: Норильск, 2025 г., июнь-август", [nor_stats["season_2025"][m] for m in (6, 7, 8)],
              [81.7, 132.1, 183.2])

    # ---------------------------------------------------------------- рисунок
    fig = plt.figure(figsize=(170 * C.MM, 118 * C.MM), dpi=300)
    gs = fig.add_gridspec(2, 2, left=0.065, right=0.995, top=0.975, bottom=0.075, hspace=0.36, wspace=0.2,
                          height_ratios=[1.0, 0.92])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_l = fig.add_subplot(gs[1, 1])
    ax_l.axis("off")

    draw_types(ax_a, t_no2, types_no2)
    month_axis(ax_a)
    ax_a.set_ylabel("медиана z по полям типа")
    ax_a.set_ylim(0, None)
    ax_a.text(0.0, 1.03, f"а) {C.GAS_RU['NO2']}, поля равнины: превышение z", transform=ax_a.transAxes,
              fontsize=8, fontweight="bold", ha="left", va="bottom")

    for m0, m1 in ((0.5, 2.5), (10.5, 12.5)):
        ax_b.axvspan(m0, m1, color="#ececec", lw=0, zorder=0.5)
    draw_types(ax_b, t_so2, types_so2)
    month_axis(ax_b)
    ax_b.set_ylim(0, 1.2)
    ax_b.set_ylabel("медиана z по полям типа")
    ax_b.text(0.0, 1.03, f"б) {C.GAS_RU['SO2']}, поля равнины: превышение z", transform=ax_b.transAxes,
              fontsize=8, fontweight="bold", ha="left", va="bottom")
    ax_b.text(0.5, 0.03, "z за 2019-2025 гг., сезон 2025 г. (COBRA) входит в медианы",
              transform=ax_b.transAxes, fontsize=6.2, color=C.C_TEXT2, ha="center", va="bottom")

    # в) Норильск
    xs = [6, 7, 8]
    for year, sub in nor[nor["year"] < SEAM_YEAR].groupby("year"):
        sub = sub.set_index("month").reindex(xs)
        ax_c.plot(xs, sub["exc"], color=C_YEARS, lw=0.6, marker="o", ms=2.0, zorder=2)
    med = [nor_stats["median_2019_2024"][m] for m in xs]
    v25 = [nor_stats["season_2025"][m] for m in xs]
    ax_c.plot(xs, med, color=C.C_TEXT, lw=1.5, marker="o", ms=4.0, zorder=4)
    ax_c.plot(xs, v25, color=C_SEAM, lw=1.5, marker="s", ms=4.0, ls=(0, (4, 1.5)), zorder=5)
    # места подписей подобраны по значениям отдельных лет, чтобы не закрывать их точки и линии: июль
    # медианы выше точки 2024 г. (246,0), август справа от точек (там нет линий отдельных лет)
    pos_med = {6: ((0, 5), "center", "bottom"), 7: ((0, 12), "center", "bottom"), 8: ((7, 0), "left", "center")}
    pos_25 = {6: ((0, -6), "center", "top"), 7: ((0, -6), "center", "top"), 8: ((7, 0), "left", "center")}
    for x, a, b in zip(xs, med, v25):
        (off, ha, va) = pos_med[x]
        ax_c.annotate(C.fnum(a), (x, a), xytext=off, textcoords="offset points", ha=ha, va=va,
                      fontsize=6.4, color=C.C_TEXT, zorder=6, bbox=LABEL_BOX)
        (off, ha, va) = pos_25[x]
        ax_c.annotate(C.fnum(b), (x, b), xytext=off, textcoords="offset points", ha=ha, va=va,
                      fontsize=6.4, color=C_SEAM, zorder=6, bbox=LABEL_BOX)
    ax_c.set_xlim(5.6, 8.4)
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels([MONTHS_RU[m - 1] for m in xs], fontsize=6.6)
    ax_c.set_ylim(0, None)
    ax_c.grid(axis="y", color=C.C_GRID, lw=0.5, zorder=0)
    ax_c.yaxis.set_major_formatter(C.comma_formatter())
    ax_c.set_ylabel("превышение x − M, мкмоль/м²")
    ax_c.text(0.0, 1.03, f"в) {C.GAS_RU['SO2']}, Норильск (внешний эталон)", transform=ax_c.transAxes,
              fontsize=8, fontweight="bold", ha="left", va="bottom")

    # легенда: типы с числом полей (NO₂; SO₂), затем знаки панели в
    h_types = []
    for ty in types_legend:
        label, color, marker, ls = TYPES[ty]
        a, b = n_no2.get(ty, 0), n_so2.get(ty, 0)
        shown_b = ty in types_so2
        lab = f"{label} ({a}; {b})" if shown_b else f"{label} ({a}; {b}, на б не показан)"
        if color is None:
            h_types.append(Line2D([], [], ls="none", label=lab))
            continue
        h_types.append(Line2D([], [], color=color, ls=ls, lw=1.1, marker=marker,
                              ms=3.4 if ty != "unattributed" else 2.6, mfc=color, mec=color, label=lab))
    h_types.append(Line2D([], [], color="#666666", lw=0, marker="o", ms=3.4, mfc="white", mec="#666666",
                          label="месяц представлен менее чем 3 полями"))
    h_types.append(Patch(facecolor="#ececec", edgecolor="none", label="SO₂ не наблюдается (ноябрь-февраль)"))
    leg1 = ax_l.legend(handles=h_types, loc="upper left", bbox_to_anchor=(0.0, 1.08), fontsize=6.5,
                       frameon=False, handlelength=2.4, labelspacing=0.32, borderaxespad=0.0,
                       title="типы источников на а и б (число полей равнины NO₂; SO₂)", title_fontsize=6.6,
                       alignment="left")
    ax_l.add_artist(leg1)
    h_c = [
        Line2D([], [], color=C_YEARS, lw=0.6, marker="o", ms=2.0, label="отдельные годы 2019-2024"),
        Line2D([], [], color=C.C_TEXT, lw=1.5, marker="o", ms=4.0, label="медиана 2019-2024 гг."),
        Line2D([], [], color=C_SEAM, lw=1.5, marker="s", ms=4.0, ls=(0, (4, 1.5)),
               label="2025 г., после перехода на алгоритм COBRA"),
    ]
    ax_l.legend(handles=h_c, loc="lower left", bbox_to_anchor=(0.0, -0.05), fontsize=6.5, frameon=False,
                handlelength=2.4, labelspacing=0.32, borderaxespad=0.0,
                title="панель в (Норильск вне равнины, к валидации)", title_fontsize=6.6, alignment="left")

    outs = C.save(fig, STEM)
    plt.close(fig)
    inputs = [C.DATA / "series" / f"monthly_{g}_2019-2025.csv" for g in C.GASES]
    inputs += [C.DATA / "catalog" / f"catalog_{g}_2019-2025.csv" for g in C.GASES]
    inputs += [SEASONAL_JSON, C.PLAIN_JSON, C.MEMBERSHIP_JSON]
    C.write_provenance(
        "fig3_seasonal_cycle", caption_no=3, script=Path(__file__),
        command="python src/py/v3/fig_v3_3_seasonal.py", inputs=inputs, outputs=outs, checks=checks,
        extra={"scope": "панели а и б: поля равнины по правилу статьи (plain_membership_v350.json); панель в: Норильск, "
                        "внешний эталон (решение автора 2026-12-04)",
               "rule": f"медиана по полям типа от медианы z поля в месяце; поле при наблюдении не меньше "
                       f"чем в {LOW_SUPPORT_YEARS} годах; SO₂: типы от {MIN_FIELDS_SO2} полей",
               "types_no2": {ty: n_no2.get(ty, 0) for ty in types_no2},
               "types_so2": {ty: n_so2.get(ty, 0) for ty in types_so2},
               "norilsk": {k: {str(m): v for m, v in d.items()} for k, d in nor_stats.items()},
               "seasonal_json_role": "только сверка (не вход рисунка)",
               "plain_json_role": "только сверка (не вход рисунка)"})
    print(f"  сверок с расхождением: {checks.n_fail}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
