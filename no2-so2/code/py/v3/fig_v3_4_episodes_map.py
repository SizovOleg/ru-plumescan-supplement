"""Рис. 4 третьей статьи (в статье рис. 3): эпизоды крупных выбросов NO₂ и SO₂ по ярусам у полей
внутри Западно-Сибирской равнины за 2019-2025 гг.; события у полей буфера показаны приглушённо как
окружение (подпись FIG_CAPTIONS[4] в `article/v3_paper/review/build_v3_docx.py`; первое упоминание в
абзаце «Эпизоды крупных выбросов» редакции «только по равнине» 2026-12-04).

Две карты на той же подложке, что рис. 2 (локальные слои, без сети): а) NO₂, один ярус (Z=17);
б) SO₂, ярус «надёжные» (Z=20) и только «кандидаты» (Z=12), Норильск отдельным знаком. Знак стоит в
среднем центроиде групп пикселей записей события (записи одного пролёта в пределах 25 км, столбец
`event_id`). Событие относится к ярусу «надёжные», если надёжна хотя бы одна его запись
(`acceptance_tier`); в выборке без помех, если в ней все записи (`in_quota`; внутри события флаг
однороден, это проверяется); к равнине, если хотя бы одна запись относится к полю равнины (правило
статьи: не менее трети площади поля внутри равнины с акваторией Обской губы, таблица
`plain_membership_v350.json`; так же считает текст и отчёт `plain_only_v350.json`). Цветом показаны
только события у полей равнины: полый знак у события вне выборки без помех, в том числе с
неопределённой квотой (у записей SO₂ с неизвестным индексом аэрозоля). События, все записи которых
относятся к полям буфера (решение автора 2026-12-04: результаты только по равнине, пороги
калиброваны по всей области расчёта), показаны мелким серым знаком без деления по ярусам. Поля
равнины показаны светлой заливкой, поля буфера и внешнего эталона контуром. Записи Норильска (ярус
`external_reference`, в рукописи «внешний эталон») в счёт событий и ярусов не входят и показаны серыми
звёздами по записям: тёмная «надёжные», светлая только «кандидаты»; флаг выборки без помех у них
знаком не показан (у 3 из 4 записей он истинный). На самом рисунке слово «квота» не используется: в
рукописи это «выборка без помех» (проверяется перед записью).

Вход: `supplement/no2-so2/data/episodes/episodes_{gas}_2019-2025.csv` (совпадает побайтно с
`docs/v3/episodes_v350/`), поля `catalog/sources_{gas}_2019-2025.geojson`, слои подложки. Сверка с
числами текста, отчётом по равнине `docs/v3/catalog_v350/plain_only_v350.json` и контрольными числами
всей области расчёта (`article/v3_sources/numbers_v350.md`).

Использование (из корня репозитория):
    python src/py/v3/fig_v3_4_episodes_map.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig_v3_common as C  # noqa: E402

import geopandas as gpd  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from pyproj import Transformer  # noqa: E402

STEM = "fig4_episodes_map_300dpi"
EPISODES = C.DATA / "episodes"

# цвета ярусов (проверены валидатором палитры вместе с фоном полей)
C_NO2 = "#e08214"
C_RELIABLE = "#b2182b"
C_CANDIDATE = "#2166ac"
C_NORILSK = "#5f5f5f"
C_NORILSK_CAND = "#b3b3b3"
C_FIELD = "#d9d5cb"
C_FIELD_EDGE = "#a39e93"
C_BUFFER_EVENT = "#bdbdbd"      # события у полей буфера (окружение)
C_BUFFER_EVENT_EDGE = "#8c8c8c"
MS_EVENT = 3.6
MS_RELIABLE = 4.4
MS_BUFFER_EVENT = 2.3
MS_STAR = 6.0


def load_events(gas: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Записи у источников, события у источников и записи Норильска."""
    e = pd.read_csv(EPISODES / f"episodes_{gas}_2019-2025.csv")
    src = e[e["tier"] == "source"].copy()
    # запись относится к равнине по полю-источнику (правило статьи), а не по столбцу `position` каталога
    src["plain"] = src["source_id"].isin(C.plain_ids(gas))
    ext = e[e["tier"] == "external_reference"].copy()
    # квота не определена (NaN: индекс аэрозоля неизвестен) считается «вне выборки без помех», как в тексте
    src["quota_undefined"] = src["in_quota"].isna()
    src["in_quota"] = src["in_quota"].map({True: True, False: False, "True": True, "False": False}).fillna(False)
    src["in_quota"] = src["in_quota"].astype(bool)
    g = src.groupby("event_id")
    ev = g.agg(lon=("group_lon_deg", "mean"), lat=("group_lat_deg", "mean"),
               reliable=("acceptance_tier", lambda s: bool((s == "reliable").any())),
               quota=("in_quota", "all"), quota_mixed=("in_quota", lambda s: s.nunique() > 1),
               quota_undefined=("quota_undefined", "any"),
               inside=("plain", "any"),
               n_rows=("episode_id", "size"), date=("date", "first")).reset_index()
    return src, ev, ext


def events_word(n: int) -> str:
    """Число и слово «событие» в нужном падеже."""
    if n % 10 == 1 and n % 100 != 11:
        return f"{n} событие"
    if n % 10 in (2, 3, 4) and n % 100 not in (12, 13, 14):
        return f"{n} события"
    return f"{n} событий"


def to_map_xy(lon: pd.Series, lat: pd.Series) -> tuple[list[float], list[float]]:
    tr = Transformer.from_crs("EPSG:4326", C.CRS_MAP, always_xy=True)
    x, y = tr.transform(lon.to_numpy(), lat.to_numpy())
    return list(x), list(y)


def draw_fields(ax: plt.Axes, gas: str) -> dict[str, int]:
    """Поля каталога как фон: поля равнины светлой заливкой, буфер и внешний эталон контуром."""
    g = gpd.read_file(C.DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")
    g = g[g["level"] == "field"].to_crs(C.CRS_MAP)
    plain = g["id"].isin(C.plain_ids(gas))
    g_in, g_out = g[plain], g[~plain]
    g_out.plot(ax=ax, facecolor="none", edgecolor=C_FIELD_EDGE, linewidth=0.25, zorder=3.8)
    g_in.plot(ax=ax, facecolor=C_FIELD, edgecolor=C_FIELD_EDGE, linewidth=0.25, zorder=4)
    return {"inside": len(g_in), "around": len(g_out)}


def draw_buffer_events(ax: plt.Axes, ev: pd.DataFrame) -> None:
    """События у полей буфера: мелкий серый знак без деления по ярусам и выборке."""
    if ev.empty:
        return
    x, y = to_map_xy(ev["lon"], ev["lat"])
    ax.plot(x, y, ls="none", marker="o", ms=MS_BUFFER_EVENT, mfc=C_BUFFER_EVENT, mec=C_BUFFER_EVENT_EDGE,
            mew=0.4, zorder=6)


def draw_events(ax: plt.Axes, ev: pd.DataFrame, color: str, ms: float, z: float) -> None:
    """События: вне выборки без помех полым знаком (снизу), в выборке залитым (сверху)."""
    for quota, zz in ((False, z), (True, z + 0.5)):
        sub = ev[ev["quota"] == quota]
        if sub.empty:
            continue
        x, y = to_map_xy(sub["lon"], sub["lat"])
        ax.plot(x, y, ls="none", marker="o", ms=ms, mfc=color if quota else "white", mec=color,
                mew=0.8 if not quota else 0.5, zorder=zz,
                path_effects=[pe.withStroke(linewidth=1.4, foreground="white")] if quota else None)


def draw_norilsk(ax: plt.Axes, ext: pd.DataFrame) -> None:
    for reliable in (False, True):
        sub = ext[(ext["acceptance_tier"] == "reliable") == reliable]
        if sub.empty:
            continue
        x, y = to_map_xy(sub["group_lon_deg"], sub["group_lat_deg"])
        color = C_NORILSK if reliable else C_NORILSK_CAND
        ax.plot(x, y, ls="none", marker="*", ms=MS_STAR, mfc=color, mec=color, mew=0.6, zorder=9,
                path_effects=[pe.withStroke(linewidth=1.2, foreground="white")])
    x, y = to_map_xy(ext["group_lon_deg"], ext["group_lat_deg"])
    ax.annotate("Норильск", (max(x), max(y)), xytext=(6, 2), textcoords="offset points", fontsize=6.2,
                fontstyle="italic", ha="left", va="bottom", color=C.C_TEXT_MUTED, zorder=12,
                path_effects=[pe.withStroke(linewidth=2.0, foreground="white")])


def panel_title(ax: plt.Axes, text: str) -> None:
    ax.text(0.025, 0.975, text, transform=ax.transAxes, ha="left", va="top", fontsize=8.2,
            fontweight="bold", color=C.C_TEXT, zorder=13,
            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])


def main() -> int:
    C.setup_style()
    print("Рис. 4: карта эпизодов")
    checks = C.Checks("fig4")
    data = {gas: load_events(gas) for gas in C.GASES}

    # ------------------------------------------------------------ сверки
    src, ev, ext = data["NO2"]
    ctl = C.CONTROL["NO2"]
    checks.eq("NO2: записей у источников", len(src), 133)
    checks.eq("NO2: событий", len(ev), ctl["events"])
    checks.eq("NO2: событий в выборке без помех", int(ev["quota"].sum()), ctl["events_quota"])
    checks.eq("NO2: событий с неоднородной квотой", int(ev["quota_mixed"].sum()), 0)
    checks.eq("NO2: событий у полей равнины", int(ev["inside"].sum()), ctl["events_inside"])
    checks.eq("NO2: все события в одном ярусе", bool(ev["reliable"].all()), True)
    checks.eq("NO2: записей Норильска", len(ext), 0)
    checks.eq("NO2: медиана z_rule по записям", round(float(src["z_rule"].median()), 1), 21.4)

    src, ev, ext = data["SO2"]
    ctl = C.CONTROL["SO2"]
    rel, cand = ev[ev["reliable"]], ev[~ev["reliable"]]
    checks.eq("SO2: записей у источников", len(src), 56)
    checks.eq("SO2: записей яруса «надёжные» (acceptance_tier)", int((src["acceptance_tier"] == "reliable").sum()), 12)
    checks.eq("SO2: записей только «кандидаты» (acceptance_tier)", int((src["acceptance_tier"] == "candidate").sum()), 44)
    checks.eq("SO2: событий «надёжные»", len(rel), ctl["events_reliable"])
    checks.eq("SO2: событий «надёжные» без помех", int(rel["quota"].sum()), ctl["events_reliable_quota"])
    checks.eq("SO2: событий яруса «кандидаты» с надёжными", len(ev), ctl["events_candidate"])
    checks.eq("SO2: событий яруса «кандидаты» с надёжными без помех", int(ev["quota"].sum()),
              ctl["events_candidate_quota"])
    checks.eq("SO2: событий с неоднородной квотой", int(ev["quota_mixed"].sum()), 0)
    checks.eq("SO2: записей с неопределённой квотой (вне выборки)", int(src["quota_undefined"].sum()), 4)
    checks.eq("SO2: событий с неопределённой квотой (вне выборки)", int(ev["quota_undefined"].sum()), 2)
    checks.eq("SO2: событий у полей равнины", int(ev["inside"].sum()), ctl["events_inside"])
    checks.eq("SO2: из них «надёжные»", int(rel["inside"].sum()), ctl["events_inside_reliable"])
    checks.eq("SO2: записей Норильска", len(ext), ctl["norilsk_records"])
    checks.eq("SO2: из них надёжных", int((ext["acceptance_tier"] == "reliable").sum()), ctl["norilsk_reliable"])
    checks.eq("SO2: записей Норильска с флагом выборки без помех (на рисунке не показан)",
              int((ext["in_quota"] == True).sum()), 3)  # noqa: E712
    checks.eq("SO2: медиана z_rule, записи «надёжные»",
              round(float(src[src["acceptance_tier"] == "reliable"]["z_rule"].median()), 1), 23.7)
    checks.eq("SO2: медиана z_rule, записи только «кандидаты»",
              round(float(src[src["acceptance_tier"] == "candidate"]["z_rule"].median()), 1), 13.7)
    checks.eq("SO2: правило отбора записей «надёжные» не ниже Z=20",
              bool((src[src["acceptance_tier"] == "reliable"]["z_rule"] >= 20).all()), True)
    checks.eq("NO2: правило отбора записей не ниже Z=17", bool((data["NO2"][0]["z_rule"] >= 17).all()), True)

    # события у полей равнины против отчёта по равнине (их и показывает рисунок цветом)
    plain = C.plain_control()["episodes"]
    ev_n, ev_s = data["NO2"][1], data["SO2"][1]
    in_n, in_s = ev_n[ev_n["inside"]], ev_s[ev_s["inside"]]
    pn, ps = plain["NO2"]["inside"], plain["SO2"]["inside"]
    checks.eq("NO2: событий у полей равнины (plain_only_v350.json)", len(in_n), pn["events"])
    checks.eq("NO2: из них в выборке без помех", int(in_n["quota"].sum()), pn["quota"]["in"])
    checks.eq("NO2: записей у полей равнины",
              int(data["NO2"][0]["plain"].sum()), plain["NO2"]["records_inside"]["records"])
    checks.eq("SO2: событий у полей равнины (plain_only_v350.json)", len(in_s), ps["events"])
    checks.eq("SO2: из них «надёжные»", int(in_s["reliable"].sum()), ps["by_tier"]["reliable"])
    checks.eq("SO2: из них только «кандидаты»", int((~in_s["reliable"]).sum()), ps["by_tier"]["candidate"])
    checks.eq("SO2: «надёжные» у полей равнины без помех", int(in_s[in_s["reliable"]]["quota"].sum()),
              ps["in_quota_by_tier"]["reliable"])
    checks.eq("SO2: только «кандидаты» у полей равнины без помех", int(in_s[~in_s["reliable"]]["quota"].sum()),
              ps["in_quota_by_tier"]["candidate"])
    checks.eq("SO2: событий у полей равнины с неопределённой квотой", int(in_s["quota_undefined"].sum()),
              ps["quota"]["undetermined"])
    checks.eq("SO2: записей у полей равнины",
              int(data["SO2"][0]["plain"].sum()), plain["SO2"]["records_inside"]["records"])
    checks.eq("событий только у полей буфера (NO2, SO2)", (len(ev_n) - len(in_n), len(ev_s) - len(in_s)),
              (73, 28))

    # ------------------------------------------------------------ рисунок
    plain_ll, area_ll = C.study_area()
    frame = C.map_frame(area_ll)
    layers = C.read_layers(frame)
    bay_ll = C.bay_water()
    map_w_mm = 83.0
    map_h_mm = map_w_mm * (frame[3] - frame[2]) / (frame[1] - frame[0])
    left_mm, gap_mm, bottom_mm, top_mm = 5.0, 2.0, 33.5, 1.0
    fig_w = left_mm + 2 * map_w_mm + gap_mm
    fig_h = bottom_mm + map_h_mm + top_mm
    fig = plt.figure(figsize=(fig_w * C.MM, fig_h * C.MM), dpi=300)

    n_fields = {}
    for i, gas in enumerate(C.GASES):
        x0 = left_mm + i * (map_w_mm + gap_mm)
        ax = fig.add_axes([x0 / fig_w, bottom_mm / fig_h, map_w_mm / fig_w, map_h_mm / fig_h])
        C.draw_basemap(ax, frame, plain_ll, area_ll, layers, left_labels=(i == 0), bay_ll=bay_ll)
        n_fields[gas] = draw_fields(ax, gas)
        src, ev, ext = data[gas]
        ev_in = ev[ev["inside"]]
        draw_buffer_events(ax, ev[~ev["inside"]])
        if gas == "NO2":
            draw_events(ax, ev_in, C_NO2, MS_EVENT, 7)
            panel_title(ax, f"а) {C.GAS_RU[gas]}: {events_word(len(ev_in))} у полей равнины")
        else:
            draw_events(ax, ev_in[~ev_in["reliable"]], C_CANDIDATE, MS_EVENT, 7)
            draw_events(ax, ev_in[ev_in["reliable"]], C_RELIABLE, MS_RELIABLE, 8)
            draw_norilsk(ax, ext)
            panel_title(ax, f"б) {C.GAS_RU[gas]}: {events_word(len(ev_in))} у полей равнины")
            C.draw_scalebar(ax, frame, 500)
    for gas in C.GASES:
        ctl = C.CONTROL[gas]
        checks.eq(f"{gas}: полей равнины на фоне", n_fields[gas]["inside"], ctl["plain"])
        checks.eq(f"{gas}: полей буфера и внешнего эталона на фоне", n_fields[gas]["around"],
                  ctl["fields"] - ctl["plain"])

    # легенда считается по событиям у полей равнины
    ev_all_n, ev_all_s = data["NO2"][1], data["SO2"][1]
    ev_n, ev_s = ev_all_n[ev_all_n["inside"]], ev_all_s[ev_all_s["inside"]]
    n_buf = (len(ev_all_n) - len(ev_n), len(ev_all_s) - len(ev_s))
    rel, cand = ev_s[ev_s["reliable"]], ev_s[~ev_s["reliable"]]
    ext = data["SO2"][2]
    n_ext_rel = int((ext["acceptance_tier"] == "reliable").sum())
    h = [
        Line2D([], [], marker="o", ls="none", ms=MS_EVENT + 0.6, mfc=C_NO2, mec=C_NO2, mew=0.5,
               label=f"NO₂, Z=17: {events_word(len(ev_n))}, {int(ev_n['quota'].sum())} без помех"),
        Line2D([], [], marker="o", ls="none", ms=MS_RELIABLE + 0.6, mfc=C_RELIABLE, mec=C_RELIABLE, mew=0.5,
               label=f"SO₂, ярус «надёжные», Z=20: {events_word(len(rel))}, {int(rel['quota'].sum())} без помех"),
        Line2D([], [], marker="o", ls="none", ms=MS_EVENT + 0.6, mfc=C_CANDIDATE, mec=C_CANDIDATE, mew=0.5,
               label=f"SO₂, только «кандидаты», Z=12: {events_word(len(cand))}, {int(cand['quota'].sum())} без помех"),
        Line2D([], [], marker="o", ls="none", ms=MS_EVENT + 0.6, mfc="white", mec="#555555", mew=0.8,
               label="полый знак: вне выборки без помех\n(в том числе "
                     f"{events_word(int(ev_s['quota_undefined'].sum()))} SO₂ без данных об индексе аэрозоля)"),
        Line2D([], [], marker="o", ls="none", ms=MS_BUFFER_EVENT + 0.8, mfc=C_BUFFER_EVENT,
               mec=C_BUFFER_EVENT_EDGE, mew=0.4,
               label=f"события только у полей буфера: {n_buf[0]} NO₂ и {n_buf[1]} SO₂"),
        (Line2D([], [], marker="*", ls="none", ms=MS_STAR + 1, mfc=C_NORILSK, mec=C_NORILSK, mew=0.6),
         Line2D([], [], marker="*", ls="none", ms=MS_STAR + 1, mfc=C_NORILSK_CAND, mec=C_NORILSK_CAND, mew=0.6)),
        Patch(facecolor=C_FIELD, edgecolor=C_FIELD_EDGE, linewidth=0.4,
              label=f"поля равнины: {n_fields['NO2']['inside']} NO₂ и {n_fields['SO2']['inside']} SO₂"),
        Patch(facecolor="none", edgecolor=C_FIELD_EDGE, linewidth=0.4,
              label=f"поля буфера и внешнего эталона: {n_fields['NO2']['around']} NO₂ и "
                    f"{n_fields['SO2']['around']} SO₂"),
        Line2D([], [], color=C.C_PLAIN, lw=0.9, label="граница Западно-Сибирской равнины"),
        Line2D([], [], color=C.C_PLAIN, lw=0.9, ls=C.BAY_LS, label="акватория Обской губы (отнесена к равнине)"),
        Line2D([], [], color=C.C_AREA_EDGE, lw=0.7, ls=(0, (4, 2)), label="граница области расчёта (буфер 300 км)"),
    ]
    # звёзды Норильска одной строкой: тёмная «надёжные», светлая только «кандидаты»
    labels = [x.get_label() if not isinstance(x, tuple) else
              "Норильск (внешний эталон), записи SO₂:" + chr(10) +
              f"{n_ext_rel} «надёжные» и {len(ext) - n_ext_rel} только «кандидаты»" for x in h]
    fig.legend(handles=h, labels=labels, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)},
               loc="lower center", bbox_to_anchor=(0.5 + left_mm / fig_w / 2, 0.0), ncol=2,
               fontsize=6.6, frameon=False, handlelength=1.8, columnspacing=1.4, labelspacing=0.35,
               title=f"цветом показаны события у полей равнины; ярус «кандидаты» SO₂ вместе с надёжными: "
                     f"{events_word(len(ev_s))}, {int(ev_s['quota'].sum())} без помех", title_fontsize=6.6)
    print(f"  холст: {fig_w:.0f} x {fig_h:.1f} мм")
    outs = C.save(fig, STEM)
    plt.close(fig)

    inputs = [EPISODES / f"episodes_{g}_2019-2025.csv" for g in C.GASES]
    inputs += [C.DATA / "catalog" / f"sources_{g}_2019-2025.geojson" for g in C.GASES]
    inputs += [C.PLAIN_JSON, C.MEMBERSHIP_JSON, C.BAY_GEOJSON, C.ZAPSIB, C.LAYERS / "admin1.geojson",
               C.LAYERS / "rivers.geojson"]
    C.write_provenance(
        "fig4_episodes_map", caption_no=4, script=Path(__file__),
        command="python src/py/v3/fig_v3_4_episodes_map.py", inputs=inputs, outputs=outs, checks=checks,
        extra={"scope": "цветом события у полей равнины (поле относится к равнине, если внутри неё с акваторией "
                        "Обской губы лежит не менее трети его площади, решение автора 2026-12-05); события "
                        "только у полей буфера серым знаком как окружение",
               "event_rule": "событие = записи одного пролёта в пределах 25 км (event_id); «надёжные», если "
                             "надёжна хотя бы одна запись; без помех, если все записи в квоте; у полей равнины, "
                             "если хотя бы одна запись относится к полю равнины; знак в среднем "
                             "центроиде групп записей",
               "counts_inside": {"NO2": {"events": len(ev_n), "quota": int(ev_n["quota"].sum())},
                                 "SO2": {"events": len(ev_s), "quota": int(ev_s["quota"].sum()),
                                         "reliable": len(rel), "reliable_quota": int(rel["quota"].sum()),
                                         "candidate_only": len(cand),
                                         "candidate_only_quota": int(cand["quota"].sum()),
                                         "quota_undefined_events": int(ev_s["quota_undefined"].sum())}},
               "counts_whole_domain": {"NO2": {"events": len(ev_all_n), "buffer_only": n_buf[0]},
                                       "SO2": {"events": len(ev_all_s), "buffer_only": n_buf[1],
                                               "norilsk_records": len(ext), "norilsk_reliable": n_ext_rel}},
               "fields_background": n_fields,
               "plain_json_role": "только сверка (не вход рисунка)",
               "basemap": "та же, что у рис. 2: локальные слои без сети; проекция " + C.CRS_MAP})
    print(f"  сверок с расхождением: {checks.n_fail}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
