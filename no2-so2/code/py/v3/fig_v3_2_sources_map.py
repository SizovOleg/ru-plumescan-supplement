"""Рис. 2 третьей статьи (в статье рис. 1): устойчивые источники NO₂ и SO₂ каталога 3.5.0 внутри
Западно-Сибирской равнины; поля 300-километрового буфера и внешнего эталона показаны приглушённо как
окружение (подпись FIG_CAPTIONS[2] в `article/v3_paper/review/build_v3_docx.py`; первое упоминание в
разделе «Состав каталога и атрибуция» редакции «только по равнине» 2026-12-04, вместе с табл. 1).

Две карты, а) NO₂ и б) SO₂, в одной рамке и проекции. Поле показано полигоном; поле мельче 20 км по
обеим осям (на полосе журнала меньше половины миллиметра) дополнительно отмечено кружком в центроиде
ячеек. Поле относится к равнине, если внутри равнины с акваторией Обской губы лежит не менее трети его
площади (таблица `plain_membership_v350.json`, решение автора 2026-12-05; атрибут каталога `position`
по центроиду в отборе не участвует). У полей равнины цвет различает основные поля (от 8 ячеек) и
малые поля (4-7 ячеек), заливка уверенность: залитый знак у уверенного поля, полый у вероятного. Поля
буфера и внешнего эталона (решение автора 2026-12-04: результаты статьи только по равнине, буфер
остаётся в методике и валидации) показаны одной серой заливкой без деления по размеру и уверенности.
Подписаны крупнейшие источники равнины, названные в тексте (раздел «Крупнейшие источники»), серым
курсивом источники окружения (Норильск, Кузбасс, Новокузнецк, поле SO₂ Рефтинской ГРЭС). Поля NO₂ и
SO₂ у Рефтинской ГРЭС подписаны «Екатеринбург» (решение автора 2026-12-05: на картах подписаны
города, станция названа в тексте). Контур акватории губы показан пунктиром. Подложка только из локальных файлов (см. `fig_v3_common.py`).

Вход: `supplement/no2-so2/data/catalog/sources_{gas}_2019-2025.geojson` (поля, level = field),
`supplement/no2-so2/data/checks/reference_chance_v350.json` (площади равнины и области расчёта для
сверки буфера), граница равнины и слои подложки. Числа легенды считаются по данным и сверяются с
отчётом по равнине `docs/v3/catalog_v350/plain_only_v350.json` (151 и 111 полей, 88 и 25 основных,
132 и 87 уверенных) и с контрольными числами всей области расчёта (243 и 297 полей).

Использование (из корня репозитория):
    python src/py/v3/fig_v3_2_sources_map.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig_v3_common as C  # noqa: E402

import geopandas as gpd  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from pyproj import Transformer  # noqa: E402

STEM = "fig2_sources_map_300dpi"
SMALL_KM = 20.0
PLAIN, SURROUND = "plain", "surround"

# цвет по размеру поля: проверено валидатором палитры (пара, все сочетания, CVD)
C_MAIN = "#c0392b"
C_SMALL = "#2a78d6"
MS_MAIN, MS_SMALL = 3.1, 2.3
MS_SURROUND = 1.9

# подписи источников: id поля (или список id, подпись у среднего центроида), текст, сдвиг в пунктах,
# ожидаемый класс поля (plain: поле равнины, подпись обычная; surround: окружение, серый курсив); пятым
# элементом можно задать выравнивание текста, если подпись у края рамки
LABELS = {
    "NO2": [
        (["NO2-F043"], "Сабетта", (9, 5), PLAIN),
        (["NO2-F014"], "Новый Уренгой", (7, 4), PLAIN),
        (["NO2-F009"], "Сургут", (-7, 6), PLAIN),
        (["NO2-F008"], "Омск", (-8, 6), PLAIN),
        (["NO2-F004"], "Челябинск", (-32, -11), PLAIN, "left"),
        (["NO2-F002"], "Экибастуз, Павлодар-Аксу", (-20, -34), PLAIN),
        (["NO2-F012"], "Красноярск", (-2, 15), PLAIN),
        (["NO2-F003"], "Екатеринбург", (10, 15), PLAIN),
        (["NO2-F006"], "Новосибирск", (-6, 16), PLAIN),
        (["NO2-F013"], "Норильск", (6, 4), SURROUND),
        (["NO2-F001"], "Кузбасс", (14, -10), SURROUND),
    ],
    "SO2": [
        (["SO2-F047", "SO2-F055", "SO2-F066", "SO2-F076", "SO2-F077"], "Омск", (-8, 6), PLAIN),
        (["SO2-F017"], "Челябинск", (3, -13), PLAIN),
        (["SO2-F004"], "Экибастуз", (-14, -12), PLAIN),
        (["SO2-F009"], "Павлодар-Аксу", (9, 5), PLAIN),
        (["SO2-F027"], "Ачинск", (-2, 14), PLAIN),
        (["SO2-F001"], "Норильск", (6, 4), SURROUND),
        (["SO2-F007"], "Екатеринбург", (10, 15), SURROUND),
        (["SO2-F008"], "Новокузнецк", (8, -6), SURROUND),
    ],
}


def load_fields(gas: str) -> gpd.GeoDataFrame:
    """Поля каталога (level = field) из GeoJSON пакета; столбец `plain`: поле равнины по правилу статьи."""
    g = gpd.read_file(C.DATA / "catalog" / f"sources_{gas}_2019-2025.geojson")
    g = g[g["level"] == "field"].copy()
    g["plain"] = g["id"].isin(C.plain_ids(gas))
    return g.set_index("id", drop=False)


def is_small(geom: object) -> bool:
    """Поле мельче SMALL_KM по обеим осям в проекции карты."""
    b = geom.bounds  # type: ignore[attr-defined]
    return max(b[2] - b[0], b[3] - b[1]) < SMALL_KM * 1000.0


def draw_surroundings(ax: plt.Axes, f: gpd.GeoDataFrame) -> None:
    """Поля буфера и внешнего эталона: одна серая заливка под полями равнины."""
    fm = f.to_crs(C.CRS_MAP)
    if fm.empty:
        return
    fm.plot(ax=ax, facecolor=C.C_SURROUND, edgecolor=C.C_SURROUND_EDGE, linewidth=0.3, zorder=4)
    pts = [g.centroid for g in fm.geometry if is_small(g)]
    if pts:
        ax.plot([p.x for p in pts], [p.y for p in pts], marker="o", ms=MS_SURROUND, linestyle="none",
                mfc=C.C_SURROUND, mec=C.C_SURROUND_EDGE, mew=0.4, zorder=4.5)


def draw_fields(ax: plt.Axes, f: gpd.GeoDataFrame) -> None:
    """Полигоны и знаки полей равнины: малые под основными, вероятные полыми."""
    fm = f.to_crs(C.CRS_MAP)
    for tier, color, ms, z in (("candidate", C_SMALL, MS_SMALL, 5), ("catalogue", C_MAIN, MS_MAIN, 6)):
        for conf, filled in (("probable", False), ("confident", True)):
            sub = fm[(fm["tier"] == tier) & (fm["confidence"] == conf)]
            if sub.empty:
                continue
            sub.plot(ax=ax, facecolor=color if filled else "white", edgecolor=color,
                     linewidth=0.45, alpha=0.95, zorder=z)
            pts = [g.centroid for g in sub.geometry if is_small(g)]
            if pts:
                ax.plot([p.x for p in pts], [p.y for p in pts], marker="o", ms=ms, linestyle="none",
                        mfc=color if filled else "white", mec=color, mew=0.6, zorder=z + 0.5)


def draw_labels(ax: plt.Axes, f: gpd.GeoDataFrame, gas: str, checks: C.Checks) -> list[str]:
    """Подписи источников: равнина обычным шрифтом, окружение серым курсивом."""
    to_map = Transformer.from_crs("EPSG:4326", C.CRS_MAP, always_xy=True)
    halo = [pe.withStroke(linewidth=2.0, foreground="white")]
    done = []
    wrong = []
    for ids, text, (dx, dy), kind, *align in LABELS[gas]:
        sub = f.loc[ids]
        if not (sub["plain"] == (kind == PLAIN)).all():
            wrong.append(text)
        muted = kind != PLAIN
        lon, lat = float(sub["lon"].mean()), float(sub["lat"].mean())
        x, y = to_map.transform(lon, lat)
        ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6.2 if muted else 6.6, fontstyle="italic" if muted else "normal",
                    color=C.C_TEXT_MUTED if muted else C.C_TEXT,
                    ha=align[0] if align else ("left" if dx >= 0 else "right"),
                    va="center", zorder=12, path_effects=halo, linespacing=1.0,
                    arrowprops=dict(arrowstyle="-", lw=0.45, color="#8a8a8a" if muted else "#333333",
                                    shrinkA=0, shrinkB=1.5))
        done.append(f"{text.replace(chr(10), ' ')} ({kind}): {', '.join(ids)}")
    checks.eq(f"{gas}: подписей с классом поля не по таблице принадлежности", wrong, [])
    return done


def panel_counts(f: gpd.GeoDataFrame) -> dict[str, int]:
    """Число полей по размеру и уверенности."""
    return {
        "main_conf": int(((f.tier == "catalogue") & (f.confidence == "confident")).sum()),
        "main_prob": int(((f.tier == "catalogue") & (f.confidence == "probable")).sum()),
        "small_conf": int(((f.tier == "candidate") & (f.confidence == "confident")).sum()),
        "small_prob": int(((f.tier == "candidate") & (f.confidence == "probable")).sum()),
    }


def fields_word(n: int) -> str:
    """Число и слово «поле» в нужном падеже."""
    if n % 10 == 1 and n % 100 != 11:
        return f"{n} поле"
    if n % 10 in (2, 3, 4) and n % 100 not in (12, 13, 14):
        return f"{n} поля"
    return f"{n} полей"


def panel_title(ax: plt.Axes, n_inside: int, gas: str, letter: str) -> None:
    """Буква панели, газ и число полей равнины."""
    ax.text(0.025, 0.975, f"{letter}) {C.GAS_RU[gas]}: {fields_word(n_inside)} равнины",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.2, fontweight="bold", color=C.C_TEXT,
            zorder=13, path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])


def main() -> int:
    C.setup_style()
    print("Рис. 2: карта источников")
    checks = C.Checks("fig2")
    plain = C.plain_control()
    plain_ll, area_ll = C.study_area()
    chance = json.loads((C.DATA / "checks" / "reference_chance_v350.json").read_text(encoding="utf-8"))
    a_plain, a_area = C.equal_area_km2(plain_ll), C.equal_area_km2(area_ll)
    # буфер строится локально, а не геодезически в Earth Engine: допуск 2%
    checks.near("площадь равнины, млн км² (против reference_chance_v350.json)", a_plain / 1e6,
                round(chance["plain_km2"] / 1e6, 4), 0.02 * chance["plain_km2"] / 1e6)
    checks.near("площадь области расчёта, млн км² (против reference_chance_v350.json)", a_area / 1e6,
                round(chance["domain_km2"] / 1e6, 4), 0.02 * chance["domain_km2"] / 1e6)

    frame = C.map_frame(area_ll)
    layers = C.read_layers(frame)
    bay_ll = C.bay_water()
    map_w_mm = 83.0
    map_h_mm = map_w_mm * (frame[3] - frame[2]) / (frame[1] - frame[0])
    left_mm, gap_mm, bottom_mm, top_mm = 5.0, 2.0, 27.0, 1.0
    fig_w = left_mm + 2 * map_w_mm + gap_mm
    fig_h = bottom_mm + map_h_mm + top_mm
    fig = plt.figure(figsize=(fig_w * C.MM, fig_h * C.MM), dpi=300)

    labels_done = {}
    counts = {}
    n_around = {}
    for i, gas in enumerate(C.GASES):
        x0 = left_mm + i * (map_w_mm + gap_mm)
        ax = fig.add_axes([x0 / fig_w, bottom_mm / fig_h, map_w_mm / fig_w, map_h_mm / fig_h])
        C.draw_basemap(ax, frame, plain_ll, area_ll, layers, left_labels=(i == 0), bay_ll=bay_ll)
        f = load_fields(gas)
        f_in, f_out = f[f["plain"]], f[~f["plain"]]
        draw_surroundings(ax, f_out)
        draw_fields(ax, f_in)
        labels_done[gas] = draw_labels(ax, f, gas, checks)
        panel_title(ax, len(f_in), gas, "аб"[i])
        n = panel_counts(f_in)
        counts[gas] = n
        n_around[gas] = len(f_out)
        if i == 1:
            C.draw_scalebar(ax, frame, 500)
        # поля равнины против отчёта по равнине
        pg = plain["gases"][gas]
        checks.eq(f"{gas}: полей равнины (plain_only_v350.json)", len(f_in), pg["fields"])
        checks.eq(f"{gas}: основных полей равнины", n["main_conf"] + n["main_prob"], pg["tier"]["catalogue"])
        checks.eq(f"{gas}: малых полей равнины", n["small_conf"] + n["small_prob"], pg["tier"]["candidate"])
        checks.eq(f"{gas}: уверенных полей равнины", n["main_conf"] + n["small_conf"],
                  pg["confidence"]["confident"])
        checks.eq(f"{gas}: вероятных полей равнины", n["main_prob"] + n["small_prob"],
                  pg["confidence"].get("probable", 0))
        # вся область расчёта против контрольных чисел каталога
        ctl = C.CONTROL[gas]
        checks.eq(f"{gas}: полей во всей области расчёта", len(f), ctl["fields"])
        pos = f["position"].value_counts().to_dict()
        checks.eq(f"{gas}: класс каталога по центроиду, внутри равнины", pos.get("inside_region", 0), ctl["inside"])
        checks.eq(f"{gas}: класс каталога, в буфере", pos.get("buffer", 0), ctl["buffer"])
        checks.eq(f"{gas}: класс каталога, у внешнего эталона", pos.get("external_reference", 0), ctl["external"])
        checks.eq(f"{gas}: полей равнины по правилу статьи", len(f_in), ctl["plain"])
        checks.eq(f"{gas}: полей окружения (буфер и внешний эталон)", len(f_out),
                  ctl["fields"] - ctl["plain"])
        checks.eq(f"{gas}: полей равнины с классом каталога «внешний эталон»",
                  int((f_in["position"] == "external_reference").sum()), 0)

    # общая легенда: знаки полей равнины с числами в порядке NO₂, SO₂, окружение и линии подложки
    def pair(key: str) -> str:
        return f"{counts['NO2'][key]} и {counts['SO2'][key]}"
    h = [
        Line2D([], [], marker="o", ls="none", ms=4.2, mfc=C_MAIN, mec=C_MAIN, mew=0.6,
               label=f"основные поля (от 8 ячеек), уверенные: {pair('main_conf')}"),
        Line2D([], [], marker="o", ls="none", ms=4.2, mfc="white", mec=C_MAIN, mew=0.8,
               label=f"основные поля, вероятные: {pair('main_prob')}"),
        Line2D([], [], marker="o", ls="none", ms=3.4, mfc=C_SMALL, mec=C_SMALL, mew=0.6,
               label=f"малые поля (4-7 ячеек), уверенные: {pair('small_conf')}"),
        Line2D([], [], marker="o", ls="none", ms=3.4, mfc="white", mec=C_SMALL, mew=0.8,
               label=f"малые поля, вероятные: {pair('small_prob')}"),
        Patch(facecolor=C.C_SURROUND, edgecolor=C.C_SURROUND_EDGE, linewidth=0.4,
              label=f"поля буфера и внешнего эталона: {n_around['NO2']} и {n_around['SO2']}"),
        Line2D([], [], color=C.C_PLAIN, lw=0.9, label="граница Западно-Сибирской равнины"),
        Line2D([], [], color=C.C_PLAIN, lw=0.9, ls=C.BAY_LS, label="акватория Обской губы (отнесена к равнине)"),
        Line2D([], [], color=C.C_AREA_EDGE, lw=0.7, ls=(0, (4, 2)), label="граница области расчёта (буфер 300 км)"),
        Line2D([], [], color=C.C_ADMIN, lw=0.6, label="границы субъектов (GAUL 2015)"),
        Line2D([], [], color=C.C_RIVER, lw=0.8, label="крупные реки"),
    ]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5 + left_mm / fig_w / 2, 0.0), ncol=2,
               fontsize=6.8, frameon=False, handlelength=2.2, columnspacing=1.6, labelspacing=0.35,
               title="цветом показаны поля равнины; числа полей приведены в порядке NO₂ и SO₂",
               title_fontsize=6.6)
    print(f"  холст: {fig_w:.0f} x {fig_h:.1f} мм")
    outs = C.save(fig, STEM)
    plt.close(fig)

    inputs = [C.DATA / "catalog" / f"sources_{g}_2019-2025.geojson" for g in C.GASES]
    inputs += [C.DATA / "checks" / "reference_chance_v350.json", C.PLAIN_JSON, C.MEMBERSHIP_JSON, C.BAY_GEOJSON, C.ZAPSIB,
               C.LAYERS / "admin1.geojson", C.LAYERS / "rivers.geojson"]
    C.write_provenance("fig2_sources_map", caption_no=2, script=Path(__file__),
                       command="python src/py/v3/fig_v3_2_sources_map.py", inputs=inputs, outputs=outs,
                       checks=checks,
                       extra={"scope": "поля равнины цветом (не менее трети площади поля внутри равнины с "
                                       "акваторией Обской губы, решение автора 2026-12-05); поля буфера и "
                                       "внешнего эталона серой заливкой как окружение",
                              "legend_counts": counts, "surrounding_fields": n_around, "labels": labels_done,
                              "plain_json_role": "только сверка (не вход рисунка)",
                              "area_km2_local": {"plain": round(a_plain), "domain": round(a_area)},
                              "basemap": "локальные слои без сети: GAUL 2015 level 1, HydroSHEDS, "
                                         "zapsib_boundary; проекция " + C.CRS_MAP})
    print(f"  сверок с расхождением: {checks.n_fail}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
