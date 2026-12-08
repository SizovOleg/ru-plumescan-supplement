"""Общие средства рисунков третьей статьи (NO₂/SO₂, каталог 3.5.0; задача 3.1 change `no2-so2-article-v3`).

Модуль не строит рисунков сам. Он задаёт оформление по образцу рисунков метановой статьи
(`src/py/figures/bake_*.py`: шрифт DejaVu Sans, кегль 7-10 пт, 300 dpi, PNG и SVG, без заголовков на
растре, подписи по-русски), пути к опубликованному пакету данных, сохранение с проверкой подписей,
сверку чисел с контрольными значениями и запись происхождения в
`article/v3_paper/figures/figures_provenance.json`.

Для карт (рис. 2 и 4) здесь же подложка только из локальных файлов, без тайлов из сети:
граница равнины `supplement/data/zapsib_boundary.geojson`, границы субъектов и реки
`data/map_layers/` (GAUL 2015 и HydroSHEDS, готовит `src/py/figures/prep_map_layers.py`), область
расчёта как буфер 300 км вокруг границы в азимутальной равнопромежуточной проекции с центром в середине
равнины (так же строит её черновой `src/py/v3/episodes_map.py`). Проекция карт: равновеликая коническая
Альберса, осевой меридиан 76° в. д., стандартные параллели 52° и 70° с. ш.

Расчётов на Earth Engine нет; данные каталога 3.5.0 только читаются.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import io
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "supplement" / "no2-so2" / "data"          # опубликованный пакет 2026-12-03
ZAPSIB = ROOT / "supplement" / "data" / "zapsib_boundary.geojson"
LAYERS = ROOT / "data" / "map_layers"
OUT_DIR = ROOT / "article" / "v3_paper" / "figures"
PROVENANCE = OUT_DIR / "figures_provenance.json"
# редакция статьи, к которой относятся рисунки: текстовая копия итогового файла автора (результаты
# только по равнине, решение 2026-12-04)
ARTICLE = "article/v3_paper/review/manuscript_v3_final_2026-12-07.md"
# номер рисунка в статье; имена файлов и ключ figure сохраняют рабочую нумерацию (схема fig1 в
# статью не вошла)
PAPER_FIGURE = {"fig2_sources_map": 1, "fig3_seasonal_cycle": 2, "fig4_episodes_map": 3,
                "fig5_reference_match": 4}
# числа по полям внутри равнины: отчёт `src/py/v3/plain_only_v350.py`
PLAIN_JSON = ROOT / "docs" / "v3" / "catalog_v350" / "plain_only_v350.json"
# принадлежность полей равнине по правилу статьи (доля площади): отчёт `src/py/v3/plain_membership_v350.py`
MEMBERSHIP_JSON = ROOT / "docs" / "v3" / "catalog_v350" / "plain_membership_v350.json"
# акватория Обской губы с Тазовской, отнесённая к равнине тем же правилом
BAY_GEOJSON = ROOT / "docs" / "v3" / "catalog_v350" / "plain_ob_bay_water_v350.geojson"
# с каких байтов сняты sha256 в файле происхождения (пишется в сам файл)
HASH_BASIS = ("sha256 скриптов (script_sha256, common_module_sha256) и входов (inputs) сняты с байтов, "
              "которые хранит git: git show HEAD:<путь> при коммите git_head_at_run; рабочая копия при "
              "core.autocrlf=true может отличаться переводом строки (CRLF), её байты не хешируются. "
              "Выходы (outputs) хешируются по записанным файлам: PNG двоичные, SVG и этот файл записаны с LF "
              "и хранятся в git с LF (.gitattributes: text eol=lf), поэтому совпадают с байтами в git. "
              "Если файла нет в HEAD или рабочая копия изменена, его путь указан в not_from_git_head, "
              "а хеш снят с рабочей копии.")

CATALOG_VERSION = "3.5.0"
GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
MM = 1 / 25.4

# Запрещённые знаки на рисунках: цифровое, короткое, длинное тире и горизонтальная черта (U+2012..U+2015)
DASHES = re.compile("[" + chr(0x2012) + "-" + chr(0x2015) + "]")

# Цвета текста и вспомогательных линий
C_TEXT = "#1a1a1a"
C_TEXT2 = "#555555"
C_GRID = "#e3e3e3"

# Контрольные числа из задания и `article/v3_paper/review/numbers_v350.md`; `inside`, `buffer`, `external`:
# классы каталога по центроиду (атрибут `position`); `plain` и `events_inside*`: поля равнины по правилу
# статьи (не менее трети площади поля внутри равнины с акваторией Обской губы, решение 2026-12-05)
CONTROL = {
    "NO2": {"fields": 243, "plain": 151, "inside": 137, "buffer": 103, "external": 3, "main": 134, "small": 109,
            "confident": 165, "events": 122, "events_quota": 52, "events_inside": 49,
            "ref_n": 38, "ref_found": 38, "ref_polygon": 38, "ref_25km": 25, "ref_near_threshold": 0},
    "SO2": {"fields": 297, "plain": 111, "inside": 109, "buffer": 184, "external": 4, "main": 98, "small": 199,
            "confident": 159, "events_reliable": 10, "events_candidate": 46, "events_reliable_quota": 8,
            "events_candidate_quota": 40, "events_inside": 18, "events_inside_reliable": 4,
            "norilsk_records": 4, "norilsk_reliable": 3,
            "ref_n": 24, "ref_found": 16, "ref_polygon": 12, "ref_25km": 16, "ref_near_threshold": 8},
}


def plain_control() -> dict[str, Any]:
    """Контрольные числа по полям внутри равнины (`plain_only_v350.json`): ключи `gases`, `episodes`."""
    return json.loads(PLAIN_JSON.read_text(encoding="utf-8"))


def plain_ids(gas: str) -> set[str]:
    """Поля равнины по правилу статьи: не менее трети площади поля внутри равнины с акваторией Обской
    губы (`plain_membership_v350.json`, решение автора 2026-12-05). Атрибут каталога `position` задан
    центроидом и в отборе полей для рисунков не участвует."""
    doc = json.loads(MEMBERSHIP_JSON.read_text(encoding="utf-8"))
    return {r["id"] for r in doc["gases"][gas]["rows"] if r["class_article"] == "plain"}


def bay_water() -> Any:
    """Акватория Обской губы с Тазовской (EPSG:4326), отнесённая к равнине правилом статьи."""
    import geopandas as gpd
    return gpd.read_file(BAY_GEOJSON).to_crs("EPSG:4326").union_all()


def setup_style() -> None:
    """Оформление по образцу метановой статьи: DejaVu Sans, тонкие оси, без верхней и правой рамки."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.7,
        "axes.edgecolor": C_TEXT,
        "axes.labelcolor": C_TEXT,
        "xtick.color": C_TEXT,
        "ytick.color": C_TEXT,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.unicode_minus": True,
        "mathtext.fontset": "dejavusans",
        "svg.hashsalt": "ru-plumescan-v3-figures",   # одинаковые id в SVG при повторе
        "path.simplify": True,
    })


def fnum(x: float, nd: int = 1) -> str:
    """Число с десятичной запятой, как в тексте статьи."""
    s = f"{x:.{nd}f}"
    return s.replace(".", ",").replace("-", "−")


def fint(n: int) -> str:
    """Целое с неразрывным пробелом между разрядами от 10 000 (как в тексте: 38 324, но 8316)."""
    s = str(int(n))
    if abs(n) < 10000:
        return s
    out = ""
    while len(s) > 3:
        out = " " + s[-3:] + out
        s = s[:-3]
    return s + out


def comma_formatter(nd: int | None = None) -> FuncFormatter:
    """Подписи делений с десятичной запятой; nd=None: без лишних нулей."""
    def _f(x: float, _pos: int) -> str:
        if nd is None:
            if abs(x - round(x)) < 1e-9:
                return fnum(round(x), 0)
            return fnum(x, 1) if abs(x * 10 - round(x * 10)) < 1e-9 else fnum(x, 2)
        return fnum(x, nd)
    return FuncFormatter(_f)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_bytes(path: Path) -> bytes | None:
    """Байты файла, которые хранит git в HEAD; None, если файла нет в HEAD или рабочая копия изменена."""
    r = subprocess.run(["git", "show", f"HEAD:{rel(path)}"], cwd=ROOT, capture_output=True)
    if r.returncode != 0:
        return None
    d = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", rel(path)], cwd=ROOT, capture_output=True)
    return r.stdout if d.returncode == 0 else None


def stored_sha256(path: Path, not_in_head: list[str]) -> str:
    """sha256 байтов из git (HEAD); без файла в HEAD или при изменённой рабочей копии хеш рабочей копии с
    пометкой в `not_in_head`."""
    b = git_bytes(path)
    if b is None:
        not_in_head.append(rel(path))
        return sha256(path)
    return hashlib.sha256(b).hexdigest()


def rel(path: Path) -> str:
    """Путь от корня репозитория с прямыми слэшами."""
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


class Checks:
    """Сверка чисел рисунка с контрольными значениями. Расхождение не подгоняется: печатается и
    попадает в происхождение рисунка."""

    def __init__(self, figure: str) -> None:
        self.figure = figure
        self.items: list[dict[str, Any]] = []

    def eq(self, label: str, value: Any, control: Any) -> bool:
        ok = value == control
        self.items.append({"check": label, "value": value, "control": control, "ok": bool(ok)})
        print(f"  сверка {label}: {value} (контроль {control}) {'ОК' if ok else 'РАСХОЖДЕНИЕ'}")
        return ok

    def near(self, label: str, value: float, control: float, tol: float) -> bool:
        ok = abs(value - control) <= tol
        self.items.append({"check": label, "value": round(float(value), 4), "control": control,
                           "tol": tol, "ok": bool(ok)})
        print(f"  сверка {label}: {value:.4f} (контроль {control} ± {tol:.4g}) {'ОК' if ok else 'РАСХОЖДЕНИЕ'}")
        return ok

    @property
    def n_fail(self) -> int:
        return sum(not it["ok"] for it in self.items)


def figure_texts(fig: plt.Figure) -> list[str]:
    """Все строки, отрисованные на рисунке (подписи, легенды, деления)."""
    fig.canvas.draw()
    out = []
    for t in fig.findobj(matplotlib.text.Text):
        s = t.get_text()
        if s and t.get_visible():
            out.append(s)
    return out


def check_texts(fig: plt.Figure) -> list[str]:
    """Проверка подписей рисунка: нет тире U+2012..U+2015, десятичных точек и корня «квот»; возвращает
    замечания."""
    notes = []
    for s in figure_texts(fig):
        if DASHES.search(s):
            notes.append(f"тире в подписи: «{s}»")
        # десятичная точка между цифрами; версия процессора «02.07» в подписях не встречается
        if re.search(r"\d\.\d", s) and "EPSG" not in s:
            notes.append(f"десятичная точка в подписи: «{s}»")
        # служебное слово «квота»: в рукописи это «выборка без помех»
        if "квот" in s.lower():
            notes.append(f"служебное слово «квота» в подписи: «{s}»")
    return notes


def text_overflow(fig: plt.Figure, items: Iterable[tuple[matplotlib.text.Text, Any]]) -> list[str]:
    """Проверка, что подписи не выходят за заданные рамки (bbox в пикселях рисунка)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bad = []
    for t, box in items:
        bb = t.get_window_extent(r)
        if bb.x0 < box.x0 - 0.5 or bb.x1 > box.x1 + 0.5 or bb.y0 < box.y0 - 0.5 or bb.y1 > box.y1 + 0.5:
            bad.append(t.get_text().replace("\n", " / ")[:60])
    return bad


def save(fig: plt.Figure, stem: str, tight: bool = True) -> list[Path]:
    """PNG 300 dpi и SVG в `article/v3_paper/figures/`; повтор на тех же входах даёт те же файлы."""
    notes = check_texts(fig)
    for n in notes:
        print(f"  ЗАМЕЧАНИЕ: {n}")
    if notes:
        raise SystemExit(f"{stem}: подписи не прошли проверку ({len(notes)}), файлы не записаны")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    kw: dict[str, Any] = {"dpi": 300, "facecolor": "white"}
    if tight:
        kw.update(bbox_inches="tight", pad_inches=0.03)
    paths = []
    for ext, meta in (("png", {"Software": None}), ("svg", {"Date": None, "Creator": None})):
        p = OUT_DIR / f"{stem}.{ext}"
        if ext == "svg":
            # SVG через буфер и запись с LF: в текстовом режиме Windows записал бы CRLF
            buf = io.StringIO()
            fig.savefig(buf, format="svg", metadata=meta, **kw)
            p.write_text(buf.getvalue(), encoding="utf-8", newline="\n")
        else:
            fig.savefig(p, metadata=meta, **kw)
        paths.append(p)
        print(f"  {rel(p)}: {p.stat().st_size // 1024} КБ")
    return paths


def git_head() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True,
                              text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def write_provenance(key: str, *, caption_no: int, script: Path, command: str, inputs: list[Path],
                     outputs: list[Path], checks: Checks, notes: list[str] | None = None,
                     extra: dict[str, Any] | None = None) -> None:
    """Запись происхождения рисунка в общий файл (прочие рисунки не трогаются); хеши по `HASH_BASIS`."""
    doc: dict[str, Any] = {}
    if PROVENANCE.exists():
        doc = json.loads(PROVENANCE.read_text(encoding="utf-8"))
    doc.setdefault("catalog_version", CATALOG_VERSION)
    doc["article"] = ARTICLE
    doc["captions"] = "подписи рисунков в тексте редакции (поле article); номер рисунка в статье: paper_figure"
    doc["hash_basis"] = HASH_BASIS
    doc.setdefault("figures", {})
    not_in_head: list[str] = []
    entry: dict[str, Any] = {
        "figure": caption_no,
        "paper_figure": PAPER_FIGURE.get(key),
        "script": rel(script),
        "script_sha256": stored_sha256(script, not_in_head),
        "common_module_sha256": stored_sha256(Path(__file__), not_in_head),
        "command": command,
        "run_date": _dt.date.today().isoformat(),
        "git_head_at_run": git_head(),
        "python": sys.version.split()[0],
        "matplotlib": matplotlib.__version__,
        "catalog_version": CATALOG_VERSION,
        "inputs": [{"path": rel(p), "sha256": stored_sha256(p, not_in_head)} for p in inputs],
        "outputs": [{"path": rel(p), "sha256": sha256(p)} for p in outputs],
        "checks": checks.items,
        "checks_failed": checks.n_fail,
    }
    if not_in_head:
        entry["not_from_git_head"] = not_in_head
        print(f"  ЗАМЕЧАНИЕ: хеш рабочей копии, файла нет в HEAD или он изменён: {', '.join(not_in_head)}")
    if notes:
        entry["notes"] = notes
    if extra:
        entry.update(extra)
    doc["figures"][key] = entry
    doc["figures"] = dict(sorted(doc["figures"].items(), key=lambda kv: kv[1]["figure"]))
    PROVENANCE.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"  происхождение: {rel(PROVENANCE)} [{key}]")


def load_fields_csv(gas: str) -> "Any":
    """Поля каталога (level = field) из CSV пакета."""
    import pandas as pd
    c = pd.read_csv(DATA / "catalog" / f"catalog_{gas}_2019-2025.csv")
    return c[c["level"] == "field"].copy()


def clean_name(s: str) -> str:
    """Название из данных для подписи: тире между частями составного названия заменяется дефисом."""
    return DASHES.sub("-", str(s))


# ---------------------------------------------------------------- карты (рис. 2 и 4)

CRS_MAP = "+proj=aea +lat_0=62 +lon_0=76 +lat_1=52 +lat_2=70 +datum=WGS84 +units=m +no_defs"
BUFFER_KM = 300.0
KRASNOYARSK = ("Krasnoyarskiy Kray", "Taymyrskiy Okrug", "Evenkiyskiy Okrug")

C_AREA_FILL = "#f6f5f1"     # область расчёта
C_AREA_EDGE = "#3c3c3c"
C_PLAIN = "#6f6f6f"         # граница равнины
BAY_LS = (0, (1, 1.6))      # контур акватории Обской губы, отнесённой к равнине
C_ADMIN = "#c6c6c6"
C_RIVER = "#a9cde3"
C_OUTSIDE = "#ffffff"
# окружение равнины: поля и события буфера и внешнего эталона показаны приглушённо
C_SURROUND = "#dcd9d1"
C_SURROUND_EDGE = "#a5a199"
C_TEXT_MUTED = "#6e6e6e"


def study_area() -> tuple[Any, Any]:
    """Граница равнины и область расчёта (равнина + 300 км) в EPSG:4326."""
    import geopandas as gpd
    plain = gpd.read_file(ZAPSIB).to_crs("EPSG:4326")
    x0, y0, x1, y1 = plain.total_bounds
    aeqd = (f"+proj=aeqd +lat_0={(y0 + y1) / 2:.2f} +lon_0={(x0 + x1) / 2:.2f} "
            "+datum=WGS84 +units=m +no_defs")
    buf = plain.to_crs(aeqd).union_all().buffer(BUFFER_KM * 1000.0, resolution=32)
    area = gpd.GeoSeries([buf], crs=aeqd).to_crs("EPSG:4326").iloc[0]
    return plain.union_all(), area


def equal_area_km2(geom_ll: Any) -> float:
    """Площадь геометрии EPSG:4326 в равновеликой проекции карты, км²."""
    import geopandas as gpd
    return float(gpd.GeoSeries([geom_ll], crs="EPSG:4326").to_crs(CRS_MAP).area.iloc[0]) / 1e6


def map_frame(area_ll: Any, pad_frac: float = 0.012) -> tuple[float, float, float, float]:
    """Рамка карты по области расчёта в проекции карты: (x0, x1, y0, y1)."""
    import geopandas as gpd
    a = gpd.GeoSeries([area_ll], crs="EPSG:4326").to_crs(CRS_MAP)
    x0, y0, x1, y1 = a.total_bounds
    pad = pad_frac * max(x1 - x0, y1 - y0)
    return (x0 - pad, x1 + pad, y0 - pad, y1 + pad)


def read_layers(frame: tuple[float, float, float, float]) -> dict[str, Any]:
    """Границы субъектов и реки в проекции карты, обрезанные рамкой; Таймыр и Эвенкия слиты с
    Красноярским краем по нынешним границам."""
    import geopandas as gpd
    from shapely.geometry import box
    frame_ll = gpd.GeoSeries([box(frame[0], frame[2], frame[1], frame[3]).segmentize(20_000)],
                             crs=CRS_MAP).to_crs("EPSG:4326").iloc[0]
    clip_ll = frame_ll.buffer(2.0)
    admin = gpd.read_file(LAYERS / "admin1.geojson").to_crs("EPSG:4326")
    admin["unit"] = [("Krasnoyarskiy Kray" if n in KRASNOYARSK else n) for n in admin["ADM1_NAME"]]
    admin = admin.dissolve(by="unit")
    rivers = gpd.read_file(LAYERS / "rivers.geojson").to_crs("EPSG:4326")
    admin_m = admin.clip(clip_ll).to_crs(CRS_MAP)
    land = admin_m.union_all().simplify(500)
    return {
        "land": gpd.GeoSeries([land], crs=CRS_MAP),
        "admin": admin_m.boundary.simplify(400),
        "rivers": rivers.clip(clip_ll).to_crs(CRS_MAP).simplify(400),
    }


def crossing(xs: Any, ys: Any, level: float, along_y: bool) -> float | None:
    """Первое пересечение линии с уровнем: x при y = level (along_y) или y при x = level."""
    a, b = (ys, xs) if along_y else (xs, ys)
    s = a - level
    for i in range(len(s) - 1):
        if s[i] == 0:
            return float(b[i])
        if s[i] * s[i + 1] < 0:
            t = s[i] / (s[i] - s[i + 1])
            return float(b[i] + t * (b[i + 1] - b[i]))
    return None


def draw_graticule(ax: plt.Axes, frame: tuple[float, float, float, float], *, left_labels: bool = True,
                   fontsize: float = 6.5) -> None:
    """Меридианы и параллели через 5°; подписи меридианов через 10° снизу, параллелей слева."""
    import numpy as np
    import matplotlib.patheffects as pe
    from pyproj import Transformer
    to_map = Transformer.from_crs("EPSG:4326", CRS_MAP, always_xy=True)
    x0, x1, y0, y1 = frame
    halo = [pe.withStroke(linewidth=1.8, foreground="white")]
    lats = np.arange(30.0, 85.01, 0.2)
    for lon in range(40, 116, 5):
        xs, ys = to_map.transform(np.full_like(lats, lon), lats)
        ax.plot(xs, ys, color=C_GRID, lw=0.35, zorder=1.2)
        xb = crossing(np.asarray(xs), np.asarray(ys), y0, along_y=True)
        if xb is not None and x0 + 0.04 * (x1 - x0) < xb < x1 - 0.04 * (x1 - x0) and lon % 10 == 0:
            ax.annotate(f"{lon}° в. д.", (xb, y0), xytext=(0, -2.5), textcoords="offset points",
                        ha="center", va="top", fontsize=fontsize, color=C_TEXT, annotation_clip=False)
    lons = np.arange(20.0, 130.01, 0.2)
    for lat in range(40, 81, 5):
        xs, ys = to_map.transform(lons, np.full_like(lons, lat))
        ax.plot(xs, ys, color=C_GRID, lw=0.35, zorder=1.2)
        yl = crossing(np.asarray(xs), np.asarray(ys), x0, along_y=False)
        if (left_labels and yl is not None and y0 + 0.03 * (y1 - y0) < yl < y1 - 0.03 * (y1 - y0)
                and lat % 10 == 0):
            ax.annotate(f"{lat}° с. ш.", (x0, yl), xytext=(-2.5, 0), textcoords="offset points",
                        ha="right", va="center", fontsize=fontsize, color=C_TEXT, annotation_clip=False,
                        rotation=90, path_effects=halo)


def draw_scalebar(ax: plt.Axes, frame: tuple[float, float, float, float], km: int = 500,
                  fontsize: float = 6.5) -> None:
    """Масштабная линейка в правом нижнем углу; масштаб проекции точен на 52° и 70° с. ш."""
    from matplotlib.patches import Rectangle
    x0, x1, y0, y1 = frame
    length = km * 1000.0
    xs = x1 - 0.05 * (x1 - x0) - length
    ys = y0 + 0.035 * (y1 - y0)
    h = 0.007 * (y1 - y0)
    ax.add_patch(Rectangle((xs, ys), length, h, facecolor="white", edgecolor=C_TEXT, lw=0.5, zorder=11))
    ax.add_patch(Rectangle((xs, ys), length / 2, h, facecolor=C_TEXT, edgecolor=C_TEXT, lw=0.5, zorder=11))
    ax.plot([xs + length / 2] * 2, [ys, ys + h], color=C_TEXT, lw=0.5, zorder=11)
    for frac, lab in ((0.0, "0"), (1.0, f"{km} км")):
        ax.text(xs + length * frac, ys + h * 1.9, lab, ha="center", va="bottom", fontsize=fontsize,
                color=C_TEXT, zorder=11)


def draw_basemap(ax: plt.Axes, frame: tuple[float, float, float, float], plain_ll: Any, area_ll: Any,
                 layers: dict[str, Any], *, left_labels: bool = True, bay_ll: Any | None = None) -> None:
    """Подложка карты: суша, область расчёта, сетка, субъекты, реки, граница равнины и буфера;
    `bay_ll`: акватория Обской губы, отнесённая к равнине (контур пунктиром из точек)."""
    import geopandas as gpd
    ax.set_xlim(frame[0], frame[1])
    ax.set_ylim(frame[2], frame[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_linewidth(0.6)
        s.set_color(C_TEXT)
    ax.set_facecolor("#eef3f6")                       # море
    layers["land"].plot(ax=ax, facecolor=C_OUTSIDE, edgecolor="none", zorder=0.4)
    area_m = gpd.GeoSeries([area_ll], crs="EPSG:4326").to_crs(CRS_MAP)
    plain_m = gpd.GeoSeries([plain_ll], crs="EPSG:4326").to_crs(CRS_MAP)
    area_m.intersection(layers["land"].iloc[0]).plot(ax=ax, facecolor=C_AREA_FILL, edgecolor="none",
                                                      zorder=0.5)
    draw_graticule(ax, frame, left_labels=left_labels)
    layers["admin"].plot(ax=ax, color=C_ADMIN, linewidth=0.35, zorder=2)
    layers["rivers"].plot(ax=ax, color=C_RIVER, linewidth=0.5, zorder=2.5)
    plain_m.boundary.plot(ax=ax, color=C_PLAIN, linewidth=0.9, zorder=3)
    if bay_ll is not None:
        gpd.GeoSeries([bay_ll], crs="EPSG:4326").to_crs(CRS_MAP).boundary.plot(
            ax=ax, color=C_PLAIN, linewidth=0.7, linestyle=BAY_LS, zorder=3.1)
    area_m.boundary.plot(ax=ax, color=C_AREA_EDGE, linewidth=0.7, linestyle=(0, (4, 2)), zorder=3.5)
