"""Сопоставление каталога v3 с внешними каталогами годовых эмиссий (гипотеза H10).

Проверяет утверждение H10 (`ASSUMPTIONS_v3.md`): крупные источники внешних каталогов
годовых эмиссий присутствуют в нашем каталоге. Внешний каталог здесь — референс, а не
истина (CLAUDE.md §3.1): расхождение читается как несовпадение двух списков, каждый со
своим порогом обнаружения, а не как ошибка нашего.

Внешние каталоги (оба CC BY 4.0, качаются и кэшируются в `data/refs/`):

* SO₂ — Fioletov et al. 2023, ESSD 15, 75–93, doi:10.5194/essd-15-75-2023;
  файл `Catalogue_SO2_2025.xls` (doi:10.5067/MEASURES/SO2/DATA406), годовые эмиссии кт/год.
* NOₓ — Beirle et al. 2023, ESSD 15, 3051–3073, doi:10.5194/essd-15-3051-2023;
  таблица каталога лежит в приложении к статье (`catalog_ESSD.zip` внутри
  `essd-15-3051-2023-supplement.zip`), эмиссии кг/с за май 2018 — ноябрь 2021.
  Загрузка с WDCC (doi:10.26050/WDCC/No_xPointEmissionsV2) требует регистрации,
  приложение к статье — тот же набор без регистрации.

Вход: `<папка каталога версии>/sources_{gas}_{period}.geojson` (записи level="field" и
      level="subcore"; папка читаемой версии слоёв: `v3lib.catalog_dir()`),
      `<та же папка>/pers_{gas}_{period}.tif` (полоса 1 `wmax`, полоса 3 `n_obs`,
      полоса 7 `clean`: что у нас в точке пропуска) и его манифест
      `pers_{gas}_{period}.tif.manifest.json` (происхождение растра сверяется с каталогом),
      `supplement/data/zapsib_boundary.geojson` (равнина; область расчёта: плюс буфер 300 км).
Выход: `reference_comparison.md` и `reference_comparison.json` в папке отчётов версии
       (`v3lib.report_dir()`).

Сопоставление: внешний источник считается найденным, если центроид или пик хотя бы одного
нашего поля лежит в радиусе R км (геодезическое расстояние WGS84; сравнение по неокруглённому
расстоянию, округление только в выводе). Основной радиус 25 км, контрольный 50 км.
Дополнительно считается принадлежность точки полигону поля: у крупного поля (Кузбасс,
Экибастуз) центроид отстоит от точечного источника на десятки километров, и расстояние до
центроида само по себе занижает совпадение. Подъядра (level="subcore") дают ещё один,
отдельно выводимый критерий: центроид или пик подъядра в радиусе R либо точка внутри полигона
подъядра; знаменатель полей он не увеличивает, внешний источник считается один раз.
Recall считается по квартилям эмиссии внешнего каталога и по положению (равнина / буфер 300 км /
эталон вне области) на два знаменателя: источники, наблюдённые нашими слоями (в круге R км
растра устойчивости есть хотя бы одна ячейка с годом покрытия), и все источники объявленной
области. Источник без данных в слоях остаётся внутри области: это отсутствие наблюдения,
а не положение вне области. GEE не вызывается.

Статус «у порога» (v1.2, решение архитектора 2026-10-07, п. 3; troitsk_review.md, вариант (г)): у
наблюдённого источника, не найденного ни по полигону, ни по центроиду или пику поля в R км, смотрится
окно NEAR_THRESHOLD_KM вокруг точки (центры ячеек растра устойчивости не дальше 15 км, EPSG:6931,
2750 м). Если в окне есть ячейки с wmax не ниже z_min каталога, но наибольшая 8-связная компонента
таких ячеек (по всему растру, с ячейкой в окне) меньше min_cells каталога, источник «у порога»
(`near_threshold`) с числом ячеек выше порога в окне, размером компоненты и максимумом wmax. Это
свойство строки внешнего каталога, не запись нашего каталога: в recall такие источники идут отдельной
строкой и найденными не считаются. Пороги z_min и min_cells берутся из config каталога (это
segment.THRESHOLDS слоёв, по которым каталог собран, и они входят в catalog_hash). Если файла растра
устойчивости нет (офлайн-прогон без растров), зонд и статус не считаются: сопоставление прежнее,
наблюдённость слоями не оценивается, в отчёте пометка.

Использование:
    python src/py/v3/compare_reference_catalogs.py
    python src/py/v3/compare_reference_catalogs.py --period 2019-2025 --radii 25,50 --refresh
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import time
import urllib.error
import urllib.request
import zipfile
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Geod, Transformer
from scipy import ndimage
from shapely.geometry import Point, shape
from shapely.ops import transform as shp_transform

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
DOCS = v3lib.report_dir()  # отчёты по версии читаемых слоёв
REFS = _REPO_ROOT / "data" / "refs"
ZAPSIB_GEOJSON = _REPO_ROOT / "supplement" / "data" / "zapsib_boundary.geojson"

SCRIPT_VERSION = "1.2"  # 1.1: правки по ревью 2026-09-30 §4.4 (расстояния, знаменатели, подъядра, nodata);
#                         1.2: статус «у порога» у строк внешнего каталога (решение архитектора 2026-10-07, п. 3)
# Порядок полос растра устойчивости: proto_persistence.BANDS. Импорт proto_persistence инициализирует GEE,
# а этот скрипт работает без сети, поэтому здесь копия; совпадение держит тест по исходному тексту модуля.
PERS_BANDS = ("wmax", "z_med", "n_obs", "n_active_2", "n_active_3", "n_active_4", "clean")
NEAR_THRESHOLD_KM = 15.0  # окно «у порога» вокруг точки внешнего каталога (центры ячеек в 15 км)
# статусы строки внешнего каталога по порогу каталога (поле threshold_status)
STATUS_FOUND = "found"                       # найден (полигон или центроид/пик поля в основном радиусе)
STATUS_NEAR = "near_threshold"               # в окне есть ячейки выше z_min, компонента меньше min_cells
STATUS_BELOW = "below_threshold"             # в окне нет ячеек выше z_min
STATUS_FIELD_IN_WINDOW = "field_component_in_window"  # компонента размера поля в окне, но поле не в радиусе
STATUS_UNOBSERVED = "unobserved"             # в круге нет ячеек с годом покрытия
STATUS_NOT_EVALUATED = "not_evaluated"       # нет растра или порогов в config каталога
STATUS_RU = {STATUS_FOUND: "найден", STATUS_NEAR: "у порога (не найден)", STATUS_BELOW: "ниже порога",
             STATUS_FIELD_IN_WINDOW: "компонента поля в 15 км, поле вне радиуса", STATUS_UNOBSERVED: "не наблюдён слоями",
             STATUS_NOT_EVALUATED: "не оценивался"}
NORILSK = (88.20, 69.35)  # то же положение, что в catalog_build.py
BBOX = {"lon_min": 55.0, "lon_max": 100.0, "lat_min": 48.0, "lat_max": 76.0}
BUFFER_KM = 300.0
DEFAULT_RADII = (25.0, 50.0)
SEC_PER_YEAR = 31_536_000.0  # кг/с → кт/год: умножить на 31,536
UA = "RU-PlumeScan/3 (reference catalogue comparison; contact via repository)"
GEOD = Geod(ellps="WGS84")
# Допуск при сравнении расстояния с радиусом: 1 мм. Это защита от шума плавающей точки в
# геодезическом расчёте (порядка 1e-9 м), а не округление: 25.001 км в радиус 25 км не проходит.
DIST_EPS_KM = 1e-6
# Происхождение: эти поля должны совпадать у всех записей каталога, первые два ещё и с манифестом
# растра устойчивости (ревью 2026-09-30 §4.4: происхождение бралось из первой записи без проверки).
PROVENANCE_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash")
MANIFEST_KEYS = ("params_hash", "algorithm_version")
# Запись каталога без атрибуции: тип источника и основание атрибуции, а не пустое имя
# (attribute.py всегда заполняет object_name, в крайнем случае координатами).
UNATTRIBUTED_TYPES = ("unattributed", None, "")
NO_BASIS = ("none", None, "")

# Пороги сегментации, при которых собран сравниваемый каталог, подставляются из его config;
# здесь — запасные значения на случай отсутствия поля (segment.THRESHOLDS на 2026-09-13).
FALLBACK_ZMIN = {"NO2": 3.0, "SO2": 2.2}

SOURCES = {
    "SO2": {
        "name": "Fioletov et al. 2023 ESSD v2",
        "gas_label": "SO₂",
        "paper_doi": "10.5194/essd-15-75-2023",
        "data_doi": "10.5067/MEASURES/SO2/DATA406",
        "url": "https://so2.gsfc.nasa.gov/kml/Catalogue_SO2_2025.xls",
        "path": REFS / "fioletov2023" / "Catalogue_SO2_2025.xls",
        "license": "CC BY 4.0",
        "unit": "кт/год",
        # period: годы, описанные в публикации; ревизия файла и годы усреднения считаются по файлу
        "declared": {"n_sources": 759, "period": "2005-2021", "publication_year": 2023,
                     "types": {"Power Plant": 477, "Smelter": 74, "Oil and Gas": 102, "Volcano": 106}},
    },
    "NO2": {
        "name": "Beirle et al. 2023 ESSD v2 (NOx)",
        "gas_label": "NOₓ",
        "paper_doi": "10.5194/essd-15-3051-2023",
        "data_doi": "10.26050/WDCC/No_xPointEmissionsV2",
        "url": "https://essd.copernicus.org/articles/15/3051/2023/essd-15-3051-2023-supplement.zip",
        "path": REFS / "beirle2023" / "essd-15-3051-2023-supplement.zip",
        "license": "CC BY 4.0",
        "unit": "кг/с",
        "declared": {"n_sources": 1139, "period": "2018-05..2021-11", "publication_year": 2023,
                     "lat_min": -50.0, "lat_max": 72.0},
    },
}


# --- загрузка внешних каталогов -------------------------------------------------------


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path, refresh: bool = False, offline: bool = False) -> Path:
    """Качает файл в кэш; при наличии кэша и без --refresh сеть не трогается."""
    if dest.exists() and not refresh:
        return dest
    if offline:
        raise FileNotFoundError(f"нет кэша {dest} и запрещён выход в сеть (--offline)")
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as resp:  # noqa: S310 — адреса фиксированы выше
        data = resp.read()
    dest.write_bytes(data)
    return dest


def load_fioletov(path: Path, years: tuple[int, int]) -> dict:
    """Каталог SO₂: лист Catalogue, столбцы y<год> — эмиссия кт/год, s<год> — её погрешность."""
    df = pd.read_excel(path, sheet_name="Catalogue")
    trop = pd.read_excel(path, sheet_name="TROPOMI")
    ycols = [f"y{y}" for y in range(years[0], years[1] + 1) if f"y{y}" in df.columns]
    scols = [f"s{y}" for y in range(years[0], years[1] + 1) if f"s{y}" in df.columns]
    recs = []
    for i, row in df.iterrows():
        vals = [float(row[c]) for c in ycols if not pd.isna(row[c])]
        terr = [float(trop.iloc[i][c]) for c in ycols if not pd.isna(trop.iloc[i][c])]
        errs = [float(row[c]) for c in scols if not pd.isna(row[c])]
        recs.append({
            "ref_id": f"fioletov-{int(row['NUMBER'])}",
            "name": str(row["NAME"]).strip(),
            "lon": float(row["LONGITUDE"]),
            "lat": float(row["LATITUDE"]),
            "type": str(row["TYPE"]).strip(),
            "country": str(row["COUNTRY"]).strip(),
            "emission_kt_yr": round(float(np.mean(vals)), 2) if vals else None,
            "emission_kt_yr_tropomi": round(float(np.mean(terr)), 2) if terr else None,
            "emission_err_kt_yr": round(float(np.mean(errs)), 2) if errs else None,
            # Годы фактического усреднения: столбцы запрошенного периода, в которых есть значение
            # (ревизия файла может нести столбцы без значений для части источников).
            "emission_years": [int(c[1:]) for c in ycols if not pd.isna(row[c])],
            "comment": "" if pd.isna(row.get("COMMENT")) else str(row["COMMENT"]).strip(),
        })
    types = df["TYPE"].value_counts().to_dict()
    return {"records": recs,
            "file_stats": {"n_rows": int(len(df)), "types": {str(k): int(v) for k, v in types.items()},
                           "year_min": int(min(int(c[1:]) for c in df.columns if c.startswith("y2"))),
                           "year_max": int(max(int(c[1:]) for c in df.columns if c.startswith("y2"))),
                           "lat_min": round(float(df["LATITUDE"].min()), 4),
                           "lat_max": round(float(df["LATITUDE"].max()), 4)}}


def load_beirle(path: Path) -> dict:
    """Каталог NOₓ: CSV приложения к статье, E — кг/с за май 2018 — ноябрь 2021."""
    outer = zipfile.ZipFile(path)
    inner = zipfile.ZipFile(io.BytesIO(outer.read("catalog_ESSD.zip")))
    raw = inner.read("catalog_v2.0_total.csv").decode("utf-8")
    header = [ln for ln in raw.splitlines() if ln.startswith("#")]
    df = pd.read_csv(io.StringIO(raw), comment="#")
    recs = []
    for row in df.itertuples():
        plants = "" if pd.isna(row.power_plants) else str(row.power_plants).strip()
        cities = "" if pd.isna(row.cities) else str(row.cities).strip()
        name = plants or cities or f"без имени (ранг {int(row.rank)})"
        recs.append({
            "ref_id": f"beirle-{int(row.rank)}",
            "name": name,
            "lon": float(row.lon),
            "lat": float(row.lat),
            "type": "power_plant" if plants else ("city" if cities else "unnamed"),
            "country": "",
            "emission_kt_yr": round(float(row.E) * SEC_PER_YEAR / 1e6, 2),
            "emission_kg_s": float(row.E),
            "emission_err_kg_s": float(row.err),
            "months_significant": int(row.months_significant),
            "power_plants": plants,
            "cities": cities,
        })
    return {"records": recs,
            "file_stats": {"n_rows": int(len(df)),
                           "lat_min": round(float(df["lat"].min()), 4),
                           "lat_max": round(float(df["lat"].max()), 4),
                           "period_line": next((h for h in header if "time range" in h), "").strip("# ")}}


def verify_declared(gas: str, file_stats: dict) -> dict:
    """Сверка содержимого файла с заявленным в публикации (CLAUDE.md §5.5)."""
    decl = SOURCES[gas]["declared"]
    n_decl, n_file = int(decl["n_sources"]), int(file_stats["n_rows"])
    delta = (n_file - n_decl) / n_decl
    out = {"n_declared": n_decl, "n_file": n_file, "delta_share": round(delta, 4),
           "flag": abs(delta) > 0.05, "escalate": abs(delta) > 0.10, "notes": []}
    if out["flag"]:
        out["notes"].append(f"число источников в файле отличается от статьи на {delta:+.1%}")
    if gas == "SO2" and file_stats.get("year_max"):
        # Три разных периода: публикация описывает одни годы, ревизия файла несёт столбцы других,
        # усредняются только годы запрошенного периода со значениями (они названы в отчёте).
        out["notes"].append(f"публикация {decl['publication_year']} г. описывает {decl['period']}, "
                            f"ревизия файла несёт столбцы годов {file_stats['year_min']}-{file_stats['year_max']}")
    if gas == "NO2":
        # Проверка файла на принадлежность заявленной полосе широт; охват наблюдений по широтам
        # записей не оценивается: каталог содержит только источники, прошедшие его порог.
        inside = decl["lat_min"] <= file_stats["lat_min"] and file_stats["lat_max"] <= decl["lat_max"]
        out["notes"].append(f"заявленная полоса широт {decl['lat_min']:g}…{decl['lat_max']:g}°, широты записей "
                            f"файла {file_stats['lat_min']:g}…{file_stats['lat_max']:g}° "
                            + ("лежат внутри полосы" if inside else "выходят за полосу"))
        if not inside:
            out["flag"] = True
    return out


# --- область расчёта и наш каталог ----------------------------------------------------


def region_shapes() -> tuple[object, object]:
    """Равнина и она же с буфером 300 км (буфер строится в EPSG:6931, как весь расчёт)."""
    geom = shape(json.loads(ZAPSIB_GEOJSON.read_text(encoding="utf-8"))["features"][0]["geometry"])
    to_ease = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
    to_ll = Transformer.from_crs("EPSG:6931", "EPSG:4326", always_xy=True).transform
    domain = shp_transform(to_ll, shp_transform(to_ease, geom).buffer(BUFFER_KM * 1000.0))
    return geom, domain


def position(lon: float, lat: float, zapsib) -> str:
    """То же правило, что в catalog_build.py: равнина / эталон (Норильск) / буфер."""
    if zapsib.contains(Point(lon, lat)):
        return "inside_region"
    if abs(lon - NORILSK[0]) < 1.5 and abs(lat - NORILSK[1]) < 0.8:
        return "external_reference"
    return "buffer"


def in_bbox(lon: float, lat: float) -> bool:
    return (BBOX["lon_min"] <= lon <= BBOX["lon_max"]) and (BBOX["lat_min"] <= lat <= BBOX["lat_max"])


def is_attributed(props: dict) -> bool:
    """Запись атрибутирована, если назначен тип источника или есть основание атрибуции.

    Непустое object_name признаком не является: attribute.py заполняет его всегда, в крайнем
    случае координатами, и доля по имени давала 1.0 (ревью 2026-09-30 §4.4).
    """
    return (props.get("source_type") not in UNATTRIBUTED_TYPES
            or props.get("attribution_basis") not in NO_BASIS)


def catalog_provenance(path: Path, data: dict) -> dict:
    """Единое происхождение всех записей каталога (поля и подъядра) и его config.

    Раньше происхождение бралось из первой записи; записи другой сборки или каталог с чужим
    catalog_hash в config проходили незамеченными. Расхождение останавливает скрипт.
    """
    feats = data.get("features") or []
    if not feats:
        raise SystemExit(f"{path.name}: в каталоге нет записей, сопоставлять нечего")
    values = {k: {f["properties"].get(k) for f in feats} for k in PROVENANCE_KEYS}
    mixed = {k: sorted(str(x) for x in v) for k, v in values.items() if len(v) != 1}
    if mixed:
        raise SystemExit(f"{path.name}: записи каталога несут разное происхождение: {mixed}")
    prov = {k: next(iter(v)) for k, v in values.items()}
    cfg_hash = (data.get("config") or {}).get("catalog_hash")
    if cfg_hash is not None and cfg_hash != prov["catalog_hash"]:
        raise SystemExit(f"{path.name}: catalog_hash в config ({cfg_hash}) не совпадает "
                         f"с записями ({prov['catalog_hash']})")
    first = feats[0]["properties"]
    prov.update({k: first.get(k) for k in ("criterion_version", "build_date")})
    return prov


def check_raster_provenance(raster: Path, meta: dict) -> dict:
    """Манифест растра устойчивости должен нести те же params_hash и algorithm_version, что каталог.

    Иначе зонд по растру и поля относятся к разным сборкам, и замечания к пропускам описывают
    не тот растр. Нет манифеста или расходится: SystemExit (ревью 2026-09-30 §4.4).
    """
    mpath = v3lib.manifest_path(raster)
    if not mpath.exists():
        raise SystemExit(f"нет манифеста {mpath.name}: происхождение растра не сверить с каталогом")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    mismatch = {k: {"raster": manifest.get(k), "catalog": meta.get(k)}
                for k in MANIFEST_KEYS if manifest.get(k) != meta.get(k)}
    if mismatch:
        raise SystemExit(f"{raster.name}: манифест растра расходится с каталогом: {mismatch}")
    return {"file": mpath.name,
            **{k: manifest.get(k) for k in ("layers_version", "params_hash", "algorithm_version",
                                            "build_date")}}


def load_fields(gas: str, period: str) -> tuple[list[dict], list, list[dict], list, dict]:
    """Записи level='field' и level='subcore' нашего каталога, их полигоны в EPSG:6931 и config.

    Возвращает (поля, полигоны полей, подъядра, полигоны подъядер, метаданные каталога).
    Подъядра идут отдельным списком: они дают дополнительный критерий совпадения, но не входят
    в знаменатель полей.
    """
    path = CAT / f"sources_{gas}_{period}.geojson"
    data = json.loads(path.read_text(encoding="utf-8"))
    prov = catalog_provenance(path, data)
    to_ease = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
    fields, polys, subcores, sub_polys = [], [], [], []
    for feat in data["features"]:
        p = feat["properties"]
        if p.get("level") == "field":
            fields.append({k: p.get(k) for k in
                           ("id", "lon", "lat", "peak_lon", "peak_lat", "cells", "area_km2", "wmax_max",
                            "wmax_mean", "z_med_mean", "position", "confidence", "source_type",
                            "attribution_basis", "object_name", "n_years_active", "params_hash",
                            "config_id", "algorithm_version", "criterion_version", "run_id",
                            "build_date")})
            fields[-1]["attributed"] = is_attributed(p)
            polys.append(shp_transform(to_ease, shape(feat["geometry"])))
        elif p.get("level") == "subcore":
            subcores.append({k: p.get(k) for k in
                             ("id", "parent", "lon", "lat", "peak_lon", "peak_lat", "cells", "area_km2",
                              "wmax_max", "position", "object_name")})
            sub_polys.append(shp_transform(to_ease, shape(feat["geometry"])))
    attributed = sum(1 for f in fields if f["attributed"])
    meta = {"file": str(path.relative_to(_REPO_ROOT)).replace("\\", "/"),
            "n_fields": len(fields), "n_subcores": len(subcores), "config": data.get("config", {}),
            "file_sha256": sha256(path), "file_mtime": _mtime(path),
            "attributed_fields": attributed,
            "attributed_share": round(attributed / max(1, len(fields)), 3)}
    meta.update(prov)
    return fields, polys, subcores, sub_polys, meta


def _mtime(path: Path) -> str:
    """Время правки файла — чтобы в отчёте было видно, какая именно сборка сравнивалась."""
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(path.stat().st_mtime))


# --- сопоставление --------------------------------------------------------------------


def dist_km(lon: float, lat: float, lons: np.ndarray, lats: np.ndarray) -> np.ndarray:
    """Геодезическое расстояние WGS84 от точки до массива точек, км."""
    if len(lons) == 0:
        return np.array([])
    _, _, d = GEOD.inv(np.full(len(lons), lon), np.full(len(lats), lat), lons, lats)
    return np.asarray(d) / 1000.0


def within(dist_raw: float | None, radius_km: float) -> bool:
    """Расстояние в радиусе: сравнивается неокруглённое значение с допуском 1 мм (DIST_EPS_KM).

    Округление до 0.1 км перед сравнением пропускало 25.049 км как 25.0 (ревью 2026-09-30 §4.4).
    """
    return dist_raw is not None and dist_raw <= radius_km + DIST_EPS_KM


def _nearest(lon: float, lat: float, recs: list[dict]) -> tuple[int, float, float, float] | None:
    """Ближайшая запись по центроиду или пику: (индекс, до центроида, до пика, минимум), км.

    Расстояния не округлены; у записи без пика (peak_lon/peak_lat = None) пик равен центроиду.
    """
    if not recs:
        return None
    c_lon = np.array([r["lon"] for r in recs], dtype=float)
    c_lat = np.array([r["lat"] for r in recs], dtype=float)
    p_lon = np.array([r["peak_lon"] if r.get("peak_lon") is not None else r["lon"] for r in recs], dtype=float)
    p_lat = np.array([r["peak_lat"] if r.get("peak_lat") is not None else r["lat"] for r in recs], dtype=float)
    dc = dist_km(lon, lat, c_lon, c_lat)
    dp = dist_km(lon, lat, p_lon, p_lat)
    dmin = np.minimum(dc, dp)
    k = int(np.argmin(dmin))
    return k, float(dc[k]), float(dp[k]), float(dmin[k])


def match_sources(refs: list[dict], fields: list[dict], polys: list, radii: tuple[float, ...],
                  subcores: list[dict] = (), sub_polys: list = ()) -> None:
    """Для каждого внешнего источника: ближайшее наше поле (центроид или пик), радиусы, полигон.

    Подъядра дают дополнительный критерий `match_{R}km_subcores` (центроид или пик подъядра
    в радиусе либо точка внутри полигона подъядра); он объединяется с полевым по ИЛИ, так что
    источник считается один раз.
    """
    to_ease = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
    subcores = list(subcores)
    for rec in refs:
        hit = _nearest(rec["lon"], rec["lat"], fields)
        d_raw = None
        if hit is None:
            rec["nearest"] = None
            rec["dist_km"] = None
        else:
            k, dc_k, dp_k, d_raw = hit
            rec["nearest"] = {"id": fields[k]["id"], "object_name": fields[k].get("object_name"),
                              "position": fields[k].get("position"), "wmax_max": fields[k].get("wmax_max"),
                              "cells": fields[k].get("cells"),
                              "by": "peak" if dp_k <= dc_k else "centroid",
                              "dist_centroid_km": round(dc_k, 1),
                              "dist_peak_km": round(dp_k, 1)}
            rec["dist_km"] = round(d_raw, 1)  # округление только для вывода
        for r in radii:
            rec[f"match_{r:g}km"] = within(d_raw, r)
        # Принадлежность полигону: у поля площадью в тысячи ячеек центроид уезжает от точки
        # источника на десятки километров, и радиус вокруг центроида её теряет.
        pt = Point(*to_ease(rec["lon"], rec["lat"]))
        inside = next((fields[i]["id"] for i, g in enumerate(polys) if g.contains(pt)), None)
        rec["inside_field"] = inside
        rec["match_polygon"] = inside is not None
        rec["match_any"] = rec["match_polygon"] or rec[f"match_{radii[0]:g}km"]
        rec["dist_to_field_km"] = round(min(g.distance(pt) for g in polys) / 1000.0, 1) if polys else None
        # Подъядра: дополнительный критерий, знаменатель источников не меняется.
        hit_s = _nearest(rec["lon"], rec["lat"], subcores)
        ds_raw = None
        if hit_s is None:
            rec["nearest_subcore"] = None
        else:
            k, dc_k, dp_k, ds_raw = hit_s
            rec["nearest_subcore"] = {"id": subcores[k]["id"], "parent": subcores[k].get("parent"),
                                      "object_name": subcores[k].get("object_name"),
                                      "by": "peak" if dp_k <= dc_k else "centroid",
                                      "dist_km": round(ds_raw, 1)}
        rec["inside_subcore"] = next((subcores[i]["id"] for i, g in enumerate(sub_polys) if g.contains(pt)),
                                     None)
        for r in radii:
            rec[f"match_subcore_dist_{r:g}km"] = within(ds_raw, r)
            rec[f"match_subcore_{r:g}km"] = rec[f"match_subcore_dist_{r:g}km"] or rec["inside_subcore"] is not None
            rec[f"match_{r:g}km_subcores"] = rec[f"match_{r:g}km"] or rec[f"match_subcore_{r:g}km"]


def match_fields(fields: list[dict], polys: list, refs: list[dict], radii: tuple[float, ...],
                 subcores: list[dict] = (), sub_polys: list = ()) -> None:
    """Обратное сопоставление: для каждого нашего поля ближайший внешний источник.

    Подъядра в список полей не добавляются (знаменатель полей не растёт): поле получает отдельный
    флаг `matched_with_subcores`, если внешний источник лежит в радиусе от центроида или пика
    его подъядра либо внутри полигона подъядра.
    """
    to_ease = Transformer.from_crs("EPSG:4326", "EPSG:6931", always_xy=True).transform
    r_lon = np.array([r["lon"] for r in refs], dtype=float)
    r_lat = np.array([r["lat"] for r in refs], dtype=float)
    r_pts = [Point(*to_ease(r["lon"], r["lat"])) for r in refs]
    r0 = radii[0]

    def nearest_ref(rec: dict) -> tuple[int, float] | None:
        """Индекс ближайшего источника и неокруглённое расстояние от центроида или пика, км."""
        if len(refs) == 0:
            return None
        d_c = dist_km(rec["lon"], rec["lat"], r_lon, r_lat)
        d_p = dist_km(rec.get("peak_lon") or rec["lon"], rec.get("peak_lat") or rec["lat"], r_lon, r_lat)
        dmin = np.minimum(d_c, d_p)
        k = int(np.argmin(dmin))
        return k, float(dmin[k])

    # Подъядра сворачиваются к родительскому полю: лучшее расстояние и принадлежность полигону.
    sub_best: dict[str, float] = {}
    sub_inside: set[str] = set()
    for s, poly in zip(list(subcores), list(sub_polys), strict=True):
        hit = nearest_ref(s)
        if hit is not None and (s["parent"] not in sub_best or hit[1] < sub_best[s["parent"]]):
            sub_best[s["parent"]] = hit[1]
        if any(poly.contains(p) for p in r_pts):
            sub_inside.add(s["parent"])

    for f, poly in zip(fields, polys, strict=True):
        hit = nearest_ref(f)
        d_raw = None
        if hit is None:
            f["ref_dist_km"] = None
            f["ref_nearest"] = None
        else:
            k, d_raw = hit
            f["ref_dist_km"] = round(d_raw, 1)  # округление только для вывода
            f["ref_nearest"] = {"ref_id": refs[k]["ref_id"], "name": refs[k]["name"],
                                "emission_kt_yr": refs[k]["emission_kt_yr"]}
        for r in radii:
            f[f"match_{r:g}km"] = within(d_raw, r)
        f["match_polygon"] = any(poly.contains(p) for p in r_pts)
        f["matched"] = f["match_polygon"] or f[f"match_{r0:g}km"]
        d_sub = sub_best.get(f["id"])
        f["ref_dist_subcore_km"] = round(d_sub, 1) if d_sub is not None else None
        f["matched_with_subcores"] = f["matched"] or within(d_sub, r0) or f["id"] in sub_inside


# --- зонд по растру устойчивости ------------------------------------------------------


def normalise_nodata(band: np.ndarray, nodata: float | None) -> np.ndarray:
    """Полоса растра как float с пропуском NaN: ±inf и объявленное nodata приводятся к NaN.

    Полоса clean растров устойчивости хранит замаскированные ячейки как -inf без nodata; nanmean
    их не отбрасывает, и в JSON попадало -Infinity (ревью 2026-09-30 §4.4). Приведение делается
    один раз при чтении, до любых агрегаций.
    """
    arr = np.asarray(band, dtype=float).copy()
    arr[~np.isfinite(arr)] = np.nan
    if nodata is not None and math.isfinite(nodata):
        arr[arr == nodata] = np.nan
    return arr


def _finite_or_none(value: float | None, digits: int) -> float | None:
    """Округлённое число для JSON или None: NaN и ±inf до файла не доходят (allow_nan=False)."""
    if value is None or not math.isfinite(float(value)):
        return None
    return round(float(value), digits)


def window_threshold_status(wmax: np.ndarray, row: float, col: float, radius_cells: float, z_min: float,
                            min_cells: int, labels: np.ndarray | None = None,
                            sizes: np.ndarray | None = None) -> dict:
    """Статус по порогу в окне вокруг точки (чистая функция).

    wmax: полоса wmax (NaN = нет данных); row, col: дробные строка и столбец точки в сетке растра;
    окно: ячейки, центры которых не дальше radius_cells от точки. Ячейки «выше порога»: wmax >= z_min.
    Компоненты 8-связные по всему растру (как segment.segment): у компоненты, задевающей окно, считается
    полный размер, поэтому край крупного поля в окне не выглядит мелким пятном. labels и sizes можно
    передать заранее (метки и размеры компонент), иначе они считаются здесь.

    Возвращает status (near_threshold, below_threshold, field_component_in_window), window_cells (ячеек
    окна в растре), cells_above (ячеек окна выше порога), component_cells (наибольшая компонента с ячейкой
    в окне), wmax_max (наибольший wmax в окне, None если данных нет).
    """
    if labels is None or sizes is None:
        labels, sizes = threshold_components(wmax, z_min)
    nr, nc = wmax.shape
    rad = int(math.ceil(radius_cells))
    r0, r1 = max(0, int(math.floor(row)) - rad), min(nr, int(math.floor(row)) + rad + 1)
    c0, c1 = max(0, int(math.floor(col)) - rad), min(nc, int(math.floor(col)) + rad + 1)
    if r0 >= r1 or c0 >= c1:
        return {"status": STATUS_BELOW, "window_cells": 0, "cells_above": 0, "component_cells": 0, "wmax_max": None}
    rr, cc = np.ogrid[r0:r1, c0:c1]
    inside = ((rr + 0.5 - row) ** 2 + (cc + 0.5 - col) ** 2) <= radius_cells ** 2 + 1e-9
    w = wmax[r0:r1, c0:c1]
    lab = labels[r0:r1, c0:c1]
    valid = inside & np.isfinite(w)
    with np.errstate(invalid="ignore"):
        above = valid & (w >= z_min)
    comp_ids = np.unique(lab[above])
    comp_ids = comp_ids[comp_ids > 0]
    comp = int(max((int(sizes[i]) for i in comp_ids), default=0))
    out = {"window_cells": int(inside.sum()), "cells_above": int(above.sum()), "component_cells": comp,
           "wmax_max": _finite_or_none(np.max(w[valid]), 2) if valid.any() else None}
    if not above.any():
        out["status"] = STATUS_BELOW
    elif comp >= min_cells:
        out["status"] = STATUS_FIELD_IN_WINDOW
    else:
        out["status"] = STATUS_NEAR
    return out


def threshold_components(wmax: np.ndarray, z_min: float) -> tuple[np.ndarray, np.ndarray]:
    """8-связные компоненты ячеек wmax >= z_min по всему растру: метки и размеры (sizes[0] = 0)."""
    with np.errstate(invalid="ignore"):
        hit = np.isfinite(wmax) & (wmax >= z_min)
    labels, n = ndimage.label(hit, structure=np.ones((3, 3), int))
    sizes = np.bincount(labels.ravel(), minlength=n + 1)
    sizes[0] = 0
    return labels, sizes


class RasterProbe:
    """Что у нас в точке: максимум wmax, число лет с покрытием и доля чистых ячеек в радиусе."""

    def __init__(self, path: Path) -> None:
        iw, io, ic = (PERS_BANDS.index(b) for b in ("wmax", "n_obs", "clean"))
        with rasterio.open(path) as ds:
            if ds.count != len(PERS_BANDS):
                raise SystemExit(f"{path.name}: полос {ds.count}, ожидается {len(PERS_BANDS)} ({', '.join(PERS_BANDS)})")
            self.wmax = normalise_nodata(ds.read(iw + 1), ds.nodatavals[iw])
            self.n_obs = normalise_nodata(ds.read(io + 1), ds.nodatavals[io])
            self.clean = normalise_nodata(ds.read(ic + 1), ds.nodatavals[ic])
            self.transform = ds.transform
            self.bounds = ds.bounds
            self.res = float(ds.res[0])
            self.to_grid = Transformer.from_crs("EPSG:4326", ds.crs, always_xy=True).transform
        self._components: dict[float, tuple[np.ndarray, np.ndarray]] = {}

    def threshold_window(self, lon: float, lat: float, z_min: float, min_cells: int,
                         radius_km: float = NEAR_THRESHOLD_KM) -> dict:
        """Статус по порогу в окне radius_km вокруг точки (window_threshold_status на этом растре)."""
        x, y = self.to_grid(lon, lat)
        col = (x - self.transform.c) / self.transform.a
        row = (y - self.transform.f) / self.transform.e
        if z_min not in self._components:
            self._components[z_min] = threshold_components(self.wmax, z_min)
        labels, sizes = self._components[z_min]
        out = window_threshold_status(self.wmax, row, col, radius_km * 1000.0 / self.res, z_min, min_cells,
                                      labels, sizes)
        out.update({"radius_km": radius_km, "z_min": z_min, "min_cells": min_cells})
        return out

    def probe(self, lon: float, lat: float, radius_km: float, min_years: int = 2) -> dict:
        """Сводка круга радиуса radius_km вокруг точки; min_years: критерий «активен в ≥ N годах».

        `coverage_share` (доля ячеек круга с wmax) и `cells_min_years` (ячеек с покрытием не меньше
        min_years лет) отличают частичное покрытие от его отсутствия: n_obs > 0 в одной ячейке
        ещё не означает, что двухлетний критерий был выполним.
        """
        x, y = self.to_grid(lon, lat)
        if not (self.bounds.left <= x <= self.bounds.right and self.bounds.bottom <= y <= self.bounds.top):
            return {"covered": False}
        col = (x - self.transform.c) / self.transform.a
        row = (y - self.transform.f) / self.transform.e
        # круг: центры ячеек не дальше radius_km от точки (дробный радиус в ячейках); вверх округляется только
        # рамка чтения. До 2026-10-11 целый радиус ceil(25000 / 2750) = 10 ячеек шёл и в маску, и круг был
        # 27,5 км вместо 25 (ревью Астры 2026-10-10, P2 №15); правило круга то же, что у window_threshold_status
        rad_cells = radius_km * 1000.0 / self.res
        rad = int(math.ceil(rad_cells))
        r0, r1 = max(0, int(row) - rad), min(self.wmax.shape[0], int(row) + rad + 1)
        c0, c1 = max(0, int(col) - rad), min(self.wmax.shape[1], int(col) + rad + 1)
        rr, cc = np.ogrid[r0:r1, c0:c1]
        inside = ((rr + 0.5 - row) ** 2 + (cc + 0.5 - col) ** 2) <= rad_cells ** 2 + 1e-9
        w = self.wmax[r0:r1, c0:c1][inside]
        n = self.n_obs[r0:r1, c0:c1][inside]
        c = self.clean[r0:r1, c0:c1][inside]
        valid, n_valid, c_valid = np.isfinite(w), np.isfinite(n), np.isfinite(c)
        n_cells = int(inside.sum())
        return {"covered": True,
                "cells_in_radius": n_cells,
                "cells_with_wmax": int(valid.sum()),
                "coverage_share": _finite_or_none(valid.sum() / n_cells, 2) if n_cells else None,
                "cells_min_years": int((n[n_valid] >= min_years).sum()),
                "wmax_max": _finite_or_none(np.max(w[valid]), 2) if valid.any() else None,
                "n_obs_max": _finite_or_none(np.max(n[n_valid]), 1) if n_valid.any() else None,
                "clean_share": _finite_or_none(np.mean(c[c_valid]), 2) if c_valid.any() else None}


def miss_note(rec: dict, probe: dict, z_min: float, q1: float, min_years: int = 2,
              r0: float = DEFAULT_RADII[0]) -> str:
    """Короткое факт-основанное замечание к пропуску; интерпретация в отчёте, не здесь."""
    if str(rec.get("type", "")).lower().startswith("volcano"):
        return "вулкан, не наш тип источника"
    if rec.get(f"match_subcore_{r0:g}km"):
        sub = rec.get("nearest_subcore") or {}
        how = "точка внутри" if rec.get("inside_subcore") else f"центроид/пик в {fmt(sub.get('dist_km'), 1)} км"
        return (f"найден по критерию с подъядрами: подъядро {rec.get('inside_subcore') or sub.get('id')} "
                f"({how}); по полевому критерию пропуск, центроид/пик поля {rec['nearest']['id']} в "
                f"{rec['dist_km']:g} км")
    if rec.get("inside_field"):
        return (f"точка внутри нашего поля {rec['inside_field']}, но его центроид/пик в "
                f"{rec['dist_km']:g} км: промах геометрии сопоставления, не пропуск")
    if probe.get("raster") == "missing":
        return "растр устойчивости недоступен (прогон без растров): зонд не выполнялся"
    if not probe.get("covered"):
        return "точка вне растра расчёта"
    if probe.get("n_obs_max") in (None, 0) or probe.get("wmax_max") is None:
        return f"не наблюдён слоями: лет с покрытием {fmt(probe.get('n_obs_max'), 0)}"
    # Частичное покрытие круга: n_obs > 0 в одной ячейке не доказывает, что критерий был выполним.
    cover = ""
    if probe.get("coverage_share") is not None and probe["coverage_share"] < 0.5:
        cover = (f"покрыто {probe['cells_with_wmax']} из {probe['cells_in_radius']} ячеек круга "
                 f"({probe['coverage_share']:.0%}); ")
    if probe.get("cells_min_years") == 0:
        return cover + (f"ни одной ячейки с покрытием ≥ {min_years} лет: критерий «активен в ≥ {min_years} "
                        f"годах» невыполним")
    if probe["wmax_max"] >= z_min:
        return cover + (f"ячейки выше порога рядом есть (wmax до {probe['wmax_max']:g} при пороге {z_min:g}), "
                        f"но поля нет: край ближайшего в {fmt(rec.get('dist_to_field_km'), 1)} км, ядро меньше "
                        f"минимального либо снято маской чистых ячеек")
    if rec.get("emission_kt_yr") is not None and rec["emission_kt_yr"] <= q1:
        return cover + f"слабый источник (нижний квартиль) и wmax {probe['wmax_max']:g} < {z_min:g}"
    return cover + f"wmax {probe['wmax_max']:g} < порога {z_min:g}"


# --- метрики --------------------------------------------------------------------------


def quartile_strata(values: list[float]) -> tuple[list[float], list[str]]:
    """Границы квартилей эмиссии и подписи страт (считаются по подвыборке области)."""
    arr = np.array([v for v in values if v is not None], dtype=float)
    if len(arr) < 4:
        return [], ["Q1-Q4 (выборка мала для квартилей)"]
    edges = [float(np.quantile(arr, q)) for q in (0.25, 0.5, 0.75)]
    labels = [f"Q1 ≤ {edges[0]:.3g}", f"Q2 {edges[0]:.3g}-{edges[1]:.3g}",
              f"Q3 {edges[1]:.3g}-{edges[2]:.3g}", f"Q4 > {edges[2]:.3g}"]
    return edges, labels


def stratum_of(value: float | None, edges: list[float]) -> int:
    if value is None or not edges:
        return 0
    return int(np.searchsorted(np.array(edges), value, side="right"))


def recall_row(sub: list[dict], group: str, radii: tuple[float, ...],
               domain_sub: list[dict] | None = None) -> dict:
    """Одна строка таблицы recall на два знаменателя.

    `sub`: наблюдённые слоями источники группы (знаменатель `n`, числители `hit_*`);
    `domain_sub`: все источники группы в объявленной области (знаменатель `n_domain`, числители
    `hit_*_domain`; по умолчанию равен `sub`). Для каждого радиуса отдельно даётся критерий
    с подъядрами (`hit_{R}km_subcores`): источник считается один раз, как бы он ни был найден.
    """
    domain_sub = sub if domain_sub is None else domain_sub
    n, n_dom = len(sub), len(domain_sub)
    vals = [r["emission_kt_yr"] for r in domain_sub if r["emission_kt_yr"] is not None]
    row = {"group": group, "n": n, "n_domain": n_dom, "n_unobserved": n_dom - n,
           "emission_median_kt_yr": round(float(np.median(vals)), 2) if vals else None}
    keys = ["polygon", "any"] + [f"{r:g}km" for r in radii] + [f"{r:g}km_subcores" for r in radii]
    for key in keys:
        hit = sum(1 for s in sub if s[f"match_{key}"])
        hit_dom = sum(1 for s in domain_sub if s[f"match_{key}"])
        row[f"hit_{key}"] = hit
        row[f"recall_{key}"] = round(hit / max(1, n), 3)
        row[f"hit_{key}_domain"] = hit_dom
        row[f"recall_{key}_domain"] = round(hit_dom / max(1, n_dom), 3)
    # «у порога»: отдельная строка, в найденные не входит (статус ставится только ненайденным)
    near = sum(1 for s in sub if s.get("threshold_status") == STATUS_NEAR)
    near_dom = sum(1 for s in domain_sub if s.get("threshold_status") == STATUS_NEAR)
    row["near_threshold"] = near
    row["near_threshold_share"] = round(near / max(1, n), 3)
    row["near_threshold_domain"] = near_dom
    row["near_threshold_share_domain"] = round(near_dom / max(1, n_dom), 3)
    return row


def recall_table(recs: list[dict], key: str, order: list[str], radii: tuple[float, ...],
                 domain_recs: list[dict] | None = None) -> list[dict]:
    """Recall по группам: доля внешних источников, у которых нашлось наше поле (оба знаменателя)."""
    domain_recs = recs if domain_recs is None else domain_recs
    return [recall_row([r for r in recs if r[key] == g], g, radii, [r for r in domain_recs if r[key] == g])
            for g in order if any(r[key] == g for r in domain_recs)]


# --- отчёт ----------------------------------------------------------------------------


def fmt(value, digits: int = 1, dash: str = "-") -> str:
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return dash
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def _both(row: dict, key: str) -> str:
    """«k (доля)» на два знаменателя: по наблюдённым источникам и по всем источникам области.

    Если знаменатели совпадают (в группе нет ненаблюдённых), печатается одна доля; если числители
    различаются (найден и ненаблюдённый источник, возможно на контрольном радиусе), оба числа.
    """
    hit, rec = row[f"hit_{key}"], row[f"recall_{key}"]
    hit_d, rec_d = row[f"hit_{key}_domain"], row[f"recall_{key}_domain"]
    if row["n"] == row["n_domain"]:
        return f"{hit} ({rec:.0%})"
    if hit == hit_d:
        return f"{hit} ({rec:.0%} / {rec_d:.0%})"
    return f"{hit} ({rec:.0%}) / {hit_d} ({rec_d:.0%})"


def _summary_lines(result: dict, radii: tuple[float, ...]) -> list[str]:
    """Свод чисел по каждому газу. Только факты: статус H10 присваивает архитектор."""
    r0 = radii[0]
    k0 = f"{r0:g}km"
    out = []
    for gas, g in result["gases"].items():
        if g["status"] != "ok":
            out.append(f"* **{gas}**: внешний каталог недоступен: {g['error']}")
            continue
        t = g["recall_total"]
        top = g["recall_by_power"][-1] if g["recall_by_power"] else None
        top_txt = (f"в верхнем квартиле мощности {top['hit_any']} из {top['n']} наблюдённых "
                   f"({top['recall_any']:.0%}; из {top['n_domain']} в области {top['recall_any_domain']:.0%})"
                   if top else "верхний квартиль не выделен")
        out.append(
            f"* **{gas}** ({SOURCES[gas]['name']}): в области {t['n_domain']} источников, из них "
            f"наблюдено нашими слоями {t['n']}. Найдено {t['hit_any']}: {t['recall_any']:.0%} от наблюдённых, "
            f"{t['recall_any_domain']:.0%} от всех в области; {top_txt}. По строгому критерию «центроид или "
            f"пик поля в {r0:g} км» {t[f'hit_{k0}']} ({t[f'recall_{k0}']:.0%} / {t[f'recall_{k0}_domain']:.0%}), "
            f"с подъядрами {t[f'hit_{k0}_subcores']} ({t[f'recall_{k0}_subcores']:.0%} / "
            f"{t[f'recall_{k0}_subcores_domain']:.0%}). "
            f"Пропусков по строгому критерию {len(g['misses'])} из {t['n']} наблюдённых, из них внутри контура "
            f"нашего поля {g['misses_inside_field']}, найдены через подъядра {g['misses_via_subcores']}. "
            f"Наших полей без пространственного соответствия в внешнем каталоге "
            f"{g['ours_unmatched_total']} из {g['ours']['n_fields']} "
            f"(с учётом подъядер {g['ours_unmatched_with_subcores_total']}).")
        if (g.get("near_threshold_rule") or {}).get("evaluated"):
            names = ", ".join(r["name"] for r in g["near_threshold_refs"]) or "нет"
            out.append(f"* **{gas}, у порога** (отдельная строка, в найденные не входит): {t['near_threshold']} из "
                       f"{t['n']} наблюдённых ({t['near_threshold_share']:.0%}): {names}.")
        else:
            out.append(f"* **{gas}, у порога:** статус не оценивался (нет растра устойчивости или порогов в config).")
    out.append("")
    out.append("Доли в скобках: от наблюдённых источников / от всех источников области (см. §1 и §3, п. 8). "
               "Числа выше: состояние каталога на момент прогона (см. §1). Статус H10 "
               "в `ASSUMPTIONS_v3.md` присваивает архитектор; здесь только измерение.")
    return out


def _near(row: dict) -> str:
    """«k (доля)» источников у порога (не найдены) на два знаменателя, как _both."""
    k, s = row.get("near_threshold", 0), row.get("near_threshold_share", 0.0)
    k_d, s_d = row.get("near_threshold_domain", 0), row.get("near_threshold_share_domain", 0.0)
    if row["n"] == row["n_domain"]:
        return f"{k} ({s:.0%})"
    if k == k_d:
        return f"{k} ({s:.0%} / {s_d:.0%})"
    return f"{k} ({s:.0%}) / {k_d} ({s_d:.0%})"


def _recall_cells(row: dict, radii: tuple[float, ...]) -> list[str]:
    """Ячейки одной строки таблицы recall: n (наблюдено / в области), медиана, критерии «k (доля)».

    Колонка «у порога» идёт сразу за «найден» и в него не входит: это источники без поля, у которых
    в 15 км есть ячейки выше порога каталога, но связная область меньше минимального размера поля.
    """
    n_txt = str(row["n"]) if row["n"] == row["n_domain"] else f"{row['n']} / {row['n_domain']}"
    cells = [row["group"], n_txt, fmt(row["emission_median_kt_yr"], 1),
             f"**{_both(row, 'any')}**", _near(row), _both(row, "polygon")]
    cells += [_both(row, f"{r:g}km") for r in radii]
    cells += [_both(row, f"{radii[0]:g}km_subcores")]
    return cells


def _near_threshold_lines(g: dict, r0: float) -> list[str]:
    """Подраздел о статусе по порогу: правило, отдельная строка «у порога», перечень таких источников."""
    rule = g["near_threshold_rule"]
    tot = g["recall_total"]
    out = ["### Статус по порогу каталога (строка «у порога»)", ""]
    if not rule["evaluated"]:
        why = ("нет файла растра устойчивости (прогон без растров)" if not g["raster_present"]
               else "в config каталога нет z_min или min_cells")
        out += [f"**Статус «у порога» не оценивался:** {why}. Сопоставление выполнено прежним способом"
                + ("; наблюдённость слоями не оценивалась, все источники области стоят в знаменателе наблюдённых."
                   if not g["raster_present"] else "."), ""]
        return out
    out += [f"Источник «у порога»: не найден (нет точки в полигоне и центроида или пика поля в {r0:g} км), но в "
            f"окне {rule['window_km']:g} км вокруг точки (центры ячеек растра устойчивости, EPSG:6931, 2750 м) есть "
            f"ячейки с wmax не ниже z_min = {rule['z_min']:g}, а наибольшая 8-связная компонента таких ячеек (по "
            f"всему растру, с ячейкой в окне) меньше min_cells = {rule['min_cells']}. Пороги из config каталога. "
            "Это свойство строки внешнего каталога, не запись нашего каталога: в найденные не входит и показан "
            "отдельной строкой.", ""]
    out += md_table(["", "наблюдённых", "доля от наблюдённых", "в области", "доля от всех в области"],
                    [["найден", str(tot["hit_any"]), f"{tot['recall_any']:.0%}", str(tot["hit_any_domain"]),
                      f"{tot['recall_any_domain']:.0%}"],
                     ["у порога (не найден)", str(tot["near_threshold"]), f"{tot['near_threshold_share']:.0%}",
                      str(tot["near_threshold_domain"]), f"{tot['near_threshold_share_domain']:.0%}"]])
    out += ["", "Все статусы строк внешнего каталога:", ""]
    out += md_table(["статус", "наблюдённых", "в области"],
                    [[STATUS_RU[s], str(c["observed"]), str(c["domain"])]
                     for s, c in g["threshold_status_counts"].items() if c["domain"]])
    out += [""]
    if g["near_threshold_refs"]:
        out += md_table(["источник у порога", "эмиссия, кт/год", "класс", "положение",
                         f"ячеек выше порога в {rule['window_km']:g} км", "компонента, ячеек",
                         f"wmax макс. в {rule['window_km']:g} км", "ближайшее поле, км"],
                        [[f"{r['name']} ({r['lat']:.2f}° с.ш., {r['lon']:.2f}° в.д.)", fmt(r["emission_kt_yr"], 1),
                          r["stratum"], r["position"], str(r["window"]["cells_above"]),
                          str(r["window"]["component_cells"]), fmt(r["window"]["wmax_max"], 2),
                          f"{fmt(r['dist_km'], 1)} ({r['nearest_field']})"] for r in g["near_threshold_refs"]])
        out += [""]
    return out


def md_table(header: list[str], rows: list[list[str]]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    out += ["| " + " | ".join(rows_i) + " |" for rows_i in rows]
    return out


def _reference_periods(gas: str, g: dict) -> tuple[str, str, str]:
    """Три разных периода внешнего каталога: публикация, ревизия файла, годы фактического усреднения."""
    ref = g["reference"]
    decl, fs = ref["declared"], ref["file_stats"]
    publication = f"{decl['publication_year']} г., описывает {decl['period']}"
    if gas == "SO2":
        revision = f"`{Path(ref['cache']).name}`, столбцы годов {fs['year_min']}-{fs['year_max']}"
    else:
        revision = f"`{Path(ref['cache']).name}` (приложение к статье), {fs.get('period_line') or decl['period']}"
    return publication, revision, ref["averaging"]


def build_markdown(result: dict, radii: tuple[float, ...]) -> str:
    r0, r1 = radii[0], radii[-1]
    k0 = f"{r0:g}km"
    lines = [
        "# Сопоставление с внешними каталогами годовых эмиссий (H10)",
        "",
        f"**Дата прогона:** {result['run_date']}  ",
        f"**Скрипт:** `src/py/v3/compare_reference_catalogs.py` v{result['script_version']}  ",
        f"**Команда:** `python src/py/v3/compare_reference_catalogs.py --period {result['period']} "
        f"--radii {','.join(f'{r:g}' for r in radii)}`  ",
        "**Гипотеза:** H10 «крупные источники внешних каталогов годовых эмиссий присутствуют "
        "в нашем каталоге» (`ASSUMPTIONS_v3.md`).",
        "",
        "**Оговорка о базе сравнения (CLAUDE.md §3.1, DNA §2.1).** Внешний каталог: референс, "
        "не истина. Ни Fioletov, ни Beirle не являются наземными измерениями: это спутниковые "
        "оценки со своим порогом обнаружения, своим окном осреднения и своей моделью переноса. "
        "Несовпадение означает расхождение двух списков, а не ошибку одного из них. "
        "Метрика ниже названа recall условно: знаменатель не множество реальных источников, "
        "а множество строк внешнего каталога в нашей области. Здесь полный каталог "
        f"{result['period']} сопоставлен с более ранним референсом; анализ на общем периоде "
        "наблюдений отдельно не выполнялся.",
        "",
        "---",
        "",
        "## 0. Короткий свод",
        "",
    ]
    lines += _summary_lines(result, radii)
    lines += [
        "",
        "---",
        "",
        "## 1. Что с чем сравнивается",
        "",
    ]
    head = ["газ", "внешний каталог", "строк в файле", "в области", "наблюдено слоями",
            "публикация", "ревизия файла", "годы усреднения", "единицы", "лицензия"]
    rows = []
    for gas in result["gases"]:
        g = result["gases"][gas]
        if g["status"] != "ok":
            rows.append([gas, SOURCES[gas]["name"]] + [fmt(None)] * 6 + [SOURCES[gas]["unit"],
                         SOURCES[gas]["license"]])
            continue
        publication, revision, averaging = _reference_periods(gas, g)
        rows.append([gas, g["reference"]["name"], str(g["reference"]["file_stats"]["n_rows"]),
                     str(g["n_refs_domain"]), str(g["n_refs_scored"]), publication, revision, averaging,
                     SOURCES[gas]["unit"], SOURCES[gas]["license"]])
    lines += md_table(head, rows)
    lines += ["",
              "«Публикация»: год статьи и годы, которые она описывает; «ревизия файла»: что лежит в "
              "скачанном файле; «годы усреднения»: по каким годам усреднена эмиссия для классов мощности "
              "в этом отчёте. Это три разных периода, и ни один из них не совпадает с нашим рядом целиком.",
              "", "Наш каталог:", ""]
    head = ["газ", "файл", "полей", "подъядер", "атрибутировано", "config_id", "algorithm_version",
            "criterion_version", "params_hash", "манифест растра"]
    rows = []
    for gas in result["gases"]:
        g = result["gases"][gas]
        if g["status"] != "ok":
            continue
        m = g["ours"]
        rm = m.get("raster_manifest") or {}
        rows.append([gas, f"`{m['file']}`", str(m["n_fields"]), str(m.get("n_subcores")),
                     f"{m['attributed_fields']} ({m['attributed_share']:.0%})", str(m.get("config_id")),
                     str(m.get("algorithm_version")), str(m.get("criterion_version")),
                     f"`{str(m.get('params_hash'))[:8]}`",
                     f"`{rm.get('file')}`: params_hash `{str(rm.get('params_hash'))[:8]}`, "
                     f"версия {rm.get('algorithm_version')}"])
    lines += md_table(head, rows)
    lines += ["",
              "Происхождение проверено: все записи каталога (поля и подъядра) несут одни params_hash, "
              "config_id, algorithm_version и catalog_hash, манифест растра устойчивости совпадает "
              "с каталогом по params_hash и algorithm_version; иначе скрипт останавливается. "
              "«Атрибутировано»: полей с назначенным типом источника или основанием атрибуции "
              "(непустое имя признаком не является, его получают все поля).",
              "",
              f"Область: равнина `supplement/data/zapsib_boundary.geojson` плюс буфер {BUFFER_KM:g} км "
              f"(строится в EPSG:6931); предварительный отсев по рамке "
              f"{BBOX['lon_min']:g}-{BBOX['lon_max']:g}° в.д., {BBOX['lat_min']:g}-{BBOX['lat_max']:g}° с.ш. "
              f"Совпадением считается наше поле, у которого центроид или пик лежит в радиусе "
              f"{r0:g} км от точки внешнего каталога (контрольный радиус {r1:g} км). "
              "Расстояние геодезическое (WGS84); с радиусом сравнивается неокруглённое расстояние, "
              "в таблицах оно округлено до 0.1 км.",
              "",
              "Отдельная колонка «полигон»: точка внешнего каталога внутри полигона нашего поля. "
              "Она нужна потому, что у крупного поля (Кузбасс, Экибастуз: тысячи ячеек) центроид "
              "и пик отстоят от конкретной трубы на десятки километров: радиус вокруг центроида "
              "объявляет такой источник пропущенным, хотя он лежит внутри нашего контура. "
              "Обе метрики смещены в разные стороны: радиус вокруг центроида строг к крупным полям, "
              "принадлежность полигону щедра к ним же (внутри поля площадью в десятки тысяч км² "
              "совпадение означает район, а не трубу). Колонка «найден»: объединение двух, "
              "точка внутри полигона ИЛИ центроид/пик в основном радиусе.",
              "",
              f"Колонка «≤ {r0:g} км с подъядрами»: к полевому критерию добавлен критерий по подъядрам "
              "(level=subcore): центроид или пик подъядра в радиусе либо точка внутри полигона подъядра. "
              "Знаменатель при этом тот же (подъядро не считается отдельным полем), и источник, найденный "
              "и по полю, и по подъядру, считается один раз.",
              "",
              "Два знаменателя. Источник внутри объявленной области может быть не наблюдён нашими слоями: "
              f"в круге {r0:g} км растра устойчивости нет ни одной ячейки с годом покрытия (растр обрезан по "
              "области расчёта GEE, буфер здесь строится в плоской проекции). Такие источники остаются "
              "в области, но детекции в них не могло быть по построению, поэтому recall даётся дважды: "
              "по наблюдённым источникам и по всем источникам области; в ячейках таблиц «k (доля от "
              "наблюдённых / доля от всех в области)», одна доля там, где знаменатели совпадают.",
              ""]

    for idx, gas in enumerate(result["gases"], start=1):
        g = result["gases"][gas]
        lines += ["---", "", f"## 2.{idx} {gas}", ""]
        if g["status"] != "ok":
            lines += [f"**Данные недоступны.** {g['error']}", ""]
            continue
        v = g["reference"]["verification"]
        lines += [f"Внешний каталог: {g['reference']['name']}, doi:{SOURCES[gas]['paper_doi']}, "
                  f"данные doi:{SOURCES[gas]['data_doi']}, {SOURCES[gas]['license']}. "
                  f"Файл `{g['reference']['cache']}`, sha256 `{g['reference']['sha256'][:16]}…`.", ""]
        lines += [f"Сверка с публикацией: в файле {v['n_file']} строк против {v['n_declared']} "
                  f"заявленных ({v['delta_share']:+.1%})."
                  + (" " + "; ".join(n[0].upper() + n[1:] for n in v["notes"]) + "." if v["notes"] else "")
                  + (" Расхождение выше 5 %: отмечено в логе (CLAUDE.md §5.5)." if v["flag"] else "")
                  + (" **Расхождение выше 10 %: требуется решение человека (CLAUDE.md §7).**"
                     if v["escalate"] else ""), ""]
        lines += [f"В области {g['n_refs_domain']} источников внешнего каталога "
                  f"(из {g['n_refs_bbox']} в рамке), из них наблюдено нашими слоями {g['n_refs_scored']}; "
                  f"наших полей {g['ours']['n_fields']} (подъядер {g['ours']['n_subcores']}), "
                  f"сборка {g['ours']['file_mtime']}, атрибутировано "
                  f"{g['ours']['attributed_fields']} полей ({g['ours']['attributed_share']:.0%}).", ""]
        if g["refs_unobserved_by_layers"]:
            names = ", ".join(f"{o['name']} ({o['lat']:.2f}° с.ш., {o['lon']:.2f}° в.д., "
                              f"{fmt(o['emission_kt_yr'], 1)} кт/год, положение {o['position']})"
                              for o in g["refs_unobserved_by_layers"])
            lines += [f"Не наблюдены нашими слоями {len(g['refs_unobserved_by_layers'])} из "
                      f"{g['n_refs_domain']}: в круге {r0:g} км растра устойчивости нет ни одной ячейки "
                      f"с годом покрытия. Это источники внутри объявленной области без данных в слоях, "
                      f"а не источники вне области: {names}. Recall ниже дан на оба знаменателя, "
                      f"{g['n_refs_scored']} наблюдённых и {g['n_refs_domain']} в области.", ""]

        head = ["класс", "n (набл. / в области)", "медиана эмиссии", "найден", "у порога (не найден)", "полигон",
                f"≤ {r0:g} км", f"≤ {r1:g} км", f"≤ {r0:g} км с подъядрами"]
        lines += ["### Recall по классам мощности (кт/год, квартили по всем источникам области)", ""]
        lines += md_table(head, [_recall_cells(r, radii) for r in g["recall_by_power"]])
        tot = g["recall_total"]
        lines += ["", f"Всего: найдено {tot['hit_any']} из {tot['n']} наблюдённых ({tot['recall_any']:.0%}) "
                      f"и из {tot['n_domain']} в области ({tot['recall_any_domain']:.0%}); в том числе внутри "
                      f"полигона {tot['hit_polygon']} ({tot['recall_polygon']:.0%} / "
                      f"{tot['recall_polygon_domain']:.0%}), центроид/пик в {r0:g} км {tot[f'hit_{k0}']} "
                      f"({tot[f'recall_{k0}']:.0%} / {tot[f'recall_{k0}_domain']:.0%}), "
                      f"в {r1:g} км {tot[f'hit_{r1:g}km']} ({tot[f'recall_{r1:g}km']:.0%} / "
                      f"{tot[f'recall_{r1:g}km_domain']:.0%}), в {r0:g} км с подъядрами "
                      f"{tot[f'hit_{k0}_subcores']} ({tot[f'recall_{k0}_subcores']:.0%} / "
                      f"{tot[f'recall_{k0}_subcores_domain']:.0%}). Критерий с подъядрами добавляет "
                      f"{g['subcore_assist']['by_distance'] + g['subcore_assist']['by_polygon_only']} источников: "
                      f"{g['subcore_assist']['by_distance']} по расстоянию до центроида или пика подъядра, "
                      f"{g['subcore_assist']['by_polygon_only']} только по принадлежности полигону подъядра.", ""]
        lines += _near_threshold_lines(g, r0)

        lines += ["### Recall по положению", ""]
        head = ["положение", "n (набл. / в области)", "медиана эмиссии", "найден", "у порога (не найден)", "полигон",
                f"≤ {r0:g} км", f"≤ {r1:g} км", f"≤ {r0:g} км с подъядрами"]
        lines += md_table(head, [_recall_cells(r, radii) for r in g["recall_by_position"]])
        lines += [""]

        lines += [f"### Пропуски (нет нашего поля в {r0:g} км)", ""]
        if not g["misses"]:
            lines += ["Пропусков нет.", ""]
        else:
            lines += [f"Пропусков {len(g['misses'])} из {g['n_refs_scored']} наблюдённых источников "
                      f"(ненаблюдённых {g['n_refs_domain'] - g['n_refs_scored']}, они перечислены выше и в таблицу "
                      f"не входят); из них {g['misses_inside_field']} лежат внутри полигона нашего поля "
                      "(промах геометрии сопоставления, не отсутствие источника в каталоге), "
                      f"{g['misses_via_subcores']} найдены по критерию с подъядрами. "
                      "Колонка «площадь поля» показывает, насколько мягок критерий принадлежности: "
                      "у поля в десятки тысяч км² попадание внутрь контура говорит о районе, "
                      "а не о конкретной трубе. Колонка «покрыто ячеек» (с wmax из всех ячеек круга "
                      f"{r0:g} км) отличает частичное покрытие от его отсутствия.", ""]
            near = [m for m in g["misses"]
                    if (m["probe"].get("wmax_max") or 0) >= g["z_min"]
                    and (m["probe"].get("wmax_max") or 0) < g["z_min"] + 1.0]
            if near:
                lo = min(m["probe"]["wmax_max"] for m in near)
                hi = max(m["probe"]["wmax_max"] for m in near)
                lines += [f"У {len(near)} из {len(g['misses'])} пропусков в радиусе {r0:g} км есть "
                          f"ячейки выше порога, но меньше порог + 1 (wmax {lo:g}-{hi:g} при "
                          f"z_min = {g['z_min']:g}): источник стоит вплотную к порогу, и его "
                          f"присутствие в каталоге решается выбором z_min, а не наличием сигнала; "
                          f"при неполном покрытии круга (см. колонку) это объяснение неполное. "
                          f"Перечислены: " + ", ".join(m["name"] for m in near) + ".", ""]
            head = ["источник", "эмиссия, кт/год", "класс", "положение", "внутри поля",
                    "площадь поля, км²", "ближайшее поле, км", "подъядро, км", f"wmax макс. в {r0:g} км",
                    "лет с покрытием", "покрыто ячеек", f"есть в {r1:g} км", "статус по порогу", "что в точке"]
            rows = []
            for m in g["misses"]:
                p = m["probe"]
                sub = m.get("nearest_subcore") or {}
                rows.append([f"{m['name']} ({m['lat']:.2f}° с.ш., {m['lon']:.2f}° в.д.)",
                             fmt(m["emission_kt_yr"], 1), m["stratum"], m["position"],
                             str(m.get("inside_field") or "нет"),
                             fmt(m.get("inside_field_area_km2"), 0),
                             fmt(m["dist_km"], 1), fmt(sub.get("dist_km"), 1), fmt(p.get("wmax_max"), 2),
                             fmt(p.get("n_obs_max"), 0),
                             (f"{p['cells_with_wmax']} из {p['cells_in_radius']}"
                              if p.get("cells_in_radius") is not None else fmt(None)),
                             "да" if m[f"match_{r1:g}km"] else "нет",
                             STATUS_RU.get(m.get("threshold_status"), str(m.get("threshold_status"))), m["note"]])
            lines += md_table(head, rows)
            lines += [""]

        n_f = max(1, g["ours"]["n_fields"])
        lines += ["### Наши крупные поля без соответствия в внешнем каталоге", "",
                  f"Поле считается не имеющим пространственного соответствия, если внутри него нет точки "
                  f"внешнего каталога и нет источника в {r0:g} км от центроида или пика. Таких полей "
                  f"{g['ours_unmatched_total']} из {g['ours']['n_fields']} "
                  f"({g['ours_unmatched_total'] / n_f:.0%}); с учётом подъядер (источник в {r0:g} км от "
                  f"центроида или пика подъядра либо внутри его полигона) {g['ours_unmatched_with_subcores_total']} "
                  f"({g['ours_unmatched_with_subcores_total'] / n_f:.0%}); "
                  f"ниже {len(g['ours_unmatched_top'])} с наибольшим wmax. "
                  "Это доля полей без пространственного соответствия, а не оценка ложных срабатываний "
                  "и не их граница: внешний каталог заведомо неполон снизу (свой порог обнаружения), "
                  "а север области им не покрыт, поэтому несопоставленность ничего не говорит о "
                  "реальности поля.", ""]
        head = ["поле", "объект", "тип", "положение", "ячеек", "wmax макс.", "лет активн.", "уверенность",
                "ближайший внешний, км"]
        rows = [[f["id"], str(f.get("object_name") or fmt(None))[:48], str(f.get("source_type")),
                 str(f.get("position")), str(f.get("cells")), fmt(f.get("wmax_max"), 2),
                 fmt(f.get("n_years_active"), 0), str(f.get("confidence")), fmt(f.get("ref_dist_km"), 0)]
                for f in g["ours_unmatched_top"]]
        lines += md_table(head, rows)
        lines += [""]

    zmins = ", ".join(f"{gas} z_min = {result['gases'][gas]['ours']['config'].get('z_min')} "
                      f"(сборка {result['gases'][gas]['ours']['file_mtime']})"
                      for gas in result["gases"] if result["gases"][gas]["status"] == "ok")
    so2 = result["gases"].get("SO2", {})
    so2_years = so2["reference"]["averaging"] if so2.get("status") == "ok" else "см. §1"
    lines += ["---", "", "## 3. Оговорки", "",
              "1. **Референс, не истина (CLAUDE.md §3.1).** Оба каталога: спутниковые оценки. "
              "Fioletov строит годовую эмиссию wind-rotated усреднением OMI/OMPS/TROPOMI, "
              "Beirle дивергенцией потока NO₂ по TROPOMI. Совпадение подтверждает, что два "
              "разных расчёта видят одно и то же место, а не «истинность» одного из них. "
              "Знаменатель recall: строки внешнего каталога, а не реальные источники.",
              "2. **NO₂: сравнение с Beirle ограниченно независимо.** v3 строит месячную устойчивость "
              "кольцевого превышения (кольцевой фон, z, доля месяцев выше порога), а не дивергенцию "
              "потока NO₂, которой построен каталог Beirle: методы разные, и сравнение не является "
              "проверкой реализации одного метода другим. Независимость ограничивает общий вход: "
              "те же пролёты TROPOMI, тот же ретривал и облачная маска, поэтому систематические ошибки "
              "входа оба расчёта разделяют. В тексте статьи это сопоставление с ограниченно независимым "
              "референсом, не внешняя валидация.",
              "3. **Охват Beirle: период май 2018 - ноябрь 2021, заявленная полоса широт -50…72°.** "
              "Каталог содержит только источники, прошедшие его порог обнаружения, поэтому отсутствие "
              "записи (в том числе на севере области) не означает отсутствия источника; охват наблюдений "
              "по широтам записей каталога не оценивается. Наш ряд идёт до 2025 года: здесь полный "
              f"каталог {result['period']} сопоставлен с более ранним референсом, анализ на общем "
              "периоде отдельно не выполнялся, и рост или спад эмиссии после 2021 года в референсе "
              "не отражён.",
              "4. **Единицы несопоставимы напрямую.** Beirle публикует NOₓ (не NO₂) в кг/с за период "
              "каталога; здесь величина переведена в кт/год умножением на 31,536 только ради "
              "сопоставимости классов мощности, и её нельзя читать как годовую эмиссию NO₂. "
              f"Fioletov публикует SO₂ в кт/год; здесь усреднены годы {so2_years}, при этом "
              "для высоких широт годовая оценка построена по 3-4 летним месяцам "
              "(`docs/no2_so2_reference_catalogs.md` §3.2): зимние месяцы в ней не представлены, "
              "как и в нашем гейтинге SO₂.",
              f"5. **Пороги сравниваемого каталога:** {zmins}. Пороги берутся из config файла каталога "
              "(sources_*.geojson), здесь не задаются; отчёт перезапускается одной командой, и числа "
              "меняются вместе с каталогом.",
              "6. **Зонд по растру** берёт максимум `wmax` в круге "
              f"{result['radii_km'][0]:g} км в сетке EPSG:6931 (равновеликая, расстояния слегка "
              "искажены); `n_obs` в годовом режиме: число лет с достаточным покрытием, "
              "а не месяцев (`persistence_yearly.py`). Пропуски растра (nodata, ±inf, NaN) приводятся "
              "к пропуску до агрегации; JSON пишется без NaN и Infinity.",
              "7. **H10 проверяется только на источниках внешних каталогов.** Юг и промышленные "
              "узлы области представлены в них хорошо, север (Ямал, Гыдан) и факельное "
              "хозяйство нет. Вывод по H10 распространяется на ту часть каталога, "
              "по которой есть референс, и не переносится на остальную.",
              "8. **Два знаменателя и подъядра.** Источник внутри объявленной области, не наблюдённый "
              "нашими слоями, из области не исключается: recall дан по наблюдённым и по всем источникам "
              "области, разница между ними и есть вклад отсутствия данных. Критерий с подъядрами "
              "выводится отдельной колонкой, знаменатель полей не увеличивает, источник считает один раз.",
              f"9. **Статус «у порога»** (с v1.2, решение архитектора 2026-10-07). Свойство строки внешнего "
              f"каталога: сигнал у источника есть (ячейки выше порога каталога в {NEAR_THRESHOLD_KM:g} км), но "
              "связная область меньше минимального размера поля, поэтому поля нет. Правило каталога этим не "
              "меняется, и такие источники в найденные не входят; у порога может оказаться и случайная ячейка "
              "шума (на 3.5.0 доля ложных у полей равнины 0,9-2,9 %, у отдельных ячеек выше), поэтому статус "
              "говорит о близости к порогу, а не о наличии источника.",
              ""]
    return "\n".join(lines) + "\n"


# --- главный проход -------------------------------------------------------------------


def process_gas(gas: str, period: str, radii: tuple[float, ...], top_n: int,
                refresh: bool, offline: bool, years: tuple[int, int]) -> dict:
    """Полный цикл по одному газу: загрузка, отбор области, сопоставление, метрики."""
    spec = SOURCES[gas]
    try:
        path = download(spec["url"], spec["path"], refresh=refresh, offline=offline)
        ref = load_fioletov(path, years) if gas == "SO2" else load_beirle(path)
    except (urllib.error.URLError, urllib.error.HTTPError, OSError, ValueError, KeyError) as exc:
        return {"status": "unavailable", "error": f"{type(exc).__name__}: {exc}",
                "url": spec["url"], "cache": str(spec["path"])}

    zapsib, domain = region_shapes()
    in_frame = [r for r in ref["records"] if in_bbox(r["lon"], r["lat"])]
    refs = []
    for rec in in_frame:
        if not domain.contains(Point(rec["lon"], rec["lat"])):
            continue
        rec["position"] = position(rec["lon"], rec["lat"], zapsib)
        refs.append(rec)

    fields, polys, subcores, sub_polys, ours = load_fields(gas, period)
    raster = CAT / f"pers_{gas}_{period}.tif"
    # растр читается, только если файл есть; есть растр без манифеста или с чужим: остановка, как раньше
    raster_present = raster.exists()
    ours["raster_manifest"] = check_raster_provenance(raster, ours) if raster_present else None
    match_sources(refs, fields, polys, radii, subcores, sub_polys)
    match_fields(fields, polys, refs, radii, subcores, sub_polys)

    # Квартили считаются по всем источникам области: страта источника не зависит от того,
    # наблюдён ли он нашими слоями.
    edges, labels = quartile_strata([r["emission_kt_yr"] for r in refs])
    for rec in refs:
        rec["stratum"] = labels[stratum_of(rec["emission_kt_yr"], edges)] if edges else labels[0]

    probe = RasterProbe(raster) if raster_present else None
    z_min = float(ours["config"].get("z_min") or FALLBACK_ZMIN[gas])
    min_years = int(ours["config"].get("min_years") or 2)
    # пороги статуса «у порога»: z_min и min_cells каталога (segment.THRESHOLDS при сборке, входят в
    # catalog_hash); запасного значения нет: без них статус не оценивается
    thr_zmin, thr_cells = ours["config"].get("z_min"), ours["config"].get("min_cells")
    thr_ok = thr_zmin is not None and thr_cells is not None
    q1 = edges[0] if edges else 0.0
    by_id = {f["id"]: f for f in fields}
    for rec in refs:
        if probe is None:
            pr = {"covered": None, "raster": "missing"}
            # наблюдённость слоями без растра не оценить: все источники области идут в знаменатель
            rec["observed_by_layers"] = True
        else:
            pr = probe.probe(rec["lon"], rec["lat"], radii[0], min_years)
            # Растр обрезан по области расчёта GEE, буфер здесь строится в плоской проекции: на кромке
            # точка попадает в область, но данных в слоях там нет. Такой источник остаётся в области
            # (знаменатель n_domain), но не наблюдён слоями (не входит в n_scored): recall даётся на оба
            # знаменателя, а не «вне области» (ревью 2026-09-30 §4.4).
            rec["observed_by_layers"] = bool(pr.get("covered")) and bool(pr.get("n_obs_max"))
        rec["probe"] = pr
        fld = by_id.get(rec["inside_field"]) if rec["inside_field"] else None
        rec["inside_field_area_km2"] = fld.get("area_km2") if fld else None
        # статус по порогу каталога: свойство строки внешнего каталога, не запись нашего каталога
        rec["threshold_window"] = None
        if not rec["observed_by_layers"]:
            rec["threshold_status"] = STATUS_UNOBSERVED
        elif rec["match_any"]:
            rec["threshold_status"] = STATUS_FOUND
        elif probe is None or not thr_ok:
            rec["threshold_status"] = STATUS_NOT_EVALUATED
        else:
            win = probe.threshold_window(rec["lon"], rec["lat"], float(thr_zmin), int(thr_cells))
            rec["threshold_status"], rec["threshold_window"] = win["status"], win

    unobserved = [r for r in refs if not r["observed_by_layers"]]
    scored = [r for r in refs if r["observed_by_layers"]]
    misses = sorted((r for r in scored if not r[f"match_{radii[0]:g}km"]),
                    key=lambda r: -(r["emission_kt_yr"] or 0.0))
    for rec in misses:
        rec["note"] = miss_note(rec, rec["probe"], z_min, q1, min_years, radii[0])

    unmatched = [f for f in fields if not f["matched"]]
    unmatched_sub = [f for f in fields if not f["matched_with_subcores"]]
    top = sorted(unmatched, key=lambda f: -(f.get("wmax_max") or 0.0))[:top_n]
    total = recall_row(scored, "всего в области", radii, refs)
    # Чем именно добавляет критерий с подъядрами: расстоянием до центроида/пика подъядра или
    # только принадлежностью его полигону (у крупных подъядер второе так же щедро, как полигон поля).
    k0 = f"{radii[0]:g}km"
    subcore_assist = {
        "by_distance": sum(1 for r in scored if not r[f"match_{k0}"] and r[f"match_subcore_dist_{k0}"]),
        "by_polygon_only": sum(1 for r in scored if not r[f"match_{k0}"] and not r[f"match_subcore_dist_{k0}"]
                               and r[f"match_subcore_{k0}"]),
    }

    if gas == "SO2":
        years_used = sorted({y for r in refs for y in r.get("emission_years", [])})
        full = sum(1 for r in refs if len(r.get("emission_years", [])) == len(years_used))
        averaging = (f"{years_used[0]}-{years_used[-1]} (все годы у {full} из {len(refs)} источников области)"
                     if years_used else "нет значений")
    else:
        averaging = f"одно значение на источник за {spec['declared']['period']}, без усреднения"

    status_order = [STATUS_FOUND, STATUS_NEAR, STATUS_FIELD_IN_WINDOW, STATUS_BELOW, STATUS_NOT_EVALUATED,
                    STATUS_UNOBSERVED]
    near_refs = sorted((r for r in scored if r["threshold_status"] == STATUS_NEAR),
                       key=lambda r: -(r["emission_kt_yr"] or 0.0))
    return {
        "status": "ok",
        "z_min": z_min,
        "min_years": min_years,
        "raster_present": raster_present,
        "near_threshold_rule": {
            "window_km": NEAR_THRESHOLD_KM, "z_min": thr_zmin, "min_cells": thr_cells, "connectivity": 8,
            "evaluated": raster_present and thr_ok,
            "rule": "not found (polygon or centroid/peak within main radius); window cells wmax >= z_min exist; "
                    "largest 8-connected component touching the window < min_cells",
            "thresholds_source": "catalog config z_min, min_cells (segment.THRESHOLDS at build, in catalog_hash)"},
        "threshold_status_counts": {s: {"observed": sum(1 for r in scored if r["threshold_status"] == s),
                                        "domain": sum(1 for r in refs if r["threshold_status"] == s)}
                                    for s in status_order},
        "near_threshold_refs": [{"name": r["name"], "ref_id": r["ref_id"], "lon": r["lon"], "lat": r["lat"],
                                 "emission_kt_yr": r["emission_kt_yr"], "stratum": r["stratum"],
                                 "position": r["position"], "dist_km": r["dist_km"],
                                 "nearest_field": (r.get("nearest") or {}).get("id"),
                                 "window": r["threshold_window"]} for r in near_refs],
        "reference": {"name": spec["name"], "cache": str(spec["path"].relative_to(_REPO_ROOT)).replace("\\", "/"),
                      "url": spec["url"], "sha256": sha256(spec["path"]), "license": spec["license"],
                      "paper_doi": spec["paper_doi"], "data_doi": spec["data_doi"],
                      "declared": spec["declared"], "file_stats": ref["file_stats"],
                      "averaging": averaging,
                      "verification": verify_declared(gas, ref["file_stats"])},
        "ours": ours,
        "n_refs_bbox": len(in_frame),
        "n_refs_domain": len(refs),
        "n_refs_scored": len(scored),
        "n_refs_unobserved": len(unobserved),
        "refs_unobserved_by_layers": [{"name": r["name"], "ref_id": r["ref_id"], "lon": r["lon"], "lat": r["lat"],
                                       "emission_kt_yr": r["emission_kt_yr"], "stratum": r["stratum"],
                                       "position": r["position"], "probe": r["probe"]}
                                      for r in unobserved],
        "quartile_edges_kt_yr": [round(e, 2) for e in edges],
        "recall_total": total,
        "recall_by_power": recall_table(scored, "stratum", labels, radii, refs),
        "recall_by_position": recall_table(scored, "position",
                                           ["inside_region", "buffer", "external_reference"], radii, refs),
        "refs": refs,
        "misses": misses,
        "misses_inside_field": sum(1 for m in misses if m.get("inside_field")),
        "misses_via_subcores": sum(1 for m in misses if m.get(f"match_subcore_{k0}")),
        "subcore_assist": subcore_assist,
        "ours_unmatched_total": len(unmatched),
        "ours_unmatched_with_subcores_total": len(unmatched_sub),
        "ours_unmatched_top": top,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Сопоставление каталога v3 с внешними каталогами (H10)")
    ap.add_argument("--period", default="2019-2025")
    ap.add_argument("--gases", default="NO2,SO2")
    ap.add_argument("--radii", default="25,50", help="радиусы совпадения, км, через запятую")
    ap.add_argument("--top-unmatched", type=int, default=20, help="сколько наших полей показать в отчёте")
    ap.add_argument("--refresh", action="store_true", help="перекачать внешние каталоги поверх кэша")
    ap.add_argument("--offline", action="store_true", help="только кэш, в сеть не выходить")
    args = ap.parse_args()

    radii = tuple(float(x) for x in args.radii.split(","))
    years = tuple(int(x) for x in args.period.split("-"))
    result = {"run_date": date.today().isoformat(), "script_version": SCRIPT_VERSION,
              "hypothesis": "H10", "period": args.period, "radii_km": list(radii),
              "bbox": BBOX, "buffer_km": BUFFER_KM,
              "baseline": "vs reference, не vs ground truth (CLAUDE.md §3.1)",
              "gases": {}}

    for gas in args.gases.split(","):
        g = process_gas(gas, args.period, radii, args.top_unmatched, args.refresh, args.offline, years)
        result["gases"][gas] = g
        if g["status"] != "ok":
            print(f"{gas}: внешний каталог недоступен: {g['error']}", flush=True)
            continue
        t = g["recall_total"]
        k0 = f"{radii[0]:g}km"
        print(f"{gas}: источников в области {t['n_domain']}, наблюдено слоями {t['n']}; "
              f"recall полигон {t['recall_polygon']:.0%} / {t['recall_polygon_domain']:.0%} "
              f"({t['hit_polygon']}/{t['n']} и /{t['n_domain']}), "
              f"{radii[0]:g} км {t[f'recall_{k0}']:.0%} / {t[f'recall_{k0}_domain']:.0%} "
              f"({t[f'hit_{k0}']}/{t['n']} и /{t['n_domain']}), "
              f"{radii[0]:g} км с подъядрами {t[f'recall_{k0}_subcores']:.0%} / "
              f"{t[f'recall_{k0}_subcores_domain']:.0%} ({t[f'hit_{k0}_subcores']}), "
              f"{radii[-1]:g} км {t[f'recall_{radii[-1]:g}km']:.0%} / {t[f'recall_{radii[-1]:g}km_domain']:.0%}; "
              f"пропусков в {radii[0]:g} км {len(g['misses'])} "
              f"(из них внутри наших полей {g['misses_inside_field']}, через подъядра {g['misses_via_subcores']}); "
              f"наших полей без внешнего источника {g['ours_unmatched_total']}/{g['ours']['n_fields']} "
              f"(с подъядрами {g['ours_unmatched_with_subcores_total']})",
              flush=True)

    # allow_nan=False: NaN и ±inf не должны доходить до файла (раньше clean_share давал -Infinity).
    (DOCS / "reference_comparison.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=1, allow_nan=False), encoding="utf-8")
    (DOCS / "reference_comparison.md").write_text(build_markdown(result, radii), encoding="utf-8")
    rel = str(DOCS.relative_to(_REPO_ROOT)).replace("\\", "/")
    print(f"записано -> {rel}/reference_comparison.md и .json", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
