"""Ядра устойчивости → поля и подъядра (водораздел), два уровня записей — решение архитектора 2026-09-06.

Вход: растр устойчивости pers_{region}_{gas}_{year}.tif (proto_persistence.py).
Пороги (решение 2026-09-06): NO₂ — wmax ≥ 3, ядро ≥ 4 ячеек; SO₂ — wmax ≥ 2, ядро ≥ 4, медиана z ≥ 1,5.

Уровень 1 — поле: связная область ячеек, прошедших порог (8-связность).
Уровень 2 — подъядра: водораздел по wmax внутри поля от маркеров h-максимумов
(глубина седловины ≥ H_DEPTH) с минимальным расстоянием MIN_DIST_KM; если
маркер один — подъядер нет, поле само является источником.

Выход: GeoJSON (EPSG:4326) с полями и подъядрами, атрибуты: ячейки, площадь,
центроид, wmax ср/макс, медиана z, наблюдённых месяцев, пик (lon, lat, wmax),
parent для подъядер. Без обращения к GEE.

Использование:
    python src/py/v3/segment.py --region omsk_pavlodar --gas NO2 --year 2021 [--tif ...]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from rasterio import features
from scipy import ndimage
from shapely.geometry import shape, mapping
from shapely.ops import transform as shp_transform, unary_union
from shapely.validation import make_valid
from skimage.feature import peak_local_max
from skimage.morphology import h_maxima
from skimage.segmentation import watershed

from proto_persistence import BANDS
from confidence_calibrate import core_size  # noqa: E402  чистая функция без GEE
import v3lib  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = _REPO_ROOT / "docs" / "v3" / "proto"
# zmed_min снят для SO₂ 2026-09-08 (решение архитектора): медиана z за период зависит от его
# длины — у сезонного источника за семь лет большинство наблюдённых месяцев низкие, и фильтр
# срезал каталог со 190 полей до одного. Работу фильтра выполняет сам критерий устойчивости.
# z_min SO₂ 2,0 → 2,2 (2026-09-13): на смягчённых воротах (снег поорбитно, угол 60°) порог 2,0
# даёт 10 % ложных внутри равнины (200/20), 2,2 — 2 % (66/1), 2,5 — 0 % (14/0). Обрыв между
# 2,0 и 2,2 крутой: 2,0 сидел внутри шумовой массы. Взята минимальная правка, выполняющая
# правило ≤ 5 %; развёртка — docs/v3/null_control_SO2_2019-2025.md.
# Пороги по версии месячных слоёв, на которых они подобраны нулевым контролем: на слоях другой версии
# масштаб z другой (3.4.0: σ кольца выше на 10-23 %). Набор прежней версии не заменяется, новый
# добавляется после калибровки (ревью Астры 2026-09-27, Р7).
THRESHOLDS_BY_LAYERS = {
    "3.3.0": {"NO2": {"z_min": 3.0, "min_cells": 4, "zmed_min": None},
              "SO2": {"z_min": 2.2, "min_cells": 4, "zmed_min": None}},
    # утверждено архитектором 2026-09-30: наименьший z сетки 0,2, при котором на равнине отношение
    # отрицательных полей к положительным не выше 5 % (NO₂ 4/128, SO₂ 1/111); сдвиг от 3,0 и 2,2
    # объясняется ростом разброса кольца (docs/v3/catalog_v340/thresholds_v340_check.md)
    "3.4.0": {"NO2": {"z_min": 2.8, "min_cells": 4, "zmed_min": None},
              "SO2": {"z_min": 1.8, "min_cells": 4, "zmed_min": None}},
    # 3.5.0 (развёртка 2026-10-06, docs/v3/catalog_v350/null_control_*_2019-2025.md): то же правило даёт
    # те же пороги, NO₂ 4/137 = 2,9 % (2,6 не проходит: 11/171), SO₂ 1/109 = 0,9 % (1,6 не проходит:
    # 25/308); утверждено архитектором 2026-10-06 после ревью Астры (docs/v3/catalog_v350/thresholds_v350.md,
    # astra_review_2026-10-06.md); сетка развёртки NO₂ 2,2-3,6, SO₂ 1,2-2,6 с шагом 0,2 (cascade_v340.SWEEP)
    "3.5.0": {"NO2": {"z_min": 2.8, "min_cells": 4, "zmed_min": None},
              "SO2": {"z_min": 1.8, "min_cells": 4, "zmed_min": None}},
}
# рабочий набор для читаемых слоёв; развёртка нулевого контроля подменяет его на время перебора
THRESHOLDS = {g: dict(v) for g, v in THRESHOLDS_BY_LAYERS.get(v3lib.ALGORITHM_VERSION, {}).items()}

# Уровень «уверенный» для полей буфера (решение архитектора 2026-09-30, п. 7; ревью Астры, раздел 3):
# rule "core": наибольшая 8-связная компонента ячеек с wmax ≥ z не меньше min_cells; rule "sum": прежнее
# правило, сумма таких ячеек по полю без связности. Уровень z калибруется нулевым контролем при фиксированных
# полях (confidence_calibrate.py) и хранится по версии слоёв; у 3.3.0 и 3.4.0 прежнее правило, чтобы архивы
# воспроизводились. Набор 3.5.0 утверждён архитектором 2026-10-06 (ревью Астры
# docs/v3/catalog_v350/astra_review_2026-10-06.md): наименьший уровень сетки 0,1 строго выше z_min, при котором
# в буфере отрицательных уверенных полей не больше 5 % положительных (NO₂ 37/1 при 3,5; SO₂ 111/0 при 1,9;
# docs/v3/catalog_v350/confidence_calibration_v350.md); rule_version входит в блок правила config каталога.
CONFIDENCE_BY_LAYERS = {
    "3.3.0": {"NO2": {"z": 4.0, "min_cells": 4, "rule": "sum"}, "SO2": {"z": 4.0, "min_cells": 4, "rule": "sum"}},
    "3.4.0": {"NO2": {"z": 4.0, "min_cells": 4, "rule": "sum"}, "SO2": {"z": 4.0, "min_cells": 4, "rule": "sum"}},
    "3.5.0": {"NO2": {"z": 3.5, "min_cells": 4, "rule": "core", "rule_version": "core-2026-10-06"},
              "SO2": {"z": 1.9, "min_cells": 4, "rule": "core", "rule_version": "core-2026-10-06"}},
}
CONFIDENCE = {g: dict(v) for g, v in CONFIDENCE_BY_LAYERS.get(v3lib.ALGORITHM_VERSION, {}).items()}


def assert_confidence_for(layers_version: str) -> None:
    if layers_version not in CONFIDENCE_BY_LAYERS:
        raise SystemExit(f"уровня «уверенный» для слоёв {layers_version} нет (есть для {sorted(CONFIDENCE_BY_LAYERS)}): "
                         "сначала confidence_calibrate.py на растрах этой версии, затем набор в CONFIDENCE_BY_LAYERS")


def base_confidence(rec: dict, conf: dict) -> str:
    """Уверенность поля до флагов: на равнине и у эталона «уверенный»; в буфере по правилу conf
    (ядро или сумма сильных ячеек, посчитанные stats при том же уровне).

    Статистика ядра записи посчитана при уровне confidence_z_min записи; при другом уровне conf она описывает
    прежний уровень, и классификация по ней дала бы прежний класс под новым хэшем (ревью Астры 2026-10-10,
    P1 №5: NO2-F019, ядро 212 ячеек при 3,5). Такая запись не классифицируется: сначала пересчёт статистики
    ядра (recompute_core_stats, его вызывает patch_catalog_provenance --rule-update)."""
    have = rec.get("confidence_z_min")
    if have is not None and float(have) != float(conf["z"]):
        raise SystemExit(f"{rec.get('id')}: статистика ядра посчитана при уровне {have}, правило уверенности "
                         f"при {conf['z']}: нужен пересчёт по растру (patch_catalog_provenance --rule-update)")
    if rec.get("position") != "buffer":
        return "confident"
    if conf.get("rule") == "core":
        n = rec.get("core_above_confidence_z", 0)
    else:
        n = rec.get("cells_above_confidence_z", rec.get("cells_z4", 0))
    return "confident" if n >= conf["min_cells"] else "probable"


def assert_thresholds_for(layers_version: str) -> None:
    """Отказ, если для слоёв этой версии пороги ещё не подобраны (развёртку порогов это не касается)."""
    if layers_version not in THRESHOLDS_BY_LAYERS:
        raise SystemExit(f"порогов z_min для слоёв {layers_version} нет (есть для {sorted(THRESHOLDS_BY_LAYERS)}): "
                         "сначала развёртка нулевого контроля, затем набор в THRESHOLDS_BY_LAYERS")
MIN_DIST_KM = 30.0
H_DEPTH = 1.0  # глубина седловины в единицах z
WORK_SCALE_M = 2750


def load(path: Path):
    with rasterio.open(path) as ds:
        data = ds.read().astype(float); tr = ds.transform; crs = ds.crs; nodata = ds.nodata
    if nodata is not None:
        data[data == nodata] = np.nan
    data[~np.isfinite(data)] = np.nan  # GEE пишет маску как -inf, если nodata не задан; иначе -inf уходит в geojson
    return {n: data[i] for i, n in enumerate(BANDS)}, tr, crs


def polygons_from_labels(labels: np.ndarray, tr, crs) -> dict:
    """label -> shapely Polygon в EPSG:4326 (объединение всех частей метки)."""
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform
    out = {}
    for geom, val in features.shapes(labels.astype(np.int32), mask=labels > 0, transform=tr, connectivity=8):
        g = shape(geom)
        out.setdefault(int(val), []).append(g)
    # 8-связность даёт кольца, касающиеся углом: самопересечение в точке, полигон невалиден по OGC
    return {k: shp_transform(to_ll, make_valid(unary_union(v))) for k, v in out.items()}


def core_stats(sel: np.ndarray, wmax: np.ndarray, conf: dict) -> dict:
    """Сильные ячейки записи на уровне «уверенный» conf["z"]: уровень, сумма сильных ячеек по маске sel и
    наибольшее 8-связное ядро (confidence_calibrate.core_size). Одна функция для stats при сегментации и для
    пересчёта по растру при смене уровня (recompute_core_stats). sel и wmax одной формы (растр или его окно)."""
    strong = sel & (np.nan_to_num(wmax, nan=-99.0) >= conf["z"])
    return {"confidence_z_min": conf["z"], "cells_above_confidence_z": int(np.sum(strong)),
            "core_above_confidence_z": core_size(strong)}


def stats(sel: np.ndarray, b: dict, tr, crs, conf: dict | None = None) -> dict:
    conf = conf or {"z": 4.0, "min_cells": 4, "rule": "sum"}
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    rows, cols = np.nonzero(sel)
    x, y = tr * (cols.mean() + 0.5, rows.mean() + 0.5)
    lon, lat = to_ll.transform(x, y)
    w = b["wmax"][sel]
    i = int(np.nanargmax(w)); pr, pc = rows[i], cols[i]
    px, py = tr * (pc + 0.5, pr + 0.5); plon, plat = to_ll.transform(px, py)
    def fin(v: float, nd: int):
        """NaN и ±inf в geojson недопустимы (строгий JSON): нет значения — null."""
        with np.errstate(all="ignore"):
            v = float(v)
        return round(v, nd) if np.isfinite(v) else None

    return {"cells": int(sel.sum()), "area_km2": round(float(sel.sum()) * (WORK_SCALE_M / 1000) ** 2, 1),
            # сильные ячейки на уровне «уверенный»: сумма по полю и наибольшее 8-связное ядро
            **core_stats(sel, b["wmax"], conf),
            "lon": round(lon, 4), "lat": round(lat, 4),
            "wmax_mean": fin(np.nanmean(w), 2), "wmax_max": fin(np.nanmax(w), 2),
            "z_med_mean": fin(np.nanmean(b["z_med"][sel]), 2),
            "n_obs_mean": fin(np.nanmean(b["n_obs"][sel]), 1),
            "clean_share": fin(np.nanmean(b["clean"][sel]), 2),
            "peak_lon": round(plon, 4), "peak_lat": round(plat, 4), "peak_wmax": fin(w[i], 2)}


def segment(b: dict, tr, crs, gas: str) -> dict:
    thr = THRESHOLDS[gas]
    wmax = b["wmax"]
    hit = ~np.isnan(wmax) & (wmax >= thr["z_min"])
    labels, n = ndimage.label(hit, structure=np.ones((3, 3), int))
    fields, subcores = [], []
    if n == 0:
        return {"fields": fields, "subcores": subcores}
    idx = np.arange(1, n + 1)
    sizes = ndimage.sum(hit, labels, idx)
    zmed = ndimage.mean(np.nan_to_num(b["z_med"], nan=-99), labels, idx)
    keep = sizes >= thr["min_cells"]
    if thr["zmed_min"] is not None:
        keep &= zmed >= thr["zmed_min"]
    kept = set(int(i) for i in idx[keep])
    field_labels = np.where(np.isin(labels, list(kept)), labels, 0)
    polys = polygons_from_labels(field_labels, tr, crs)
    min_dist_px = max(1, int(round(MIN_DIST_KM * 1000 / WORK_SCALE_M)))
    w0 = np.nan_to_num(wmax, nan=-99.0)
    fid = 0
    for lab in sorted(kept, key=lambda l: -sizes[l - 1]):
        fid += 1
        sel = field_labels == lab
        rec = {"id": f"{gas}-F{fid:03d}", "level": "field", **stats(sel, b, tr, crs, CONFIDENCE.get(gas))}
        # маркеры: h-максимумы (седловина ≥ H_DEPTH) внутри поля, не ближе MIN_DIST_KM
        local = np.where(sel, w0, -99.0)
        hm = h_maxima(local, H_DEPTH) > 0
        peaks = peak_local_max(local, min_distance=min_dist_px, labels=sel.astype(int), exclude_border=False)
        marks = np.zeros_like(labels)
        k = 0
        for r, c in peaks:
            if hm[r, c] or local[r, c] >= rec["peak_wmax"] - 1e-6:
                k += 1; marks[r, c] = k
        rec["n_subcores"] = int(k)
        if k >= 2:
            ws = watershed(-local, markers=marks, mask=sel, connectivity=2)
            sub_polys = polygons_from_labels(np.where(sel, ws, 0), tr, crs)
            for s in range(1, k + 1):
                ssel = ws == s
                if ssel.sum() == 0:
                    continue
                if s not in sub_polys:  # подъядро без полигона уронило бы step_monthly на ee.Geometry(None)
                    continue
                srec = {"id": f"{rec['id']}-S{s:02d}", "level": "subcore", "parent": rec["id"], **stats(ssel, b, tr, crs, CONFIDENCE.get(gas))}
                srec["geometry"] = mapping(sub_polys[s])
                subcores.append(srec)
        rec["geometry"] = mapping(polys[lab])
        fields.append(rec)
    return {"fields": fields, "subcores": subcores}


# ---------------------------------------------------------------- пересчёт статистики ядра по растру
# (ревью Астры 2026-10-10, P1 №5): при смене уровня «уверенный» или определения ядра поля прежние, а
# confidence_z_min, cells_above_confidence_z и core_above_confidence_z записей описывают прежний уровень

def confidence_from_config(cfg: dict) -> dict:
    """Правило уверенности в виде набора CONFIDENCE из блока config каталога (flag_artefacts.confidence_block)."""
    missing = [k for k in ("confidence_z_min", "confidence_min_cells") if cfg.get(k) is None]
    if missing:
        raise SystemExit(f"в config нет правила уверенности {missing}")
    return {"z": cfg["confidence_z_min"], "min_cells": cfg["confidence_min_cells"],
            "rule": "core" if cfg.get("confidence_connectivity") == 8 else "sum"}


def record_mask(geom: dict, tr, crs, shape_hw: tuple[int, int]) -> tuple[np.ndarray, int, int]:
    """Маска ячеек записи на сетке растра: (маска в окне, строка и столбец начала окна).

    Полигон записи (EPSG:4326) переводится в проекцию растра и растеризуется по центрам ячеек. Полигоны собраны
    из границ ячеек (polygons_from_labels), центр ячейки отстоит от границы на полъячейки, поэтому шум
    перепроецирования вершин на маску не влияет; число ячеек сверяет вызывающий с cells записи."""
    fwd = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform
    g = shp_transform(fwd, shape(geom))
    x0, y0, x1, y1 = g.bounds
    c0 = max(0, int(np.floor((x0 - tr.c) / tr.a)) - 1)
    c1 = min(shape_hw[1], int(np.ceil((x1 - tr.c) / tr.a)) + 1)
    r0 = max(0, int(np.floor((y1 - tr.f) / tr.e)) - 1)
    r1 = min(shape_hw[0], int(np.ceil((y0 - tr.f) / tr.e)) + 1)
    if r0 >= r1 or c0 >= c1:
        return np.zeros((0, 0), bool), r0, c0
    wtr = tr * rasterio.Affine.translation(c0, r0)
    mask = features.rasterize([(mapping(g), 1)], out_shape=(r1 - r0, c1 - c0), transform=wtr,
                              all_touched=False, fill=0, dtype="uint8").astype(bool)
    return mask, r0, c0


def recompute_core_stats(feats: list[dict], tif: Path, conf: dict) -> dict:
    """Статистика ядра записей каталога (поля и подъядра) при уровне conf по растру устойчивости, на месте.

    Маска записи восстанавливается из её полигона (record_mask) и проверяется дважды до записи: число ячеек
    равно cells, а статистика при прежнем уровне записи (confidence_z_min) равна сохранённой. Иначе растр не тот
    или полигон не той записи, и ничего не меняется (SystemExit). Возвращает сводку: записей, уровни было и стало,
    записей с изменённой статистикой, сохранённые значения по id."""
    b, tr, crs = load(Path(tif))
    wmax = b["wmax"]
    plan, before = [], {}
    for f in feats:
        p = f["properties"]
        if p.get("confidence_z_min") is None:
            raise SystemExit(f"{p.get('id')}: в записи нет confidence_z_min, прежняя статистика не сверяется")
        mask, r0, c0 = record_mask(f["geometry"], tr, crs, wmax.shape)
        if int(mask.sum()) != int(p["cells"]):
            raise SystemExit(f"{p['id']}: по полигону {int(mask.sum())} ячеек растра {Path(tif).name}, в записи "
                             f"{p['cells']}: растр не тот, статистика ядра не пересчитывается")
        w = wmax[r0:r0 + mask.shape[0], c0:c0 + mask.shape[1]]
        old = core_stats(mask, w, {"z": p["confidence_z_min"]})
        stored = {k: p.get(k) for k in old}
        if old != stored:
            raise SystemExit(f"{p['id']}: при прежнем уровне по растру {old}, в записи {stored}: растр или запись "
                             "не те, статистика ядра не пересчитывается")
        plan.append((p, core_stats(mask, w, conf)))
        before[p["id"]] = stored
    changed = 0
    for p, new in plan:
        changed += int({k: p[k] for k in new} != new)
        p.update(new)
    levels = sorted({float(v["confidence_z_min"]) for v in before.values()})
    return {"records": len(plan), "levels_before": levels, "level": conf["z"], "changed": changed, "before": before}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--region", default="omsk_pavlodar")
    ap.add_argument("--gas", default="NO2", choices=["NO2", "SO2"])
    ap.add_argument("--year", type=int, default=2021)
    ap.add_argument("--tif", default=None)
    args = ap.parse_args()
    tif = Path(args.tif) if args.tif else OUT_DIR / f"pers_{args.region}_{args.gas}_{args.year}.tif"
    assert_thresholds_for(v3lib.ALGORITHM_VERSION)  # прототип: пороги только для читаемой версии слоёв
    b, tr, crs = load(tif)
    res = segment(b, tr, crs, args.gas)
    feats = []
    for rec in res["fields"] + res["subcores"]:
        geom = rec.pop("geometry")
        feats.append({"type": "Feature", "geometry": geom, "properties": rec})
    out = OUT_DIR / f"segments_{args.region}_{args.gas}_{args.year}.geojson"
    out.write_text(json.dumps({"type": "FeatureCollection", "features": feats,
                               "config": {**THRESHOLDS[args.gas], "min_dist_km": MIN_DIST_KM, "h_depth": H_DEPTH, "raster": tif.name}},
                              ensure_ascii=False), encoding="utf-8")
    print(f"{args.gas} {args.year}: полей {len(res['fields'])}, подъядер {len(res['subcores'])} -> {out.name}")
    for f in res["fields"][:12]:
        subs = [s for s in res["subcores"] if s["parent"] == f["id"]]
        print(f"  {f['id']} {f['lon']:.2f}E {f['lat']:.2f}N {f['cells']:5d} яч. wmax {f['wmax_mean']:.1f}/{f['wmax_max']:.1f} подъядер {f['n_subcores']}: " +
              "; ".join(f"{s['id'][-3:]} {s['peak_lon']:.2f}E {s['peak_lat']:.2f}N {s['cells']} яч. пик {s['peak_wmax']:.1f}" for s in subs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
