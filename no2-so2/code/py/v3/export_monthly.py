"""Экспорт помесячных слоёв превышений NO₂/SO₂ в ассеты — задача 5 change no2-so2-source-catalog.

Для каждого газа и месяца строится изображение v3lib.exceedance над областью
расчёта (район zapsib + буфер 300 км) на сетке 2750 м EPSG:6931 и экспортируется
в коллекцию версии сборки v3lib.monthly_collection(gas, v3lib.BUILD_VERSION) (для 3.4.0
RuPlumeScan/v3/monthly_{gas}_v340) как {gas}_{yyyy}_{mm} со свойствами происхождения
(params_hash, config_id, algorithm_version, run_id). Коллекции прежних версий не трогаются.

Очередь: не более --parallel заданий одновременно; месяцы, чьи ассеты уже есть
или чьи задания идут, пропускаются (перезапуск безопасен); упавшее задание
повторяется один раз. Состояние: docs/v3/<папка каталога версии сборки>/export_state.json, журнал: stdout.

Использование:
    python src/py/v3/export_monthly.py --gases NO2 --years 2021            # проверочный год
    python src/py/v3/export_monthly.py --gases NO2,SO2 --years 2019-2025   # полный прогон
        [--months 1-12] [--parallel 4] [--poll 60] [--dry-run]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

import v3lib  # noqa: E402
from coverage_census import study_area  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
STATE = v3lib.catalog_dir(v3lib.BUILD_VERSION) / "export_state.json"  # состояние очереди по версии сборки
FOLDER = f"projects/{v3lib.PID}/assets/RuPlumeScan/v3"
CONFIG_ID = "v3-default"
EXPORT_BANDS = ["v", "exc", "z", "med", "mad", "n_ring", "ring_extended", "n", "sza_med", "observed", "high_sza"]
RETRY_MAX = 1


TASK_TAG = "v" + v3lib.BUILD_VERSION.replace(".", "")  # v340: задания этой версии сборки


def collection_path(gas: str) -> str:
    return v3lib.monthly_collection(gas, v3lib.BUILD_VERSION)


def params_hash(gas: str) -> str:
    cfg = {k: v for k, v in v3lib.config_snapshot(gas, "study_area", []).items() if k not in ("years", "region")}
    cfg["export_bands"] = EXPORT_BANDS
    return hashlib.sha256(json.dumps(cfg, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()


def ensure_assets(gas: str) -> None:
    for path, kind in ((FOLDER, "Folder"), (collection_path(gas), "ImageCollection")):
        try:
            ee.data.getAsset(path)
        except Exception:
            ee.data.createAsset({"type": kind}, path)
            print("создан ассет:", path, flush=True)


def existing_months(gas: str, phash: str) -> set:
    """Уже выгруженные месяцы целевой коллекции; при слое с другим params_hash или версией отказ.

    Продолжение прерванной выгрузки не должно собрать коллекцию из слоёв разных параметров
    (ревью 2026-09-27, Н8): такие слои надо сначала разобрать вручную.
    """
    try:
        lst = ee.data.listAssets({"parent": collection_path(gas)}).get("assets", [])
    except ee.EEException as exc:  # коллекции ещё нет: выгружено ничего
        print(f"коллекция {collection_path(gas)} недоступна ({exc}); считаю пустой", flush=True)
        return set()
    out, bad = set(), []
    for a in lst:
        name = a["name"].rsplit("/", 1)[-1]  # NO2_2021_07
        props = ee.data.getAsset(a["name"]).get("properties", {})
        if props.get("params_hash") != phash or props.get("algorithm_version") != v3lib.BUILD_VERSION:
            bad.append(f"{name}: {str(props.get('params_hash'))[:8]} {props.get('algorithm_version')}")
            continue
        g, y, m = name.split("_")
        out.add((g, int(y), int(m)))
    if bad:
        raise SystemExit(f"в {collection_path(gas)} слои других параметров (ожидается {phash[:8]} "
                         f"{v3lib.BUILD_VERSION}): {bad}; продолжение остановлено")
    return out


def month_image(gas: str, year: int, month: int, clean: ee.Image, phash: str) -> ee.Image:
    comp = v3lib.monthly_composite(gas, year, month)
    ex = ee.Image(v3lib.exceedance(gas, comp, clean)).select(EXPORT_BANDS).toFloat()
    run_id = f"{CONFIG_ID}_{gas}_{year}_{phash[:8]}"
    return ex.set({
        "gas": gas, "year": year, "month": month,
        "system:time_start": ee.Date.fromYMD(year, month, 1).millis(),
        "system:time_end": ee.Date.fromYMD(year, month, 1).advance(1, "month").millis(),
        "params_hash": phash, "config_id": CONFIG_ID, "algorithm_version": v3lib.BUILD_VERSION,
        "run_id": run_id, "build_date": time.strftime("%Y-%m-%d"),
        "scale_m": v3lib.WORK_SCALE_M, "crs": v3lib.CRS, "ring_scale_m": v3lib.RING_SCALE_M,
        "ring_sampling": "work_scale_nearest", "ring_spread": "median_abs_local_excess",
        "ring_min_fraction": v3lib.RING_MIN_FRACTION,
        "clean_mask": v3lib.CLEAN_MASK_ASSET, "units": "umol/m2",
        # 3.5.0: охват маски за областью и диагностики вне маски годности (решения 2026-09-30).
        # Флаг пишется числом: булево свойство GEE при выгрузке в ассет отбрасывает (находка 2026-10-06,
        # 168 слоёв получили свойство дозаписью в ассеты)
        "clean_mask_support_km": v3lib.CLEAN_MASK_SUPPORT_KM, "diagnostics_unmasked": int(v3lib.DIAGNOSTICS_UNMASKED),
    })


def start_export(gas: str, year: int, month: int, area: ee.Geometry, clean: ee.Image, phash: str):
    desc = f"v3_{gas}_{year}_{month:02d}_{TASK_TAG}"
    task = ee.batch.Export.image.toAsset(
        image=month_image(gas, year, month, clean, phash), description=desc,
        assetId=f"{collection_path(gas)}/{gas}_{year}_{month:02d}", region=area,
        scale=v3lib.WORK_SCALE_M, crs=v3lib.CRS, maxPixels=int(1e9), pyramidingPolicy={".default": "mean"})
    task.start()
    return task.id, desc


def active_tasks() -> dict:
    """description -> (id, state) для незавершённых заданий этой версии сборки (метка TASK_TAG)."""
    out = {}
    for t in ee.data.getTaskList():
        d = t.get("description", "")
        if d.startswith("v3_") and d.endswith(f"_{TASK_TAG}") and t.get("state") in ("READY", "RUNNING"):
            out[d] = (t["id"], t["state"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gases", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--months", default="1-12")
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--poll", type=int, default=60)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    y0, y1 = (int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    m0, m1 = (int(x) for x in args.months.split("-"))
    gases = args.gases.split(",")
    todo = [(g, y, m) for g in gases for y in range(y0, y1 + 1) for m in range(m0, m1 + 1)]

    area = study_area()
    clean = v3lib.clean_mask(from_asset=True, version=v3lib.BUILD_VERSION)  # маска строящейся версии
    hashes = {g: params_hash(g) for g in gases}
    print("params_hash:", {g: h[:8] for g, h in hashes.items()}, "| algorithm_version:", v3lib.BUILD_VERSION,
          "| коллекции:", {g: collection_path(g) for g in gases}, flush=True)
    if args.dry_run:
        print("dry-run: заданий", len(todo)); return 0
    for g in gases:
        ensure_assets(g)
    done = set().union(*(existing_months(g, hashes[g]) for g in gases))
    state = {"started": time.strftime("%Y-%m-%d %H:%M"), "params_hash": hashes, "done": [], "failed": [], "retries": {}}
    pending = [k for k in todo if k not in done]
    print(f"всего {len(todo)}, уже есть {len(todo) - len(pending)}, в очереди {len(pending)}", flush=True)
    running: dict = {}  # desc -> (gas, year, month, task_id)
    for d, (tid, st) in active_tasks().items():
        parts = d.split("_")  # v3_NO2_2021_07_v340
        key = (parts[1], int(parts[2]), int(parts[3]))
        if key in pending:
            running[d] = (*key, tid); pending.remove(key)
            print(f"подхвачено идущее задание {d} ({st})", flush=True)

    while pending or running:
        while pending and len(running) < args.parallel:
            g, y, m = pending.pop(0)
            tid, desc = start_export(g, y, m, area, clean, hashes[g])
            running[desc] = (g, y, m, tid)
            print(f"запущено {desc} ({tid})", flush=True)
        time.sleep(args.poll)
        states = {t["id"]: t for t in ee.data.getTaskList() if t["id"] in {v[3] for v in running.values()}}
        for desc, (g, y, m, tid) in list(running.items()):
            st = states.get(tid, {}).get("state")
            if st == "COMPLETED":
                running.pop(desc); state["done"].append([g, y, m])
                print(f"готово {desc}", flush=True)
            elif st in ("FAILED", "CANCELLED"):
                running.pop(desc)
                msg = states.get(tid, {}).get("error_message", "")[:120]
                n = state["retries"].get(desc, 0)
                if n < RETRY_MAX:
                    state["retries"][desc] = n + 1; pending.insert(0, (g, y, m))
                    print(f"ОШИБКА {desc}: {msg} — повтор", flush=True)
                else:
                    state["failed"].append([g, y, m, msg]); print(f"ОШИБКА {desc}: {msg} — отказ", flush=True)
        state["running"] = list(running.keys()); state["pending"] = len(pending)
        STATE.parent.mkdir(parents=True, exist_ok=True)
        STATE.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"DONE: готово {len(state['done'])}, отказов {len(state['failed'])}", flush=True)
    return 0 if not state["failed"] else 1


if __name__ == "__main__":
    sys.exit(main())
