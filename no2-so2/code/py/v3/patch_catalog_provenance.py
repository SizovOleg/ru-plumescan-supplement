"""Дописать в готовый каталог провенанс уровня каталога без пересегментации.

Сегментация детерминирована, поэтому записи не меняются, только добавляются поля
catalog_hash, z_min, min_cells, min_years и уточняется run_id (см. catalog_build.catalog_hash).
В config пишется segmentation_hash (часть параметров, определяющая поля), история catalog_hash
(catalog_hash_history) сохраняется.

Режим --rule-update (прежнее имя --flags-update остаётся синонимом; пакет флагов 2026-10-09,
docs/v3/catalog_v350/flags_update_2026-10-09.md §5; атрибуция в блоке с 2026-10-10,
docs/v3/catalog_v350/attribution_hash_2026-10-10.md): изменился только блок уверенности, флагов и атрибуции
(flag_artefacts.confidence_block: правило уверенности, флаги, правило атрибуции и подписи реестра), поля те
же. config заменяется текущим из кода, часть сегментации обязана совпасть (segmentation_hash тот же),
записанный catalog_hash обязан совпасть с пересчитанным из прежнего config; прежний catalog_hash уходит в
catalog_hash_history с датой и причиной (v3lib.rehash_config). У записей обновляются catalog_hash и хвост
run_id; атрибуты записей пересчитывает attribute.py, флаги и уверенность flag_artefacts.py (в этом порядке).
Таблицы эпизодов, месячные ряды и кэш ковариат прежних хэшей тех же полей принимаются по истории.

С 2026-10-11 (ревью Астры 2026-10-10, docs/v3/catalog_v350/provenance_update_2026-10-11.md):
- P1 №5: если в новом блоке изменились уровень «уверенный» (confidence_z_min), минимум ячеек ядра, связность
  или версия правила (CORE_RULE_KEYS), статистика ядра записей (confidence_z_min, cells_above_confidence_z,
  core_above_confidence_z) пересчитывается по растру устойчивости pers_{gas}_{period}.tif и полигонам записей
  (segment.recompute_core_stats). Без растра или при несовпадении маски с записью обновление не завершается и
  файл не перезаписывается; сводка пересчёта пишется в последнюю запись истории хэшей;
- P1 №6: подпись границы равнины region_sha256 входит в config. Смена границы (region_sha256 в config уже есть
  и другой) не проходит через --rule-update: положение полей и контроль по положению другие, нужна пересборка.
  Если ключ вносится впервые, положение всех записей сверяется с текущей границей. У каталога с границей в
  config заключительный нулевой контроль проверяется заново (catalog_build.required_null_check: растры, порог,
  граница, правило 5 %, режим и число лет, классы размера), член null_check обновляется ссылкой на отчёт
  с границей и правилом.

Использование:
    python src/py/v3/patch_catalog_provenance.py --gas SO2 --years 2019-2025
    python src/py/v3/patch_catalog_provenance.py --gas SO2 --years 2019-2025 --rule-update --reason "..."
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from catalog_build import (OUT_DIR, catalog_config, catalog_hash, position_mismatches,  # noqa: E402
                           required_null_check)
import segment as seg  # noqa: E402
import v3lib  # noqa: E402

# ключи блока, при смене которых статистика ядра записей описывает прежнее правило (ревью Астры 2026-10-10, P1 №5)
CORE_RULE_KEYS = ("confidence_z_min", "confidence_min_cells", "confidence_connectivity", "confidence_rule_version")


def restamp_records(src: dict, chash: str, cfg: dict) -> None:
    """catalog_hash, пороги и хвост run_id записей по новому config."""
    for f in src["features"]:
        p = f["properties"]
        base = p["run_id"].rsplit("_", 1)[0] if p.get("run_id", "").count("_") >= 4 else p.get("run_id", "")
        p.update({"catalog_hash": chash, "z_min": cfg["z_min"], "min_cells": cfg["min_cells"],
                  "min_years": cfg["min_years"], "run_id": f"{base}_{chash[:6]}"})


def core_rule_changes(old_cfg: dict, cfg: dict) -> list[str]:
    """Ключи правила уверенности, от которых зависит статистика ядра и которые различаются в двух config."""
    return [k for k in CORE_RULE_KEYS if old_cfg.get(k) != cfg.get(k)]


def rule_update(src: dict, cfg: dict, date: str, reason: str, tif: Path | None = None,
                region_file: Path | None = None) -> dict:
    """Новый config при прежних полях (режим --rule-update, он же --flags-update); записи с прежним
    catalog_hash обязаны совпадать с config файла (файл согласован до правки).

    tif: растр устойчивости каталога; нужен, если меняется правило ядра (core_rule_changes): статистика ядра
    записей пересчитывается на месте (segment.recompute_core_stats), иначе отказ. region_file: файл границы для
    сверки положения записей, когда region_sha256 вносится в config впервые (по умолчанию текущий файл)."""
    old_cfg = src.get("config") or {}
    hashes = {f["properties"].get("catalog_hash") for f in src["features"]}
    if hashes != {old_cfg.get("catalog_hash")}:
        raise SystemExit(f"catalog_hash записей {sorted(map(str, hashes))} не совпадает с config "
                         f"{old_cfg.get('catalog_hash')}: файл несогласован, правка блока правил не применяется")
    old_region, new_region = old_cfg.get("region_sha256"), cfg.get("region_sha256")
    if old_region is not None and old_region != new_region:
        raise SystemExit(f"граница равнины изменилась (region_sha256 {str(old_region)[:8]} -> {str(new_region)[:8]}): "
                         "положение полей и нулевой контроль по положению другие; нужен null_control_position "
                         "--check и пересборка каталога (segment), а не --rule-update")
    if old_region is None and new_region is not None:
        bad = position_mismatches(src["features"], region_file)
        if bad:
            raise SystemExit(f"положение записей не соответствует текущей границе равнины: {bad[:10]} (всего "
                             f"{len(bad)}); подпись границы не вносится, нужна пересборка каталога")
    changed = core_rule_changes(old_cfg, cfg)
    info = None
    if changed:
        if tif is None or not Path(tif).exists():
            raise SystemExit(f"изменилось правило ядра {changed}: статистика ядра записей описывает прежнее правило, "
                             f"нужен пересчёт по растру устойчивости, а растра {tif} нет; обновление не выполнено")
        info = seg.recompute_core_stats(src["features"], Path(tif), seg.confidence_from_config(cfg))
    new_cfg = v3lib.rehash_config(old_cfg, cfg, date, reason)
    if info is not None and new_cfg["catalog_hash_history"]:
        new_cfg["catalog_hash_history"][-1]["core_stats_recomputed"] = {
            "keys": changed, "raster": Path(tif).name, "raster_sha256": v3lib.file_sha256(Path(tif)),
            "records": info["records"], "levels_before": info["levels_before"], "level": info["level"],
            "changed": info["changed"]}
    return new_cfg


flags_update = rule_update  # прежнее имя (пакет флагов 2026-10-09)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", required=True)
    ap.add_argument("--years", required=True)
    ap.add_argument("--rule-update", "--flags-update", dest="rule_update", action="store_true",
                    help="изменился только блок уверенности, флагов и атрибуции: прежний catalog_hash в "
                         "catalog_hash_history (--flags-update: прежнее имя режима)")
    ap.add_argument("--reason", default=None, help="причина для catalog_hash_history (с --rule-update обязательна)")
    args = ap.parse_args()
    path = OUT_DIR / f"sources_{args.gas}_{args.years}.geojson"
    src = json.loads(path.read_text(encoding="utf-8"))
    old_cfg = src.get("config", {})
    mode, min_years = old_cfg.get("persistence_mode", "yearly"), old_cfg.get("min_years") or 2
    cfg = catalog_config(args.gas, mode, min_years)
    tif = OUT_DIR / f"pers_{args.gas}_{args.years}.tif"
    if args.rule_update:
        if not args.reason:
            raise SystemExit("--rule-update: нужна --reason (причина записывается в catalog_hash_history)")
        old_hash = old_cfg.get("catalog_hash")
        new_cfg = rule_update(src, cfg, time.strftime("%Y-%m-%d"), args.reason, tif)
        if cfg.get("region_sha256") is not None:
            # граница в config: заключительный контроль той же пары растров обязан быть сделан по ней и по
            # текущему правилу (ревью Астры 2026-10-10, P1 №6); ссылка на отчёт с границей в член null_check
            years = tuple(int(y) for y in args.years.split("-"))
            src["null_check"] = required_null_check(args.gas, years, tif, mode, min_years, cfg["region_sha256"])
        src["config"] = new_cfg
        chash = src["config"]["catalog_hash"]
        restamp_records(src, chash, cfg)
        path.write_text(json.dumps(src, ensure_ascii=False), encoding="utf-8")
        hist = src["config"]["catalog_hash_history"]
        print(f"{path.name}: записей {len(src['features'])}, catalog_hash {str(old_hash)[:8]} -> {chash[:8]}, "
              f"segmentation_hash {src['config']['segmentation_hash'][:8]}, в истории {len(hist)}"
              + (f" (последняя: {hist[-1]['changed_keys']})" if hist else "")
              + (f"; статистика ядра пересчитана: {hist[-1]['core_stats_recomputed']}"
                 if hist and hist[-1].get("core_stats_recomputed") else ""))
        return 0
    # вся конфигурация в файле должна совпадать с текущей, иначе каталог собран на других параметрах;
    # блок уверенности, флагов и атрибуции (все ключи вне части сегментации) меняет свойства записей, поэтому
    # при его отсутствии в файле или расхождении патч запрещён: пересборка или --rule-update (ревью Астры
    # 2026-10-06, P1)
    for k, v in cfg.items():
        if k in old_cfg:
            assert old_cfg[k] == v, f"{k}: в файле {old_cfg[k]}, в коде {v}: пересобирайте или --rule-update, а не патчите"
        elif k not in v3lib.SEGMENTATION_KEYS:
            raise SystemExit(f"{k}: в файле нет, в коде {v}: блок уверенности, флагов и атрибуции изменился, "
                             "пересобирайте каталог или --rule-update")
    chash = catalog_hash(cfg)
    restamp_records(src, chash, cfg)
    src["config"] = {**cfg, "catalog_hash": chash, "segmentation_hash": v3lib.segmentation_hash(cfg),
                     "catalog_hash_history": list(old_cfg.get("catalog_hash_history") or [])}
    path.write_text(json.dumps(src, ensure_ascii=False), encoding="utf-8")
    print(f"{path.name}: записей {len(src['features'])}, catalog_hash {chash[:8]}, run_id …_{chash[:6]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
