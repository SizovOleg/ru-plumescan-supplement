"""Развёртка каталога устойчивых источников NO2 и SO2 (3.5.0) из GeoJSON в CSV.

GeoJSON каталога (`data/catalog/sources_{gas}_2019-2025.geojson`) публикуется побайтно, как он
записан конвейером; этот скрипт делает из него плоскую таблицу для чтения без ГИС:
одна строка на запись (поле или подъядро), все свойства в исходном порядке, без геометрии.

Правила записи значений:
- списки и словари (`years_active`, `objects`, `cities`, `artefact_flags`, `activity_runs`,
  `subcore_types`) записываются строкой JSON без экранирования кириллицы;
- логические значения записываются как `true` и `false`;
- отсутствующее значение (`null` в GeoJSON) записывается пустой ячейкой;
- числа записываются как в GeoJSON (кратчайшее точное представление Python).

Запуск из корня части `no2-so2/`:

    python code/py/supplement/export_catalog_v3.py [--data data]

Скрипт перезаписывает `data/catalog/catalog_{gas}_2019-2025.csv` (UTF-8, LF) и печатает
число строк и sha256 каждого файла.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from typing import Any, Dict, List

GASES = ("NO2", "SO2")
PERIOD = "2019-2025"


def cell(value: Any) -> str:
    """Переводит значение свойства GeoJSON в строку ячейки CSV."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, dict)):
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    return str(value)


def columns(features: List[Dict[str, Any]]) -> List[str]:
    """Объединение ключей свойств в порядке первого появления."""
    cols: List[str] = []
    for feature in features:
        for key in feature["properties"]:
            if key not in cols:
                cols.append(key)
    return cols


def export(data_dir: Path, gas: str) -> Path:
    src = data_dir / "catalog" / f"sources_{gas}_{PERIOD}.geojson"
    dst = data_dir / "catalog" / f"catalog_{gas}_{PERIOD}.csv"
    collection = json.loads(src.read_text(encoding="utf-8"))
    features = collection["features"]
    cols = columns(features)
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(cols)
    for feature in features:
        props = feature["properties"]
        writer.writerow([cell(props.get(c)) for c in cols])
    dst.write_bytes(buf.getvalue().encode("utf-8"))
    digest = hashlib.sha256(dst.read_bytes()).hexdigest()
    print(f"{dst.as_posix()}: {len(features)} строк, {len(cols)} столбцов, sha256 {digest}")
    return dst


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="data", help="каталог data/ части no2-so2")
    args = ap.parse_args()
    for gas in GASES:
        export(Path(args.data), gas)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
