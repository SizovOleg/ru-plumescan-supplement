"""Пометить версию продукта L2 в месячном каталоге и шов SO₂ в каталоге источников без пересчёта GEE.

Решение архитектора 2026-09-26, п. 5: сезон 2025 SO₂ посчитан процессором 02.07, абсолютная
динамика SO₂ сопоставима только за 2019-2024 (`docs/v3/so2_processor_break_2024-11-16.md`).

    monthly_{gas}_{years}.json / .csv    столбец `l2_processor`: преобладающая версия процессора L2
                                         месяца из `docs/v3/l2_processor_versions.json`
                                         (сценарий `l2_processor_versions.py`); одна версия на месяц
                                         для всех записей этого месяца, прежние столбцы не меняются;
    sources_{gas}_{years}.geojson        член `product_break` на уровне коллекции (рядом с `config`)
                                         для газов из PRODUCT_BREAK. В `config` не пишется: по нему
                                         считается catalog_hash, и patch_catalog_provenance.py
                                         пересобирает его из кода.

Файл переписывается, только если содержимое изменилось: повторный прогон ничего не меняет.
Пересборка каталога пометку стирает: catalog_build.step_segment переписывает sources без
`product_break`, step_monthly дописывает новые месячные записи без `l2_processor` (в CSV столбец
пуст). Поэтому сценарий стоит шагом `mark` в цепочке run_catalog_chain.py, после flag_artefacts
(последний шаг, переписывающий sources) и после пересборки месячных записей (шаг build). Если
catalog_build.py запускается отдельно, сценарий надо прогнать снова вручную. Месяц, которого нет
в таблице версий, останавливает прогон с ненулевым кодом, пометка не пропускается молча.

Использование:
    python -X utf8 src/py/v3/mark_product_versions.py [--years 2019-2025] [--gases NO2,SO2]

--years 2021 означает период 2021-2021, как в именах файлов catalog_build.py.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CATALOG_DIR = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
VERSIONS = _REPO_ROOT / "docs" / "v3" / "l2_processor_versions.json"
COLUMN = "l2_processor"
PRODUCT_BREAK = {
    "SO2": "SO2 L2 processor 02.07 from 2024-11-16; absolute SO2 dynamics comparable 2019-2024 only",
}
# первый сезон, который шов задевает: ноябрь-декабрь 2024 у SO₂ пусты по построению (ворота снега и
# угла Солнца), поэтому каталог периода, кончающегося раньше 2025 года, пометку не получает
PRODUCT_BREAK_FIRST_YEAR = {"SO2": 2025}
CSV_EOL = "\r\n"  # как у csv.DictWriter в catalog_build.step_monthly


def dominant_by_month(gas: str) -> dict[str, str]:
    """{'ГГГГ-ММ': преобладающая версия процессора} из таблицы версий."""
    data = json.loads(VERSIONS.read_text(encoding="utf-8"))
    return {ym: m["dominant_processor"] for ym, m in data["gases"][gas]["months"].items()}


def version_of(dom: dict[str, str], year: int, month: int, where: str) -> str:
    ym = f"{int(year)}-{int(month):02d}"
    if ym not in dom:
        raise SystemExit(f"{where}: месяца {ym} нет в {VERSIONS.name}, перезапустите l2_processor_versions.py")
    return dom[ym]


def write_if_changed(path: Path, text: str, newline: str | None = None) -> bool:
    """Записать файл, только если текст отличается от текущего; True, если записан."""
    with path.open(encoding="utf-8", newline=newline) as fh:
        if fh.read() == text:
            return False
    with path.open("w", encoding="utf-8", newline=newline) as fh:
        fh.write(text)
    return True


def mark_json(path: Path, dom: dict[str, str]) -> bool:
    data = json.loads(path.read_text(encoding="utf-8"))
    for r in data["rows"]:
        r[COLUMN] = version_of(dom, r["year"], r["month"], path.name)  # новый ключ встаёт в конец записи
    return write_if_changed(path, json.dumps(data, ensure_ascii=False))


def mark_csv(path: Path, dom: dict[str, str]) -> bool:
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    head = rows[0]
    iy, im = head.index("year"), head.index("month")
    if COLUMN not in head:
        head.append(COLUMN)
        for r in rows[1:]:
            r.append("")
    ic = head.index(COLUMN)
    for r in rows[1:]:
        r[ic] = version_of(dom, int(r[iy]), int(r[im]), path.name)
    buf = io.StringIO(newline="")
    csv.writer(buf, lineterminator=CSV_EOL).writerows(rows)
    return write_if_changed(path, buf.getvalue(), newline="")


def mark_sources(path: Path, note: str) -> bool:
    src = json.loads(path.read_text(encoding="utf-8"))
    src["product_break"] = note
    return write_if_changed(path, json.dumps(src, ensure_ascii=False))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2019-2025")
    ap.add_argument("--gases", default="NO2,SO2")
    args = ap.parse_args(argv)
    # один год пишется в именах файлов как период из одного года, как у catalog_build.py
    period = args.years if "-" in args.years else f"{args.years}-{args.years}"
    for gas in args.gases.split(","):
        dom = dominant_by_month(gas)
        for path, fn in ((CATALOG_DIR / f"monthly_{gas}_{period}.json", mark_json),
                         (CATALOG_DIR / f"monthly_{gas}_{period}.csv", mark_csv)):
            print(f"{path.name}: {'обновлён' if fn(path, dom) else 'без изменений'}", flush=True)
        if gas in PRODUCT_BREAK and int(period.split("-")[1]) >= PRODUCT_BREAK_FIRST_YEAR[gas]:
            path = CATALOG_DIR / f"sources_{gas}_{period}.geojson"
            print(f"{path.name}: {'обновлён' if mark_sources(path, PRODUCT_BREAK[gas]) else 'без изменений'}",
                  flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
