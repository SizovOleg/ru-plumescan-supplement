"""Выгрузка таблиц эпизодов из ассетов на диск — задачи 1.1a (WP1) и 2.1 change no2-so2-episodes.

Ассеты-таблицы `RuPlumeScan/v3/episodes/{gas}_{yyyy}_{mm}`, которые пишет `episodes_export.py`,
складываются в `docs/v3/episodes/rows_{gas}_{yyyy}_{mm}.csv` и в конце склеиваются в
`docs/v3/episodes/rows_{gas}_{y0}-{y1}.csv`. Уже выгруженные месяцы пропускаются.

Столбец `date` (yyyy-mm-dd) считается локально из `t` (мс UTC) — на сервере он не хранится.
Происхождение таблиц (params_hash слоёв, catalog_hash, версия критерия, run_id) в строки не
дублируется, а сохраняется рядом: `rows_{gas}_{y0}-{y1}.provenance.json` (CLAUDE.md §3.3).

Основной путь выгрузки — `getDownloadURL` таблицы (CSV одним запросом); если ассет не отдаётся
целиком, используется постраничный `ee.data.computeFeatures` с pageSize 5000.

Месяц, посчитанный по частям (`episodes_export.py --parts N`): если целого ассета нет, а есть все
N ассетов `{gas}_{yyyy}_{mm}_p{k}of{N}`, пишется тот же `rows_{gas}_{yyyy}_{mm}.csv` — строки
частей подряд, каждая часть в порядке своего ассета (целый месяц тоже пишется в порядке ассета,
без пересортировки). Перед записью проверяется, что пролёты частей не пересекаются, пары
(источник, пролёт) не повторяются, время пролёта лежит в интервале своей части, а происхождение
частей одно; иначе месяц не пишется и код выхода 1. В происхождение месяца — общие свойства
частей и список ассетов частей `part_assets`.

Использование:
    python src/py/v3/episodes_fetch.py --gases NO2 --years 2021 --months 7-7
    python src/py/v3/episodes_fetch.py --gases NO2,SO2 --years 2019-2025
"""

from __future__ import annotations

import argparse
import calendar
import csv
import io
import json
import sys
import time
from pathlib import Path

import requests

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import episodes_export as exp  # noqa: E402
import v3lib  # noqa: E402

OUT = exp.OUT
RAW_COLUMNS = [c for c in exp.ROW_COLUMNS if c != "date"]
COLUMNS = (RAW_COLUMNS[:RAW_COLUMNS.index("t")] + ["date"] + RAW_COLUMNS[RAW_COLUMNS.index("t"):])
PAGE_SIZE = 5000
HTTP_TIMEOUT = 900
# свойства, которыми ассеты частей одного месяца законно различаются; остальные обязаны совпасть
PART_KEYS = ("part", "date_from", "date_to", "build_date")


class PartsError(ValueError):
    """Части месяца не складываются в месяц: пересечение, дубль строки или разное происхождение."""


def month_path(gas: str, year: int, month: int) -> Path:
    return OUT / f"rows_{gas}_{year}_{month:02d}.csv"


def _by_url(asset: str) -> list[dict]:
    """Таблица целиком через getDownloadURL (CSV). Геометрии в строках нет, поэтому селекторов хватает."""
    url = ee.FeatureCollection(asset).getDownloadURL(
        filetype="csv", selectors=RAW_COLUMNS, filename=asset.rsplit("/", 1)[-1])
    r = requests.get(url, timeout=HTTP_TIMEOUT)
    r.raise_for_status()
    return list(csv.DictReader(io.StringIO(r.content.decode("utf-8-sig"))))


def _by_pages(asset: str, page_size: int) -> list[dict]:
    """Постраничный обход таблицы, если она не отдаётся одним файлом."""
    rows, token = [], None
    while True:
        params = {"expression": ee.FeatureCollection(asset), "pageSize": page_size}
        if token:
            params["pageToken"] = token
        page = ee.data.computeFeatures(params)
        rows += [f.get("properties", {}) for f in page.get("features", [])]
        token = page.get("nextPageToken")
        print(f"    страница: всего строк {len(rows)}", flush=True)
        if not token:
            return rows


def _date(t: object) -> str:
    """yyyy-mm-dd из времени начала пролёта (мс UTC)."""
    if t in (None, ""):
        return ""
    return time.strftime("%Y-%m-%d", time.gmtime(float(t) / 1000.0))


def write_month(rows: list[dict], path: Path) -> int:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            r = dict(r)
            r["date"] = _date(r.get("t"))
            w.writerow(r)
    return len(rows)


def _day_ms(day: str) -> float:
    """Начало суток yyyy-mm-dd в мс UTC — в тех же единицах, что `t`."""
    return calendar.timegm(time.strptime(day, "%Y-%m-%d")) * 1000.0


def parts_provenance(gas: str, year: int, month: int, parts: int, props_list: list[dict]) -> dict:
    """Происхождение месяца из частей: общие свойства частей плюс список ассетов частей.

    Все свойства, кроме PART_KEYS, обязаны совпасть у всех частей, а part/parts — отвечать номеру
    части; иначе месяц из частей не собирается (CLAUDE.md §3.3).
    """
    common = {k: v for k, v in props_list[0].items() if k not in PART_KEYS}
    for k, p in enumerate(props_list, 1):
        other = {kk: vv for kk, vv in p.items() if kk not in PART_KEYS}
        if other != common:
            diff = sorted(kk for kk in set(other) | set(common) if other.get(kk) != common.get(kk))
            raise PartsError(f"часть {k}: происхождение не совпадает с частью 1 по {diff}")
        if p.get("part") != k or p.get("parts") != parts:
            raise PartsError(f"часть {k}: в свойствах part/parts = {p.get('part')}/{p.get('parts')}")
    common["build_date"] = max(str(p.get("build_date")) for p in props_list)
    common["part_assets"] = [{"asset": exp.asset_id(gas, year, month, k, parts), "part": k,
                              "date_from": p.get("date_from"), "date_to": p.get("date_to"),
                              "build_date": p.get("build_date")} for k, p in enumerate(props_list, 1)]
    return common


def check_parts(rows_by_part: list[list[dict]], props_list: list[dict]) -> None:
    """Пролёты частей не пересекаются, пары (источник, пролёт) не повторяются, `t` каждой строки —
    в интервале [date_from, date_to) своей части."""
    part_of: dict[str, int] = {}
    pairs: set[tuple[str, str]] = set()
    for k, (rows, p) in enumerate(zip(rows_by_part, props_list), 1):
        t0, t1 = _day_ms(p["date_from"]), _day_ms(p["date_to"])
        for r in rows:
            orbit = r.get("orbit")
            first = part_of.setdefault(orbit, k)
            if first != k:
                raise PartsError(f"пролёт {orbit} есть в частях {first} и {k}")
            pair = (r.get("source_id"), orbit)
            if pair in pairs:
                raise PartsError(f"строка {pair} повторяется")
            pairs.add(pair)
            if not t0 <= float(r.get("t")) < t1:
                raise PartsError(f"часть {k}: пролёт {orbit} ({_date(r.get('t'))}) вне "
                                 f"[{p['date_from']}, {p['date_to']})")


# свойства ассета, которые пишутся в манифест скачанного CSV и сверяются при его повторном использовании
# и при чтении (episodes_calibrate.load_rows); ключи общие, v3lib.ROWS_MANIFEST_KEYS
MANIFEST_KEYS = v3lib.ROWS_MANIFEST_KEYS


def rows_manifest(path: Path, props: dict) -> dict:
    """Манифест скачанного CSV: свойства ассета и sha256 содержимого (ревью Астры 2026-09-30, A-P0-2)."""
    return {**{k: props.get(k) for k in MANIFEST_KEYS}, "sha256": v3lib.file_sha256(path)}


def csv_reusable(path: Path, props: dict) -> bool:
    """Скачанный CSV годится, только если его манифест совпадает со свойствами ассета сейчас, а содержимое с
    суммой в манифесте; у слоёв 3.3.0 CSV без манифеста (скачаны до связки 3.4.0) принимаются как есть
    (ревью Астры 2026-09-27, Р5)."""
    mp = v3lib.manifest_path(path)
    if not mp.exists():
        return v3lib.ALGORITHM_VERSION == "3.3.0"
    got = json.loads(mp.read_text(encoding="utf-8"))
    if got.get("sha256") is not None and got["sha256"] != v3lib.file_sha256(path):
        return False
    return all(got.get(k) == props.get(k) for k in MANIFEST_KEYS)


def fetch_parts(gas: str, year: int, month: int, parts: int, path: Path, page_size: int,
                force: bool = False) -> tuple[Path, dict]:
    """Месяц из N ассетов частей в обычный CSV месяца `path`; возвращает путь и происхождение месяца.

    Строки частей пишутся подряд (часть 1, затем 2, …), каждая в порядке своего ассета.
    """
    label = f"{gas} {year}-{month:02d}"
    assets = [exp.asset_id(gas, year, month, k, parts) for k in range(1, parts + 1)]
    props_list = [ee.data.getAsset(a).get("properties") or {} for a in assets]
    prov = parts_provenance(gas, year, month, parts, props_list)
    if path.exists() and not force:
        if csv_reusable(path, prov):
            print(f"  {label}: уже выгружен ({path.name}, из {parts} частей)", flush=True)
            return path, prov
        print(f"  {label}: {path.name} не совпадает с ассетами по происхождению, выгружаю заново", flush=True)
    t0 = time.time()
    rows_by_part, hows = [], []
    for k, asset in enumerate(assets, 1):
        try:
            rows_by_part.append(_by_url(asset))
            hows.append("url")
        except Exception as e:
            print(f"  {label} p{k}of{parts}: getDownloadURL не сработал ({str(e)[:90]}) — постранично", flush=True)
            rows_by_part.append(_by_pages(asset, page_size))
            hows.append("pages")
    check_parts(rows_by_part, props_list)
    n = write_month([r for rows in rows_by_part for r in rows], path)
    v3lib.write_manifest(path, rows_manifest(path, prov))
    print(f"  {label}: строк {n} из {parts} частей ({' + '.join(str(len(r)) for r in rows_by_part)}; "
          f"{', '.join(hows)}, {time.time() - t0:.0f} с) -> {path.name}", flush=True)
    return path, prov


def fetch_month(gas: str, year: int, month: int, page_size: int, force: bool,
                have: set | None = None) -> tuple[Path | None, dict]:
    """Скачивает один месяц; возвращает путь к CSV (или None) и свойства ассета.

    Если целого ассета нет, а в `have` (`episodes_export.existing_assets()`) есть все N частей
    месяца, месяц собирается из частей (при нескольких полных разбиениях — из наименьшего N).
    """
    path = month_path(gas, year, month)
    asset = exp.asset_id(gas, year, month)
    try:
        props = ee.data.getAsset(asset).get("properties") or {}
    except Exception as e:
        splits = exp.complete_splits(have or set(), gas, year, month)
        if splits:
            return fetch_parts(gas, year, month, splits[0], path, page_size, force)
        print(f"  {gas} {year}-{month:02d}: ассета нет ({str(e)[:70]})", flush=True)
        return None, {}
    if path.exists() and not force:
        if csv_reusable(path, props):
            print(f"  {gas} {year}-{month:02d}: уже выгружен ({path.name})", flush=True)
            return path, props
        print(f"  {gas} {year}-{month:02d}: {path.name} не совпадает с ассетом по происхождению, выгружаю заново", flush=True)
    t0 = time.time()
    try:
        rows = _by_url(asset)
        how = "url"
    except Exception as e:
        print(f"  {gas} {year}-{month:02d}: getDownloadURL не сработал ({str(e)[:90]}) — постранично", flush=True)
        rows = _by_pages(asset, page_size)
        how = "pages"
    n = write_month(rows, path)
    v3lib.write_manifest(path, rows_manifest(path, props))
    print(f"  {gas} {year}-{month:02d}: строк {n} ({how}, {time.time() - t0:.0f} с) -> {path.name}", flush=True)
    return path, props


def merge(gas: str, paths: list[Path], y0: int, y1: int, prov: dict | None = None) -> Path:
    """Склейка помесячных CSV в один файл периода; рядом манифест: sha256 склейки и по каждому месяцу его
    sha256 и свойства ассета (ревью Астры 2026-09-30, A-P0-2: склейку читают, если месячных файлов нет)."""
    out = OUT / f"rows_{gas}_{y0}-{y1}.csv"
    total = 0
    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for p in paths:
            with p.open(encoding="utf-8", newline="") as src:
                for row in csv.DictReader(src):
                    w.writerow(row)
                    total += 1
    months = {}
    for p in paths:
        key = p.stem.split("_", 2)[2].replace("_", "-")  # rows_{gas}_{yyyy}_{mm} -> yyyy-mm
        months[key] = {**{k: (prov or {}).get(key, {}).get(k) for k in MANIFEST_KEYS}, "sha256": v3lib.file_sha256(p)}
    v3lib.write_manifest(out, {"sha256": v3lib.file_sha256(out), "months": months})
    print(f"{gas}: склеено {len(paths)} месяцев, строк {total} -> {out.name}", flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gases", default="NO2")
    ap.add_argument("--years", default="2021")
    ap.add_argument("--months", default="1-12")
    ap.add_argument("--page-size", type=int, default=PAGE_SIZE)
    ap.add_argument("--force", action="store_true", help="перекачать уже выгруженные месяцы")
    ap.add_argument("--no-merge", action="store_true")
    args = ap.parse_args()
    y0, y1 = (int(x) for x in args.years.split("-")) if "-" in args.years else (int(args.years),) * 2
    m0, m1 = (int(x) for x in args.months.split("-")) if "-" in args.months else (int(args.months),) * 2
    OUT.mkdir(parents=True, exist_ok=True)
    have = exp.existing_assets()  # для месяцев, посчитанных по частям
    bad: list[str] = []
    for gas in args.gases.split(","):
        paths, prov = [], {}
        for y in range(y0, y1 + 1):
            for m in range(m0, m1 + 1):
                try:
                    p, props = fetch_month(gas, y, m, args.page_size, args.force, have)
                except PartsError as e:
                    print(f"  {gas} {y}-{m:02d}: ОШИБКА сборки из частей — {e}; месяц не записан", flush=True)
                    bad.append(f"{gas} {y}-{m:02d}")
                    continue
                if p is not None:
                    paths.append(p)
                    prov[f"{y}-{m:02d}"] = props
        if not paths:
            print(f"{gas}: выгружать нечего", flush=True)
            continue
        (OUT / f"rows_{gas}_{y0}-{y1}.provenance.json").write_text(
            json.dumps({"columns": COLUMNS, "assets": prov}, ensure_ascii=False, indent=1), encoding="utf-8")
        if not args.no_merge:
            merge(gas, paths, y0, y1, prov)
    if bad:
        print(f"не собраны из частей ({len(bad)}): {', '.join(bad)}", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
