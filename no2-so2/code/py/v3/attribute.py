"""Атрибуция записей каталога к объектам реестра (change no2-so2-attribution, задача 2).

Правило (design.md): (1) объекты реестра внутри полигона записи; (2) иначе ближайший объект
в RADIUS_KM от пика; (3) смежное поле (решение архитектора 2026-10-07, п. 2): поле без объекта,
полигон которого отстоит от полигона атрибутированного поля того же газа с большим числом ячеек
не больше чем на одну ячейку, в том числе по диагонали (ADJACENT_MAX_M = 2750 * sqrt(2) м в EPSG:6931,
касание включительно), получает объекты
и тип соседа, основание `adjacent_field` и `attributed_via` = id соседа; сосед берётся только
с прямым основанием (1) или (2), цепочки «смежное к смежному» не разрешаются; (4) перекрытие
с застройкой GHSL (cities_v3) → «город»; (5) иначе `unattributed`. Застройка поля пишется в
`cities` при любом основании, поэтому поле с застройкой и смежным соседом получает соседа
(полнота атрибуции), а город остаётся в `cities`. Приоритет типов при нескольких объектах:
energy > metallurgy > refining > flare > gas_field > coal > city; объекты разных типов внутри
полигона → `mixed` с перечнем. Поля наследуют перечень объектов подъядер. Основание пишется явно.

Вход/выход: docs/v3/catalog/sources_{gas}_{period}.geojson (поля добавляются на месте).
Сводка: docs/v3/attribution_{gas}_{period}.md. Без обращения к GEE.

Правило в catalog_hash (решение архитектора 2026-10-10, п. 4): версия правила ATTRIBUTION_RULE_VERSION,
радиус до пика, допуск смежности, исключённые записи реестра и подписи содержимого файлов реестра, с 2026-10-11
ещё подпись словаря имён городов (catalog_plot.KNOWN) и радиус именования NAME_RADIUS_KM (ревью Астры 2026-10-10,
P1 №4; attribution_block) входят в config каталога, в блок уверенности, флагов и атрибуции
(flag_artefacts.confidence_block), но не в часть сегментации. Атрибуция пишется только в каталог, config
которого содержит текущий блок; после правки реестра или правила при прежних полях сначала
`patch_catalog_provenance.py --rule-update --reason ...` (прежний catalog_hash уходит в историю), затем этот
скрипт и flag_artefacts.py.

Использование: python src/py/v3/attribute.py --gas NO2 --years 2021
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from pyproj import Transformer
from shapely.geometry import shape, Point
from shapely.ops import transform as shp_transform
from shapely.strtree import STRtree

_REPO_ROOT = Path(__file__).resolve().parents[3]
import v3lib  # noqa: E402

CAT = v3lib.catalog_dir()  # папка каталога читаемой версии слоёв
REG = _REPO_ROOT / "docs" / "v3" / "registry"
RADIUS_KM = 15.0
# Смежное поле (решение архитектора 2026-10-07, п. 2; уточнение того же дня): зазор между полигонами
# не больше одной ячейки рабочей сетки 2750 м в EPSG:6931 с учётом диагонали, как 8-связность сегментации:
# 2750 * sqrt(2) = 3889 м, касание включительно. Поля одного газа из одного растра 8-связностью не касаются,
# поэтому возможные зазоры 2750 м (ячейка по стороне), 3889 м (ячейка по диагонали), затем 5500 м (две
# ячейки) и далее; допуск ADJACENT_EPS_M покрывает только шум перепроецирования вершин. Первая редакция
# (коммит d1877a1) брала только зазор по стороне, 2750 м.
ADJACENT_MAX_M = float(v3lib.WORK_SCALE_M) * math.sqrt(2.0)
ADJACENT_EPS_M = 1.0
ADJACENT_FROM_BASES = ("inside_polygon", "within_15km_of_peak")  # сосед только с прямым основанием
NO_OBJECT_BASES = ("urban_overlap", "none")  # поле без объекта после прямых оснований
ADJACENT_MARK = " (смежное поле)"
PRIORITY = ["energy", "metallurgy", "refining", "flare", "gas_field", "coal", "city", "other"]
RU = {"energy": "энергетика", "metallurgy": "металлургия", "refining": "переработка и нефтехимия", "flare": "факельный узел",
      "gas_field": "промысел", "coal": "угледобыча", "city": "город", "mixed": "смешанный", "unattributed": "неатрибутирован", "other": "прочее"}


def km(lon1, lat1, lon2, lat2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371 * math.asin(math.sqrt(a))


# Радиус именования (ревью Астры 2026-10-10, P1 №4): запись получает имя города из словаря known_places(), если
# точка словаря не дальше этого от пика. Входит в блок атрибуции config вместе с подписью словаря.
NAME_RADIUS_KM = 25.0


def known_places() -> dict:
    """Словарь имён городов (catalog_plot.KNOWN, имя -> (lon, lat)), из которого attribute_record берёт имя
    записи. Одна точка доступа для nearest_known и known_signature: подписывается тот же объект, что читается."""
    from catalog_plot import KNOWN  # noqa: PLC0415  catalog_plot тянет matplotlib и rasterio, импорт по требованию
    return KNOWN


def known_signature(known: dict | None = None) -> str:
    """Подпись словаря имён: sha256 канонического JSON (ключи по порядку, координаты списком, без пробелов
    форматирования). Меняется при добавлении, удалении, переименовании точки и правке координаты."""
    known = known_places() if known is None else known
    doc = {str(k): [float(x) for x in v] for k, v in known.items()}
    canon = json.dumps(doc, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


def nearest_known(lon: float, lat: float, max_km: float) -> str | None:
    name, d = min(((n, km(lon, lat, x, y)) for n, (x, y) in known_places().items()), key=lambda t: t[1])
    return name if d <= max_km else None


# записи GPPD с ошибочными координатами: станция стоит в точке другой станции (разбор каталога 2026-09-13,
# §9; решение архитектора 2026-09-30 исключить до сборки 3.4.0). Реестр не переписывается, исключение явное.
REGISTRY_EXCLUDE = {
    "WRI1000291": "Karaganda GRES-2 стоит в точке Экибастузской ГРЭС-2; станция в Топаре, около 450 км",
    "WRI1000290": "MAEK-Kazatoprom TPP-2 (Актау) стоит в точке Павлодарской ТЭЦ-1; около 2000 км",
    # решение архитектора 2026-10-07, п. 1 (south_edge_fields_review.md §7): ошибки GPPD у Павлодара;
    # верные площадки станций внесены в build_registry (MANUAL_COORD_FIXES, MANUAL_2026_10_07)
    "WRI1000293": "Pavlodar TPP-1 стоит на площадке Павлодарской ТЭЦ-3 (OSM way 863913665, 0,1 км); ТЭЦ-1 "
                  "в 15,6 км (OSM way 360045956), внесена вручную 2026-10-07",
    "WRI1000288": "Aksu Power Plant стоит у Аксуского завода ферросплавов (OSM way 60208140, 0,8 км), в 5,6 км "
                  "от Аксуской ГРЭС (OSM way 361696782); координата ГРЭС исправлена вручную 2026-10-07",
}


# Версия правила атрибуции (решение архитектора 2026-10-10, п. 4): входит в config каталога и в catalog_hash.
# Меняется при правке правила в коде (основания, приоритет типов, имя записи, смежность); радиус, допуск
# смежности и исключения реестра входят в config отдельными ключами, содержимое реестра подписями файлов.
# adjacency-2026-10-07: прямые основания (внутри полигона, ближайшие до RADIUS_KM от пика), застройка GHSL,
# смежное поле с зазором до одной ячейки с диагональю без цепочек (решение 2026-10-07, п. 2), исключения GPPD
# (решения 2026-09-30 и 2026-10-07, п. 1).
ATTRIBUTION_RULE_VERSION = "adjacency-2026-10-07"
REGISTRY_NAMES = {"objects": "objects_v3.geojson", "cities": "cities_v3.geojson"}


def registry_files() -> dict:
    """Файлы реестра в папке REG на момент вызова: их же читает load_registry и подписывает registry_signature."""
    return {k: REG / name for k, name in REGISTRY_NAMES.items()}


def content_sha256(path: Path) -> str:
    """Подпись содержимого JSON-файла: sha256 канонического JSON (ключи по порядку, без пробелов форматирования).

    Не зависит от переводов строк и отступов файла (core.autocrlf в рабочей копии Windows, перезапись с отступами),
    меняется при любой правке объектов, координат или свойств. Числа читаются и пишутся без потерь (repr float)."""
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    canon = json.dumps(doc, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


def registry_signature(files: dict | None = None) -> dict:
    """Подписи файлов реестра атрибуции {"objects": sha256, "cities": sha256} (content_sha256)."""
    files = registry_files() if files is None else files
    return {k: content_sha256(path) for k, path in files.items()}


def attribution_block(files: dict | None = None, known: dict | None = None) -> dict:
    """Правило атрибуции для config каталога (входит в catalog_hash, решение архитектора 2026-10-10, п. 4):
    версия правила, радиус до пика, допуск смежности (м в EPSG:6931), исключённые записи реестра (id GPPD,
    без пояснений) и подписи содержимого objects_v3.geojson и cities_v3.geojson. С 2026-10-11 (ревью Астры
    2026-10-10, P1 №4) ещё все источники имён записи, которые читает attribute_record: подпись словаря городов
    known_places() (catalog_plot.KNOWN) и радиус именования NAME_RADIUS_KM; имена объектов и застройки уже
    подписаны реестром. Любая правка реестра, словаря, исключений или параметров правила меняет catalog_hash;
    при прежних полях она проводится через patch_catalog_provenance.py --rule-update (история catalog_hash)."""
    sig = registry_signature(files)
    return {"attribution_rule_version": ATTRIBUTION_RULE_VERSION, "attribution_radius_km": RADIUS_KM,
            "adjacent_max_m": ADJACENT_MAX_M, "registry_exclude": sorted(REGISTRY_EXCLUDE),
            "registry_objects_sha256": sig["objects"], "registry_cities_sha256": sig["cities"],
            "known_names_sha256": known_signature(known), "name_radius_km": NAME_RADIUS_KM}


def check_attribution_config(cfg: dict, want: dict | None = None) -> None:
    """config каталога содержит текущее правило атрибуции и подписи реестра; иначе отказ с подсказкой.
    Атрибуция по реестру или правилу, которых нет в config, дала бы каталог с прежним catalog_hash и другим
    содержанием (так было при пересборке атрибуции 2026-10-07, flags_update_2026-10-09.md §7, вопрос 3)."""
    want = attribution_block() if want is None else want
    diff = sorted(k for k, v in want.items() if cfg.get(k) != v)
    if diff:
        raise SystemExit(f"config каталога не содержит текущего правила атрибуции или подписи реестра: {diff}; "
                         "при прежних полях: patch_catalog_provenance.py --rule-update --reason ... (история "
                         "catalog_hash), иначе пересоберите каталог (segment)")


def load_registry():
    files = registry_files()
    objs = json.loads(files["objects"].read_text(encoding="utf-8"))["features"]
    objs = [o for o in objs if not o["properties"].get("decommissioned")
            and o["properties"].get("source_id") not in REGISTRY_EXCLUDE]
    cities = json.loads(files["cities"].read_text(encoding="utf-8"))["features"]
    cgeoms = [shape(c["geometry"]) for c in cities]
    return objs, cities, STRtree(cgeoms), cgeoms


def dominant_type(types: list) -> str:
    present = [t for t in PRIORITY if t in types]
    if not present:
        return "unattributed"
    strong = [t for t in present if t in ("energy", "metallurgy", "refining", "flare", "gas_field", "coal")]
    return "mixed" if len(strong) >= 2 else present[0]


def attribute_record(rec: dict, poly, objs: list, cities: list, ctree: STRtree, cgeoms: list) -> dict:
    peak = (rec.get("peak_lon", rec["lon"]), rec.get("peak_lat", rec["lat"]))
    inside = [o for o in objs if poly.contains(Point(o["geometry"]["coordinates"]))]
    # у поля в тысячи км² «внутри полигона» лежит десяток объектов; имя и первый объект — ближайший к пику,
    # иначе Кузбасс получал имя станции в 112 км от максимума
    inside.sort(key=lambda o: km(peak[0], peak[1], *o["geometry"]["coordinates"]))
    basis, chosen = None, []
    if inside:
        chosen, basis = inside, "inside_polygon"
    else:
        near = sorted(((km(peak[0], peak[1], *o["geometry"]["coordinates"]), o) for o in objs), key=lambda t: t[0])
        near = [(d, o) for d, o in near if d <= RADIUS_KM]
        if near:
            chosen, basis = [o for _, o in near[:3]], "within_15km_of_peak"
    types = [o["properties"]["source_type"] for o in chosen]
    # города — по перекрытию полигона с застройкой
    city_names = []
    for i in ctree.query(poly):
        g = cgeoms[i]
        if poly.intersects(g) and poly.intersection(g).area > 0:
            nm = cities[i]["properties"].get("name")
            city_names.append(nm or f"застройка {cities[i]['properties']['lon']:.2f}E {cities[i]['properties']['lat']:.2f}N")
    if city_names:
        types.append("city")
        if basis is None:
            basis = "urban_overlap"
    stype = dominant_type(types)
    if stype == "unattributed":
        basis = "none"
    objects = [{"name": o["properties"]["name"], "type": o["properties"]["source_type"], "registry": o["properties"]["registry"]} for o in chosen]
    # имя: город из словаря у пика → сильнейший объект → именованная застройка → координаты
    dict_city = nearest_known(peak[0], peak[1], NAME_RADIUS_KM)
    named_cities = [c for c in city_names if not c.startswith("застройка")]
    if dict_city:
        name = dict_city
    elif objects and stype != "city":
        name = objects[0]["name"]
    elif named_cities:
        name = named_cities[0]
    elif objects:
        name = objects[0]["name"]
    elif city_names:
        name = city_names[0]
    else:
        name = f"{rec['lon']:.2f}E {rec['lat']:.2f}N"
    return {"source_type": stype, "source_type_ru": RU.get(stype, stype), "object_name": name, "objects": objects,
            "cities": sorted(set(city_names)), "attribution_basis": basis, "attribution_radius_km": RADIUS_KM}


def to_ease(geom):
    """Полигон из EPSG:4326 в рабочую проекцию EPSG:6931 (метры), в которой считается зазор."""
    fwd = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True).transform
    return shp_transform(fwd, geom)


def adjacent_donor(field: dict, poly, candidates: list, max_gap_m: float = ADJACENT_MAX_M) -> tuple[dict, float] | None:
    """Сосед для основания «смежное поле»: (свойства соседа, зазор в метрах) или None. Чистая функция.

    field: свойства поля после прямых оснований; poly: его полигон в EPSG:6931; candidates: пары
    (свойства, полигон в EPSG:6931) полей каталога. Поле подходит, если у него нет объекта (основание
    urban_overlap или none, перечень объектов пуст). Сосед: другое поле того же газа с прямым основанием
    (inside_polygon или within_15km_of_peak; смежное к смежному не допускается), строго большим числом
    ячеек и зазором между полигонами не больше max_gap_m (касание: зазор 0). Из нескольких выбирается
    ближайший, при равном зазоре крупнейший, затем по id.
    """
    if field.get("attribution_basis") not in NO_OBJECT_BASES or field.get("objects"):
        return None
    best = None
    for cand, cpoly in candidates:
        if cand["id"] == field["id"] or cand.get("gas") != field.get("gas"):
            continue
        if cand.get("attribution_basis") not in ADJACENT_FROM_BASES or not cand["cells"] > field["cells"]:
            continue
        # грубый отсев по рамкам: зазор между рамками не больше зазора между полигонами
        ax0, ay0, ax1, ay1 = poly.bounds
        bx0, by0, bx1, by1 = cpoly.bounds
        if max(bx0 - ax1, ax0 - bx1, by0 - ay1, ay0 - by1) > max_gap_m + ADJACENT_EPS_M:
            continue
        gap = float(poly.distance(cpoly))
        if gap > max_gap_m + ADJACENT_EPS_M:
            continue
        key = (round(gap, 3), -cand["cells"], cand["id"])
        if best is None or key < best[0]:
            best = (key, cand, gap)
    return None if best is None else (best[1], best[2])


def adjacent_attribution(donor: dict) -> dict:
    """Атрибуты поля по смежному соседу: его объекты и тип, имя с пометкой, основание и id соседа."""
    return {"source_type": donor["source_type"], "source_type_ru": RU.get(donor["source_type"], donor["source_type"]),
            "object_name": f"{donor['object_name']}{ADJACENT_MARK}", "objects": [dict(o) for o in donor["objects"]],
            "attribution_basis": "adjacent_field", "attributed_via": donor["id"]}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2021")
    args = ap.parse_args()
    period = args.years if "-" in args.years else f"{args.years}-{args.years}"
    path = CAT / f"sources_{args.gas}_{period}.geojson"
    src = json.loads(path.read_text(encoding="utf-8"))
    # правило атрибуции и подписи реестра входят в catalog_hash с 3.5.0 (решение архитектора 2026-10-10, п. 4)
    rule = attribution_block()
    if v3lib.ALGORITHM_VERSION >= "3.5.0":
        check_attribution_config(src.get("config") or {}, rule)
    objs, cities, ctree, cgeoms = load_registry()
    recs = {f["properties"]["id"]: f for f in src["features"]}
    # прежняя атрибуция из входного файла: только для сводки «было / стало» в отчёте
    before = {f["properties"]["id"]: (f["properties"].get("source_type"), f["properties"].get("attribution_basis"))
              for f in src["features"] if f["properties"]["level"] == "field"}
    # сначала подъядра, потом поля (поле наследует перечень подъядер)
    for f in src["features"]:
        if f["properties"]["level"] == "subcore":
            f["properties"].update(attribute_record(f["properties"], shape(f["geometry"]), objs, cities, ctree, cgeoms))
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        p.update(attribute_record(p, shape(f["geometry"]), objs, cities, ctree, cgeoms))
        p["attributed_via"] = None
        subs = [recs[k]["properties"] for k in recs if recs[k]["properties"].get("parent") == p["id"]]
        if subs:
            sub_types = [s["source_type"] for s in subs if s["source_type"] not in ("unattributed",)]
            p["subcore_types"] = sub_types
            p["objects"] = p["objects"] + [o for s in subs for o in s["objects"] if o not in p["objects"]]
            if len({t for t in sub_types if t != "city"}) >= 2:
                p["source_type"], p["source_type_ru"] = "mixed", RU["mixed"]
    # смежное поле: по снимку прямых оснований у всех полей; присвоения применяются после поиска,
    # поэтому поле, получившее соседа, само соседом не становится (цепочек нет)
    field_feats = [f for f in src["features"] if f["properties"]["level"] == "field"]
    ease = {f["properties"]["id"]: to_ease(shape(f["geometry"])) for f in field_feats}
    donors = [(f["properties"], ease[f["properties"]["id"]]) for f in field_feats
              if f["properties"]["attribution_basis"] in ADJACENT_FROM_BASES]
    plan = []
    for f in field_feats:
        hit = adjacent_donor(f["properties"], ease[f["properties"]["id"]], donors)
        if hit is not None:
            plan.append((f["properties"], hit[0], hit[1]))
    adjacent_rows = []
    for p, donor, gap in plan:
        was = (p["source_type"], p["attribution_basis"])
        p.update(adjacent_attribution(donor))
        adjacent_rows.append((p, donor, gap, was))
    path.write_text(json.dumps(src, ensure_ascii=False), encoding="utf-8")
    fields = [f["properties"] for f in src["features"] if f["properties"]["level"] == "field"]
    inside = [p for p in fields if p.get("position") == "inside_region"]
    lines = [f"# Атрибуция каталога {args.gas} {period}", "",
             f"Реестр: `docs/v3/registry/objects_v3.geojson` ({len(objs)} объектов), `cities_v3.geojson` ({len(cities)} полигонов). Радиус до пика {RADIUS_KM:g} км.",
             f"Смежное поле: зазор между полигонами не больше {ADJACENT_MAX_M:.0f} м в {v3lib.CRS} (одна ячейка 2750 м с диагональю, касание включительно), "
             "сосед того же газа с прямым основанием и большим числом ячеек, без цепочек (решение архитектора 2026-10-07).",
             f"Правило `{rule['attribution_rule_version']}`; исключено записей реестра {len(rule['registry_exclude'])} "
             f"({', '.join(rule['registry_exclude'])}); подписи содержимого реестра (sha256 канонического JSON): objects "
             f"`{rule['registry_objects_sha256'][:16]}`, cities `{rule['registry_cities_sha256'][:16]}`; имя записи из словаря "
             f"городов (`catalog_plot.KNOWN`, {len(known_places())} точек, подпись `{rule['known_names_sha256'][:16]}`) в "
             f"{rule['name_radius_km']:g} км от пика. Правило и подписи "
             f"входят в config и catalog_hash каталога (`{str((src.get('config') or {}).get('catalog_hash'))[:8]}`; решение "
             "архитектора 2026-10-10, п. 4; словарь и радиус имени с 2026-10-11).", "",
             "## Типы источников (поля)", "", "| тип | всего | внутри равнины | буфер |", "|---|---|---|---|"]
    for t in PRIORITY + ["mixed", "unattributed"]:
        n_all = sum(1 for p in fields if p["source_type"] == t)
        if n_all:
            lines.append(f"| {RU.get(t, t)} | {n_all} | {sum(1 for p in inside if p['source_type'] == t)} | {n_all - sum(1 for p in inside if p['source_type'] == t)} |")
    un = [p for p in fields if p["source_type"] == "unattributed"]
    bins = {"4-7": (4, 8), "8-15": (8, 16), "16-50": (16, 51), "> 50": (51, 10**9)}
    lines += ["", "## Неатрибутированные поля по размеру", "", "| ячеек | всего | внутри равнины |", "|---|---|---|"]
    for k, (lo, hi) in bins.items():
        sel = [p for p in un if lo <= p["cells"] < hi]
        lines.append(f"| {k} | {len(sel)} | {sum(1 for p in sel if p.get('position') == 'inside_region')} |")
    lines += ["", "## Основания", "", "| основание | полей |", "|---|---|"]
    for b, n in Counter(p["attribution_basis"] for p in fields).most_common():
        lines.append(f"| {b} | {n} |")
    lines += ["", "## Смежные поля (основание adjacent_field)", ""]
    if adjacent_rows:
        lines += ["| поле | ячеек | положение | сосед | ячеек соседа | зазор, м | тип | было (тип / основание) | застройка поля |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for p, donor, gap, was in sorted(adjacent_rows, key=lambda r: r[0]["id"]):
            lines.append(f"| {p['id']} | {p['cells']} | {p.get('position', '')} | {donor['id']} {donor['object_name']} | "
                         f"{donor['cells']} | {gap:.0f} | {p['source_type_ru']} | {RU.get(was[0], was[0])} / {was[1]} | "
                         f"{'; '.join(p.get('cities') or []) or '-'} |")
    else:
        lines.append("Нет полей с основанием «смежное поле».")
    changed = [p for p in fields if before.get(p["id"]) != (p["source_type"], p["attribution_basis"])]
    lines += ["", "## Изменения относительно входного файла (тип или основание)", ""]
    if changed:
        lines += ["| поле | было (тип / основание) | стало (тип / основание) | имя |", "|---|---|---|---|"]
        for p in sorted(changed, key=lambda p: p["id"]):
            b = before.get(p["id"], (None, None))
            lines.append(f"| {p['id']} | {RU.get(b[0], b[0])} / {b[1]} | {p['source_type_ru']} / {p['attribution_basis']} | {p['object_name']} |")
    else:
        lines.append("Тип и основание у всех полей прежние.")
    lines += ["", "## Крупнейшие поля", "", "| поле | имя | тип | объекты | основание | ячеек | уверенность |", "|---|---|---|---|---|---|---|"]
    for p in sorted(fields, key=lambda p: -p["cells"])[:40]:
        objs_s = "; ".join(o["name"] for o in p["objects"][:4]) or "-"
        lines.append(f"| {p['id']} | {p['object_name']} | {p['source_type_ru']} | {objs_s} | {p['attribution_basis']} | {p['cells']} | {p.get('confidence','')}/{p.get('position','')} |")
    out = v3lib.report_dir() / f"attribution_{args.gas}_{period}.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"атрибутировано полей {len(fields)}: " + ", ".join(f"{RU.get(t,t)} {n}" for t, n in Counter(p['source_type'] for p in fields).most_common()))
    print(f"смежное поле: {len(adjacent_rows)}: " + ", ".join(f"{p['id']} <- {d['id']} ({g:.0f} м)" for p, d, g, _ in adjacent_rows))
    print("записано ->", out.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
