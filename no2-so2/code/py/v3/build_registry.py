"""Реестр объектов для атрибуции (change no2-so2-attribution, задача 1).

Источники:
  * `RuPlumeScan/industrial/source_points` — 532 точки проекта: нефтегаз (промыслы, факелы VIIRS),
    электростанции (GPPD), металлургия (Норильск), шахты (Кузбасс); имена в source_name / source_name_en;
  * GPPD (`WRI/GPPD/power_plants`) — станции области, если их нет в точках проекта;
  * ручной список крупных узлов NO₂/SO₂ (координаты приближённые, помечены) — MANUAL;
  * дополнение 2026-10-07 (решение архитектора 2026-10-07, п. 1 сводки
    docs/v3/catalog_v350/reviews_summary_2026-10-07.md §2): MANUAL_2026_10_07 с источником координат
    у каждой записи; исправления координат прежних записей MANUAL_COORD_FIXES и исключения
    MANUAL_EXCLUDE как явные записи с примечанием (кортежи MANUAL не переписываются);
  * города: полигоны GHSL SMOD 2020 кодов 30 (город) и 23 (плотные посёлки) с именами по словарю
    KNOWN (catalog_plot.py) и областью GAUL level 1 как запасным именем.

Выход: docs/v3/registry/objects_v3.geojson (точки, тип, имя, источник, дата),
       docs/v3/registry/cities_v3.geojson (полигоны городов).

Использование: python src/py/v3/build_registry.py [--objects-only | --cities-rename]

--cities-rename: полигоны застройки не пересобираются в GEE (тяжёлый шаг), а переименовываются по
текущему словарю KNOWN тем же правилом, что при сборке (геометрия, площадь и центроиды прежние).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import ee

ee.Initialize(project="nodal-thunder-481307-u1")

from catalog_plot import KNOWN  # noqa: E402
from coverage_census import study_area  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = _REPO_ROOT / "docs" / "v3" / "registry"
PID = "nodal-thunder-481307-u1"
SOURCE_POINTS = f"projects/{PID}/assets/RuPlumeScan/industrial/source_points"

# Типы v3 (DNA v3 §2.3): energy, metallurgy, refining, flare, gas_field, coal, city, linear, unattributed
TYPE_MAP = {("power_plant", None): "energy", ("metallurgy", None): "metallurgy", ("coal_mine", None): "coal",
            ("oil_gas", "production_field"): "gas_field", ("oil_gas", "viirs_flare_proxy"): "flare"}

# Ручной список: (имя, lon, lat, тип, примечание). Координаты приближённые (±3 км), по открытым картам.
MANUAL = [
    # Дополнение 2026-09-13 по ревью каталога 2019-2025 (docs/v3/catalog_review_2019-2025.md §14.1):
    # крупные поля без объекта, отождествлённые по промышленной географии; координаты проверены
    ("Нижний Тагил, НТМК (ЕВРАЗ)", 59.93, 57.90, "metallurgy", "Крупнейший металлургический узел Среднего Урала (доменное и коксохимич"),
    ("Алтай-Кокс (Заринск)", 84.93, 53.70, "metallurgy", "Коксохимический завод НЛМК, один из крупнейших производителей кокса в "),
    ("Барабинская ТЭЦ (Куйбышев, Новосибирская обл.)", 78.37, 55.45, "energy", "Угольная ТЭЦ, координаты по открытым источникам (55,4478 с.ш. 78,3656 "),
    ("Бийская ТЭЦ-1", 85.20, 52.53, "energy", "Одна из крупнейших ТЭЦ Алтайского края (СГК). Координаты по полигону з"),
    ("Курганская ТЭЦ-1", 65.32, 55.45, "energy", "Газовая ТЭЦ областного центра. Координаты по полигону застройки GHSL «"),
    ("Таштагол (город и железорудный рудник ЕВРАЗруды)", 87.88, 52.77, "city", "Горная Шория, железорудный рудник и городская застройка с угольным ото"),
    ("Абаза (город и Абаканский железный рудник)", 90.08, 52.65, "city", "Хакасия, шахтная добыча железной руды и обогатительная фабрика, городс"),
    ("Горно-Алтайск", 85.94, 51.97, "city", "Столица Республики Алтай, около 65 тыс. жителей, котельные на угле, зи"),
    ("Ак-Довурак (город и комбинат «Туваасбест»)", 90.59, 51.17, "city", "Западная Тыва, асбестовый горно-обогатительный комбинат и городская за"),
    ("Алтай (Зыряновск), свинцово-цинковый ГОК", 84.27, 49.72, "metallurgy", "Восточно-Казахстанская обл., рудник и обогатительная фабрика Казцинка."),
    ("Михеевский ГОК (медь, РМК)", 60.96, 53.39, "other", "Варненский район Челябинской обл., крупнейший карьер и обогатительная "),
    ("Няганская ГРЭС", 65.39, 62.14, "energy", "Газовая ГРЭС мощностью около 1,25 ГВт, пущена в 2013-2015 годах, в рее"),
    ("Семей, ТЭЦ", 80.25, 50.41, "energy", "Областной центр ВКО, угольные ТЭЦ-1 и ТЭЦ-2. Координаты по полигону за"),
    ("Кокшетау, ТЭЦ", 69.39, 53.29, "energy", "Областной центр Акмолинской обл., угольная ТЭЦ. Координаты по полигону"),
    ("Рубцовск, Южная тепловая станция", 81.21, 51.51, "energy", "Второй по величине город юга Алтайского края, угольная тепловая станци"),
    ("Медногорский медно-серный комбинат (УГМК)", 57.58, 51.41, "metallurgy", "Медногорск, Оренбургская обл., медеплавильное и сернокислотное произво"),
    ("Усинск, нефтепромысел (Лукойл-Коми)", 57.53, 66.00, "gas_field", "Усинское нефтяное месторождение и город Усинск, сжигание попутного газ"),
    ("Куюмбинское нефтегазоконденсатное месторождение (Эвенкия)", 96.54, 60.37, "gas_field", "Промысел Славнефть-Красноярскнефтегаз у посёлка Куюмба на правом берег"),
    ("Экибастузская ГРЭС-1", 75.44, 52.03, "energy", "уголь, 4 ГВт"),
    ("Экибастузская ГРЭС-2", 75.58, 52.12, "energy", "уголь"),
    ("Аксуская ГРЭС", 76.99, 52.04, "energy", "уголь"),
    ("Аксуский ферросплавный завод", 76.93, 52.03, "metallurgy", ""),
    ("Павлодарский НПЗ", 76.87, 52.36, "refining", ""),
    ("Павлодарский алюминиевый завод", 77.02, 52.33, "metallurgy", "глинозём и алюминий"),
    ("Павлодарская ТЭЦ-3", 76.93, 52.27, "energy", ""),
    ("Карагандинская ГРЭС-2 (Топар)", 72.97, 49.62, "energy", "уголь"),
    ("Темиртау, Карагандинский меткомбинат", 72.98, 50.06, "metallurgy", "сталь"),
    ("Омский НПЗ", 73.30, 55.10, "refining", ""),
    ("Омская ТЭЦ-5", 73.52, 54.95, "energy", "уголь"),
    ("Омская ТЭЦ-4", 73.28, 55.09, "energy", ""),
    ("Рефтинская ГРЭС", 61.70, 57.09, "energy", "уголь, 3,8 ГВт"),
    ("Троицкая ГРЭС", 61.65, 54.04, "energy", "уголь"),
    ("Магнитогорский меткомбинат", 59.02, 53.40, "metallurgy", "сталь"),
    ("Челябинский меткомбинат", 61.45, 55.22, "metallurgy", "сталь"),
    ("Челябинский цинковый завод", 61.40, 55.20, "metallurgy", ""),
    ("Новокузнецк, ЗСМК", 87.03, 53.85, "metallurgy", "сталь"),
    ("Новокузнецкий алюминиевый завод", 87.17, 53.80, "metallurgy", ""),
    ("Томь-Усинская ГРЭС", 87.95, 53.65, "energy", "уголь"),
    ("Беловская ГРЭС", 86.40, 54.45, "energy", "уголь"),
    ("Кемеровская ГРЭС", 86.10, 55.35, "energy", ""),
    ("Красноярский алюминиевый завод", 93.02, 56.08, "metallurgy", ""),
    ("Красноярская ТЭЦ-2", 92.92, 55.98, "energy", "уголь"),
    ("Назаровская ГРЭС", 90.40, 56.02, "energy", "уголь"),
    ("Ачинский НПЗ", 90.70, 56.20, "refining", ""),
    ("Ачинский глинозёмный комбинат", 90.52, 56.30, "metallurgy", "глинозём"),
    ("Абаканская ТЭЦ", 91.40, 53.75, "energy", ""),
    ("Кызылская ТЭЦ", 94.45, 51.72, "energy", "уголь"),
    ("Тюменская ТЭЦ-2", 65.60, 57.10, "energy", "газ"),
    ("Новосибирская ТЭЦ-5", 83.05, 55.00, "energy", "уголь"),
    ("Барнаульская ТЭЦ-3", 83.65, 53.37, "energy", "уголь"),
    ("Томская ГРЭС-2", 85.00, 56.48, "energy", ""),
    ("Усть-Каменогорский свинцово-цинковый комбинат", 82.62, 49.95, "metallurgy", ""),
    ("Усть-Каменогорская ТЭЦ", 82.60, 49.97, "energy", "уголь"),
    ("Петропавловская ТЭЦ-2", 69.12, 54.90, "energy", "уголь"),
    ("Костанайская ТЭЦ", 63.60, 53.20, "energy", ""),
    ("Астана, ТЭЦ-2", 71.40, 51.10, "energy", "уголь"),
    ("Воркутинская ТЭЦ-2", 63.95, 67.55, "energy", "уголь"),
    ("Краснотурьинск, Богословский алюминиевый завод", 60.00, 59.76, "metallurgy", ""),
    ("Серовский завод ферросплавов", 60.57, 59.62, "metallurgy", ""),
    ("Орский НПЗ", 58.55, 51.20, "refining", ""),
    ("Новотроицк, Уральская сталь", 58.30, 51.18, "metallurgy", "сталь"),
    ("Норильск, Надеждинский завод", 87.93, 69.32, "metallurgy", "медно-никелевый; внешний эталон"),
    ("Сургутская ГРЭС-2", 73.45, 61.28, "energy", "газ, 5,6 ГВт"),
    ("Сургутская ГРЭС-1", 73.50, 61.25, "energy", "газ"),
    ("Нижневартовская ГРЭС", 76.20, 60.93, "energy", "газ"),
    ("Уренгойская ГРЭС", 76.55, 66.05, "energy", "газ"),
]

# Дополнение 2026-10-07 (решение архитектора 2026-10-07, п. 1; отчёты агентов
# docs/v3/catalog_v350/so2_buffer_review.md §6.1 и south_edge_fields_review.md §7):
# (имя, lon, lat, тип v3, подтип, источник координат, зачем). Координаты по площадке объекта
# (OSM через Nominatim, GEM Global Coal Mine Tracker, реестр маски v35), а не по застройке.
MANUAL_2026_10_07_DATE = "2026-10-07"
MANUAL_2026_10_07 = [
    # Печора-Усинск и Воркута (so2_buffer_review.md §6.1)
    ("Баяндыское нефтяное месторождение, УПН (ЛУКОЙЛ-Коми)", 56.6026, 66.4311, "gas_field", "production_field",
     "координата факела VIIRS реестра маски v35 (viirs35_193539816297593); lukoil.ru, пресс-релиз 53194 "
     "(повышенный сероводород на месторождении)", "SO2-F022 (32 ячейки, wmax 3,87) без объекта"),
    ("Усинский НПЗ (комплекс подготовки и переработки нефти, Усинск)", 57.5142, 66.0251, "refining", "refinery",
     "OSM way 1287859602", "Усинский промузел был представлен одной точкой «Усинск, нефтепромысел»"),
    ("Разрез Юньягинский (Воркутауголь)", 64.4041, 67.5183, "coal", "open_pit",
     "GEM Global Coal Mine Tracker", "поля восточнее Воркуты (SO2-F089 в 13 км)"),
    ("Шахта Воргашорская (Воркутауголь)", 63.6160, 67.5953, "coal", "deep_mine",
     "GEM Global Coal Mine Tracker", "кольцо полей Воркуты"),
    ("Шахта Комсомольская (Воркутауголь)", 63.8067, 67.5498, "coal", "deep_mine",
     "GEM Global Coal Mine Tracker", "кольцо полей Воркуты"),
    ("Шахта Заполярная (Воркутауголь)", 63.7662, 67.4847, "coal", "deep_mine",
     "GEM Global Coal Mine Tracker", "кольцо полей Воркуты"),
    ("Шахта Воркутинская (Воркутауголь)", 64.0213, 67.5252, "coal", "deep_mine",
     "GEM Global Coal Mine Tracker", "кольцо полей Воркуты"),
    # Урал: медеплавильные заводы (so2_buffer_review.md §6.1)
    ("Красноуральский медеплавильный комбинат «Святогор» (УГМК)", 60.0721, 58.3500, "metallurgy", "smelter",
     "OSM way 286651810", "поле SO2-F010 названо по застройке; внешний каталог Krasnouralsk в 7 км от пика"),
    ("Кировградский медеплавильный завод (ППМ, филиал АО «Уралэлектромедь», УГМК)", 60.0796, 57.4169, "metallurgy",
     "smelter", "OSM way 87221921 «Производство полиметаллов (ППМ), филиал АО «Уралэлектромедь»» (Nominatim "
     "2026-10-07); точка внешнего каталога Kirovograd (60.0815E 57.4149N) в 0,3 км",
     "внешний каталог Kirovograd (около 100 тыс. т в год) в 4 км от поля SO2-F018"),
    ("Среднеуральский медеплавильный завод (Ревда, УГМК)", 59.8969, 56.8505, "metallurgy", "smelter",
     "OSM way 38660076", "пропуск внешнего каталога Middle-Ural"),
    ("Карабашмедь (Карабаш)", 60.2083, 55.4672, "metallurgy", "smelter",
     "OSM way 134378229", "пропуск внешнего каталога Karabash"),
    # Казахстан (so2_buffer_review.md §6.1, south_edge_fields_review.md §7)
    ("Риддер, металлургический комплекс Казцинка", 83.4940, 50.3514, "metallurgy", "smelter",
     "OSM way 441092107", "в реестрах была только Риддерская ТЭЦ (GPPD); объект внутри поля SO2-F002"),
    ("Павлодарская ТЭЦ-1 (ЖЭО-1, АО «Алюминий Казахстана»)", 77.0579, 52.2493, "energy", "coal",
     "OSM way 360045956", "станции не было в реестре: точка GPPD Pavlodar TPP-1 стоит на площадке ТЭЦ-3"),
    ("Казахстанский электролизный завод (Павлодар)", 77.1991, 52.2089, "metallurgy", "aluminium",
     "OSM way 391462081", "не было в реестре"),
    ("Угольный разрез Каражыра", 78.7303, 50.0237, "coal", "open_pit",
     "OSM way 39575731; Wikidata Q20485068", "в окрестности южных полей Иртыша (84-106 км от пиков)"),
    ("Яровое, ТЭЦ", 78.5995, 52.9184, "energy", "coal",
     "OSM node 2786401616", "поля Яровое и Славгород (NO2-F237 в 12,3 км)"),
    ("«Алтайхимпром» (Яровое)", 78.6104, 52.9224, "other", "chemical",
     "OSM way 273814601", "поля Яровое и Славгород (NO2-F237 в 11,6 км)"),
    # Север (south_edge_fields_review.md §7)
    ("УКПГ-15 и факелы (ООО «Газпром добыча Уренгой»)", 76.6637, 67.5093, "flare", "gas_processing",
     "OSM relation 18788349; OSM node 6805479896 (man_made=flare)",
     "у Тазовской губы, ближайший факел VIIRS реестра в 34 км (NO2-F187 в 24-30 км)"),
]

# Исправления координат записей MANUAL (2026-10-07): имя записи MANUAL -> (lon, lat, источник, примечание).
# Прежние координаты остаются в кортеже MANUAL и пишутся в объект как coordinates_before.
MANUAL_COORD_FIXES = {
    "Аксуская ГРЭС": (76.8785, 52.1186, "OSM way 361696782",
                      "прежняя точка в 11,6 км от площадки; GPPD Aksu Power Plant стоит у ферросплавного завода"),
    "Павлодарская ТЭЦ-3": (76.9337, 52.3663, "OSM way 863913665",
                           "прежняя точка в 10,7 км от площадки; на этой площадке стоит GPPD Pavlodar TPP-1"),
    "Павлодарский НПЗ": (76.9135, 52.3688, "OSM way 42860371", "прежняя точка в 3,1 км от площадки"),
    "Павлодарский алюминиевый завод": (77.0515, 52.2565, "OSM way 42860375",
                                       "глинозёмный завод; прежняя точка в 8,5 км от площадки"),
    "Аксуский ферросплавный завод": (76.8862, 52.0688, "OSM way 60208140", "прежняя точка в 5,3 км от площадки"),
}

# Исключения записей MANUAL (2026-10-07): имя -> (lon, lat прежней записи, примечание). Совпадение по имени
# и координате, чтобы исключение не задело другую запись с тем же именем.
MANUAL_EXCLUDE = {
    "Нижневартовская ГРЭС": (76.20, 60.93, "дубликат в 40 км от станции; верные точки есть в source_points "
                                            "(gppd_WRI1003761 76.93E 60.98N; ru_khmao_nizhnevartovskaya_grs "
                                            "76.9352E 60.9807N)"),
}


def project_points() -> list:
    fc = ee.FeatureCollection(SOURCE_POINTS).filterBounds(study_area())
    feats = fc.getInfo()["features"]
    out = []
    for f in feats:
        p = f["properties"]; lon, lat = f["geometry"]["coordinates"]
        st = p.get("source_type"); sub = p.get("source_subtype")
        typ = TYPE_MAP.get((st, sub)) or TYPE_MAP.get((st, None)) or "other"
        out.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]},
                    "properties": {"name": p.get("source_name") or p.get("source_name_en") or p.get("source_id"),
                                   "source_type": typ, "subtype": sub, "capacity_mw": p.get("capacity_mw"),
                                   "registry": "project_source_points", "source_id": p.get("source_id"),
                                   "decommissioned": p.get("decommissioned")}})
    return out


def gppd_points(existing: list) -> list:
    fc = ee.FeatureCollection("WRI/GPPD/power_plants").filterBounds(study_area())
    feats = fc.getInfo()["features"]
    have = {(round(f["geometry"]["coordinates"][0], 2), round(f["geometry"]["coordinates"][1], 2)) for f in existing}
    out = []
    for f in feats:
        p = f["properties"]; lon, lat = f["geometry"]["coordinates"]
        if (round(lon, 2), round(lat, 2)) in have or p.get("fuel1") in ("Hydro", "Nuclear", "Wind", "Solar"):
            continue
        out.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]},
                    "properties": {"name": p.get("name"), "source_type": "energy", "subtype": (p.get("fuel1") or "").lower(),
                                   "capacity_mw": p.get("capacitymw"), "registry": "gppd", "source_id": p.get("gppd_idnr")}})
    return out


def manual_points() -> list:
    """Ручной список: MANUAL с исправлениями координат и исключениями, затем дополнение 2026-10-07."""
    out = []
    used_fix, used_excl = set(), set()
    for n, lon, lat, t, note in MANUAL:
        ex = MANUAL_EXCLUDE.get(n)
        if ex is not None and (round(lon, 4), round(lat, 4)) == (round(ex[0], 4), round(ex[1], 4)):
            used_excl.add(n)
            continue
        props = {"name": n, "source_type": t, "subtype": note, "registry": "manual_2026-09-06",
                 "coordinates_source": "manual, approximate (±3 km)"}
        fix = MANUAL_COORD_FIXES.get(n)
        if fix is not None:
            used_fix.add(n)
            props.update({"coordinates_source": fix[2], "coordinates_fixed": MANUAL_2026_10_07_DATE,
                          "coordinates_before": [lon, lat], "fix_note": fix[3]})
            lon, lat = fix[0], fix[1]
        out.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]}, "properties": props})
    # исправление или исключение, не нашедшее своей записи, значит опечатку в имени: молча не пропускаем
    lost = sorted((set(MANUAL_COORD_FIXES) - used_fix) | (set(MANUAL_EXCLUDE) - used_excl))
    if lost:
        raise SystemExit(f"исправления или исключения без записи в MANUAL: {lost}")
    for n, lon, lat, t, sub, src, why in MANUAL_2026_10_07:
        out.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]},
                    "properties": {"name": n, "source_type": t, "subtype": sub,
                                   "registry": f"manual_{MANUAL_2026_10_07_DATE}", "coordinates_source": src,
                                   "note": why}})
    return out


def city_polygons() -> list:
    smod = ee.Image("JRC/GHSL/P2023A/GHS_SMOD/2020").select("smod_code")
    urban = smod.gte(21).selfMask()  # 21–23 пригороды и малые города, 30 — города
    # первая полоса — метка компонента, вторая — значение для редьюсера (макс. код SMOD)
    vec = urban.addBands(smod.rename("smod_code")).reduceToVectors(
        geometry=study_area(), scale=2000, geometryType="polygon", eightConnected=True,
        labelProperty="label", reducer=ee.Reducer.max().setOutputs(["smod"]), maxPixels=int(1e9), bestEffort=False)
    vec = vec.map(lambda f: f.set({"area_km2": f.geometry().area(100).divide(1e6),
                                   "lon": f.geometry().centroid(100).coordinates().get(0),
                                   "lat": f.geometry().centroid(100).coordinates().get(1)}))
    vec = vec.filter(ee.Filter.gte("area_km2", 4))  # от ~2×2 км застройки
    gaul = ee.FeatureCollection("FAO/GAUL/2015/level1")
    feats = vec.getInfo()["features"]
    out = []
    for f in feats:
        p = f["properties"]; lon, lat = p["lon"], p["lat"]
        nm = dictionary_name(lon, lat)
        src = "dictionary" if nm else "none"
        out.append({"type": "Feature", "geometry": f["geometry"],
                    "properties": {"name": nm, "name_source": src, "smod_max": p.get("smod"), "area_km2": round(p["area_km2"], 1),
                                   "lon": round(lon, 4), "lat": round(lat, 4), "registry": "ghsl_smod_2020"}})
    # запасное имя — область GAUL для безымянных крупных
    unnamed = [f for f in out if f["properties"]["name"] is None and f["properties"]["area_km2"] >= 30]
    if unnamed:
        pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([f["properties"]["lon"], f["properties"]["lat"]]), {"i": i})
                                    for i, f in enumerate(unnamed)])
        joined = ee.Join.saveFirst("adm").apply(pts, gaul, ee.Filter.intersects(".geo", None, ".geo")).getInfo()["features"]
        for jf in joined:
            i = jf["properties"]["i"]; adm = jf["properties"].get("adm", {}).get("properties", {})
            unnamed[i]["properties"]["name"] = f"застройка, {adm.get('ADM1_NAME', '?')}"
            unnamed[i]["properties"]["name_source"] = "gaul_level1"
    return out


CITY_NAME_MAX_KM = 25.0  # полигон получает имя ближайшей точки словаря KNOWN не дальше этого от центроида


def dictionary_name(lon: float, lat: float, known: dict | None = None) -> str | None:
    """Имя полигона застройки по словарю: ближайшая точка KNOWN не дальше CITY_NAME_MAX_KM от центроида."""
    known = KNOWN if known is None else known
    name, d = min(((n, _km(lon, lat, x, y)) for n, (x, y) in known.items()), key=lambda t: t[1])
    return name if d <= CITY_NAME_MAX_KM else None


def rename_cities(cities: list, known: dict | None = None) -> tuple[list, list]:
    """Имена прежних полигонов застройки по текущему словарю, без GEE: правило то же, что в city_polygons.

    Полигон с именем из словаря получает имя заново; без имени из словаря остаётся прежнее (GAUL или пусто).
    Геометрия, площадь и центроиды не меняются. Возвращает (полигоны, перечень изменений имён).
    """
    changed = []
    for c in cities:
        p = c["properties"]
        nm = dictionary_name(p["lon"], p["lat"], known)
        if nm is not None:
            new = (nm, "dictionary")
        elif p.get("name_source") == "dictionary":  # точку словаря убрали: имя по правилу сборки пропадает
            new = (None, "none")
        else:
            new = (p.get("name"), p.get("name_source"))
        if new != (p.get("name"), p.get("name_source")):
            changed.append({"lon": p["lon"], "lat": p["lat"], "area_km2": p.get("area_km2"),
                            "before": [p.get("name"), p.get("name_source")], "after": list(new)})
            p["name"], p["name_source"] = new
    return cities, changed


def _km(lon1, lat1, lon2, lat2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * 6371 * math.asin(math.sqrt(a))


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--objects-only", action="store_true", help="не пересобирать полигоны застройки (GEE-тяжёлый шаг)")
    ap.add_argument("--cities-rename", action="store_true",
                    help="полигоны застройки не пересобирать, а переименовать по текущему словарю KNOWN (без GEE)")
    args = ap.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    pts = project_points()
    n_proj = len(pts)
    pts += gppd_points(pts)
    pts += manual_points()
    (OUT_DIR / "objects_v3.geojson").write_text(json.dumps(
        {"type": "FeatureCollection", "features": pts, "built": time.strftime("%Y-%m-%d"),
         "sources": {"project_source_points": SOURCE_POINTS, "gppd": "WRI/GPPD/power_plants",
                     "manual": "MANUAL list in build_registry.py (MANUAL_COORD_FIXES, MANUAL_EXCLUDE, MANUAL_2026_10_07)"}},
        ensure_ascii=False), encoding="utf-8")
    from collections import Counter
    print(f"объекты: точек проекта {n_proj}, всего {len(pts)}; по типам {dict(Counter(p['properties']['source_type'] for p in pts))} | {time.time()-t0:.0f} с", flush=True)
    if args.objects_only:
        print("полигоны застройки не пересобираются (--objects-only)"); return 0
    if args.cities_rename:
        path = OUT_DIR / "cities_v3.geojson"
        doc = json.loads(path.read_text(encoding="utf-8"))
        doc["features"], changed = rename_cities(doc["features"])
        doc.setdefault("renamed", []).append({"date": time.strftime("%Y-%m-%d"), "rule": f"KNOWN, {CITY_NAME_MAX_KM:g} km",
                                              "changes": changed})
        path.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
        print(f"полигоны застройки переименованы по словарю без GEE: изменено имён {len(changed)}: "
              + "; ".join(f"{c['lon']:.2f}E {c['lat']:.2f}N {c['before'][0]} -> {c['after'][0]}" for c in changed))
        return 0
    cities = city_polygons()
    (OUT_DIR / "cities_v3.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": cities, "built": time.strftime("%Y-%m-%d")},
                                                          ensure_ascii=False), encoding="utf-8")
    named = sum(1 for c in cities if c["properties"]["name"] and c["properties"]["name_source"] == "dictionary")
    print(f"города/посёлки: {len(cities)} полигонов ≥ 8 км², с именем из словаря {named} | {time.time()-t0:.0f} с")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
