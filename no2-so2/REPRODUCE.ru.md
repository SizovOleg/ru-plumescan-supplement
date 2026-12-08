# Воспроизведение результатов части NO₂/SO₂

[English version](REPRODUCE.en.md) · [Описание части](README.ru.md) · [Методика](METHODS.ru.md)

Каталог, ряды и эпизоды опубликованы в готовом виде, для работы с ними ничего запускать не нужно. Разделы 2 и 3 описывают проверку пакета и пересчёт таблиц по его файлам; раздел 4 описывает пересчёт с Google Earth Engine и его ограничения.

---

## 1. Работа с готовыми файлами

Ничего устанавливать не требуется.

| Файл | Формат | Чем открыть |
|---|---|---|
| [`data/catalog/catalog_{NO2,SO2}_2019-2025.csv`](data/catalog/) | таблица, запись на строку | табличный редактор, pandas, R |
| [`data/catalog/sources_{NO2,SO2}_2019-2025.geojson`](data/catalog/) | полигоны полей и секторов (WGS 84), конфигурация в члене `config` | QGIS, geopandas |
| [`data/series/monthly_{NO2,SO2}_2019-2025.csv`](data/series/) | запись × месяц | табличный редактор, pandas |
| [`data/episodes/episodes_{NO2,SO2}_2019-2025.csv`](data/episodes/), `.geojson` | запись эпизода на строку; точки групп в GeoJSON | то же |

Описание столбцов: [словарь данных](data/DATA_DICTIONARY.ru.md). Таблицы статьи и дополнительные таблицы: [`data/tables/`](data/tables/README.ru.md).

```python
import pandas as pd

cat = pd.read_csv("data/catalog/catalog_NO2_2019-2025.csv")
fields = cat[cat.level == "field"]                       # 243 поля; 30 секторов отбрасываются
member = pd.read_csv("data/checks/plain_membership_v350.csv")
plain_ids = member[(member.gas == "NO2") & (member.class_article == "plain")].id
plain = fields[fields.id.isin(plain_ids)]                # 151 поле равнины
print(plain.tier.value_counts())                         # catalogue 88 (основные), candidate 63 (малые)

ser = pd.read_csv("data/series/monthly_NO2_2019-2025.csv")
f001 = ser[(ser.id == "NO2-F001") & (ser.observed)]      # наблюдённые месяцы поля NO2-F001
print(f001[["year", "month", "exc", "z", "bg", "bg_mad"]].head())
```

Поля равнины отбираются по таблице принадлежности (не менее трети площади поля внутри равнины с акваторией Обской губы с Тазовской губой, [METHODS, раздел 1.1](METHODS.ru.md)); признак `position` каталога описывает положение центроида. Значения столба, фона и разброса в файлах выражены в мкмоль/м². Месяц без наблюдения хранится строкой с `observed = False` и пустыми значениями превышения, а не нулём.

---

## 2. Проверка пакета

Нужен Python 3.10 или новее; сторонние пакеты не нужны, сеть и Earth Engine не используются.

```
python no2-so2/code/py/supplement/verify_no2_so2.py
```

(из корня репозитория; скрипт можно запускать из любого каталога). Проверки:

1. sha256 файлов данных против значений, записанных в реестре чисел статьи, и связь каталога с отчётом нулевого контроля (sha256 в шапке GeoJSON);
2. числа реестра чисел статьи по всей области расчёта (методика, валидация, дополнительные таблицы), пересчитанные по самим файлам: состав каталога, типы и основания атрибуции, обеспеченность рядов, эпизоды и их ярусы, сопоставление с внешними каталогами;
3. файл табл. 1 и S9 (пять столбцов: поля равнины и вся область расчёта): столбцы равнины против отчёта [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json) и против пересчёта по GeoJSON и таблице принадлежности, столбцы всей области и таблицы S1-S8 против значений реестра чисел статьи, все против `tables_provenance.json`; развёртка каталога в CSV против GeoJSON;
4. sha256 кода против [`code/MANIFEST.json`](code/MANIFEST.json) и против sha256 скриптов, записанных в отчётах проверок;
5. полные sha256 замороженных входов (каталог, ряды, эпизоды, контур равнины, отчёт сопоставления) и числа разбора рецензии из `data/checks/review_checks_v350.json` и `data/checks/reference_chance_v350.json`;
6. числа статьи по полям равнины (результаты и табл. 1): эталон только отчёт [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json), чисел равнины в коде нет. По файлам каталога, рядов, эпизодов и отчёта появившихся полей пересчитываются и сверяются с отчётом число полей и секторов, размер и уверенность, ячейки и площадь, крупнейшее поле, типы и основания атрибуции, флаги, годы активности, обеспеченность рядов, активный сезон по годам, появившиеся и исчезнувшие поля, события и записи эпизодов по ярусам, выборка без помех, пожар рядом, медианы нормированной величины. Пары газов и их случайное ожидание проверяются на согласованность с пересчётом и с `co_occurrence_v350.json`, ступени версий L2 по всей области сверяются с `product_break_check.json`. Поля равнины берутся из таблицы принадлежности [`data/checks/plain_membership_v350.csv`](data/checks/plain_membership_v350.csv). Сверяются также правило отнесения поля к равнине (член `scope` отчёта), sha256 входов отчёта с файлами пакета и хэши происхождения с каталогом;
7. таблица принадлежности и нулевой контроль при отнесении по доле площади. Доли площади без геометрических пакетов не пересчитать, поэтому проверяется согласованность: CSV против JSON по всем строкам и столбцам; каждое поле каталога ровно одной строкой, положение, размер, тип, ячейки, площадь и флаги против каталога; класс поля против правила (не менее трети площади с акваторией, иначе класс каталога); сводка (поля равнины по газам, добавленные и исключённые поля, поля, пересекающие границу, чувствительность к порогу доли) против пересчёта по строкам; правило и состав добавленных полей в отчёте равнины против таблицы; контур акватории против правила (площадь, радиус, окно, затравка). По отчёту [`data/checks/plain_null_control_v350.json`](data/checks/plain_null_control_v350.json): провенанс и пороги против каталога, sha256 растров и числа полей по центроиду против заключительного контроля каталога, числа положительных полей по доле площади против таблицы принадлежности, отношения и интервалы 95% (Гарвуд, пересчёт без SciPy) против чисел полей, сетка порогов по центроиду против развёртки `null_control_*_2019-2025.json`, выбор порога по правилу 5% (`same_threshold_choice`);
8. рисунки в [`figures/`](figures/) против [`figures/figures_provenance.json`](figures/figures_provenance.json): sha256 PNG и SVG, скриптов и входов, лежащих в пакете (вход, записанный в пакете с CRLF, сравнивается по байтам с LF); подложка карт в пакет не входит, и проверка называет её отдельно.

Ожидаемый итог: `336 из 336 проверок пройдены`, код возврата 0.

**Окончания строк.** Часть файлов данных записана конвейером с окончаниями CRLF, и их sha256 записаны в реестре чисел статьи и в отчётах для этих байтов. Файл [`.gitattributes`](.gitattributes) запрещает git преобразовывать файлы данных, поэтому при клонировании на любой платформе байты совпадают с опубликованными. Код и документы хранятся с LF. Часть отчётов записывала sha256 скрипта по его копии с CRLF; проверка 4 учитывает оба варианта и называет, какой совпал.

---

## 3. Пересчёт таблиц и CSV по файлам пакета

Без Earth Engine и без сторонних пакетов, из каталога `no2-so2/`:

```
python code/py/supplement/export_catalog_v3.py
python code/py/supplement/build_tables_v3.py
```

Первый скрипт разворачивает GeoJSON каталога в `data/catalog/catalog_*.csv` (свойства без геометрии, списки и словари строкой JSON). Второй строит файл табл. 1 и S9 и таблицы S1-S5, S7 и S8 из файлов `data/catalog/`, `data/episodes/` и `data/checks/` и записывает `tables_provenance.json` с sha256 входов и выходов. Таблица S6 строится только при указании выборки ключом `--s-vs-mad`; выборка в пакет не входит, без ключа опубликованная `tableS6_s_vs_mad.csv` сохраняется. Повторный запуск даёт те же байты, что в пакете; проверка из раздела 2 это подтверждает.

**Отнесение полей к равнине и числа по полям равнины.** Скрипт [`code/py/v3/plain_membership_v350.py`](code/py/v3/plain_membership_v350.py) строит таблицу принадлежности полей равнине и контур акватории Обской губы с Тазовской губой ([METHODS, раздел 1.1](METHODS.ru.md)); скрипт [`code/py/v3/plain_only_v350.py`](code/py/v3/plain_only_v350.py) повторяет счётчики реестра чисел статьи на полях, отнесённых к равнине по этой таблице. Earth Engine не нужен; нужны пакеты numpy, shapely и pyproj из [`code/requirements.txt`](code/requirements.txt) и рабочий каталог из раздела 4.2 с готовыми файлами каталога, рядов, эпизодов и отчётов. Скрипты запускаются без аргументов из корня рабочего каталога, сначала таблица принадлежности:

```
python src/py/v3/plain_membership_v350.py
python src/py/v3/plain_only_v350.py
```

Входы таблицы принадлежности: `docs/v3/catalog_v350/sources_*.geojson` и контур равнины `supplement/data/zapsib_boundary.geojson`; выходы `plain_membership_v350.json`, `.csv`, `.md` и `plain_ob_bay_water_v350.geojson` в `docs/v3/catalog_v350/` (в пакете [`data/checks/`](data/checks/)). Входы чисел по равнине: `docs/v3/catalog_v350/` (`sources_*.geojson`, `monthly_*.csv`, `seasonal_cycle.json`, `product_break_check.json`, `co_occurrence_v350.json`, `appear_disappear_v350.json`, `review_checks_v350.json`, `plain_membership_v350.json`), `docs/v3/episodes_v350/episodes_*.{csv,geojson}`, `docs/v3/l2_processor_versions.json` и контур равнины; выход `plain_only_v350.md` и `.json` пишется в `docs/v3/catalog_v350/` (в пакете [`data/checks/plain_only_v350.md`](data/checks/plain_only_v350.md) и [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json)). Перед записью `plain_only_v350.py` повторяет те же счётчики на всех полях каталога и сверяет их с готовыми отчётами `seasonal_cycle.json`, `product_break_check.json`, `co_occurrence_v350.json` и `review_checks_v350.json`; при расхождении он останавливается и ничего не пишет. Повторный запуск по файлам пакета даёт те же отчёты, кроме даты запуска (член `date` в JSON и дата в тексте md).

**Рисунки статьи.** Рисунки в [`figures/`](figures/) строят скрипты [`code/py/v3/fig_v3_2_sources_map.py`](code/py/v3/fig_v3_2_sources_map.py) (рис. 1), [`fig_v3_3_seasonal.py`](code/py/v3/fig_v3_3_seasonal.py) (рис. 2), [`fig_v3_4_episodes_map.py`](code/py/v3/fig_v3_4_episodes_map.py) (рис. 3) и [`fig_v3_5_reference.py`](code/py/v3/fig_v3_5_reference.py) (рис. 4) с общим модулем [`fig_v3_common.py`](code/py/v3/fig_v3_common.py); нужны пакеты matplotlib, pandas, geopandas и pyproj из [`code/requirements.txt`](code/requirements.txt) и шрифт DejaVu Sans. Из корня рабочего каталога (раздел 4.2):

```
python src/py/v3/fig_v3_2_sources_map.py
python src/py/v3/fig_v3_3_seasonal.py
python src/py/v3/fig_v3_4_episodes_map.py
python src/py/v3/fig_v3_5_reference.py
```

Скрипты читают данные пакета по пути `supplement/no2-so2/data/`, таблицу принадлежности, контур акватории, отчёт равнины и `seasonal_cycle.json` из `docs/v3/catalog_v350/`, контур равнины из `supplement/data/`, а карты (рис. 1 и 3) ещё и подложку `data/map_layers/admin1.geojson` и `rivers.geojson` (границы субъектов GAUL 2015 и реки HydroSHEDS), которая в пакет не входит (раздел 4.4). Рисунки пишутся в `article/v3_paper/figures/`, туда же дописывается `figures_provenance.json`: номер рисунка в статье (`paper_figure`) и номер файла (`figure`), команда, версии Python и matplotlib, sha256 скрипта и входов (в git-репозитории по байтам коммита, иначе по рабочей копии с пометкой `not_from_git_head`), sha256 выходов и сверки чисел на рисунке с контрольными значениями (`checks`). Рис. 2 и 4 строятся по одному пакету.

---

## 4. Пересчёт с Google Earth Engine

### 4.1. Что нужно

| Требование | Примечание |
|---|---|
| Учётная запись Google Earth Engine и проект Google Cloud с подключённым Earth Engine API | для исследовательских целей бесплатно, после одобрения заявки |
| Python 3.12 и пакеты из [`code/requirements.txt`](code/requirements.txt) | `pip install -r no2-so2/code/requirements.txt` |
| Аутентификация | `earthengine authenticate` |

Скрипты вызывают `ee.Initialize(project="nodal-thunder-481307-u1")` и пишут ассеты под `projects/nodal-thunder-481307-u1/assets/RuPlumeScan/`. Для своего запуска замените идентификатор проекта на свой в вызовах `ee.Initialize` и в константе `PID` файла `v3lib.py`. Открытые ресурсы авторского проекта (раздел «Слои в Google Earth Engine» в [README](README.ru.md)) читаются из любого проекта по полному пути.

### 4.2. Рабочий каталог

Скрипты находят входы относительно корня рабочего каталога (`src/py/v3/` на два уровня ниже корня). Соберите его из обеих частей репозитория:

| Путь в рабочем каталоге | Откуда |
|---|---|
| `src/py/v3/` | [`code/py/v3/`](code/py/v3/) этой части |
| `src/py/rca/` | [`../code/py/rca/`](../code/py/rca/) метановой части (модуль `detection_ch4`: матрица весов кольца и множитель 1,4826) |
| `supplement/data/zapsib_boundary.geojson` | [`../data/zapsib_boundary.geojson`](../data/zapsib_boundary.geojson) |
| `docs/v3/catalog_v350/` | каталог версии 3.5.0: сюда пишутся и отсюда читаются растры устойчивости, каталог, ряды, отчёты; для шагов, начинающихся с готового каталога, скопируйте сюда `data/catalog/sources_*.geojson`, `data/series/monthly_*.csv`, `data/checks/*.json` и `data/checks/plain_ob_bay_water_v350.geojson` |
| `docs/v3/episodes_v350/` | каталог эпизодов версии 3.5.0; для шагов с готовыми эпизодами скопируйте сюда `data/episodes/*` |
| `supplement/no2-so2/data/` | [`data/`](data/) этой части; читают скрипты рисунков |
| `data/map_layers/` | подложка карт рисунков 1 и 3 (`admin1.geojson`, `rivers.geojson`); в пакет не входит |
| `docs/v3/l2_processor_versions.json` | [`data/checks/l2_processor_versions.json`](data/checks/l2_processor_versions.json): версии процессора L2 по месяцам; читают `mark_product_versions.py`, `product_break_check.py` и `plain_only_v350.py` |

Команды ниже запускаются из корня рабочего каталога.

### 4.3. Что воспроизводится из открытых данных

**Растры устойчивости.** Ресурсы `app_v350/pers_{NO2,SO2}_2019-2025` и `..._neg` совпадают с растрами, по которым собран каталог, ячейка в ячейку (семь полос: `wmax`, `z_med`, `n_obs`, `n_active_2`, `n_active_3`, `n_active_4`, `clean`). Чтобы получить их файлом, выгрузите ресурс в GeoTIFF на той же сетке: `crs = EPSG:6931`, `crsTransform = [2750, 0, 1435500, 0, -2750, 572000]`, размер 1139 × 1039 ячеек. Положите файл как `docs/v3/catalog_v350/pers_{gas}_2019-2025.tif` (отрицательный растр с суффиксом `_neg`) и рядом манифест `<имя>.tif.manifest.json`, например для NO₂:

```json
{"layers_version": "3.5.0", "gas": "NO2", "years": [2019, 2025],
 "params_hash": "a1adbc8364dbb99ed261d56ac7c5fe7051234c5aefff335344f3fc5d0b92daaa",
 "config_id": "v3-default", "algorithm_version": "3.5.0", "negate": false,
 "mode": "yearly", "min_years": 2, "build_date": "2026-10-06"}
```

(для SO₂ `params_hash` равен `572a18faa81e698e2ff8555845fd4dd4b06a5e08b1aa86bffd9c6b0262a6a754`; для отрицательного растра `"negate": true`). С этими файлами без Earth Engine выполняются:

| Шаг | Команда | Результат |
|---|---|---|
| нулевой контроль, перебор z_min | `python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025` | табл. S8 |
| заключительный контроль порога | `python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025 --check` | `null_control_*_check.json` |
| пакет чувствительности | `python src/py/v3/sensitivity_v350.py --gases NO2,SO2` | табл. S3, S4 |
| точечные замеры разбора рецензии | `python src/py/v3/review_checks_v350.py` | `review_checks_v350.json`; нужны растры устойчивости `pers_*` (раздел выше) и отчёты `null_control_*_check.json` |
| случайный уровень совпадений с внешними каталогами | `python src/py/v3/reference_chance_v350.py` | `reference_chance_v350.json`; при нулевом сдвиге счёт обязан совпасть с `reference_comparison.json` |
| нулевой контроль при отнесении по доле площади | `python src/py/v3/plain_null_control_v350.py --lower-grid` | `plain_null_control_v350.json` и `.md`; нужны также `null_control_*_check.json` и таблица принадлежности `plain_membership_v350.json` |
| сопоставление с внешними каталогами | `python src/py/v3/compare_reference_catalogs.py --period 2019-2025 --radii 25,50` | табл. S1; файлы внешних каталогов скачиваются в `data/refs/`: для Beirle et al. приложение к статье, для Fioletov et al. файл `Catalogue_SO2_2025.xls` с сайта so2.gsfc.nasa.gov; регистрация не нужна |

**Месячные слои.** Коллекции `monthly_{NO2,SO2}_v350` открыты. Из них рассчитываются растры устойчивости (`catalog_build.py --steps pers`, с ключом `--negate` отрицательный растр) и помесячные ряды записей (`--steps monthly`), а также синтетический эксперимент:

```
python src/py/v3/synthetic_injection.py --gas NO2 --years 2021-2022 --amplitudes 0,3,6,12,24
python src/py/v3/synthetic_injection.py --gas SO2 --years 2021-2022 --amplitudes 0,80,160,320,640,1280
```

**Версии процессора L2.** Таблицу версий процессора L2 по месяцам строит `python src/py/v3/l2_processor_versions.py` по метаданным гранул открытых коллекций `COPERNICUS/S5P/OFFL/L3_NO2` и `L3_SO2` (только чтение, ассеты не создаются). Готовая таблица лежит в [`data/checks/l2_processor_versions.json`](data/checks/l2_processor_versions.json); по ней `mark_product_versions.py` размечает столбец `l2_processor` рядов и член `product_break` каталога SO₂.

### 4.4. Что требует закрытых входов

Следующие входы в пакет не входят, поэтому соответствующие шаги нельзя повторить по одному пакету. Их результат записан в файлах каталога.

| Вход | Где нужен | Где виден результат |
|---|---|---|
| маска чистых ячеек `industrial/clean_mask_v35` и реестр метановой линии `industrial/source_points` | расчёт месячных слоёв (`export_monthly.py`), полоса `clean` растров устойчивости | месячные слои и растры устойчивости открыты в Earth Engine |
| реестр объектов атрибуции (`docs/v3/registry/`) | `attribute.py` | свойства `objects`, `source_type`, `attribution_basis` каталога |
| перечень районов регионального смещения SO₂ | `flag_artefacts.py` | флаг `regional_bias` |
| уровни месячной медианы для эпизодов (`episodes_v350/vm_*`) и кэш обогащения | `episodes_export.py`, `episodes_build.py` | файлы эпизодов |
| выборка для табл. S6 | `s_vs_mad_sample.py` | `tableS6_s_vs_mad.csv` |
| подложка карт `data/map_layers/admin1.geojson` и `rivers.geojson` (границы субъектов GAUL 2015 и реки HydroSHEDS) | `fig_v3_2_sources_map.py`, `fig_v3_4_episodes_map.py` | рисунки 1 и 3 в `figures/` |

Сводные числа статьи собирал скрипт `article_numbers_v350.py` по каталогу, эпизодам и промежуточным отчётам; из них в пакет не входит сравнение версий каталога, а отчёты сезонного хода, смены версий продукта, пар газов и появившихся полей лежат в `data/checks/`, потому что на них стоят числа по равнине. Числа, на которые опирается текст, пересчитывает по файлам пакета проверка из раздела 2.

### 4.5. Полная цепочка

Для полноты: так строились слои, каталог и эпизоды при наличии всех входов.

```
python src/py/v3/build_clean_mask_v35.py
python src/py/v3/export_monthly.py --gases NO2,SO2 --years 2019-2025
python src/py/v3/run_catalog_chain.py --gas NO2 --years 2019-2025
python src/py/v3/run_catalog_chain.py --gas SO2 --years 2019-2025
python src/py/v3/episodes_export.py --gases NO2,SO2 --years 2019-2025
python src/py/v3/episodes_fetch.py --gases NO2,SO2 --years 2019-2025
python src/py/v3/episodes_build.py --gas NO2 --years 2019-2025 --rule "m1:z>=17,c<=0.2" --norm month --min-clean 1000 --z-sweep 18,17,16,15,14
python src/py/v3/episodes_build.py --gas SO2 --years 2019-2025 --rule "m1:z>=12,c<=0.2" --norm month --min-clean 1000 --z-sweep 20,18,16,14,12,10
python src/py/v3/episodes_events.py
```

`run_catalog_chain.py` выполняет по порядку: растр устойчивости, сегментацию, ряды, атрибуцию, флаги артефактов, пометку версий продукта, рисунок и нулевой контроль; журнал каждого шага пишется в `docs/v3/chain_{gas}_{period}.log`. Параметры эпизодов (правило, нормировка, минимум строк 8, покрытие окна 0,5, уровень группы 4, флаги выборки без помех `aerosol_group` и `fire_near`) записаны в члене `config` файлов эпизодов. Контроль укорочения ряда SO₂ (табл. S5) выполняет `shortening_control_so2.py`.

### 4.6. Чего ожидать от повторного расчёта

- Повторный расчёт цепочки от сохранённых месячных слоёв до каталога тем же кодом воспроизвёл каталог побитно, за исключением атрибутов даты и производных от них хэшей (`run_date`, `run_id`).
- Месячные слои, рассчитанные заново, могут отличаться от опубликованных коллекций в отдельных ячейках. В синтетическом эксперименте слои считались заново без экспорта, и их z без добавленного сигнала отличались от z опубликованных слоёв более чем на 10⁻⁵ у 20,8% пар «ячейка, месяц» NO₂ и 22,4% SO₂ (наибольшее расхождение 3,40 и 3,26; восстановление сигнала при этом то же, [METHODS, раздел 11](METHODS.ru.md)). Медианный редуктор Earth Engine (`ee.Reducer.median`) на выборках больше 101 значения даёт гистограммное приближение, и M и S слоёв считаются такой медианой. Поэтому побитовая воспроизводимость действует от сохранённых месячных слоёв: для сверки с каталогом используйте опубликованные коллекции и растры устойчивости.
- Хэш параметров (`params_hash`) зависит от конфигурации слоёв; при неизменной конфигурации он совпадает с опубликованным.
