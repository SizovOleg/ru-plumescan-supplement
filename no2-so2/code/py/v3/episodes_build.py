"""Сборка каталога эпизодов NO₂/SO₂ из таблицы «источник × пролёт»: задачи 2.3, 3.1-3.2 и 4.2
change no2-so2-episodes.

Что делает. Берёт готовую таблицу `episodes_export.py` / `episodes_fetch.py`
(`docs/v3/episodes/rows_{gas}_{y0}-{y1}.csv`), отбирает по заданному правилу кандидатов в эпизоды,
обогащает каждого через `episodes_enrich.enrich_row` (группа, моли, вытянутость, ветер, флаги) и
пишет записи эпизодов с полным происхождением. Параллельно считается нулевой контроль (задача 4.2):
то же правило на отрицательных двойниках мер.

Меры строки, робастный z по источнику и само правило не переписываются: берутся функции
`episodes_calibrate` (`add_measures`, `add_z`, `eligible`, `candidate_mask`). Иначе числа этого
модуля разошлись бы с отчётом калибровки, а именно на нём архитектор выбирает порог.

Правило задаётся строкой: `"m1:z>=20,c<=0.2"` или `"m4:z>=9,c<=0.2,a>=6"`, где
`m`: мера (m1 = a_max, m2 = d_sum/n_valid, m4 = d_over_sum/n_over), `z`: порог робастного z по
распределению самого источника, `c`: верхняя граница компактности m3 = n_over/n_valid, `a`:
необязательный порог сырого пика a_max.

Нормировка (`--norm`): по чему считается распределение источника:

- `period` (по умолчанию): весь ряд источника внутри выборки; так снимались пороги 2021 и
  2019-2021;
- `month`: ряд источника внутри календарного месяца (`add_z` с ключами источник + год + месяц).
  Тонкие зимние месяцы, где у источника меньше `--min-rows` пролётов, z не получают и выпадают
  сами; сезонный ход не раздувает MAD. На NO₂ 2019-2023 перенос правила `period` z ≥ 20 дал
  13,5 % ложных против 1,4 % у `month` z ≥ 16 (`docs/v3/episodes/rule_transfer_NO2_2019-2023.md`).

Нормировка входит в каноническую строку правила (`m1:z>=16,c<=0.2,norm=month`), а значит в sha8 и
`run_id`. При `period` строка не меняется, прежние `run_id` остаются прежними.

Квота (решение архитектора 2026-09-18, `docs/DNA_v3_interview.md`). Целевые 30-100 эпизодов на газ
за семь лет и нулевой контроль считаются по эпизодам «в квоте»: тем, у которых не стоит ни один из
флагов `--quota-flags`, по умолчанию `aerosol_group` (аэрозоль по группе) и `fire_near` (очаг
FIRMS ближе 10 км от центроида группы или наветренный очаг в 25 км). Флаг `fire` (очаг в 50 км за
два дня) остаётся атрибутом записи и из квоты не исключает. Трактовка флагов: свойство отчёта, а
не отбора: состав кандидатов от `--quota-flags` не меняется; с 2026-10-11 флаги входят в
`episode_config_hash` и `run_id` (они меняют `in_quota` записей и выбор Z).

У отрицательных двойников нулевого контроля группы нет, поэтому признаки пожара считаются в точке
центроида поля источника (`wind_at` + `fire_graded`, как в `episodes_fire_base_rate.py`), а флаг
аэрозоля остаётся табличным (`aai_max_over`). Те же признаки считаются в той же точке и у
положительных записей (отдельным набором `*_field`), чтобы нулевой контроль можно было прочитать
дважды: по точке группы (так флаг стоит в записи каталога, но точки у двух сторон разные) и по
точке поля (обе стороны одинаково, но это уже не признак записи). В квоту, в `in_quota` и в
экстраполяцию входит только счёт по точке группы.

Неопределённые записи (WP5e). Табличный флаг аэрозоля читается только через
`episodes_calibrate.aerosol_from_table` и бывает неизвестен (−999 при `n_over > 0`, пустая ячейка);
флаг группы неизвестен, когда в группе нет валидного индекса. Запись, у которой хоть один флаг
квоты не определён, получает `in_quota` пусто и в счёт не входит: в отчёте «в квоте X, не в квоте
Y, не определено U», экстраполяция, доля ложных (с обеих сторон контроля) и перебор Z считаются по
определённым записям, U печатается отдельно. Числа нет только тогда, когда на стороне с записями
не определена ни одна (прогон без обогащения): ноль читался бы как «в квоте никого».

Два яруса эпизодов по перебору Z (`--z-sweep 20,18,16,14,12,10`; решение архитектора 2026-10-11,
`docs/DNA_v3_interview.md`, последняя запись, п. 1, правило `ACCEPTANCE_RULE_VERSION`). То же правило
пересобирается при каждом Z списка от строгого к мягкому. Вместо прежнего совместного условия (интервал
экстраполяции внутри 30-100 и доля ложных ≤ 5 %, выбор ближайшего к середине цели) два яруса, как у
источников каталога:

- «надёжные» (`reliable`): наименьший Z сетки, у которого доля ложных в квоте (отрицательных событий в квоте к
  положительным в квоте) по строке контроля `--gate` не больше `FALSE_SHARE_MAX` (5 %): `group`: по точке
  группы, как флаг стоит в записи каталога (решение архитектора 2026-10-08, п. 2); `field`: симметричная строка
  по точке поля;
- «кандидаты» (`candidate`): наибольший Z сетки не строже Z надёжных, у которого событий в квоте (точечный счёт
  по событиям, интервал экстраполяции справочно) не меньше `QUOTA_MIN` (30), с измеренной долей ложных рядом.
  Оговорка «не строже Z надёжных» держит ярусы вложенными: если 30 событий набираются уже при Z строже
  надёжного, порог надёжных сам выполняет оба условия и ярусы совпадают (так у NO₂, Z 17).

Файлы каталога пишутся при Z яруса «кандидаты», без него при Z надёжных; если нет ни одного яруса, при Z из
`--rule` и с пустым ярусом записей. Мягкий Z даёт надмножество кандидатов строгого, поэтому каждая запись
(и отрицательный двойник) получает `acceptance_tier`: `reliable`, если та же строка таблицы прошла правило и при
Z надёжных, иначе `candidate`; вложенность проверяется (`mark_acceptance`), иначе отказ. Версия правила, доля,
порог квоты, строка `--gate` и выбранные Z обоих ярусов входят в `episode_config` (а значит в
`episode_config_hash` и хвост `run_id` каталога); остальные Z остаются строками таблицы перебора. Если ни один Z
сетки не выполняет оба условия, отчёт пишет это как результат («единого порога нет») с измеренным разбросом
продукта из синтетики (`synthetic_v2_{gas}_2021-2022.json`). Чтобы перебор не считал одно и то же по многу раз,
ответы `enrich_row` кэшируются по ключу (источник, пролёт, T) в `docs/v3/episodes/enrich_cache_{gas}.json`;
признаки пожара в точке поля по ключу (источник, пролёт), общему для обеих сторон контроля.

Ярус записи и ярус приёмки. Норильск (`position = external_reference`) считается тем же правилом, но идёт
отдельным списком с `tier = external_reference` и в квоту не входит (design.md §2); поле `tier` этим и занято.
Ярус приёмки пишется отдельным полем `acceptance_tier`, ярус источника в каталоге полем `source_tier`.

Решения архитектора 2026-09-26 (`docs/DNA_v3_interview.md`, пять решений):

- порог нормировки пролёта `--min-clean` (по умолчанию 1000): строки с меньшим `n_clean` не
  входят в z, в кандидатов и в нулевой контроль (`cal.drop_low_clean`), число снятых строк по
  месяцам идёт в config и отчёт. Порог входит в каноническую строку правила (`nclean>=1000`), а
  значит в sha8 и `run_id`; при `--min-clean 0` строка и отбор прежние побитно;
- заплатка индекса аэрозоля `rows_{gas}_YYYY_MM.aai_patch.csv` прикладывается при загрузке
  (`cal.load_rows`), в config пишутся файл, sha256 и число заполненных ячеек по месяцам.
  Таблицу, заплатки и порог читает `cal.rule_rows`, та же функция у потребителей каталога
  (`episodes_map`, `episodes_fire_base_rate`), порог они берут из `config.min_clean`;
- события: каждая запись получает `event_id` по правилу `episodes_events` (записи одного пролёта
  с центроидами групп не дальше `LINK_KM`, одиночная связь; отрицательные двойники по пересечению
  окон полей на одном пролёте). Квота, доли ложных (все, по точке группы, симметрично),
  экстраполяция и перебор Z считаются по событиям, консервативно: событие в квоте, только если в
  квоте все его записи. Числа по записям остаются в config и в отчёте справочно;
- положение по ветру: `downwind_offset_km`, `downwind_angle_deg`, `downwind_cos` в каждой записи
  с группой (`episodes_downwind.downwind_position`, азимут истинный). Отбор от них не зависит;
  в отчёте «эпизод источника» только у полей с объектом (`source_type` не `unattributed`), у
  остальных «кратковременный шлейф в окне поля»; записи эталона (`position =
  external_reference`) ни тем ни другим не называются, у них отдельный вид «эталон Норильск».

Проверочный прогон без GEE (`--offline-cache ВЕРСИЯ`): кэш обогащения другой версии принимается
как есть, промахи кэша не досчитываются (запись остаётся необогащённой с ошибкой «нет в кэше»),
кэш не сохраняется, выход только вне `docs/v3/episodes`, в config ставится пометка. Это не выпуск
каталога: так сверяется сборка, когда версия обогащения поднята, а пересчёт ещё не разрешён.

Происхождение (CLAUDE.md §3.3). Каждая запись несёт `params_hash` и `config_id` слоёв, из которых
считалась таблица, `catalog_hash` каталога источников, `criterion` таблицы, строку правила,
`episode_criterion_version` и `run_id`. Значения читаются из
`docs/v3/episodes/rows_{gas}_{y0}-{y1}.provenance.json`; если месяцы выборки несут разные
`params_hash` или `catalog_hash`, сборка прекращается: запись без однозначного происхождения
не выдаётся.

С 2026-10-09 (слои не 3.3.0) таблицы сверяются с текущим каталогом источников по подписи окон и
`segmentation_hash` (`v3lib.check_tables_provenance`); таблица, выгруженная при прежнем `catalog_hash` тех же
полей (правка флагов, catalog_hash_history каталога), принимается с предупреждением. `catalog_hash` записей и
config это каталог источников сборки (из него имена, типы и уверенность); `tables_catalog_hash`,
`segmentation_hash` и `catalog_hash_note` в config.

С 2026-10-11 (ревью Астры 2026-10-10, P1 №7 и №8): хвост `run_id` это первые 8 знаков `episode_config_hash`
(`v3lib.episode_config_hash` блока `config.episode_config`: отбор, нормировка, обогащение, объединение событий,
квота и выбор Z, подписи входов), а не sha8 строки правила (оно остаётся в `rule_sha8`); потребители сверяют
блок и хэш (`v3lib.check_episode_config`). Уровень v_m таблиц слоёв 3.5.0 только из ассетов композита у всех
месяцев (`cal.vm_signature`; id ассетов в `config.vm_composites`); `--allow-mixed-vm` только для проб, смешение
пишется в config и отчёт. Путь кэша обогащения в config относительно корня репозитория.

Количественной оценки выброса здесь нет (CLAUDE.md §3.1): `d_sum_mol` это интеграл аномалии над
устойчивым месячным уровнем, а не эмиссия.

Вход:  docs/v3/episodes/rows_{gas}_{y0}-{y1}.csv (или месячные rows_{gas}_{yyyy}_{mm}.csv),
       docs/v3/episodes/rows_{gas}_{y0}-{y1}.provenance.json,
       docs/v3/catalog/sources_{gas}_2019-2025.geojson,
       docs/v3/episodes/expected_events.json (перечень ожиданий, не истина).
Выход: docs/v3/episodes/episodes_{gas}_{y0}-{y1}.geojson / .csv / .md

GEE используется только в обогащении и только синхронно по одному пролёту (порядка 30-100 мелких
getInfo на прогон); экспортов модуль не запускает. С `--no-enrich` модуль не трогает GEE вовсе.

Использование:
    python src/py/v3/episodes_build.py --gas NO2 --years 2019-2021 --rule "m1:z>=20,c<=0.2"
    python src/py/v3/episodes_build.py --gas NO2 --years 2019-2021 --rule "m4:z>=9,c<=0.2,a>=6"
    python src/py/v3/episodes_build.py --gas NO2 --years 2019-2021 --no-enrich
    python src/py/v3/episodes_build.py --gas NO2 --years 2019-2023 --norm month \
        --rule "m1:z>=16,c<=0.2" --z-sweep 17,16,15
    python src/py/v3/episodes_build.py --gas NO2 --years 2019-2025 --norm month \
        --rule "m1:z>=16,c<=0.2" --z-sweep 18,17,16,15,14 --gate group
    python src/py/v3/episodes_build.py --gas SO2 --years 2019-2025 --norm month \
        --rule "m1:z>=18,c<=0.2" --z-sweep 20,18,16,14,12,10 --gate group
    python src/py/v3/episodes_build.py --gas SO2 --years 2019-2025 --norm month \
        --rule "m1:z>=18,c<=0.2" --min-clean 0 --cache scratch/enrich_cache_SO2.json \
        --offline-cache episodes-enrich-2026-09-18 --out scratch/episodes_SO2_2019-2025
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
from pathlib import Path
from types import ModuleType

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import chi2
from shapely.geometry import Point, shape
from shapely.ops import transform as shp_transform

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v3lib  # noqa: E402
import episodes_calibrate as cal  # noqa: E402  меры, z по источнику и правило: одни функции

EP = cal.EP
CAT = cal.CAT
_REPO_ROOT = Path(__file__).resolve().parents[3]

EPISODE_CRITERION = "episodes-v1-2026-09-18"
WINDOW_KM = 25.0          # буфер поля каталога; та же величина, что episodes_enrich.WINDOW_KM
MATCH_KM = cal.MATCH_KM   # радиус сверки с ожиданиями, 50 км
MATCH_KM_SOFT = 100.0     # мягкий радиус для ожиданий с условной координатой
MATCH_DAYS = cal.MATCH_DAYS
CONF_LEVEL = 0.95         # уровень интервала Пуассона в нулевом контроле
MEASURE_COL = {"m1": "a_max", "m2": "d_mean", "m4": "d_over_mean"}
# по чему считается распределение источника при нормировке; ключи как в cal.add_z
NORM_KEYS = {"period": ("source_id",), "month": ("source_id", "year", "month")}
NORMALISATIONS = tuple(NORM_KEYS)
NORM_SCOPE = {"period": "источник за период выборки", "month": "источник внутри месяца"}

# квота (решение архитектора 2026-09-18): «в квоте»: запись без единого из этих флагов
QUOTA_FLAGS_DEFAULT = "aerosol_group,fire_near"
QUOTA_FLAG_FIELDS = ("aerosol", "aerosol_group", "fire", "fire_near", "edge", "edge_swath",
                     "gap", "low_coverage")
# откуда берётся флаг при разной точке замера. `group`: запись каталога (флаги сняты в центроиде
# группы). `negative`: отрицательный двойник (группы у него нет, аэрозоль табличный, а признаки
# пожара и так сняты в центроиде поля). `field`: симметричный счёт обеих сторон по центроиду поля.
# None означает «в этой точке флаг не определён»: строка контроля тогда помечается недоступной.
QUOTA_SOURCE: dict[str, dict[str, str | None]] = {
    "group": {},
    "negative": {"aerosol_group": "aerosol", "edge": None, "edge_swath": None, "gap": None,
                 "low_coverage": None},
    "field": {"aerosol_group": "aerosol", "fire_near": "fire_near_field", "fire": None,
              "edge": None, "edge_swath": None, "gap": None, "low_coverage": None},
}
TARGET = cal.TARGET                     # 30-100 эпизодов на газ за 84 месяца (design.md §2), в отчёте справочно
# правило приёмки эпизодов (решение архитектора 2026-10-11, docs/DNA_v3_interview.md, п. 1): два яруса вместо
# совместного условия «30-100 событий в квоте и доля ложных не больше 5 %»; ранжирование по середине цели снято
ACCEPTANCE_RULE_VERSION = "tiers-2026-10-11"
ACCEPTANCE_DECISION = "архитектор 2026-10-11, docs/DNA_v3_interview.md, последняя запись, п. 1"
FALSE_SHARE_MAX = 0.05                  # ярус «надёжные»: доля ложных в квоте по строке --gate не больше
QUOTA_MIN = 30                          # ярус «кандидаты»: событий в квоте не меньше
TIER_RELIABLE, TIER_CANDIDATE = "reliable", "candidate"
ACCEPTANCE_RU = {TIER_RELIABLE: "надёжные", TIER_CANDIDATE: "кандидаты"}
# по какой строке нулевого контроля считается доля ложных яруса «надёжные» (`--gate`)
GATE_SHARE = {"group": "false_share_quota", "field": "false_share_quota_field"}
GATE_LABEL = {"group": "в квоте по точке группы (каталог)",
              "field": "в квоте по точке поля (симметрично)"}
# отрицательные события в квоте той же строки и их неопределённые (ключи строки перебора)
GATE_NEGATIVES = {"group": ("negatives_quota", "negatives_quota_undetermined"),
                  "field": ("negatives_quota_field", "negatives_quota_field_undetermined")}
GATE_POSITIVES = {"group": "positives_quota", "field": "positives_quota_field"}   # знаменатель доли строки
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
# измеренный разброс продукта для текста «единого порога нет»: синтетика synthetic-v2 (кольцо S летом у чистых
# площадок); 1 DU ≈ 446 мкмоль/м² (DNA_v3.md)
NOISE_FILE = "synthetic_v2_{gas}_2021-2022.json"
UMOL_PER_DU = 446.0

CACHE_VERSION = "episodes-build-cache-1"

# Полная конфигурация выпуска (ревью Астры 2026-10-10, P1 №7): coverage, min_rows и уровень обогащения t
# записывались в config, но не входили в rule_sha8 и run_id, и разные настройки давали один run_id. Хэш
# episode_config (v3lib.episode_config_hash) стоит хвостом run_id вместо rule_sha8: строка правила входит в блок.
EPISODE_CONFIG_VERSION = "episode-config-2026-10-11"
# подписи входов из происхождения таблиц (cal.load_provenance): слои, каталог источников, сегментация, окна,
# каталог таблиц, критерий и параметры таблицы, источник уровня v_m и подпись ассетов композита
EPISODE_INPUT_KEYS = ("params_hash", "config_id", "algorithm_version", "catalog_hash", "segmentation_hash",
                      "windows_hash", "tables_catalog_hash", "criterion", "t_probe", "window_km", "stat_region",
                      "tile_scale", "vm_source", "vm_composites_sha256")

# события (решение архитектора 2026-09-26, п. 3): порог связи центроидов групп одного пролёта,
# как в episodes_events; префиксы event_id у записей и у отрицательных двойников
LINK_KM = 25.0
EVENT_PREFIX = {"positive": "EV", "negative": "NV"}
EVENT_RULE = ("событие: записи одного пролёта, центроиды групп не дальше {km:g} км (одиночная "
              "связь, ярусы не смешиваются); отрицательные двойники: записи одного пролёта с "
              "пересекающимися окнами полей; квота события консервативная: в квоте, только если в "
              "квоте все его записи, хоть одна вне квоты делает событие вне квоты, иначе хоть одна "
              "неопределённая делает его неопределённым")
# положение по ветру (п. 4): поля записи из episodes_downwind.downwind_position
DOWNWIND_FIELDS = ("downwind_offset_km", "downwind_angle_deg", "downwind_cos")
UNATTRIBUTED = "unattributed"           # source_type поля без объекта в каталоге источников
KIND_SOURCE = "эпизод источника"
KIND_PLUME = "кратковременный шлейф в окне поля"
# запись эталона (position = external_reference): вне квоты и вне деления на поля с объектом
KIND_REFERENCE = "эталон Норильск"
POSITION_REFERENCE = "external_reference"

# поля записи эпизода; порядок фиксирован, от него зависят и CSV, и побитная воспроизводимость
FIELD_UNITS = {
    "episode_id": "E-{gas}-{yyyymmdd}-{source_id}; у нулевого контроля префикс N-",
    "event_id": "событие записи: EV-{gas}-{начало пролёта}-{номер события в пролёте}; у нулевого "
                "контроля NV-; записи одного пролёта с центроидами групп не дальше 25 км (у "
                "отрицательных: пересекающиеся окна полей) несут один номер",
    "sign": "positive: эпизод, negative: срабатывание нулевого контроля на −a",
    "tier": "ярус эпизода: source (источник каталога в квоте), external_reference (Норильск вне квоты)",
    "acceptance_tier": "ярус приёмки (решение архитектора 2026-10-11, правило tiers-2026-10-11, config.acceptance): "
                       "reliable: запись проходит правило и при Z яруса «надёжные» (наименьший Z сетки с долей "
                       "ложных в квоте по строке --gate не больше 5 %); candidate: только при Z яруса «кандидаты» "
                       "(наибольший Z сетки не строже надёжных с не меньше чем 30 событиями в квоте), при котором "
                       "записан каталог; у отрицательных двойников то же по их строке таблицы; пусто: сборка без "
                       "перебора Z или ни одного яруса нет. Не путать с tier (Норильск вне квоты) и source_tier "
                       "(ярус источника в каталоге)",
    "in_quota": "запись в квоте: не стоит ни один флаг трактовки (`quota_flags` в config); "
                "пусто: хоть один флаг не определён (без обогащения, нет валидного индекса "
                "аэрозоля в группе или в таблице)",
    "source_tier": "ярус источника в каталоге: catalogue или candidate",
    "position": "положение источника: inside_region, buffer, external_reference",
    "date": "дата пролёта, UTC",
    "t": "время пролёта, мс UTC",
    "orbit": "system:index гранулы L3-продукта",
    "rule": "правило отбора в канонической записи",
    "z_rule": "робастный z по источнику для меры правила при выбранной нормировке",
    "z_period": "тот же z, но по всему ряду источника, для сравнения нормировок",
    "n_rows_month": "строк источника в этом месяце (с покрытием ≥ coverage)",
    "a_max": "мера m1: пик нормированной аномалии в окне (у отрицательных двойников −a_min)",
    "d_mean": "мера m2: d_sum / n_valid, µmol/м²",
    "compactness": "мера m3: n_over / n_valid, доля окна выше T_PROBE",
    "d_over_mean": "мера m4: d_over_sum / n_over, µmol/м²",
    "z_a_max": "z по источнику для m1",
    "z_d_mean": "z по источнику для m2",
    "z_d_over_mean": "z по источнику для m4",
    "aai_max_over": "максимум индекса поглощающего аэрозоля по пикселям выше T_PROBE (таблица)",
    "aerosol": "флаг таблицы (episodes_calibrate.aerosol_from_table): aai_max_over ≥ 1; пусто: "
               "индекс неизвестен (−999 при n_over > 0 или пустая ячейка таблицы)",
    "n_valid": "валидных пикселей окна в пролёте",
    "n_window": "всего пикселей окна",
    "coverage": "n_valid / n_window",
    "s": "робастный масштаб аномалии пролёта, µmol/м²",
    "c": "медианный сдвиг аномалии пролёта, µmol/м²",
    "n_clean": "чистых ячеек, по которым считались s и c",
    "enriched": "прошло ли обогащение по пролёту",
    "enrich_error": "текст ошибки обогащения, если оно не прошло",
    "n_groups": "связных групп с a ≥ T в окне",
    "n_px": "пикселей продукта 0,01° в крупнейшей группе",
    "group_lon_deg": "долгота центроида группы, ° в.д.",
    "group_lat_deg": "широта центроида группы, ° с.ш.",
    "group_area_km2": "площадь группы, км²",
    "d_sum_umol_m2_px": "сумма d по группе, µmol/м² × пиксель",
    "d_sum_mol": "та же сумма через площадь пикселя, моль: ИНТЕГРАЛ АНОМАЛИИ над устойчивым "
                 "месячным уровнем, не оценка эмиссии (CLAUDE.md §3.1)",
    "a_max_group": "максимум a в группе",
    "aai_max_group": "максимум индекса поглощающего аэрозоля гранулы по группе",
    "aerosol_group": "флаг обогащения: aai_max_group ≥ 1",
    "edge": "группа касается границы валидных данных пролёта: edge_swath или gap",
    "edge_swath": "группа соседствует с областью вне следа гранулы пролёта",
    "gap": "группа соседствует с маской внутри следа (облака, qa, снег, месяц без уровня)",
    "low_coverage": "валидных пикселей окна меньше половины (по сетке продукта в обогащении)",
    "fire": "очаг FIRMS в 50 км в день пролёта или накануне",
    "fire_n_px": "пикселей FIRMS в радиусе 50 км за два дня",
    "fire_t21_max_k": "максимум T21 FIRMS, К",
    "fire_dist_km": "расстояние от центроида группы до ближайшего очага FIRMS в 100 км, км",
    "fire_n_10km": "пикселей FIRMS в 10 км от центроида за два дня",
    "fire_n_25km": "пикселей FIRMS в 25 км от центроида за два дня",
    "fire_upwind_n25": "из них с наветренной стороны: азимут на очаг в ±60° от wind_from_deg",
    "fire_near": "флаг-кандидат обогащения: очаг ближе 10 км или наветренный в 25 км; "
                 "вычисляется, но в отборе не участвует",
    "fire_near_field": "тот же признак, но в центроиде поля источника, для симметричного "
                       "нулевого контроля; в `in_quota` записи не входит",
    "fire_dist_km_field": "расстояние до ближайшего очага FIRMS в 100 км от центроида поля, км",
    "fire_upwind_n25_field": "наветренных очагов в 25 км от центроида поля",
    "coverage_share": "доля валидных пикселей окна по обогащению, 0-1",
    "n_valid_px": "валидных пикселей окна по обогащению",
    "n_window_px": "всего пикселей окна по обогащению",
    "elong_ratio": "отношение осей ковариационного эллипса группы",
    "axis_deg": "азимут большой оси группы, ° от севера по часовой (ось 180°-симметрична)",
    "ellipse_sigma_major_km": "σ вдоль большой оси, км",
    "ellipse_sigma_minor_km": "σ вдоль малой оси, км",
    "wind_time_utc": "час ERA5-Land, взятый для пролёта, UTC",
    "wind_speed_ms": "скорость ветра 10 м, м/с",
    "wind_from_deg": "направление «откуда», ° от севера по часовой",
    "wind_to_deg": "направление «куда дует», ° от севера по часовой",
    "angle_axis_wind_deg": "угол между осью группы и направлением «куда дует», 0-90°",
    "downwind_offset_km": "смещение центроида группы от пика поля каталога источников, км "
                          "(азимутальная равновеликая проекция с центром в пике)",
    "downwind_angle_deg": "истинный азимут смещения от пика поля к центроиду группы минус "
                          "wind_to_deg, приведённый к -180..180° (по часовой от ветра); по модулю "
                          "меньше 90° значит с подветренной стороны; пусто без ветра",
    "downwind_cos": "косинус downwind_angle_deg: больше нуля у группы с подветренной стороны; "
                    "атрибут, в отборе и в квоте не участвует",
    "centroid_in_window": "центроид группы внутри окна источника (поле каталога + 25 км)",
    "point_source": "чем задана точка записи: group_centroid или source_field_center",
    "expected_events": "ожидания из expected_events.json, совпавшие по месту и дате (не истина)",
    "expected_events_100km": "то же при мягком радиусе 100 км, только для ожиданий с условной "
                             "координатой",
}

FIELDS = (
    "episode_id", "event_id", "sign", "tier", "acceptance_tier", "in_quota",
    "gas", "source_id", "source_name", "source_tier", "position",
    "date", "t", "orbit", "rule", "rule_measure", "normalisation", "z_rule", "z_period",
    "n_rows_month",
    "a_max", "z_a_max", "d_mean", "z_d_mean", "compactness", "d_over_mean", "z_d_over_mean",
    "aai_max_over", "aerosol", "n_valid", "n_window", "coverage", "s", "c", "n_clean",
    "enriched", "enrich_error", "n_groups", "n_px", "group_lon_deg", "group_lat_deg",
    "group_area_km2", "d_sum_umol_m2_px", "d_sum_mol", "a_max_group", "aai_max_group",
    "aerosol_group", "edge", "edge_swath", "gap", "low_coverage",
    "fire", "fire_n_px", "fire_t21_max_k",
    "fire_dist_km", "fire_n_10km", "fire_n_25km", "fire_upwind_n25", "fire_near",
    "fire_near_field", "fire_dist_km_field", "fire_upwind_n25_field",
    "coverage_share", "n_valid_px", "n_window_px", "elong_ratio", "axis_deg",
    "ellipse_sigma_major_km", "ellipse_sigma_minor_km", "wind_time_utc", "wind_speed_ms",
    "wind_from_deg", "wind_to_deg", "angle_axis_wind_deg", *DOWNWIND_FIELDS,
    "centroid_in_window", "point_source",
    "expected_events", "expected_events_100km",
    "params_hash", "config_id", "algorithm_version", "catalog_hash", "criterion",
    "episode_criterion_version", "rule_sha8", "run_id", "run_date",
)

# поля, которые берутся из ответа episodes_enrich.enrich_row; слева имя в записи эпизода
ENRICH_MAP = {
    "n_groups": "n_groups", "n_px": "n_px", "group_lon_deg": "group_lon_deg",
    "group_lat_deg": "group_lat_deg", "group_area_km2": "group_area_km2",
    "d_sum_umol_m2_px": "d_sum_umol_m2_px", "d_sum_mol": "d_sum_mol",
    "a_max_group": "a_max_group", "aai_max_group": "aai_max", "aerosol_group": "aerosol",
    "edge": "edge", "edge_swath": "edge_swath", "gap": "gap",
    "low_coverage": "low_coverage", "fire": "fire", "fire_n_px": "fire_n_px",
    "fire_t21_max_k": "fire_t21_max_k", "fire_dist_km": "fire_dist_km",
    "fire_n_10km": "fire_n_10km", "fire_n_25km": "fire_n_25km",
    "fire_upwind_n25": "fire_upwind_n25", "fire_near": "fire_near",
    "coverage_share": "coverage_share",
    "n_valid_px": "n_valid_px", "n_window_px": "n_window_px", "elong_ratio": "elong_ratio",
    "axis_deg": "axis_deg", "ellipse_sigma_major_km": "ellipse_sigma_major_km",
    "ellipse_sigma_minor_km": "ellipse_sigma_minor_km", "wind_time_utc": "wind_time_utc",
    "wind_speed_ms": "wind_speed_ms", "wind_from_deg": "wind_from_deg",
    "wind_to_deg": "wind_to_deg", "angle_axis_wind_deg": "angle_axis_wind_deg",
}

# счётчики: редьюсеры GEE отдают их как float, в записи они целые
ENRICH_COUNTS = ("n_groups", "n_px", "fire_n_px", "fire_n_10km", "fire_n_25km",
                 "fire_upwind_n25", "fire_upwind_n25_field", "n_valid_px", "n_window_px")

# поля, которые отрицательный двойник получает в точке центроида поля источника: группы у него
# нет, поэтому ни площади, ни молей, ни аэрозоля по группе тут быть не может, только ветер и огонь
NEG_FIRE_MAP = {
    "fire": "fire", "fire_n_px": "fire_n_px", "fire_t21_max_k": "fire_t21_max_k",
    "fire_dist_km": "fire_dist_km", "fire_n_10km": "fire_n_10km", "fire_n_25km": "fire_n_25km",
    "fire_upwind_n25": "fire_upwind_n25", "fire_near": "fire_near",
    "wind_time_utc": "wind_time_utc", "wind_speed_ms": "wind_speed_ms",
    "wind_from_deg": "wind_from_deg", "wind_to_deg": "wind_to_deg",
}

# те же признаки в той же точке, но у положительной записи: её собственные `fire*` сняты в
# центроиде группы, поэтому поле пишется отдельным набором `*_field` и служит только контролю
POS_FIELD_FIRE_MAP = {
    "fire_near_field": "fire_near", "fire_dist_km_field": "fire_dist_km",
    "fire_upwind_n25_field": "fire_upwind_n25",
}


# ---------------------------------------------------------------- квота

def parse_quota_flags(text: str) -> tuple[str, ...]:
    """Список флагов трактовки квоты: запись «в квоте», если не стоит ни один из них.

    Пустая строка: квота без флагов (в неё входят все кандидаты). Порядок сохраняется как задан:
    он идёт в `config` и в отчёт, чтобы трактовку можно было прочитать из самой записи.
    """
    out: list[str] = []
    for part in text.split(","):
        name = part.strip()
        if not name:
            continue
        if name not in QUOTA_FLAG_FIELDS:
            raise SystemExit(f"флаг квоты {name!r}: доступны {', '.join(QUOTA_FLAG_FIELDS)}")
        if name not in out:
            out.append(name)
    return tuple(out)


def quota_status(rec: dict, flags: tuple[str, ...], mode: str = "group") -> bool | None:
    """«В квоте»: ни один флаг трактовки не стоит; None: хоть один флаг не определён.

    `mode` задаёт точку замера (`QUOTA_SOURCE`): `group`: как в записи каталога, `negative`:
    отрицательный двойник, `field`: симметричный счёт по центроиду поля. Недоступный флаг
    возвращается как None, а не как «не стоит»: иначе прогон без обогащения молча показал бы все
    записи в квоте, а несимметричный признак дал бы ложную симметрию. Табличный `aerosol` тоже бывает
    None: индекс неизвестен (`cal.aerosol_from_table`), и это тоже «не определено», а не «аэрозоля
    нет» (WP5e: раньше табличный флаг здесь исключался из проверки на None).
    """
    src = QUOTA_SOURCE[mode]
    for flag in flags:
        key = src.get(flag, flag)
        if key is None:
            return None
        val = rec.get(key)
        if val is None:
            return None
        if val:
            return False
    return True


def quota_defined(n_records: int, n_undetermined: int) -> bool:
    """Можно ли назвать число «в квоте»: записей нет вовсе или определена хоть одна.

    Неопределённые записи в счёт не входят и печатаются отдельно (WP5e), поэтому одна запись без
    индекса аэрозоля больше не делает квоту неопределённой целиком. Числа нет, только когда на
    стороне с записями не определена ни одна (прогон без обогащения): ноль тогда читался бы как
    «в квоте никого», что неправда.
    """
    return n_records == 0 or n_undetermined < n_records


def set_quota(records: list[dict], flags: tuple[str, ...], mode: str = "group") -> None:
    """Проставляет `in_quota` в каждую запись по принятой трактовке флагов."""
    for rec in records:
        rec["in_quota"] = quota_status(rec, flags, mode)


def count_quota(records: list[dict]) -> tuple[int, int]:
    """(в квоте, не определено) по уже проставленному `in_quota`."""
    return (sum(1 for r in records if r.get("in_quota") is True),
            sum(1 for r in records if r.get("in_quota") is None))


def count_quota_mode(records: list[dict], flags: tuple[str, ...], mode: str) -> tuple[int, int]:
    """(в квоте, не определено) при другой точке замера; `in_quota` записи не трогается."""
    vals = [quota_status(r, flags, mode) for r in records]
    return sum(1 for v in vals if v is True), sum(1 for v in vals if v is None)


# ---------------------------------------------------------------- правило

def parse_rule(text: str, norm: str | None = None, min_clean: int | None = None) -> dict:
    """Правило «мера:пороги» → словарь с канонической записью и её sha8.

    Канонизация нужна для `run_id`: «m1:z>=20,c<=0.2» и «m1: z >= 20.0, c <= 0.2» должны давать
    один и тот же прогон, иначе пробелы в команде меняли бы происхождение записи.
    Разделитель дробной части: точка (запятая в правиле разделяет условия).

    Нормировка приходит ключом `--norm` или частью строки (`norm=month`), чтобы каноническую
    строку из отчёта можно было вернуть в `--rule` без потери. Если задана дважды и по-разному,
    это ошибка, а не молчаливый выбор одной из них. При `norm=period` строка не меняется: прежние
    прогоны обязаны сохранить свои `run_id`.

    Порог чистых ячеек нормировки пролёта так же: ключ `--min-clean` или `nclean>=N` в строке,
    по умолчанию `cal.MIN_CLEAN_DEFAULT`. Он меняет состав строк нормировки, а значит кандидатов,
    поэтому входит в каноническую строку и в `run_id`; при 0 строка прежняя.
    """
    if ":" not in text:
        raise SystemExit(f"правило {text!r}: ожидается вид \"m1:z>=20,c<=0.2\"")
    measure, rest = text.split(":", 1)
    measure = measure.strip()
    if measure not in MEASURE_COL:
        raise SystemExit(f"мера {measure!r}: доступны {', '.join(MEASURE_COL)} "
                         f"(m3 не мера, а ограничение компактности c)")
    ops = {"z": ">=", "c": "<=", "a": ">="}
    vals: dict[str, float | None] = {"z": None, "c": None, "a": 0.0}
    norm_in_text: str | None = None
    clean_in_text: int | None = None
    for part in rest.split(","):
        part = part.strip()
        if not part:
            continue
        if part.startswith("norm="):
            norm_in_text = part.split("=", 1)[1].strip()
            if norm_in_text not in NORMALISATIONS:
                raise SystemExit(f"нормировка {norm_in_text!r}: доступны "
                                 f"{', '.join(NORMALISATIONS)}")
            continue
        if part.startswith("nclean"):
            m = re.fullmatch(r"nclean\s*>=\s*(\d+)", part)
            if not m:
                raise SystemExit(f"условие {part!r}: ожидается nclean>=N (целое)")
            clean_in_text = int(m.group(1))
            continue
        m = re.fullmatch(r"([zca])\s*(>=|<=)\s*(-?\d+(?:\.\d+)?)", part)
        if not m:
            raise SystemExit(f"условие {part!r} не разобрано: ожидается z>=…, c<=…, a>=… "
                             f"(дробная часть через точку: запятая разделяет условия)")
        key, op, val = m.group(1), m.group(2), m.group(3)
        if op != ops[key]:
            raise SystemExit(f"условие {part!r}: для {key} ожидается {ops[key]}")
        vals[key] = float(val)
    if vals["z"] is None or vals["c"] is None:
        raise SystemExit(f"правило {text!r}: обязательны порог z и ограничение c")
    if norm is not None and norm_in_text is not None and norm != norm_in_text:
        raise SystemExit(f"нормировка задана дважды и по-разному: --norm {norm}, "
                         f"в правиле norm={norm_in_text}")
    norm = norm or norm_in_text or "period"
    if min_clean is not None and clean_in_text is not None and min_clean != clean_in_text:
        raise SystemExit(f"порог n_clean задан дважды и по-разному: --min-clean {min_clean}, "
                         f"в правиле nclean>={clean_in_text}")
    if min_clean is not None and min_clean < 0:
        raise SystemExit(f"--min-clean {min_clean}: порог не может быть отрицательным")
    n_clean = (min_clean if min_clean is not None else
               clean_in_text if clean_in_text is not None else cal.MIN_CLEAN_DEFAULT)
    canon = f"{measure}:z>={vals['z']:g},c<={vals['c']:g}"
    if vals["a"]:
        canon += f",a>={vals['a']:g}"
    if norm != "period":
        canon += f",norm={norm}"
    if n_clean > 0:
        canon += f",nclean>={n_clean}"
    return {"measure": measure, "z": float(vals["z"]), "c": float(vals["c"]),
            "a": float(vals["a"] or 0.0), "norm": norm, "min_clean": int(n_clean), "text": canon,
            "sha8": hashlib.sha256(canon.encode("utf-8")).hexdigest()[:8]}


# ---------------------------------------------------------------- вход и происхождение

def load_provenance(gas: str, years: list[int], months: list[tuple[int, int]],
                    allow_mixed_vm: bool = False) -> dict:
    """Происхождение таблиц выборки: общая с калибровкой проверка (`episodes_calibrate.load_provenance`)
    при окне сборки WINDOW_KM; уровень v_m только из ассетов композита, кроме проб с allow_mixed_vm."""
    return cal.load_provenance(gas, years, months, WINDOW_KM, allow_mixed_vm=allow_mixed_vm)


def enrich_version_for(args: argparse.Namespace) -> str | None:
    """Версия обогащения прогона для episode_config: нет обогащения None, проверочный прогон версия принятого
    кэша, иначе версия модуля episodes_enrich (импорт ленивый: ee.Initialize при загрузке, запросов нет)."""
    if args.no_enrich:
        return None
    if args.offline_cache:
        return args.offline_cache
    import episodes_enrich as enr  # noqa: PLC0415

    return enr.ENRICH_VERSION


def repo_relative(path: Path) -> str:
    """Путь для config: относительно корня репозитория (posix), если файл внутри него, иначе абсолютный.
    Так config эпизодов не несёт абсолютный путь временного worktree или основного checkout."""
    p = Path(path).resolve()
    try:
        return p.relative_to(_REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return p.as_posix()


def source_meta(gas: str) -> dict[str, dict]:
    """Поля каталога: имя, центр, полигон и окно (поле + 25 км) в градусах.

    Окно строится так же, как `episodes_enrich.source_window`: буфер в равновеликой проекции
    EPSG:6931 и обратное преобразование.
    """
    src = json.loads((CAT / f"sources_{gas}_2019-2025.geojson").read_text(encoding="utf-8"))
    fwd = Transformer.from_crs("EPSG:4326", cal.CRS_EQ, always_xy=True).transform
    inv = Transformer.from_crs(cal.CRS_EQ, "EPSG:4326", always_xy=True).transform
    out: dict[str, dict] = {}
    for f in src["features"]:
        p = f["properties"]
        if p["level"] != "field":
            continue
        poly_eq = shp_transform(fwd, shape(f["geometry"]))
        out[p["id"]] = {
            "name": p.get("object_name") or f"{p['lon']:.2f}E {p['lat']:.2f}N",
            "lon": float(p["lon"]), "lat": float(p["lat"]),
            "window": shp_transform(inv, poly_eq.buffer(WINDOW_KM * 1000)),
            # пик поля и тип источника: положение группы по ветру (решение 2026-09-26, п. 4)
            "peak_lon": None if p.get("peak_lon") is None else float(p["peak_lon"]),
            "peak_lat": None if p.get("peak_lat") is None else float(p["peak_lat"]),
            "source_type": p.get("source_type"),
        }
    return out


# ---------------------------------------------------------------- отбор и записи

def _num(x, digits: int | None = None):
    """Число в JSON-совместимом виде: numpy → python, NaN → None."""
    if x is None:
        return None
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    try:
        v = float(x)
    except (TypeError, ValueError):
        return x
    if not np.isfinite(v):
        return None
    return v if digits is None else round(v, digits)


def episode_records(el: pd.DataFrame, mask: pd.Series, rule: dict, prov: dict, run_id: str,
                    meta: dict[str, dict], tier: str, negative: bool = False) -> list[dict]:
    """Записи по маске правила: меры, их z, флаги таблицы и происхождение.

    `negative=True`: нулевой контроль (задача 4.2): те же поля, но у мер взяты отрицательные
    двойники (−a_min, −d_mean, n_under/n_valid, −d_under_sum/n_under).
    """
    suf = "_neg" if negative else ""
    z_col = f"z_{rule['measure']}{suf}"
    sub = el[mask].sort_values([z_col, "source_id", "orbit"], ascending=[False, True, True],
                               kind="mergesort")
    seen: dict[str, int] = {}
    out: list[dict] = []
    for _, r in sub.iterrows():
        sid = str(r["source_id"])
        day = r["day"]
        base = f"{'N' if negative else 'E'}-{r['gas']}-{day:%Y%m%d}-{sid}"
        # два пролёта одного дня у одного источника это разные эпизоды; id разводится суффиксом
        seen[base] = seen.get(base, 0) + 1
        eid = base if seen[base] == 1 else f"{base}-{seen[base]}"
        info = meta.get(sid, {})
        rec = {
            "episode_id": eid, "sign": "negative" if negative else "positive", "tier": tier,
            "acceptance_tier": None,  # ставится после перебора Z (mark_acceptance): ярус приёмки
            "in_quota": None,  # проставляется после обогащения: трактовка требует флагов группы
            "gas": r["gas"], "source_id": sid,
            # имя из текущего каталога источников, а не из таблицы: таблица хранит снимок object_name на момент
            # выгрузки, и после пересборки атрибуции (2026-10-07) имена месяцев разошлись бы
            "source_name": info.get("name") or r.get("source_name"),
            "source_tier": r.get("tier"), "position": r.get("position"),
            "date": f"{day:%Y-%m-%d}", "t": int(float(r["t"])), "orbit": r["orbit"],
            "rule": rule["text"], "rule_measure": rule["measure"],
            "normalisation": rule["norm"],
            # меры и z пишутся без округления: округление здесь разошлось бы с отчётом калибровки
            "z_rule": _num(r[z_col]),
            # z по всему ряду источника для сравнения нормировок; при norm=period равен z_rule
            "z_period": _num(r["z_period_neg" if negative else "z_period_pos"]),
            "n_rows_month": None if pd.isna(r["n_rows_month"]) else int(r["n_rows_month"]),
            "a_max": _num(r[f"m1{suf}"]), "z_a_max": _num(r[f"z_m1{suf}"]),
            "d_mean": _num(r[f"m2{suf}"]), "z_d_mean": _num(r[f"z_m2{suf}"]),
            "compactness": _num(r[f"m3{suf}"]),
            "d_over_mean": _num(r[f"m4{suf}"]), "z_d_over_mean": _num(r[f"z_m4{suf}"]),
            # флаг таблицы из cal.aerosol_from_table: None, если индекс неизвестен
            "aai_max_over": _num(r["aai_max_over"]), "aerosol": _num(r["aerosol"]),
            "n_valid": int(r["n_valid"]), "n_window": int(r["n_window"]),
            "coverage": _num(r["cover"]),
            "s": _num(r["s"]), "c": _num(r["c"]), "n_clean": int(r["n_clean"]),
            "enriched": False, "enrich_error": None,
            "centroid_in_window": None, "point_source": "source_field_center",
            "expected_events": [], "expected_events_100km": [],
            "params_hash": prov["params_hash"], "config_id": prov["config_id"],
            "algorithm_version": prov["algorithm_version"], "catalog_hash": prov["catalog_hash"],
            "criterion": prov["criterion"], "episode_criterion_version": EPISODE_CRITERION,
            "rule_sha8": rule["sha8"], "run_id": run_id,
            "run_date": time.strftime("%Y-%m-%d"),
        }
        for field in list(ENRICH_MAP) + list(POS_FIELD_FIRE_MAP) + list(DOWNWIND_FIELDS):
            rec.setdefault(field, None)
        rec["event_id"] = None  # проставляется после обогащения: событие склеивается по центроидам
        rec["_lon"], rec["_lat"] = info.get("lon"), info.get("lat")
        rec["_source_type"] = info.get("source_type")
        rec["_index"] = int(r.name)
        out.append(rec)
    return out


# ---------------------------------------------------------------- кэш обогащения

def load_cache(path: Path, gas: str, ident: dict | None = None) -> dict:
    """Кэш ответов обогащения: ключ (источник, пролёт, T), значение: ответ `enrich_row`.

    Нужен перебору `--z-sweep`: мягкий Z даёт надмножество кандидатов строгого, и без кэша те же
    пролёты обогащались бы заново на каждом шаге. Кэш другой версии модуля или другого газа не
    подхватывается: иначе запись каталога зависела бы от того, что лежало на диске раньше.
    """
    ident = ident or {}
    empty = {"cache_version": CACHE_VERSION, "gas": gas, "enrich_version": None,
             "rows": {}, "field_fire": {}, **ident}
    if path is None or not path.exists():
        return empty
    doc = json.loads(path.read_text(encoding="utf-8"))
    if doc.get("cache_version") != CACHE_VERSION or doc.get("gas") != gas:
        print(f"кэш {path.name}: другая версия или газ, считается заново", flush=True)
        return empty
    # кэш привязан к слоям и окнам: ответы обогащения для других окон с совпавшими id не подхватываются
    if any(doc.get(k) != v for k, v in ident.items()) and not (v3lib.ALGORITHM_VERSION == "3.3.0"
                                                              and all(doc.get(k) is None for k in ident)):
        print(f"кэш {path.name}: другие слои или окна ({ {k: str(doc.get(k))[:8] for k in ident} }), считается заново",
              flush=True)
        return empty
    doc.update(ident)
    doc.setdefault("rows", {})
    doc.setdefault("field_fire", {})
    return doc


def save_cache(path: Path, cache: dict) -> None:
    """Запись кэша на диск; каталог создаётся при необходимости."""
    if path is None:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    cache["run_date"] = time.strftime("%Y-%m-%d")
    path.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")


def _cache_check(cache: dict, enrich_version: str, path: Path) -> None:
    """Версия обогащения в кэше обязана совпадать с версией модуля: иначе кэш сбрасывается."""
    if cache.get("enrich_version") not in (None, enrich_version):
        print(f"кэш {path.name if path else ''}: версия обогащения "
              f"{cache['enrich_version']} ≠ {enrich_version}, кэш сброшен", flush=True)
        cache["rows"], cache["field_fire"] = {}, {}
    cache["enrich_version"] = enrich_version


def _cache_get(cache: dict, section: str, key: str, guard: dict) -> dict | None:
    """Запись кэша по ключу, если её входы (s, c, t) совпадают с текущей строкой."""
    got = cache.get(section, {}).get(key)
    if got is None:
        return None
    if any(got.get("in", {}).get(k) != v for k, v in guard.items()):
        return None  # та же пара (источник, пролёт), но другие входы: считаем заново
    return got["out"]


def _cache_put(cache: dict, section: str, key: str, guard: dict, out: dict) -> None:
    cache.setdefault(section, {})[key] = {"in": guard, "out": out}


# ---------------------------------------------------------------- обогащение

def _offline_miss(version: str) -> str:
    """Текст ошибки записи, которой нет в принятом кэше проверочного прогона."""
    return (f"нет в кэше обогащения версии {version}: проверочный прогон без GEE "
            f"(--offline-cache), обогащение не досчитывалось")


def enrich_records(records: list[dict], t_thresh: float, meta: dict[str, dict],
                   limit: int = 0, cache: dict | None = None,
                   offline_version: str | None = None, windows_hash: str | None = None) -> dict:
    """Обогащение по одному пролёту (синхронный GEE). Ошибка одного пролёта не роняет пакет.

    Модуль `episodes_enrich` подключается здесь, а не в шапке: он инициализирует ee при импорте,
    а прогон с `--no-enrich` не должен трогать GEE вовсе. При `offline_version` (проверочный
    прогон) модуль не подключается совсем: кэш этой версии принимается как есть, а промах кэша
    становится ошибкой записи, а не вызовом GEE.
    """
    enr = None
    version = offline_version
    if offline_version is None:
        import episodes_enrich as enr  # noqa: PLC0415  импорт ленивый: ee.Initialize при загрузке

        if enr.WINDOW_KM != WINDOW_KM:
            raise SystemExit(f"окно обогащения {enr.WINDOW_KM} км не совпадает с окном сборки "
                             f"{WINDOW_KM} км, проверка центроида была бы бессмысленной")
        version = enr.ENRICH_VERSION
    if cache is not None:
        _cache_check(cache, version, None)
    todo = records if limit <= 0 else records[:limit]
    times: list[float] = []
    ok = err = hit = 0
    for i, rec in enumerate(todo, 1):
        # версия слоёв строки из таблицы, а не из переключателя (ревью Н7): обогащение сверит её с
        # читаемыми слоями, по которым строит аномалию
        row = {"gas": rec["gas"], "source_id": rec["source_id"], "source_name": rec["source_name"],
               "t": rec["t"], "orbit": rec["orbit"], "s": rec["s"], "c": rec["c"],
               "algorithm_version": rec.get("algorithm_version"), "windows_hash": windows_hash}
        key = f"{rec['source_id']}|{rec['orbit']}|{t_thresh:g}"
        guard = {"t": rec["t"], "s": rec["s"], "c": rec["c"]}
        got = None if cache is None else _cache_get(cache, "rows", key, guard)
        cached = got is not None
        t0 = time.time()
        if not cached and enr is None:
            rec["enrich_error"] = _offline_miss(version)
            err += 1
            print(f"  [{i}/{len(todo)}] {rec['episode_id']}: нет в кэше (проверочный прогон)",
                  flush=True)
            continue
        if not cached:
            try:
                got = enr.enrich_row(row, t_thresh)
            except Exception as e:  # пролёт без гранулы или сбой GEE: пишем ошибку и идём дальше
                rec["enrich_error"] = str(e)[:400]
                err += 1
                print(f"  [{i}/{len(todo)}] {rec['episode_id']}: ошибка {str(e)[:160]}", flush=True)
                continue
            if cache is not None:
                _cache_put(cache, "rows", key, guard, got)
        dt = time.time() - t0
        if cached:
            hit += 1
        else:
            times.append(dt)
        for field, key_enr in ENRICH_MAP.items():
            val = got.get(key_enr)
            if not isinstance(val, (bool, str, type(None))):
                val = _num(val)
            if val is not None and field in ENRICH_COUNTS:
                val = int(val)
            rec[field] = val
        rec["enriched"] = True
        rec["enrich_version"] = got.get("enrich_version")
        lon, lat = rec["group_lon_deg"], rec["group_lat_deg"]
        win = (meta.get(rec["source_id"]) or {}).get("window")
        if lon is not None and lat is not None:
            rec["point_source"] = "group_centroid"
            rec["centroid_in_window"] = bool(win.contains(Point(lon, lat))) if win else None
        ok += 1
        print(f"  [{i}/{len(todo)}] {rec['episode_id']} {rec['source_name']}: "
              f"пикселей {rec['n_px']}, a_max {rec['a_max_group']}, "
              f"моль {rec['d_sum_mol']}, {'кэш' if cached else f'{dt:.0f} с'}", flush=True)
    return {"enriched": ok, "failed": err, "calls": len(todo), "from_cache": hit,
            "seconds_total": round(sum(times), 1),
            "seconds_median": round(float(np.median(times)), 1) if times else None,
            "seconds_min": round(min(times), 1) if times else None,
            "seconds_max": round(max(times), 1) if times else None}


def enrich_field_point(records: list[dict], mapping: dict[str, str], label: str,
                       cache: dict | None = None, offline_version: str | None = None) -> dict:
    """Ветер и очаги FIRMS в точке центроида поля источника для набора записей.

    Один путь на обе стороны нулевого контроля. У отрицательного двойника группы нет вовсе, и
    это его единственные признаки пожара (`mapping` = `NEG_FIRE_MAP`). У положительной записи
    признаки группы уже есть, а эти пишутся отдельным набором `*_field` (`POS_FIELD_FIRE_MAP`)
    и нужны только для симметричной строки контроля: сравнивать признак, снятый в разных точках,
    значит сравнивать разные величины (`fire_flag_base_rate.md`).

    Считается тем же способом, что в замере базовой доли (`episodes_fire_base_rate.py`):
    `wind_at` на час пролёта плюс `fire_near` и `fire_graded` в той же точке. Время берётся из
    строки таблицы (`t`), а не из разрешённой гранулы: так же, как в замере, и так же у обеих
    сторон. Кэш общий по ключу (источник, пролёт): положительная и отрицательная записи одного
    пролёта считаются один раз. `offline_version`: как в `enrich_records`, без GEE.
    """
    enr = None
    version = offline_version
    if offline_version is None:
        import episodes_enrich as enr  # noqa: PLC0415  импорт ленивый: ee.Initialize при загрузке

        version = enr.ENRICH_VERSION
    if cache is not None:
        _cache_check(cache, version, None)
    times: list[float] = []
    ok = err = hit = 0
    for i, rec in enumerate(records, 1):
        lon, lat = rec.get("_lon"), rec.get("_lat")
        if lon is None or lat is None:
            rec["enrich_error"] = "нет координат поля источника в каталоге"
            err += 1
            continue
        key = f"{rec['source_id']}|{rec['orbit']}"
        guard = {"t": rec["t"], "lon": lon, "lat": lat}
        got = None if cache is None else _cache_get(cache, "field_fire", key, guard)
        cached = got is not None
        t0 = time.time()
        if not cached and enr is None:
            rec["enrich_error"] = _offline_miss(version)
            err += 1
            print(f"  {label} [{i}/{len(records)}] {rec['episode_id']}: нет в кэше "
                  f"(проверочный прогон)", flush=True)
            continue
        if not cached:
            try:
                wind = enr.wind_at(lon, lat, rec["t"])
                fire = enr.fire_near(lon, lat, rec["t"])
                graded = enr.fire_graded(lon, lat, rec["t"], wind.get("wind_from_deg"))
            except Exception as e:  # сбой одной строки не роняет нулевой контроль
                rec["enrich_error"] = str(e)[:400]
                err += 1
                print(f"  [{i}/{len(records)}] {rec['episode_id']}: ошибка {str(e)[:160]}",
                      flush=True)
                continue
            got = {**wind, **fire, **graded}
            if cache is not None:
                _cache_put(cache, "field_fire", key, guard, got)
        dt = time.time() - t0
        if cached:
            hit += 1
        else:
            times.append(dt)
        for field, key_enr in mapping.items():
            val = got.get(key_enr)
            if not isinstance(val, (bool, str, type(None))):
                val = _num(val)
            if val is not None and field in ENRICH_COUNTS:
                val = int(val)
            rec[field] = val
        ok += 1
        print(f"  {label} [{i}/{len(records)}] {rec['episode_id']} {rec['source_name']}: "
              f"до очага {got.get('fire_dist_km')} км, рядом {got.get('fire_near')}, "
              f"{'кэш' if cached else f'{dt:.0f} с'}", flush=True)
    return {"done": ok, "failed": err, "calls": len(records), "from_cache": hit,
            "point": "source_field_center", "fields": sorted(mapping),
            "seconds_total": round(sum(times), 1)}


# ---------------------------------------------------------------- нулевой контроль

def poisson_share(k: int, n: int, conf: float = CONF_LEVEL) -> tuple[float | None, float | None]:
    """Точный интервал Пуассона (Garwood) для доли k/n.

    Та же арифметика, что в `method_note_thresholds.md`: три отрицательных поля на 120
    положительных дают долю от 0,5 % до 7,3 %.
    """
    if n <= 0:
        return None, None
    alpha = 1.0 - conf
    lo = chi2.ppf(alpha / 2, 2 * k) / 2 if k > 0 else 0.0
    hi = chi2.ppf(1 - alpha / 2, 2 * k + 2) / 2
    return lo / n, hi / n


def null_control(el: pd.DataFrame, rule: dict, prov: dict, run_id: str,
                 meta: dict[str, dict]) -> dict:
    """Задача 4.2: то же правило на отрицательных двойниках мер.

    Доля ложных = отрицательных / положительных при том же правиле (Норильск вне счёта, как и в
    квоте). Это нижняя граница доли не-эпизодов, а не FDR: контроль слеп к односторонним
    положительным структурам (дым, пожары, почвенный NOₓ) и к тому, что знаменатель содержит
    истинные эпизоды (`method_note_thresholds.md`).
    """
    pos = cal.candidate_mask(el, rule["measure"], rule["z"], rule["c"], rule["a"])
    neg = cal.candidate_mask(el, rule["measure"], rule["z"], rule["c"], rule["a"], negative=True)
    quota, neg_quota = pos & ~el["norilsk"], neg & ~el["norilsk"]
    recs = episode_records(el, neg_quota, rule, prov, run_id, meta, "source", negative=True)
    n_pos, n_neg = int(quota.sum()), int(neg_quota.sum())
    lo, hi = poisson_share(n_neg, n_pos)
    # табличный флаг трёхзначный: «без аэрозоля» это только известный индекс ниже порога
    no_aero, aero, unknown = el["aerosol"].eq(False), el["aerosol"].eq(True), el["aerosol"].isna()
    return {
        "positives": n_pos, "negatives": n_neg,
        "positives_clean": int((quota & no_aero).sum()),
        "negatives_clean": int((neg_quota & no_aero).sum()),
        "positives_aerosol": int((quota & aero).sum()), "negatives_aerosol": int((neg_quota & aero).sum()),
        "positives_aerosol_unknown": int((quota & unknown).sum()),
        "negatives_aerosol_unknown": int((neg_quota & unknown).sum()),
        "false_share": None if n_pos == 0 else round(n_neg / n_pos, 4),
        "false_share_lo": None if lo is None else round(lo, 4),
        "false_share_hi": None if hi is None else round(hi, 4),
        "conf_level": CONF_LEVEL,
        "negatives_norilsk": int((neg & el["norilsk"]).sum()),
        "rows": recs,
    }


def null_quota(nulls: dict, episodes: list[dict], flags: tuple[str, ...]) -> None:
    """Числа нулевого контроля в принятой трактовке флагов, после обогащения обеих сторон.

    Считаются две строки. Первая как в записи каталога: у положительных флаги сняты в центроиде
    группы (`in_quota`), у отрицательных в центроиде поля, потому что группы у них нет. Точки
    разные, и доля ложных такой строки смешивает признаки, снятые по-разному. Вторая считает обе
    стороны по центроиду поля (`fire_near_field` у положительных): признак один и тот же, но это
    уже не признак записи каталога, а только контроль.

    Неопределённые записи (хоть один флаг квоты не определён, например неизвестен табличный
    индекс аэрозоля у отрицательного) в долю не входят ни с одной стороны и считаются отдельно
    (WP5e). Строка помечается недоступной, а не нулём, только если на стороне с записями не
    определена ни одна (прогон без обогащения): ноль читался бы как «отрицательных нет», что
    неправда.
    """
    pos_q, pos_undef = count_quota(episodes)
    neg_q, neg_undef = count_quota(nulls["rows"])
    available = (quota_defined(len(episodes), pos_undef)
                 and quota_defined(len(nulls["rows"]), neg_undef))
    lo, hi = poisson_share(neg_q, pos_q) if available else (None, None)
    # симметричная строка: обе стороны по центроиду поля источника
    pos_f, pos_f_undef = count_quota_mode(episodes, flags, "field")
    neg_f, neg_f_undef = count_quota_mode(nulls["rows"], flags, "field")
    sym = (quota_defined(len(episodes), pos_f_undef)
           and quota_defined(len(nulls["rows"]), neg_f_undef))
    lo_f, hi_f = poisson_share(neg_f, pos_f) if sym else (None, None)
    nulls.update({
        "quota_flags": list(flags),
        "quota_available": available,
        "positives_quota": pos_q if available else None,
        "negatives_quota": neg_q if available else None,
        "quota_undetermined_positives": pos_undef,
        "quota_undetermined_negatives": neg_undef,
        "false_share_quota": None if not available or pos_q == 0 else round(neg_q / pos_q, 4),
        "false_share_quota_lo": None if lo is None else round(lo, 4),
        "false_share_quota_hi": None if hi is None else round(hi, 4),
        "quota_field_available": sym,
        "positives_quota_field": pos_f if sym else None,
        "negatives_quota_field": neg_f if sym else None,
        "quota_field_undetermined_positives": pos_f_undef,
        "quota_field_undetermined_negatives": neg_f_undef,
        "false_share_quota_field": None if not sym or pos_f == 0 else round(neg_f / pos_f, 4),
        "false_share_quota_field_lo": None if lo_f is None else round(lo_f, 4),
        "false_share_quota_field_hi": None if hi_f is None else round(hi_f, 4),
        "negatives_point": "source_field_center: у отрицательного двойника группы нет, признаки "
                           "пожара сняты в центроиде поля источника, аэрозоль табличный "
                           "aai_max_over",
        "quota_field_note": "симметричная строка: обе стороны по центроиду поля источника "
                            "(fire_near_field у положительных); в in_quota записи и в "
                            "экстраполяцию не входит",
    })


# ---------------------------------------------------------------- события (решение 2026-09-26, п. 3)

def _events_module() -> ModuleType:
    """`episodes_events` подключается лениво: он сам импортирует этот модуль в шапке."""
    import episodes_events as evt  # noqa: PLC0415  взаимный импорт: только внутри функции

    return evt


def event_groups(records: list[dict], wins: dict | None = None, link_km: float = LINK_KM,
                 negative: bool = False) -> list[list[int]]:
    """События по правилу `episodes_events`: списки индексов записей, порядок по дате и пролёту.

    Положительные: записи одного пролёта, центроиды групп не дальше `link_km`
    (`episodes_events.by_centroid`, одиночная связь); запись без центроида (не обогащена)
    остаётся отдельным событием. Ярусы не смешиваются: Норильск и источники каталога идут
    разными списками. Отрицательные двойники (группы нет): записи одного пролёта, чьи окна полей
    пересекаются (`episodes_events.by_window`, окна в `wins`).
    """
    evt = _events_module()
    if negative:
        if wins is None:
            raise ValueError("для отрицательных нужны окна полей (wins)")
        link = evt.by_window(wins)
    else:
        link = evt.by_centroid(link_km)
    return evt.make_events(records, "orbit", link)


def name_events(parts: list[tuple[list[dict], list[list[int]]]], prefix: str) -> None:
    """Проставляет `event_id`: `{prefix}-{газ}-{начало пролёта}-{номер события в пролёте}`.

    Нумерация внутри пролёта по порядку событий: дата, пролёт, сначала ярус источников, затем
    Норильск, затем меньший `source_id` первой записи. Так номер не зависит от порядка списков.
    """
    items = []
    for recs, events in parts:
        for ev in events:
            members = [recs[k] for k in ev]
            first = min(members, key=lambda r: r["source_id"])
            items.append((first["date"], first["orbit"], 0 if first["tier"] == "source" else 1,
                          first["source_id"], members))
    per_orbit: dict[str, int] = {}
    for _date, orbit, _tier, _sid, members in sorted(items, key=lambda x: x[:4]):
        per_orbit[orbit] = per_orbit.get(orbit, 0) + 1
        eid = f"{prefix}-{members[0]['gas']}-{str(orbit)[:15]}-{per_orbit[orbit]}"
        for rec in members:
            rec["event_id"] = eid


def event_stats(episodes: list[dict], negatives: list[dict], pos_ev: list[list[int]],
                neg_ev: list[list[int]], flags: tuple[str, ...], years_obs: int,
                months_obs: int, gate: str) -> dict:
    """Квота, доли ложных и экстраполяция по событиям: `episodes_events.control_block`.

    Статус записи по точке группы берётся из уже проставленного `in_quota` (у отрицательных
    режим `negative`), по точке поля пересчитывается `quota_status(..., "field")` у обеих
    сторон. Событие сводится консервативно (вариант `cons`). Неопределённые события в долю и
    экстраполяцию не входят; числа нет, только если не определено ни одно событие стороны.
    """
    evt = _events_module()
    st = {"pos_group": [r.get("in_quota") for r in episodes],
          "neg_group": [r.get("in_quota") for r in negatives],
          "pos_field": [quota_status(r, flags, "field") for r in episodes],
          "neg_field": [quota_status(r, flags, "field") for r in negatives]}
    blk = evt.control_block(pos_ev, neg_ev, st, episodes, negatives, "cons", years_obs,
                            months_obs, gate)
    defined = quota_defined(blk["n_pos"], blk["pos_q_undef"])

    def share(row: dict | None, key: str) -> float | None:
        if row is None or row[key] is None:
            return None
        return round(float(row[key]), 4)

    return {
        "events": blk["n_pos"],
        "events_quota": blk["pos_q"] if defined else None,
        "events_not_quota": blk["pos_q_out"] if defined else None,
        "events_quota_undetermined": blk["pos_q_undef"],
        "events_quota_ext_lo": blk["ext_lo"] if defined else None,
        "events_quota_ext_hi": blk["ext_hi"] if defined else None,
        "negatives": blk["n_neg"],
        "false_share": share(blk["all"], "share"),
        "false_share_lo": share(blk["all"], "lo"), "false_share_hi": share(blk["all"], "hi"),
        "quota_available": blk["quota"] is not None,
        "positives_quota": blk["pos_q"] if blk["quota"] is not None else None,
        "negatives_quota": blk["neg_q"] if blk["quota"] is not None else None,
        "quota_undetermined_positives": blk["pos_q_undef"],
        "quota_undetermined_negatives": blk["neg_q_undef"],
        "false_share_quota": share(blk["quota"], "share"),
        "false_share_quota_lo": share(blk["quota"], "lo"),
        "false_share_quota_hi": share(blk["quota"], "hi"),
        "quota_field_available": blk["field"] is not None,
        "positives_quota_field": blk["pos_f"] if blk["field"] is not None else None,
        "negatives_quota_field": blk["neg_f"] if blk["field"] is not None else None,
        "quota_field_undetermined_positives": blk["pos_f_undef"],
        "quota_field_undetermined_negatives": blk["neg_f_undef"],
        "false_share_quota_field": share(blk["field"], "share"),
        "false_share_quota_field_lo": share(blk["field"], "lo"),
        "false_share_quota_field_hi": share(blk["field"], "hi"),
        # условия правила приёмки (tier_conditions) при этом Z: доля ложных по строке --gate и число в квоте
        "false_ok": bool(blk["false_ok"]), "quota_ok": bool(blk["quota_ok"]),
    }


def events_by_year(recs: list[dict], years: list[int]) -> dict[int, tuple[int, int, int]]:
    """(событий, в квоте, не определено) по году; событие консервативно, по `event_id` записей."""
    groups: dict[str, list[dict]] = {}
    for r in recs:
        groups.setdefault(r.get("event_id") or r["episode_id"], []).append(r)
    out = {y: [0, 0, 0] for y in years}
    for members in groups.values():
        y = int(members[0]["date"][:4])
        if y not in out:
            continue
        vals = [m.get("in_quota") for m in members]
        out[y][0] += 1
        if all(v is True for v in vals):
            out[y][1] += 1
        elif not any(v is False for v in vals):
            out[y][2] += 1
    return {y: tuple(v) for y, v in out.items()}


# ---------------------------------------------------------------- положение по ветру (п. 4)

def add_downwind(records: list[dict], meta: dict[str, dict]) -> dict:
    """Поля `DOWNWIND_FIELDS` в записях с центроидом группы: `episodes_downwind.downwind_position`.

    Вектор от пика поля каталога источников до центроида группы в азимутальной равновеликой
    проекции с центром в пике (азимут истинный) против направления «куда дует» записи
    (`wind_to_deg`, ERA5-Land 10 м в центроиде группы). Это атрибут: отбор, квота и события от
    него не зависят. Модуль подключается лениво: он тянет matplotlib и geopandas.
    """
    import episodes_downwind as dwn  # noqa: PLC0415  тяжёлый импорт только при записи полей

    done = no_wind = no_peak = 0
    for rec in records:
        lon, lat = rec.get("group_lon_deg"), rec.get("group_lat_deg")
        if lon is None or lat is None:
            continue
        info = meta.get(rec["source_id"]) or {}
        if info.get("peak_lon") is None or info.get("peak_lat") is None:
            no_peak += 1
            continue
        rec.update(dwn.downwind_position(info["peak_lon"], info["peak_lat"], float(lon), float(lat),
                                         rec.get("wind_to_deg")))
        done += 1
        no_wind += rec["downwind_cos"] is None
    return {"done": done, "no_wind": no_wind, "no_peak": no_peak}


def record_kind(rec: dict) -> str | None:
    """Формулировка записи в тексте: «эпизод источника» только у поля с объектом (п. 4).

    Запись эталона (`position = external_reference`) получает свой вид «эталон Норильск», каким
    бы ни был тип её поля: ни эпизодом источника, ни кратковременным шлейфом она не называется.
    """
    if rec.get("position") == POSITION_REFERENCE:
        return KIND_REFERENCE
    stype = rec.get("_source_type")
    if stype is None:
        return None
    return KIND_PLUME if stype == UNATTRIBUTED else KIND_SOURCE


def downwind_summary(recs: list[dict]) -> list[dict]:
    """Числа раздела «положение по ветру»: поля с объектом против полей без объекта и эталон.

    Событие отнесено к полю с объектом, если хоть одна его запись у такого поля; события, где
    есть записи обоих видов, считаются отдельно (`mixed`). Записи эталона идут своей строкой
    `KIND_REFERENCE` (у списка без эталона в ней ноль записей).
    """
    ev_kinds: dict[str, set[str]] = {}
    ev_quota: dict[str, list[bool | None]] = {}
    for r in recs:
        eid = r.get("event_id") or r["episode_id"]
        ev_kinds.setdefault(eid, set()).add(record_kind(r) or "?")
        ev_quota.setdefault(eid, []).append(r.get("in_quota"))
    out = []
    for kind in (KIND_SOURCE, KIND_PLUME, KIND_REFERENCE):
        part = [r for r in recs if record_kind(r) == kind]
        with_cos = [r["downwind_cos"] for r in part if r.get("downwind_cos") is not None]
        evs = [e for e, k in ev_kinds.items() if kind in k]
        out.append({
            "kind": kind, "records": len(part),
            "records_quota": sum(1 for r in part if r.get("in_quota") is True),
            "events": len(evs), "events_mixed": sum(1 for e in evs if len(ev_kinds[e]) > 1),
            "events_quota": sum(1 for e in evs if all(v is True for v in ev_quota[e])),
            "with_wind": len(with_cos), "downwind": sum(1 for c in with_cos if c > 0),
            "mean_cos": float(np.mean(with_cos)) if with_cos else None,
            "median_offset_km": float(np.median([r["downwind_offset_km"] for r in part
                                                 if r.get("downwind_offset_km") is not None]))
            if any(r.get("downwind_offset_km") is not None for r in part) else None,
        })
    return out


# ---------------------------------------------------------------- сверка с ожиданиями

def match_events_km(rows: pd.DataFrame, events: list[dict], polys: dict, km: float) -> dict:
    """Сверка функцией калибровки при другом радиусе: радиус подменяется только на время вызова."""
    saved = cal.MATCH_KM
    cal.MATCH_KM = km
    try:
        return cal.match_events(rows, events, polys)
    finally:
        cal.MATCH_KM = saved


def conditional_coord_ids() -> set[str]:
    """Ожидания с условной координатой по тексту примечания перечня.

    Отдельного поля «точность координаты» в `expected_events.json` нет, поэтому признак снимается
    эвристикой: в примечании прямо сказано, что координата приблизительная, городская, привязана
    к ориентиру или дана с точностью до посёлка. Признак используется только для мягкого радиуса
    сверки (100 км) и ни на что в отборе эпизодов не влияет.
    """
    path = EP / "expected_events.json"
    if not path.exists():
        return set()
    doc = json.loads(path.read_text(encoding="utf-8"))
    has_coord = re.compile(r"координат", re.I)
    soft = re.compile(r"приблизит|условн|городск|привязан|с точностью|не объектов|"
                      r"не локализован|ориентир", re.I)
    out = set()
    for ev in doc.get("events", []):
        note = " ".join(str(ev.get(k) or "") for k in ("note", "magnitude_words"))
        if has_coord.search(note) and soft.search(note):
            out.add(ev["id"])
    return out


# ---------------------------------------------------------------- вывод

def to_feature(rec: dict) -> dict:
    """Точка записи: центроид группы, если обогащение прошло, иначе центр поля каталога."""
    lon, lat = rec.get("group_lon_deg"), rec.get("group_lat_deg")
    if lon is None or lat is None:
        lon, lat = rec.get("_lon"), rec.get("_lat")
    geom = None if lon is None or lat is None else {
        "type": "Point", "coordinates": [round(float(lon), 4), round(float(lat), 4)]}
    props = {k: rec.get(k) for k in FIELDS if k in rec}
    if rec.get("enrich_version"):
        props["enrich_version"] = rec["enrich_version"]
    return {"type": "Feature", "geometry": geom, "properties": props}


def write_outputs(prefix: Path, features: list[dict], config: dict, nulls: dict,
                  events_block: dict, runtime: dict | None) -> tuple[Path, Path]:
    """GeoJSON коллекции и плоский CSV тех же записей."""
    doc = {"type": "FeatureCollection", "features": features, "config": config,
           "null_control": nulls, "expected_events": events_block, "field_units": FIELD_UNITS}
    if runtime is not None:
        # блок времени пишется только при обогащении: без него повтор прогона побитно совпадает
        doc["runtime"] = runtime
    # комплект пишется во временные файлы и подменяется целиком, рядом общий манифест с sha256 обоих файлов:
    # прерванная запись не оставит новый GeoJSON со старым CSV (ревью Астры 2026-09-30, A-P0-5)
    gj = prefix.with_suffix(".geojson")
    csv_path = prefix.with_suffix(".csv")
    gj_tmp, csv_tmp = gj.with_name(gj.name + ".tmp"), csv_path.with_name(csv_path.name + ".tmp")
    gj_tmp.write_text(json.dumps(doc, ensure_ascii=False, indent=1), encoding="utf-8")
    with csv_tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(FIELDS), extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for f in features:
            row = dict(f["properties"])
            for key in ("expected_events", "expected_events_100km"):
                row[key] = " ".join(row.get(key) or [])
            w.writerow(row)
    man = v3lib.manifest_path(gj)
    if man.exists():
        man.unlink()  # старый манифест не должен подтверждать новый комплект, пока тот не дописан
    gj_tmp.replace(gj)
    csv_tmp.replace(csv_path)
    v3lib.write_manifest(gj, {"geojson_sha256": v3lib.file_sha256(gj), "csv_sha256": v3lib.file_sha256(csv_path),
                              **{k: config.get(k) for k in v3lib.EPISODE_PROV_KEYS},
                              "windows_hash": config.get("windows_hash"), "run_id": config.get("run_id")})
    return gj, csv_path


def _pct1(x: float | None) -> str:
    """Доля в процентах с одним знаком: у малых чисел `cal._pct` схлопывает границу интервала в 0 %."""
    if x is None:
        return "-"
    s = f"{100 * float(x):.1f}".rstrip("0").rstrip(".")
    return (s + " %").replace(".", ",")


def _flags_text(rec: dict) -> str:
    """Короткая запись флагов для таблицы отчёта."""
    if not rec.get("enriched"):
        return "аэрозоль (без обогащения)" if rec.get("aerosol") else "- (без обогащения)"
    parts = []
    if rec.get("aerosol"):
        parts.append("аэрозоль")
    if rec.get("aerosol_group") and not rec.get("aerosol"):
        parts.append("аэрозоль(гр.)")
    if rec.get("aerosol_group") is None:
        parts.append("аэрозоль(гр.) неизв.")  # в группе нет валидного индекса: квота не определена
    if rec.get("fire_near"):
        parts.append("пожар рядом")
    elif rec.get("fire"):
        parts.append("пожар")
    if rec.get("edge"):
        parts.append("край")
    if rec.get("low_coverage"):
        parts.append("покрытие")
    return ", ".join(parts) or "-"


def _quota_text(value: bool | None) -> str:
    """«В квоте» словом: недоступность отличается от «нет» (флаг мог не считаться)."""
    return "-" if value is None else ("да" if value else "нет")


def _count_undet(count: int | None, undet: int) -> str:
    """Число в квоте с пометкой неопределённых: «14 (не опр. 2)»; «-», если числа нет."""
    if count is None:
        return "-"
    return f"{count} (не опр. {undet})" if undet else str(count)


def tier_text(value: str | None) -> str:
    """Ярус приёмки словом: «надёжные», «кандидаты»; «нет», если ярус не определён."""
    return ACCEPTANCE_RU.get(value or "", "нет")


def episodes_table(recs: list[dict], title_num: bool = True) -> list[str]:
    """Таблица эпизодов отчёта: дата, источник, событие, ярус приёмки, z, группа, моли, ветер, флаги, вид записи.

    «Ось к ветру»: угол оси группы к направлению «куда дует» (0-90°); «cos смещения»: косинус
    угла смещения от пика поля к центроиду группы относительно ветра (`downwind_cos`).
    """
    lines = ["| № | дата | источник | событие | ярус приёмки | z | строк в месяце | a_max | группа, пикс. | моль | "
             "ось к ветру | cos смещения | флаги | в квоте | вид записи | ожидание |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(recs, 1):
        hit = " ".join(r.get("expected_events") or []) or "нет"
        cos = r.get("downwind_cos")
        lines.append(
            f"| {i if title_num else ''} | {r['date']} | {r['source_name']} ({r['source_id']}) | "
            f"{r.get('event_id') or 'нет'} | {tier_text(r.get('acceptance_tier'))} | "
            f"{cal._n(r['z_rule'])} | {r.get('n_rows_month') or 'нет'} | {cal._n(r['a_max'])} | "
            f"{'нет' if r.get('n_px') is None else int(r['n_px'])} | "
            f"{cal._n(r.get('d_sum_mol'), 0)} | {cal._n(r.get('angle_axis_wind_deg'), 0)} | "
            f"{'нет' if cos is None else cal._n(cos, 2)} | "
            f"{_flags_text(r)} | {_quota_text(r.get('in_quota'))} | {record_kind(r) or 'нет'} | "
            f"{hit} |")
    return lines


def tier_mark(z: float, acc: dict | None) -> str:
    """Пометка строки перебора ярусом: «надёжные и кандидаты», «надёжные», «кандидаты» или пусто."""
    if not acc:
        return ""
    parts = [ACCEPTANCE_RU[t] for t, key in ((TIER_RELIABLE, "z_reliable"), (TIER_CANDIDATE, "z_candidate"))
             if acc.get(key) is not None and float(acc[key]) == float(z)]
    return " и ".join(parts)


def _yes(flag: bool) -> str:
    return "да" if flag else "нет"


def _share_ci(share: float | None, lo: float | None, hi: float | None) -> str:
    """Доля с интервалом: «3,9 % (0,5-13,9 %)»; «нет», если доли нет."""
    if share is None:
        return "нет"
    return f"{_pct1(share)} ({_pct1(lo)}-{_pct1(hi)})"


def z_sweep_block(sweep: dict, cfg: dict) -> list[str]:
    """Таблица перебора Z с условиями правила приёмки и пометкой ярусов (`--z-sweep`)."""
    acc = cfg.get("acceptance")
    gate = sweep["gate"]
    L = ["### Перебор Z и ярусы приёмки (`--z-sweep`)", ""]
    L.append(f"Правило `{cfg['rule_measure']}:z>=Z,c<={cfg['c']:g}"
             + (f",a>={cfg['a']:g}" if cfg["a"] else "")
             + (f",norm={cfg['normalisation']}" if cfg["normalisation"] != "period" else "")
             + (f",nclean>={cfg['min_clean']}" if cfg.get("min_clean") else "")
             + "` пересобрано при Z = "
             + ", ".join(f"{z:g}" for z in sweep["z_values"]) + ".")
    L.append("")
    L.append(f"**Правило приёмки** `{ACCEPTANCE_RULE_VERSION}` ({ACCEPTANCE_DECISION}; заменяет совместное условие "
             f"«{TARGET[0]}-{TARGET[1]} событий в квоте и доля ложных не больше {_pct1(FALSE_SHARE_MAX)}» и выбор Z по "
             f"середине цели): ярус «надёжные» при наименьшем Z сетки, у которого доля ложных в квоте по строке "
             f"«{GATE_LABEL[gate]}» не больше {_pct1(FALSE_SHARE_MAX)}; ярус «кандидаты» при наибольшем Z сетки, не "
             f"строже Z надёжных, у которого событий в квоте не меньше {QUOTA_MIN}, с измеренной долей ложных рядом. "
             "Каталог записан при Z яруса «кандидаты» (без него при Z надёжных), каждая запись несёт ярус в поле "
             "`acceptance_tier`. **Счёт по событиям** (решение архитектора 2026-09-26): кандидаты, квота, "
             "отрицательные, доли и экстраполяция считаются по событиям, консервативно; через косую черту те же "
             "числа по записям справочно. Доля ложных в квоте: отрицательные события в квоте к положительным в "
             "квоте. Интервал экстраполяции на 7 лет справочный, в правило он не входит. Строки без пометки яруса "
             "справочные, их записи никуда не выгружались.")
    L.append("")
    L.append(f"**Доля ложных яруса «надёжные» по строке «{GATE_LABEL[gate]}»** (`--gate {gate}`): доля по точке "
             "группы в первой таблице, по точке поля во второй; число событий в квоте в обоих случаях по точке "
             "группы, как `in_quota` записей.")
    L.append("")
    L.append("| Z | кандидатов: события / записи | в квоте: события / записи | отрицательных: "
             "события / записи | отрицательных событий в квоте | доля ложных в квоте: события / "
             f"записи | доля ложных, все события | на 7 лет по событиям в квоте | по записям в "
             f"квоте | доля ≤ {_pct1(FALSE_SHARE_MAX)} (строка `{gate}`) | в квоте ≥ {QUOTA_MIN} | ярус |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sweep["rows"]:
        mark = tier_mark(r["z"], acc)
        false_ok, quota_ok = tier_conditions(r, gate)
        rec = r.get("records") or {}
        nq = _count_undet(r["negatives_quota"], r["negatives_quota_undetermined"])
        share = "нет" if r["false_share_quota"] is None else _pct1(r["false_share_quota"])
        share_rec = ("нет" if rec.get("false_share_quota") is None
                     else _pct1(rec["false_share_quota"]))
        share_all = "нет" if r["false_share"] is None else _pct1(r["false_share"])
        q_rec = _count_undet(rec.get("episodes_quota"), rec.get("episodes_quota_undetermined") or 0)
        L.append(f"| {r['z']:g}{f' ({mark})' if mark else ''} | {r['episodes']} / {rec.get('episodes')} | "
                 f"{_count_undet(r['episodes_quota'], r['episodes_quota_undetermined'])} / {q_rec} | "
                 f"{r['negatives']} / {rec.get('negatives')} | {nq} | {share} / {share_rec} | "
                 f"{share_all} | {cal._n(r['quota_ext_lo'], 1)}-{cal._n(r['quota_ext_hi'], 1)} | "
                 f"{cal._n(rec.get('quota_ext_lo'), 1)}-{cal._n(rec.get('quota_ext_hi'), 1)} | "
                 f"{_yes(false_ok)} | {_yes(quota_ok)} | {mark or 'нет'} |")
    L.append("")
    L += undetermined_lines(sweep["rows"], "episodes_quota_undetermined",
                            "negatives_quota_undetermined", "по точке группы")
    L.append("")
    L.append("Симметричный контроль по точке поля при тех же Z, по событиям (в квоту записи не "
             "входит, см. §3):")
    L.append("")
    L.append("| Z | положительных событий в квоте по полю | отрицательных событий | доля ложных: "
             "события / записи |")
    L.append("|---|---|---|---|")
    for r in sweep["rows"]:
        rec = r.get("records") or {}
        pf = _count_undet(r["positives_quota_field"], r["positives_quota_field_undetermined"])
        nf = _count_undet(r["negatives_quota_field"], r["negatives_quota_field_undetermined"])
        fs, fs_rec = r["false_share_quota_field"], rec.get("false_share_quota_field")
        L.append(f"| {r['z']:g} | {pf} | {nf} | {'нет' if fs is None else _pct1(fs)} / "
                 f"{'нет' if fs_rec is None else _pct1(fs_rec)} |")
    L.append("")
    L += undetermined_lines(sweep["rows"], "positives_quota_field_undetermined",
                            "negatives_quota_field_undetermined", "по точке поля")
    return L


def tiers_block(cfg: dict, sweep: dict) -> list[str]:
    """Раздел «Ярусы»: оба Z, события и записи в квоте, доля ложных с интервалом, статус; при отсутствии единого
    порога раздел «Результат: единого порога нет» с таблицей условий и измеренным разбросом продукта."""
    acc = cfg["acceptance"]
    gate, gas = acc["gate"], GAS_RU.get(cfg["gas"], cfg["gas"])
    other = acc.get("other_gate") or {}
    o_gate = other.get("gate")
    o_key = GATE_SHARE[o_gate] if o_gate else None
    cat = acc["catalog"]
    L = ["### Ярусы", ""]
    L.append(f"Доля ложных по строке «{GATE_LABEL[gate]}» (`--gate {gate}`), интервал точный пуассоновский "
             f"{_pct1(CONF_LEVEL)}; рядом доля по строке «{GATE_LABEL[o_gate]}» справочно. Записи и события "
             "каталога: по полю `acceptance_tier` записей каталога (событие относится к ярусу «надёжные», если в нём "
             "есть надёжная запись).")
    L.append("")
    L.append("| ярус | Z | событий | в квоте: события / записи | отрицательных событий в квоте | доля ложных в квоте "
             "(строка допуска) | по другой строке | на 7 лет по событиям в квоте | в каталоге: записей / событий |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    pos = cat["episodes"]
    for tier, key in ((TIER_RELIABLE, "reliable"), (TIER_CANDIDATE, "candidate")):
        t = acc[key]
        if t is None:
            L.append(f"| {ACCEPTANCE_RU[tier]} | нет | | | | | | | |")
            continue
        sh = _share_ci(t[GATE_SHARE[gate]], t[GATE_SHARE[gate] + "_lo"], t[GATE_SHARE[gate] + "_hi"])
        sh_o = "нет" if o_key is None else _share_ci(t[o_key], t[o_key + "_lo"], t[o_key + "_hi"])
        if tier == TIER_RELIABLE:
            in_cat = f"{pos['records'][TIER_RELIABLE]} / {pos['events'][TIER_RELIABLE]}"
        else:
            in_cat = (f"{sum(pos['records'].values())} / {sum(pos['events'].values())} (из них только кандидаты "
                      f"{pos['records'][TIER_CANDIDATE]} / {pos['events'][TIER_CANDIDATE]})")
        L.append(f"| {ACCEPTANCE_RU[tier]} | {t['z']:g} | {t['episodes']} | "
                 f"{_count_undet(t['episodes_quota'], t['episodes_quota_undetermined'] or 0)} / {t['records_quota']} | "
                 f"{_count_undet(t[GATE_NEGATIVES[gate][0]], t[GATE_NEGATIVES[gate][1]] or 0)} | {sh} | {sh_o} | "
                 f"{cal._n(t['quota_ext_lo'], 1)}-{cal._n(t['quota_ext_hi'], 1)} | {in_cat} |")
    L.append("")
    rel, cand = acc["reliable"], acc["candidate"]
    z_lit = acc.get("z_candidate_literal")
    if acc["coincide"]:
        L.append(f"**Ярусы совпадают:** при Z = {rel['z']:g} выполнены оба условия: событий в квоте "
                 f"{rel['episodes_quota']} (не меньше {QUOTA_MIN}), доля ложных "
                 f"{_pct1(rel[GATE_SHARE[gate]])} (не больше {_pct1(FALSE_SHARE_MAX)}). Все записи каталога надёжные.")
        if z_lit is not None and z_lit > rel["z"]:
            lit = next(r for r in sweep["rows"] if float(r["z"]) == float(z_lit))
            L.append("")
            L.append(f"Наибольший Z сетки с не меньше чем {QUOTA_MIN} событиями в квоте строже: Z = {z_lit:g} "
                     f"({lit['episodes_quota']} событий в квоте, доля {_pct1(lit[GATE_SHARE[gate]])}). Ярус «кандидаты» "
                     "берётся не строже Z надёжных (ярусы вложены, как у источников каталога): если 30 событий "
                     "набираются уже при более строгом Z, порог надёжных выполняет оба условия сам, и ярус "
                     "кандидатов совпадает с ним. Эта оговорка толкует запись решения (там «наибольший Z сетки» без "
                     "неё) и вынесена на подтверждение архитектору.")
    elif rel is None and cand is None:
        L.append(f"**Ни одного яруса нет:** ни один Z сетки не дал долю ложных не больше {_pct1(FALSE_SHARE_MAX)} и "
                 f"ни один не дал {QUOTA_MIN} событий в квоте; каталог записан при Z = {acc['z_fallback']:g} из "
                 "`--rule`, ярус записей пуст.")
    elif rel is None:
        L.append(f"**Яруса «надёжные» нет:** ни при одном Z сетки доля ложных по строке «{GATE_LABEL[gate]}» не "
                 f"опускается до {_pct1(FALSE_SHARE_MAX)}; каталог записан при Z яруса «кандидаты» = {cand['z']:g}, "
                 "все записи кандидаты.")
    elif cand is None:
        L.append(f"**Яруса «кандидаты» нет:** ни при одном Z сетки не ниже Z надёжных не набирается {QUOTA_MIN} "
                 f"событий в квоте; каталог записан при Z надёжных = {rel['z']:g}, все записи надёжные.")
    else:
        L.append(f"**Ярусы различаются:** надёжные при Z = {rel['z']:g} ({rel['episodes']} событий, в квоте "
                 f"{rel['episodes_quota']}, доля ложных {_pct1(rel[GATE_SHARE[gate]])}), кандидаты при Z = "
                 f"{cand['z']:g} ({cand['episodes']} событий, в квоте {cand['episodes_quota']}, доля ложных "
                 f"{_pct1(cand[GATE_SHARE[gate]])}). Кандидаты не прошли бы условие доли ложных яруса «надёжные»: "
                 "это перечень для разбора, а не подтверждённые эпизоды.")
    L.append("")
    if rel is not None and cand is not None and not acc["coincide"]:
        neg = cat["negatives"]
        L.append(f"Вложенность ярусов проверена (`mark_acceptance`): все записи прогона при Z = {rel['z']:g} есть в "
                 f"каталоге с тем же `episode_id` и той же квотой ({pos['records'][TIER_RELIABLE]} записей у "
                 f"источников, {cat['external']['records'][TIER_RELIABLE]} у Норильска, "
                 f"{neg['records'][TIER_RELIABLE]} отрицательных), каждое их событие целиком внутри одного события "
                 f"каталога; событий каталога с надёжной записью {pos['events'][TIER_RELIABLE]}, событий при Z = "
                 f"{rel['z']:g} {rel['episodes']}"
                 + (f", кандидаты слили {pos['events_merged']} из них" if pos["events_merged"] else
                    ", кандидаты их не сливают") + ".")
        L.append("")
    if o_gate:
        same = (other.get("z_reliable") == acc["z_reliable"] and other.get("z_candidate") == acc["z_candidate"])
        L.append(f"По другой строке контроля («{GATE_LABEL[o_gate]}», `--gate {o_gate}`) ярусы "
                 + ("были бы те же" if same else
                    f"были бы другими: надёжные при Z = {_z_or_none(other.get('z_reliable'))}, кандидаты при Z = "
                    f"{_z_or_none(other.get('z_candidate'))}")
                 + " (справочно; строка допуска задаётся ключом `--gate`).")
        L.append("")
    if not acc["single_threshold"]:
        L += no_threshold_block(cfg, sweep)
    return L


def _z_or_none(z: float | None) -> str:
    return "нет" if z is None else f"{z:g}"


def no_threshold_block(cfg: dict, sweep: dict) -> list[str]:
    """«Результат: единого порога нет»: таблица условий по Z и измеренный разброс продукта (синтетика)."""
    acc = cfg["acceptance"]
    gate, g = acc["gate"], cfg["gas"]
    gas = GAS_RU.get(g, g)
    key = GATE_SHARE[gate]
    L = [f"### Результат: единого порога для {gas} нет", ""]
    L.append(f"Ни один Z сетки ({', '.join(f'{z:g}' for z in sweep['z_values'])}) не выполняет оба условия сразу: "
             f"доля ложных в квоте по строке «{GATE_LABEL[gate]}» не больше {_pct1(FALSE_SHARE_MAX)} и не меньше "
             f"{QUOTA_MIN} событий в квоте. Прежнюю совместную приёмку выпуск {gas} не проходит; по решению "
             "архитектора 2026-10-11 (п. 1) он выпускается двумя ярусами, а невозможность выполнить оба условия "
             "одним порогом фиксируется как самостоятельный результат.")
    L.append("")
    L.append(f"| Z | событий в квоте | не меньше {QUOTA_MIN} | отрицательных событий в квоте | доля ложных в квоте "
             f"(95 %) | не больше {_pct1(FALSE_SHARE_MAX)} |")
    L.append("|---|---|---|---|---|---|")
    for r in sweep["rows"]:
        f_ok, q_ok = tier_conditions(r, gate)
        mark = tier_mark(r["z"], acc)
        L.append(f"| {r['z']:g}{f' ({mark})' if mark else ''} | "
                 f"{_count_undet(r['episodes_quota'], r['episodes_quota_undetermined'])} | {_yes(q_ok)} | "
                 f"{_count_undet(r[GATE_NEGATIVES[gate][0]], r[GATE_NEGATIVES[gate][1]])} | "
                 f"{_share_ci(r[key], r.get(key + '_lo'), r.get(key + '_hi'))} | {_yes(f_ok)} |")
    L.append("")
    noise = acc.get("noise") or {}
    own = noise.get(g)
    o = "NO2" if g == "SO2" else "SO2"
    oth = noise.get(o)
    if own and oth:
        same = "те же слои" if own.get("params_hash") == cfg.get("params_hash") else "другие слои (params_hash не совпадает)"

        def du(v: float) -> str:
            return cal._n(v / UMOL_PER_DU, 3)

        L.append(f"Измеренный разброс продукта (синтетика synthetic-v2: разброс кольца S в ячейке чистых площадок, "
                 f"{own['what']}; `{own['file']}`, run_id `{own['run_id']}`, sha256 `{own['sha256'][:12]}`, {same}; "
                 f"`{oth['file']}`, run_id `{oth['run_id']}`): {gas} {cal._n(own['min'], 0)}-{cal._n(own['max'], 0)} "
                 f"мкмоль/м² ({du(own['min'])}-{du(own['max'])} DU при 1 DU ≈ {UMOL_PER_DU:g} мкмоль/м²), медиана "
                 f"{cal._n(own['median'], 1)} по {own['sites']} площадкам; {GAS_RU[o]} {cal._n(oth['min'], 1)}-"
                 f"{cal._n(oth['max'], 1)} мкмоль/м², медиана {cal._n(oth['median'], 2)}; отношение медиан "
                 f"{cal._n(own['median'] / oth['median'] if g == 'SO2' else oth['median'] / own['median'], 0)}.")
        L.append("")
    elif not (own or oth):
        L.append(f"Разброс продукта не прочитан: нет `{NOISE_FILE.format(gas=g)}` в `{CAT.name}`.")
        L.append("")
    rows = sweep["rows"]
    rel_z = acc["z_reliable"]
    softer = [r for r in rows if rel_z is None or float(r["z"]) < float(rel_z)]
    best = min((r for r in softer if r[key] is not None), key=lambda r: r[key], default=None)
    rel, cand = acc["reliable"], acc["candidate"]
    if rel is not None and cand is not None:
        dp = (cand[GATE_POSITIVES[gate]] or 0) - (rel[GATE_POSITIVES[gate]] or 0)
        dn = (cand[GATE_NEGATIVES[gate][0]] or 0) - (rel[GATE_NEGATIVES[gate][0]] or 0)
        L.append(f"Что это значит в числах перебора: при снижении Z с {rel['z']:g} до {cand['z']:g} положительных "
                 f"событий в квоте (строка допуска) прибавляется {dp}, отрицательных {dn}. При Z = {rel['z']:g} "
                 f"отрицательных событий в квоте {rel[GATE_NEGATIVES[gate][0]]} на {rel[GATE_POSITIVES[gate]]} "
                 f"положительных, при Z = {cand['z']:g} уже {cand[GATE_NEGATIVES[gate][0]]} на "
                 f"{cand[GATE_POSITIVES[gate]]} ({_pct1(cand[key])})"
                 + (f"; мягче Z = {rel['z']:g} доля нигде не опускается до {_pct1(FALSE_SHARE_MAX)} (наименьшая "
                    f"{_pct1(best[key])} при Z = {best['z']:g})" if best is not None else "")
                 + ". Связь этого с уровнем шума продукта (разброс выше) это трактовка архитектора, числа перебора "
                   "её не доказывают и не опровергают.")
        L.append("")
    return L


def undetermined_lines(rows: list[dict], pos_key: str, neg_key: str, point: str) -> list[str]:
    """Явная строка под таблицей перебора: сколько событий не определено и что с ними сделано."""
    marks = [f"Z = {r['z']:g}: положительных {r[pos_key]}, отрицательных {r[neg_key]}"
             for r in rows if r[pos_key] or r[neg_key]]
    if not marks:
        return [f"Неопределённых событий ({point}) нет ни при одном Z."]
    return [f"Неопределённых событий ({point}; хоть один флаг квоты не определён, «не опр.» в "
            "ячейках): " + "; ".join(marks) + ". В квоту, долю ложных и экстраполяцию они не "
            "входят."]


def write_report(path: Path, ctx: dict) -> None:
    """Сводка по эпизодам: правило, числа, нулевой контроль, таблица, сверка с ожиданиями."""
    cfg, nulls, ev = ctx["config"], ctx["null_control"], ctx["events"]
    pos, ext = ctx["episodes"], ctx["external"]
    L: list[str] = []
    L.append(f"# Каталог эпизодов: {cfg['gas']} {cfg['period']}")
    L.append("")
    acc = cfg.get("acceptance")
    L.append(f"**Дата:** {cfg['run_date']}. **Задачи:** 2.3, 3.1-3.2, 4.2 change `no2-so2-episodes`. "
             f"**Критерий эпизода:** `{cfg['episode_criterion_version']}`. "
             f"**Правило:** `{cfg['rule']}`. **run_id:** `{cfg['run_id']}`."
             + ("" if not acc else
                f" **Ярусы приёмки** (`{acc['rule_version']}`): надёжные при Z = {_z_or_none(acc['z_reliable'])}, "
                f"кандидаты при Z = {_z_or_none(acc['z_candidate'])}, каталог записан при Z = "
                f"{_z_or_none(acc['z_catalog'] if acc['z_catalog'] is not None else acc['z_fallback'])}."))
    L.append("")
    L.append("Числа отчёта: счёт строк, проходящих правило, и описание групп пикселей. "
             "Ни одно из них не является оценкой выброса: `d_sum_mol` это интеграл аномалии над "
             "устойчивым месячным уровнем, а не эмиссия (CLAUDE.md §3.1).")
    L.append("")
    L.append("## 1. Правило и выборка")
    L.append("")
    L.append(f"- правило: `{cfg['rule']}`, мера {cfg['rule_measure']} "
             f"({MEASURE_COL[cfg['rule_measure']]}), z ≥ {cal._n(cfg['z'])}, "
             f"компактность ≤ {cal._n(cfg['c'])}"
             + (f", пик a_max ≥ {cal._n(cfg['a'])}" if cfg["a"] else ""))
    L.append(f"- таблица: строк {cfg['rows_total']}, источников {cfg['sources_total']}, "
             f"пролётов {cfg['orbits_total']}, файлов {len(cfg['files'])}")
    L.append(f"- нормировка: `{cfg['normalisation']}`, распределение источника берётся по ключам "
             f"{', '.join('`' + k + '`' for k in cfg['norm_keys'])} "
             f"({cfg['min_rows_scope']}); строк без z {cfg['rows_without_z']} "
             f"({_pct1(cfg['rows_without_z'] / max(1, cfg['rows_eligible']))} выборки)")
    L.append(f"- покрытие окна ≥ {cal._n(cfg['coverage'])}: строк {cfg['rows_eligible']}, "
             f"источников {cfg['sources_eligible']}; минимум строк для нормировки "
             f"{cfg['min_rows']} ({cfg['min_rows_scope']})")
    L.append(f"- наблюдённых месяцев {cfg['months_observed']} из {cfg['months_period']} "
             f"({cfg['years_observed']} лет), уровень T для обогащения {cal._n(cfg['t'])}")
    flags_txt = ", ".join(f"`{f}`" for f in cfg["quota_flags"])
    without_txt = f"записи без флагов {flags_txt}" if flags_txt else "флаги квоты не заданы"
    L += cal.low_clean_lines(cfg["min_clean_dropped"], cfg["coverage"])
    L += cal.patch_lines(cfg["aai_patch"])
    evs = cfg["events"]
    L.append(f"- кандидатов правила (записей) {cfg['episodes']}, источников "
             f"{cfg['episodes_sources']}, дней {cfg['episodes_days']}, максимум в день "
             f"{cfg['episodes_max_per_day']}; **событий {evs['events']}** (решение архитектора "
             f"2026-09-26: {evs['rule']}; номер события в поле `event_id` каждой записи)")
    n_undet = cfg["episodes_quota_undetermined"]
    ev_undet = evs["events_quota_undetermined"]
    if evs["events_quota"] is None:
        why = ("снимаются обогащением, а оно не запускалось" if not cfg["enriched"] else
               "не определены ни у одной записи")
        L.append(f"- **событий в квоте: не определено**: флаги {flags_txt} {why} "
                 f"(не определено у {ev_undet} событий из {evs['events']}, у {n_undet} записей из "
                 f"{cfg['episodes']})")
    else:
        L.append(f"- **событий в квоте: {evs['events_quota']}**, не в квоте "
                 f"{evs['events_not_quota']}, не определено {ev_undet} (из {evs['events']}); в "
                 f"квоте {without_txt} (трактовка архитектора 2026-09-18), событие в квоте, только "
                 "если в квоте все его записи")
        L.append(f"- по записям (справочно): в квоте {cfg['episodes_quota']}, не в квоте "
                 f"{cfg['episodes_not_quota']}, не определено {n_undet} (из {cfg['episodes']})")
        if ev_undet or n_undet:
            L.append("- не определено: у записи не определён хоть один флаг квоты (например, в "
                     "группе нет валидного индекса аэрозоля и `aerosol_group` пуст), `in_quota` "
                     "пусто, запись остаётся в каталоге; событие не определено, если среди его "
                     "записей нет вне квоты и есть неопределённая; в квоту, экстраполяцию, долю "
                     "ложных и перебор Z неопределённые не входят")
    no_af = cfg["episodes_no_aerosol_fire"]
    unk_txt = (f" (с неизвестным табличным индексом {cfg['episodes_aerosol_unknown']}, ни «без», "
               f"ни «с»)" if cfg["episodes_aerosol_unknown"] else "")
    L.append(f"- прежние числа для сравнения (записи): всего кандидатов {cfg['episodes']}, без "
             f"флага аэрозоля (таблица `aai_max_over`) {cfg['episodes_clean']}{unk_txt}, без "
             f"аэрозоля и пожара в 50 км {'нет' if no_af is None else no_af}")
    if evs["events_quota_ext_lo"] is not None:
        L.append(f"- на весь период 2019-2025 ({cal.MONTHS_FULL} мес.) по событиям в квоте: "
                 f"{cal._n(evs['events_quota_ext_lo'], 1)}-{cal._n(evs['events_quota_ext_hi'], 1)} "
                 f"(цель {TARGET[0]}-{TARGET[1]}; по записям справочно "
                 f"{cal._n(cfg['quota_ext_lo'], 1)}-{cal._n(cfg['quota_ext_hi'], 1)}); нижняя "
                 f"оценка: наблюдённые месяцы повторяются семь лет, верхняя: каждый месяц периода "
                 f"ведёт себя как наблюдённые"
                 + (f"; неопределённых событий {ev_undet}, в расчёт не входят" if ev_undet else ""))
    L.append(f"- Норильск (`position = external_reference`, `tier = external_reference`): "
             f"{cfg['external_reference']} записей, событий {evs['events_external_reference']}, "
             f"вне квоты")
    if acc:
        cat = acc["catalog"]
        p, x, n = cat["episodes"], cat["external"], cat["negatives"]
        L.append(f"- **ярус приёмки** (`acceptance_tier`, правило `{acc['rule_version']}`, раздел «Ярусы»): у "
                 f"источников каталога надёжных записей {p['records'][TIER_RELIABLE]} (событий "
                 f"{p['events'][TIER_RELIABLE]}, в квоте {p['events_quota'][TIER_RELIABLE]}), только кандидатов "
                 f"{p['records'][TIER_CANDIDATE]} (событий {p['events'][TIER_CANDIDATE]}, в квоте "
                 f"{p['events_quota'][TIER_CANDIDATE]}); Норильск: надёжных {x['records'][TIER_RELIABLE]}, кандидатов "
                 f"{x['records'][TIER_CANDIDATE]}; отрицательных записей надёжных {n['records'][TIER_RELIABLE]}, "
                 f"кандидатов {n['records'][TIER_CANDIDATE]}")
    if cfg.get("enrich_offline"):
        L.append(f"- **проверочный прогон без GEE:** обогащение взято из кэша версии "
                 f"`{cfg['enrich_offline']['accepted_cache_version']}` как есть, промахи кэша не "
                 f"досчитывались; это не выпуск каталога")
    L.append("")
    L.append("Трактовка флагов это свойство отчёта, а не отбора: состав кандидатов от "
             "`--quota-flags` не меняется; флаги входят в `episode_config_hash` и `run_id`, так как "
             "меняют `in_quota` записей. Флаг `fire` (очаг FIRMS "
             "в 50 км за день пролёта и накануне) остаётся атрибутом записи и из квоты не "
             "исключает; из квоты исключает `fire_near`: очаг ближе 10 км от центроида группы "
             "или наветренный очаг в 25 км.")
    L.append("")
    if ctx.get("z_sweep"):
        L += z_sweep_block(ctx["z_sweep"], cfg)
        L.append("")
        L += tiers_block(cfg, ctx["z_sweep"])
    L.append("Происхождение таблицы (одно на все месяцы выборки, иначе сборка прекращается): "
             f"`params_hash` `{cfg['params_hash'][:16]}…`, `config_id` `{cfg['config_id']}`, "
             f"`catalog_hash` `{cfg['catalog_hash'][:12]}…`, критерий таблицы `{cfg['criterion']}`, "
             f"версия алгоритма {cfg['algorithm_version']}.")
    if cfg.get("tables_catalog_hash") is not None:
        tab = cfg["tables_catalog_hash"]
        tab_s = ", ".join(f"`{str(h)[:12]}…`" for h in (tab if isinstance(tab, list) else [tab]))
        L.append("")
        L.append(f"`catalog_hash` записей: каталог источников, по которому собран каталог эпизодов (имена, типы, "
                 f"уверенность); таблицы выгружены при {tab_s}, сверены по подписи окон и `segmentation_hash` "
                 f"`{str(cfg.get('segmentation_hash'))[:12]}…` (v3lib.check_tables_provenance)."
                 + (f" Предупреждение: {cfg['catalog_hash_note']}." if cfg.get("catalog_hash_note") else ""))
    if cfg.get("vm_source") is not None:
        n_vm = len((cfg.get("vm_composites") or {}).get("assets") or {})
        L.append("")
        L.append(f"Уровень v_m: `vm_source` = `{cfg['vm_source']}`, ассеты композита у {n_vm} месяцев, подпись "
                 f"`{str(cfg.get('vm_composites_sha256'))[:12]}…` (id ассетов в `config.vm_composites`)."
                 + (" ПРОБА со смешением (`--allow-mixed-vm`), не окончательный выпуск: "
                    + "; ".join(f"{s} {len(v)} мес." for s, v in cfg["vm_mixed"].items()) + "."
                    if cfg.get("vm_mixed") else ""))
    if cfg.get("episode_config_hash"):
        L.append("")
        L.append(f"Полная конфигурация выпуска (`config.episode_config`: отбор, нормировка, обогащение, события, "
                 f"квота и выбор Z, подписи входов): `episode_config_hash` `{cfg['episode_config_hash'][:16]}…`, "
                 f"его первые 8 знаков стоят хвостом `run_id`.")
    L.append("")
    L.append("## 2. По годам и по месяцам")
    L.append("")
    L.append("| год | строк выборки | строк без z | записей | событий | записей в квоте | "
             "событий в квоте | без аэрозоля (записи) | источников | отрицательных записей | "
             "отрицательных событий |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in ctx["by_year"]:
        L.append(f"| {r['year']} | {r['rows']} | {r['no_z']} | {r['cand']} | {r['events']} | "
                 f"{_count_undet(r['quota'], r['quota_undetermined'])} | "
                 f"{_count_undet(r['events_quota'], r['events_quota_undetermined'])} | "
                 f"{r['clean']} | {r['sources']} | {r['neg']} | {r['neg_events']} |")
    L.append("")
    L.append("«Строк без z»: строки, у которых распределение источника короче "
             f"{cfg['min_rows']} строк ({cfg['min_rows_scope']}): правило их не видит.")
    L.append("")
    L.append("| месяц | строк выборки | эпизодов | без аэрозоля | отрицательных |")
    L.append("|---|---|---|---|---|")
    for r in ctx["by_month"]:
        if r["cand"] or r["neg"]:
            L.append(f"| {r['label']} | {r['rows']} | {r['cand']} | {r['cand_clean']} | {r['neg']} |")
    L.append("")
    low_tab = cal.low_clean_table(cfg["min_clean_dropped"])
    if low_tab:
        L += low_tab[1:] + [""]
    L.append("## 3. Нулевой контроль (задача 4.2)")
    L.append("")
    L.append("То же правило на отрицательных двойниках мер (`−a_min`, `−d_mean`, `n_under/n_valid`, "
             "`−d_under_sum/n_under`). Доля ложных = отрицательных / положительных при том же "
             "правиле; интервал точный пуассоновский для числа отрицательных при "
             f"{cal._pct(nulls['conf_level'])} уровне.")
    L.append("")
    L.append(f"- по событиям (решение архитектора 2026-09-26): положительных {evs['events']}, "
             f"отрицательных {evs['negatives']}, доля ложных **{_pct1(evs['false_share'])}** "
             f"({_pct1(evs['false_share_lo'])}-{_pct1(evs['false_share_hi'])}); по записям "
             f"справочно: положительных {nulls['positives']}, отрицательных {nulls['negatives']}, "
             f"доля {_pct1(nulls['false_share'])} ({_pct1(nulls['false_share_lo'])}-"
             f"{_pct1(nulls['false_share_hi'])})")
    L.append("- отрицательные двойники склеены в события по полю и пролёту: записи одного "
             "пролёта с пересекающимися окнами полей (группы у них нет); `event_id` с префиксом NV")
    L.append("")
    L.append("Принятая трактовка (архитектор, 2026-09-18): в квоту входит запись без флагов "
             + (", ".join(f"`{f}`" for f in nulls["quota_flags"]) or "(флаги квоты не заданы)")
             + ". Флаг аэрозоля у отрицательных остаётся табличным (`aai_max_over`, максимум "
               "индекса на пикселях выше +T_PROBE), признака группы у отрицательной стороны не "
               "существует. Признак пожара считается в двух точках, и строки таблицы различаются "
               "именно этим:")
    L.append("")
    L.append("- **по точке группы (каталог)**: так, как флаг записан в самой записи "
             "(`in_quota`): у положительных `fire_near` снят в центроиде группы, у отрицательных "
             "группы нет и он снят в центроиде поля. Точки разные, признак смещён "
             "(`fire_flag_base_rate.md`: у кандидатов `fire_near` 81 % в центроиде группы против "
             "44 % в центре поля), поэтому доля ложных этой строки занижена: она делит редкое "
             "на частое.")
    L.append("- **по точке поля (симметрично)**: обе стороны по центроиду поля источника "
             "(`fire_near_field` у положительных, `wind_at` + `fire_graded` тем же путём). "
             "Признак один и тот же, но это уже не признак записи каталога: в `in_quota` и в "
             "экстраполяцию квоты симметричные числа не входят, они только контроль.")
    L.append("")
    L.append("Записи, у которых хоть один флаг квоты не определён (у отрицательных неизвестный "
             "табличный индекс аэрозоля, у положительных по точке группы нет валидного индекса "
             "в группе, по точке поля неизвестный табличный индекс), в долю ложных не входят ни "
             "с одной стороны; их число в столбце «не определено».")
    L.append("")
    L.append("Основной счёт по событиям (консервативно: событие в квоте, только если в квоте все его "
             "записи); в последнем столбце то же по записям справочно.")
    L.append("")
    L.append("| набор | положительных событий | отрицательных событий | не определено, события "
             "(пол. / отр.) | доля ложных по событиям | по записям: пол. / отр., доля |")
    L.append("|---|---|---|---|---|---|")
    why = ("прогон без обогащения" if not cfg["enriched"] else
           "флаги не определены ни у одного события стороны")

    def pair(avail: bool, p_key: str, n_key: str, src: dict) -> tuple[int | None, int | None]:
        return (src[p_key], src[n_key]) if avail else (None, None)

    def share_text(p: int | None, n: int | None) -> str:
        if p is None:
            return f"не определена ({why})"
        if not p:
            return "нет"
        lo, hi = poisson_share(n, p)
        return f"{_pct1(n / p)} ({_pct1(lo)}-{_pct1(hi)})"

    rows_ev = (
        ("все", (evs["events"], evs["negatives"]), "нет",
         (nulls["positives"], nulls["negatives"])),
        ("в квоте по точке группы (каталог)",
         pair(evs["quota_available"], "positives_quota", "negatives_quota", evs),
         f"{evs['quota_undetermined_positives']} / {evs['quota_undetermined_negatives']}",
         pair(nulls["quota_available"], "positives_quota", "negatives_quota", nulls)),
        ("в квоте по точке поля (симметрично)",
         pair(evs["quota_field_available"], "positives_quota_field", "negatives_quota_field", evs),
         f"{evs['quota_field_undetermined_positives']} / "
         f"{evs['quota_field_undetermined_negatives']}",
         pair(nulls["quota_field_available"], "positives_quota_field", "negatives_quota_field",
              nulls)),
    )
    for label, (p, n), u, (pr, nr) in rows_ev:
        rec_txt = ("нет" if pr is None else
                   f"{pr} / {nr}, {share_text(pr, nr)}")
        L.append(f"| {label} | {'нет' if p is None else p} | {'нет' if n is None else n} | {u} | "
                 f"{share_text(p, n)} | {rec_txt} |")
    L.append("")
    unk = ""
    if nulls["positives_aerosol_unknown"] or nulls["negatives_aerosol_unknown"]:
        unk = (f"; с неизвестным табличным индексом положительных "
               f"{nulls['positives_aerosol_unknown']}, отрицательных "
               f"{nulls['negatives_aerosol_unknown']}")
    L.append(f"Прежнее число для сравнения: без флага аэрозоля положительных "
             f"{nulls['positives_clean']}, отрицательных {nulls['negatives_clean']}{unk}.")
    L.append("")
    if nulls["rows"]:
        L.append("Отрицательные «кандидаты» (группы нет, признаки пожара в точке поля "
                 "источника):")
        L.append("")
        L.append("| № | дата | источник | событие | ярус приёмки | z | строк в месяце | −a_min | компактность | "
                 "аэрозоль | пожар 50 км | до очага, км | пожар рядом | в квоте |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for i, r in enumerate(nulls["rows"], 1):
            L.append(f"| {i} | {r['date']} | {r['source_name']} ({r['source_id']}) | "
                     f"{r.get('event_id') or 'нет'} | {tier_text(r.get('acceptance_tier'))} | "
                     f"{cal._n(r['z_rule'])} | {r.get('n_rows_month') or '-'} | "
                     f"{cal._n(r['a_max'])} | "
                     f"{cal._n(r['compactness'], 4)} | "
                     f"{'неизв.' if r['aerosol'] is None else ('да' if r['aerosol'] else 'нет')} | "
                     f"{_quota_text(r.get('fire'))} | {cal._n(r.get('fire_dist_km'), 1)} | "
                     f"{_quota_text(r.get('fire_near'))} | {_quota_text(r.get('in_quota'))} |")
        L.append("")
    L.append("## 4. Эпизоды")
    L.append("")
    if pos:
        L += episodes_table(pos)
    else:
        L.append("Ни одна строка выборки не прошла правило.")
    L.append("")
    multi = evs.get("multi_record") or []
    if multi:
        L.append(f"События из нескольких записей ({len(multi)}): "
                 + "; ".join(f"`{m['event_id']}`: " + ", ".join(
                     f"{rid} ({_quota_text(q)})" for rid, q in zip(m["records"], m["in_quota"]))
                     for m in multi)
                 + ". Статус события консервативный: в квоте, только если в квоте все его "
                   "записи (в скобках «в квоте» записи).")
    else:
        L.append("Событий из нескольких записей нет: каждое событие это одна запись.")
    L.append("")
    if ext:
        L.append("### Норильск: эталон вне квоты")
        L.append("")
        L += episodes_table(ext)
        L.append("")
    L += downwind_block(ctx)
    L.append("## 6. Обогащение")
    L.append("")
    rt = ctx.get("runtime")
    if rt is None:
        L.append("Прогон без обогащения (`--no-enrich`): группа, моли, ветер и флаги "
                 "`fire`/`fire_near`/`edge`/`low_coverage` не считались, поэтому «в квоте» "
                 "не определено ни у одной записи: ни у положительных, ни у отрицательных.")
    else:
        L.append(f"- вызовов {rt['calls']}, прошло {rt['enriched']}, ошибок {rt['failed']}, "
                 f"из кэша {rt['from_cache']}")
        if rt["seconds_median"] is None:
            L.append("- время: всё взято из кэша, ни одного вызова GEE в этом прогоне")
        else:
            L.append(f"- время (только посчитанное, без кэша): всего "
                     f"{cal._n(rt['seconds_total'], 0)} с, медиана на кандидата "
                     f"{cal._n(rt['seconds_median'], 0)} с (от {cal._n(rt['seconds_min'], 0)} "
                     f"до {cal._n(rt['seconds_max'], 0)} с)")
        L.append(f"- центроид группы внутри окна источника: {ctx['in_window']} из "
                 f"{ctx['with_centroid']} записей с центроидом")
        L.append(f"- флаги обогащения: пожар 50 км {ctx['n_fire']}, пожар рядом (`fire_near`) "
                 f"{ctx['n_fire_near']}, край/дыра {ctx['n_edge']}, низкое покрытие "
                 f"{ctx['n_lowcov']}, аэрозоль по группе {ctx['n_aero_group']}")
        L.append(f"- **в квоте ({without_txt}): {_count_undet(cfg['episodes_quota'], 0)}**, "
                 f"не в квоте {_count_undet(cfg['episodes_not_quota'], 0)}, не определено "
                 f"{cfg['episodes_quota_undetermined']} (из {cfg['episodes']})")
        L.append(f"- прежние числа: без флагов аэрозоля и пожара 50 км, "
                 f"{cfg['episodes_no_aerosol_fire']} из {cfg['episodes']}; без любых флагов "
                 f"(и без края) {cfg['episodes_no_flags']}")
        rf = ctx.get("runtime_field")
        if rf is not None:
            L.append(f"- те же признаки в центроиде поля (`*_field`, для симметричной строки "
                     f"контроля): посчитано {rf['done']} из {rf['calls']}, ошибок {rf['failed']}, "
                     f"из кэша {rf['from_cache']}; `fire_near_field` стоит у "
                     f"{ctx['n_fire_near_field']} записей против {ctx['n_fire_near']} у "
                     f"`fire_near` в центроиде группы")
        rn = ctx.get("runtime_negatives")
        if rn is not None:
            L.append(f"- отрицательные двойники: посчитано {rn['done']} из {rn['calls']}, "
                     f"ошибок {rn['failed']}, из кэша {rn['from_cache']}; точка "
                     f"`{rn['point']}` (центроид поля источника, не группы)")
        L.append("")
        L.append("Порог по design.md §3 калибровался по кандидатам без флагов `aerosol` и "
                 "`fire`, но флаг пожара снимается только обогащением, поэтому в переборе "
                 "калибровки его не было; с 2026-09-18 квота считается по `aerosol_group` и "
                 "`fire_near`. Разбивка по месяцам:")
        L.append("")
        L.append("| месяц | эпизодов | с пожаром 50 км | с пожаром рядом | с аэрозолем (гр.) | "
                 "в квоте |")
        L.append("|---|---|---|---|---|---|")
        for r in ctx["flags_by_month"]:
            L.append(f"| {r['label']} | {r['n']} | {r['fire']} | {r['fire_near']} | "
                     f"{r['aerosol_group']} | "
                     f"{_count_undet(r['quota'], r['quota_undetermined'])} |")
    L.append("")
    L.append("## 7. Сверка с перечнем ожиданий")
    L.append("")
    L.append("`expected_events.json`: перечень ожиданий из открытых источников, не ground truth "
             "(CLAUDE.md §3.1). Несовпадение не доказывает пропуск детектором, совпадение не "
             "доказывает его правильность. Радиус: расстояние от поля каталога до координаты "
             f"ожидания, допуск по дате ±{MATCH_DAYS} дня.")
    L.append("")
    L.append(f"- ожиданий по газу {ev['n_events']}, из них с датой внутри наблюдённых месяцев "
             f"{ev['n_in_sample']}; направления «всплеск» и «рост уровня»: {ev['n_positive']}")
    L.append(f"- совпало при {cal._n(MATCH_KM, 0)} км: ожиданий {ev['n_hit']}, эпизодов "
             f"{ev['n_rows_hit']}")
    L.append(f"- с условной координатой (по примечанию перечня) {ev['n_soft']}; при "
             f"{cal._n(MATCH_KM_SOFT, 0)} км совпало ожиданий {ev['n_hit_soft']}, эпизодов "
             f"{ev['n_rows_hit_soft']}")
    L.append("")
    if ev["table"]:
        L.append("| ожидание | дата | направление | место | окон в 50 км | строк выборки | "
                 "макс. a_max | покрыто |")
        L.append("|---|---|---|---|---|---|---|---|")
        L += ev["table"]
        L.append("")
    L.append("## 8. Оговорки")
    L.append("")
    if acc:
        L.append(f"- Ярус приёмки (`acceptance_tier`) описывает порог, при котором запись отобрана, а не "
                 "подтверждение события: «надёжные» прошли порог с долей ложных зеркального контроля не больше "
                 f"{_pct1(FALSE_SHARE_MAX)}, «кандидаты» только порог, дающий не меньше {QUOTA_MIN} событий в квоте, с "
                 "долей ложных, указанной в разделе «Ярусы». Доля ложных и здесь нижняя граница доли не-эпизодов, а "
                 "не FDR.")
    L.append(f"- События определены по центроидам групп (не дальше {cal._n(LINK_KM, 0)} км на одном "
             "пролёте), а не по общим пикселям: пиксели групп есть только в GEE. Центроид группы "
             "зависит от окна своего поля, поэтому у одной группы в соседних окнах центроиды "
             "расходятся на километры; порог 25 км выбран по промежутку между связанными и "
             "несвязанными парами (`episodes_events_2019-2025.md`). Соседние пролёты одного дня "
             "считаются разными событиями.")
    L.append("- Положение по ветру (`downwind_*`) это атрибут записи: отбор, квота и события от "
             "него не зависят. Ветер ERA5-Land 10 м на ближайший час в центроиде группы; перенос "
             "в пограничном слое и поворот ветра за 1-3 часа до пролёта не учтены "
             "(`episodes_downwind_2019-2025.md`, раздел 7).")
    L.append("- `d_sum_mol` это интеграл аномалии над устойчивым месячным уровнем по группе "
             "пикселей, а не масса выброса: ни времени жизни, ни скорости переноса, ни высоты "
             "источника расчёт не использует (CLAUDE.md §3.1, design.md §7).")
    L.append("- Нулевой контроль даёт нижнюю границу доли не-эпизодов, а не FDR: он слеп к "
             "односторонним положительным структурам (дым, пожары, почвенный NOₓ), а знаменатель "
             "содержит истинные эпизоды (`method_note_thresholds.md`).")
    L.append("- Флаг аэрозоля отрицательных «кандидатов» снят по `aai_max_over`, максимуму "
             "индекса на пикселях выше +T_PROBE, а не ниже −T_PROBE: для отрицательной стороны это "
             "признак обстановки в окне, не свойство самой группы.")
    L.append("- Табличный индекс читается одной функцией `episodes_calibrate.aerosol_from_table`: "
             "метка −999 при `n_over = 0`: пикселей выше T_PROBE нет, аэрозоля над ними нет; "
             "та же метка при `n_over > 0` (индекс замаскирован на самих пикселях выше порога) и "
             "пустая ячейка: индекс неизвестен. Неизвестный индекс не читается ни как «аэрозоль», "
             "ни как «без аэрозоля»: запись, чей флаг квоты от него зависит, не определена и в "
             "счёт не входит. Известный индекс это максимум по пикселям, где он есть: частичная "
             "маска на части пикселей выше порога из таблицы не видна.")
    L.append("- Квота считается по принятой трактовке флагов (`" + "`, `".join(cfg["quota_flags"])
             + "`), и это трактовка отчёта, а не отбора: кандидаты правила от неё не меняются, "
               "в записи она видна полем `in_quota`. Флаг ничего не удаляет: запись вне квоты "
               "остаётся в каталоге со всеми атрибутами.")
    L.append("- Признак пожара у положительной записи снят в центроиде группы, у отрицательного "
             "двойника в центроиде поля: группы у отрицательной стороны не существует. Замер "
             "базовой доли (`fire_flag_base_rate.md`) показал, что `fire_near` сильно зависит от "
             "точки (81 % против 44 % на тех же кандидатах), поэтому строка «по точке группы» "
             "сравнивает признаки, снятые по-разному, и занижает долю ложных. Строка «по точке "
             "поля» снимает эту асимметрию, но считает уже не тот признак, который стоит в "
             "записи каталога: обе строки нужны вместе, ни одна сама по себе не является долей "
             "ложных срабатываний правила.")
    L.append(f"- Столбцы `n_over`, `n_under`, `d_over_sum`, `d_under_sum` таблицы посчитаны при "
             f"T_PROBE = {cal._n(cfg['t_probe'])}; меры m3 и m4 и ограничение компактности "
             f"зависят от этого уровня. Обогащение считало группу при T = {cal._n(cfg['t'])}.")
    L.append("- Порог снят на выборке из наблюдённых месяцев одного газа: перенос на полный "
             "период 2019-2025 не проверен (в каталоге источников такой перенос сдвинул долю "
             "ложных с 2 % до 18 %).")
    L.append("- Норильск считается тем же правилом, но отдельным списком и вне квоты 30-100 "
             "(design.md §2).")
    if cfg["normalisation"] == "month":
        L.append("- Нормировка внутри месяца слепа к событиям длиной в месяц и дольше (остановка "
                 "или пуск): они уходят в медиану самого месяца. Это уровень месячной динамики "
                 "каталога, не эпизод одного пролёта; помнить при тесте эталона (задача 4.3).")
    else:
        L.append("- Нормировка по всему ряду источника не гасит тонкие зимние месяцы: там месячный "
                 "уровень `v_m` ненадёжен, а MAD ряда задан летними строками "
                 "(`rule_transfer_NO2_2019-2023.md`).")
    L.append("- Признак «условная координата» снят эвристикой по тексту примечания перечня "
             "ожиданий: отдельного поля точности координаты в перечне нет.")
    L.append("- Ярус «вне каталога» (design.md §5) сюда не входит: отложен в отдельный change "
             "решением архитектора 2026-09-18.")
    L.append("")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


def downwind_block(ctx: dict) -> list[str]:
    """Раздел отчёта о положении групп по ветру: поля с объектом против полей без объекта (п. 4)."""
    cfg = ctx["config"]
    dw = cfg["downwind"]
    L = ["## 5. Положение по ветру", ""]
    L.append("Решение архитектора 2026-09-26 (п. 4). В каждой записи с группой: смещение центроида "
             "группы от пика поля каталога источников (`downwind_offset_km`), угол этого смещения "
             "к направлению «куда дует» (`downwind_angle_deg`, истинный азимут, -180..180°) и его "
             "косинус (`downwind_cos`, больше нуля у группы с подветренной стороны). Отбор, квота "
             f"и события от них не зависят. Поля получили {dw['done']} записей, из них без ветра "
             f"{dw['no_wind']}; без пика поля {dw['no_peak']}.")
    L.append("")
    L.append(f"Формулировка в тексте: «{KIND_SOURCE}» только у записей полей с объектом "
             f"(`source_type` каталога источников не `{UNATTRIBUTED}`); у записей полей без объекта "
             f"«{KIND_PLUME}». Событие отнесено к виду, если в нём есть хоть одна запись этого вида; "
             "событие с записями обоих видов считается в обеих строках (столбец «смешанных»). "
             "Событие в квоте консервативно. Записи эталона (`position = external_reference`) "
             f"идут отдельной строкой «{KIND_REFERENCE}»: они вне квоты, и деление на поля с "
             "объектом и без к ним не применяется.")
    L.append("")
    L.append("| вид записи | записей | в квоте (записи) | событий | из них смешанных | событий в "
             "квоте | с ветром | с подветренной стороны (cos > 0) | средний cos | медиана "
             "смещения от пика, км |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    # строки источников каталога печатаются всегда, строка эталона только при записях
    rows = [r for r in ctx["downwind_summary"] if r["kind"] != KIND_REFERENCE or r["records"]]
    rows += [r for r in ctx["downwind_external"] if r["records"]]
    for r in rows:
        share = (f"{r['downwind']} из {r['with_wind']}" if r["with_wind"] else "нет")
        L.append(f"| {r['kind']} | {r['records']} | {r['records_quota']} | {r['events']} | "
                 f"{r['events_mixed']} | {r['events_quota']} | {r['with_wind']} | {share} | "
                 f"{'нет' if r['mean_cos'] is None else cal._n(r['mean_cos'], 2)} | "
                 f"{'нет' if r['median_offset_km'] is None else cal._n(r['median_offset_km'], 1)} |")
    L.append("")
    L.append("Числа описательные: проверка связи положения с ветром (перестановка ветров, нуль "
             "окна, мощность) в `episodes_downwind_2019-2025.md`; здесь она не повторяется.")
    L.append("")
    return L


# ---------------------------------------------------------------- основной ход

def run_rule(rule: dict, data: dict, args: argparse.Namespace,
             cache: dict | None = None) -> dict:
    """Один прогон правила: отбор, обогащение, нулевой контроль, сверка, контекст отчёта.

    Вынесено из `main` ради `--z-sweep`: перебор порогов это тот же прогон при другом Z, а не
    вторая реализация отбора. Данные, не зависящие от Z (таблица, нормировка, происхождение,
    поля каталога, перечень ожиданий), считаются один раз и приходят в `data`.
    """
    gas, el, prov, meta = data["gas"], data["el"], data["prov"], data["meta"]
    flags = data["quota_flags"]
    # полная конфигурация выпуска при этом Z и её хэш в хвосте run_id (ревью Астры 2026-10-10, P1 №7)
    # при переборе Z выбранные Z ярусов ещё не известны: run_id этого прогона до выбора, каталог получает свой
    # run_id после выбора (finalize_release)
    ecfg = episode_config(rule, data["settings"], data["inputs"])
    ech = v3lib.episode_config_hash(ecfg)
    run_id = release_run_id(data, ech)
    print(f"правило: {rule['text']} (sha8 {rule['sha8']}), episode_config_hash {ech[:8]}, run_id: {run_id}",
          flush=True)

    pos = cal.candidate_mask(el, rule["measure"], rule["z"], rule["c"], rule["a"])
    quota, external = pos & ~el["norilsk"], pos & el["norilsk"]
    episodes = episode_records(el, quota, rule, prov, run_id, meta, "source")
    ext_recs = episode_records(el, external, rule, prov, run_id, meta, "external_reference")
    # табличный флаг трёхзначный: «без аэрозоля» это только известный индекс ниже порога
    n_clean = sum(1 for r in episodes if r["aerosol"] is False)
    n_aero_unknown = sum(1 for r in episodes if r["aerosol"] is None)
    print(f"кандидатов {len(episodes)} (без флага аэрозоля {n_clean}, табличный индекс "
          f"неизвестен у {n_aero_unknown}), Норильск {len(ext_recs)}", flush=True)

    nulls = null_control(el, rule, prov, run_id, meta)
    print(f"нулевой контроль: отрицательных {nulls['negatives']}, доля ложных "
          f"{nulls['false_share']} ({nulls['false_share_lo']}-{nulls['false_share_hi']})", flush=True)

    runtime = runtime_neg = runtime_field = None
    offline = getattr(args, "offline_cache", None)
    if not args.no_enrich and (episodes or ext_recs):
        print(f"обогащение {len(episodes) + len(ext_recs)} кандидатов "
              f"(синхронно, по одному пролёту)...", flush=True)
        runtime = enrich_records(episodes + ext_recs, args.t, meta, args.limit, cache, offline,
                                 windows_hash=data["prov"].get("windows_hash"))
        print(f"обогащено {runtime['enriched']}, ошибок {runtime['failed']}, из кэша "
              f"{runtime['from_cache']}, медиана {runtime['seconds_median']} с/кандидат",
              flush=True)
        # те же признаки в центроиде поля: без них нулевой контроль сравнивал бы величины,
        # снятые в разных точках, и сравнение было бы не с чем
        print(f"признаки пожара {len(episodes) + len(ext_recs)} кандидатов в точке поля "
              f"(симметричный контроль)...", flush=True)
        runtime_field = enrich_field_point(episodes + ext_recs, POS_FIELD_FIRE_MAP, "поле", cache,
                                           offline)
    if not args.no_enrich and nulls["rows"]:
        # у отрицательного двойника группы нет: признаки пожара снимаются в центроиде поля
        print(f"признаки пожара {len(nulls['rows'])} отрицательных (точка поля источника)...",
              flush=True)
        runtime_neg = enrich_field_point(nulls["rows"], {**NEG_FIRE_MAP, **POS_FIELD_FIRE_MAP},
                                         "отриц.", cache, offline)
    set_quota(episodes, flags)
    set_quota(ext_recs, flags)
    set_quota(nulls["rows"], flags, "negative")
    null_quota(nulls, episodes, flags)
    n_quota, n_undef = count_quota(episodes)
    n_out = len(episodes) - n_quota - n_undef
    defined = quota_defined(len(episodes), n_undef)
    # экстраполяция по определённым записям: неопределённые в неё не входят (WP5e)
    quota_ext = cal.extrapolate(n_quota, data["years_obs"], len(data["months"]))
    if not defined:
        print(f"в квоте (записи): не определено ни у одной из {len(episodes)} записей (флаги "
              f"{', '.join(flags) or 'нет'})", flush=True)
    else:
        print(f"записи: в квоте {n_quota}, не в квоте {n_out}, не определено {n_undef} из "
              f"{len(episodes)} (флаги {', '.join(flags) or 'нет'}); на 2019-2025 "
              f"{quota_ext[0]}-{quota_ext[1]}"
              + (f" (неопределённых {n_undef}, в расчёт не входят)" if n_undef else ""),
              flush=True)

    # положение по ветру (п. 4): атрибут записи с группой, отбор и квоту не меняет
    downwind = add_downwind(episodes + ext_recs, meta)
    # события (п. 3): event_id в каждую запись и двойника; квота, доли и экстраполяция по ним
    pos_ev = event_groups(episodes)
    ext_ev = event_groups(ext_recs)
    neg_ev = event_groups(nulls["rows"], data["wins"], negative=True)
    name_events([(episodes, pos_ev), (ext_recs, ext_ev)], EVENT_PREFIX["positive"])
    name_events([(nulls["rows"], neg_ev)], EVENT_PREFIX["negative"])
    ev = event_stats(episodes, nulls["rows"], pos_ev, neg_ev, flags, data["years_obs"],
                     len(data["months"]), getattr(args, "gate", "group"))
    ev["events_external_reference"] = len(ext_ev)
    ev["link_km"] = LINK_KM
    ev["rule"] = EVENT_RULE.format(km=LINK_KM)
    ev["multi_record"] = [{"event_id": episodes[e[0]]["event_id"],
                           "records": [episodes[k]["episode_id"] for k in e],
                           "in_quota": [episodes[k]["in_quota"] for k in e]}
                          for e in pos_ev if len(e) > 1]
    if ev["events_quota"] is None:
        print(f"события: {ev['events']} (в квоте не определено ни у одного)", flush=True)
    else:
        print(f"события: {ev['events']} из {len(episodes)} записей; в квоте {ev['events_quota']}, "
              f"не в квоте {ev['events_not_quota']}, не определено "
              f"{ev['events_quota_undetermined']}; на 2019-2025 {ev['events_quota_ext_lo']}-"
              f"{ev['events_quota_ext_hi']}; отрицательных событий {ev['negatives']}", flush=True)

    # сверка с перечнем ожиданий: та же функция, что в калибровке, на кандидатах квоты
    polys, ev_sample, soft_ids = data["polys"], data["ev_sample"], data["soft_ids"]
    cand_df = el[quota]
    m50 = cal.match_events(cand_df, ev_sample, polys)
    soft_events = [e for e in ev_sample if e["id"] in soft_ids]
    m100 = match_events_km(cand_df, soft_events, polys, MATCH_KM_SOFT)
    for rec in episodes:
        rec["expected_events"] = sorted(m50["per_row"].get(rec["_index"], []))
        rec["expected_events_100km"] = sorted(m100["per_row"].get(rec["_index"], []))
    ev_ctx = cal.event_context(ev_sample, polys, el)
    positive_dirs = ("всплеск", "рост уровня", "всплеск, затем провал")
    ev_table = []
    for e in ev_sample:
        got = m50["covered"].get(e["id"])
        soft = m100["covered"].get(e["id"])
        cx = ev_ctx[e["id"]]
        if got:
            status = "да: " + got[0]
        elif soft:
            status = f"только при {MATCH_KM_SOFT:g} км: " + soft[0]
        elif cx["n_sources"] == 0:
            status = "нет окна каталога рядом"
        elif cx["n_rows"] == 0:
            status = "нет пролётов с покрытием в эти дни"
        else:
            status = "нет"
        mark = " (условная координата)" if e["id"] in soft_ids else ""
        ev_table.append(f"| {e['id']}{mark} | {e['date']} | {e['direction']} | {e['place'][:60]} | "
                        f"{cx['n_sources']} | {cx['n_rows']} | {cal._n(cx['a_max_best'])} | {status} |")
    events_block = {
        "n_events": len(data["events"]), "n_in_sample": len(ev_sample),
        "n_positive": sum(1 for e in ev_sample if e["direction"] in positive_dirs),
        "n_hit": len(m50["covered"]), "n_rows_hit": len(m50["per_row"]),
        "n_soft": len(soft_events), "n_hit_soft": len(m100["covered"]),
        "n_rows_hit_soft": len(m100["per_row"]),
        "match_km": MATCH_KM, "match_km_soft": MATCH_KM_SOFT, "match_days": MATCH_DAYS,
        "covered": {k: sorted(v) for k, v in sorted(m50["covered"].items())},
        "covered_soft": {k: sorted(v) for k, v in sorted(m100["covered"].items())},
        "conditional_coord_ids": sorted(soft_ids),
        "disclaimer": "перечень ожиданий, не ground truth (CLAUDE.md §3.1)",
        "table": ev_table,
    }
    print(f"совпало с ожиданиями: {len(m50['covered'])} при {MATCH_KM:g} км, "
          f"{len(m100['covered'])} при {MATCH_KM_SOFT:g} км (условная координата)", flush=True)

    by_day = pd.Series([r["date"] for r in episodes]).value_counts() if episodes else pd.Series(dtype=int)
    config = {
        "gas": gas, "period": data["period"], "years": data["years"],
        "rule": rule["text"], "rule_measure": rule["measure"], "z": rule["z"], "c": rule["c"],
        "a": rule["a"], "rule_sha8": rule["sha8"],
        "normalisation": rule["norm"], "min_rows_scope": NORM_SCOPE[rule["norm"]],
        "norm_keys": list(NORM_KEYS[rule["norm"]]),
        # порог нормировки пролёта и заплатки индекса аэрозоля (решения архитектора 2026-09-26)
        "min_clean": rule["min_clean"], "min_clean_dropped": data["low_clean"],
        "aai_patch": data["aai_patch"],
        # события (п. 3): основной счёт квоты, долей и экстраполяции; записи ниже справочно
        "events": ev,
        # положение по ветру (п. 4): сколько записей получили поля
        "downwind": downwind,
        "rows_without_z": int(el[f"z_{rule['measure']}"].isna().sum()),
        "coverage": args.coverage, "min_rows": args.min_rows, "t": args.t,
        "rows_total": int(len(data["full"])), "rows_eligible": int(len(el)),
        "sources_total": int(data["full"]["source_id"].nunique()),
        "sources_eligible": int(el["source_id"].nunique()),
        "orbits_total": int(data["full"]["orbit"].nunique()),
        "months_observed": len(data["months"]), "years_observed": data["years_obs"],
        "months_period": cal.MONTHS_FULL,
        "months": [f"{y}-{m:02d}" for y, m in data["months"]],
        "episodes": len(episodes), "episodes_clean": n_clean,
        "episodes_aerosol_unknown": n_aero_unknown,
        # трактовка квоты (решение архитектора 2026-09-18): ни один из quota_flags не стоит;
        # состав кандидатов не меняет, но in_quota записей меняет, поэтому входит в episode_config. Неопределённые
        # записи (WP5e) в квоту и экстраполяцию не входят и считаются отдельно
        "quota_flags": list(flags),
        "episodes_quota": n_quota if defined else None,
        "episodes_not_quota": n_out if defined else None,
        "episodes_quota_undetermined": n_undef,
        "quota_ext_lo": quota_ext[0] if defined else None,
        "quota_ext_hi": quota_ext[1] if defined else None,
        "quota_target": list(TARGET),
        # «без флагов» по design.md §3 это без аэрозоля и без пожара; пожар виден только после
        # обогащения, поэтому при --no-enrich оба числа не определены
        "episodes_no_aerosol_fire": None if args.no_enrich else
            sum(1 for r in episodes if r["aerosol"] is False and not r.get("fire")),
        "episodes_no_flags": None if args.no_enrich else
            sum(1 for r in episodes if r["aerosol"] is False and not r.get("fire")
                and not r.get("edge")),
        "episodes_sources": len({r["source_id"] for r in episodes}),
        "episodes_days": int(len(by_day)), "episodes_max_per_day": int(by_day.max()) if len(by_day) else 0,
        "external_reference": len(ext_recs),
        "enriched": not args.no_enrich,
        "enrich_offline": None if offline is None else {
            "accepted_cache_version": offline,
            "note": "проверочный прогон без GEE: кэш обогащения этой версии принят как есть, "
                    "промахи кэша не досчитывались; не выпуск каталога"},
        "episode_criterion_version": EPISODE_CRITERION, "run_id": run_id,
        # полная конфигурация выпуска и её хэш (хвост run_id); v3lib.check_episode_config у потребителей
        "episode_config": ecfg, "episode_config_hash": ech,
        "run_date": time.strftime("%Y-%m-%d"),
        "window_km": WINDOW_KM, "crs_metric": cal.CRS_EQ,
        "quantification": "нет: d_sum_mol это интеграл аномалии, не эмиссия (CLAUDE.md §3.1)",
        "files": data["files"], "provenance_files": prov["files"],
        "params_hash": prov["params_hash"], "config_id": prov["config_id"],
        "algorithm_version": prov["algorithm_version"], "catalog_hash": prov["catalog_hash"],
        "criterion": prov["criterion"], "t_probe": prov.get("t_probe"),
        "stat_region": prov.get("stat_region"), "units": prov.get("units"),
        # подпись окон и tileScale таблиц (слои не 3.3.0): потребители сверяют окна с текущим каталогом
        **{k: prov[k] for k in ("windows_hash", "tile_scale") if prov.get(k) is not None},
        # 2026-10-09: catalog_hash выше это каталог источников сборки; таблицы сверены по сегментации,
        # их catalog_hash и предупреждение о расхождении (v3lib.check_tables_provenance)
        **{k: prov[k] for k in ("tables_catalog_hash", "segmentation_hash", "tables_with_segmentation_hash",
                                "catalog_hash_note") if prov.get(k) is not None},
        # источник уровня v_m и ассеты композита по месяцам (ревью Астры 2026-10-10, P1 №8); смешение только в пробе
        **{k: prov[k] for k in ("vm_source", "vm_composites_sha256", "vm_composites", "vm_mixed")
           if prov.get(k) is not None},
    }

    by_year = []
    no_z = el[f"z_{rule['measure']}"].isna()
    ev_year = events_by_year(episodes, data["years"])
    neg_ev_year = events_by_year(nulls["rows"], data["years"])
    for y in data["years"]:
        part = [r for r in episodes if r["date"].startswith(str(y))]
        neg_part = [r for r in nulls["rows"] if r["date"].startswith(str(y))]
        in_year = el["year"] == y
        n_q, n_u = count_quota(part)
        by_year.append({"year": y, "cand": len(part), "quota": n_q, "quota_undetermined": n_u,
                        "events": ev_year[y][0], "events_quota": ev_year[y][1],
                        "events_quota_undetermined": ev_year[y][2],
                        "neg_events": neg_ev_year[y][0],
                        "clean": sum(1 for r in part if r["aerosol"] is False),
                        "sources": len({r["source_id"] for r in part}), "neg": len(neg_part),
                        "rows": int(in_year.sum()), "no_z": int((in_year & no_z).sum())})
    by_month = cal.month_breakdown(el, rule["measure"], rule["z"], rule["c"], rule["a"])
    # разбивка флагов по календарным месяцам: пожарный сезон виден только так (замечание 3.0)
    flags_by_month = []
    for label in sorted({r["date"][:7] for r in episodes}):
        part = [r for r in episodes if r["date"].startswith(label)]
        n_q, n_u = count_quota(part)
        flags_by_month.append({
            "label": label, "n": len(part),
            "fire": sum(1 for r in part if r.get("fire")),
            "fire_near": sum(1 for r in part if r.get("fire_near")),
            "aerosol": sum(1 for r in part if r["aerosol"]),
            "aerosol_group": sum(1 for r in part if r.get("aerosol_group")),
            "clean": sum(1 for r in part if r["aerosol"] is False and not r.get("fire")),
            "quota": n_q, "quota_undetermined": n_u})

    with_centroid = [r for r in episodes + ext_recs if r.get("group_lon_deg") is not None]
    return {
        "rule": rule, "config": config, "null_control": nulls, "events": events_block,
        "episodes": episodes, "external": ext_recs, "runtime": runtime,
        "runtime_negatives": runtime_neg, "runtime_field": runtime_field,
        "by_year": by_year, "by_month": by_month,
        "with_centroid": len(with_centroid),
        "in_window": sum(1 for r in with_centroid if r.get("centroid_in_window")),
        "n_fire": sum(1 for r in episodes + ext_recs if r.get("fire")),
        "n_fire_near": sum(1 for r in episodes + ext_recs if r.get("fire_near")),
        "n_fire_near_field": sum(1 for r in episodes + ext_recs if r.get("fire_near_field")),
        "n_edge": sum(1 for r in episodes + ext_recs if r.get("edge")),
        "n_lowcov": sum(1 for r in episodes + ext_recs if r.get("low_coverage")),
        "n_aero_group": sum(1 for r in episodes + ext_recs if r.get("aerosol_group")),
        "flags_by_month": flags_by_month,
        "downwind_summary": downwind_summary(episodes),
        "downwind_external": downwind_summary(ext_recs),
    }


def rule_with_z(rule: dict, z: float) -> dict:
    """То же правило при другом пороге z для перебора `--z-sweep`.

    Строка собирается заново и канонизируется `parse_rule`: sha8 и `run_id` каждого Z обязаны
    получаться тем же путём, что у правила из командной строки.
    """
    text = f"{rule['measure']}:z>={z:g},c<={rule['c']:g}"
    if rule["a"]:
        text += f",a>={rule['a']:g}"
    return parse_rule(text, rule["norm"], rule["min_clean"])


def json_content_sha256(path: Path) -> str | None:
    """sha256 канонического JSON файла (не зависит от переводов строк и отступов); None, если файла нет."""
    path = Path(path)
    if not path.exists():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    return hashlib.sha256(json.dumps(doc, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
                          .encode("utf-8")).hexdigest()


def tables_signature(files: list[str], base: Path | None = None) -> dict:
    """Подпись прочитанных таблиц «источник × пролёт»: имя -> sha256 содержимого из манифеста скачивания
    (его сверяет cal.check_rows_file при чтении), у файла без манифеста sha256 самого файла; и sha256 перечня."""
    base = EP if base is None else Path(base)
    out = {}
    for name in sorted(files):
        mp = v3lib.manifest_path(base / name)
        sha = json.loads(mp.read_text(encoding="utf-8")).get("sha256") if mp.exists() else None
        out[name] = sha or v3lib.file_sha256(base / name)
    return {"files": len(out), "sha256": hashlib.sha256(json.dumps(out, sort_keys=True).encode("utf-8")).hexdigest()}


def episode_settings(args: argparse.Namespace, flags: tuple[str, ...], z_values: list[float] | None,
                     enrich_version: str | None) -> dict:
    """Настройки прогона из командной строки, которые входят в episode_config (кроме правила)."""
    return {"coverage": float(args.coverage), "min_rows": int(args.min_rows), "t": float(args.t),
            "enrich": not args.no_enrich, "enrich_version": enrich_version, "limit": int(args.limit or 0),
            "offline_cache": args.offline_cache, "quota_flags": list(flags),
            "z_sweep": None if not z_values else [float(z) for z in z_values],
            "gate": args.gate if z_values else None, "allow_mixed_vm": bool(getattr(args, "allow_mixed_vm", False))}


def acceptance_block(settings: dict, tiers: dict | None = None) -> dict | None:
    """Правило приёмки в episode_config: версия, доля ложных, порог квоты, строка gate и выбранные Z обоих ярусов.

    Без перебора Z ярусов нет: None. В прогоне одного Z внутри перебора выбранные Z ещё не известны (None); каталог
    получает блок с выбранными Z (finalize_release), поэтому хвост его run_id отличается от прогона того же Z."""
    if not settings.get("z_sweep"):
        return None
    tiers = tiers or {}
    return {"rule_version": ACCEPTANCE_RULE_VERSION, "false_share_max": FALSE_SHARE_MAX, "quota_min": QUOTA_MIN,
            "gate": settings["gate"], "z_reliable": tiers.get("z_reliable"), "z_candidate": tiers.get("z_candidate")}


def episode_config(rule: dict, settings: dict, inputs: dict, tiers: dict | None = None) -> dict:
    """Полная конфигурация выпуска эпизодов (ревью Астры 2026-10-10, P1 №7; хэш v3lib.episode_config_hash).

    Блоки: отбор (правило, мера и пороги, покрытие окна), нормировка (по чему, ключи, минимум строк, порог
    n_clean), обогащение (включено ли, уровень группы t, версия обогащения и кэша, окно, отладочный предел,
    проверочный прогон), объединение событий (порог связи и правило), квота и перебор Z (флаги квоты, сетка
    перебора и строка контроля), правило приёмки (с 2026-10-11: версия, доля ложных, порог квоты, строка gate,
    выбранные Z ярусов «надёжные» и «кандидаты»; `tiers` из select_tiers), входы (подписи слоёв, каталога,
    сегментации, окон, таблиц и их содержимого, заплаток, перечня ожиданий, источник уровня v_m и подпись ассетов
    композита, разрешение смешения для проб). settings: episode_settings; inputs: происхождение таблиц
    (cal.load_provenance) и подписи файлов (tables, aai_patch, expected_events)."""
    return {
        "version": EPISODE_CONFIG_VERSION, "episode_criterion_version": EPISODE_CRITERION,
        "selection": {"rule": rule["text"], "measure": rule["measure"], "z": rule["z"], "c": rule["c"],
                      "a": rule["a"], "coverage": settings["coverage"]},
        "normalisation": {"norm": rule["norm"], "norm_keys": list(NORM_KEYS[rule["norm"]]),
                          "min_rows": settings["min_rows"], "min_clean": rule["min_clean"]},
        "enrichment": {"enabled": settings["enrich"], "t": settings["t"], "enrich_version": settings["enrich_version"],
                       "cache_version": CACHE_VERSION, "window_km": WINDOW_KM, "limit": settings["limit"],
                       "offline_cache": settings["offline_cache"]},
        "events": {"link_km": LINK_KM, "rule": EVENT_RULE.format(km=LINK_KM)},
        "quota": {"quota_flags": list(settings["quota_flags"]), "z_sweep": settings["z_sweep"],
                  "gate": settings["gate"]},
        "acceptance": acceptance_block(settings, tiers),
        "inputs": {**{k: inputs.get(k) for k in EPISODE_INPUT_KEYS},
                   "allow_mixed_vm": settings["allow_mixed_vm"], "tables": inputs.get("tables"),
                   "aai_patch": inputs.get("aai_patch"), "expected_events_sha256": inputs.get("expected_events_sha256")},
    }


def release_run_id(data: dict, ech: str) -> str:
    """run_id выпуска: слои, газ, период, params_hash и catalog_hash таблиц, хвост из episode_config_hash."""
    prov = data["prov"]
    return (f"{prov['config_id']}_{data['gas']}_{data['period']}_{prov['params_hash'][:8]}_"
            f"{prov['catalog_hash'][:6]}_{ech[:8]}")


def sweep_row(ctx: dict) -> dict:
    """Строка сводной таблицы `--z-sweep` из контекста одного прогона.

    С 2026-09-26 (решение архитектора, п. 3) основные ключи строки считаются по событиям (`config.events`):
    их читают `tier_conditions` и `select_tiers`, поэтому ярусы приёмки идут по событиям. Те же числа по записям
    лежат в `records` справочно. `run_id` строки: прогон этого Z до выбора ярусов (episode_config без выбранных
    Z); run_id каталога в `config.run_id`. Интервал экстраполяции справочный, в правило приёмки он не входит.
    """
    cfg, nulls, ev = ctx["config"], ctx["null_control"], ctx["config"]["events"]
    return {"z": cfg["z"], "rule": cfg["rule"], "run_id": cfg["run_id"], "unit": "events",
            "episodes": ev["events"], "episodes_quota": ev["events_quota"],
            "episodes_quota_undetermined": ev["events_quota_undetermined"],
            "positives_quota": ev["positives_quota"],
            "negatives": ev["negatives"], "negatives_quota": ev["negatives_quota"],
            "negatives_quota_undetermined": ev["quota_undetermined_negatives"],
            "negatives_quota_field": ev["negatives_quota_field"],
            "positives_quota_field": ev["positives_quota_field"],
            "positives_quota_field_undetermined": ev["quota_field_undetermined_positives"],
            "negatives_quota_field_undetermined": ev["quota_field_undetermined_negatives"],
            "false_share": ev["false_share"], "false_share_lo": ev["false_share_lo"],
            "false_share_hi": ev["false_share_hi"],
            "false_share_quota": ev["false_share_quota"], "false_share_quota_lo": ev["false_share_quota_lo"],
            "false_share_quota_hi": ev["false_share_quota_hi"],
            "false_share_quota_field": ev["false_share_quota_field"],
            "false_share_quota_field_lo": ev["false_share_quota_field_lo"],
            "false_share_quota_field_hi": ev["false_share_quota_field_hi"],
            "quota_ext_lo": ev["events_quota_ext_lo"], "quota_ext_hi": ev["events_quota_ext_hi"],
            "records": {"episodes": cfg["episodes"], "episodes_quota": cfg["episodes_quota"],
                        "episodes_quota_undetermined": cfg["episodes_quota_undetermined"],
                        "negatives": nulls["negatives"],
                        "negatives_quota": nulls["negatives_quota"],
                        "false_share": nulls["false_share"],
                        "false_share_quota": nulls["false_share_quota"],
                        "false_share_quota_field": nulls["false_share_quota_field"],
                        "quota_ext_lo": cfg["quota_ext_lo"], "quota_ext_hi": cfg["quota_ext_hi"]}}


# ---------------------------------------------------------------- ярусы приёмки (решение 2026-10-11, п. 1)

def tier_conditions(row: dict, gate: str = "group") -> tuple[bool, bool]:
    """Два условия правила приёмки на числах одного Z (строка перебора или счёт каталога).

    Первое: доля ложных в квоте по строке контроля `gate` (`GATE_SHARE`) не больше `FALSE_SHARE_MAX`. Второе:
    событий в квоте (`episodes_quota`, точечный счёт по событиям, по точке группы, как `in_quota` записей) не
    меньше `QUOTA_MIN`. Доля и число считаются по определённым событиям (WP5e); нет числа, значит условие не
    выполнено (ноль читался бы как «ложных нет»).
    """
    share = row.get(GATE_SHARE[gate])
    quota = row.get("episodes_quota")
    return (share is not None and share <= FALSE_SHARE_MAX, quota is not None and quota >= QUOTA_MIN)


def select_tiers(rows: list[dict], gate: str = "group") -> dict:
    """Ярусы эпизодов по строкам перебора Z (правило `ACCEPTANCE_RULE_VERSION`, решение архитектора 2026-10-11).

    «Надёжные»: наименьший Z сетки, у которого доля ложных по строке `gate` не больше 5 % (буквально наименьший:
    Z между ним и строгим концом сетки с большей долей ему не мешают). «Кандидаты»: наибольший Z сетки не строже Z
    надёжных, у которого событий в квоте не меньше 30. Оговорка «не строже Z надёжных» держит ярусы вложенными,
    как у источников каталога; если 30 событий набираются уже при Z строже надёжного, порог надёжных выполняет оба
    условия сам, и ярусы совпадают (`z_candidate_literal` хранит наибольший Z с 30 событиями без оговорки). Без
    яруса надёжных кандидаты берутся по всей сетке. Каталог пишется при Z кандидатов, без них при Z надёжных; без
    обоих `z_catalog` None. `single_threshold`: есть ли Z сетки, выполняющий оба условия сразу.
    """
    cond = {float(r["z"]): tier_conditions(r, gate) for r in rows}
    z_rel = min((z for z, (f, _) in cond.items() if f), default=None)
    quota = [z for z, (_, q) in cond.items() if q]
    z_cand = max((z for z in quota if z_rel is None or z <= z_rel), default=None)
    both = sorted((z for z, (f, q) in cond.items() if f and q), reverse=True)
    return {"z_reliable": z_rel, "z_candidate": z_cand, "z_candidate_literal": max(quota, default=None),
            "z_catalog": z_cand if z_cand is not None else z_rel,
            "single_threshold": bool(both), "z_both": both,
            "coincide": z_rel is not None and z_rel == z_cand,
            "conditions": {f"{z:g}": {"false_ok": f, "quota_ok": q}
                           for z, (f, q) in sorted(cond.items(), reverse=True)}}


def _event_key(rec: dict) -> str:
    return rec.get("event_id") or rec["episode_id"]


def mark_acceptance(ctx: dict, rel_ctx: dict | None, tiers: dict) -> dict:
    """Ярус приёмки каждой записи каталога и отрицательного двойника; проверка вложенности ярусов.

    Каталог записан при `tiers["z_catalog"]`. Запись «надёжная», если та же строка таблицы (`_index`) прошла
    правило при Z надёжных (`rel_ctx`, прогон того Z; при совпадении ярусов это сам каталог). Мягкий Z даёт
    надмножество кандидатов строгого (тот же отбор по z источника, компактности и пику), поэтому каждая запись
    прогона при Z надёжных обязана найтись в каталоге с тем же `episode_id` и той же квотой, а каждое её событие
    целиком внутри одного события каталога (склейка по центроидам или окнам одиночной связью при добавлении
    записей только сливает события). Иначе отказ: ярус не вложен. Без яруса надёжных все записи кандидаты, без
    обоих ярусов ярус пуст. Возвращает счёт по частям: записи и события по ярусам, события в квоте, слияния.
    """
    parts = {"episodes": (ctx["episodes"], None if rel_ctx is None else rel_ctx["episodes"]),
             "external": (ctx["external"], None if rel_ctx is None else rel_ctx["external"]),
             "negatives": (ctx["null_control"]["rows"],
                           None if rel_ctx is None else rel_ctx["null_control"]["rows"])}
    out = {}
    for name, (recs, rel) in parts.items():
        if tiers.get("z_catalog") is None:
            for r in recs:
                r["acceptance_tier"] = None
        elif tiers.get("z_reliable") is None or rel is None:
            for r in recs:
                r["acceptance_tier"] = TIER_CANDIDATE
        else:
            by_index = {r["_index"]: r for r in recs}
            bad = []
            for r in rel:
                got = by_index.get(r["_index"])
                if got is None:
                    bad.append(f"{r['episode_id']}: нет в каталоге")
                elif got["episode_id"] != r["episode_id"] or got.get("in_quota") != r.get("in_quota"):
                    bad.append(f"{r['episode_id']}: в каталоге {got['episode_id']}, квота {got.get('in_quota')} "
                               f"против {r.get('in_quota')}")
            if bad:
                raise SystemExit(f"ярус «надёжные» (Z = {tiers['z_reliable']:g}) не вложен в каталог (Z = "
                                 f"{tiers['z_catalog']:g}), {name}: " + "; ".join(bad[:5]))
            rel_idx = {r["_index"] for r in rel}
            for r in recs:
                r["acceptance_tier"] = TIER_RELIABLE if r["_index"] in rel_idx else TIER_CANDIDATE
            # событие яруса надёжных целиком внутри одного события каталога
            rel_events: dict[str, set] = {}
            for r in rel:
                rel_events.setdefault(_event_key(r), set()).add(_event_key(by_index[r["_index"]]))
            split = {k: sorted(v) for k, v in rel_events.items() if len(v) > 1}
            if split:
                raise SystemExit(f"ярус «надёжные» не вложен в каталог, {name}: событие разошлось по событиям "
                                 f"каталога: {split}")
        groups: dict[str, list[dict]] = {}
        for r in recs:
            groups.setdefault(_event_key(r), []).append(r)
        ev_tier = {k: (TIER_RELIABLE if any(r["acceptance_tier"] == TIER_RELIABLE for r in v) else TIER_CANDIDATE)
                   for k, v in groups.items()}
        ev_quota = {k: all(r.get("in_quota") is True for r in v) for k, v in groups.items()}
        merged = 0
        if rel is not None and tiers.get("z_reliable") is not None and tiers.get("z_catalog") is not None:
            by_index = {r["_index"]: r for r in recs}
            per_cat: dict[str, set] = {}
            for r in rel:
                per_cat.setdefault(_event_key(by_index[r["_index"]]), set()).add(_event_key(r))
            merged = sum(len(v) - 1 for v in per_cat.values() if len(v) > 1)
        out[name] = {
            "records": {t: sum(1 for r in recs if r["acceptance_tier"] == t) for t in (TIER_RELIABLE, TIER_CANDIDATE)},
            "events": {t: sum(1 for v in ev_tier.values() if v == t) for t in (TIER_RELIABLE, TIER_CANDIDATE)},
            "events_quota": {t: sum(1 for k, v in ev_tier.items() if v == t and ev_quota[k])
                             for t in (TIER_RELIABLE, TIER_CANDIDATE)},
            "events_merged": merged,
        }
    return out


def tier_summary(row: dict | None) -> dict | None:
    """Числа яруса из строки перебора его Z: события (основной счёт) и записи в квоте справочно."""
    if row is None:
        return None
    keys = ("z", "run_id", "episodes", "episodes_quota", "episodes_quota_undetermined", "positives_quota",
            "negatives", "negatives_quota", "negatives_quota_undetermined", "false_share", "false_share_lo",
            "false_share_hi", "false_share_quota", "false_share_quota_lo", "false_share_quota_hi",
            "positives_quota_field", "positives_quota_field_undetermined", "negatives_quota_field",
            "negatives_quota_field_undetermined", "false_share_quota_field", "false_share_quota_field_lo",
            "false_share_quota_field_hi", "quota_ext_lo", "quota_ext_hi")
    rec = row.get("records") or {}
    return {**{k: row.get(k) for k in keys}, "records": rec.get("episodes"), "records_quota": rec.get("episodes_quota")}


def noise_spread(gas: str) -> dict | None:
    """Разброс кольца S летом у чистых площадок из синтетики synthetic-v2 (`NOISE_FILE` в папке каталога): для
    текста «единого порога нет». None, если файла нет. Числа только из файла, не из записи решения."""
    path = CAT / NOISE_FILE.format(gas=gas)
    if not path.exists():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    vals = [float(v["S_summer_median"]) for v in (doc.get("ring_spread") or {}).values()
            if v.get("S_summer_median") is not None]
    if not vals:
        return None
    layers = (doc.get("config") or {}).get("layers") or {}
    return {"file": path.name, "sha256": v3lib.file_sha256(path), "run_id": (doc.get("provenance") or {}).get("run_id"),
            "layers_version": layers.get("version"), "params_hash": layers.get("params_hash"),
            "sites": len(vals), "min": min(vals), "max": max(vals), "median": float(np.median(vals)),
            "unit": "мкмоль/м²",
            "what": "S = max(mad, пол) · 1,4826 в ячейке площадки, медиана по месяцам 6, 7, 8 2021-2022"}


def finalize_release(ctx: dict, data: dict, tiers: dict) -> None:
    """Выбранные Z ярусов в episode_config каталога, его хэш и run_id; run_id у config и у всех записей."""
    ecfg = episode_config(ctx["rule"], data["settings"], data["inputs"], tiers)
    ech = v3lib.episode_config_hash(ecfg)
    run_id = release_run_id(data, ech)
    for rec in ctx["episodes"] + ctx["external"] + ctx["null_control"]["rows"]:
        rec["run_id"] = run_id
    ctx["config"].update({"episode_config": ecfg, "episode_config_hash": ech, "run_id": run_id})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gas", default="NO2")
    ap.add_argument("--years", default="2019-2021")
    ap.add_argument("--rule", default="m1:z>=20,c<=0.2", help='например "m4:z>=9,c<=0.2,a>=6"')
    ap.add_argument("--coverage", type=float, default=0.5, help="порог n_valid / n_window")
    ap.add_argument("--norm", choices=NORMALISATIONS, default=None,
                    help="по чему нормировать: period (весь ряд источника, по умолчанию) или "
                         "month (ряд источника внутри календарного месяца)")
    ap.add_argument("--min-rows", type=int, default=8,
                    help="минимум строк для нормировки: при --norm period это строки источника "
                         "за период, при --norm month это строки источника в том месяце")
    ap.add_argument("--t", type=float, default=4.0, help="уровень a для группы при обогащении")
    ap.add_argument("--quota-flags", default=QUOTA_FLAGS_DEFAULT,
                    help="флаги трактовки квоты через запятую: запись «в квоте», если не стоит "
                         f"ни один из них; доступны {', '.join(QUOTA_FLAG_FIELDS)}; пустая "
                         "строка: квота без флагов. Входит в episode_config_hash и run_id")
    ap.add_argument("--z-sweep", default=None,
                    help="список порогов z через запятую, например «20,18,16,14,12,10»: то же правило "
                         "пересобирается при каждом; ярус «надёжные» при наименьшем Z с долей ложных "
                         "не больше 5 %, ярус «кандидаты» при наибольшем Z (не строже надёжных) с не "
                         "меньше чем 30 событиями в квоте; каталог пишется при Z кандидатов (правило "
                         f"{ACCEPTANCE_RULE_VERSION})")
    ap.add_argument("--gate", choices=tuple(GATE_SHARE), default="group",
                    help="по какой строке нулевого контроля считать долю ложных яруса «надёжные» в "
                         "--z-sweep: group: в квоте по точке группы, как флаг стоит в записи "
                         "каталога (по умолчанию, решение архитектора 2026-10-08, п. 2); field: "
                         "симметричная строка, обе стороны по точке поля")
    ap.add_argument("--cache", default=None,
                    help="файл кэша обогащения (по умолчанию docs/v3/episodes/"
                         "enrich_cache_{gas}.json); «none»: без кэша")
    ap.add_argument("--no-enrich", action="store_true", help="без GEE: только отбор и контроль")
    ap.add_argument("--min-clean", type=int, default=None,
                    help="нижний порог n_clean нормировки пролёта (по умолчанию "
                         f"{cal.MIN_CLEAN_DEFAULT}): строки с меньшим числом чистых ячеек не "
                         "входят в z, кандидатов и нулевой контроль; 0 без порога (как раньше). "
                         "Входит в правило (nclean>=N) и в run_id")
    ap.add_argument("--offline-cache", default=None, metavar="ВЕРСИЯ",
                    help="проверочный прогон без GEE: принять кэш обогащения этой версии "
                         "(например episodes-enrich-2026-09-18) как есть, промахи кэша не "
                         "досчитывать, кэш не сохранять; нужен --out вне docs/v3/episodes")
    ap.add_argument("--limit", type=int, default=0, help="обогатить только первые N (отладка)")
    ap.add_argument("--allow-mixed-vm", action="store_true",
                    help="проба: принять месяцы с уровнем v_m не из ассетов композита (смешение пишется в config и "
                         "отчёт, входит в episode_config); окончательный выпуск слоёв 3.5.0 только по ассетам")
    ap.add_argument("--out", default=None, help="префикс выходных файлов без расширения")
    args = ap.parse_args()

    rule = parse_rule(args.rule, args.norm, args.min_clean)
    flags = parse_quota_flags(args.quota_flags)
    z_values = None
    if args.z_sweep:
        z_values = sorted({float(x) for x in args.z_sweep.split(",") if x.strip()}, reverse=True)
        if not z_values:
            raise SystemExit("--z-sweep задан пустым списком")
    if args.offline_cache:
        # проверочный прогон не должен ни трогать GEE, ни писать в docs/v3/episodes
        if args.no_enrich or (args.cache or "").lower() == "none":
            raise SystemExit("--offline-cache нужен кэш обогащения: без --no-enrich и не --cache none")
        if not args.out:
            raise SystemExit("--offline-cache: задайте --out вне docs/v3/episodes")
        out_dir = Path(args.out).resolve().parent
        # вне папок эпизодов всех версий, а не только текущей: после переключения на 3.4.0 проверка по
        # одной EP пропускала запись в docs/v3/episodes 3.3.0 (ревью Астры 2026-09-27, Р1)
        for ep_dir in (v3lib.episodes_dir(v) for v in v3lib.EPISODES_DIRS):
            if out_dir == ep_dir.resolve() or ep_dir.resolve() in out_dir.parents:
                raise SystemExit(f"--offline-cache: выход {args.out} внутри {ep_dir}; проверочный прогон "
                                 f"пишется только вне папок эпизодов")
    if args.gate != "group" and not args.z_sweep:
        print("ключ --gate действует только вместе с --z-sweep, здесь он ни на что не влияет",
              flush=True)
    years = cal.parse_years(args.years)
    period = args.years if "-" in args.years else str(years[0])
    print(f"правило: {rule['text']} (sha8 {rule['sha8']}), нормировка: "
          f"{NORM_SCOPE[rule['norm']]}, квота без флагов: {', '.join(flags) or 'нет'}", flush=True)

    patches: list[dict] = []
    # таблица с заплатками, меры, покрытие и порог n_clean: та же функция, что у потребителей
    # каталога (episodes_map, episodes_fire_base_rate); порог снимает строки до нормировки, они
    # не входят ни в z, ни в правило, ни в контроль
    full, elig, files = cal.rule_rows(args.gas, years, args.coverage, rule["min_clean"],
                                      patch_log=patches)
    low_clean = cal.low_clean_counts(full, args.coverage, rule["min_clean"])
    if rule["min_clean"] > 0:
        print(f"порог n_clean ≥ {rule['min_clean']}: снято строк с покрытием "
              f"{low_clean['dropped_eligible']} из {low_clean['rows_eligible']} (всего в таблице "
              f"{low_clean['dropped']} из {low_clean['rows']})", flush=True)
    # z по всему ряду источника считается всегда: при norm=month он идёт в запись как z_period,
    # чтобы две нормировки можно было сравнить по одной и той же строке
    el_period = cal.add_z(elig, args.min_rows)
    el = el_period if rule["norm"] == "period" else cal.add_z(
        elig, args.min_rows, keys=NORM_KEYS[rule["norm"]])
    el["z_period_pos"] = el_period[f"z_{rule['measure']}"]
    el["z_period_neg"] = el_period[f"z_{rule['measure']}_neg"]
    el["n_rows_month"] = el.groupby(["source_id", "year", "month"])["a_max"].transform("size")
    months = sorted({(int(y), int(m)) for y, m in el[["year", "month"]].itertuples(index=False)})
    years_obs = len({y for y, _ in months})
    print(f"строк с покрытием ≥ {args.coverage:g}: {len(el)}; месяцев {len(months)}, "
          f"лет {years_obs}", flush=True)

    prov = load_provenance(args.gas, years, months, args.allow_mixed_vm)
    if prov.get("vm_mixed"):
        print(f"ПРОБА: уровень v_m не только из ассетов композита ({ {s: len(v) for s, v in prov['vm_mixed'].items()} }), "
              "смешение записано в config; это не окончательный выпуск", flush=True)
    if prov.get("t_probe") is not None and float(prov["t_probe"]) != args.t:
        print(f"ВНИМАНИЕ: таблица посчитана при T_PROBE = {prov['t_probe']}, а обогащение идёт "
              f"при T = {args.t}: меры m3/m4 и группа считаются на разных уровнях", flush=True)

    events = cal.load_expected(args.gas)
    polys, _names = cal.source_polygons(args.gas)
    # окна полей в EPSG:6931 тем же путём, что в episodes_events: склейка отрицательных двойников
    _fields, wins, _fwd, _src_sha = _events_module().field_windows(args.gas)
    data = {
        "gas": args.gas, "years": years, "period": period, "el": el, "full": full, "files": files,
        "months": months, "years_obs": years_obs, "prov": prov, "meta": source_meta(args.gas),
        "polys": polys, "events": events,
        "ev_sample": cal.events_in_sample(events, set(months)),
        "soft_ids": conditional_coord_ids(), "quota_flags": flags,
        "wins": wins, "low_clean": low_clean, "aai_patch": patches,
        # полная конфигурация выпуска (episode_config): настройки и подписи входов, общие для всех Z перебора
        "settings": episode_settings(args, flags, z_values, enrich_version_for(args)),
        "inputs": {**{k: prov.get(k) for k in EPISODE_INPUT_KEYS},
                   "tables": tables_signature(files),
                   "aai_patch": [{"file": p.get("file"), "sha256": p.get("sha256")} for p in patches],
                   "expected_events_sha256": json_content_sha256(EP / "expected_events.json")},
    }

    cache_path = None
    if not args.no_enrich and (args.cache or "").lower() != "none":
        cache_path = Path(args.cache) if args.cache else EP / f"enrich_cache_{args.gas}.json"
    ident = {"params_hash": prov.get("params_hash"), "windows_hash": prov.get("windows_hash")}
    cache = None if cache_path is None else load_cache(cache_path, args.gas, ident)
    if cache is not None:
        print(f"кэш обогащения: {cache_path} ({len(cache['rows'])} пролётов, "
              f"{len(cache['field_fire'])} точек поля)", flush=True)
    if args.offline_cache:
        if not cache["rows"] or cache.get("enrich_version") != args.offline_cache:
            raise SystemExit(f"--offline-cache {args.offline_cache}: в кэше {cache_path} версия "
                             f"{cache.get('enrich_version')}, пролётов {len(cache['rows'])}; "
                             f"принимается только непустой кэш заданной версии")
        print(f"ПРОВЕРОЧНЫЙ ПРОГОН без GEE: кэш версии {args.offline_cache} принят как есть, "
              f"промахи не досчитываются, кэш не сохраняется", flush=True)

    sweep = None
    if z_values:
        rows, by_z = [], {}
        for z in z_values:  # от строгого к мягкому: мягкий Z даёт надмножество, кэш срабатывает
            print(f"\n--- Z = {z:g} ---", flush=True)
            by_z[z] = run_rule(rule_with_z(rule, z), data, args, cache)
            rows.append(sweep_row(by_z[z]))
            if cache is not None and not args.offline_cache:
                save_cache(cache_path, cache)
        tiers = select_tiers(rows, args.gate)
        z_cat = tiers["z_catalog"]
        if z_cat is None:
            print(f"\nни один Z из {z_values} не дал ни одного яруса (доля ложных по строке "
                  f"«{GATE_LABEL[args.gate]}» не больше {FALSE_SHARE_MAX:g}, событий в квоте не меньше "
                  f"{QUOTA_MIN}): каталог собирается при Z = {rule['z']:g} из --rule, ярус записей пуст", flush=True)
            ctx = by_z.get(rule["z"]) or run_rule(rule, data, args, cache)
        else:
            ctx = by_z[z_cat]
        rel_ctx = None if tiers["z_reliable"] is None else by_z[tiers["z_reliable"]]
        marks = mark_acceptance(ctx, rel_ctx, tiers)
        other = "field" if args.gate == "group" else "group"
        other_t = select_tiers(rows, other)
        row_of = {float(r["z"]): r for r in rows}
        sweep = {"z_values": z_values, "rows": rows, "fallback": rule["z"],
                 "gate": args.gate, "gate_share": GATE_SHARE[args.gate],
                 "unit": "события (решение архитектора 2026-09-26, п. 3); числа по записям "
                         "в rows[].records справочно",
                 "rows_run_id": "run_id строки: прогон этого Z до выбора ярусов; run_id каталога в config.run_id",
                 "criterion": f"правило приёмки {ACCEPTANCE_RULE_VERSION} (config.acceptance): ярус «надёжные» при "
                              f"наименьшем Z с долей ложных по строке «{GATE_LABEL[args.gate]}» не больше "
                              f"{FALSE_SHARE_MAX:g}, ярус «кандидаты» при наибольшем Z не строже надёжных с не меньше "
                              f"чем {QUOTA_MIN} событиями в квоте; неопределённые события в счёт не входят"}
        acceptance = {
            "rule_version": ACCEPTANCE_RULE_VERSION, "decision": ACCEPTANCE_DECISION,
            "false_share_max": FALSE_SHARE_MAX, "quota_min": QUOTA_MIN,
            "gate": args.gate, "gate_share": GATE_SHARE[args.gate], "gate_label": GATE_LABEL[args.gate],
            **tiers,
            "z_fallback": rule["z"] if z_cat is None else None,
            "reliable": tier_summary(row_of.get(tiers["z_reliable"])),
            "candidate": tier_summary(row_of.get(tiers["z_candidate"])),
            "catalog": marks,
            "other_gate": {"gate": other, "z_reliable": other_t["z_reliable"], "z_candidate": other_t["z_candidate"],
                           "single_threshold": other_t["single_threshold"]},
            "noise": None if tiers["single_threshold"] else {g: noise_spread(g) for g in GAS_RU},
        }
        ctx["z_sweep"] = sweep
        ctx["config"]["z_sweep"] = sweep
        ctx["config"]["acceptance"] = acceptance
        finalize_release(ctx, data, tiers)
        p = marks["episodes"]
        print(f"\nярусы ({ACCEPTANCE_RULE_VERSION}, доля по строке «{GATE_LABEL[args.gate]}»): надёжные при Z = "
              f"{tiers['z_reliable']}, кандидаты при Z = {tiers['z_candidate']}, каталог при Z = {z_cat}; "
              f"записей надёжных {p['records'][TIER_RELIABLE]}, только кандидатов {p['records'][TIER_CANDIDATE]}; "
              f"единый порог {'есть' if tiers['single_threshold'] else 'нет'}; run_id {ctx['config']['run_id']}",
              flush=True)
    else:
        ctx = run_rule(rule, data, args, cache)
        # без перебора Z ярусы не определяются: acceptance_tier пуст, правила приёмки в config нет
        mark_acceptance(ctx, None, {"z_reliable": None, "z_candidate": None, "z_catalog": None})
        ctx["config"]["acceptance"] = None

    if cache is not None:
        if not args.offline_cache:
            save_cache(cache_path, cache)
        # путь кэша относительно корня репозитория: в config не попадает путь worktree или checkout (2026-10-11)
        ctx["config"]["enrich_cache"] = repo_relative(cache_path)

    prefix = Path(args.out) if args.out else EP / f"episodes_{args.gas}_{ctx['config']['period']}"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    features = [to_feature(r) for r in ctx["episodes"] + ctx["external"]]
    nulls_out = dict(ctx["null_control"])
    nulls_out["rows"] = [{k: r.get(k) for k in FIELDS if k in r}
                         for r in ctx["null_control"]["rows"]]
    runtime_out = None if ctx["runtime"] is None else dict(ctx["runtime"])
    if runtime_out is not None and ctx["runtime_field"] is not None:
        runtime_out["field_point"] = ctx["runtime_field"]
    if runtime_out is not None and ctx["runtime_negatives"] is not None:
        runtime_out["negatives"] = ctx["runtime_negatives"]
    gj, csv_path = write_outputs(prefix, features, ctx["config"], nulls_out, ctx["events"],
                                 runtime_out)
    md = prefix.with_suffix(".md")
    write_report(md, ctx)
    print(f"записано: {gj.name}, {csv_path.name}, {md.name}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
