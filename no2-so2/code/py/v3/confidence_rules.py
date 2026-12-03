"""Правило понижения уверенности по флагам артефактов без Earth Engine (DNA v3 §3.9; решение архитектора
2026-10-09; ревью Астры 2026-10-10, P1 №9, принято архитектором 2026-10-11).

Одно определение для всех потребителей: flag_artefacts (уверенность записей каталога и строка
`confidence_downgrade` блока config, входящего в catalog_hash), confidence_calibrate (колонка «после флагов»
калибровки уровня) и sensitivity_v350 (варианты уровня t). До 2026-10-11 калибровка и чувствительность
держали собственное правило «флаги у неатрибутированных и городских записей» без понижения смежных полей и
без безусловного regional_bias и на финальном SO₂ оставляли 82 уверенных поля буфера вместо 71 каталога
(docs/v3/catalog_v350/downgrade_seasonal_update_2026-10-11.md).

Правило: regional_bias понижает запись до «probable» всегда, независимо от атрибуции; прочие флаги понижают
запись без объекта (source_type в DOWNGRADE_SOURCE_TYPES; запись без source_type считается неатрибутированной)
или с основанием атрибуции «смежное поле» (attribution_basis в DOWNGRADE_BASES). Флаги у записи с именованным
объектом и другим основанием уверенность не понижают.

Строка `DOWNGRADE_TEXT` собирается из тех же констант и обязана побайтно совпадать со строкой
`confidence_downgrade` в config каталога 3.5.0 (сверяется тестом): она входит в catalog_hash, и её правка без
`patch_catalog_provenance.py --rule-update` остановила бы flag_artefacts на сверке блока.

Модуль не импортирует ee, чтобы правило проверялось офлайн (как series_rules).
"""

from __future__ import annotations

# Понижение по флагам (DNA v3 §3.9): флаги у записи без объекта (тип) или с основанием «смежное поле»
# (решение 2026-10-09: смежность переносит объекты соседа, но не снимает признаков артефакта у самого поля;
# так 2026-10-07 стали уверенными 19 полей с флагами, из них 8 горных у Усть-Каменогорска)
DOWNGRADE_SOURCE_TYPES = ("unattributed", "city")
DOWNGRADE_BASES = ("adjacent_field",)
# Региональное смещение SO₂ (разбор скоплений `docs/v3/catalog_v350/so2_clusters_review.md`, решение архитектора
# 2026-10-08, п. 4): список полей задаётся файлом данных с датой и источником, понижение независимо от атрибуции
REGIONAL_BIAS_FLAG = "regional_bias"
DEFAULT_SOURCE_TYPE = "unattributed"  # запись без source_type считается записью без объекта


def downgrade_text() -> str:
    """Текст правила для config каталога (ключ confidence_downgrade), собранный из констант модуля."""
    return (f"artefact_flags and (source_type in ({', '.join(DOWNGRADE_SOURCE_TYPES)}) or attribution_basis in "
            f"({', '.join(DOWNGRADE_BASES)})) -> probable; {REGIONAL_BIAS_FLAG} -> probable regardless of attribution")


DOWNGRADE_TEXT = downgrade_text()


def downgraded(p: dict) -> bool:
    """Понижают ли флаги записи её уверенность до «probable»: regional_bias всегда; прочие флаги у записи без
    объекта (тип в DOWNGRADE_SOURCE_TYPES) или с основанием атрибуции из DOWNGRADE_BASES.

    p: свойства записи каталога (поле или подъядро) с ключами artefact_flags, source_type, attribution_basis."""
    flags = p.get("artefact_flags") or []
    if REGIONAL_BIAS_FLAG in flags:
        return True
    return bool(flags) and (p.get("source_type", DEFAULT_SOURCE_TYPE) in DOWNGRADE_SOURCE_TYPES
                            or p.get("attribution_basis") in DOWNGRADE_BASES)


def confidence_after_flags(base: str, p: dict) -> str:
    """Уверенность записи после флагов: «probable» при понижении, иначе уровень до флагов base."""
    return "probable" if downgraded(p) else base
