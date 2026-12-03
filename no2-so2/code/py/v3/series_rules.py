"""Правила помесячных рядов источников без Earth Engine (решения архитектора 2026-09-30, п. 5 и 6).

Типы месяца (DNA v3 §2.3): наблюдён; «вне окна освещённости»; «пропуск по обеспеченности».
Месяц поля наблюдён при `covered_share ≥ COVERED_MIN` (правило рядов v3lib). Пропуск считается
«вне окна освещённости» только если за месяц ни в одной ячейке поля не было ни одного годного пролёта
(хотя бы один пролёт доказывает, что освещение было) и даже в лучший день месяца полуденный зенитный
угол Солнца в центре поля не ниже окна газа: SO₂ 60° (рабочие ворота по каждому пролёту), NO₂ 90°
(полярная ночь, ворот у NO₂ нет). Иначе «пропуск по обеспеченности»: мало пролётов, облака и снег,
качество восстановления, необеспеченное кольцо фона, меньше половины поля с z.

Полуденный угол считается алгоритмом SPA (Reda и Andreas, NREL) из pvlib: истинный солнечный полдень
по долготе и дате, геометрический зенит без рефракции; к окну добавляется допуск ILLUM_EPS_DEG.
Прежняя формула Купера давала ошибку склонения до 1,65°, из-за чего 429 месяцев SO₂ около ворот
были помечены неверно (сравнение каталогов 2026-09-30).

Диагностики месяца-пропуска: `n_orbits` = среднее число годных пролётов по ячейкам поля, где они были
(n > 0); `sza_med` = среднее по тем же ячейкам месячных медиан угла; `n_pos_share` = доля ячеек поля
с пролётами. При отсутствии таких ячеек n_orbits = 0, sza_med пусто. Модуль не импортирует ee, чтобы
правила проверялись офлайн.
"""

from __future__ import annotations

import calendar
import functools

import pandas as pd
from pvlib import solarposition

SOLAR_ALGORITHM = "pvlib.solarposition spa_python, geometric zenith, true solar noon by sun_rise_set_transit_spa"
ILLUM_NOON_SZA = {"NO2": 90.0, "SO2": 60.0}  # окно освещённости по газу, градусы зенитного угла
ILLUM_EPS_DEG = 0.01                          # допуск к окну: SPA точнее 0,001°, запас на реализацию
GAP_RULE_VERSION = "gap-spa-2026-10-05"
GAP_OUTSIDE = "outside_illumination"
GAP_COVERAGE = "coverage"


@functools.lru_cache(maxsize=None)
def noon_sza_min(lat: float, lon: float, year: int, month: int) -> float:
    """Наименьший за месяц зенитный угол Солнца в истинный солнечный полдень в точке (lat, lon), градусы.

    Полдень каждого дня месяца берётся из SPA (момент кульминации), угол в этот момент геометрический
    (без рефракции). Долгота нужна только для момента полдня; широта округляется вызывающим кодом.
    """
    days = calendar.monthrange(year, month)[1]
    dates = pd.date_range(f"{year}-{month:02d}-01", periods=days, freq="D", tz="UTC")
    transit = solarposition.sun_rise_set_transit_spa(dates, lat, lon)["transit"]
    pos = solarposition.spa_python(pd.DatetimeIndex(transit), lat, lon)
    return float(pos["zenith"].min())


def gap_reason(gas: str, lat: float | None, lon: float | None, year: int, month: int,
               observed: bool | None, n_positive_cells: int | float | None) -> str | None:
    """Тип месяца-пропуска поля; у наблюдённого месяца None.

    n_positive_cells: число (или доля) ячеек поля с хотя бы одним годным пролётом; None, если диагностика
    недоступна (слои без полос n вне маски): тогда «вне окна» не утверждается, остаётся «обеспеченность».
    """
    if observed:
        return None
    if n_positive_cells is None or n_positive_cells > 0 or lat is None:
        return GAP_COVERAGE
    theta = noon_sza_min(round(float(lat), 2), round(float(lon if lon is not None else 0.0), 1), year, month)
    if theta >= ILLUM_NOON_SZA[gas] + ILLUM_EPS_DEG:
        return GAP_OUTSIDE
    return GAP_COVERAGE


def gap_diagnostics(n_pos_mean: float | None, sza_pos_mean: float | None, n_pos_share: float | None) -> dict:
    """Диагностики месяца по ячейкам с пролётами: (n_orbits, sza_med, n_pos_share).

    n_pos_share = None означает, что диагностика недоступна (старые слои); тогда всё пусто. При доле 0
    n_orbits = 0 и угол пуст; иначе средние по ячейкам с n > 0.
    """
    if n_pos_share is None:
        return {"n_orbits": None, "sza_med": None, "n_pos_share": None}
    if n_pos_share <= 0 or n_pos_mean is None:
        return {"n_orbits": 0.0, "sza_med": None, "n_pos_share": float(n_pos_share)}
    return {"n_orbits": float(n_pos_mean), "sza_med": None if sza_pos_mean is None else float(sza_pos_mean),
            "n_pos_share": float(n_pos_share)}
