"""Положение групп эпизодов NO₂ и SO₂ относительно ветра за 2019-2025 (проверка «с подветренной стороны»).

Вопрос: лежит ли группа пикселей эпизода с подветренной стороны от своего источника. Для
каждой записи каталога эпизодов берётся вектор от пика поля каталога источников (`peak_lon`,
`peak_lat`; у всех полей пик есть) до центроида группы (`group_lon_deg`, `group_lat_deg`) в
локальной азимутальной равновеликой проекции Ламберта с центром в пике (направления из центра
истинные) и угол между ним и направлением «куда дует» `wind_to_deg` (ERA5-Land 10 м на
ближайший к пролёту час в центроиде группы, `episodes_enrich.wind_at`). Направление
сверяется с геодезическим азимутом WGS84 и с вектором в EPSG:6931, приведённым к истинному
северу (север и восток численно, как в `episodes_enrich.ellipse`).

Меры: доля записей с углом меньше 90° (с подветренной стороны) и средняя косинусная
проекция (среднее cos угла, статистика V-теста с заданным направлением). Нулевые модели:
1. равномерное направление смещения: биномиальный тест доли против 0,5 и V-тест среднего cos
   против нуля (распределение при нуле методом Монте-Карло, точное для малых n);
2. перестановка ветров между записями того же газа внутри подмножества (10 000 перестановок):
   сохраняет геометрию смещений и климатологию ветров, рвёт только пару «группа, её ветер».
   Основной тест, объявлен до расчёта: перестановка, среднее cos, все записи яруса источников;
3. окно (конструкция): центроид группы заменяется равномерной точкой окна своего поля
   (полигон + 25 км буфером в EPSG:6931, как `episodes_enrich.source_window`) при фактическом
   ветре записи. Показывает, какую долю и какой cos даёт сама конструкция (положение пика в
   поле, форма поля и окна, климатология ветра) без связи группы с ветром.
Все p односторонние (гипотеза направленная: по ветру). Поправки на множественность нет:
основной тест один на газ, остальное чувствительность и описание.

Подмножества: все, в квоте, вне квоты, ветер ≥ 2 м/с, смещение > 5 км, центроид внутри и вне
полигона поля, по одной записи на группу (записи одного дня с центроидами ближе 25 км, как в
сводке задачи 5.2; представитель с наибольшим числом пикселей группы); ярус приёмки «надёжные» и «кандидаты» без
надёжных (поле `acceptance_tier`, правило сборки tiers-2026-10-11; только если в каталоге есть оба). У SO₂ отдельно Норильск
(ярус `external_reference`). Чувствительность: смещение от центра поля (`lon`, `lat`
каталога) вместо пика; перестановка внутри поля (только поля с двумя и более записями).
Мощность: биномиальный тест и V-тест при α = 0,05 (минимально обнаружимые доля и средний cos
при мощности 0,8; фон Мизес вокруг направления ветра) и бутстреп перестановочного теста на
парах «смещение, ветер» NO₂ при объёмах SO₂.

Пишет только отчёт `docs/v3/episodes/episodes_downwind_2019-2025.md`; GEE не нужен; зёрна
постоянные, повтор на тех же файлах в тот же день даёт тот же отчёт побитно. Числа не эмиссия
(CLAUDE.md §3.1): `d_sum_mol` здесь не используется.

Использование:
    python src/py/v3/episodes_downwind.py [--n-perm 10000] [--out путь]
"""

from __future__ import annotations

import argparse
import hashlib
import math
import sys
import zlib
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from pyproj import Geod, Transformer
from scipy import special, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from episodes_map import (CAT, DASHES, EP, PERIOD, clean, fint, load_episodes,  # noqa: E402
                          load_fields, md_table, same_day_groups)
from episodes_map import fnum as _fnum  # noqa: E402

GASES = ("NO2", "SO2")
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
CRS_WIN = "EPSG:6931"         # проекция окна (v3lib.CRS); буфер окна строится в ней
WINDOW_KM = 25.0              # буфер поля, как episodes_enrich.WINDOW_KM
N_PERM = 10_000               # перестановок ветров
N_WIN = 10_000                # повторов нуля «окно»
N_UNIF = 200_000              # повторов нуля «равномерное направление» для V-теста
N_POWER_MC = 20_000           # повторов на точку поиска мощности V-теста
N_BOOT, N_BOOT_PERM = 2000, 999   # бутстреп мощности перестановочного теста
N_BOOT_CI = 10_000            # бутстреп доверительного интервала среднего cos
# типы полей каталога источников, считающиеся промышленными атрибутированными (разбивка после просмотра)
INDUSTRIAL = ("energy", "flare", "metallurgy", "mixed", "gas_field", "coal")
POST_HOC = "*"                # метка подмножеств, выбранных после просмотра данных
MIN_N_TEST = 3                # подмножества меньше этого не тестируются (перестановка вырождена)
SEED = 20260926
ALPHA, POWER = 0.05, 0.8
MIN_WIND_MS = 2.0
MIN_DISP_KM = 5.0
DIST_BINS_KM = (0.0, 5.0, 10.0, 15.0, 20.0, 60.0)
GEOD = Geod(ellps="WGS84")
GAS_CODE = {"NO2": 2, "SO2": 3}
OUT_DEFAULT = EP / f"episodes_downwind_{PERIOD}.md"
SCRIPT_REL = "src/py/v3/episodes_downwind.py"


# ---------------------------------------------------------------- помощники

def fnum(v: float, nd: int = 1) -> str:
    """Число с запятой, как в сводке 5.2, без «-0,00» у округлённого нуля."""
    x = round(float(v), nd)
    return _fnum(0.0 if x == 0 else x, nd)


def laea_at(lon: float, lat: float) -> str:
    """Азимутальная равновеликая Ламберта с центром в точке: азимуты из центра истинные."""
    return f"+proj=laea +lat_0={lat:.6f} +lon_0={lon:.6f} +datum=WGS84 +units=m +no_defs"


def wrap180(a: np.ndarray | float) -> np.ndarray:
    return (np.asarray(a, dtype=float) + 180.0) % 360.0 - 180.0


def cosd(a: np.ndarray | float) -> np.ndarray:
    return np.cos(np.radians(np.asarray(a, dtype=float)))


def seed_of(*parts: object) -> np.random.Generator:
    """Отдельный генератор на задачу: смена одного подмножества не сдвигает остальные."""
    key = "|".join(str(p) for p in parts)
    return np.random.default_rng([SEED, zlib.crc32(key.encode("utf-8"))])


def fp(p: float | None) -> str:
    """p-значение: две значащие цифры, запятая."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "нет"
    if p < 1e-4:
        return "< 0,0001"
    if p < 0.001:
        return fnum(p, 4)
    if p < 0.1:
        return fnum(p, 3)
    return fnum(p, 2)


def fsh(k: int, n: int) -> str:
    return "нет" if n == 0 else f"{k}/{n} ({fnum(100 * k / n, 0)} %)"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------- геометрия записей

def peak_offset(plon: float, plat: float, lon: float, lat: float) -> tuple[float, float]:
    """Смещение от пика поля до точки: (расстояние, км; истинный азимут, ° от севера, 0-360).

    Проекция азимутальная равновеликая Ламберта с центром в пике: азимут из центра истинный.
    Одна функция для этого отчёта и для полей записи каталога (`episodes_build`).
    """
    loc = Transformer.from_crs("EPSG:4326", laea_at(plon, plat), always_xy=True)
    x, y = loc.transform(lon, lat)
    return math.hypot(x, y) / 1000.0, math.degrees(math.atan2(x, y)) % 360.0


def downwind_position(plon: float, plat: float, lon: float, lat: float,
                      wind_to_deg: float | None) -> dict[str, float | None]:
    """Положение центроида группы относительно ветра, как в этом отчёте.

    `downwind_offset_km`: смещение от пика поля до центроида; `downwind_angle_deg`: азимут
    смещения минус направление «куда дует», приведённый к -180..180° (по часовой от ветра);
    `downwind_cos`: его косинус, больше нуля у группы с подветренной стороны. Без ветра угол и
    косинус пусты, смещение есть.
    """
    disp, az = peak_offset(plon, plat, lon, lat)
    if wind_to_deg is None or math.isnan(float(wind_to_deg)):
        return {"downwind_offset_km": disp, "downwind_angle_deg": None, "downwind_cos": None}
    theta = float(wrap180(az - float(wind_to_deg)))
    return {"downwind_offset_km": disp, "downwind_angle_deg": theta,
            "downwind_cos": float(cosd(theta))}


def record_geometry(df: pd.DataFrame, fields) -> pd.DataFrame:
    """Смещение пик -> центроид группы тремя способами, расстояние до полигона, центр поля."""
    fm = fields.to_crs(CRS_WIN)
    to_win = Transformer.from_crs("EPSG:4326", CRS_WIN, always_xy=True)
    out = []
    for r in df.itertuples():
        f = fields.loc[r.source_id]
        plon, plat = float(f["peak_lon"]), float(f["peak_lat"])
        clon, clat = float(r.group_lon_deg), float(r.group_lat_deg)
        disp_km, az_deg = peak_offset(plon, plat, clon, clat)
        az_geo, _, d_geo = GEOD.inv(plon, plat, clon, clat)
        # EPSG:6931: сетка повёрнута к меридиану на долготу; север и восток численно в пике
        x0, y0 = to_win.transform(plon, plat)
        x1, y1 = to_win.transform(clon, clat)
        xn, yn = to_win.transform(plon, plat + 0.01)
        xe, ye = to_win.transform(plon + 0.01 / math.cos(math.radians(plat)), plat)
        north = np.array([xn - x0, yn - y0]) / math.hypot(xn - x0, yn - y0)
        east = np.array([xe - x0, ye - y0]) / math.hypot(xe - x0, ye - y0)
        v = np.array([x1 - x0, y1 - y0])
        poly = fm.loc[r.source_id].geometry
        # центр поля каталога (lon, lat) для чувствительности
        flon, flat = float(f["lon"]), float(f["lat"])
        locf = Transformer.from_crs("EPSG:4326", laea_at(flon, flat), always_xy=True)
        xf, yf = locf.transform(clon, clat)
        out.append({
            "peak_lon": plon, "peak_lat": plat,
            "disp_km": disp_km,
            "az_deg": az_deg,
            "az_geod_deg": az_geo % 360.0, "disp_geod_km": d_geo / 1000.0,
            "az_6931_deg": math.degrees(math.atan2(float(v @ east), float(v @ north))) % 360.0,
            "az_6931_grid_deg": math.degrees(math.atan2(v[0], v[1])) % 360.0,
            "dist_poly_km": poly.distance(shapely.points(x1, y1)) / 1000.0,
            "peak_in_poly": bool(poly.distance(shapely.points(x0, y0)) == 0.0),
            "az_center_deg": math.degrees(math.atan2(xf, yf)) % 360.0,
            "stype": str(f["source_type"]), "stype_ru": str(f["source_type_ru"]),
            "field_area_km2": float(f["area_km2"]), "object_name": clean(f["object_name"]),
            "disp_center_km": math.hypot(xf, yf) / 1000.0,
        })
    g = pd.DataFrame(out, index=df.index)
    res = df.join(g)
    res["theta_deg"] = wrap180(res.az_deg - res.wind_to_deg)
    res["cos"] = cosd(res.theta_deg)
    res["along_km"] = res.disp_km * res["cos"]
    res["cross_km"] = res.disp_km * np.abs(np.sin(np.radians(res.theta_deg)))
    res["inside_poly"] = res.dist_poly_km == 0.0
    return res


# ---------------------------------------------------------------- нуль «окно»

def _draw(region, n: int, rng: np.random.Generator, tr: Transformer, poly=None,
          cond: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """n равномерных точек области (EPSG:6931) с условием; возвращает азимут и смещение от пика."""
    x0, y0, x1, y1 = region.bounds
    az_all, d_all, x_all, y_all = [], [], [], []
    got = 0
    while got < n:
        m = max(4 * (n - got), 2000)
        xs, ys = rng.uniform(x0, x1, m), rng.uniform(y0, y1, m)
        ok = shapely.contains_xy(region, xs, ys)
        xs, ys = xs[ok], ys[ok]
        if cond == "out":
            keep = ~shapely.contains_xy(poly, xs, ys)
            xs, ys = xs[keep], ys[keep]
        lx, ly = tr.transform(xs, ys)
        lx, ly = np.asarray(lx), np.asarray(ly)
        d = np.hypot(lx, ly) / 1000.0
        az = np.degrees(np.arctan2(lx, ly)) % 360.0
        if cond == "d5":
            keep = d > MIN_DISP_KM
            az, d, xs, ys = az[keep], d[keep], xs[keep], ys[keep]
        take = min(len(az), n - got)
        az_all.append(az[:take])
        d_all.append(d[:take])
        x_all.append(xs[:take])
        y_all.append(ys[:take])
        got += take
    return np.concatenate(az_all), np.concatenate(d_all), np.concatenate(x_all), np.concatenate(y_all)


def window_pools(gas: str, df: pd.DataFrame, fields) -> dict[str, np.ndarray]:
    """Для каждой записи N_WIN равномерных точек окна: cos к фактическому ветру при условиях.

    any: вся площадь окна; d5: смещение от пика > 5 км; in: внутри полигона поля;
    out: окно вне полигона. Для any хранится и смещение (разбивка по расстоянию).
    """
    fm = fields.to_crs(CRS_WIN)
    n = len(df)
    pools = {k: np.empty((n, N_WIN)) for k in ("any", "d5", "in", "out")}
    pools["any_disp"] = np.empty((n, N_WIN))
    pools["any_dpoly"] = np.empty((n, N_WIN))   # до полигона, км: сверка с равномерной точкой сводки 5.2
    for i, r in enumerate(df.itertuples()):
        poly = fm.loc[r.source_id].geometry
        win = poly.buffer(WINDOW_KM * 1000.0)
        shapely.prepare(poly)
        shapely.prepare(win)
        tr = Transformer.from_crs(CRS_WIN, laea_at(r.peak_lon, r.peak_lat), always_xy=True)
        rng = seed_of("window", gas, r.episode_id)
        w = float(r.wind_to_deg)
        az, d, xs, ys = _draw(win, N_WIN, rng, tr)
        pools["any"][i], pools["any_disp"][i] = cosd(az - w), d
        pools["any_dpoly"][i] = shapely.distance(poly, shapely.points(xs, ys)) / 1000.0
        az = _draw(win, N_WIN, rng, tr, cond="d5")[0]
        pools["d5"][i] = cosd(az - w)
        az = _draw(poly, N_WIN, rng, tr)[0]
        pools["in"][i] = cosd(az - w)
        az = _draw(win, N_WIN, rng, tr, poly=poly, cond="out")[0]
        pools["out"][i] = cosd(az - w)
    return pools


# ---------------------------------------------------------------- тесты

_UNIF_CACHE: dict[int, np.ndarray] = {}


def uniform_null(n: int) -> np.ndarray:
    """Распределение среднего cos при равномерном угле, N_UNIF повторов (отсортировано)."""
    if n not in _UNIF_CACHE:
        rng = seed_of("uniform", n)
        parts = []
        left = N_UNIF
        while left > 0:
            m = min(left, 20_000)
            parts.append(np.cos(rng.uniform(0.0, 2 * math.pi, (m, n))).mean(axis=1))
            left -= m
        _UNIF_CACHE[n] = np.sort(np.concatenate(parts))
    return _UNIF_CACHE[n]


def p_upper(null: np.ndarray, obs: float) -> float:
    """Односторонний p: доля нуля не меньше наблюдённого, с поправкой +1."""
    k = int((null >= obs - 1e-12).sum())
    return (k + 1) / (len(null) + 1)


def evaluate(key: str, az: np.ndarray, w: np.ndarray, disp: np.ndarray,
             pool: np.ndarray | None) -> dict:
    """Доля с подветренной стороны и средний cos против трёх нулей."""
    n = len(az)
    out: dict = {"key": key, "n": n}
    if n == 0:
        return out
    c = cosd(az - w)
    k = int((c > 0).sum())
    mc = float(c.mean())
    bt = stats.binomtest(k, n, 0.5, alternative="greater")
    ci = stats.binomtest(k, n, 0.5).proportion_ci(confidence_level=0.95, method="exact")
    rb = seed_of("bootci", key)
    bm = c[rb.integers(0, n, (N_BOOT_CI, n))].mean(axis=1)
    out.update({"k": k, "share": k / n, "mean_cos": mc, "p_binom": bt.pvalue,
                "share_lo": float(ci.low), "share_hi": float(ci.high),
                "mc_lo": float(np.quantile(bm, 0.025)), "mc_hi": float(np.quantile(bm, 0.975)),
                "p_vtest": p_upper(uniform_null(n), mc),
                "disp_med": float(np.median(disp)),
                "along_med": float(np.median(disp * c))})
    rng = seed_of("perm", key)
    wp = rng.permuted(np.broadcast_to(w, (N_PERM, n)).copy(), axis=1)
    cp = cosd(az[None, :] - wp)
    t_mc, t_sh = cp.mean(axis=1), (cp > 0).mean(axis=1)
    out.update({"perm_mc0": float(t_mc.mean()), "perm_sh0": float(t_sh.mean()),
                "p_perm_mc": p_upper(t_mc, mc), "p_perm_sh": p_upper(t_sh, k / n)})
    if pool is not None:
        t_mc, t_sh = pool.mean(axis=0), (pool > 0).mean(axis=0)
        out.update({"win_mc0": float(t_mc.mean()), "win_sh0": float(t_sh.mean()),
                    "p_win_mc": p_upper(t_mc, mc), "p_win_sh": p_upper(t_sh, k / n)})
    return out


def perm_within(key: str, az: np.ndarray, w: np.ndarray, blocks: list[np.ndarray]) -> dict:
    """Перестановка ветров внутри блоков (поле); берутся только блоки из двух и более записей."""
    blocks = [b for b in blocks if len(b) >= 2]
    if not blocks:
        return {"key": key, "n": 0, "blocks": 0}
    idx = np.concatenate(blocks)
    n = len(idx)
    mc = float(cosd(az[idx] - w[idx]).mean())
    rng = seed_of("within", key)
    t = np.zeros(N_PERM)
    for b in blocks:
        wp = rng.permuted(np.broadcast_to(w[b], (N_PERM, len(b))).copy(), axis=1)
        t += cosd(az[b][None, :] - wp).sum(axis=1)
    t /= n
    return {"key": key, "n": n, "blocks": len(blocks), "mean_cos": mc,
            "perm_mc0": float(t.mean()), "p_perm_mc": p_upper(t, mc)}


# ---------------------------------------------------------------- мощность

def a1(kappa: float) -> float:
    """Средний cos фон Мизеса: I1(κ)/I0(κ)."""
    return float(special.i1e(kappa) / special.i0e(kappa)) if kappa > 0 else 0.0


def binom_power(n: int, p: float) -> float:
    kc = int(stats.binom.isf(ALPHA, n, 0.5)) + 1   # наименьшее k с P(X ≥ k | 0,5) ≤ α
    return float(stats.binom.sf(kc - 1, n, p)) if kc <= n else 0.0


def binom_min_share(n: int) -> float | None:
    if binom_power(n, 1.0) < POWER:
        return None
    lo, hi = 0.5, 1.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if binom_power(n, mid) < POWER else (lo, mid)
    return hi


def vtest_power(n: int, kappa: float) -> float:
    crit = float(np.quantile(uniform_null(n), 1 - ALPHA))
    rng = seed_of("vm", n, round(kappa, 6))
    th = rng.vonmises(0.0, kappa, (N_POWER_MC, n)) if kappa > 0 else rng.uniform(-math.pi, math.pi, (N_POWER_MC, n))
    return float((np.cos(th).mean(axis=1) > crit).mean())


def vtest_min_rho(n: int) -> float:
    lo, hi = 0.0, 50.0
    for _ in range(20):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if vtest_power(n, mid) < POWER else (lo, mid)
    return a1(hi)


def kappa_of_rho(rho: float) -> float:
    """Обратная к a1 бисекцией (ρ в [0, 1))."""
    if rho <= 0:
        return 0.0
    lo, hi = 0.0, 500.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if a1(mid) < rho else (lo, mid)
    return hi


def boot_perm_power(az: np.ndarray, w: np.ndarray, n: int, key: str) -> float:
    """Мощность перестановочного теста (среднее cos) на n парах, взятых с возвращением из (az, w)."""
    rng = seed_of("boot", key, n)
    hits = 0
    for _ in range(N_BOOT):
        j = rng.integers(0, len(az), n)
        a, ww = az[j], w[j]
        mc = cosd(a - ww).mean()
        wp = rng.permuted(np.broadcast_to(ww, (N_BOOT_PERM, n)).copy(), axis=1)
        t = cosd(a[None, :] - wp).mean(axis=1)
        hits += p_upper(t, mc) <= ALPHA
    return hits / N_BOOT


# ---------------------------------------------------------------- расчёт по газу

def representatives(sub: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """По одной записи на группу одного дня (одиночная связь 25 км, как в сводке 5.2)."""
    clusters, _, _ = same_day_groups(sub)
    reps = []
    for c in clusters:
        part = sub.loc[c].sort_values(["n_px", "source_id"], ascending=[False, True])
        reps.append(part.index[0])
    return sub.loc[sorted(reps)], len(clusters)


def analyse(gas: str) -> dict:
    df, gj = load_episodes(gas)
    cfg = gj["config"]
    if float(cfg["window_km"]) != WINDOW_KM or cfg["crs_metric"] != CRS_WIN:
        raise RuntimeError(f"{gas}: окно в config ({cfg['window_km']} км, {cfg['crs_metric']}) не совпадает со сценарием")
    fields = load_fields(gas)
    missing = set(df.source_id) - set(fields.index)
    if missing:
        raise RuntimeError(f"{gas}: полей записей нет в каталоге источников: {sorted(missing)}")
    geo = record_geometry(df, fields)

    # швы: три способа направления, ветер «куда» = «откуда» + 180, центроид в окне
    seam = {
        "az_geod_max": float(np.abs(wrap180(geo.az_deg - geo.az_geod_deg)).max()),
        "az_6931_max": float(np.abs(wrap180(geo.az_deg - geo.az_6931_deg)).max()),
        "az_grid_max": float(np.abs(wrap180(geo.az_deg - geo.az_6931_grid_deg)).max()),
        "az_grid_min": float(np.abs(wrap180(geo.az_deg - geo.az_6931_grid_deg)).min()),
        "disp_geod_max": float(np.abs(geo.disp_km - geo.disp_geod_km).max()),
        "disp_geod_rel": float((np.abs(geo.disp_km - geo.disp_geod_km) / geo.disp_geod_km).max()),
        "wind_from_to_max": float(np.nanmax(np.abs(wrap180(geo.wind_to_deg - geo.wind_from_deg - 180.0)))),
        "dist_poly_max": float(geo.dist_poly_km.max()),
        "peak_in_poly": int(geo.peak_in_poly.sum()),
        "n_rec": len(geo),
    }
    if seam["az_geod_max"] > 0.5 or seam["dist_poly_max"] > WINDOW_KM + 1e-6 or seam["wind_from_to_max"] > 0.2:
        raise RuntimeError(f"{gas}: шов не сходится: {seam}")
    ax = geo.dropna(subset=["axis_deg", "wind_to_deg", "angle_axis_wind_deg"])
    d_ax = np.abs(ax.axis_deg - ax.wind_to_deg) % 180.0
    seam["axis_wind_max"] = float(np.abs(np.minimum(d_ax, 180.0 - d_ax) - ax.angle_axis_wind_deg).max())

    conv = np.abs(geo.group_lon_deg - geo.peak_lon) * np.sin(np.radians((geo.group_lat_deg + geo.peak_lat) / 2))
    seam["conv_max"] = float(conv.max())
    nowind = geo[geo.wind_to_deg.isna()]
    g = geo[geo.wind_to_deg.notna()].copy()
    pools = window_pools(gas, g, fields)
    dp = pools["any_dpoly"]
    seam["win_dpoly_med"] = float(np.median(dp))
    seam["win_inside"] = float((dp == 0).mean())
    s_src = g[g.tier == "source"]
    alt = stats.permutation_test((s_src.az_deg.to_numpy(), s_src.wind_to_deg.to_numpy()),
                                 lambda a_, b_: np.cos(np.radians(a_ - b_)).mean(), permutation_type="pairings",
                                 n_resamples=N_PERM, alternative="greater", random_state=seed_of("scipy", gas))
    seam["p_scipy"] = float(alt.pvalue)
    pos = {eid: i for i, eid in enumerate(g.episode_id)}

    def run(key: str, sub: pd.DataFrame, pool_key: str | None = "any") -> dict:
        rows = [pos[e] for e in sub.episode_id]
        pool = None if pool_key is None else pools[pool_key][rows]
        return evaluate(f"{gas}:{key}", sub.az_deg.to_numpy(), sub.wind_to_deg.to_numpy(),
                        sub.disp_km.to_numpy(), pool)

    src = g[g.tier == "source"]
    src_all = geo[geo.tier == "source"]
    reps_all, n_cl_all = representatives(src_all)
    reps_q, n_cl_q = representatives(src_all[src_all.in_quota == True])  # noqa: E712 (тройная логика)
    reps_all = reps_all[reps_all.wind_to_deg.notna()]
    reps_q = reps_q[reps_q.wind_to_deg.notna()]
    subsets = [
        ("все", "all", src, "any"),
        ("в квоте", "quota", src[src.in_quota == True], "any"),  # noqa: E712
        ("вне квоты", "not_quota", src[src.in_quota == False], "any"),  # noqa: E712
        ("квота не определена", "undet", src[src.in_quota.isna()], "any"),
        (f"ветер ≥ {fnum(MIN_WIND_MS, 0)} м/с", "wind2", src[src.wind_speed_ms >= MIN_WIND_MS], "any"),
        (f"смещение > {fnum(MIN_DISP_KM, 0)} км", "disp5", src[src.disp_km > MIN_DISP_KM], "d5"),
        (f"в квоте, ветер ≥ {fnum(MIN_WIND_MS, 0)} м/с, смещение > {fnum(MIN_DISP_KM, 0)} км", "quota_w2_d5",
         src[(src.in_quota == True) & (src.wind_speed_ms >= MIN_WIND_MS) & (src.disp_km > MIN_DISP_KM)], "d5"),  # noqa: E712
        ("центроид внутри полигона поля", "inside", src[src.inside_poly], "in"),
        ("центроид вне полигона поля", "outside", src[~src.inside_poly], "out"),
        ("по одной записи на группу", "groups", reps_all, "any"),
        ("по одной записи на группу, в квоте", "groups_quota", reps_q, "any"),
    ]
    # ярусы приёмки (правило сборки tiers-2026-10-11, поле acceptance_tier): подмножества задаёт сборка до разбора
    # ветра; строки только если в каталоге есть и надёжные, и только кандидаты (иначе подмножество равно «все»)
    if "acceptance_tier" in src.columns:
        rel = src[src.acceptance_tier == "reliable"]
        if 0 < len(rel) < len(src):
            subsets += [("ярус приёмки «надёжные»", "tier_reliable", rel, "any"),
                        ("ярус приёмки «кандидаты», без надёжных", "tier_candidate",
                         src[src.acceptance_tier == "candidate"], "any")]
    ind = src.stype.isin(INDUSTRIAL)
    q = src.in_quota == True  # noqa: E712
    subsets += [
        (f"поле промышленное атрибутированное{POST_HOC}", "ind", src[ind], "any"),
        (f"поле «город»{POST_HOC}", "city", src[src.stype == "city"], "any"),
        (f"поле неатрибутированное{POST_HOC}", "unattr", src[src.stype == "unattributed"], "any"),
        (f"в квоте, поле промышленное атрибутированное{POST_HOC}", "quota_ind", src[q & ind], "any"),
        (f"в квоте, поле неатрибутированное{POST_HOC}", "quota_unattr", src[q & (src.stype == "unattributed")], "any"),
    ]
    if (g.tier == "external_reference").any():
        subsets += [("Норильск (эталон вне квоты)", "norilsk", g[g.tier == "external_reference"], "any"),
                    ("все и Норильск", "all_norilsk", g, "any")]
    res = []
    for label, key, sub, pk in subsets:
        if len(sub) < MIN_N_TEST:
            continue
        r = run(key, sub, pk)
        r["label"] = label
        res.append(r)

    # чувствительность: от центра поля вместо пика
    c = src.copy()
    c["az_deg"], c["disp_km"] = c.az_center_deg, c.disp_center_km
    center = run("center_all", c, None)
    center["label"] = "все, смещение от центра поля"

    # перестановка внутри поля
    az, w = src.az_deg.to_numpy(), src.wind_to_deg.to_numpy()
    blocks = [np.flatnonzero(src.source_id.to_numpy() == s) for s in sorted(src.source_id.unique())]
    within = perm_within(f"{gas}:within_all", az, w, blocks)
    within["blocks_unattr"] = sum(1 for b in blocks if len(b) >= 2 and src.stype.iloc[b[0]] == "unattributed")

    # разбивка по смещению от пика: наблюдённое и нуль «окно» при том же смещении
    bins = []
    rows_src = [pos[e] for e in src.episode_id]
    cos_pool, disp_pool = pools["any"][rows_src], pools["any_disp"][rows_src]
    for lo, hi in zip(DIST_BINS_KM[:-1], DIST_BINS_KM[1:]):
        m = (src.disp_km > lo) & (src.disp_km <= hi) if lo > 0 else (src.disp_km <= hi)
        sub = src[m.to_numpy()]
        if len(sub) == 0:
            bins.append({"lo": lo, "hi": hi, "n": 0})
            continue
        cc = cosd(sub.az_deg - sub.wind_to_deg)
        # фон: для записей корзины средний cos равномерных точек окна с тем же смещением
        base = []
        for i in np.flatnonzero(m.to_numpy()):
            sel = (disp_pool[i] > lo) & (disp_pool[i] <= hi) if lo > 0 else (disp_pool[i] <= hi)
            if sel.sum() >= 50:
                base.append(cos_pool[i][sel].mean())
        bins.append({"lo": lo, "hi": hi, "n": len(sub), "k": int((cc > 0).sum()),
                     "mean_cos": float(cc.mean()), "base": float(np.mean(base)) if base else float("nan"),
                     "n_base": len(base)})

    # пожарный флаг против подветренного положения (флаг использует сектор наветренной стороны)
    fire = []
    for col, lab in (("fire_upwind_n25", "наветренный очаг FIRMS в 25 км от группы"),
                     ("fire_near", "fire_near (исключает из квоты)"),
                     ("fire_near_field", "fire_near_field (в центроиде поля)")):
        v = src[col]
        flag = (v > 0) if col == "fire_upwind_n25" else (v == True)  # noqa: E712
        ok = v.notna()
        down = src["cos"] > 0
        t = [[int((flag & down & ok).sum()), int((flag & ~down & ok).sum())],
             [int((~flag & down & ok).sum()), int((~flag & ~down & ok).sum())]]
        p = stats.fisher_exact(t).pvalue if min(sum(t[0]), sum(t[1])) > 0 else float("nan")
        fire.append({"label": lab, "t": t, "p": p})

    # ось группы и ветер (дополнительно): доля острого угла < 45° у вытянутых групп
    axis = []
    for label, key, sub in (("все", "all", src), (f"поле промышленное атрибутированное{POST_HOC}", "ind", src[ind]),
                            (f"поле неатрибутированное{POST_HOC}", "unattr", src[src.stype == "unattributed"]),
                            ("в квоте", "quota", src[q])):
        el = sub.dropna(subset=["axis_deg", "elong_ratio"])
        el = el[el.elong_ratio >= 1.5]
        if len(el) < MIN_N_TEST:
            continue
        d = np.abs(el.axis_deg.to_numpy() - el.wind_to_deg.to_numpy()) % 180.0
        ang = np.minimum(d, 180.0 - d)
        k = int((ang < 45).sum())
        m2 = float(cosd(2 * ang).mean())
        rng = seed_of("axis", gas, key)
        wp = rng.permuted(np.broadcast_to(el.wind_to_deg.to_numpy(), (N_PERM, len(el))).copy(), axis=1)
        dp = np.abs(el.axis_deg.to_numpy()[None, :] - wp) % 180.0
        t = cosd(2 * np.minimum(dp, 180.0 - dp)).mean(axis=1)
        axis.append({"label": label, "key": key, "n": len(el), "k": k,
                     "p_binom": stats.binomtest(k, len(el), 0.5, alternative="greater").pvalue,
                     "mean_cos2": m2, "perm0": float(t.mean()), "p_perm": p_upper(t, m2),
                     "ang_med": float(np.median(ang))})

    return {"gas": gas, "cfg": cfg, "geo": geo, "g": g, "src": src, "nowind": nowind, "seam": seam,
            "res": res, "center": center, "within": within, "bins": bins, "fire": fire, "axis": axis,
            "n_clusters": {"all": n_cl_all, "quota": n_cl_q}}


def power_block(data: dict) -> tuple[list[dict], float, float]:
    """Мощность: минимально обнаружимые доля и cos; мощность при эффекте NO₂."""
    no2 = data["NO2"]
    r_no2 = {r["key"].split(":")[1]: r for r in no2["res"]}
    src = no2["src"]
    az, w = src.az_deg.to_numpy(), src.wind_to_deg.to_numpy()
    sh_ref, mc_ref = r_no2["all"]["share"], r_no2["all"]["mean_cos"]
    kap = kappa_of_rho(mc_ref)
    rows = []
    for gas in GASES:
        for r in data[gas]["res"]:
            key = r["key"].split(":")[1]
            if key not in ("all", "quota", "groups", "groups_quota", "all_norilsk", "disp5"):
                continue
            n = r["n"]
            ms = binom_min_share(n)
            rows.append({"gas": gas, "key": key, "label": r["label"], "n": n, "min_share": ms,
                         "min_rho": vtest_min_rho(n),
                         "pw_binom_no2": binom_power(n, sh_ref),
                         "pw_vtest_no2": vtest_power(n, kap),
                         "pw_boot_no2": boot_perm_power(az, w, n, f"{gas}:{key}") if gas == "SO2" else None})
    return rows, sh_ref, mc_ref


# ---------------------------------------------------------------- отчёт

def res_tables(d: dict) -> list[str]:
    gas = d["gas"]
    rows_u, rows_p = [], []
    for r in d["res"]:
        rows_u.append([r["label"], r["n"], fsh(r["k"], r["n"]),
                       f"{fnum(100 * r['share_lo'], 0)}-{fnum(100 * r['share_hi'], 0)} %",
                       fnum(r["mean_cos"], 2), f"{fnum(r['mc_lo'], 2)}..{fnum(r['mc_hi'], 2)}", fp(r["p_binom"]),
                       fp(r["p_vtest"]), fnum(r["disp_med"]), fnum(r["along_med"])])
        rows_p.append([r["label"], r["n"], fnum(100 * r["share"], 0) + " %", fnum(r["mean_cos"], 2),
                       fnum(100 * r["perm_sh0"], 0) + " %", fnum(r["perm_mc0"], 2), fp(r["p_perm_sh"]),
                       fp(r["p_perm_mc"]),
                       fnum(100 * r["win_sh0"], 0) + " %" if "win_sh0" in r else "нет",
                       fnum(r["win_mc0"], 2) if "win_mc0" in r else "нет",
                       fp(r.get("p_win_mc"))])
    out = [f"Против равномерного направления смещения ({GAS_RU[gas]}):", ""]
    out += md_table(["подмножество", "n", "с подветренной стороны (угол < 90°)", "95 % ДИ доли (точный)",
                     "ср. cos", "95 % ДИ ср. cos (бутстреп)", "p бином.", "p V-тест", "медиана смещения, км",
                     "медиана проекции на ветер, км"], rows_u)
    out += ["", f"Против перестановки ветров и против окна ({GAS_RU[gas]}; «фон» это среднее по нулю):", ""]
    out += md_table(["подмножество", "n", "доля", "ср. cos", "фон перест., доля", "фон перест., cos",
                     "p перест., доля", "p перест., cos", "фон окна, доля", "фон окна, cos", "p окна, cos"], rows_p)
    out += ["", f"{POST_HOC} Разбивка по типу поля (`source_type` каталога источников; промышленные "
            f"атрибутированные: {', '.join(INDUSTRIAL)}) выбрана после просмотра данных, её p описательные."]
    return out


def gas_section(num: int, d: dict) -> list[str]:
    gas, cfg, s = d["gas"], d["cfg"], d["seam"]
    src = d["src"]
    out = [f"## {num}. {GAS_RU[gas]}", ""]
    acc = cfg.get("acceptance") or {}
    tier_txt = ""
    if acc and acc.get("z_reliable") is not None and "acceptance_tier" in d["geo"].columns:
        s_src = d["geo"][d["geo"].tier == "source"]
        tier_txt = (f"; по ярусу приёмки (Z каталога {fnum(cfg['z'], 0)}): надёжные (Z {fnum(acc.get('z_reliable'), 0)}) "
                    f"{int((s_src.acceptance_tier == 'reliable').sum())}, только кандидаты "
                    f"{int((s_src.acceptance_tier == 'candidate').sum())}")
    out += [f"Записей: {s['n_rec']} (ярус источников {int((d['geo'].tier == 'source').sum())}"
            + (f", Норильск {int((d['geo'].tier == 'external_reference').sum())}" if (d['geo'].tier == 'external_reference').any() else "")
            + tier_txt
            + f"); без ветра {len(d['nowind'])}"
            + (f" ({', '.join(d['nowind'].episode_id)}: ERA5-Land пуст над водой)" if len(d["nowind"]) else "")
            + f". Групп одного дня у яруса источников {d['n_clusters']['all']}, в квоте {d['n_clusters']['quota']}"
            " (как в сводке 5.2; представитель группы: наибольшее число пикселей).", ""]
    out += res_tables(d)
    c, wth = d["center"], d["within"]
    out += ["", "Чувствительность:", ""]
    out.append(f"- смещение от центра поля (`lon`, `lat` каталога) вместо пика, все: n = {c['n']}, "
               f"с подветренной стороны {fsh(c['k'], c['n'])}, ср. cos {fnum(c['mean_cos'], 2)}, "
               f"p перестановки (cos) {fp(c['p_perm_mc'])}, фон перестановки {fnum(c['perm_mc0'], 2)}")
    if wth["n"]:
        out.append(f"- перестановка ветров внутри поля (поля с двумя и более записями: {wth['blocks']}, "
                   f"записей {wth['n']}): ср. cos {fnum(wth['mean_cos'], 2)}, фон {fnum(wth['perm_mc0'], 2)}, "
                   f"p {fp(wth['p_perm_mc'])}")
    else:
        out.append("- перестановка внутри поля: полей с двумя и более записями у яруса источников нет")
    out += ["", f"По смещению центроида от пика ({GAS_RU[gas]}, ярус источников; «фон окна» это средний cos "
            "равномерных точек окна тех же записей в том же кольце смещения при фактическом ветре):", ""]
    rows = []
    for b in d["bins"]:
        lab = f"{fnum(b['lo'], 0)}-{fnum(b['hi'], 0)} км" if b["hi"] < 60 else f"> {fnum(b['lo'], 0)} км"
        if b["n"] == 0:
            rows.append([lab, 0, "нет", "нет", "нет"])
        else:
            rows.append([lab, b["n"], fsh(b["k"], b["n"]), fnum(b["mean_cos"], 2),
                         "нет" if math.isnan(b["base"]) else fnum(b["base"], 2)])
    out += md_table(["смещение от пика", "n", "с подветренной стороны", "ср. cos", "фон окна, cos"], rows)
    ins = src[src.inside_poly]
    out += ["", f"Записи с центроидом внутри полигона поля ({len(ins)}):", ""]
    rows = [[r.date, r.source_id, r.object_name, r.stype_ru, fint(r.field_area_km2),
             "да" if r.in_quota is True else ("нет" if r.in_quota is False else "не опр."),
             fnum(r.disp_km), fnum(r.az_deg, 0), fnum(r.wind_to_deg, 0), fnum(r.wind_speed_ms),
             fnum(abs(r.theta_deg), 0), fnum(r.cos, 2)] for r in ins.sort_values("date").itertuples()]
    out += md_table(["дата", "поле", "объект", "тип", "площадь поля, км²", "в квоте", "смещение от пика, км",
                     "азимут смещения, °", "ветер куда, °", "ветер, м/с", "угол, °", "cos"], rows) if rows else ["нет"]
    out += ["", "Пожарные флаги и подветренное положение (ярус источников с ветром; "
            "точный тест Фишера, двусторонний):", ""]
    rows = []
    for f in d["fire"]:
        (a, b), (cc, dd) = f["t"]
        rows.append([f["label"], f"{a} / {a + b}", f"{cc} / {cc + dd}", fp(f["p"])])
    out += md_table(["флаг", "флаг есть: с подветренной / всего", "флага нет: с подветренной / всего", "p"], rows)
    if d["axis"]:
        out += ["", "Ось группы и ветер (дополнительно; группы с отношением осей ≥ 1,5; ось без знака, поэтому "
                "острый угол 0-90° и средний cos удвоенного угла, при равномерной оси доля 0,5 и cos 0):", ""]
        rows = [[a["label"], a["n"], fsh(a["k"], a["n"]), fnum(a["ang_med"], 0), fp(a["p_binom"]),
                 fnum(a["mean_cos2"], 2), fnum(a["perm0"], 2), fp(a["p_perm"])] for a in d["axis"]]
        out += md_table(["подмножество", "n", "угол оси к ветру < 45°", "медиана угла, °", "p бином.",
                         "ср. cos 2·угла", "фон перест.", "p перест."], rows)
    return out


def appendix(d: dict) -> list[str]:
    rows = []
    for r in d["geo"].sort_values(["date", "source_id"]).itertuples():
        q = "эталон" if r.tier == "external_reference" else (
            "да" if r.in_quota is True else ("нет" if r.in_quota is False else "не опр."))
        nowind = isinstance(r.wind_to_deg, float) and math.isnan(r.wind_to_deg)
        tier = {"reliable": "надёжные", "candidate": "кандидаты"}.get(getattr(r, "acceptance_tier", None) or "", "нет")
        rows.append([r.date, r.source_id, r.stype_ru, q, tier, fnum(r.disp_km), fnum(r.dist_poly_km), fnum(r.az_deg, 0),
                     "нет" if nowind else fnum(r.wind_to_deg, 0), "нет" if nowind else fnum(r.wind_speed_ms),
                     "нет" if nowind else fnum(abs(r.theta_deg), 0), "нет" if nowind else fnum(r.cos, 2)])
    return md_table(["дата", "поле", "тип поля", "в квоте", "ярус приёмки", "смещение от пика, км", "до полигона, км",
                     "азимут смещения, °", "ветер куда, °", "ветер, м/с", "угол к ветру, °", "cos"], rows)


def report(data: dict, power: tuple, inputs: dict) -> str:
    prows, sh_ref, mc_ref = power
    no2, so2 = data["NO2"], data["SO2"]
    R = {g: {r["key"].split(":")[1]: r for r in data[g]["res"]} for g in GASES}
    L: list[str] = []
    L += ["# Положение групп эпизодов относительно ветра, 2019-2025", ""]
    L += [f"**Дата:** {date.today().isoformat()}. **Вопрос:** лежат ли группы пикселей эпизодов с "
          "подветренной стороны от своего источника (проверка находки сводки 5.2 о положении центроидов). "
          f"**Сборка:** `python {SCRIPT_REL}` (без GEE, только файлы). **Числа не эмиссия:** здесь "
          "используются только положения и ветер; `d_sum_mol` не участвует.", ""]
    L += ["Входы и происхождение:", ""]
    rows = []
    for gas in GASES:
        cfg = data[gas]["cfg"]
        rows.append([GAS_RU[gas], f"`{cfg['rule']}`", f"`{cfg['run_id']}`", cfg["params_hash"][:8], cfg["config_id"],
                     cfg["algorithm_version"], cfg["catalog_hash"][:8]])
    L += md_table(["газ", "правило", "run_id", "params_hash", "config_id", "версия", "catalog_hash"], rows)
    L += [""]
    L += md_table(["файл", "sha256 (12)"], [[f"`{k}`", v[:12]] for k, v in inputs.items()])
    L += ["", f"Параметры: перестановок {N_PERM}, повторов нуля «окно» {N_WIN}, нуля «равномерное "
          f"направление» {N_UNIF}, зерно {SEED}; окно: полигон поля + {fnum(WINDOW_KM, 0)} км в {CRS_WIN}; "
          f"пороги подмножеств: ветер ≥ {fnum(MIN_WIND_MS, 0)} м/с, смещение > {fnum(MIN_DISP_KM, 0)} км; "
          f"α = {fnum(ALPHA, 2)}, мощность {fnum(POWER, 1)}.", ""]

    # 1. Итог
    L += ["## 1. Итог", ""]
    rows = []
    for gas in GASES:
        for key in ("all", "quota", "not_quota", "groups", "inside", "outside", "ind", "unattr", "norilsk"):
            r = R[gas].get(key)
            if not r:
                continue
            rows.append([GAS_RU[gas], r["label"], r["n"], f"{fnum(100 * r['share'], 0)} % ({r['k']})",
                         fnum(r["mean_cos"], 2), fp(r["p_binom"]), fp(r["p_vtest"]), fnum(r["perm_mc0"], 2),
                         fp(r["p_perm_mc"]), fnum(r["win_mc0"], 2), fp(r["p_win_mc"])])
    L += md_table(["газ", "подмножество", "n", "с подветренной стороны (число)", "ср. cos", "p бином. (0,5)",
                   "p V-тест (0)", "фон перест., cos", "p перест., cos", "фон окна, cos", "p окна, cos"], rows)
    L += ["", f"Основной тест: строка «все», столбец «p перест., cos». {POST_HOC} подмножество выбрано после "
          "просмотра данных. Все p односторонние, в сторону «по ветру».", ""]
    L += CONCLUSION(data, R, prows, sh_ref, mc_ref)
    L += [""]

    # 2. Метод
    L += ["## 2. Метод", ""]
    L += ["- **Вектор смещения:** от пика поля каталога источников (`peak_lon`, `peak_lat`; пик есть у всех "
          "полей, запасной вариант с центроидом полигона не понадобился) до центроида группы "
          "(`group_lon_deg`, `group_lat_deg`: среднее координат пикселей крупнейшей связной группы "
          "`a ≥ 4` в окне). Проекция: азимутальная равновеликая Ламберта с центром в пике каждой записи, "
          "азимут из центра в ней истинный. Сверка: геодезический азимут WGS84 и вектор в EPSG:6931 с "
          "севером и востоком, взятыми численно в пике (раздел 3).",
          "- **Ветер:** `wind_to_deg` каталога эпизодов, направление «куда дует» ERA5-Land 10 м на "
          "ближайший к пролёту час, снятое в центроиде группы (`episodes_enrich.wind_at`). Угол: разность "
          "азимута смещения и `wind_to_deg`, приведённая к -180..180°; «с подветренной стороны» это угол "
          "меньше 90° (cos > 0).",
          "- **Меры:** доля с подветренной стороны и средний cos угла (средняя косинусная проекция "
          "единичного вектора смещения на ветер). При равномерном направлении доля 0,5, средний cos 0.",
          "- **Нуль 1, равномерное направление:** биномиальный тест доли против 0,5 и V-тест среднего cos "
          f"против 0 (распределение при нуле из {N_UNIF} повторов, поэтому точен и при малых n). Этот "
          "нуль не учитывает, что смещения и ветры могут быть неравномерны сами по себе.",
          f"- **Нуль 2, перестановка ветров** ({N_PERM} перестановок внутри подмножества того же газа): "
          "геометрия смещений и набор ветров сохраняются, рвётся только пара «группа, её ветер». "
          "**Основной тест, объявлен до расчёта:** перестановка, средний cos, все записи яруса источников; "
          "по одному на газ.",
          f"- **Нуль 3, окно:** центроид заменяется равномерной точкой окна своего поля (полигон + "
          f"{fnum(WINDOW_KM, 0)} км буфером в {CRS_WIN}, как строится окно в `episodes_enrich.source_window`) "
          f"при фактическом ветре записи, {N_WIN} повторов. Для подмножеств по положению точка берётся "
          "при том же условии (смещение > 5 км; внутри полигона; окно вне полигона). Это прямая мера "
          "эффекта конструкции: пик не в центре поля, поле и окно несимметричны, ветры несимметричны.",
          "- **Зависимость записей:** одна группа пикселей даёт записи соседним полям. Подмножества «по "
          "одной записи на группу» берут записи одного дня с центроидами ближе 25 км за одну группу "
          "(одиночная связь, как в сводке 5.2) и оставляют запись с наибольшим числом пикселей группы.",
          f"- **Разбивка по типу поля{POST_HOC}** (`source_type` каталога источников: промышленные "
          f"атрибутированные {', '.join(INDUSTRIAL)}; «город»; неатрибутированные) добавлена после просмотра "
          "данных, когда стало видно, что сдвиг неоднороден; её p описательные. Подмножества меньше "
          f"{MIN_N_TEST} записей не тестируются.",
          "- **Ось группы (дополнительно):** азимут большой оси ковариационного эллипса группы `axis_deg` "
          "(ось без знака) против ветра у групп с отношением осей ≥ 1,5; мера: доля острого угла меньше 45° и "
          "средний cos удвоенного угла, нуль: та же перестановка ветров.",
          "- **p-значения** односторонние (гипотеза направленная); поправки на множественность нет, "
          "поэтому вторичные p читаются как описание, не как отдельные открытия.",
          "- **Мощность:** биномиальный тест и V-тест при α = 0,05; минимально обнаружимые доля и средний "
          "cos при мощности 0,8 (альтернатива фон Мизеса с центром в направлении ветра); мощность при "
          "эффекте, наблюдённом у NO₂; для SO₂ ещё бутстреп перестановочного теста на парах «смещение, "
          f"ветер» NO₂ ({N_BOOT} повторов по {N_BOOT_PERM} перестановок).", ""]

    # 3. Швы
    L += ["## 3. Сверка швов", ""]
    rows = []
    for gas in GASES:
        s = data[gas]["seam"]
        rows.append([GAS_RU[gas], s["n_rec"], fnum(s["az_geod_max"], 2), fnum(s["az_6931_max"], 2),
                     fnum(s["az_grid_max"], 0), fnum(100 * s["disp_geod_rel"], 2) + " %",
                     fnum(s["wind_from_to_max"], 1), fnum(s["dist_poly_max"], 1),
                     f"{s['peak_in_poly']} из {s['n_rec']}", fnum(s["axis_wind_max"], 1)])
    L += md_table(["газ", "записей", "азимут: LAEA против геодезии, наиб. °", "LAEA против EPSG:6931 с поворотом, °",
                   "LAEA против сетки EPSG:6931 без поворота, °", "смещение: LAEA против геодезии, наиб.",
                   "ветер «куда» минус «откуда» минус 180, °", "центроид до полигона, наиб. км",
                   "пик внутри полигона поля", "угол оси к ветру: пересчёт против CSV, °"], rows)
    gmin = min(data[gs]["seam"]["az_grid_min"] for gs in GASES)
    gmax = max(data[gs]["seam"]["az_grid_max"] for gs in GASES)
    L += ["", "Сетка EPSG:6931 повёрнута к истинному северу на долготу (полярная проекция с осевым "
          f"меридианом 0°), поэтому азимут прямо по координатам сетки ошибается здесь на {fnum(gmin, 0)}-"
          f"{fnum(gmax, 0)}° и перевернул бы вывод; направление берётся в локальной проекции, а EPSG:6931 "
          "только сверяется с поворотом. "
          "Остаток против EPSG:6931 с поворотом: угловое искажение самой проекции вдали от полюса. "
          "Ветер снят в центроиде группы, а угол смещения отсчитан от меридиана пика; схождение меридианов "
          f"между ними не больше {fnum(max(data[gs]['seam']['conv_max'] for gs in GASES), 2)}°, против "
          "размаха углов пренебрежимо.", ""]
    rows = []
    for gas in GASES:
        s = data[gas]["seam"]
        r = R[gas]["all"]
        rows.append([GAS_RU[gas], fp(r["p_perm_mc"]), fp(s["p_scipy"]), fnum(s["win_dpoly_med"]),
                     fnum(100 * s["win_inside"]) + " %"])
    L += ["Две реализации одного расчёта (основной тест и нуль «окно»):", ""]
    L += md_table(["газ", "p перест., cos (сценарий)", "p перест., cos (`scipy.stats.permutation_test`, pairings)",
                   "нуль окна: медиана расстояния равномерной точки до полигона, км",
                   "нуль окна: доля точек внутри полигона"], rows)
    L += ["", "Для сравнения в сводке 5.2 (своя выборка равномерных точек, 400 на запись, по всем записям газа): "
          "NO₂ 15,0 км и 6,8 %, SO₂ 15,0 км и 6,2 %.", ""]

    L += gas_section(4, no2)
    L += [""]
    L += gas_section(5, so2)
    L += [""]

    # 6. Мощность
    L += ["## 6. Мощность", ""]
    kap = kappa_of_rho(mc_ref)
    L += [f"Эффект NO₂ для расчёта мощности: все записи яруса источников, доля {fnum(100 * sh_ref, 0)} %, "
          f"средний cos {fnum(mc_ref, 2)} (фон Мизес κ = {fnum(kap, 2)}). Минимально обнаружимые значения при "
          "α = 0,05 и мощности 0,8 против равномерного направления; мощность перестановочного теста для SO₂ "
          "оценена бутстрепом пар «смещение, ветер» NO₂ (последний столбец) и близка к мощности V-теста.", ""]
    rows = []
    for p in prows:
        rows.append([GAS_RU[p["gas"]], p["label"], p["n"],
                     "недостижимо" if p["min_share"] is None else fnum(100 * p["min_share"], 0) + " %",
                     fnum(p["min_rho"], 2), fnum(100 * p["pw_binom_no2"], 0) + " %",
                     fnum(100 * p["pw_vtest_no2"], 0) + " %",
                     "нет" if p["pw_boot_no2"] is None else fnum(100 * p["pw_boot_no2"], 0) + " %"])
    L += md_table(["газ", "подмножество", "n", "мин. доля (бином.)", "мин. ср. cos (V-тест)",
                   "мощность бином. при эффекте NO₂", "мощность V-теста при эффекте NO₂",
                   "мощность перест. (бутстреп NO₂)"], rows)
    L += [""]
    L += LIMITS(data, R)
    L += ["", "## Приложение А. Записи NO₂", ""]
    L += appendix(no2)
    L += ["", "## Приложение Б. Записи SO₂", ""]
    L += appendix(so2)
    L += [""]
    text = "\n".join(L)
    for dch in DASHES:
        if dch in text:
            raise RuntimeError("в отчёте длинное или среднее тире")
    return text


def _pw(prows: list, gas: str, key: str, field: str) -> float | None:
    for p in prows:
        if p["gas"] == gas and p["key"] == key:
            return p[field]
    return None


def pct(x: float) -> str:
    return fnum(100 * x, 0) + " %"


def ci_sh(r: dict) -> str:
    return f"ДИ {fnum(100 * r['share_lo'], 0)}-{fnum(100 * r['share_hi'], 0)} %"


def kn(r: dict) -> str:
    return f"{r['k']} из {r['n']} ({pct(r['share'])})"


def CONCLUSION(data: dict, R: dict, prows: list, sh_ref: float, mc_ref: float) -> list[str]:  # noqa: N802
    """Выводы из чисел; качественные слова выбираются по p относительно ALPHA."""
    n2, s2 = R["NO2"], R["SO2"]
    no2 = data["NO2"]
    src2 = no2["src"]
    a, gr, cen = n2["all"], n2["groups"], no2["center"]
    L = ["### Выводы", ""]
    L.append(
        f"1. **NO₂, основной тест:** средний cos {fnum(a['mean_cos'], 2)} (95 % ДИ {fnum(a['mc_lo'], 2)}.."
        f"{fnum(a['mc_hi'], 2)}) при фоне перестановки {fnum(a['perm_mc0'], 2)}, p = {fp(a['p_perm_mc'])}: "
        + ("группы в целом смещены от пика поля по ветру. " if a["p_perm_mc"] < ALPHA else
           "сдвиг групп по ветру не показан. ")
        + f"С подветренной стороны {kn(a)}, {ci_sh(a)}. Против равномерного направления p = {fp(a['p_binom'])} "
        f"(бином.) и {fp(a['p_vtest'])} (V-тест), против окна p = {fp(a['p_win_mc'])}; по одной записи на группу "
        f"({gr['n']}) {pct(gr['share'])}, p перестановки {fp(gr['p_perm_mc'])}; от центра поля вместо пика "
        f"p = {fp(cen['p_perm_mc'])}. Эффект слабый: средний cos {fnum(a['mean_cos'], 2)} соответствует фон Мизесу "
        f"с κ ≈ {fnum(kappa_of_rho(a['mean_cos']), 2)}; медиана проекции смещения на ветер {fnum(a['along_med'])} км "
        f"при медиане смещения от пика {fnum(a['disp_med'])} км.")
    ind, un, city = n2["ind"], n2["unattr"], n2.get("city")
    L.append(
        f"2. **Сдвиг NO₂ держится на промышленных атрибутированных полях{POST_HOC}:** {kn(ind)} с подветренной "
        f"стороны, средний cos {fnum(ind['mean_cos'], 2)}, p перестановки {fp(ind['p_perm_mc'])}. "
        f"У неатрибутированных полей {kn(un)}, cos {fnum(un['mean_cos'], 2)}, p {fp(un['p_perm_mc'])}"
        + (f"; у полей «город» {kn(city)}, cos {fnum(city['mean_cos'], 2)}, p {fp(city['p_perm_mc'])}" if city else "")
        + f". Неатрибутированных записей {un['n']} из {a['n']}; "
        + ("у них положение группы от пика с ветром не связано." if un["p_perm_mc"] >= ALPHA else
           "у них сдвиг тоже есть."))
    q, nq = n2["quota"], n2["not_quota"]
    qi, qu = n2.get("quota_ind"), n2.get("quota_unattr")
    f0 = no2["fire"][0]["t"]
    L.append(
        f"3. **NO₂ в квоте:** {kn(q)}, {ci_sh(q)}, средний cos {fnum(q['mean_cos'], 2)}; p перестановки "
        f"{fp(q['p_perm_mc'])}, бином. {fp(q['p_binom'])}, окно {fp(q['p_win_mc'])}: "
        + ("сдвиг по ветру не показан. " if q["p_perm_mc"] >= ALPHA else "сдвиг по ветру есть. ")
        + (f"Из {q['n']} записей в квоте {qu['n']} у неатрибутированных полей ({qu['k']} с подветренной стороны, "
           f"cos {fnum(qu['mean_cos'], 2)})" if qu else "")
        + (f", у промышленных {qi['n']} ({qi['k']} с подветренной стороны, cos {fnum(qi['mean_cos'], 2)}). " if qi else ". ")
        + f"Вне квоты (пожар рядом или аэрозоль в группе) {kn(nq)}, cos {fnum(nq['mean_cos'], 2)}, p перестановки "
        f"{fp(nq['p_perm_mc'])}. Мощность V-теста в квоте при эффекте всей выборки NO₂ около "
        f"{pct(_pw(prows, 'NO2', 'quota', 'pw_vtest_no2'))}, поэтому «не показано» здесь не значит «нет». "
        f"Пожарный флаг смотрит в сектор с наветренной стороны от группы, то есть туда же, где лежит источник "
        f"подветренной группы: при наветренном очаге с подветренной стороны {f0[0][0]} из {sum(f0[0])}, без очага "
        f"{f0[1][0]} из {sum(f0[1])} (p = {fp(no2['fire'][0]['p'])}); вымывание подветренных групп из квоты этим "
        "флагом возможно, но на этих числах не доказано.")
    pre = [r for r in no2["res"] if POST_HOC not in r["label"]]   # только объявленные заранее подмножества
    wins = [r["win_mc0"] for r in pre if "win_mc0" in r]
    perms = [r["perm_mc0"] for r in pre]
    ins, outs = n2.get("inside"), n2["outside"]
    ins_rec = src2[src2.inside_poly]
    s4 = (f"4. **Конструкция сдвига к ветру не создаёт.** Равномерная точка окна своего поля при фактическом ветре "
          f"даёт средний cos от {fnum(min(wins), 2)} до {fnum(max(wins), 2)} по объявленным подмножествам NO₂ (все: "
          f"{fnum(a['win_mc0'], 2)}), фон перестановки от {fnum(min(perms), 2)} до {fnum(max(perms), 2)}: положение "
          "пика в поле, форма окна и климатология ветра сами направленного сдвига не дают. ")
    if ins:
        s4 += (f"Записи с центроидом внутри полигона поля ({ins['n']}) не малоинформативны: все они у крупных полей "
               f"({', '.join(sorted(set(ins_rec.object_name)))}; площадь {fint(ins_rec.field_area_km2.min())}-"
               f"{fint(ins_rec.field_area_km2.max())} км²), смещение от пика {fnum(ins_rec.disp_km.min())}-"
               f"{fnum(ins_rec.disp_km.max())} км, с подветренной стороны {kn(ins)}, средний cos "
               f"{fnum(ins['mean_cos'], 2)} при фоне окна внутри полигона {fnum(ins['win_mc0'], 2)} (p окна "
               f"{fp(ins['p_win_mc'])}, перестановки {fp(ins['p_perm_mc'])}). ")
        for sid, sub in ins_rec.groupby("source_id"):
            if len(sub) >= 2 and (sub["cos"] > 0).all():
                ws = " и ".join(f"{fnum(v, 0)}°" for v in sub.sort_values("date").wind_to_deg)
                ts = " и ".join(f"{fnum(abs(v), 0)}°" for v in sub.sort_values("date").theta_deg)
                s4 += (f"У поля {sub.object_name.iloc[0]} ({sid}) две записи с ветром «куда» {ws}, и группа оба раза "
                       f"по ветру (угол {ts}). ")
    le5 = {gs: data[gs]["geo"][data[gs]["geo"].tier == "source"] for gs in GASES}
    le5 = {gs: (int((v.disp_km <= MIN_DISP_KM).sum()), int(((v.disp_km <= MIN_DISP_KM) & v.wind_to_deg.isna()).sum()))
           for gs, v in le5.items()}
    s4 += (f"Вне полигона ({outs['n']}): {pct(outs['share'])}, cos {fnum(outs['mean_cos'], 2)}, p перестановки "
           f"{fp(outs['p_perm_mc'])}. Записей яруса источников со смещением от пика не больше {fnum(MIN_DISP_KM, 0)} км: "
           + "; ".join(f"{GAS_RU[gs]} {v[0]}" + (f" (из них без ветра {v[1]})" if v[1] else "") for gs, v in le5.items())
           + ": довод «центроид у самого пика не несёт "
           "направления» касается единиц записей, подмножество «смещение > 5 км» почти совпадает со всеми.")
    L.append(s4)
    w = no2["within"]
    if w["n"]:
        L.append(
            f"5. **Перестановка ветров внутри поля:** полей с двумя и более записями {w['blocks']} "
            f"(из них неатрибутированных {w['blocks_unattr']}), записей {w['n']}: средний cos {fnum(w['mean_cos'], 2)} "
            f"при фоне {fnum(w['perm_mc0'], 2)}, p = {fp(w['p_perm_mc'])}. "
            + ("Перенос в день пролёта у этих полей не выделяется: " if w["p_perm_mc"] >= ALPHA else
               "Перенос в день пролёта выделяется и внутри поля; ")
            + "фон выше нуля, потому что ветер разных дней у одного поля похож и направление смещения согласуется "
            "с обычным ветром поля почти так же, как с ветром своего дня. Часть сдвига во всей выборке поэтому "
            "может быть связью положения группы с климатологией ветра у поля, а не переносом в день пролёта.")
    ax = {x["key"]: x for x in no2["axis"]}
    if "all" in ax:
        x, xu = ax["all"], ax.get("unattr")
        L.append(
            f"6. **Ось групп NO₂ вытянута по ветру (дополнительно):** у вытянутых групп острый угол оси к ветру меньше "
            f"45° у {x['k']} из {x['n']} ({pct(x['k'] / x['n'])}), p перестановки {fp(x['p_perm'])}"
            + (f"; у неатрибутированных полей{POST_HOC} {xu['k']} из {xu['n']}, p {fp(xu['p_perm'])}" if xu else "")
            + ". "
            + ("Группы похожи на переносимые ветром шлейфы и там, где их положение от пика поля с ветром не связано; "
               "чей это шлейф, по этим данным не определяется." if xu and xu["p_perm"] < ALPHA and un["p_perm_mc"] >= ALPHA
               else "Форма групп согласуется с переносом ветром."))
    s, sq = s2["all"], s2["quota"]
    sgq = s2.get("groups_quota")
    so2 = data["SO2"]
    ind_so2 = so2["src"][so2["src"].stype.isin(INDUSTRIAL)]
    # день с наибольшим числом записей в квоте (пример зависимости записей); из данных, а не из прежней сборки
    q_days = so2["src"][so2["src"].in_quota == True].groupby("date").size()  # noqa: E712 (тройная логика)
    dep_day = (f"в {q_days.idxmax()} в квоте {int(q_days.max())} записей" if len(q_days) and q_days.max() > 1
               else "несколько записей одного дня")
    L.append(
        f"7. **SO₂:** с ветром {s['n']} записей яруса источников (без ветра {len(so2['nowind'])}): с подветренной "
        f"стороны {kn(s)}, {ci_sh(s)}, средний cos {fnum(s['mean_cos'], 2)}; основной тест p = {fp(s['p_perm_mc'])} "
        f"(фон {fnum(s['perm_mc0'], 2)}): "
        + ("сдвига к ветру нет. " if s["p_perm_mc"] >= ALPHA else "сдвиг к ветру есть. ")
        + f"В квоте {kn(sq)}, {ci_sh(sq)}, cos {fnum(sq['mean_cos'], 2)}"
        + (f"; записи в квоте зависимы (общие группы соседних полей и записи одного дня: {dep_day}), по одной на группу "
           f"{kn(sgq)}, {ci_sh(sgq)}" if sgq else "")
        + f". Мощность перестановочного теста при эффекте уровня NO₂ {pct(_pw(prows, 'SO2', 'all', 'pw_boot_no2'))} "
        f"(все) и {pct(_pw(prows, 'SO2', 'quota', 'pw_boot_no2'))} (в квоте); при n = {s['n']} обнаружима только доля "
        f"от {pct(_pw(prows, 'SO2', 'all', 'min_share'))} или средний cos от {fnum(_pw(prows, 'SO2', 'all', 'min_rho'), 2)}. "
        "Отсутствие сдвига у SO₂ поэтому не подтверждает и не опровергает эффект уровня NO₂. "
        + ("Промышленные атрибутированные поля SO₂: " + "; ".join(
            f"{r.object_name}, {r.source_id}, {r.stype_ru}, {r.date}: смещение от пика {fnum(r.disp_km)} км, cos {fnum(r.cos, 2)}"
            for r in ind_so2.sort_values("date").itertuples()) + ". " if len(ind_so2) else "")
        + (f"Норильск (эталон, вне счёта): {kn(s2['norilsk'])}, cos {fnum(s2['norilsk']['mean_cos'], 2)}." if "norilsk" in s2 else ""))
    L.append(
        "8. **Для каталога (факты, без научной интерпретации):** по положению группы относительно ветра связь "
        "группы с полем "
        + ("подтверждается у промышленных атрибутированных полей NO₂" if ind["p_perm_mc"] < ALPHA else
           "не подтверждается и у промышленных атрибутированных полей NO₂")
        + (" и у записей крупных полей с центроидом внутри полигона" if ins and ins["p_perm_mc"] < ALPHA else "")
        + "; у неатрибутированных полей NO₂ "
        + ("не подтверждается" if un["p_perm_mc"] >= ALPHA else "подтверждается")
        + ", у записей NO₂ в квоте "
        + ("не показана" if q["p_perm_mc"] >= ALPHA else "показана")
        + ", у SO₂ по мощности не решается. Нужен ли признак положения по ветру в правиле эпизода или в квоте, "
        "решает архитектор.")
    return L


def LIMITS(data: dict, R: dict) -> list[str]:  # noqa: N802
    # день SO₂ с наибольшим числом записей яруса источников (пример зависимости через условия дня), из данных
    days = data["SO2"]["geo"][data["SO2"]["geo"].tier == "source"].groupby("date").size()
    so2_day = f"SO₂ {days.idxmax()}, {int(days.max())} записей" if len(days) else "у SO₂ записей нет"
    return ["## 7. Ограничения", "",
            "- **Ветер у земли.** `wind_to_deg` это ERA5-Land 10 м; NO₂ и SO₂ переносятся в пограничном слое, где "
            "ветер сильнее и обычно повёрнут по часовой стрелке относительно приземного (правый поворот с высотой "
            "в северном полушарии). Угол к приземному ветру поэтому размыт, тест скорее занижает сдвиг. Проверка "
            "на ветре ERA5 925-850 гПа требует GEE и здесь не сделана.",
            "- **Один час ветра.** Берётся ближайший к пролёту час ERA5-Land в центроиде группы; перенос за 1-3 часа "
            "до пролёта при повороте ветра и ветер у самого источника не учтены.",
            "- **Пик поля не труба.** Пик это максимум многолетней устойчивости поля; у крупных полей несколько "
            "объектов реестра, и группа может идти от другого объекта того же поля. Чувствительность «от центра "
            "поля» вывода не меняет.",
            "- **Группа ограничена окном.** Группа это крупнейшая связная область `a ≥ 4` внутри окна поле + 25 км; "
            "длинный шлейф обрезается окном, его центроид смещается к источнику, направление сохраняется.",
            "- **Зависимость записей.** Общие группы соседних полей учтены подмножествами «по одной записи на "
            "группу»; записи одного поля в разные дни зависимы через геометрию поля (перестановка внутри поля); "
            f"записи одного дня в разных местах ({so2_day}) зависимы через условия дня.",
            f"- **Множественность.** Основной тест один на газ; остальные строки это чувствительность и описание. "
            f"Разбивка по типу поля ({POST_HOC}) выбрана после просмотра данных.",
            f"- **SO₂ мал:** {R['SO2']['all']['n']} записей с ветром, {R['SO2']['quota']['n']} в квоте, групп ещё "
            "меньше; мощность при эффекте уровня NO₂ в разделе 6.",
            "- **Не эмиссия и не проверка по внешним сведениям.** `d_sum_mol` здесь не участвует; сверка с "
            "известными событиями (задачи 4.1 и 4.3) открыта. Перечень ожиданий не ground truth."]


def main() -> int:
    global N_PERM
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-perm", type=int, default=N_PERM)
    ap.add_argument("--out", default=str(OUT_DEFAULT))
    args = ap.parse_args()
    N_PERM = args.n_perm
    root = Path(__file__).resolve().parents[3]
    inputs = {}
    for gas in GASES:
        for p in (EP / f"episodes_{gas}_{PERIOD}.csv", EP / f"episodes_{gas}_{PERIOD}.geojson",
                  CAT / f"sources_{gas}_{PERIOD}.geojson"):
            inputs[p.relative_to(root).as_posix()] = sha(p)
    inputs[SCRIPT_REL] = sha(root / SCRIPT_REL)
    data = {gas: analyse(gas) for gas in GASES}
    power = power_block(data)
    text = report(data, power, inputs)
    out = Path(args.out)
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"отчёт: {out}")
    for gas in GASES:
        for r in data[gas]["res"]:
            print(gas, r["label"], r["n"], r.get("k"), round(r.get("share", float("nan")), 3),
                  round(r.get("mean_cos", float("nan")), 3), "binom", round(r.get("p_binom", 1), 4),
                  "V", round(r.get("p_vtest", 1), 4), "perm0", round(r.get("perm_mc0", 0), 3),
                  "perm", round(r.get("p_perm_mc", 1), 4), "win0", round(r.get("win_mc0", float("nan")), 3),
                  "win", round(r.get("p_win_mc", 1), 4))
    return 0


if __name__ == "__main__":
    sys.exit(main())
