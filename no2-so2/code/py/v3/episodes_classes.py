"""Два класса эпизодов: «устойчивый» и «проблемный» (SO₂, и NO₂ справочно по тому же определению).

Решение архитектора 2026-10-08, п. 4 (`docs/DNA_v3_interview.md`): эпизоды SO₂ показываются в двух классах,
порог Z = 18 не меняется; определение классов предлагает исполнитель. Определение (одно на оба газа):

- «устойчивый»: эпизод у источника яруса «каталог» (`tier = catalogue`) с объектом (`source_type` не
  `unattributed` и не `city`) или с подтверждённым соседом (`attribution_basis = adjacent_field`), без флагов
  артефактов (`artefact_flags` пуст) и вне районов регионального смещения SO₂ (поля скоплений Иртыша и
  Атбасара из `so2_clusters_review.json`, 41 поле на каталоге 3.5.0);
- «проблемный»: всё остальное. Причины перечисляются все, а не первая: кандидат, неатрибутированный, город,
  каждый флаг артефакта (рельеф, вода и лёд, аэрозоль, большой зенитный угол, снег), скопление Иртыша или
  Атбасара, отрицательный двойник в том же пролёте.

Отрицательный двойник: запись нулевого контроля (правило на отрицательных двойниках мер, `sign = negative`) на
том же пролёте (начало пролёта в `orbit` записи и в `event_id` двойника `NV-{gas}-{пролёт}-{n}`), окно поля
которой пересекается с окном поля эпизода (поля не дальше двух ширин окна друг от друга), как в склейке
отрицательных событий сборки. Отрицательные записи в GeoJSON каталога эпизодов не пишутся, сборка выводит их
таблицей в `episodes_{gas}_{period}.md` («Отрицательные «кандидаты»»); таблица читается, если в отчёте стоит
run_id каталога и число её событий совпадает с `config.events.negatives`. Иначе признак двойника не
проверяется и это пишется в отчёт.

Событие (записи одного пролёта с центроидами групп не дальше 25 км, `event_id` сборки) «устойчивое», если
устойчива хотя бы одна его запись: одна группа пикселей в окнах соседних полей даёт по записи каждому полю, и
кандидат-сосед не делает событие у источника каталога проблемным. Консервативный счёт (все записи устойчивы)
дан рядом. Квота события как в сборке: в квоте, только если в квоте все записи; хоть одна вне квоты делает
событие вне квоты, иначе хоть одна неопределённая делает его неопределённым. Отрицательные события делятся на
классы тем же определением (без признака двойника). Норильск (`tier = external_reference`) вне квоты и вне
классов (решение архитектора 2026-10-10, п. 1; с 2026-10-11 и в записях, ревью Астры 2026-10-10, P2 №12): его
записи получают статус `reference` («эталон, класс не применяется»), причины источника пишутся справочно
(`reasons_not_applied`), в сводке отдельная строка.

Ярус приёмки (решение архитектора 2026-10-11, правило сборки `tiers-2026-10-11`, поле `acceptance_tier`): классы
считаются и отдельно в ярусах «надёжные» и «кандидаты»; событие относится к ярусу «надёжные», если в нём есть
надёжная запись, и входит в ярус всеми записями. Ярус отрицательных записей читается из столбца «ярус приёмки»
таблицы отчёта сборки.

Класс не меняет отбор, квоту и Z: это атрибут записи. Отчёт предлагает, как внести класс в записи каталога
эпизодов при следующей сборке (поля `episode_class`, `episode_class_reasons`); `episodes_build.py` сейчас не
правится.

Проверки входа: происхождение каталога эпизодов (params_hash, config_id, catalog_hash) совпадает с файлом
источников, подпись окон (`windows_hash`) с его полями; файл скоплений посчитан на тех же полях (подпись
`stamp.sources_hash`, `catalog_hash`); каждая запись эпизода находит своё поле в каталоге источников.

Использование:
    PYTHONIOENCODING=utf-8 python src/py/v3/episodes_classes.py
        --episodes-dir D:/test/RU-PlumeScan-v2/docs/v3/episodes_v350
        --catalog-dir D:/test/RU-PlumeScan-v2/docs/v3/catalog_v350
        [--clusters D:/test/RU-PlumeScan-v2/docs/v3/catalog_v350/so2_clusters_review.json] [--out-dir docs/v3] [--dry]
Выход: `{out_dir}/episodes_v{NNN}_classes.md` и `.json`. GEE и сеть не используются.
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from collections import Counter, defaultdict  # noqa: E402
from pathlib import Path  # noqa: E402

from pyproj import Transformer  # noqa: E402
from shapely.geometry import shape  # noqa: E402
from shapely.ops import transform as shp_transform  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import episodes_carry_over as co  # noqa: E402  загрузка каталога эпизодов, числа, тире, таблицы
import v3lib  # noqa: E402  папки версий, sha256, подписи полей и окон

_REPO_ROOT = Path(__file__).resolve().parents[3]
PERIOD = "2019-2025"
GASES = ("SO2", "NO2")                 # SO₂ основной, NO₂ справочно
GAS_RU = {"NO2": "NO₂", "SO2": "SO₂"}
CRITERION = "episodes-classes-2026-10-11"  # 2026-10-11: статус reference у записей эталона вместо класса
WINDOW_KM = 25.0
STABLE, PROBLEM = "stable", "problematic"
# внешний эталон (Норильск) вне классов (решение архитектора 2026-10-10, п. 1): у его записей отдельный статус,
# класс не применяется (ревью Астры 2026-10-10, P2 №12; до 2026-10-11 записи эталона получали «проблемный»)
REFERENCE = "reference"
CLASS_RU = {STABLE: "устойчивый", PROBLEM: "проблемный", REFERENCE: "эталон, класс не применяется"}
OBJECT_EXCLUDED = ("unattributed", "city")   # source_type без объекта
CONFIRMED_BASIS = "adjacent_field"           # основание атрибуции «подтверждённый сосед»
REFERENCE_TIER = "external_reference"        # ярус записи Норильска (вне квоты)
FLAG_RU = {"terrain": "рельеф", "water_ice": "вода и лёд", "aerosol": "аэрозоль", "high_sza": "большой зенитный угол",
           "snow": "снег", "regional_bias": "региональное смещение"}   # regional_bias: флаг каталога с 2026-10-09
CLUSTER_RU = {"irtysh": "скопление Иртыша", "atbasar": "скопление Атбасара"}
REASON_ORDER = ["candidate", "unattributed", "city", "flag_terrain", "flag_water_ice", "flag_aerosol",
                "flag_high_sza", "flag_snow", "cluster_irtysh", "cluster_atbasar", "negative_twin"]
REASON_RU_FIXED = {"candidate": "кандидат", "unattributed": "неатрибутированный", "city": "город",
                   "negative_twin": "отрицательный двойник в том же пролёте"}
NEG_TITLE = "Отрицательные «кандидаты»"
# ярус приёмки эпизода (правило сборки tiers-2026-10-11, поле acceptance_tier): не путать с ярусом источника
TIERS_ACC = ("reliable", "candidate")
TIER_ACC_RU = {"reliable": "надёжные", "candidate": "кандидаты"}
TIER_FROM_RU = {v: k for k, v in TIER_ACC_RU.items()}
FIELD_RE = re.compile(r"\(((?:NO2|SO2)-F\d+)\)\s*$")
_FWD = Transformer.from_crs("EPSG:4326", v3lib.CRS, always_xy=True)


# ---------------------------------------------------------------- чистые функции

def reason_ru(code: str) -> str:
    """Причина словом: кандидат, город, флаг рельефа, скопление Иртыша и т. п."""
    if code in REASON_RU_FIXED:
        return REASON_RU_FIXED[code]
    if code.startswith("flag_"):
        name = code[5:]
        return f"флаг: {FLAG_RU.get(name, name)}"
    if code.startswith("cluster_"):
        key = code[8:]
        return CLUSTER_RU.get(key, f"скопление {key}")
    return code


def reason_rank(code: str) -> tuple[int, str]:
    return (REASON_ORDER.index(code) if code in REASON_ORDER else len(REASON_ORDER), code)


def source_reasons(props: dict, cluster_key: str | None) -> list[str]:
    """Причины, по которым источник не даёт устойчивых эпизодов; пустой список значит «устойчивый»."""
    out = []
    if props.get("tier") != "catalogue":
        out.append("candidate")
    stype = props.get("source_type")
    if stype in OBJECT_EXCLUDED and props.get("attribution_basis") != CONFIRMED_BASIS:
        out.append(stype)
    for flag in props.get("artefact_flags") or []:
        out.append(f"flag_{flag}")
    if cluster_key:
        out.append(f"cluster_{cluster_key}")
    return sorted(set(out), key=reason_rank)


def classify(reasons: list[str]) -> str:
    return STABLE if not reasons else PROBLEM


def overpass_head(text: str) -> str:
    """Начало пролёта: из orbit (`20200524T024716_...`) или event_id (`NV-SO2-20190610T051322-1`)."""
    m = re.search(r"\d{8}T\d{6}", str(text))
    return m.group(0) if m else str(text)


def negative_twins(positives: list[dict], negatives: list[dict], polys: dict[str, object],
                   window_km: float) -> dict[str, list[str]]:
    """Отрицательные двойники каждого эпизода: тот же пролёт и пересекающиеся окна полей."""
    by_head: dict[str, list[dict]] = defaultdict(list)
    for n in negatives:
        by_head[overpass_head(n["event_id"])].append(n)
    out: dict[str, list[str]] = {}
    for p in positives:
        hits = []
        for n in by_head.get(overpass_head(p["orbit"]), []):
            a, b = polys.get(p["source_id"]), polys.get(n["source_id"])
            if a is None or b is None:
                continue
            if a.distance(b) <= 2.0 * window_km * 1000.0:
                hits.append(n["event_id"])
        out[p["episode_id"]] = sorted(set(hits))
    return out


def event_quota(values: list[bool | None]) -> bool | None:
    """Квота события как в сборке: все в квоте -> да; хоть одна вне -> нет; иначе не определена."""
    if any(v is False for v in values):
        return False
    if all(v is True for v in values):
        return True
    return None


def event_class(classes: list[str], conservative: bool = False) -> str:
    """Класс события: устойчиво, если устойчива хоть одна запись (консервативно: все)."""
    if conservative:
        return STABLE if classes and all(c == STABLE for c in classes) else PROBLEM
    return STABLE if any(c == STABLE for c in classes) else PROBLEM


def parse_negatives(md_text: str) -> list[dict] | None:
    """Таблица отрицательных записей из отчёта сборки; None, если раздела нет (отрицательных нет: [])."""
    lines = md_text.splitlines()
    start = next((i for i, ln in enumerate(lines) if ln.startswith(NEG_TITLE)), None)
    if start is None:
        return None
    hdr_i = next((i for i in range(start + 1, min(start + 5, len(lines))) if lines[i].startswith("|")), None)
    if hdr_i is None:
        return None
    header = [c.strip() for c in lines[hdr_i].strip().strip("|").split("|")]
    out = []
    for ln in lines[hdr_i + 2:]:
        if not ln.startswith("|"):
            break
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        row = dict(zip(header, cells))
        m = FIELD_RE.search(row.get("источник", ""))
        q = row.get("в квоте")
        out.append({"date": row.get("дата"), "source_id": m.group(1) if m else None,
                    "source_name": FIELD_RE.sub("", row.get("источник", "")).strip(),
                    "event_id": row.get("событие"), "z": co.num((row.get("z") or "").replace(",", ".")),
                    "acceptance_tier": TIER_FROM_RU.get(row.get("ярус приёмки") or ""),
                    "in_quota": True if q == "да" else (False if q == "нет" else None)})
    return out


def is_reference(rec: dict) -> bool:
    """Запись внешнего эталона (ярус записи эпизода или положение поля external_reference): класс не применяется."""
    return rec.get("tier") == REFERENCE_TIER or rec.get("position") == REFERENCE_TIER


def summarize(records: list[dict], negatives: list[dict] | None) -> dict:
    """Сводка по классам: записи, события (и консервативно), квота, отрицательные. Эталон (Норильск) отдельным
    блоком со своим статусом, без деления на классы (решение архитектора 2026-10-10, п. 1)."""
    def block(recs: list[dict], classes: tuple[str, ...] = (STABLE, PROBLEM)) -> dict:
        ev: dict[str, list[dict]] = defaultdict(list)
        for r in recs:
            ev[r["event_id"] or r["episode_id"]].append(r)
        def ev_class(cls_list: list[str], conservative: bool = False) -> str:
            # событие из записей эталона имеет статус эталона, а не класс (записи эталона и источников не смешаны)
            if cls_list and all(c == REFERENCE for c in cls_list):
                return REFERENCE
            return event_class(cls_list, conservative)

        out = {}
        for cls in classes:
            sel = {k: v for k, v in ev.items() if ev_class([r["class"] for r in v]) == cls}
            cons = sum(1 for v in ev.values() if ev_class([r["class"] for r in v], conservative=True) == cls)
            qs = [event_quota([r["in_quota"] for r in v]) for v in sel.values()]
            out[cls] = {"records": sum(1 for r in recs if r["class"] == cls), "events": len(sel),
                        "events_conservative": cons, "events_quota": qs.count(True),
                        "events_not_quota": qs.count(False), "events_quota_undetermined": qs.count(None)}
        return out

    src = [r for r in records if not is_reference(r)]
    ref = [r for r in records if is_reference(r)]
    bad = [r["episode_id"] for r in ref if r["class"] != REFERENCE] + \
          [r["episode_id"] for r in src if r["class"] == REFERENCE]
    if bad:
        raise SystemExit(f"статус эталона не согласован с ярусом записи: {bad}")
    res = {"source": block(src), "reference": block(ref, (REFERENCE,)),
           "reasons": {k: v for k, v in sorted(Counter(c for r in src for c in r["reasons"]).items(),
                                               key=lambda kv: reason_rank(kv[0]))},
           # причины источника у записей эталона справочно: класс по ним не ставится
           "reasons_reference": dict(Counter(c for r in ref for c in r.get("reasons_not_applied") or [])),
           "negatives_checked": negatives is not None}
    if negatives is not None:
        nev: dict[str, list[dict]] = defaultdict(list)
        for n in negatives:
            nev[n["event_id"]].append(n)
        for cls in (STABLE, PROBLEM):
            sel = [v for v in nev.values() if event_class([n["class"] for n in v]) == cls]
            qs = [event_quota([n["in_quota"] for n in v]) for v in sel]
            res["source"][cls].update({"negative_records": sum(1 for n in negatives if n["class"] == cls),
                                       "negative_events": len(sel), "negative_events_quota": qs.count(True)})
    return res


def event_tier(recs: list[dict]) -> str | None:
    """Ярус приёмки события: «надёжные», если в нём есть надёжная запись (порог надёжных прошла хоть одна запись
    этой группы пикселей), иначе «кандидаты»; None, если ярус не определён ни у одной записи."""
    tiers = {r.get("acceptance_tier") for r in recs}
    if "reliable" in tiers:
        return "reliable"
    return "candidate" if "candidate" in tiers else None


def summarize_by_tier(records: list[dict], negatives: list[dict] | None) -> dict | None:
    """Сводка по классам отдельно в каждом ярусе приёмки (решение архитектора 2026-10-11): событие относится к ярусу
    по `event_tier` и входит в ярус всеми записями, чтобы события не резались. None, если каталог без ярусов."""
    if not any(r.get("acceptance_tier") for r in records):
        return None
    ev: dict[str, list[dict]] = defaultdict(list)
    for r in records:
        ev[r["event_id"] or r["episode_id"]].append(r)
    tier_of = {k: event_tier(v) for k, v in ev.items()}
    nev: dict[str, list[dict]] = defaultdict(list)
    for n in negatives or []:
        nev[n["event_id"]].append(n)
    ntier_of = {k: event_tier(v) for k, v in nev.items()}
    out = {}
    for t in TIERS_ACC:
        recs = [r for r in records if tier_of[r["event_id"] or r["episode_id"]] == t]
        negs = None if negatives is None else [n for n in negatives if ntier_of[n["event_id"]] == t]
        out[t] = summarize(recs, negs)
    return out


# ---------------------------------------------------------------- загрузка

def load_sources(cat_dir: Path, gas: str, period: str) -> dict:
    """Файл источников: свойства и полигоны полей (EPSG:6931), происхождение, подписи."""
    path = Path(cat_dir) / f"sources_{gas}_{period}.geojson"
    if not path.exists():
        raise SystemExit(f"нет каталога источников {path}")
    src = json.loads(path.read_text(encoding="utf-8"))
    fields = {}
    for f in src.get("features") or []:
        p = f.get("properties") or {}
        if p.get("level") == "field":
            fields[p["id"]] = {"props": p, "poly": shp_transform(_FWD.transform, shape(f["geometry"]))}
    fields_only = {"features": [f for f in src["features"] if (f.get("properties") or {}).get("level") == "field"]}
    return {"path": path, "src": src, "fields": fields, "prov": v3lib.sources_provenance(src),
            "sources_hash": v3lib.sources_hash(src), "fields_hash": v3lib.sources_hash(fields_only)}


def windows_hash(fields_hash: str, window_km: float, layers_version: str) -> str:
    """Подпись окон эпизодов, как `v3lib.windows_hash`, без привязки к текущей версии слоёв v3lib."""
    doc = {"fields": fields_hash, "window_km": float(window_km), "layers_version": layers_version}
    return hashlib.sha256(json.dumps(doc, sort_keys=True).encode("utf-8")).hexdigest()


def load_clusters(path: Path | None, sources: dict | None) -> dict:
    """Скопления регионального смещения SO₂: поле -> ключ скопления; подпись полей сверяется с каталогом."""
    if path is None:
        return {"path": None, "fields": {}, "names": {}}
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"нет файла скоплений {path}")
    doc = json.loads(path.read_text(encoding="utf-8"))
    stamp = doc.get("stamp") or {}
    if sources is not None:
        bad = []
        if stamp.get("sources_hash") not in (None, sources["sources_hash"]):
            bad.append("sources_hash")
        # прежний catalog_hash принимается по истории хэшей каталога (правка блока уверенности, флагов и атрибуции
        # при тех же полях, patch_catalog_provenance --rule-update, 2026-10-09 и 2026-10-10): поля и их подпись те же
        cfg = sources["src"].get("config") or {}
        accepted = {None, sources["prov"].get("catalog_hash")} | {
            h.get("catalog_hash") for h in (cfg.get("catalog_hash_history") or [])}
        if stamp.get("catalog_hash") not in accepted:
            bad.append("catalog_hash")
        if bad:
            raise SystemExit(f"{path.name}: скопления посчитаны на других полях каталога ({bad})")
    fields, names = {}, {}
    for key, cl in (doc.get("clusters") or {}).items():
        names[key] = cl.get("name") or key
        for fid in cl.get("members") or []:
            fields[fid] = key
    return {"path": path, "fields": fields, "names": names}


def load_gas(ep_dir: Path, cat_dir: Path, gas: str, period: str, clusters_path: Path | None) -> dict:
    """Каталог эпизодов газа, источники, скопления (только SO₂), отрицательные записи из отчёта сборки."""
    gj = Path(ep_dir) / f"episodes_{gas}_{period}.geojson"
    if not gj.exists():
        raise SystemExit(f"нет каталога эпизодов {gj}")
    version = str((json.loads(gj.read_text(encoding="utf-8")).get("config") or {}).get("algorithm_version"))
    cat = co.load_episodes(Path(ep_dir), gas, period, version)
    cfg = cat["config"]
    sources = load_sources(cat_dir, gas, period)
    v3lib.check_catalog_provenance(cfg, sources["src"], f"{gj.name}")
    if cfg.get("windows_hash"):
        wh = windows_hash(sources["fields_hash"], float(cfg.get("window_km") or WINDOW_KM), version)
        if wh != cfg["windows_hash"]:
            raise SystemExit(f"{gj.name}: окна эпизодов построены не по полям {sources['path']} (windows_hash)")
    clusters = load_clusters(clusters_path if gas == "SO2" else None, sources)
    md = Path(ep_dir) / f"episodes_{gas}_{period}.md"
    negatives, neg_note = None, None
    if not md.exists():
        neg_note = f"нет отчёта сборки {md.name}: отрицательные записи не прочитаны"
    else:
        text = md.read_text(encoding="utf-8")
        parsed = parse_negatives(text)
        n_ev = (cfg.get("events") or {}).get("negatives")
        if str(cfg.get("run_id")) not in text:
            neg_note = f"{md.name} не от сборки {cfg.get('run_id')}: отрицательные записи не прочитаны"
        elif parsed is None and n_ev:
            neg_note = f"в {md.name} нет таблицы «{NEG_TITLE}», а в config отрицательных событий {n_ev}"
        else:
            parsed = parsed or []
            if n_ev is not None and len({n["event_id"] for n in parsed}) != int(n_ev):
                neg_note = (f"в {md.name} отрицательных событий {len({n['event_id'] for n in parsed})}, "
                            f"в config {n_ev}: таблица не принята")
            elif any(n["source_id"] not in sources["fields"] for n in parsed):
                neg_note = f"в {md.name} отрицательная запись с полем вне каталога источников: таблица не принята"
            else:
                negatives = parsed
    return {"gas": gas, "version": version, "catalog": cat, "config": cfg, "sources": sources,
            "clusters": clusters, "negatives": negatives, "negatives_note": neg_note,
            "md": md if md.exists() else None}


# ---------------------------------------------------------------- классы

def classify_gas(d: dict) -> dict:
    """Класс и причины каждой записи газа, отрицательные записи по классам, сводка."""
    fields, clusters = d["sources"]["fields"], d["clusters"]["fields"]
    polys = {fid: f["poly"] for fid, f in fields.items()}
    window_km = float(d["config"].get("window_km") or WINDOW_KM)
    recs = d["catalog"]["recs"]
    missing = sorted({r["source_id"] for r in recs if r["source_id"] not in fields})
    if missing:
        raise SystemExit(f"{d['gas']}: поля эпизодов {missing} нет в каталоге источников")
    twins = negative_twins(recs, d["negatives"] or [], polys, window_km) if d["negatives"] is not None else {}
    out = []
    for r in sorted(recs, key=lambda x: (str(x.get("date")), str(x.get("event_id")), str(x.get("episode_id")))):
        p = fields[r["source_id"]]["props"]
        reasons = source_reasons(p, clusters.get(r["source_id"]))
        tw = twins.get(r["episode_id"], [])
        if tw:
            reasons = sorted(set(reasons) | {"negative_twin"}, key=reason_rank)
        # эталон вне классов: статус reference, причины источника справочно (reasons_not_applied); ярус записи
        # эпизода и положение поля обязаны согласоваться
        if (r.get("tier") == REFERENCE_TIER) != (p.get("position") == REFERENCE_TIER):
            raise SystemExit(f"{r['episode_id']}: ярус записи {r.get('tier')}, положение поля {r['source_id']} "
                             f"{p.get('position')}: эталон определён несогласованно")
        ref = is_reference({"tier": r.get("tier"), "position": p.get("position")})
        cls = REFERENCE if ref else classify(reasons)
        not_applied = reasons if ref else []
        reasons = [] if ref else reasons
        out.append({"episode_id": r["episode_id"], "event_id": r.get("event_id"), "date": r.get("date"),
                    "orbit": r.get("orbit"), "tier": r.get("tier"), "in_quota": r.get("in_quota"),
                    "acceptance_tier": r.get("acceptance_tier"),
                    "z_rule": r.get("z_rule"), "source_id": r["source_id"], "source_name": r.get("source_name"),
                    "source_tier": p.get("tier"), "confidence": p.get("confidence"), "position": p.get("position"),
                    "source_type": p.get("source_type"), "source_type_ru": p.get("source_type_ru"),
                    "attribution_basis": p.get("attribution_basis"),
                    "artefact_flags": list(p.get("artefact_flags") or []),
                    "cluster": clusters.get(r["source_id"]), "negative_twins": tw,
                    "class": cls, "class_ru": CLASS_RU[cls],
                    "reasons": reasons, "reasons_ru": [reason_ru(c) for c in reasons],
                    **({"reasons_not_applied": not_applied,
                        "reasons_not_applied_ru": [reason_ru(c) for c in not_applied]} if ref else {})})
    negs = None
    if d["negatives"] is not None:
        negs = []
        for n in d["negatives"]:
            p = fields[n["source_id"]]["props"]
            reasons = source_reasons(p, clusters.get(n["source_id"]))
            # эпизоды того же пролёта при любом расстоянии окон: для прозрачности признака двойника
            same = sorted(r["episode_id"] for r in recs if overpass_head(r.get("orbit")) == overpass_head(n["event_id"]))
            negs.append({**n, "positives_same_overpass": same, "source_tier": p.get("tier"),
                         "source_type": p.get("source_type"),
                         "attribution_basis": p.get("attribution_basis"),
                         "artefact_flags": list(p.get("artefact_flags") or []), "cluster": clusters.get(n["source_id"]),
                         "class": classify(reasons), "class_ru": CLASS_RU[classify(reasons)], "reasons": reasons,
                         "reasons_ru": [reason_ru(c) for c in reasons]})
    # проверка: устойчивые с уровнем уверенности «вероятный» (в определение уровень не входит)
    probable = sorted({r["source_id"] for r in out if r["class"] == STABLE and r["confidence"] != "confident"})
    # поля каталога по классам (сколько источников могли бы давать устойчивые эпизоды)
    fcls = Counter(classify(source_reasons(f["props"], clusters.get(fid))) for fid, f in fields.items()
                   if f["props"].get("position") != REFERENCE_TIER)
    return {"records": out, "negatives": negs, "summary": summarize(out, negs), "stable_probable": probable,
            "by_acceptance_tier": summarize_by_tier(out, negs),
            "fields_by_class": {CLASS_RU[k]: fcls.get(k, 0) for k in (STABLE, PROBLEM)},
            "window_km": window_km}


def run(ep_dir: Path, cat_dir: Path, clusters_path: Path | None, period: str = PERIOD,
        gases: tuple[str, ...] = GASES) -> dict:
    inputs: dict[str, dict] = {}

    def add(role: str, path: Path, gas: str | None) -> None:
        inputs[str(Path(path).resolve())] = {"role": role, "gas": gas, "path": show_path(path),
                                             "sha256": v3lib.file_sha256(path)}

    data, res_g = {}, {}
    for g in gases:
        d = load_gas(ep_dir, cat_dir, g, period, clusters_path)
        data[g] = d
        res_g[g] = classify_gas(d)
        for p in d["catalog"]["files"]:
            add("episodes", p, g)
        add("sources", d["sources"]["path"], g)
        if d["md"] is not None:
            add("episodes_report", d["md"], g)
        if d["clusters"]["path"] is not None:
            add("so2_clusters", d["clusters"]["path"], g)
    versions = {d["version"] for d in data.values()}
    if len(versions) != 1:
        raise SystemExit(f"каталоги эпизодов разных версий слоёв: {sorted(versions)}")
    version = versions.pop()
    inp = sorted(inputs.values(), key=lambda x: (x["role"], x["gas"] or "", x["path"]))
    params = {"criterion": CRITERION, "object_excluded": list(OBJECT_EXCLUDED), "confirmed_basis": CONFIRMED_BASIS,
              "event_rule": "any_stable", "negative_twin": "same overpass, field windows intersect"}
    ph = hashlib.sha256(json.dumps({"params": params, "inputs": [(x["role"], x["path"], x["sha256"]) for x in inp]},
                                   sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()
    first = data[gases[0]]["config"]
    return {
        "title": "Классы эпизодов: устойчивый и проблемный",
        "criterion": CRITERION, "run_date": time.strftime("%Y-%m-%d"), "period": period,
        "algorithm_version": version, "config_id": first.get("config_id"), "params_hash": ph,
        "run_id": f"episodes-classes_{co.vtag(version)}_{period}_{ph[:8]}", "params": params,
        "decision": "архитектор 2026-10-08, п. 4 (docs/DNA_v3_interview.md): два класса эпизодов SO₂, порог 18 не менять",
        "definition": {
            "stable": ("ярус источника «каталог»; объект (source_type не unattributed и не city) или подтверждённый "
                       "сосед (attribution_basis adjacent_field); artefact_flags пуст; поле не в скоплениях "
                       "регионального смещения SO₂"),
            "problematic": "всё остальное; причины перечислены все",
            "reasons": {c: reason_ru(c) for c in REASON_ORDER},
            "event": "событие устойчиво, если устойчива хоть одна его запись; консервативно: все записи",
            "reference": ("записи внешнего эталона (Норильск, ярус external_reference) вне квоты и вне классов: статус "
                          "reference, класс не применяется (решение архитектора 2026-10-10, п. 1); причины источника "
                          "у них справочно (reasons_not_applied)"),
        },
        "catalogs": {g: {"run_id": data[g]["config"].get("run_id"), "rule": data[g]["config"].get("rule"),
                         # ярусы приёмки каталога (правило сборки tiers-2026-10-11); без ярусов None
                         "z_reliable": (data[g]["config"].get("acceptance") or {}).get("z_reliable"),
                         "z_candidate": (data[g]["config"].get("acceptance") or {}).get("z_candidate"),
                         "params_hash": data[g]["config"].get("params_hash"),
                         "catalog_hash": data[g]["config"].get("catalog_hash"),
                         "clusters": data[g]["clusters"]["names"], "clusters_fields": len(data[g]["clusters"]["fields"]),
                         "negatives_note": data[g]["negatives_note"]} for g in gases},
        "gases": res_g,
        "proposal": PROPOSAL,
        "inputs": inp,
        "disclaimer": ("Класс описывает надёжность источника эпизода (ярус, атрибуция, флаги, региональное смещение), "
                       "а не подтверждение события; d_sum_mol и z не оценка выброса (CLAUDE.md §3.1)."),
    }


PROPOSAL = [
    "Поля записи (в конец порядка полей, чтобы прежние столбцы CSV не сдвигались): `episode_class` (`stable` / "
    "`problematic`; у записей эталона `reference`, класс не применяется) и `episode_class_reasons` (список кодов "
    "причин в порядке этого отчёта; в CSV через `;`, у устойчивых и у эталона пусто); подписи полей в `FIELD_UNITS`.",
    "Функции классов (`source_reasons`, `classify`, `negative_twins`) импортируются сборкой из "
    "`episodes_classes.py`, а не копируются: одно определение на сборку и этот отчёт. Вызов после обогащения и "
    "склейки событий, когда у сборки есть отрицательные записи (`nulls[\"rows\"]`) и окна полей "
    "(`data[\"wins\"]`); признак двойника ставится по тем же окнам, по которым склеиваются отрицательные события.",
    "Отрицательные записи получают тот же класс без признака двойника; в `config.events` пишутся события, события в "
    "квоте и отрицательные события по классам, в сводке сборки (`episodes_summary`) таблица по классам рядом с "
    "таблицей «по типам источников».",
    "Происхождение: в `config` версия критерия (`episode_class_criterion`), имя и sha256 файла скоплений и проверка "
    "его подписи полей (`stamp.sources_hash`), sha256 файла источников, по которому взяты ярус, тип, основание "
    "атрибуции и флаги (правило атрибуции и подписи реестра входят в `catalog_hash` с 2026-10-10). Класс входит в "
    "хэш выхода, а не в `params_hash` "
    "слоёв: отбор, квота и Z от него не зависят.",
    "Класс зависит от версии флагов: аэрозольный флаг по доле активных месяцев (решение 2026-10-07, п. 4) "
    "применяется после цепочки эпизодов, поэтому классы считаются заново после перефлаговки; тест сборки сверяет "
    "классы записей с этим отчётом на одном каталоге (шов двух потребителей определения).",
]


# ---------------------------------------------------------------- отчёт

def show_path(path: Path) -> str:
    """Путь для отчёта: от `docs/` (данные в основном checkout), иначе относительно корня репозитория."""
    p = Path(path).resolve().as_posix()
    i = p.find("/docs/")
    return p[i + 1:] if i >= 0 else co.rel(path)


def q_ru(v: bool | None) -> str:
    return "не опр." if v is None else ("да" if v else "нет")


def summary_rows(gres: dict) -> list[list]:
    s = gres["summary"]
    rows = []
    for cls in (STABLE, PROBLEM):
        b = s["source"][cls]
        neg = (f"{b.get('negative_events')} ({b.get('negative_events_quota')})"
               if s["negatives_checked"] else "не проверено")
        rows.append([CLASS_RU[cls], b["records"], b["events"], b["events_conservative"], b["events_quota"],
                     b["events_not_quota"], b["events_quota_undetermined"], neg])
    tot = {k: sum(s["source"][c][k] for c in (STABLE, PROBLEM))
           for k in ("records", "events", "events_quota", "events_not_quota", "events_quota_undetermined")}
    ev_cons = sum(s["source"][c]["events_conservative"] for c in (STABLE, PROBLEM))
    neg_tot = (f"{sum(s['source'][c].get('negative_events', 0) for c in (STABLE, PROBLEM))} "
               f"({sum(s['source'][c].get('negative_events_quota', 0) for c in (STABLE, PROBLEM))})"
               if s["negatives_checked"] else "не проверено")
    rows.append(["всего", tot["records"], tot["events"], ev_cons, tot["events_quota"], tot["events_not_quota"],
                 tot["events_quota_undetermined"], neg_tot])
    ref = s["reference"][REFERENCE]
    if ref["records"]:
        rows.append(["Норильск: эталон, вне квоты, класс не применяется", ref["records"], ref["events"], "",
                     "", "", "", ""])
    return rows


def render_md(res: dict, command: str) -> str:
    L = [f"# Классы эпизодов {res['algorithm_version']}: устойчивый и проблемный, {res['period']}", ""]
    L.append(f"**Дата:** {res['run_date']}. **Критерий:** `{res['criterion']}`. **run_id:** `{res['run_id']}`. "
             f"**params_hash:** `{res['params_hash'][:8]}`, config_id `{res['config_id']}`, слои {res['algorithm_version']}. "
             f"**Сценарий:** `{command}` (без GEE и сети).")
    L.append("")
    L.append(f"**Решение** {res['decision']}. Определение классов предложено исполнителем, одно на оба газа; NO₂ "
             "справочно.")
    for g, c in res["catalogs"].items():
        L.append(f"**{GAS_RU[g]}:** каталог эпизодов `{c['run_id']}`, правило `{c['rule']}`"
                 + (f"; скопления регионального смещения: {'; '.join(c['clusters'].values())} (полей: {c['clusters_fields']})"
                    if c["clusters"] else "") + ".")
    L.append("")
    L += ["## 1. Определение", ""]
    L.append(f"- **Устойчивый:** {res['definition']['stable']}.")
    L.append(f"- **Проблемный:** {res['definition']['problematic']}: "
             + ", ".join(res["definition"]["reasons"].values()) + ".")
    L.append("- **Отрицательный двойник:** запись нулевого контроля (то же правило на отрицательных двойниках мер) на "
             "том же пролёте, окно поля которой пересекается с окном поля эпизода, как при склейке отрицательных "
             "событий сборки; отрицательные записи читаются из отчёта сборки `episodes_{gas}_{period}.md`.")
    L.append(f"- **Событие:** {res['definition']['event']}. Квота события как в сборке (в квоте, только если в квоте "
             "все записи).")
    L.append(f"- **Эталон:** {res['definition']['reference']}.")
    L.append("- Класс не меняет отбор, квоту и Z; это атрибут записи.")
    L.append("")
    L += ["## 2. Сводка по классам", ""]
    hdr = ["класс", "записей", "событий", "событий (консерв.)", "событий в квоте", "вне квоты", "квота не опр.",
           "отрицательных событий (в квоте)"]
    for g, gres in res["gases"].items():
        L.append(f"**{GAS_RU[g]}**" + (" (справочно)" if g == "NO2" else "") + ":")
        L.append("")
        L += co.md_table(hdr, summary_rows(gres))
        L.append("")
        bt = gres.get("by_acceptance_tier")
        if bt:
            c = res["catalogs"][g]
            L.append(f"По ярусам приёмки (правило сборки `tiers-2026-10-11`, поле `acceptance_tier`; надёжные при Z "
                     f"{co.fnum(c.get('z_reliable'), 0)}, кандидаты при Z {co.fnum(c.get('z_candidate'), 0)}; событие "
                     "относится к ярусу «надёжные», если в нём есть надёжная запись, и входит в ярус всеми записями):")
            L.append("")
            trows = []
            for t in TIERS_ACC:
                trows += [[TIER_ACC_RU[t]] + row for row in summary_rows({"summary": bt[t]})]
            L += co.md_table(["ярус приёмки"] + hdr, trows)
            L.append("")
        note = res["catalogs"][g]["negatives_note"]
        if note:
            L.append(f"Отрицательные записи: {note}.")
            L.append("")
        rs = gres["summary"]["reasons"]
        if rs:
            L.append("Причины у проблемных записей (у записи может быть несколько): "
                     + ", ".join(f"{reason_ru(k)} {v}" for k, v in rs.items()) + ".")
        fc = gres["fields_by_class"]
        L.append(f"Полей каталога (без полей внешнего эталона) по тому же определению: устойчивых {fc['устойчивый']}, "
                 f"проблемных {fc['проблемный']}.")
        if gres["negatives"] is not None:
            tw = sum(1 for r in gres["records"] if r["negative_twins"])
            same = sorted({e for n in gres["negatives"] for e in n["positives_same_overpass"]})
            L.append(f"Отрицательный двойник в том же пролёте с пересекающимся окном: у {tw} записей; эпизодов на пролётах "
                     f"отрицательных записей при любом расстоянии окон: {len(same)}"
                     + (f" ({', '.join(same)})" if same else "") + ".")
        if gres["stable_probable"]:
            L.append(f"Устойчивые записи у полей с уровнем уверенности «вероятный» (в определение уровень не входит): "
                     + ", ".join(gres["stable_probable"]) + ".")
        else:
            L.append("Все устойчивые записи у полей с уровнем уверенности «уверенный» (в определение уровень не входит).")
        L.append("")
    L += ["## 3. Эпизоды SO₂ по классам", ""]
    if "SO2" in res["gases"]:
        L += records_table(res["gases"]["SO2"]["records"])
        L.append("")
        negs = res["gases"]["SO2"]["negatives"]
        if negs:
            L.append("Отрицательные записи SO₂ (нулевой контроль) по классам:")
            L.append("")
            L += co.md_table(["дата", "поле", "событие", "z", "в квоте", "ярус приёмки", "класс", "причины"],
                             [[n["date"], f"{n['source_id']} ({n['source_name']})", n["event_id"], co.fnum(n["z"], 2),
                               q_ru(n["in_quota"]), TIER_ACC_RU.get(n.get("acceptance_tier") or "", "нет"),
                               n["class_ru"], ", ".join(n["reasons_ru"]) or "нет"] for n in negs])
            L.append("")
    if "NO2" in res["gases"]:
        L += ["## 4. NO₂ справочно", ""]
        recs = res["gases"]["NO2"]["records"]
        st = [r for r in recs if r["class"] == STABLE]
        L.append(f"Записей {len(recs)}, устойчивых {len(st)}. Устойчивые записи NO₂ по полям:")
        L.append("")
        per = defaultdict(list)
        for r in st:
            per[(r["source_id"], r["source_name"], r["source_type_ru"] or r["source_type"])].append(r)
        L += co.md_table(["поле", "объект", "тип", "записей", "в квоте", "даты"],
                         [[k[0], k[1], k[2], len(v), sum(1 for r in v if r["in_quota"] is True),
                           ", ".join(r["date"] for r in v)] for k, v in sorted(per.items())])
        L.append("")
        negs = res["gases"]["NO2"]["negatives"]
        if negs:
            L.append("Отрицательные записи NO₂ по классам: " + "; ".join(
                f"{n['date']} {n['source_id']} {n['class_ru']}" + (f" ({', '.join(n['reasons_ru'])})" if n["reasons"] else "")
                for n in negs) + ".")
            L.append("")
    L += ["## 5. Предложение: класс в записях каталога эпизодов при следующей сборке", ""]
    L += [f"{i}. {t}" for i, t in enumerate(res["proposal"], 1)]
    L.append("")
    L.append("`episodes_build.py` в этом изменении не правится.")
    L.append("")
    L += ["## 6. Происхождение", ""]
    L += co.md_table(["роль", "газ", "файл", "sha256"],
                     [[x["role"], x["gas"] or "", f"`{x['path']}`", x["sha256"][:12]] for x in res["inputs"]])
    L.append("")
    L.append(f"params_hash `{res['params_hash']}`. {res['disclaimer']}")
    L.append("")
    return "\n".join(co.clean(x) for x in L)


def records_table(recs: list[dict]) -> list[str]:
    rows = []
    for r in recs:
        rows.append([r["date"], r["event_id"] or "", f"{r['source_id']}", r["source_name"] or "",
                     "каталог" if r["source_tier"] == "catalogue" else "кандидат",
                     r["source_type_ru"] or r["source_type"] or "", r["attribution_basis"] or "",
                     ", ".join(FLAG_RU.get(f, f) for f in r["artefact_flags"]) or "нет",
                     co.fnum(r["z_rule"], 1), "Норильск" if r["tier"] == REFERENCE_TIER else q_ru(r["in_quota"]),
                     TIER_ACC_RU.get(r.get("acceptance_tier") or "", "нет"),
                     f"**{r['class_ru']}**",
                     (f"не применяются (справочно: {', '.join(r['reasons_not_applied_ru']) or 'нет'})"
                      if r["class"] == REFERENCE else ", ".join(r["reasons_ru"]) or "нет")])
    return co.md_table(["дата", "событие", "поле", "объект", "ярус поля", "тип", "основание атрибуции", "флаги", "z",
                        "в квоте", "ярус приёмки", "класс", "причины"], rows)


def write_outputs(res: dict, out_dir: Path, command: str) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    md = render_md(res, command)
    js = json.dumps(co.clean({**res, "command": command}), ensure_ascii=False, indent=1)
    for text in (md, js):
        if any(dash in text for dash in co.DASHES):
            raise RuntimeError("в выходе осталось длинное или среднее тире")
    stem = f"episodes_{co.vtag(res['algorithm_version'])}_classes"
    md_path, js_path = out_dir / f"{stem}.md", out_dir / f"{stem}.json"
    md_path.write_text(md, encoding="utf-8")
    js_path.write_text(js + "\n", encoding="utf-8")
    return md_path, js_path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Классы эпизодов: устойчивый и проблемный")
    ap.add_argument("--episodes-dir", type=Path, default=v3lib.episodes_dir(v3lib.ALGORITHM_VERSION))
    ap.add_argument("--catalog-dir", type=Path, default=v3lib.catalog_dir(v3lib.ALGORITHM_VERSION))
    ap.add_argument("--clusters", type=Path, default=None,
                    help="скопления SO₂ (по умолчанию {catalog-dir}/so2_clusters_review.json)")
    ap.add_argument("--period", default=PERIOD)
    ap.add_argument("--out-dir", type=Path, default=_REPO_ROOT / "docs" / "v3")
    ap.add_argument("--dry", action="store_true", help="посчитать и напечатать, файлы не писать")
    args = ap.parse_args(argv)
    argv_used = sys.argv[1:] if argv is None else argv
    command = "python src/py/v3/episodes_classes.py" + ("" if not argv_used else " " + " ".join(argv_used))
    clusters = args.clusters or Path(args.catalog_dir) / "so2_clusters_review.json"
    res = run(args.episodes_dir, args.catalog_dir, clusters, args.period)
    for g, gres in res["gases"].items():
        s = gres["summary"]["source"]
        print(f"{g}: " + "; ".join(f"{CLASS_RU[c]}: записей {s[c]['records']}, событий {s[c]['events']}, в квоте "
                                   f"{s[c]['events_quota']}, отрицательных событий {s[c].get('negative_events', 'не пров.')}"
                                   for c in (STABLE, PROBLEM)), flush=True)
        for t, bt in (gres.get("by_acceptance_tier") or {}).items():
            sb = bt["source"]
            print(f"  ярус {TIER_ACC_RU[t]}: " + "; ".join(f"{CLASS_RU[c]} событий {sb[c]['events']} (в квоте "
                                                          f"{sb[c]['events_quota']})" for c in (STABLE, PROBLEM)),
                  flush=True)
    if args.dry:
        return 0
    md_path, js_path = write_outputs(res, args.out_dir, command)
    print(f"записано: {co.rel(md_path)}, {co.rel(js_path)}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
