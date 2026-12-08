# Reproducing the results of the NO₂/SO₂ part

[Русская версия](REPRODUCE.ru.md) · [About this part](README.en.md) · [Methodology](METHODS.en.md)

The catalogue, series and episodes are published ready to use; nothing needs to be run to work with them. Sections 2 and 3 describe how to verify the package and recompute the tables from its files; section 4 describes recomputation with Google Earth Engine and its limits.

---

## 1. Working with the published files

No installation is needed.

| File | Format | Open with |
|---|---|---|
| [`data/catalog/catalog_{NO2,SO2}_2019-2025.csv`](data/catalog/) | table, one record per row | any spreadsheet, pandas, R |
| [`data/catalog/sources_{NO2,SO2}_2019-2025.geojson`](data/catalog/) | cluster and sector polygons (WGS 84), configuration in the `config` member | QGIS, geopandas |
| [`data/series/monthly_{NO2,SO2}_2019-2025.csv`](data/series/) | record × month | any spreadsheet, pandas |
| [`data/episodes/episodes_{NO2,SO2}_2019-2025.csv`](data/episodes/), `.geojson` | one episode record per row; group points in GeoJSON | the same |

Column descriptions: [data dictionary](data/DATA_DICTIONARY.en.md). The paper's tables and the supplementary tables: [`data/tables/`](data/tables/README.en.md).

```python
import pandas as pd

cat = pd.read_csv("data/catalog/catalog_NO2_2019-2025.csv")
fields = cat[cat.level == "field"]                       # 243 clusters; the 30 sectors are dropped
member = pd.read_csv("data/checks/plain_membership_v350.csv")
plain_ids = member[(member.gas == "NO2") & (member.class_article == "plain")].id
plain = fields[fields.id.isin(plain_ids)]                # 151 plain clusters
print(plain.tier.value_counts())                         # catalogue 88 (main), candidate 63 (small)

ser = pd.read_csv("data/series/monthly_NO2_2019-2025.csv")
f001 = ser[(ser.id == "NO2-F001") & (ser.observed)]      # observed months of cluster NO2-F001
print(f001[["year", "month", "exc", "z", "bg", "bg_mad"]].head())
```

The plain clusters are selected by the membership table (at least one third of the cluster area inside the plain with the Ob Bay and Taz Bay water area, [METHODS, section 1.1](METHODS.en.md)); the catalogue property `position` describes the centroid location. Column, background and spread values in the files are in µmol/m². A month without observations is stored as a row with `observed = False` and empty enhancement values, not as zero.

---

## 2. Package verification

Python 3.10 or newer is needed; no third-party packages, network or Earth Engine are used.

```
python no2-so2/code/py/supplement/verify_no2_so2.py
```

(from the repository root; the script can be run from any directory). The checks are:

1. sha256 of the data files against the values recorded in the paper's number registry, and the link between the catalogue and the null control report (sha256 in the GeoJSON header);
2. the numbers of the paper's number registry for the whole computation domain (methods, validation, supplementary tables) recomputed from the files themselves: catalogue composition, attribution types and bases, series coverage, episodes and their tiers, comparison with external catalogues;
3. the file of Tables 1 and S9 (five columns: clusters of the plain and the whole computation domain): the plain columns against the report [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json) and against a recount from the GeoJSON and the membership table, the whole-domain columns and Tables S1-S8 against the values of the paper's number registry, all against `tables_provenance.json`; the CSV export of the catalogue against the GeoJSON;
4. sha256 of the code against [`code/MANIFEST.json`](code/MANIFEST.json) and against the script sha256 values recorded in the check reports;
5. the full sha256 of the frozen inputs (catalogue, series, episodes, plain outline, comparison report) and the review figures from `data/checks/review_checks_v350.json` and `data/checks/reference_chance_v350.json`;
6. the paper's numbers for clusters of the plain (Results and Table 1): the only reference is the report [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json), and the code holds no plain numbers. Recomputed from the catalogue, series, episode and appeared-cluster files and compared with the report: the number of clusters and sectors, size and confidence, cells and area, the largest cluster, attribution types and bases, flags, active years, series coverage, the active season by year, appeared and disappeared clusters, episode events and records by tier, the interference-free sample, nearby fires, medians of the normalised value. Gas pairs and their chance expectation are checked for consistency with the recount and with `co_occurrence_v350.json`, and the whole-domain L2 version steps against `product_break_check.json`. The plain clusters are taken from the membership table [`data/checks/plain_membership_v350.csv`](data/checks/plain_membership_v350.csv). Also checked: the rule assigning clusters to the plain (the report's `scope` member), the sha256 of the report inputs against the package files and the provenance hashes against the catalogue;
7. the membership table and the null control under the area-share assignment. Area shares cannot be recomputed without geometry packages, so consistency is checked: CSV against JSON over all rows and columns; every catalogue cluster in exactly one row, with position, size, type, cells, area and flags as in the catalogue; the cluster class against the rule (at least one third of the area with the bay, otherwise the catalogue class); the summary (plain clusters by gas, added and excluded clusters, clusters crossing the boundary, sensitivity to the share threshold) against a recount from the rows; the rule and the added clusters in the plain report against the table; the bay outline against the rule (area, radius, window, seed point). From the report [`data/checks/plain_null_control_v350.json`](data/checks/plain_null_control_v350.json): provenance and thresholds against the catalogue, raster sha256 and centroid-based cluster counts against the final control of the catalogue, positive cluster counts by area share against the membership table, ratios and 95% intervals (Garwood, recomputed without SciPy) against the cluster counts, the centroid-based threshold grid against the sweep in `null_control_*_2019-2025.json`, and the threshold choice by the 5% rule (`same_threshold_choice`);
8. the figures in [`figures/`](figures/) against [`figures/figures_provenance.json`](figures/figures_provenance.json): sha256 of the PNG and SVG files, the scripts and the inputs present in the package (an input stored in the package with CRLF is compared with its LF bytes); the map base layers are not part of the package, and the check lists them separately.

Expected result: `336 из 336 проверок пройдены` (336 of 336 checks passed), exit code 0.

**Line endings.** Some data files were written by the pipeline with CRLF line endings, and their sha256 values recorded in the paper's number registry and in the reports refer to those bytes. The [`.gitattributes`](.gitattributes) file stops git from converting the data files, so a clone on any platform has the published bytes. Code and documents are stored with LF. Some reports recorded the sha256 of a script from its CRLF copy; check 4 accepts both variants and states which one matched.

---

## 3. Recomputing the tables and CSV from the package files

No Earth Engine or third-party packages are needed. From the `no2-so2/` directory:

```
python code/py/supplement/export_catalog_v3.py
python code/py/supplement/build_tables_v3.py
```

The first script exports the catalogue GeoJSON to `data/catalog/catalog_*.csv` (properties without geometry, lists and dictionaries as JSON strings). The second builds the file of Tables 1 and S9 and Tables S1-S5, S7 and S8 from the files in `data/catalog/`, `data/episodes/` and `data/checks/` and writes `tables_provenance.json` with the sha256 of the inputs and outputs. Table S6 is built only when the sample is given with the `--s-vs-mad` option; the sample is not part of the package, and without the option the published `tableS6_s_vs_mad.csv` is kept. A rerun produces the same bytes as in the package, which the verification in section 2 confirms.

**Assignment to the plain and numbers for the plain clusters.** The script [`code/py/v3/plain_membership_v350.py`](code/py/v3/plain_membership_v350.py) builds the table assigning clusters to the plain and the Ob Bay and Taz Bay water outline ([METHODS, section 1.1](METHODS.en.md)); the script [`code/py/v3/plain_only_v350.py`](code/py/v3/plain_only_v350.py) repeats the counters of the paper's number registry on the clusters assigned to the plain by this table. Earth Engine is not needed; the scripts need numpy, shapely and pyproj from [`code/requirements.txt`](code/requirements.txt) and the working directory of section 4.2 with the finished catalogue, series, episode and report files. They take no arguments and are run from the root of the working directory, the membership table first:

```
python src/py/v3/plain_membership_v350.py
python src/py/v3/plain_only_v350.py
```

Inputs of the membership table: `docs/v3/catalog_v350/sources_*.geojson` and the plain outline `supplement/data/zapsib_boundary.geojson`; outputs `plain_membership_v350.json`, `.csv`, `.md` and `plain_ob_bay_water_v350.geojson` in `docs/v3/catalog_v350/` (in the package: [`data/checks/`](data/checks/)). Inputs of the plain numbers: `docs/v3/catalog_v350/` (`sources_*.geojson`, `monthly_*.csv`, `seasonal_cycle.json`, `product_break_check.json`, `co_occurrence_v350.json`, `appear_disappear_v350.json`, `review_checks_v350.json`, `plain_membership_v350.json`), `docs/v3/episodes_v350/episodes_*.{csv,geojson}`, `docs/v3/l2_processor_versions.json` and the plain outline; the output `plain_only_v350.md` and `.json` is written to `docs/v3/catalog_v350/` (in the package: [`data/checks/plain_only_v350.md`](data/checks/plain_only_v350.md) and [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json)). Before writing, `plain_only_v350.py` repeats the same counters on all catalogue clusters and compares them with the finished reports `seasonal_cycle.json`, `product_break_check.json`, `co_occurrence_v350.json` and `review_checks_v350.json`; if they disagree, it stops and writes nothing. A rerun on the package files gives the same reports except for the run date (the `date` member of the JSON and the date in the md text).

**Figures of the paper.** The figures in [`figures/`](figures/) are built by [`code/py/v3/fig_v3_2_sources_map.py`](code/py/v3/fig_v3_2_sources_map.py) (Fig. 1), [`fig_v3_3_seasonal.py`](code/py/v3/fig_v3_3_seasonal.py) (Fig. 2), [`fig_v3_4_episodes_map.py`](code/py/v3/fig_v3_4_episodes_map.py) (Fig. 3) and [`fig_v3_5_reference.py`](code/py/v3/fig_v3_5_reference.py) (Fig. 4) with the shared module [`fig_v3_common.py`](code/py/v3/fig_v3_common.py); they need matplotlib, pandas, geopandas and pyproj from [`code/requirements.txt`](code/requirements.txt) and the DejaVu Sans font. From the root of the working directory (section 4.2):

```
python src/py/v3/fig_v3_2_sources_map.py
python src/py/v3/fig_v3_3_seasonal.py
python src/py/v3/fig_v3_4_episodes_map.py
python src/py/v3/fig_v3_5_reference.py
```

The scripts read the package data at `supplement/no2-so2/data/`, the membership table, the bay outline, the plain report and `seasonal_cycle.json` from `docs/v3/catalog_v350/`, the plain outline from `supplement/data/`, and the maps (Figs. 1 and 3) also the base layers `data/map_layers/admin1.geojson` and `rivers.geojson` (GAUL 2015 administrative units and HydroSHEDS rivers), which are not part of the package (section 4.4). The figures are written to `article/v3_paper/figures/`, where `figures_provenance.json` is updated: the figure number in the paper (`paper_figure`) and the file number (`figure`), the command, the Python and matplotlib versions, the sha256 of the script and the inputs (in a git repository from the committed bytes, otherwise from the working copy, marked `not_from_git_head`), the sha256 of the outputs and the checks of the numbers in the figure against control values (`checks`). Figs. 2 and 4 can be built from the package alone.

---

## 4. Recomputation with Google Earth Engine

### 4.1. Requirements

| Requirement | Note |
|---|---|
| A Google Earth Engine account and a Google Cloud project with the Earth Engine API enabled | free for research use once the application is approved |
| Python 3.12 and the packages from [`code/requirements.txt`](code/requirements.txt) | `pip install -r no2-so2/code/requirements.txt` |
| Authentication | `earthengine authenticate` |

The scripts call `ee.Initialize(project="nodal-thunder-481307-u1")` and write assets under `projects/nodal-thunder-481307-u1/assets/RuPlumeScan/`. For your own run, replace the project ID with yours in the `ee.Initialize` calls and in the `PID` constant of `v3lib.py`. The public assets of the author's project (section "Layers in Google Earth Engine" in the [README](README.en.md)) can be read from any project by their full path.

### 4.2. Working directory

The scripts locate their inputs relative to the root of the working directory (`src/py/v3/` two levels below the root). Assemble it from both parts of the repository:

| Path in the working directory | Source |
|---|---|
| `src/py/v3/` | [`code/py/v3/`](code/py/v3/) of this part |
| `src/py/rca/` | [`../code/py/rca/`](../code/py/rca/) of the methane part (module `detection_ch4`: annulus weight matrix and the 1.4826 factor) |
| `supplement/data/zapsib_boundary.geojson` | [`../data/zapsib_boundary.geojson`](../data/zapsib_boundary.geojson) |
| `docs/v3/catalog_v350/` | catalogue directory of version 3.5.0: persistence rasters, the catalogue, series and reports are written to and read from here; for steps that start from the finished catalogue, copy `data/catalog/sources_*.geojson`, `data/series/monthly_*.csv`, `data/checks/*.json` and `data/checks/plain_ob_bay_water_v350.geojson` here |
| `docs/v3/episodes_v350/` | episode directory of version 3.5.0; for steps that start from the finished episodes, copy `data/episodes/*` here |
| `supplement/no2-so2/data/` | [`data/`](data/) of this part; read by the figure scripts |
| `data/map_layers/` | base layers for the maps of Figs. 1 and 3 (`admin1.geojson`, `rivers.geojson`); not part of the package |
| `docs/v3/l2_processor_versions.json` | [`data/checks/l2_processor_versions.json`](data/checks/l2_processor_versions.json): L2 processor versions by month; read by `mark_product_versions.py`, `product_break_check.py` and `plain_only_v350.py` |

The commands below are run from the root of the working directory.

### 4.3. What can be reproduced from open data

**Persistence rasters.** The assets `app_v350/pers_{NO2,SO2}_2019-2025` and `..._neg` match, cell for cell, the rasters from which the catalogue was built (seven bands: `wmax`, `z_med`, `n_obs`, `n_active_2`, `n_active_3`, `n_active_4`, `clean`). To get them as files, export the asset to GeoTIFF on the same grid: `crs = EPSG:6931`, `crsTransform = [2750, 0, 1435500, 0, -2750, 572000]`, 1139 × 1039 cells. Save the file as `docs/v3/catalog_v350/pers_{gas}_2019-2025.tif` (the sign-inverted raster with the `_neg` suffix) and put a manifest `<name>.tif.manifest.json` next to it, for example for NO₂:

```json
{"layers_version": "3.5.0", "gas": "NO2", "years": [2019, 2025],
 "params_hash": "a1adbc8364dbb99ed261d56ac7c5fe7051234c5aefff335344f3fc5d0b92daaa",
 "config_id": "v3-default", "algorithm_version": "3.5.0", "negate": false,
 "mode": "yearly", "min_years": 2, "build_date": "2026-10-06"}
```

(for SO₂ the `params_hash` is `572a18faa81e698e2ff8555845fd4dd4b06a5e08b1aa86bffd9c6b0262a6a754`; for the sign-inverted raster `"negate": true`). With these files the following run without Earth Engine:

| Step | Command | Result |
|---|---|---|
| null control, z_min sweep | `python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025` | Table S8 |
| final threshold check | `python src/py/v3/null_control_position.py --gas NO2 --years 2019-2025 --check` | `null_control_*_check.json` |
| sensitivity package | `python src/py/v3/sensitivity_v350.py --gases NO2,SO2` | Tables S3, S4 |
| spot checks from the review | `python src/py/v3/review_checks_v350.py` | `review_checks_v350.json`; needs the persistence rasters `pers_*` (section above) and the reports `null_control_*_check.json` |
| chance level of matches with external catalogues | `python src/py/v3/reference_chance_v350.py` | `reference_chance_v350.json`; at zero shift the count must equal `reference_comparison.json` |
| null control under the area-share assignment | `python src/py/v3/plain_null_control_v350.py --lower-grid` | `plain_null_control_v350.json` and `.md`; also needs `null_control_*_check.json` and the membership table `plain_membership_v350.json` |
| comparison with external catalogues | `python src/py/v3/compare_reference_catalogs.py --period 2019-2025 --radii 25,50` | Table S1; the external catalogue files are downloaded to `data/refs/`: the supplement to the paper for Beirle et al., the file `Catalogue_SO2_2025.xls` from so2.gsfc.nasa.gov for Fioletov et al.; no registration is needed |

**Monthly layers.** The collections `monthly_{NO2,SO2}_v350` are open. They are the input for the persistence rasters (`catalog_build.py --steps pers`, with `--negate` for the sign-inverted raster), the monthly series of the records (`--steps monthly`) and the synthetic experiment:

```
python src/py/v3/synthetic_injection.py --gas NO2 --years 2021-2022 --amplitudes 0,3,6,12,24
python src/py/v3/synthetic_injection.py --gas SO2 --years 2021-2022 --amplitudes 0,80,160,320,640,1280
```

**L2 processor versions.** The monthly table of L2 processor versions is built by `python src/py/v3/l2_processor_versions.py` from the granule metadata of the open collections `COPERNICUS/S5P/OFFL/L3_NO2` and `L3_SO2` (read-only, no assets are created). The finished table is [`data/checks/l2_processor_versions.json`](data/checks/l2_processor_versions.json); from it `mark_product_versions.py` sets the series column `l2_processor` and the `product_break` member of the SO₂ catalogue.

### 4.4. What needs closed inputs

The following inputs are not part of the package, so the corresponding steps cannot be repeated from the package alone. Their results are recorded in the catalogue files.

| Input | Where it is needed | Where the result is visible |
|---|---|---|
| clean cell mask `industrial/clean_mask_v35` and the methane line registry `industrial/source_points` | monthly layer computation (`export_monthly.py`), the `clean` band of the persistence rasters | the monthly layers and persistence rasters are open in Earth Engine |
| attribution facility registry (`docs/v3/registry/`) | `attribute.py` | catalogue properties `objects`, `source_type`, `attribution_basis` |
| list of SO₂ regional bias areas | `flag_artefacts.py` | the `regional_bias` flag |
| monthly median levels for episodes (`episodes_v350/vm_*`) and the enrichment cache | `episodes_export.py`, `episodes_build.py` | episode files |
| sample for Table S6 | `s_vs_mad_sample.py` | `tableS6_s_vs_mad.csv` |
| map base layers `data/map_layers/admin1.geojson` and `rivers.geojson` (GAUL 2015 administrative units and HydroSHEDS rivers) | `fig_v3_2_sources_map.py`, `fig_v3_4_episodes_map.py` | Figs. 1 and 3 in `figures/` |

The summary numbers of the paper were collected by `article_numbers_v350.py` from the catalogue, the episodes and intermediate reports; of these, the comparison of catalogue versions is not part of the package, while the reports on the seasonal cycle, the product version change, gas pairs and appeared clusters are in `data/checks/`, because the numbers for the plain rest on them. The verification in section 2 recomputes the numbers the text relies on from the package files.

### 4.5. Full chain

For completeness, this is how the layers, catalogue and episodes were built with all inputs available.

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

`run_catalog_chain.py` runs, in order: persistence raster, segmentation, series, attribution, artefact flags, product version marking, figure and null control; each step writes its log to `docs/v3/chain_{gas}_{period}.log`. The episode parameters (rule, normalization, minimum of 8 rows, window coverage of 0.5, group level of 4, interference-free sample flags `aerosol_group` and `fire_near`) are recorded in the `config` member of the episode files. The shortened SO₂ series check (Table S5) is run by `shortening_control_so2.py`.

### 4.6. What to expect from a recomputation

- Rerunning the chain from the saved monthly layers to the catalogue with the same code reproduced the catalogue bit for bit, except for the date attributes and the hashes derived from them (`run_date`, `run_id`).
- Recomputed monthly layers may differ from the published collections in individual cells. In the synthetic experiment the layers were recomputed without export, and their z without the added signal differed from the z of the published layers by more than 10⁻⁵ in 20.8% of the (cell, month) pairs for NO₂ and 22.4% for SO₂ (largest difference 3.40 and 3.26; the signal recovery was the same, [METHODS, section 11](METHODS.en.md)). The Earth Engine median reducer (`ee.Reducer.median`) returns a histogram approximation for samples larger than 101 values, and M and S of the layers are computed with it. Bit-for-bit reproducibility therefore holds from the saved monthly layers: to compare with the catalogue, use the published collections and persistence rasters.
- The parameter hash (`params_hash`) depends on the layer configuration; with an unchanged configuration it matches the published one.
