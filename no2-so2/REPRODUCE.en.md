# Reproducing the results of the NO₂/SO₂ part

[Русская версия](REPRODUCE.ru.md) · [About this part](README.en.md) · [Methodology](METHODS.en.md)

The catalogue, series and episodes are published ready to use; nothing needs to be run to work with them. Sections 2 and 3 describe how to verify the package and recompute the tables from its files; section 4 describes recomputation with Google Earth Engine and its limits.

---

## 1. Working with the published files

No installation is needed.

| File | Format | Open with |
|---|---|---|
| [`data/catalog/catalog_{NO2,SO2}_2019-2025.csv`](data/catalog/) | table, one record per row | any spreadsheet, pandas, R |
| [`data/catalog/sources_{NO2,SO2}_2019-2025.geojson`](data/catalog/) | cluster and subcore polygons (WGS 84), configuration in the `config` member | QGIS, geopandas |
| [`data/series/monthly_{NO2,SO2}_2019-2025.csv`](data/series/) | record × month | any spreadsheet, pandas |
| [`data/episodes/episodes_{NO2,SO2}_2019-2025.csv`](data/episodes/), `.geojson` | one episode record per row; group points in GeoJSON | the same |

Column descriptions: [data dictionary](data/DATA_DICTIONARY.en.md). The paper's tables and the supplementary tables: [`data/tables/`](data/tables/README.en.md).

```python
import pandas as pd

cat = pd.read_csv("data/catalog/catalog_NO2_2019-2025.csv")
fields = cat[cat.level == "field"]                       # 243 clusters; the 30 subcores are dropped
plain = fields[fields.position == "inside_region"]       # 137 clusters within the plain
print(plain.tier.value_counts())                         # catalogue 84 (main), candidate 53 (small)

ser = pd.read_csv("data/series/monthly_NO2_2019-2025.csv")
f001 = ser[(ser.id == "NO2-F001") & (ser.observed)]      # observed months of cluster NO2-F001
print(f001[["year", "month", "exc", "z", "bg", "bg_mad"]].head())
```

Column, background and spread values in the files are in µmol/m². A month without observations is stored as a row with `observed = False` and empty enhancement values, not as zero.

---

## 2. Package verification

Python 3.10 or newer is needed; no third-party packages, network or Earth Engine are used.

```
python no2-so2/code/py/supplement/verify_no2_so2.py
```

(from the repository root; the script can be run from any directory). The checks are:

1. sha256 of the data files against the values recorded in the paper's number registry, and the link between the catalogue and the null control report (sha256 in the GeoJSON header);
2. the numbers of sections 3 and 4 of the paper recomputed from the files themselves: catalogue composition, attribution types and bases, series coverage, episodes and their tiers, comparison with external catalogues;
3. Table 1 (five columns, every value against Table 1 of the manuscript) and Tables S1-S8 against the manuscript values and against `tables_provenance.json`; the CSV export of the catalogue against the GeoJSON;
4. sha256 of the code against [`code/MANIFEST.json`](code/MANIFEST.json) and against the script sha256 values recorded in the check reports;
5. the full sha256 of the frozen inputs (catalogue, series, episodes, plain outline, comparison report) and the review figures from `data/checks/review_checks_v350.json` and `data/checks/reference_chance_v350.json`.

Expected result: `170 из 170 проверок пройдены` (170 of 170 checks passed), exit code 0.

**Line endings.** Some data files were written by the pipeline with CRLF line endings, and their sha256 values in the paper refer to those bytes. The [`.gitattributes`](.gitattributes) file stops git from converting the data files, so a clone on any platform has the published bytes. Code and documents are stored with LF. Some reports recorded the sha256 of a script from its CRLF copy; check 4 accepts both variants and states which one matched.

---

## 3. Recomputing the tables and CSV from the package files

No Earth Engine or third-party packages are needed. From the `no2-so2/` directory:

```
python code/py/supplement/export_catalog_v3.py
python code/py/supplement/build_tables_v3.py
```

The first script exports the catalogue GeoJSON to `data/catalog/catalog_*.csv` (properties without geometry, lists and dictionaries as JSON strings). The second builds Table 1 and Tables S1-S5, S7 and S8 from the files in `data/catalog/`, `data/episodes/` and `data/checks/` and writes `tables_provenance.json` with the sha256 of the inputs and outputs. Table S6 is built only when the sample is given with the `--s-vs-mad` option; the sample is not part of the package, and without the option the published `tableS6_s_vs_mad.csv` is kept. A rerun produces the same bytes as in the package, which the verification in section 2 confirms.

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
| `docs/v3/catalog_v350/` | catalogue directory of version 3.5.0: persistence rasters, the catalogue, series and reports are written to and read from here; for steps that start from the finished catalogue, copy `data/catalog/sources_*.geojson` and `data/checks/*.json` here |
| `docs/v3/episodes_v350/` | episode directory of version 3.5.0 |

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
| comparison with external catalogues | `python src/py/v3/compare_reference_catalogs.py --period 2019-2025 --radii 25,50` | Table S1; the external catalogue files are downloaded to `data/refs/`: the supplement to the paper for Beirle et al., the file `Catalogue_SO2_2025.xls` from so2.gsfc.nasa.gov for Fioletov et al.; no registration is needed |

**Monthly layers.** The collections `monthly_{NO2,SO2}_v350` are open. They are the input for the persistence rasters (`catalog_build.py --steps pers`, with `--negate` for the sign-inverted raster), the monthly series of the records (`--steps monthly`) and the synthetic experiment:

```
python src/py/v3/synthetic_injection.py --gas NO2 --years 2021-2022 --amplitudes 0,3,6,12,24
python src/py/v3/synthetic_injection.py --gas SO2 --years 2021-2022 --amplitudes 0,80,160,320,640,1280
```

### 4.4. What needs closed inputs

The following inputs are not part of the package, so the corresponding steps cannot be repeated from the package alone. Their results are recorded in the catalogue files.

| Input | Where it is needed | Where the result is visible |
|---|---|---|
| clean cell mask `industrial/clean_mask_v35` and the methane line registry `industrial/source_points` | monthly layer computation (`export_monthly.py`), the `clean` band of the persistence rasters | the monthly layers and persistence rasters are open in Earth Engine |
| attribution facility registry (`docs/v3/registry/`) | `attribute.py` | catalogue properties `objects`, `source_type`, `attribution_basis` |
| list of SO₂ regional bias areas | `flag_artefacts.py` | the `regional_bias` flag |
| table of L2 processor versions from granule metadata | `mark_product_versions.py` | series column `l2_processor`, member `product_break` of the SO₂ catalogue |
| monthly median levels for episodes (`episodes_v350/vm_*`) and the enrichment cache | `episodes_export.py`, `episodes_build.py` | episode files |
| sample for Table S6 | `s_vs_mad_sample.py` | `tableS6_s_vs_mad.csv` |

The summary numbers of the paper were collected by `article_numbers_v350.py` from the catalogue, the episodes and intermediate reports; some of these reports (comparison of catalogue versions, seasonal cycle, product version check) are not part of the package. The verification in section 2 recomputes the numbers the text relies on from the package files.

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
