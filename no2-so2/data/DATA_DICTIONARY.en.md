# Data dictionary of the NO₂/SO₂ part

[Русская версия](DATA_DICTIONARY.ru.md) · [About this part](../README.en.md) · [Methodology](../METHODS.en.md)

The dictionary describes the catalogue (`catalog/`), the monthly series (`series/`) and the episodes (`episodes/`). The paper's tables and the supplementary tables are described in [`tables/README.en.md`](tables/README.en.md), the check reports and the table assigning clusters to the plain in section 4.

**General conventions.**

- Column, enhancement, background and background spread values are in µmol/m².
- Coordinates are in WGS 84 (EPSG:4326), degrees; computation grid: EPSG:6931, 2.75 km cell (7.5625 km²).
- In CSV, a missing value is an empty cell; booleans are written as `true`/`false` (catalogue) or `True`/`False` (series and episodes, as the pipeline wrote them). Lists and dictionaries in the catalogue CSV are written as JSON strings.
- Months without observations remain as series rows with `observed = False` and empty enhancement values; they are not filled with zeros.

**Names in the paper and codes in the files.** The paper revision of 2026-12-03 renamed several categories; the codes in the files did not change:

| Code in the files | Where | Name in the paper |
|---|---|---|
| `tier = catalogue` / `candidate` | catalogue | main cluster (8+ cells) / small cluster (4-7 cells) |
| `level = field` / `subcore` | catalogue, series | cluster / subcore (not counted as a cluster) |
| `in_quota = True` | episodes | in the interference-free sample (free of nearby fires and absorbing aerosol; "main sample" before the revision) |
| `acceptance_tier = reliable` / `candidate` | episodes | "reliable" tier / "candidates" tier (screening list for review) |
| `source_tier = catalogue` / `candidate` | episodes | size of the record's cluster: main / small |
| `status = near_threshold` | `checks/reference_comparison.json`, Table S1 | 1-3 cell group below the 4-cell minimum cluster size ("near threshold" before the revision) |
| a row of `monthly_{gas}_2019-2025.csv` | series | monthly cluster record |

In the episode files the column `tier` gives the record type (`source` or `external_reference`), not the cluster size.

---

## 1. Catalogue: `catalog/sources_{gas}_2019-2025.geojson` and `catalog/catalog_{gas}_2019-2025.csv`

The GeoJSON holds the record polygons (`features`), the full build configuration (member `config`: thresholds, confidence, flag and attribution rules, registry and boundary hashes, `catalog_hash` history) and the null control summary (member `null_check` with the sha256 of the report); the SO₂ file also has the member `product_break` (change of the L2 product version). The CSV holds the same properties without geometry, one row per record, and is built by the script `code/py/supplement/export_catalog_v3.py`.

**Records and the paper's numbers.** The catalogue stores clusters (`level = field`) and subcores (`level = subcore`). NO₂: 243 clusters and 30 subcores, 273 records in total; SO₂: 297 clusters and 11 subcores, 308 in total. The paper's numbers (243 and 297 clusters over the whole computation domain, of which 151 and 111 are on the plain) refer to clusters only; the results of the paper are given for the plain clusters selected by the membership table `checks/plain_membership_v350.csv` (section 4.1). The application layers and the monthly series hold all 273 and 308 records, so filter the records by `level = field` to compare with the paper.

### 1.1. Identification and position

| Property | Type | Description |
|---|---|---|
| `id` | string | record identifier: `NO2-F001` for a cluster, `NO2-F001-S01` for a subcore; clusters are numbered in decreasing order of cell count |
| `level` | string | `field` (cluster) or `subcore` |
| `parent` | string | for a subcore: `id` of its cluster; empty for a cluster |
| `gas` | string | `NO2` or `SO2` |
| `period` | string | `2019-2025` |
| `position` | string | centroid position: `inside_region` (the plain), `buffer` (300 km buffer), `external_reference` (Norilsk industrial district); the plain clusters of the paper are selected not by this property but by the membership table (section 4.1) |
| `lon`, `lat` | number | centroid of the record cells, degrees |
| `peak_lon`, `peak_lat` | number | centre of the cell with the largest wmax, degrees |

### 1.2. Size and persistence

The quantities in this block come from the persistence raster ([METHODS, section 5](../METHODS.en.md)).

| Property | Type | Description |
|---|---|---|
| `cells` | integer | number of 2.75 km cells |
| `area_km2` | number | area, km² (`cells` × 7.5625) |
| `wmax_mean`, `wmax_max` | number | mean and largest wmax over the record cells (wmax: the second largest yearly value) |
| `peak_wmax` | number | wmax in the peak cell (equal to `wmax_max`) |
| `z_med_mean` | number | mean over cells of the median monthly z over the period |
| `n_obs_mean` | number | mean over cells of the number of years with sufficient coverage (at least three observed months) |
| `clean_share` | number | share of record cells in the clean cell mask of the background |
| `n_subcores` | integer | for a cluster: number of cores after the watershed; 1 if the cluster was not split (no subcores), and with 2 or more each core is written as a subcore; empty for a subcore |

### 1.3. Cluster size and confidence

| Property | Type | Description |
|---|---|---|
| `tier` | string | cluster size: `catalogue` (main, 8+ cells) or `candidate` (small, 4-7 cells) |
| `confidence` | string | `confident` or `probable` after the flag downgrade ([METHODS, sections 6.3 and 8.2](../METHODS.en.md)) |
| `confidence_z_min` | number | buffer confidence level t: 3.5 (NO₂), 1.9 (SO₂) |
| `cells_above_confidence_z` | integer | number of record cells with wmax not below t |
| `core_above_confidence_z` | integer | largest 8-connected group of such cells; for a buffer cluster, at least 4 means "confident" before the flag downgrade |
| `terrain_caveat` | boolean | `true` for buffer records: a caveat that the record lies beyond the plain boundary, where background and terrain conditions are poorer; equivalent to `position = buffer` |

### 1.4. Activity from the monthly series

| Property | Type | Description |
|---|---|---|
| `n_months_observed` | integer | number of observed record months out of 84 |
| `n_months_active` | integer | number of observed months with the record maximum z not below z_min |
| `z_period_median` | number | median over observed months of the record mean z |
| `z_max_period_median` | number | median over observed months of the record maximum z |
| `exc_period_median` | number | median over observed months of the mean enhancement x − M, µmol/m² |
| `persistent_whole_period` | boolean | `z_max_period_median` not below z_min |
| `activity_runs` | list | activity runs `{"start": "YYYY-MM", "end": "YYYY-MM", "months": N}`: observed months belonging to at least one window of three observed months with a median maximum z not below z_min; unobserved months do not break a run |
| `years_active` | list | years containing such a window within the year |
| `n_years_active` | integer | number of active years (0-7) |

### 1.5. Attribution

| Property | Type | Description |
|---|---|---|
| `source_type` | string | source type: `energy`, `metallurgy`, `refining`, `flare` (flaring site), `gas_field` (gas production field), `coal` (coal mining), `city`, `mixed` (two or more industrial types), `unattributed` |
| `source_type_ru` | string | the same in Russian |
| `object_name` | string | record name: a city from the name dictionary within 25 km of the peak, otherwise the strongest facility, otherwise the built-up area, otherwise coordinates; for clusters attributed by adjacency, with the suffix " (смежное поле)" ("adjacent cluster") |
| `objects` | list | registry facilities assigned to the record: `{"name", "type", "registry"}`; `registry` gives the registry part: `project_source_points` (methane line points), `gppd` (Global Power Plant Database), `manual_2026-09-06` and `manual_2026-10-07` (facilities added by hand); a cluster inherits the facilities of its subcores |
| `cities` | list | names of the built-up areas intersecting the polygon; an unnamed built-up area is written as "застройка 85.61E 55.27N" ("built-up area" with coordinates) |
| `attribution_basis` | string | basis: `inside_polygon`, `within_15km_of_peak`, `adjacent_field`, `urban_overlap`, `none` ([METHODS, section 8.1](../METHODS.en.md)) |
| `attribution_radius_km` | number | facility search radius from the peak, 15 km |
| `attributed_via` | string | for the `adjacent_field` basis: `id` of the neighbouring cluster that supplied the facilities and type; otherwise empty |
| `subcore_types` | list | for a cluster with subcores: subcore types other than unattributed; otherwise empty |

### 1.6. Surface and atmospheric covariates, flags

| Property | Type | Description |
|---|---|---|
| `elev_mean_m` | number | mean elevation in the polygon from MERIT DEM, m; empty if there is no terrain (sea) |
| `terrain_std_m` | number | elevation standard deviation in the polygon, m |
| `terrain_std_ring_m` | number | elevation standard deviation in the 50-150 km annulus around the centroid (1 km grid), m |
| `water_share` | number | share of 500 m pixels with surface water occurrence of at least 50% (JRC Global Surface Water) |
| `sea_share` | number | share of the polygon without terrain data (sea, sea ice) |
| `water_ice_share` | number | `water_share` + `sea_share` |
| `snow_active_share` | number | mean ERA5-Land snow cover in active months, % |
| `aai_active_mean`, `aai_active_max` | number | mean and largest, over active months, of the polygon mean TROPOMI absorbing aerosol index |
| `aai_active_n` | integer | number of active months with a known aerosol index |
| `aai_active_share` | number | share of those months with an index of 1.0 or more |
| `high_sza_active_share` | number | share of active months with a median solar zenith angle not below `high_sza_from_deg` |
| `high_sza_from_deg` | number | high-angle limit: 45° (NO₂), 50° (SO₂) |
| `n_months_active_cov` | integer | number of active months used for the covariates |
| `artefact_flags` | list | artefact flags: `terrain`, `water_ice`, `aerosol`, `snow`, `high_sza`, `regional_bias` ([METHODS, section 8.2](../METHODS.en.md)) |
| `flag_thresholds_version` | string | flag threshold version (`2026-10-09`) |

The properties `elev_mean_m`, `terrain_std_m` and `terrain_std_ring_m` are derived from MERIT DEM and are distributed under the terms of that dataset (CC BY-NC 4.0 or ODbL 1.0), see [`../LICENSE-DATA`](../LICENSE-DATA).

### 1.7. Provenance

| Property | Type | Description |
|---|---|---|
| `params_hash` | string | parameter hash of the monthly layers (sha256) |
| `config_id` | string | configuration name: `v3-default` |
| `algorithm_version` | string | `3.5.0` |
| `scale_m`, `crs` | integer, string | working grid step (2750 m) and projection (EPSG:6931) |
| `clean_mask` | string | Earth Engine asset with the clean cell mask of the background |
| `criterion_version` | string | persistence criterion version (`yearly-2of7-2026-09-08`: three-month window, at least two years out of seven) |
| `z_min`, `min_cells`, `min_years` | number | identification threshold (2.8 and 1.8), minimum cluster cell count (4), minimum number of active years (2) |
| `catalog_hash` | string | hash of the catalogue configuration (segmentation, confidence, flags, attribution) |
| `run_id` | string | run identifier: `<config_id>_<gas>_<period>_<params_hash[:8]>_<catalog_hash[:6]>` |
| `build_date` | string | date the rasters and segmentation were built |

---

## 2. Monthly series: `series/monthly_{gas}_2019-2025.csv`

One row per "catalogue record, month" pair: 273 × 84 = 22 932 rows for NO₂ and 308 × 84 = 25 872 for SO₂ (clusters and subcores). Computation: [METHODS, section 7](../METHODS.en.md).

| Column | Type | Description |
|---|---|---|
| `id`, `level`, `gas` | string | catalogue record, level (`field`, `subcore`), gas |
| `year`, `month` | integer | year and month |
| `observed` | boolean | the month is observed: `covered_share` not below 0.5 |
| `covered_share` | number | share of usable record cells (observed, with z defined) |
| `observed_share` | number | share of observed record cells (at least three overpasses with a valid value) |
| `gap_reason` | string | for an unobserved month: `outside_illumination` (outside the illumination window) or `coverage` (coverage gap); empty for an observed month |
| `exc` | number | mean enhancement x − M over usable cells, µmol/m² |
| `z` | number | mean z over usable cells |
| `z_max` | number | largest z over usable cells |
| `v` | number | mean column (median over the overpasses of the month), µmol/m² |
| `bg` | number | mean background M, µmol/m² |
| `bg_mad` | number | mean background spread S (without the 1.4826 factor), µmol/m² |
| `n_orbits` | number | mean number of overpasses over cells with at least one overpass; 0 if there are none |
| `sza_med` | number | mean median solar zenith angle over cells with overpasses, degrees |
| `n_pos_share` | number | share of record cells with at least one overpass |
| `high_sza_share` | number | share of usable cells with a median angle not below 45° (NO₂) or 50° (SO₂) |
| `ring_extended_share` | number | share of usable cells whose background was estimated from the extended annulus |
| `l2_processor` | string | prevailing L2 processor version of the month from the granule metadata |

The values `exc`, `z`, `z_max`, `v`, `bg`, `bg_mad`, `high_sza_share` and `ring_extended_share` are written only for observed months; `n_orbits`, `sza_med` and `n_pos_share` are written for gaps as well. Absolute SO₂ values are comparable only within 2019-2024 (processor change on 16.11.2024).

---

## 3. Episodes: `episodes/episodes_{gas}_2019-2025.csv` and `.geojson`

One row per episode record, that is, a "catalogue cluster, overpass" pair that passed the rule ([METHODS, section 10](../METHODS.en.md)). NO₂: 133 records, 122 events; SO₂: 56 records at sources (46 events) and 4 Norilsk records. The GeoJSON holds the same records as points at the centroid of the anomaly pixel group, and in its header: the configuration (member `config`, including the threshold sweep `z_sweep` and the tier rule `acceptance`), the mirror control summary (`null_control`), the list of expected events (`expected_events`), column descriptions and units (`field_units`) and run information (`runtime`). The `field_units` member describes every column in Russian in the pipeline's own wording; the tables below condense it.

### 3.1. Identification, tiers and sample

| Column | Description |
|---|---|
| `episode_id` | `E-{gas}-{YYYYMMDD}-{cluster id}` |
| `event_id` | event: records of the same overpass with group centroids no more than 25 km apart, `EV-{gas}-{overpass start}-{number}` |
| `sign` | `positive` (always, for the published records) |
| `tier` | `source` (catalogue cluster) or `external_reference` (Norilsk, outside the interference-free sample) |
| `acceptance_tier` | acceptance tier: `reliable` (the record passes the rule at the Z of the "reliable" tier too) or `candidate` (only at the Z of the "candidates" tier) |
| `in_quota` | the record is in the interference-free sample: none of the flags `aerosol_group`, `fire_near` is set; empty if a flag is undetermined |
| `gas`, `source_id`, `source_name` | gas, catalogue cluster `id`, its name (`object_name`) |
| `source_tier`, `position` | size of the cluster in the catalogue (`catalogue` main, `candidate` small) and its position |
| `date`, `t`, `orbit` | overpass date (UTC), overpass time in ms UTC, L3 granule identifier |

### 3.2. Rule and normalization

| Column | Description |
|---|---|
| `rule`, `rule_measure`, `normalisation` | selection rule (for example `m1:z>=17,c<=0.2,norm=month,nclean>=1000`), measure (`m1` = `a_max`), normalization (`month`: by cluster within the month of the same year) |
| `z_rule` | normalized value of the rule measure, to which the threshold Z is applied |
| `z_period` | the same value normalized over the whole cluster series, for comparison |
| `n_rows_month` | cluster rows (overpasses) in this month of this year (at least 8 needed for normalization) |
| `a_max`, `z_a_max` | largest anomaly a in the cluster window for the overpass and its normalized value |
| `d_mean`, `z_d_mean` | mean difference "overpass minus monthly median" over the valid window pixels (µmol/m²) and its normalized value |
| `compactness` | share of window pixels with a above 4 (the rule requires at most 0.2) |
| `d_over_mean`, `z_d_over_mean` | mean difference over pixels with a above 4 (µmol/m²) and its normalized value |
| `aai_max_over`, `aerosol` | largest absorbing aerosol index over pixels with a above 4 from the overpass table, and the flag (1 or more) |
| `n_valid`, `n_window`, `coverage` | valid and total window pixels and their ratio (the rule requires at least 0.5) |
| `s`, `c`, `n_clean` | scale and offset of the overpass anomaly (µmol/m²) and the number of clean cells they were estimated from (at least 1000) |

### 3.3. Anomaly pixel group

| Column | Description |
|---|---|
| `enriched`, `enrich_error` | enrichment for the overpass completed; error text (empty for the published records) |
| `n_groups` | number of connected groups with a of 4 or more in the window |
| `n_px`, `group_area_km2` | 0.01° product pixels in the largest group and its area, km² |
| `group_lon_deg`, `group_lat_deg` | group centroid, degrees (the record point in the GeoJSON) |
| `d_sum_umol_m2_px`, `d_sum_mol` | sum of the difference over the group (µmol/m² × pixel) and the same sum via the pixel area, mol: an integral of the anomaly above the monthly level, not an emission estimate |
| `a_max_group` | largest anomaly in the group |
| `aai_max_group`, `aerosol_group` | largest absorbing aerosol index over the group and the flag (1 or more); the flag excludes the record from the interference-free sample |
| `edge`, `edge_swath`, `gap` | the group touches the edge of valid data: the swath edge (`edge_swath`) or a mask inside the swath (`gap`: clouds, quality, snow) |
| `low_coverage` | fewer than half of the window pixels are valid (on the product grid) |
| `coverage_share`, `n_valid_px`, `n_window_px` | window coverage, valid and total pixels on the product grid |
| `elong_ratio`, `axis_deg`, `ellipse_sigma_major_km`, `ellipse_sigma_minor_km` | group elongation: axis ratio of the covariance ellipse, major-axis azimuth (degrees clockwise from north; the axis is symmetric under 180°), σ along the axes, km |
| `centroid_in_window`, `point_source` | the group centroid lies within the cluster window; what defines the record point (`group_centroid`) |

### 3.4. Fires and wind

| Column | Description |
|---|---|
| `fire`, `fire_n_px`, `fire_t21_max_k` | a FIRMS fire within 50 km on the overpass day or the day before; number of fire pixels; largest T21 brightness temperature, K |
| `fire_dist_km` | distance from the group centroid to the nearest fire within 100 km, km |
| `fire_n_10km`, `fire_n_25km`, `fire_upwind_n25` | fire pixels within 10 and 25 km of the centroid; of these, upwind ones (azimuth to the fire within ±60° of the direction the wind blows from) |
| `fire_near` | a fire closer than 10 km or an upwind fire within 25 km; the flag excludes the record from the interference-free sample |
| `fire_near_field`, `fire_dist_km_field`, `fire_upwind_n25_field` | the same criteria at the cluster centre (for the symmetric mirror control); not part of `in_quota` |
| `wind_time_utc` | ERA5-Land hour taken for the overpass |
| `wind_speed_ms`, `wind_from_deg`, `wind_to_deg` | 10 m wind speed (m/s), direction the wind blows from and to, degrees clockwise from north |
| `angle_axis_wind_deg` | angle between the group axis and the wind direction, 0-90° |
| `downwind_offset_km`, `downwind_angle_deg`, `downwind_cos` | offset of the group centroid from the cluster peak (km), azimuth of the offset relative to the downwind direction (−180-180°) and its cosine (positive: the group lies downwind); not used in the selection |

### 3.5. Expected events and provenance

| Column | Description |
|---|---|
| `expected_events`, `expected_events_100km` | numbers of events from the list of known cases (header member `expected_events`) matching in place and date; with a relaxed 100 km radius for cases with approximate coordinates. The list is not a reference standard |
| `params_hash`, `config_id`, `algorithm_version`, `catalog_hash` | provenance of the layers and the catalogue, as in section 1.7 |
| `criterion`, `episode_criterion_version` | versions of the "cluster × overpass" table criterion and of the episode rule |
| `rule_sha8`, `run_id`, `run_date` | rule hash, run identifier and date |

---

## 4. Check reports: `checks/`

The reports are published byte for byte as the pipeline wrote them; their sha256 values are recorded in the paper's number registry, in the `inputs_sha256` member of `plain_only_v350.json` or in `figures/figures_provenance.json` and checked by the script `verify_no2_so2.py` (no sha256 is recorded for the L2 version table and for the null control report under the area-share assignment; the CSV of the membership table is checked against its JSON by content). They contain internal notes in Russian and names of intermediate files; these do not affect the values.

| File | Content | Table |
|---|---|---|
| `null_control_{gas}_2019-2025.json` | null control: z_min sweep, ratios for clusters with the centroid inside the plain and in the buffer, with intervals | Table S8 |
| `null_control_{gas}_2019-2025_check.json` | final check of the adopted threshold (the sha256 of the NO₂ file is recorded in the catalogue header) | |
| `reference_comparison.json` | comparison with Beirle et al. (2023) and Fioletov et al. (2023): domain sources, statuses, distances, 15 km window | Table S1 |
| `synthetic_v2_{gas}_2021-2022.json` | synthetic signal by site and amplitude | Table S2 |
| `sensitivity_v350.json` | sensitivity package: threshold z_min and minimum cell count, level t | Tables S3, S4 |
| `shortening_control_so2.json` | SO₂ catalogues for 2019-2024 and 2020-2025 | Table S5 |
| `review_checks_v350.json` | spot checks from the review (2026-12-03): areas of the plain and of the computation domain, box and distance of the external reference, null control by latitude belt, number of yearly windows, attribution without adjacency, clusters with exactly two active years, episodes by position; input sha256 in the `inputs` member | |
| `reference_chance_v350.json` | chance level of matches with external catalogues: 1000 rigid shifts of 150-400 km (seed 20261203), shares falling into polygons, within 25 km and into the acceptance zone, zone areas | |
| `plain_membership_v350.csv`, `plain_membership_v350.json`, `plain_membership_v350.md` | assignment of clusters to the plain by area share (section 4.1): one row per cluster of both gases; the JSON also holds the rule, a summary and the sensitivity to the share threshold and the closing radius; built by `code/py/v3/plain_membership_v350.py` | Table 1 |
| `plain_ob_bay_water_v350.geojson` | outline of the water area of the Ob Bay with the Taz Bay counted as part of the plain: one polygon (WGS 84), with the area (km²), the closing radius and the script version as properties | |
| `plain_only_v350.json`, `plain_only_v350.md` | the paper's numbers for the plain clusters (Results and Table 1): composition, attribution, series, active years, gas pairs and their chance expectation (200 shifts of the plain clusters of one gas), episodes by tier and interference-free sample, clusters added by the area-share rule and clusters at the boundary; input sha256 in the `inputs_sha256` member; built by `code/py/v3/plain_only_v350.py` | Table 1 |
| `plain_null_control_v350.json`, `plain_null_control_v350.md` | null control under the area-share assignment: positive and negative clusters by area share and by centroid, ratios with 95% intervals, a grid of three thresholds below the adopted one, the flag `same_threshold_choice`; built by `code/py/v3/plain_null_control_v350.py` | |
| `seasonal_cycle.json` | seasonal cycle: summary of monthly records by calendar month and median cycle by source type | |
| `product_break_check.json` | L2 product version change: share of active warm-season records by year, z steps at version changes | |
| `co_occurrence_v350.json` | pairs of NO₂ and SO₂ clusters (polygon intersection or peak distance up to R) and the chance expectation from shifts | |
| `appear_disappear_v350.json` | appeared and disappeared clusters by active years (for SO₂ also with 2025 declared unknown) | |
| `l2_processor_versions.json` | L2 processor versions by month from the granule metadata of the L3 collections (`PROCESSOR_VERSION`, `ALGORITHM_VERSION`), version changes; built by `code/py/v3/l2_processor_versions.py` | |

### 4.1. Membership table: `checks/plain_membership_v350.csv`

One row per catalogue cluster (without subcores), NO₂ first, then SO₂. Rule: a cluster belongs to the plain if at least one third of its polygon area (EPSG:6931) lies inside the plain together with the Ob Bay water area ([METHODS, section 1.1](../METHODS.en.md)). The catalogue and its property `position` are unchanged.

| Column | Type | Description |
|---|---|---|
| `id`, `gas` | string | cluster identifier and gas, as in the catalogue |
| `name` | string | cluster name from the catalogue (dashes in names replaced by hyphens) |
| `tier`, `type` | string | cluster size (`catalogue`, `candidate`) and source type (`source_type` of the catalogue) |
| `cells`, `area_km2` | number | number of cells and cluster area, km² (rounded to 0.1) |
| `position_catalog` | string | the catalogue property `position` (centroid position) |
| `centroid_inside_plain`, `peak_inside_plain` | `True`/`False` | centroid and peak of the cluster inside the plain polygon (without the bay) |
| `share_plain` | number | share of the polygon area inside the plain polygon without the bay, 4 decimals |
| `share_plain_with_bay` | number | share of the polygon area inside the plain together with the bay water area, 4 decimals; the cluster is assigned by this share |
| `class_article` | string | cluster class in the paper: `plain` if `share_plain_with_bay` is at least 1/3, otherwise the catalogue class (`buffer` or `external_reference`) |
| `artefact_flags` | string | catalogue artefact flags separated by `;` |

The JSON holds the same rows in `gases.{gas}.rows` (logical values as `true`/`false`, flags as a list). It also contains `rule` (share threshold `share_min`, projection, description of the region; `bay`: closing radius `closing_km`, window `window_deg` in the order west, south, east, north, seed point `seed_deg`, bay area `area_km2` and the areas at radii of 30, 40 and 50 km), `plain_area_km2` (area of the plain polygon in EPSG:6931), `inputs_sha256`, `provenance` (catalogue hashes) and a summary per gas: `fields`, `plain`, `plain_by_centroid`, `plain_cells`, `plain_cells_by_centroid`, `added` (plain clusters with the centroid outside the plain), `added_cells`, `added_by_bay_only` (added only owing to the bay), `dropped` (clusters with the centroid inside the plain not assigned to it), `plain_crossing_boundary` (plain clusters with a share below 0.9995), `left_out_touching` (clusters outside the plain with a non-zero share), `plain_by_share_min` and `plain_by_closing_km` (number of plain clusters at other share thresholds and closing radii), `min_share_among_plain`, `max_share_among_left_out`.
