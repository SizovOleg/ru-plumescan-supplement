# Tables of the NO₂/SO₂ part

[Русская версия](README.ru.md) · [Data dictionary](../DATA_DICTIONARY.en.md) · [Methodology](../../METHODS.en.md)

Table 1 of the paper and supplementary Tables S1-S9 in machine-readable form (the former Tables 2 and 3 of the paper moved to the supplement as S7 and S8; the results of the paper refer to the plain clusters only, and the catalogue composition over the whole computation domain moved to Table S9) (CSV, UTF-8, comma separator, decimal point). All tables except S6 are built by the script [`code/py/supplement/build_tables_v3.py`](../../code/py/supplement/build_tables_v3.py) from the files in `data/catalog/`, `data/episodes/` and `data/checks/`; the plain clusters of Table 1 are selected by the membership table `data/checks/plain_membership_v350.csv`, while the `inside_*` columns of Tables S3, S5 and S8 count clusters by the catalogue property `position` (centroid inside the plain), on which the thresholds were selected; the sha256 of the inputs and outputs are recorded in [`tables_provenance.json`](tables_provenance.json). A rerun of the script produces the same bytes. Percentages (`*_pct`) are rounded to 0.1; the 95% intervals (`ci95_lo_pct`, `ci95_hi_pct`) are Poisson intervals: the Garwood interval on the number of negative clusters for the ratio of negative to positive clusters, and the exact interval for episodes.

## Where the tables are used in the paper

| File | Place in the paper | Data source |
|---|---|---|
| [`table1_catalog_composition.csv`](table1_catalog_composition.csv) | Table 1 of the paper ("Results", composition of the plain clusters: columns `*_inside_region`) and supplementary Table S9 (composition over the whole computation domain: columns `*_computation_domain`; "Study area, data and methods") | `catalog/sources_*.geojson`, records with `level = field`; `checks/plain_membership_v350.csv` |
| [`tableS1_external_catalogues.csv`](tableS1_external_catalogues.csv) | "Validation", external catalogues: source-by-source results, including the eight SO₂ sources not found but with a 1-3 cell group; chance level of matches in `checks/reference_chance_v350.json` | `checks/reference_comparison.json` |
| [`tableS2_synthetic_signal.csv`](tableS2_synthetic_signal.csv) | "Validation", synthetic signal: the full table by amplitude and site | `checks/synthetic_v2_*_2021-2022.json` |
| [`tableS3_sensitivity_threshold.csv`](tableS3_sensitivity_threshold.csv) | "Validation", sensitivity: shift of the identification threshold and minimum cell count | `checks/sensitivity_v350.json` |
| [`tableS4_confidence_level_buffer.csv`](tableS4_confidence_level_buffer.csv) | "Validation", sensitivity: confidence level t in the buffer | `checks/sensitivity_v350.json` |
| [`tableS5_so2_seam_shortening.csv`](tableS5_so2_seam_shortening.csv) | "Validation", SO₂ catalogues for 2019-2024 and 2020-2025 | `checks/shortening_control_so2.json`, `checks/sensitivity_v350.json` |
| [`tableS6_s_vs_mad.csv`](tableS6_s_vs_mad.csv) | "Validation", replacing S with the classical median absolute deviation | sample of four months per gas (not part of the package) |
| [`tableS7_episode_threshold.csv`](tableS7_episode_threshold.csv) | supplement, episode Z sweep (Validation section: "the Z sweep is given in the supplement, Table S7"; Table 2 before the revision of 2026-12-03) | the `config.z_sweep` and `config.acceptance` members of `episodes/episodes_*.geojson` |
| [`tableS8_null_control.csv`](tableS8_null_control.csv) | supplement, null control (Validation section: "the full sweep over thresholds is given in the supplement, Table S8"; Table 3 before the revision of 2026-12-03) | `checks/null_control_*_2019-2025.json` |

The input check of the external catalogues (Beirle et al.: 1139 file rows against 1139 declared; Fioletov et al.: 780 against 759, +2.8%) is recorded in `checks/reference_comparison.json`, block `gases.{NO2,SO2}.reference.verification`, together with the address and sha256 of the downloaded file.

---

## Tables 1 and S9. Catalogue composition

The first column `Показатель` ("indicator") holds the row code; then two columns per gas: `NO2_inside_region` and `SO2_inside_region` (the plain clusters) and `NO2_computation_domain` and `SO2_computation_domain` (the whole computation domain: plain, buffer and external reference). Clusters only (no subcores). The `*_inside_region` columns give Table 1 of the paper (the paper omits the source-type rows with no plain clusters): they hold the clusters with at least one third of their area inside the plain with the Ob Bay water area (`class_article = plain` in `checks/plain_membership_v350.csv`; [METHODS, section 1.1](../../METHODS.en.md)). The column name matches the code of the property `position`, but the selection follows the membership table. The `*_computation_domain` columns give supplementary Table S9; their rows `fields_buffer` and `fields_external_reference` are counted by the property `position` (centroid). The verification script checks every cell.

| `Показатель` | Meaning |
|---|---|
| `fields_total` | clusters in total |
| `fields_buffer`, `fields_external_reference` | of which in the 300 km buffer and at the external reference by the property `position`; empty in the plain columns |
| `tier_catalogue`, `tier_candidate` | main (8+ cells) and small (4-7 cells) clusters; codes of property `tier` |
| `confident`, `probable` | by confidence |
| `type_energy` ... `type_unattributed` | by source type (`source_type`) |
| `area_thousand_km2` | cluster area, thousand km² |

## Table S1. Comparison with external catalogues

One row per external catalogue source in the computation domain: 38 sources from Beirle et al. (2023, NOx) and 24 sources from Fioletov et al. (2023, SO₂). Criterion: [METHODS, section 9](../../METHODS.en.md).

| Column | Meaning |
|---|---|
| `catalogue`, `gas`, `ref_id` | catalogue (`beirle2023`, `fioletov2023`), gas, record identifier in the package |
| `name`, `type`, `country` | name, type and country from the external catalogue; for Beirle et al. the name and type come from the power plant and city columns (`power_plant` if a power plant is given, otherwise `city`), and no country is given |
| `lon`, `lat` | coordinates from the external catalogue |
| `emission_kt_yr` | annual emission, kt/yr (for Beirle et al. converted from kg/s, for Fioletov et al. the 2019-2025 mean) |
| `emission_kg_s` | NOx emission from Beirle et al., kg/s; empty for SO₂ |
| `emission_quartile` | emission class (quartile over the domain sources) with its bounds, kt/yr |
| `position` | source position: `inside_region`, `buffer`, `external_reference` |
| `status` | `found` or `near_threshold` (not found, with a 1-3 cell group below the minimum cluster size within 15 km; "near threshold" before the revision) |
| `inside_polygon`, `inside_field_id` | the source point lies inside a cluster polygon, and that cluster's `id` |
| `nearest_field_id`, `nearest_by`, `dist_centroid_or_peak_km` | nearest cluster, what the distance was measured to (`centroid` or `peak`), distance, km |
| `match_25km`, `match_50km` | found at the 25 km radius (main) and at the 50 km radius (control) |
| `match_25km_with_subcores`, `inside_subcore_id`, `nearest_subcore_id`, `nearest_subcore_dist_km` | the same with subcores taken into account |
| `window15km_wmax_max` | for sources with status `near_threshold`: the largest wmax within 15 km of the source |
| `window15km_largest_component_cells` | the largest connected group of cells with wmax not below z_min in that window |
| `window15km_cells_above_zmin` | number of such cells in the window |

The extract from the external catalogues (names, coordinates, emissions) is distributed under the terms of those datasets, see [`../../LICENSE-DATA`](../../LICENSE-DATA).

## Table S2. Synthetic signal

One row per gas, site and amplitude: 11 sites × 5 amplitudes for NO₂ (0, 3, 6, 12, 24 µmol/m²) and 11 × 6 for SO₂ (0, 80, 160, 320, 640, 1280 µmol/m²). Design: [METHODS, section 11](../../METHODS.en.md).

| Column | Meaning |
|---|---|
| `gas`, `site`, `lon`, `lat` | gas, site, its coordinates |
| `amplitude_umol_m2` | peak amplitude A of the Gaussian patch, µmol/m² |
| `field_near_site` | there is a cluster containing the site cell or one of its eight neighbours |
| `field_cells` | number of cells in that cluster |
| `wmax_site_cell` | wmax in the site cell |
| `field_touches_window_edge` | the cluster touches the edge of the computation window around the site |
| `recovered` | the signal was recovered: a cluster near the site exists at this amplitude and not at A = 0 |
| `min_amplitude_recovered_umol_m2` | the lowest tested amplitude at which the site was recovered |
| `s_summer_umol_m2` | median over summer months of the background spread S in the site cell (without the 1.4826 factor), µmol/m² |
| `sigma_summer_umol_m2` | median over summer months of the z denominator, 1.4826 × max(S, lower bound), µmol/m² |
| `peak_transfer` | share of the amplitude passed into the monthly median enhancement in the site cell: median over months of (enhancement with signal minus enhancement without signal) / A |
| `a_star_umol_m2` | estimate A* = z_min × `sigma_summer_umol_m2` / `peak_transfer`, µmol/m² |

## Table S3. Sensitivity to the identification threshold and minimum cell count

One row per gas, threshold z_min (±0.2 and ±0.4 from the adopted value) and minimum cell count (4 and 8), with the persistence rasters unchanged. The row with `base = true` corresponds to the catalogue.

| Column | Meaning |
|---|---|
| `inside_positive`, `inside_positive_catalogue`, `inside_positive_candidate` | clusters with the centroid inside the plain in total, main and small |
| `inside_negative`, `inside_ratio_pct`, `inside_ci95_*` | negative clusters with the centroid inside the plain, the ratio and the Garwood interval |
| `buffer_positive`, `buffer_negative`, `buffer_ratio_pct`, `buffer_ci95_*` | the same in the buffer |
| `base_fields` | clusters of the base catalogue |
| `mutual_matched`, `mutual_share_pct` | base catalogue clusters that have a cluster of the variant with mutual overlap (the intersection covers at least half of the area of each of the two clusters), and their share |
| `any_overlap_matched`, `any_overlap_share_pct` | the same for any intersection |
| `base_catalogue_fields`, `catalogue_mutual_matched`, `catalogue_mutual_share_pct` | the same for main clusters |

## Table S4. Confidence level t in the buffer

One row per gas and level t (0.1 step), with the clusters of the base threshold. The row with `base = true` corresponds to the catalogue.

| Column | Meaning |
|---|---|
| `buffer_confident_positive`, `buffer_confident_negative` | confident buffer clusters on the positive and sign-inverted rasters before the flag downgrade |
| `ratio_pct`, `ci95_lo_pct`, `ci95_hi_pct` | their ratio and the Garwood interval |
| `buffer_confident_after_flags` | confident buffer clusters after the flag downgrade |
| `became_confident`, `ceased_confident` | clusters that became or ceased to be confident relative to the catalogue |
| `t_not_above_z_min` | `true` if t is not above z_min (such levels are not allowed by the rule and are listed for completeness) |

## Table S5. SO₂ version change and shortened series

Three rows: the SO₂ catalogue for 2019-2025 and the catalogues for 2019-2024 and 2020-2025 with the same criterion (at least two years out of six), without recalibration.

| Column | Meaning |
|---|---|
| `period`, `excluded_year` | period and excluded year |
| `fields_*`, `tier_*` | clusters by position and size (main, small) |
| `inside_negative`, `inside_ratio_pct`, `inside_ci95_*` | null control for clusters with the centroid inside the plain |
| `mutual_matched_of_297`, `mutual_share_pct`, `any_overlap_*`, `mutual_share_{inside,buffer,catalogue}_pct` | clusters of the 2019-2025 catalogue retained with mutual overlap (and with any intersection), in total and by position and tier |
| `disappeared`, `disappeared_{inside,buffer,external,catalogue}` | clusters of the 2019-2025 catalogue that disappeared |
| `fields_active_in_excluded_year`, `disappeared_of_active` | clusters active in the excluded year and those of them that disappeared |
| `fields_not_active_in_excluded_year`, `disappeared_of_not_active` | the same for clusters not active in the excluded year |
| `cells_wmax_ge_zmin` | persistence raster cells with wmax not below z_min |

## Table S6. Background spread S versus the classical median absolute deviation

One row per gas. A sample of four months per gas (`sample_months`), exact local computation of both measures over the annulus cells.

| Column | Meaning |
|---|---|
| `s_over_mad_all_median`, `_q05`, `_q95` | ratio of S to the classical median absolute deviation over all cells: median and the 5% and 95% quantiles |
| `s_over_mad_fields_*` | the same in cluster cells |
| `z_mad_over_z_s_fields_median` | median ratio of z with the classical measure to z with S in cluster cells |
| `z_min` | catalogue threshold |
| `field_cell_months`, `field_cell_months_above_zmin_s` | cluster cell-months in total and with z not below z_min under S |
| `dropped_below_zmin`, `raised_above_zmin` | cell-months that fell below the threshold and rose to it when the measure is replaced |
| `other_side_share_pct`, `dropped_share_of_above_pct` | share of cell-months that switched sides of the threshold, and share of those that fell below among those previously at or above it |
| `fields_with_cell_month_above_zmin_s`, `fields_without_cell_month_above_zmin_mad` | clusters with at least one cell-month at or above the threshold under S, and clusters with no such cell-month under the classical measure |

The sample behind the table is not part of the package; computation script: [`code/py/v3/s_vs_mad_sample.py`](../../code/py/v3/s_vs_mad_sample.py), table assembly: `build_tables_v3.py --s-vs-mad <sample file>`.

## Table S7. Threshold Z selection for episodes (Table 2 before the paper revision of 2026-12-03)

One row per gas and Z value.

| Column | Meaning |
|---|---|
| `gas`, `z` | gas and threshold Z of the normalized value |
| `events` | events in total |
| `events_in_quota` | events in the interference-free sample (all records free of aerosol and fire flags) |
| `events_quota_undetermined` | events whose interference-free sample flag is undetermined |
| `negative_events_in_quota` | negative mirror-control events in the interference-free sample |
| `ratio_pct`, `ci95_lo_pct`, `ci95_hi_pct` | ratio of negative to positive events in the interference-free sample and its exact 95% interval |
| `records`, `records_in_quota` | records ("cluster, overpass" pairs) in total and in the interference-free sample |
| `tier` | the episode tier set by this Z: `reliable+candidate` (the tiers coincide), `reliable`, `candidate`; empty for the other Z values |

## Table S8. Null control (Table 3 before the paper revision of 2026-12-03)

One row per gas and threshold z_min. Counting unit: clusters of four cells or more before the watershed, including small clusters, without subcores.

| Column | Meaning |
|---|---|
| `gas`, `z_min`, `adopted` | gas, threshold, whether it was adopted (`true` for 2.8 for NO₂ and 1.8 for SO₂) |
| `inside_positive`, `inside_negative` | clusters with the centroid inside the plain on the positive and sign-inverted persistence rasters (the ratio under the area-share assignment: `checks/plain_null_control_v350.json`) |
| `inside_ratio_pct`, `inside_ci95_lo_pct`, `inside_ci95_hi_pct` | their ratio and the 95% Garwood interval |
| `buffer_positive`, `buffer_negative`, `buffer_ratio_pct` | the same in the buffer |
| `external_positive`, `external_negative` | the same for the external reference |
| `total_positive`, `total_negative` | totals |
