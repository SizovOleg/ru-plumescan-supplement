# Methodology of the persistent NO₂ and SO₂ source catalogue

**Catalogue of persistent nitrogen dioxide and sulfur dioxide sources over the West Siberian Plain from TROPOMI data, 2019-2025, algorithm version 3.5.0.**

[Русская версия](METHODS.ru.md) · [About the NO₂/SO₂ part](README.en.md) · [Reproduction](REPRODUCE.en.md)

This document describes in detail the processing that produced the catalogue, the monthly series and the episodes reported in the paper. Sections 1-10 follow the "Study area, data and methods" section of the paper and add the parameters that did not fit into the manuscript. Every parameter is taken from the code in [`code/py/v3/`](code/py/v3/) and from the configuration recorded in the header of the catalogue files.

**Terms.** A *cluster*: a connected area of cells identified as a persistent source. A *subcore*: the part of a merged cluster around a separate peak; subcores are stored in the catalogue as separate records but are not counted as clusters. *Main* and *small* clusters: clusters of 8 cells or more and of 4-7 cells (in the data files, property `tier` with the codes `catalogue` and `candidate`). *Normalized enhancement* z: the column enhancement over the background divided by the scale of the background spread. *Background spread* S: a measure of the spread of local enhancements in the annulus (section 4). *Interference-free sample*: episodes free of nearby fires and absorbing aerosol (code `in_quota`). *SO₂ episode tiers*: "reliable" and "candidates", the latter a screening list for review (section 10). The names in the text changed in the paper revision of 2026-12-03, while the codes in the data files did not; the correspondence is summarized in the [data dictionary](data/DATA_DICTIONARY.en.md).

---

## 1. Study area and computation domain

The study area is the whole West Siberian Plain within its natural physiographic boundary, about 2.90 million km², including the transboundary part in northern Kazakhstan (the area computed in EPSG:6931 is 2.92 million km², [`data/checks/review_checks_v350.json`](data/checks/review_checks_v350.json); the paper keeps the rounded "about 2.90"). The plain outline is the same as in the methane part of the repository: [`../data/zapsib_boundary.geojson`](../data/zapsib_boundary.geojson) (sha256 `7c020c1f3d7d96af…`, recorded in the catalogue configuration as `region_sha256`).

The background is estimated from a neighbourhood of up to 250 km, and some of the sources affecting the plain lie outside it. The computation was therefore run over a domain extended 300 km beyond the plain boundary (hereafter the buffer); the computation domain covers about 5.69 million km². Each cluster is assigned one of three position classes from the location of its centroid (property `position`):

| Value | Meaning |
|---|---|
| `inside_region` | centroid within the plain |
| `buffer` | centroid within the 300 km buffer |
| `external_reference` | external reference: the Norilsk industrial district, box 86.7-89.7° E, 68.55-70.15° N; it lies about 80 km from the plain boundary, inside the buffer |

Buffer clusters remain in the catalogue; their confidence is set by a separate rule (section 6.3). The property `position` is defined by the centroid of the cluster cells. The results of the paper and Table 1 (revision of 2026-12-04) refer to the plain clusters, assigned to the plain by area share (section 1.1); buffer and external-reference clusters are used for threshold calibration and in the validation, and the catalogue composition over the whole computation domain by the property `position` (plain, buffer and external reference) is given in supplementary Table S9.

### 1.1. Assigning clusters to the plain

The plain boundary, a natural physiographic limit, is drawn approximately, and the largest clusters exceed 10 thousand km², so near the boundary the centroid position depends on the cluster shape and not only on where the source is. A plain cluster is a cluster with at least one third of its polygon area (in EPSG:6931) inside the plain, including the water area of the Ob Bay with the Taz Bay, which is counted as part of the plain: the sources on the shores of the bay are on land, but the enhancement is also recorded over water. All other clusters keep their catalogue class (buffer or external reference). A cluster is counted whole, without clipping at the boundary; a merged cluster goes to the plain or to the buffer as a single unit, with all its subcores. The same rule is applied to the negative clusters of the null control (section 6.2). Cluster confidence is taken from the catalogue without recomputation (section 6.3), and sources of the external catalogues are assigned to the plain by the location of the point (section 9).

The bay outline was obtained by morphological closing of the plain polygon (an outward buffer followed by an inward one) with a radius of 40 km within the window 66-82° E, 65.5-74° N: of the filled concavities, the connected part containing the point 73° E, 69° N in the Ob Bay was taken. The water area covers 51.6 thousand km² (26.6 thousand km² with a 30 km radius, 54.9 thousand km² with 50 km); the Gydan Bay and the Yenisei Gulf are not part of it. The one-third area threshold and the closing radius are assumptions.

| Assignment | NO₂: plain / buffer / external reference | SO₂: plain / buffer / external reference |
|---|---|---|
| by area share (results of the paper, Table 1) | 151 / 89 / 3 | 111 / 182 / 4 |
| by centroid (catalogue property `position`, Table S9) | 137 / 103 / 3 | 109 / 184 / 4 |

The plain clusters comprise all clusters with the centroid inside the plain plus 14 NO₂ clusters and 2 small SO₂ clusters with the centroid in the buffer; no cluster with the centroid inside the plain is assigned to the buffer. Four of these NO₂ clusters are main clusters: Novosibirsk (1727 cells, 63% of the area inside the plain), the merged cluster of the Reftinskaya power plant and Yekaterinburg (1985 cells, 43%), the cluster near Sabetta on the shore of the Ob Bay (124 cells, 35% on land, the rest over the bay) and the cluster adjacent to the larger Semey cluster (39 cells, 44%). The peak of the merged cluster is at the Reftinskaya power plant, 12 km outside the plain boundary; the Yekaterinburg subcore (643 cells) lies entirely outside the boundary. Of the ten small NO₂ clusters, seven lie entirely over the bay and carry the water and ice flag (`water_ice`); the other three and both small SO₂ clusters have 33.5-47.0% and 37.4-42.9% of their area inside the plain. The buffer clusters include, for example, the SO₂ clusters of the Krasnouralsk copper smelter (75 cells, 29% of the area inside the plain), the Reftinskaya power plant (135 cells, 19.7%) and Novosibirsk (8 cells, 9%).

With area-share thresholds from 0.2 to 0.4 the number of plain clusters differs from the adopted one by at most one for each gas; with 0.5 it is 145 and 109; with a closing radius of 30 km, 149 NO₂ clusters are assigned to the plain (SO₂ unchanged). Clusters are counted whole, including the parts outside the boundary: 81.5% and 88.1% of the total area of the plain clusters lies inside the plain with the bay (74% for the merged Ekibastuz and Pavlodar cluster).

The thresholds z_min and t and the confidence rule were selected on clusters with the centroid inside the plain (property `position`); under the area-share assignment the 5% rule gives the same thresholds (section 6.2). The assignment of each cluster (area share without and with the bay, centroid and peak position, catalogue class and paper class) is recorded in [`data/checks/plain_membership_v350.csv`](data/checks/plain_membership_v350.csv) (the same rows with the summary and sensitivity in `.json`, an overview in `.md`), and the bay outline in [`data/checks/plain_ob_bay_water_v350.geojson`](data/checks/plain_ob_bay_water_v350.geojson); both are built by [`code/py/v3/plain_membership_v350.py`](code/py/v3/plain_membership_v350.py). The catalogue and its property `position` are unchanged: the membership table is derived from them.

---

## 2. Input data

The input data are TROPOMI (Sentinel-5P satellite) Level-3 (L3) offline (OFFL) products from the Google Earth Engine catalogue for 2019-2025, on a regular 0.01° grid; each image of a collection corresponds to one overpass.

| Gas | Collection | Band | Quantity |
|---|---|---|---|
| NO₂ | `COPERNICUS/S5P/OFFL/L3_NO2` | `tropospheric_NO2_column_number_density` | tropospheric column |
| SO₂ | `COPERNICUS/S5P/OFFL/L3_SO2` | `SO2_column_number_density` | total column |

**Provider filters.** When generating L3 from the Level-2 (L2) product, the provider has already filtered the pixels:

- NO₂: pixels with `qa_value` < 0.75 are removed;
- SO₂: pixels are kept with `qa_value` > 0.5, cloud fraction `cloud_fraction_crb` < 0.3, snow and ice fraction < 0.5, air mass factor for the polluted layer > 0.1, column > −0.001 mol/m² and solar zenith angle < 60°.

**Processing filters.** For SO₂, each overpass was further screened for observations with a solar zenith angle of 60° or more and with a snow cover fraction of 10% or more in the ERA5-Land daily aggregate. Negative SO₂ column values above −0.001 mol/m² were kept as expected retrieval noise: they are neither removed nor set to zero. No additional filters were applied to NO₂.

**Units.** All column values in the catalogue, series and episodes are given in µmol/m² (1 mol/m² = 10⁶ µmol/m²).

**Pixel size.** The nominal L2 pixel size at nadir is 3.5×7 km before 6 August 2019 and 3.5×5.5 km after that date. The working grid (2.75 km) is finer than the pixel, so adjacent cells are not independent measurements: the four cells of a cluster (about 30 km²) correspond to one or two L2 pixels, not to four observations.

---

## 3. Auxiliary data

**Built-up mask.** Cells of urban clusters (classes 21-30) of the GHSL SMOD R2023A degree of urbanization model for 2020.

**Industrial facility mask for the background.** Facilities with buffer zones by type:

| Facility type | Buffer zone |
|---|---|
| oil and gas fields and oil and gas facilities | 50 km |
| VIIRS DNB version 1 night-time lights as a proxy for flaring sites: connected areas outside built-up land with a median radiance over the 2022-2024 monthly composites of at least 50 nW/(cm²·sr) | 30 km at a radiance of at least 100 nW/(cm²·sr), otherwise 15 km |
| thermal (coal-, gas- and oil-fired) power plants, metallurgy, oil refining, coal mining | 30 km |
| urban built-up areas (mask above) | 10 km |
| power plants without fuel combustion and other facilities | no buffer (0 km) |

The facility list combines the registry of the methane catalogue (methane part of the repository), the Global Power Plant Database (Google Earth Engine catalogue version, all countries), bright VIIRS DNB night-time lights and manually added facilities within the 60-95°E, 50-75°N frame. The mask is defined over the whole background support (computation domain plus 260 km); cells outside the support are not treated as clean.

**Attribution registry.** The same list, extended after the review of the identified clusters: 633 facilities, 533 built-up polygons and 43 city names. The extension affects attribution only: the background mask was built before it. The registry itself is not part of the package; the facilities assigned to each cluster are listed in the catalogue property `objects`, with their type and the registry part they come from.

**Artefact diagnostics.** The MERIT DEM digital elevation model, surface water occurrence from JRC Global Surface Water, and the TROPOMI absorbing aerosol index (L3). For episodes, also MODIS active fires from FIRMS for the overpass day and the day before, and 10 m wind from ERA5-Land for the hour closest to the overpass.

**L2 processor versions.** For each month of a series, the prevailing L2 processor version from the granule metadata is recorded (series property `l2_processor`).

---

## 4. Monthly layers and normalized enhancement

**Grid and monthly median.** Computations were run in the Lambert azimuthal equal-area projection (EPSG:6931). L3 values were transferred to a working grid with a 2.75 km step. For each cell and each month, the median column over the overpasses was taken. A month was considered observed if at least three overpasses had a valid value; otherwise the cell was left as a gap with no value in that month.

**Background annulus.** The background was estimated from the clean cells of an annulus around each cell. Clean cells are observed cells outside the buffer zones of section 3.

| Parameter | NO₂ | SO₂ |
|---|---|---|
| main annulus radii | 50-150 km | 100-200 km |
| cells in the main annulus weight matrix (5.5 km grid) | 2076 | 3124 |
| clean cells required (30%) | 623 | 938 |
| extended annulus radii | 50-200 km | 100-250 km |
| cells in the extended annulus weight matrix | 3904 | 5460 |
| clean cells required (30%) | 1172 | 1638 |
| lower bound of S | 0.3 µmol/m² | 3.0 µmol/m² |

The inner radius keeps the plume of a source at the centre of the annulus out of the background estimate. If fewer than 30% of the main annulus cells are clean, the outer radius is increased by 50 km with the same requirement; if the extended annulus is also insufficient, no background is defined for the cell. The annulus coverage requirement is never relaxed.

**Grid sequence.** The cell median is computed on the 2.75 km grid; the annulus input is taken as one 2.75 km cell at the nearest node of the 5.5 km grid, without spatial averaging (averaging would underestimate the spread), so the background values and the tested cell have the same spatial support. The annulus statistics M and S are computed on the 5.5 km grid and transferred to the working grid by bilinear interpolation. The Google Earth Engine median reducer (`ee.Reducer.median`) returns a histogram approximation for samples larger than 101 values; an annulus is accepted from 623 (NO₂) and 938 (SO₂) cells, so M and S of the layers are computed with the approximate median. The consequence for reproducibility is described in section 12.

**Normalized enhancement:**

    z = (x − M) / (1.4826 · S),        (1)

where x is the monthly median column in the cell, µmol/m²; M is the median column over the clean annulus cells, µmol/m²; S is the median of the absolute local enhancements |x(y) − M(y)| over the clean annulus cells y, where M(y) is the background of cell y estimated from its own annulus (background spread).

Unlike the classical median absolute deviation (the median of |x(y) − M(x)| over the same cells), S depends only weakly on a smooth background gradient across the annulus. S values are reported without the 1.4826 factor: the factor enters only the denominator of z and preserves the scale adopted for the median absolute deviation. z is not interpreted as a significance level or as a number of standard deviations. S is compared with the classical median absolute deviation in Table S6.

Monthly layers: 168 rasters (two gases, 84 months), each holding the median, the enhancement x − M, z, M, S, the number of overpasses, the median solar zenith angle and the observed flag. Cells with a median angle of 45° or more (NO₂) and 50° or more (SO₂) are marked as high-angle cells.

---

## 5. Persistence criterion

Persistence was evaluated within each calendar year. For a cell in a year, windows of three observed months, consecutive after unobserved months are dropped (K = 3), were scanned; the median z was computed in each window, and its largest value was taken for the year. Years with fewer than three observed months receive no value.

A cell was considered persistent at level z_min if its yearly value reaches this level in at least two of the seven years, that is, if the second largest yearly value (hereafter wmax) is not below z_min. The wmax raster is called the persistence raster.

The same computation on −z gives the sign-inverted persistence raster used for the null control (section 6.2).

---

## 6. Cluster identification, size and threshold

### 6.1. Clusters and subcores

A cluster was identified as an 8-connected area of cells with wmax ≥ z_min of at least four cells. A cluster with several peaks was split into subcores by the watershed method if the peaks are at least 30 km apart and separated by a saddle at least 1.0 deep in wmax. Subcores are written to the catalogue as separate records (`level = subcore`, link to the cluster in `parent`) and are not counted as clusters; the cluster stores the number of cores in `n_subcores` (1 if the cluster was not split).

Clusters of eight cells or more are called main clusters, and clusters of 4-7 cells small clusters; in the data files this is property `tier` with the codes `catalogue` and `candidate` (the codes were kept when the names changed in the paper revision of 2026-12-03). Four cells amount to about 30 km², that is, one or two L2 pixels at nadir.

### 6.2. Null control and threshold selection

The threshold z_min was selected by the null control: clusters were identified in the same way on the sign-inverted persistence raster, and for clusters with the centroid inside the plain (property `position`) the ratio of the number of negative clusters to the number of positive clusters at the same threshold was computed. Counting unit: clusters of four cells or more before the watershed, including small clusters, without subcores. The 95% interval of the ratio is the exact Poisson (Garwood) interval on the number of negative clusters at a fixed number of positive clusters; with a small denominator the upper bound can exceed 100%.

The threshold adopted is the smallest value of the sweep with a 0.2 step at which the ratio does not exceed 5% as a point estimate:

| Gas | Sweep | z_min |
|---|---|---|
| NO₂ | 2.2-3.6 | 2.8 |
| SO₂ | 1.2-2.6 | 1.8 |

The ratio is a diagnostic estimate of the share of clusters that are not sources under symmetric noise, not a false discovery rate; the estimate is biased low because the threshold is selected on the same data. The control does not detect one-sided positive structures (fire smoke, terrain effects, a regional bias in the SO₂ retrieval), so it is complemented by artefact flags (section 8). The full sweep is given in supplementary Table S8 ([`data/tables/tableS8_null_control.csv`](data/tables/tableS8_null_control.csv); Table 3 before the paper revision of 2026-12-03).

**Ratio under the area-share assignment.** The same ratio was recomputed from the persistence rasters at the catalogue thresholds, with each cluster assigned to the plain by the rule of section 1.1 ([`code/py/v3/plain_null_control_v350.py`](code/py/v3/plain_null_control_v350.py), results in [`data/checks/plain_null_control_v350.json`](data/checks/plain_null_control_v350.json) and `.md`). The 151 positive NO₂ plain clusters are matched by 4 negative ones (2.6%, 95% interval 0.7-6.8%), the 111 SO₂ clusters by one (0.9%, 0.0-5.0%); by the property `position` the counts are 4 of 137 (2.9%, 0.8-7.5%) and 1 of 109 (0.9%, 0.0-5.1%), with the same negative plain clusters in both counts. In the buffer by area share (without the external reference), there are 29 negative clusters per 89 positive ones for NO₂ (32.6%) and 1 per 182 for SO₂ (0.5%). At the three grid steps below the adopted threshold, the ratio for the plain clusters by area share exceeds 5% (NO₂: 5.8, 10.7 and 16.9% at z_min 2.6, 2.4 and 2.2; SO₂: 8.0, 43.6 and 92.5% at 1.6, 1.4 and 1.2), so the 5% rule gives the same thresholds (key `same_threshold_choice`).

### 6.3. Confidence

Clusters with the centroid inside the plain (`position = inside_region`) and the seven external reference clusters (three NO₂ and four SO₂) are initially considered confident (`confidence = confident`); level t is not applied to the reference (under the buffer rule two small NO₂ clusters of six and four cells would become probable, and the first of them is downgraded by an artefact flag anyway). A buffer cluster is considered confident if the largest 8-connected group of its cells with wmax not below level t contains at least four cells, and probable (`probable`) otherwise. Level t was selected by the same null control as the smallest value of a sweep with a 0.1 step, strictly above z_min, at which the ratio of negative to positive confident buffer clusters does not exceed 5%: t = 3.5 for NO₂ and 1.9 for SO₂ (sweep in Table S4). Confidence is then downgraded by artefact flags (section 8).

For clusters assigned to the plain by area share with the centroid in the buffer (section 1.1), confidence is taken from the catalogue without recomputation, that is, by the buffer rule: of the 19 and 24 probable plain clusters, 16 and 22 carry artefact flags, while 3 small NO₂ clusters and 2 small SO₂ clusters without flags are probable because they do not meet the level-t core rule.

---

## 7. Monthly series

For each catalogue record (clusters and subcores) and each of the 84 months, the following are computed over its polygon:

- over usable cells (observed, with z defined): the mean absolute enhancement x − M (`exc`), the mean and maximum z (`z`, `z_max`), the mean column (`v`), the mean background M (`bg`) and background spread S (`bg_mad`), the share of cells with an extended annulus (`ring_extended_share`) and with high solar angles (`high_sza_share`);
- over cells with at least one overpass: the mean number of overpasses (`n_orbits`) and the mean of the median solar zenith angle (`sza_med`); the share of such cells (`n_pos_share`); these three values are written for gap months as well;
- the share of usable cells (`covered_share`) and the share of observed cells (`observed_share`);
- the prevailing L2 processor version (`l2_processor`).

**Observed month.** A record month is considered observed if at least half of its cells are usable (`covered_share` ≥ 0.5); otherwise the record month is kept as a gap with no enhancement values (`observed = False`).

**Gap type** (property `gap_reason`):

- `outside_illumination` (outside the illumination window): no cell of the record had a valid overpass, and the noon solar zenith angle at the record centre stayed at or above the gas limit all month (60° for SO₂, 90° for NO₂, i.e. polar night); the angle is computed with the Solar Position Algorithm (SPA) as implemented in pvlib;
- `coverage` (coverage gap): all other gaps (few overpasses, clouds and snow, retrieval quality, an annulus without sufficient coverage).

Unobserved months stay in the series as gaps, not zeros.

**Activity.** A month is considered active if the maximum z over the record is not below z_min; a year is active if it contains a window of three observed months with a median maximum z not below z_min (the same window rule as in the persistence criterion). The numbers of active months and years are recorded in the catalogue (`n_months_active`, `n_years_active`, `years_active`). Activity runs (`activity_runs`) consist of observed months belonging to at least one window of three consecutive observed months with a median maximum z not below z_min; unobserved months do not break a run, and runs may cross a year boundary.

**SO₂ product version change.** The switch of the SO₂ product to processor version 02.07 from 16 November 2024 (November 2024 is mixed, only 02.07 from December), which coincides with the move of operational processing to the COBRA algorithm, produces a step in the background and spread. The absolute SO₂ enhancement is therefore compared only within 2019-2024, 2025 is reported separately, and z is computed over the whole period; the processor version of each month is given in property `l2_processor`. NO₂ had 14 version changes over the period; the steps of the median background spread at the changes were compared with the same ratios in months without a change, which does not prove the homogeneity of the NO₂ series.

---

## 8. Attribution and artefact flags

### 8.1. Attribution

A source type was assigned to each cluster from the facility registry. Bases (property `attribution_basis`) in decreasing order of strength:

| Value | Basis |
|---|---|
| `inside_polygon` | registry facilities inside the cluster polygon |
| `within_15km_of_peak` | no facilities inside; up to three nearest facilities within 15 km of the peak |
| `adjacent_field` | the polygon is no farther than one cell (2750·√2 ≈ 3889 m) from a larger attributed cluster of the same gas; the cluster receives its facilities and type, with the link to the neighbour in `attributed_via`; chains are not allowed |
| `urban_overlap` | overlap with built-up areas, type "city" |
| `none` | the cluster remains unattributed |

The record type (`source_type`) is the highest-priority type among the selected facilities, or `mixed` when there are two or more industrial types. Values: `energy`, `metallurgy`, `refining`, `flare` (flaring site), `gas_field` (gas production field), `coal` (coal mining), `city`, `mixed`, `unattributed`; Russian names in `source_type_ru`. A cluster inherits the facilities of its subcores. Attribution is geometric: wind direction was not taken into account. A cluster without a registry facility remains in the catalogue.

### 8.2. Artefact flags

Possible artefacts are marked by flags (property `artefact_flags`); a flagged record remains in the catalogue. Flag thresholds (version 2026-10-09, recorded in `flag_thresholds_version`):

| Flag | Criterion | Gas |
|---|---|---|
| `terrain` | MERIT DEM elevation standard deviation of at least 250 m in the 50-150 km annulus and at least 60 m within the cluster | both |
| `water_ice` | share of water surface and sea in the cluster of at least 0.5 | both |
| `aerosol` | cluster mean absorbing aerosol index of 1.0 or more in at least 30% of the active months with a known index | both |
| `snow` | mean snow fraction in active months of at least 30% | SO₂ |
| `high_sza` | median solar zenith angle of at least 50° in at least half of the active months | SO₂ |
| `regional_bias` | the cluster belongs to one of two groups labelled by expert review of the catalogue | SO₂ |

The regional bias flag was labelled by expert review of the finished catalogue, not by an automatic threshold. It marks the SO₂ clusters of two groups without NO₂, industrial facilities or signs of transport: on the Irtysh between Pavlodar and Omsk (18 clusters) and near Atbasar (23 clusters); the clusters of a group were joined by single linkage with a gap of at most 50 km. Without a new review the rule does not carry over to other regions. The nature of the groups is not established. The values of the criteria behind the flags are recorded in the catalogue (`terrain_std_ring_m`, `terrain_std_m`, `water_ice_share`, `aai_active_share`, `snow_active_share`, `high_sza_active_share` and others).

**Confidence downgrade.** Flags downgrade confidence to "probable" for unattributed and city clusters and for clusters attributed by adjacency; the `regional_bias` flag downgrades it regardless of attribution. The same rule is used in all derived confidence quantities (selection of level t, sensitivity package).

---

## 9. Comparison with external catalogues

Two open global catalogues were used:

| Catalogue | Gas | Version and period | In the computation domain |
|---|---|---|---|
| Beirle et al. (2023), flux divergence method | NOx | version 2, supplement to the paper; one value per source for 05.2018-11.2021 (in kg/s, converted to kt/yr only for emission classes) | 38 sources (17 within the plain, 21 in the buffer) |
| Fioletov et al. (2023) | SO₂ | version 2 in the current release of the dataset with series to 2025 (Fioletov et al., 2026, DOI 10.5067/MEASURES/SO2/DATA406, file `Catalogue_SO2_2025.xls`); annual emissions averaged over 2019-2025 | 24 sources (6 within the plain, 17 in the buffer and Norilsk) |

**Input check.** The Beirle file contains 1139 sources against 1139 declared in the publication. The Fioletov file contains 780 records against 759 in the publication (+2.8%): the publication covers 2005-2021, while the 2025 revision file carries the years 2005-2025.

**Criterion.** An external source was counted as found if its coordinates lie inside a cluster polygon or the cluster centroid or peak lies within 25 km of it (control radius 50 km). A source that was not found but has a connected group of 1-3 persistence raster cells with wmax ≥ z_min within 15 km (below the 4-cell minimum cluster size) is counted separately (status code `near_threshold`); such sources are counted separately from misses, and the identification rule is not adjusted to them. The share found was computed by annual emission class (quartiles over the domain sources) and by position. Source-by-source results are given in Table S1.

**Chance level of matches.** The external sources were rigidly shifted 1000 times by a random vector 150-400 km long, counting the points that stayed inside the computation domain ([`code/py/v3/reference_chance_v350.py`](code/py/v3/reference_chance_v350.py), results in [`data/checks/reference_chance_v350.json`](data/checks/reference_chance_v350.json)). The mean share of shifted sources falling into the acceptance zone (a polygon or 25 km from the peak or centroid) was 16.7% for NOx (5-95%: 5.7-28.6%) and 8.9% for SO₂ (0.0-21.7%), against the observed 100% (38 of 38) and 67% (16 of 24; within the plain 17 of 17 NOx sources and 4 of 6 SO₂ sources were found); no shift reproduced the observed number of matches. Cluster polygons cover 5.0% (NO₂) and 1.1% (SO₂) of the computation domain, and the acceptance zones 10.9% and 6.5%.

**Co-occurrence of the two gases.** An NO₂ cluster and an SO₂ cluster form a pair if their polygons intersect (EPSG:6931) or their peaks lie within 25 km of each other (geodesic distance; control radius 50 km), the same radius as in the criterion above; subcores are not counted ([`code/py/v3/co_occurrence_v350.py`](code/py/v3/co_occurrence_v350.py), results in [`data/checks/co_occurrence_v350.json`](data/checks/co_occurrence_v350.json)). The partner of a cluster within the plain may be a buffer cluster. The chance expectation was obtained in the same way as the chance level of matches: the clusters of one gas within the plain were rigidly shifted 200 times by 150-400 km in a random direction (seed 20261201) while the clusters of the other gas over the whole computation domain stayed fixed, counting the clusters that remained on the plain after the shift by the same area-share rule (section 1.1); in the shift, peak distances are measured in the EPSG:6931 plane ([`code/py/v3/plain_only_v350.py`](code/py/v3/plain_only_v350.py), results in [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json)). A pair is found for 23 of 151 NO₂ plain clusters against an expectation of 5.0% (5-95%: 1.6-8.0%) and for 61 of 111 SO₂ clusters against 12.2% (4.3-27.9%).

Both catalogues are treated as results of other methods, not as the true distribution of sources; the comparison describes agreement between two methods, not catalogue accuracy. For NO₂ the comparison is only partly independent (both catalogues are built from TROPOMI).

---

## 10. Large-emission episodes

Episodes were identified for catalogue clusters from individual overpasses within the cluster window: the cluster polygon extended by 25 km.

**Two normalizations.** (1) The cell anomaly in an overpass is a = (d − c)/s, where d is the difference "overpass minus the monthly median of the cell", and c and s are the median and the interquartile range divided by 1.349 of this difference over the clean cells of the same overpass; an overpass is normalized only if it has at least 1000 clean cells. (2) The largest anomaly in the cluster window for an overpass (`a_max`) is normalized by the distribution of this quantity for the same cluster in the same month of the same year (median and median absolute deviation with the factor 1.4826, at least 8 overpasses of the cluster in that month); the threshold Z is applied to this normalized value (`z_rule`).

**A record** is a pair "cluster, overpass" if the normalized value is at least Z, the share of window cells with an anomaly above 4 does not exceed 0.2 (the patch is compact and does not fill the whole window), and valid cells cover at least half of the window.

**Event.** Records of the same overpass with group centroids no more than 25 km apart were merged into an event (single linkage).

**Interference-free sample.** Records with absorbing aerosol (index of 1 or more over the group) or a nearby fire (a FIRMS fire closer than 10 km to the group centroid or upwind within 25 km, in a ±60° sector around the wind direction) were excluded from the interference-free sample (code `in_quota`; "main sample" before the paper revision of 2026-12-03). An event belongs to the interference-free sample only if all its records do. The symmetry with the mirror control is incomplete: for positive records fire and aerosol are checked over the detected anomaly patch, whereas negative records form no patch and are checked from the cluster centroid and over the window. A fire within 50 km, wind direction and patch elongation remain record attributes.

**Threshold selection.** The threshold Z was selected by a mirror control: the same selection applied to negative anomalies. The ratio of the number of negative events to the number of positive events in the interference-free sample was computed with an exact Poisson 95% interval. Z sweep: 18, 17, 16, 15, 14 for NO₂; 20, 18, 16, 14, 12, 10 for SO₂.

**Tiers** (property `acceptance_tier`):

- "reliable" (`reliable`): the smallest Z of the sweep at which the ratio does not exceed 5%;
- "candidates" (`candidate`): the largest Z not exceeding the reliable threshold with at least 30 events in the interference-free sample; candidates always include the reliable episodes.

If one value of Z meets both conditions, the tiers coincide (NO₂, Z = 17). For SO₂ the two conditions cannot be met together on the set of Z thresholds: the "reliable" tier is set at Z = 20 and the "candidates" tier at Z = 12, and the candidates are a list for review rather than confirmed episodes. The ratio is a lower bound on the share of non-episodes under symmetric noise, not a false discovery rate. The sweep is given in supplementary Table S7 ([`data/tables/tableS7_episode_threshold.csv`](data/tables/tableS7_episode_threshold.csv); Table 2 before the paper revision of 2026-12-03).

**Norilsk** (external reference) is evaluated by the same rule separately, outside the interference-free sample (`tier = external_reference`).

**Wording.** For clusters without an industrial facility, the wording "short-lived plumes in the cluster window" is used instead of "source episode". The integral of the anomaly over the group (`d_sum_mol`, mol) characterizes the patch above the background and is not an emission estimate; for SO₂ it is comparable only within 2019-2024.

---

## 11. Catalogue checks

| Check | What is done | Where the result is |
|---|---|---|
| Null control | clusters on the sign-inverted persistence raster, z_min sweep | Table S8; [`data/checks/null_control_*`](data/checks/) |
| External catalogues | section 9, including 1000 random shifts | Table S1; [`data/checks/reference_chance_v350.json`](data/checks/reference_chance_v350.json) |
| Synthetic signal | a constant Gaussian patch (σ = 4 km) with peak amplitude A was added to the valid overpasses of 2021 and 2022 at 11 sites away from industrial facilities (55.3-70.5°N); the whole chain (monthly median, annulus, z, yearly persistence, cluster identification with the catalogue thresholds) was run unchanged; the signal was counted as recovered if amplitude A produced a cluster containing the site cell or a cell adjacent to it, and A = 0 produced no such cluster | Table S2 |
| Identification threshold and minimum cell count | z_min ±0.2 and ±0.4, minimum of 4 and 8 cells with unchanged persistence rasters; "mutual overlap" means that the intersection covers at least half of the area of each of the two clusters | Table S3 |
| Confidence level in the buffer | t with a 0.1 step, clusters at the base threshold | Table S4 |
| SO₂ version change and shortened series | SO₂ catalogues for 2019-2024 and 2020-2025 with the same criterion (at least two years out of six), without recalibration | Table S5 |
| S versus the classical median absolute deviation | a sample of four months per gas, exact local computation of both measures | Table S6 |
| Episode Z sweep | mirror control, section 10 | Table S7 |
| Spot checks from the review | areas, reference box, null control by latitude belt, number of yearly windows, attribution without adjacency, clusters with exactly two active years, episodes by position | [`data/checks/review_checks_v350.json`](data/checks/review_checks_v350.json) |
| Assigning clusters to the plain | share of the polygon area inside the plain with the Ob Bay water area, sensitivity to the share threshold and the closing radius (section 1.1) | [`data/checks/plain_membership_v350.json`](data/checks/plain_membership_v350.json) |
| Numbers for the plain clusters | the counters of the paper's number registry on clusters assigned to the plain by the membership table; before writing, the same counters on all clusters are compared with the finished reports on the seasonal cycle, the product version change, gas pairs and the review checks | Table 1; [`data/checks/plain_only_v350.json`](data/checks/plain_only_v350.json) |
| Null control under the area-share assignment | the persistence rasters and their sign-inverted copies are segmented at the catalogue thresholds and three steps below, and each cluster is assigned to the plain by area share and by centroid (section 6.2) | [`data/checks/plain_null_control_v350.json`](data/checks/plain_null_control_v350.json) |

The synthetic experiment characterizes the detectability of the chosen signal model, not the instrument detection limit or the catalogue completeness. The monthly layers for the experiment were recomputed on the platform; their z without the added signal differ from the z of the published layers by more than 10⁻⁵ in 20.8% of the (cell, month) pairs for NO₂ and 22.4% for SO₂ (largest difference 3.40 and 3.26), and adding the same signal to the published layers gives the same recovery (section 12). Column descriptions: [`data/tables/README.en.md`](data/tables/README.en.md).

---

## 12. Implementation and provenance

The monthly layers were computed on the Google Earth Engine platform through the Python API; the persistence rasters were downloaded and segmented locally (SciPy, scikit-image). The catalogue chain for a gas runs with a single command ([`code/py/v3/run_catalog_chain.py`](code/py/v3/run_catalog_chain.py)): persistence raster, segmentation, series, attribution, flags, product version marking, null control.

Every layer and derived file carries the parameter hash (`params_hash`), the configuration name (`config_id = v3-default`), the algorithm version (`algorithm_version = 3.5.0`) and the run identifier (`run_id`). The catalogue configuration is split into the segmentation part (thresholds, minimum cell count, persistence mode, number of years, watershed parameters; hash `segmentation_hash`) and the confidence, flag and attribution block; `catalog_hash` covers both. An edit of the block that leaves the clusters unchanged does not rebuild them: the previous hash moves to the `catalog_hash_history` with its date and reason. The full configuration is recorded in the header of the catalogue GeoJSON (member `config`) and of the episode files.

| Gas | Layer `params_hash` | `catalog_hash` | `segmentation_hash` |
|---|---|---|---|
| NO₂ | `a1adbc8364dbb99e…` | `90a1152d35409dc5…` | `1bb9168badd75d33…` |
| SO₂ | `572a18faa81e…` | `4ae308804df6a7e8…` | `75e9bb4889dcc640…` |

**Limit of bit-for-bit reproducibility.** Rerunning the chain from the saved monthly layers to the catalogue with the same code reproduced the catalogue bit for bit, except for the date attributes and the hashes derived from them. An independent recomputation of the monthly layers themselves on the platform is not bit-for-bit: in the synthetic signal experiment z differed by more than 10⁻⁵ in 20.8% of the (cell, month) pairs for NO₂ and 22.4% for SO₂, with largest differences of 3.40 and 3.26, probably because of the histogram median reducer (section 4). Reproduction of the catalogue therefore rests on the saved layers (public as GEE assets, see [`REPRODUCE.en.md`](REPRODUCE.en.md)).

---

## 13. What the catalogue does not contain

- Emission estimates. The catalogue contains column enhancements over the background; the episode property `d_sum_mol` is an integral of the anomaly, not an emission.
- A probabilistic interpretation of z: z is not a significance level.
- Ground truth: the external catalogues and the list of known events describe agreement between methods.
- An identity "cluster = source": a cluster may combine several facilities, and large clusters merge into agglomerations; a change in the number of clusters is not read as a change in the number of sources.
- Directional (wind-based) attribution: attribution is geometric.
