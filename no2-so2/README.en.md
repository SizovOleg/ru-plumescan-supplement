# RU-PlumeScan, part 2: persistent NO₂ and SO₂ sources

**Catalogue of persistent nitrogen dioxide and sulfur dioxide sources over the West Siberian Plain from TROPOMI/Sentinel-5P data, 2019-2025, algorithm version 3.5.0.**

[Русская версия](README.ru.md) · [Methodology](METHODS.en.md) · [Reproduction](REPRODUCE.en.md) · [Part 1: methane](../README.md)

This part of the repository holds the data, source code and methodology description accompanying the paper on the catalogue of persistent NO₂ and SO₂ sources. The catalogue is built from monthly layers of the normalized column enhancement over a local background and from a persistence criterion evaluated within each calendar year; it comes with the monthly series of every record and a list of large-emission episodes identified from individual overpasses.

---

## Contents

| Section | What it holds |
|---|---|
| [`data/catalog/`](data/catalog/) | catalogue of NO₂ and SO₂ clusters and sectors: GeoJSON (polygons and the full configuration) and CSV (the same properties without geometry) |
| [`data/series/`](data/series/) | monthly series of every catalogue record, 84 months, CSV |
| [`data/episodes/`](data/episodes/) | large-emission episodes with their tiers, CSV and GeoJSON |
| [`data/tables/`](data/tables/README.en.md) | Table 1 of the paper and supplementary Tables S1-S9 as CSV |
| [`data/checks/`](data/checks/) | check reports: null control, synthetic signal, sensitivity, shortened SO₂ series, comparison with external catalogues; the table assigning clusters to the plain and the Ob Bay and Taz Bay water outline, the numbers for the plain clusters and the intermediate reports they rest on (seasonal cycle, product version change, gas pairs, appeared and disappeared clusters, L2 processor versions), the null control under the area-share assignment |
| [`figures/`](figures/) | Figures 1-4 of the paper (PNG at 300 dpi and SVG) and their provenance file |
| [`data/DATA_DICTIONARY.en.md`](data/DATA_DICTIONARY.en.md) | dictionary of the catalogue, series and episode properties |
| [`METHODS.en.md`](METHODS.en.md) | methodology: data, background, persistence criterion, cluster identification, attribution, flags, episodes, checks |
| [`REPRODUCE.en.md`](REPRODUCE.en.md) | how to verify the package and reproduce the results |
| [`code/`](code/) | the Python code that built the layers, catalogue, series, episodes and the paper's numbers, and the package scripts |

**Interactive map:** https://nodal-thunder-481307-u1.projects.earthengine.app/view/plumech4westsib (select the gas in the panel or in the address: [`#gas=NO2;`](https://nodal-thunder-481307-u1.projects.earthengine.app/view/plumech4westsib#gas=NO2;), [`#gas=SO2;`](https://nodal-thunder-481307-u1.projects.earthengine.app/view/plumech4westsib#gas=SO2;); add `lang=en;` for the English interface).

---

## Catalogue at a glance

| Quantity | NO₂ | SO₂ |
|---|---|---|
| Area of the plain / of the computation domain with the 300 km buffer | about 2.90 / 5.69 million km² | same |
| Clusters in total | 243 | 297 |
| on the plain / in the 300 km buffer / external reference (Norilsk) | 151 / 89 / 3 | 111 / 182 / 4 |
| the same by the catalogue property `position` (centroid) | 137 / 103 / 3 | 109 / 184 / 4 |
| main (8+ cells) / small (4-7 cells) clusters | 134 / 109 | 98 / 199 |
| on the plain: main / small | 88 / 63 | 25 / 86 |
| confident / probable | 165 / 78 | 159 / 138 |
| on the plain: confident / probable | 132 / 19 | 87 / 24 |
| Sectors (separate records, not counted as clusters) | 30 (14 on the plain) | 11 (2 on the plain) |
| Persistence threshold z_min | 2.8 | 1.8 |
| Cluster area, thousand km² | 289.8 (163.6 on the plain) | 62.9 (8.5 on the plain) |
| Clusters active in all 7 years | 74 (45 on the plain) | 92 (29 on the plain) |
| Attributed (type other than "unattributed") | 148 | 107 |
| of which direct facility or urban attribution without adjacency | 107 (44.0%; 68 of 151 on the plain) | 52 (17.5%; 19 of 111 on the plain) |
| Episodes: records / events | 133 / 122 | 56 / 46 (plus 4 Norilsk records) |
| Episodes: tiers | "reliable" = "candidates", Z = 17 | "reliable" Z = 20 (10 events), "candidates" Z = 12 |
| Episodes in the interference-free sample (events) | 52 | "reliable" 8, "candidates" 40 |
| on the plain: events / records | 49 / 52 | 18 / 20 (4 "reliable", 14 "candidates" only) |
| on the plain: events in the interference-free sample | 19 | 15 (3 "reliable", 12 "candidates") |
| External catalogue in the domain: found / 1-3 cell group | Beirle et al. (2023): 38 of 38 / 0 | Fioletov et al. (2023, 2026): 16 of 24 / 8 |
| on the plain: found | 17 of 17 | 4 of 6 |
| Chance level of found sources for 1000 shifts of 150-400 km | 16.7% | 8.9% |

Unmarked numbers refer to the whole computation domain, numbers marked "on the plain" to the plain clusters: a cluster belongs to the plain if at least one third of its polygon area lies inside the plain together with the Ob Bay and Taz Bay water area ([METHODS, section 1.1](METHODS.en.md); membership table [`data/checks/plain_membership_v350.csv`](data/checks/plain_membership_v350.csv)). External sources are assigned to the plain by the location of the point. The Results section and Table 1 of the paper report the plain clusters; for the whole computation domain the paper gives the number of clusters, the thresholds, the validation checks and the episodes, and the full catalogue composition over the whole domain is given in supplementary Table S9. The number of clusters with the centroid inside the plain (137 and 109), the composition by size and by confidence, the area, the sectors, the clusters active in all seven years, the attribution and direct attribution over the whole computation domain, the number of SO₂ episode records (56), and the number of sectors on the plain are not given in the paper text; the other numbers of the table match the paper (the paper rounds the chance level to about 17% and 9%). The script [`code/py/supplement/verify_no2_so2.py`](code/py/supplement/verify_no2_so2.py) recomputes them from the package files (see "Package verification").

### Why the application and the series have 273 and 308 records while the paper reports 243 and 297 clusters

The catalogue stores two levels of records (property `level`): clusters (`field`) and sectors (`subcore`), the parts of a merged cluster around a separate peak ([METHODS, section 6.1](METHODS.en.md)). The paper counts clusters only: 243 for NO₂ and 297 for SO₂ over the whole computation domain, of which 151 and 111 are on the plain. The catalogue files, the monthly series and the application layers hold all records: 243 + 30 = 273 for NO₂ and 297 + 11 = 308 for SO₂. To obtain the paper's numbers, filter the records by `level = field`, and for the results on the plain also by the membership table `data/checks/plain_membership_v350.csv` (`class_article = plain`). The catalogue property `position` describes the centroid location of a cluster (`inside_region` for 137 and 109 clusters) and is not used to select the plain clusters.

### Names in the paper and codes in the files

The codes in the data files and in the Google Earth Engine assets and the names used in the paper and in the package documents:

| What | Code in the files | Name in the paper and in the package documents |
|---|---|---|
| cluster size | `tier = catalogue` (catalogue) | main cluster (8+ cells) |
| cluster size | `tier = candidate` (catalogue) | small cluster (4-7 cells) |
| catalogue record level | `level = field` / `level = subcore` | cluster (243 and 297) / sector (30 and 11; 273 and 308 records in total) |
| episodes free of nearby fires and absorbing aerosol | `in_quota = True` (episodes) | in the interference-free sample |
| episode tiers | `acceptance_tier = reliable` / `candidate` (episodes) | "reliable" tier / "candidates" tier (screening list for review) |
| external SO₂ source not found (8 sources) | `status = near_threshold` (`checks/reference_comparison.json`, Table S1) | 1-3 cell group below the 4-cell minimum cluster size |
| monthly series row | a row of `monthly_{gas}_2019-2025.csv` | monthly cluster record |
| tables | `data/tables/*.csv` | in the paper Table 1 (composition of the plain clusters); supplementary Tables S1-S9 (S9: catalogue composition over the whole computation domain, the `*_computation_domain` columns of `table1_catalog_composition.csv`), of which the paper text cites Table S1 |

In the episode files the column `tier` means something else: `source` (a catalogue cluster) or `external_reference` (Norilsk); the cluster size there is in `source_tier`. All fields: [data dictionary](data/DATA_DICTIONARY.en.md).

---

## Figures of the paper

| File | Figure of the paper | Content |
|---|---|---|
| [`figures/fig2_sources_map_300dpi.png`](figures/fig2_sources_map_300dpi.png), `.svg` | Fig. 1 | persistent NO₂ and SO₂ sources of the catalogue for 2019-2025 on the West Siberian Plain: a) NO₂; b) SO₂; clusters of the 300 km buffer and of the external reference are shown in grey |
| [`figures/fig3_seasonal_cycle_300dpi.png`](figures/fig3_seasonal_cycle_300dpi.png), `.svg` | Fig. 2 | seasonal cycle of the normalised enhancement by source type for the plain clusters: a) NO₂; b) SO₂; c) absolute SO₂ enhancement at Norilsk (external reference), with the season after the switch to the COBRA algorithm in November 2024 highlighted |
| [`figures/fig4_episodes_map_300dpi.png`](figures/fig4_episodes_map_300dpi.png), `.svg` | Fig. 3 | large emission episodes by tier at the plain clusters for 2019-2025: a) NO₂; b) SO₂; events at buffer clusters only are shown in grey |
| [`figures/fig5_reference_match_300dpi.png`](figures/fig5_reference_match_300dpi.png), `.svg` | Fig. 4 | comparison of the identified clusters with external point-source catalogues: a) NOx (Beirle et al., 2023); b) SO₂ (Fioletov et al., 2023, 2026) |

The "Content" column gives the figure captions of the paper in translation. The file names keep the numbering of the working repository: file `fig2` gives Fig. 1 of the paper, and so on. The plain clusters in the figures are selected by the membership table. The labels are in Russian: on both maps the cluster at the Reftinskaya power plant is labelled «Екатеринбург» (Yekaterinburg; the paper text names the cluster after the plant, as the merged cluster of the Reftinskaya power plant and Yekaterinburg), and the merged NO₂ cluster of Ekibastuz and Pavlodar is labelled «Экибастуз, Павлодар-Аксу» (Ekibastuz, Pavlodar-Aksu). The figure scripts, their inputs and sha256 values are recorded in [`figures/figures_provenance.json`](figures/figures_provenance.json) (the figure number in the paper is given in the `paper_figure` field and the file number in `figure`; the file also has the entry of the pipeline diagram `fig1_pipeline`, which is part of neither the paper nor the package); to rebuild the figures, see [`REPRODUCE.en.md`](REPRODUCE.en.md), section 3.

---

## Layers in Google Earth Engine

All assets are publicly readable. Prefix: `projects/nodal-thunder-481307-u1/assets/RuPlumeScan/v3/`.

| Asset | Content |
|---|---|
| `monthly_NO2_v350`, `monthly_SO2_v350` | collections of monthly layers, 84 rasters each (`NO2_2019_01` ... `NO2_2025_12`): median, enhancement, z, background M, spread S, number of overpasses, solar angle, observed flag |
| `app_v350/pers_{NO2,SO2}_2019-2025` | persistence rasters wmax |
| `app_v350/pers_{NO2,SO2}_2019-2025_neg` | sign-inverted persistence rasters (null control) |
| `app_v350/sources_{NO2,SO2}_2019-2025` | catalogue (the same records as in `data/catalog/`) |
| `app_v350/series_{NO2,SO2}_2019-2025` | monthly series |
| `app_v350/episodes_{NO2,SO2}_2019-2025` | episodes |
| `app_v350/refs_NO2_beirle2023`, `app_v350/refs_SO2_fioletov2023` | external catalogue sources in the computation domain with the comparison results |
| `app_v350/area_outline` | outline of the computation domain (the plain and the 300 km buffer) |

---

## Citation

When using the catalogue, please cite the paper and this repository. Machine-readable metadata is in [`../CITATION.cff`](../CITATION.cff).

## Licences

- **Source code** ([`code/`](code/)): MIT, see [`../LICENSE`](../LICENSE).
- **Data** ([`data/`](data/)): CC BY 4.0, see [`LICENSE-DATA`](LICENSE-DATA), with the exceptions listed there and below.

### Third-party sources used

The licences were checked at the data holders' pages on 2 December 2026. This is a summary for users, not legal advice.

| Source | Licence | Role |
|---|---|---|
| TROPOMI/Sentinel-5P L3 OFFL NO₂, SO₂ and absorbing aerosol index (Copernicus, EU/ESA; Google Earth Engine catalogue) | Legal Notice on the use of Copernicus Sentinel Data and Service Information: free and open access, attribution "Contains modified Copernicus Sentinel data" | input measurements, aerosol diagnostics |
| ERA5-Land (ECMWF, Copernicus Climate Change Service), hourly data and daily aggregates | CC BY 4.0 | snow cover, wind for episodes |
| GHSL SMOD R2023A (European Commission, JRC) | CC BY 4.0 | built-up mask |
| Global Power Plant Database (WRI), version 1.1.0 in Google Earth Engine | CC BY 4.0 | power plants in the background mask and the attribution registry |
| VIIRS DNB monthly composites, stray-light corrected (Earth Observation Group, Colorado School of Mines; `NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG`) | CC BY 4.0 under the holder's terms (the Google Earth Engine catalogue lists public domain) | bright night-time lights as a proxy for flaring |
| MERIT DEM v1.0.3 (Yamazaki Lab, University of Tokyo) | CC BY-NC 4.0 or ODbL 1.0, at the user's choice | terrain diagnostics (`terrain` flag) |
| JRC Global Surface Water v1.4 (European Commission, JRC; Google) | free use without restriction, citation required | water surface diagnostics (`water_ice` flag) |
| FIRMS MODIS active fires (NASA LANCE) | NASA open data, no restrictions | fires near episodes |
| Beirle et al. (2023), catalogue of NOx point sources, version 2 (WDCC/DKRZ) | CC BY 4.0 | comparison (Table S1) |
| Fioletov et al. (2023), catalogue of SO₂ sources, version 2; dataset Fioletov et al. (2026), DOI 10.5067/MEASURES/SO2/DATA406 (MSAQSO2L4, NASA GES DISC) | NASA data policy, no restrictions, citation required (the dataset record states no explicit licence) | comparison (Table S1) |
| Global Coal Mine Tracker (Global Energy Monitor) | CC BY 4.0 | coordinates of a few coal mines in the registry |
| OpenStreetMap | ODbL 1.0 | coordinates of individual registry facilities checked by hand |
| pvlib python (implementation of the SPA algorithm) | BSD-3-Clause | noon solar angle for the gap type |

Special cases:

- **Terrain (MERIT DEM).** The catalogue properties `elev_mean_m`, `terrain_std_m` and `terrain_std_ring_m` (mean elevation and elevation standard deviation in the cluster and in the annulus) are derived from MERIT DEM. The holder licenses derived data under CC BY-NC 4.0 or ODbL 1.0, so these three properties are subject to the MERIT DEM terms, not to CC BY 4.0. The `terrain` flag and the `terrain_caveat` property are conclusions of the catalogue.
- **External catalogues.** Table S1 and `data/checks/reference_comparison.json` contain the names, coordinates and emissions of external catalogue sources in the computation domain together with the comparison results. The Beirle et al. (2023) extract is distributed under CC BY 4.0 with a reference to the dataset (doi:10.26050/WDCC/No_xPointEmissionsV2). The Fioletov et al. (2023, 2026) extract is used under the NASA data policy (doi:10.5067/MEASURES/SO2/DATA406); CC BY 4.0 applies to the comparison results. Changes: subset to the computation domain, selected columns, SO₂ annual emissions averaged over 2019-2025.
- **Facility registry.** The catalogue contains only the names and types of the facilities assigned to clusters (property `objects`), without coordinates. The code [`code/py/v3/build_registry.py`](code/py/v3/build_registry.py) records the coordinates of about twenty facilities checked by hand against OpenStreetMap and the Global Coal Mine Tracker, with a reference to the source record.

---

## Data availability

Distributed here: the catalogue (GeoJSON and CSV), the monthly series, the episodes, Table 1 and the figures of the paper, the supplementary tables, the check reports and the code. The monthly layers and persistence rasters are open in Google Earth Engine (section above).

Not distributed:

- **the facility registry and the industrial facility mask** used for the background and the attribution; their composition is described in [METHODS, section 3](METHODS.en.md), and the facilities of each cluster are listed in the `objects` property;
- **the full external catalogue files**; they are available from the holders at the DOIs above, and the extract for the computation domain is in Table S1;
- **the persistence rasters and monthly layers as files**; they are available as Google Earth Engine assets;
- **the sample behind Table S6** (exact local computation of S and of the median absolute deviation): the package contains the resulting table and the script that produced it.

---

## Important caveats

**1. z is not a significance level.** The normalized enhancement z is not interpreted as a number of standard deviations or as a probability; the threshold z_min was selected by the null control ([METHODS, section 6.2](METHODS.en.md)).

**2. No emission estimates are given.** The catalogue contains column enhancements over the background. The episode property `d_sum_mol` is an integral of the anomaly over the background, not an emission.

**3. External catalogues are not ground truth.** The comparison with Beirle et al. (2023) and Fioletov et al. (2023, 2026) describes agreement between methods. The chance level of matches for 1000 rigid shifts of the external sources by 150-400 km is 16.7% for NOx and 8.9% for SO₂ (`data/checks/reference_chance_v350.json`). For NO₂ the comparison is only partly independent: both catalogues are built from TROPOMI.

**4. A cluster is not a source.** A cluster may combine several facilities, large clusters merge into agglomerations (NO2-F001 covers 4329 cells), and 95 of 243 NO₂ clusters (39%) and 190 of 297 SO₂ clusters (64%) are unattributed (63 of 151 and 83 of 111 on the plain). Attribution is geometric; wind direction is not taken into account.

**5. SO₂ product change in November 2024.** Since 16 November 2024 the SO₂ product has been generated by processor 02.07. Absolute SO₂ enhancements are comparable only within 2019-2024; the processor version of each month is recorded in the series (`l2_processor`).

**6. SO₂ regional bias.** 41 SO₂ clusters (18 on the plain) in two areas (the Irtysh between Pavlodar and Omsk, and Atbasar) carry the `regional_bias` flag: the evidence points to a one-sided retrieval bias rather than a source. The clusters remain in the catalogue with reduced confidence.

**7. SO₂ "candidates" episodes are not confirmed episodes.** On the set of Z thresholds the two selection conditions cannot be met together: a mirror-control ratio of at most 5% and at least 30 events in the interference-free sample; the "candidates" tier (Z = 12) is a list for review.

**8. Internal strings in file headers.** The catalogue, series, episode and check report files are published byte for byte as the pipeline wrote them, because their sha256 values are recorded in the paper's number registry and in the check reports and are verified by the package check. The configuration in the headers contains internal notes in Russian (decision dates, names of intermediate files); they do not affect the data.

**9. Assignment to the plain near the boundary is conditional.** The one-third area threshold and the Ob Bay and Taz Bay outline are assumptions; a cluster is counted whole, including the part outside the boundary (81.5% and 88.1% of the total area of the plain clusters lies inside the plain with the bay). Cluster confidence and the thresholds z_min and t come from the catalogue, where they were obtained by centroid position; the episode thresholds, the chance level of matches with the external catalogues and the sensitivity estimates were obtained over the whole computation domain, including the buffer with a worse NO₂ null control (32.6% against 2.6% for the plain clusters). The merged cluster of the Reftinskaya power plant and Yekaterinburg is assigned to the plain as a whole, although the Yekaterinburg sector lies outside the boundary.

---

## Package verification

```
python no2-so2/code/py/supplement/verify_no2_so2.py
```

Without access to Earth Engine, the script checks the sha256 of the data files against the paper's number registry, recomputes from the files themselves the paper's numbers for the whole computation domain and for the plain clusters, and the tables, checks the membership table, the null control under the area-share assignment and the figures against their provenance file, and checks the code against `code/MANIFEST.json` and against the script sha256 values recorded in the reports. Expected result: `336 из 336 проверок пройдены` (336 of 336 checks passed; the script reports in Russian). Details: [`REPRODUCE.en.md`](REPRODUCE.en.md).
