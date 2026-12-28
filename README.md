# Transportation noise exposure in Mississippi

Code for the paper on how residents are placed on the US Bureau of Transportation Statistics (BTS) National
Transportation Noise Map in Mississippi. The scripts reproduce every table and every number reported in the paper.

## Data

All inputs are public. Put them in `data/raw/` in these sub-folders:

| Folder | Data | Source |
|---|---|---|
| `bts_noise/conus_2016_2022/` | BTS National Transportation Noise Map, CONUS road, rail, aviation and combined zips, 2016–2022 releases | https://www.bts.gov/geospatial/national-transportation-noise-map |
| `census_blocks_2020/` | 2020 TIGER/Line blocks, Mississippi (`tl_2020_28_tabblock20.zip`) | https://www2.census.gov/geo/tiger/TIGER2020/TABBLOCK20/ |
| `census_decennial_2020/pl_p2_blocks_ms/` | 2020 Census PL 94-171 table P2 by block, one JSON per county | https://api.census.gov/data/2020/dec/pl |
| `census_tiger/` | 2020 counties (`counties/`); 2020 and 2022 roads and rails (`roads/2020/`, `roads/2022/`) | https://www2.census.gov/geo/tiger/ |
| `usa_structures/` | USA Structures, Mississippi | https://gis-fema.hub.arcgis.com/pages/usa-structures |
| `nps_sound_model/` | NPS geospatial sound model, summer daytime existing L50 | https://irma.nps.gov/DataStore/Reference/Profile/2217356 |
| `usda_ruca/` | 2020 Rural-Urban Commuting Area codes, tracts | https://www.ers.usda.gov/data-products/rural-urban-commuting-area-codes |

## Code

R 4.6.2; package versions in `renv.lock`. Run the scripts in order from the repository root:

```
for s in R/[01]*.R; do Rscript "$s" || break; done
```

| Script | Does |
|---|---|
| `01_noise_layers.R` | Mississippi noise rasters |
| `02_blocks_buildings.R` | 2020 blocks, residents and residential buildings |
| `03_block_covariates.R` | block covariates |
| `04_registration.R` | registration of the noise rasters |
| `05_building_variants.R` | building-sampled assignment versions |
| `06_block_histograms.R` | 1 dB exposure histograms per block |
| `07_assignments.R` | residents counted under each assignment rule |
| `08_contrast_design.R` | between-unit share of exposure variance |
| `09_rankings.R` | tract and county rankings |
| `10_burden.R` | burden reconstruction |
| `11_rr_replication.R` | port of the Rojas-Rueda (2026) burden pipeline |
| `12_summary.R` | ratios, decomposition and strata |
| `13_map_summaries.R` | per-level and block-group summaries |
| `14_tables.R` | writes `results/` |

`functions.R` holds shared functions.

## Results

- `results/tables/`: Tables 1–5 and S1–S18.
- `results/values/`: full-precision values quoted in the text.

## Licence

MIT. The data keep their providers' terms.
