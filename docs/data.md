# Requirements and data

Packages needed and where to get each input file. Back to the [README](../README.md).

## Requirements

R ≥ 4.2 and these packages:

```r
install.packages(c("dplyr", "tidyr", "readr", "purrr", "stringr", "ggplot2",
                   "forcats", "scales", "yaml", "readxl", "igraph", "matrixStats",
                   "cluster", "lme4", "mclogit", "nnet", "Rcpp", "glmmTMB",
                   "patchwork", "ggrepel", "ragg", "sf", "sandwich", "survival", "foreign",
                   "brglm2", "rstanarm", "loo", "bayesplot"))
```

`glmmTMB` fits the main models. `sandwich`, `survival`, `foreign` and `brglm2` are
used by `analysis/regression_robustness.R`; `rstanarm`, `loo` and `bayesplot` only by
`analysis/regression_bayes.R`.

`Rcpp` (plus a C++ compiler) is needed only for valued REGE
(`roles: method: valued`). On macOS run `xcode-select --install` once.

## Data

Raw data are **not** included: some files exceed GitHub's size limit, and
several sources do not allow redistribution. Download them into `data/raw/`
using the file names in `config.yml`:

| File (in `data/raw/`) | Source |
|---|---|
| `bilat_mig.csv` | Abel & Cohen bilateral migration flow estimates, total flows, earlier figshare release (used by `config.yml`; see [Migrant flow releases](#migrant-flow-releases)). Column `da_pb_closed` |
| `bilat_mig_v8.csv` | Same series, figshare version 8 (26 Mar 2025), [doi:10.6084/m9.figshare.7731233.v8](https://doi.org/10.6084/m9.figshare.7731233.v8), file `bilat_mig.csv` renamed (used by `configs/config_flows_v8.yml`) |
| `unhcr_flows_latest.csv` | UNHCR forced displacement flow data, current release; written by `data_prep/get_unhcr_flows.R` (see below). Default refugee data: column `refugees`, 1990–2020 |
| `legacy/UNHCR_Flow_Data_REF.csv` | Older UNHCR extract of refugee arrivals used in the first drafts (dataset `unhcr_legacy`); all of its flows are in the current release unchanged |
| `WPP2022_Demographic_Indicators_Medium.csv` | UN World Population Prospects 2022, [population.un.org/wpp](https://population.un.org/wpp/) |
| `GDP_Global_1990_2021.csv` | World Bank WDI, GDP per capita (current US$), `NY.GDP.PCAP.CD`, DataBank CSV export |
| `spei01-annual-{min,max,mean}{,-cv}.csv` | SPEIbase v2.9 (Beguería et al.), SPEI-01 aggregated to country-year annual min / max / mean and their coefficients of variation |
| `GEDEvent_v22_1.csv` | UCDP Georeferenced Event Dataset v22.1, [ucdp.uu.se/downloads](https://ucdp.uu.se/downloads/) |
| `emdat_public_1990-2020.xlsx` | EM-DAT public export 1990–2020, [emdat.be](https://www.emdat.be/) |
| `spei12.nc`, `spei48.nc` | SPEIbase v2.9 gridded SPEI, 0.5°, [spei.csic.es/spei_database_2_9](https://spei.csic.es/spei_database_2_9) (`nc/spei12.nc`, `nc/spei48.nc`) |
| `ne_10m_admin_0_countries/` | Natural Earth 1:10m admin-0 countries (unzipped), [naturalearthdata.com](https://www.naturalearthdata.com/downloads/10m-cultural-vectors/10m-admin-0-countries/) |
| `new_gdp_percapita_rows.csv` | GDP per capita for five territories missing from WDI (Anguilla, British Virgin Islands, Cook Islands, Montserrat, Palestine); fills gaps only |
| `spei_country_year.csv` | written by `data_prep/build_spei_country.R` (see below) |
| `wdi_agri_share.csv` | World Bank WDI, agriculture, forestry and fishing value added (% of GDP), `NV.AGR.TOTL.ZS`, reshaped to `iso3, year, agri_share` (only for `configs/config_drought_agriculture.yml`) |

### Migrant flow releases

Guy Abel updates the bilateral flow estimates when the UN releases new migrant
stock and population data. Two releases of the total-flow series are kept side by
side, so results can be compared:

| | `bilat_mig.csv` (earlier release) | `bilat_mig_v8.csv` (current release) |
|---|---|---|
| figshare record | [Bilateral international migration flow estimates](https://doi.org/10.6084/m9.figshare.7731233), version not recorded | [version 8](https://doi.org/10.6084/m9.figshare.7731233.v8), 26 Mar 2025 |
| UN inputs | not recorded | International Migrant Stock 2024, World Population Prospects 2024 |
| Countries per period | 225 (1990-2000), 226 (2005), 229 (2010-2015) | 228 (1990-2005), 230 (2010-2015) |
| Rows | 307,833 | 313,736 |
| MD5 | `85183403e808b372d1be9e74c3e2ef93` | `e5f4a0079a8102aaacb120eb00b5256b` |
| Config | `config.yml` (outputs in `output/`) | `configs/config_flows_v8.yml` (outputs in `output_flows_v8/`) |

Both files have the same columns (`year0, orig, dest` and six estimation methods;
the pipeline uses `da_pb_closed`). `year0` is the first year of the five-year
period: `year0 = 2010` holds the 2010-2015 flows, labelled period 2015 in the outputs.
The series is part of the figshare collection
[doi:10.6084/m9.figshare.c.4470464](https://doi.org/10.6084/m9.figshare.c.4470464);
the country list is [doi:10.6084/m9.figshare.21408174](https://doi.org/10.6084/m9.figshare.21408174).
Version 8 adds Curacao, Sint Maarten and Taiwan (Taiwan, `TWN`, is not in
`data_ref/country_list.csv` yet).

How much the release matters (pseudo-Bayesian flows, compared 4 Dec 2026):

| Period | Total flows, earlier / v8 (million) | Correlation of log flows | Backbone corridors in both | Countries in the same direction class |
|---|---|---|---|---|
| 1990-1995 | 72.7 / 71.7 | 0.90 | 58% | 84% |
| 1995-2000 | 71.4 / 68.7 | 0.91 | 57% | 83% |
| 2000-2005 | 76.3 / 79.2 | 0.92 | 60% | 86% |
| 2005-2010 | 89.0 / 89.5 | 0.93 | 62% | 85% |
| 2010-2015 | 97.5 / 99.9 | 0.92 | 62% | 86% |
| 2015-2020 | 101.2 / 106.2 | 0.92 | 54% | 82% |

Totals are similar, but 38-46% of the backbone corridors (each origin's corridors
carrying at least 10% of its net outflow) change between releases. Run the
pipeline on both before reporting roles:

```sh
Rscript run_pipeline.R                              # earlier release
Rscript run_pipeline.R configs/config_flows_v8.yml  # version 8
```

A sex-specific series also exists (`bilat_mig_sex.csv`, figshare
[doi:10.6084/m9.figshare.12845711.v5](https://doi.org/10.6084/m9.figshare.12845711.v5),
26 Mar 2025, International Migrant Stock 2024 and World Population Prospects 2022
inputs, collection [doi:10.6084/m9.figshare.c.5800838](https://doi.org/10.6084/m9.figshare.c.5800838)).
It has one row per corridor, period and sex and is not used by the pipeline.

### UNHCR flow data

The refugee data come from UNHCR's current release. Run once from the repository root:

```sh
Rscript data_prep/get_unhcr_flows.R           # installs UNHCR's `refugees` R package
Rscript data_prep/get_unhcr_flows.R github    # or: reads the data files from UNHCR's GitHub repository
```

This takes the package's `flows` table (one row per origin × asylum country × year),
adds resettlement and returns from its `solutions` table, drops rows without a
country code on both sides (unknown origin, stateless, Tibetan), and writes
`data/raw/unhcr_flows_latest.csv` plus a `_README.txt` recording the package
version, download date and the years covered by each column:

| Column | New arrivals / applications |
|---|---|
| `refugees` | refugee arrivals: group (prima facie) recognitions and temporary protection |
| `asylum_seekers` | new individual asylum applications (20–37 reporting countries before 2000, 137 from 2000) |
| `refugee_like` | people in refugee-like situations (not included in `refugees`) |
| `oip` | other people in need of international protection (from 2018) |
| `resettlement` | refugees resettled to a third country (not used by default) |
| `returned_refugees` | refugee returns to the country of origin (not used by default) |

`refugees` and `asylum_seekers` do not double count: the first is group recognition,
the second individual applications. High-income asylum countries record almost
no `refugees`; their inflows are asylum applications.

Three datasets in `config.yml` read UNHCR data:

- `unhcr` (default): refugee arrivals, 1990–2020.
- `unhcr_displacement`: refugee arrivals + refugee-like + asylum applications + OIP, 2000–2020. Add it to `run:` to include it.
- `unhcr_legacy`: the older extract `data/raw/legacy/UNHCR_Flow_Data_REF.csv` used in the first drafts. All 2,444 of its flows are in the current release with the same values, and the roles and models are identical.

`data_ref/country_list.csv` is the Abel & Cohen country reference list.
`data_ref/country_name_crosswalk.csv` maps country-name spellings used by the
different sources to ISO3 codes; add a row there if a name is reported as
unmatched during a run.

## Country locations

`data_ref/country_location.csv` (latitude, longitude, land borders) comes from the open
[world-countries](https://github.com/mledoze/countries) dataset, under the Open Database License.
