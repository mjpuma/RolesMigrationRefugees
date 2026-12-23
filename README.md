<p align="center"><img src="assets/migration_network_roles_logo.webp" width="360" alt="Migration and Refugee Network Roles research software logo"></p>

# RolesMigrationRefugees

Code for a manuscript in preparation by Zurek-Ost, Hood, Puma, Muneepeerakul,
Traff and Johnson on the roles of countries in international **refugee** and **migrant**
networks. The analysis has three steps:

1. Build a network of flows between countries for each year or period.
2. Assign each country a role. Refugees and asylum seekers: **direction classes** on flows of at least
   100 people a year (sender only, two-way, receiver only, no substantial flow). Migrants: **valued
   regular equivalence** (White's REGGE) on gross flows, since 18 December 2026; see
   [REGE formula](#rege-formula-changed-18-december-2026). Manuscript drafts up to v8 use sources and
   principal destinations on the backbone of net flows instead.
3. Relate those roles, and changes of role, to conflict, income, drought and other disasters.

## REGE formula (changed 18 December 2026)

**If you used `src/rege_valued.cpp` before this date, rerun your analysis.** The file was labelled
White's REGGE, the method in UCINET, but its denominator was a different one. The calculation itself
was correct; the label was not.

For each pair of countries, REGE adds up the matched flows and divides by a total:

| | Divides by | Also known as | One flow of 100 against one of 10 |
|---|---|---|---|
| **Now (default)** | total flows of the two countries | White's program REGGE.FOR (1985); `REGE.for` in the R package blockmodeling | 0.18 |
| Before | the larger flow in each matched pair | REGGE-OC: White & Reitz's 1985 formula as published by Faust (1988, eq. 2, p. 327) and corrected by Žiberna (2008, pp. 68-69); `REGE.FC` in blockmodeling | 0.10 |

* To get the old version: `rege_valued_cpp(..., max_denominator = TRUE)`.
* The difference in words (Žiberna 2008, pp. 68-70): in White's REGGE a tie is fully matched by any
  equal or larger tie to an equivalent partner; in REGGE-OC the two ties must be equal. White
  confirmed the REGGE formula to Žiberna (his note 16).
* References: Faust, K. (1988). Comparison of methods for positional analysis: structural and general
  equivalences. Social Networks 10, 313-341. White, D. R. (1985). REGGE.FOR. White, D. R. & Reitz,
  K. P. (1985). Measuring role distances: structural, regular and relational equivalences.
  Unpublished manuscript, UC Irvine. Žiberna, A. (2008). Direct and indirect approaches to
  blockmodeling of valued networks in terms of regular equivalence. Journal of Mathematical
  Sociology 32, 57-84. https://doi.org/10.1080/00222500701790207
* Checks: equal to White's FORTRAN code to rounding error; reproduces the correlations of
  J. Johnson's UCINET 6.841 run on a 10-country test (0.931 and 0.939); 113 of 122 countries fall in
  the same cluster as in his 2010 figure (before: adjusted Rand index 0.36, now 0.80).
* What it changes: with the old version the migrant flows showed no groups (average silhouette
  0.02 to 0.03 for 2010-2015); now 0.16 to 0.32. This is still weak separation.
* Not affected: binary REGE, the ratio form in `src/rege_ratio.cpp`, the refugee direction classes,
  the migrant backbone and all their models.

## Try it in the browser

`docs/app/index.html` is a page where you can explore the migrant roles for each period, switch
between the two formulas, and run REGE on your own flows. It needs no installation and sends no data
anywhere. Open the file, or serve it with GitHub Pages (Settings > Pages > deploy from branch `main`,
folder `/docs`); the address is then `https://mjpuma.github.io/RolesMigrationRefugees/app/`.

## Find what you need

| I want to... | Go to |
|---|---|
| Run the code | [Run the analysis](#run-the-analysis) below |
| See which file does what | [What is where](#what-is-where) below |
| Know what changed in the REGE formula | [REGE formula](#rege-formula-changed-18-december-2026) above |
| Get the raw data | [docs/data.md](docs/data.md) |
| See which UNHCR data and fields are used | [Refugee data](#refugee-data-unhcr) below |
| Change settings or add a dataset | [docs/configuration.md](docs/configuration.md) |
| Understand the regression model and its outputs | [docs/methods.md](docs/methods.md) |
| See how drought is measured | [data_prep/SPEI_README.md](data_prep/SPEI_README.md) |
| See the original scripts | [legacy/README.md](legacy/README.md) |

## Run the analysis

You need R 4.2 or later, the packages listed in [docs/data.md](docs/data.md), and
the raw data in `data/raw/`. Run everything from the repository root.

**Main analysis only:**

```sh
Rscript data_prep/get_unhcr_flows.R         # once: downloads the UNHCR flow data
Rscript data_prep/build_spei_country.R      # once, about 20 seconds
Rscript run_pipeline.R
Rscript analysis/migrant_valued_roles.R     # migrant roles, about 20 minutes on 2 cores
Rscript analysis/migrant_valued_geography.R # what makes countries similar
Rscript analysis/migrant_valued_drivers.R   # drivers of roles and of change
python3 analysis/migrant_valued_figures.py
Rscript analysis/migrant_backbone.R         # earlier migrant roles, kept for comparison
Rscript analysis/refugee_role_changes.R
```

**Everything in the manuscript and SI.** First run the main analysis and its
variants, then the regression checks and figures, in this order:

```sh
Rscript data_prep/get_unhcr_flows.R
Rscript data_prep/build_spei_country.R

for cfg in config.yml configs/config_*.yml; do
  Rscript run_pipeline.R $cfg
  Rscript analysis/migrant_backbone.R $cfg
  Rscript analysis/refugee_role_changes.R $cfg
done

Rscript analysis/regression_robustness.R           # about 3.5 hours on 2 cores (bootstrap 70 min, placebo 80 min,
                                                   # sample 85 min); split with ROBUST_PARTS="bootstrap" etc.
Rscript analysis/regression_robustness_summary.R
Rscript analysis/regression_bayes.R                # about 45 minutes
Rscript analysis/within_between_tests.R
Rscript analysis/glmmTMB_vs_lme4.R
Rscript analysis/regression_evidence.R
Rscript analysis/manuscript_figures.R              # Figs. 3 and 4 need the bootstrap results
Rscript analysis/appendix_figures.R
Rscript analysis/migrant_terminal_sensitivity.R    # backbone principal destinations without net outflow
```

Results go to `output/` (or `output_<variant>/` for a variant). These folders are not tracked.

## What is where

| Location | Contents |
|---|---|
| `config.yml` | Settings for the main analysis |
| `configs/` | Variants of the main analysis (table below) |
| `run_pipeline.R` | Flows, roles, drivers and role models for each dataset |
| `R/` | Functions used by every script: flows, REGE, roles, drivers, models |
| `analysis/` | One script per analysis (listed below) |
| `data_prep/` | Builds the drought indicators and downloads current UNHCR data |
| `data_ref/` | Country list, country-name crosswalk, country locations and borders |
| `data/raw/` | Raw data, not tracked |
| `src/` | C++ code for REGE on flow sizes: `rege_valued.cpp` (White's REGGE), `rege_stacked.cpp` (the same for all periods at once), `rege_ratio.cpp` (Luczkovich et al. 2003) |
| `docs/app/` | The browser app |
| `legacy/`, `for_colleagues/` | Original scripts and a corrected section for them |

Scripts in `analysis/`:

| Purpose | Script |
|---|---|
| **Migrant roles from flow sizes** (main migrant analysis since 18 Dec 2026) | `migrant_valued_roles.R`, `migrant_valued_geography.R`, `migrant_valued_drivers.R`, `migrant_valued_figures.py` |
| Migrant backbone roles and their models (drafts up to v8) | `migrant_backbone.R`; `migrant_terminal_sensitivity.R` (the 17 principal destinations without net outflow) |
| Changes of refugee role | `refugee_role_changes.R` |
| Robustness checks and country bootstrap | `regression_robustness.R`, `regression_robustness_summary.R` |
| Comparison of models | `regression_bayes.R`, `within_between_tests.R`, `glmmTMB_vs_lme4.R`, `regression_evidence.R` |
| Manuscript and SI figures | `manuscript_figures.R` |
| Supporting analyses, run separately | `migrant_volume_robustness.R`, `migrant_net_roles.R`, `spei_size_check.R`, `appendix_figures.R`, `validate_against_original.R` |
| Other roles from flow sizes (negative results in Table 3 of manuscript v8; the migrant REGGE rows there used the old formula) | `refugee_rege_weighted.R`, `displacement_weighted_roles.R`, `migrant_rege_luczkovich.R`, `refugee_wsbm_edges.R` and `refugee_wsbm.py` (Python, needs graph-tool) |
| What the roles represent: tests against direction classes, degree-preserving and weight-permutation nulls, perturbations, persistence ([docs/role_identification.md](docs/role_identification.md)) | `role_identification_tests.R`, `role_profile_baseline.R`, `role_perturbation.R`, `second_order_classes.R` |

Config files:

| Config | Purpose |
|---|---|
| `config.yml` | Main analysis |
| `configs/config_arrivals.yml` | Refugee arrivals only, 1990–2020, REGE roles (manuscript drafts v1–v7); outputs in `output_arrivals/` |
| `configs/config_blended.yml` | Earlier model with one coefficient per driver |
| `configs/config_nocontrols_conflict.yml` | Main analysis without conflict variables |
| `configs/config_drought_agriculture.yml` | Drought by agriculture share instead of income terciles |
| `configs/config_original_spei01.yml`, `configs/config_spei_jordan.yml`, `configs/config_drought_interim.yml` | Earlier drought measures, for comparison |

## Refugee data (UNHCR)

`data_prep/get_unhcr_flows.R` writes `data/raw/unhcr_flows_latest.csv` from UNHCR's
current release: one row per origin country, asylum country and year. Fields:

| Field | Meaning | Used in |
|---|---|---|
| `year`, `coo_iso`, `coa_iso` | year, origin and asylum country (ISO3) | all |
| `coo_name`, `coa_name` | country names | – |
| `refugees` | refugee arrivals: group recognitions and temporary protection | `unhcr`, `unhcr_displacement` |
| `refugee_like` | people in refugee-like situations | `unhcr_displacement` |
| `asylum_seekers` | new individual asylum applications | `unhcr_displacement` |
| `oip` | other people in need of international protection (from 2018) | `unhcr_displacement` |
| `resettlement` | refugees resettled to a third country | not used |
| `returned_refugees` | returns to the origin country | not used |

Datasets defined in `config.yml`:

| Dataset | Flows | Years | Status |
|---|---|---|---|
| `unhcr` | `refugees` | 1990–2020 | arrivals-only variant (`configs/config_arrivals.yml`); drafts v1–v7 |
| `unhcr_displacement` | `refugees` + `refugee_like` + `asylum_seekers` + `oip` | 2000–2020 | **default since manuscript v8** (`refugee_dataset` in `config.yml`); direction classes, ties ≥ 100 people |
| `unhcr_legacy` | older extract, `data/raw/legacy/UNHCR_Flow_Data_REF.csv` | 1990–2020 | first drafts; same flows and results as `unhcr` |

Details and coverage notes are in [docs/data.md](docs/data.md).

## License

The pipeline code is released under the [MIT License](LICENSE). The scripts in
`legacy/` remain the work of their original authors. Contact the authors before
reusing them. Data are subject to the terms of their providers.
