# Role identification: what the roles are

This note records the tests run in November 2026 to decide what the roles of the
paper represent, before any further regression work. Numbers come from
`output/role_identification/` and the folders named below.

## Conclusion

In both networks the roles used in the paper are **direction classes**:

| Network | Graph | Classes |
|---|---|---|
| Refugees (UNHCR arrivals, annual, 1990–2020) | all recorded flows of at least one person | send only (R1), both (R2), receive only (R3) |
| Migrants (Abel & Cohen, five-year, 1995–2020) | backbone of net flows (corridors with at least 10% of the origin's net outflow, at least one migrant) | no principal inflow = source (M1), both = intermediate (M2), no principal outflow = terminal destination (M3) |

Regular equivalence (REGE, three iterations) reproduces these classes exactly
(adjusted Rand index 1.00). The recommended role definition is the direction
class itself, computed directly; REGE is not needed to obtain it.

What REGE and the other methods add beyond direction:

* **Finer REGE roles (refugees).** Cutting the REGE tree into 4–6 roles splits
  the classes by the direction classes of partners (sender only to two-way
  countries only; receiver only hosting from at least one two-way country).
  This reflects a real mixing pattern: compared with random networks with the
  same in- and out-degrees, receiver-only countries host refugees from two-way
  countries less often (55% vs 71%; lower in 17 of 31 years). As roles the
  finer classes are less persistent (62% vs 74% between consecutive years).
* **Within-class REGE structure** is not stronger than in degree-preserving
  random networks on the migrant backbone (0 of 6 periods) or the thresholded
  refugee + asylum networks; for refugee arrivals it is in 6 of 31 years
  (combined p = 0.07), which the finer roles above explain.
* **Flow sizes** (valued REGE of Luczkovich et al. 2003, ratio form) give
  classifications that are not reducible to direction or to a country's own
  volumes and partner counts, but they are weakly separated, depend on the
  transformation of flows, fail under 10% noise, 5% tie removal and removal of
  flows of ten or fewer people, and persist less over time. Their clustering is
  no stronger than with the same flow sizes permuted among the same ties
  (refugees + asylum, log flows, 2000/2010/2020: p = 1.00, 0.30, 1.00; gross
  migrant flows 2010-2015: p = 1.00 with 9 permutations; `null_weighted.csv`).
  On gross migrant flows the roles also disagree between Abel and Cohen's two
  estimates (ARI 0.09-0.37).
* **Weighted stochastic block models** (graph-tool) on the stacked network put
  every block inside one year; per-year fits and independent fits disagree.

Unsuccessful identification is evidence about these methods and data (sparse,
mostly one-way refugee flows; rounded small asylum counts; modelled five-year
migrant flows), not proof that relational roles do not exist.

## Implications for the regression models (not run)

* A refugee role is the joint outcome of "any recorded outflow" and "any
  recorded inflow" in a year. Modelling these two events, or the four
  combinations including country-years without recorded flows (absent from the
  network now), states the outcome directly.
* Check refugee models with asylum applications (`unhcr_displacement`) and size
  thresholds; check migrant models with backbone shares 5% and 20% and the
  minimisation estimates. Terminal destinations (17 country-periods) are too few.

## Scripts

| Script | What it does | Output |
|---|---|---|
| `analysis/role_identification_tests.R` | baselines (ARI, unexplained entropy), degree-preserving nulls, weight-permutation nulls, persistence, class shares, small counts | `baselines.csv`, `null_binary.csv`, `null_weighted.csv`, `persistence.csv`, `class_shares.csv`, `migrant_estimates.csv`, `small_counts.csv` |
| `analysis/role_profile_baseline.R` | weighted roles vs k-means on own volumes and partners | `profile_baseline.csv` |
| `analysis/role_perturbation.R` | noise, tie removal, small-flow removal (combined data, 2000/2010/2020) | `perturbation.csv` |
| `analysis/second_order_classes.R` | what the finer REGE roles are; mixing vs random networks | `second_order_rules.csv`, `second_order_null.csv`, `second_order_persistence.csv` |
| `analysis/displacement_weighted_roles.R` | per-year weighted and threshold versions on combined UNHCR data | `output/unhcr_displacement_weighted/` |
| `analysis/migrant_rege_luczkovich.R` | valued REGE on gross migrant flows per period | `output/undesa_luczkovich/` |
| `analysis/refugee_wsbm.py` | weighted stochastic block models | `output/unhcr_wsbm/`, `output/unhcr_displacement_wsbm/` |

Run order after `run_pipeline.R` (with `unhcr` and `unhcr_displacement`),
`migrant_backbone.R`, `migrant_rege_luczkovich.R` and
`displacement_weighted_roles.R`:

```
Rscript analysis/role_identification_tests.R   # ~35 min on 2 cores
Rscript analysis/role_profile_baseline.R       # < 1 min
Rscript analysis/role_perturbation.R           # ~5 min
Rscript analysis/second_order_classes.R        # < 1 min
```
