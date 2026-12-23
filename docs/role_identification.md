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

## Update, 18 December 2026: valued roles for migrants

The conclusion above, that flow sizes give no usable migrant roles, was reached partly with a
mislabelled REGE formula (see "REGE formula" in the README). With White's REGGE on gross flows, all
six periods stacked, 3 iterations, average linkage:

| Role | Country-periods | Countries | Median out / in | Examples |
|---|---|---|---|---|
| V1 hubs | 68 | 25 | 2.4 million / 1.3 million | USA, Russia, India, Pakistan, Mexico, Ukraine |
| V2 large and mid-size | 915 | 166 | 234,000 / 167,000 | most countries |
| V3 small | 297 | 57 | 9,500 / 7,300 | Iceland, Belize, Cape Verde |
| V4 very small | 77 | 14 | 760 / 520 | Tuvalu, Niue, Saint Helena |

Equatorial Guinea in two periods forms a cluster of its own and has no role.

* **Better than before.** Agreement between Abel and Cohen's two estimates is 0.76 (adjusted Rand
  index), against 0.00-0.05 for the original gross-flow roles. 96% of countries keep their role from
  one period to the next.
* **Nearby countries are alike beyond size.** Size explains about three quarters of the similarity.
  Given size, distance matters in every period (QAP, p = 0.002). The most similar country is
  typically 1,900-2,600 km away; the country closest in size, 5,700-7,300 km.
* **Why.** Neighbours exchange migrants with the same partners. If a shared partner may not be matched
  to itself, the pattern disappears. This is closer to belonging to the same regional system than to
  playing the same role in different systems. The old formula shows the pattern too.
* **The roles are mostly size.** Total flow alone, cut into the same class sizes, agrees 0.76 with
  them and explains 78% of their differences in volume. They do not separate senders from receivers.
* **Choices matter.** Agreement with the main roles is 0.86-0.87 at 2 or 5 iterations but 0.16 at 10;
  0.82 with complete linkage, 0.36 with Ward; 0.15 on log flows.
* **Drivers.** Countries change role too rarely for the refugee mixed model. Given population, conflict,
  drought and disasters do not tell hubs or small countries apart. Within countries, periods with one
  SD more conflict deaths have 17% more people leaving (95% interval 7 to 26), and one SD higher
  income, 31% more arriving (8 to 64). Drought extent goes with about 5% more movement, but not once
  countries have their own trends, so it is not evidence of a climate effect.
* **Refugees.** The same method was tried on the refugee and asylum flows, 2000-2020. On raw flows the
  groups are weakly separated (silhouette 0.11-0.17) and match the direction classes poorly (adjusted
  Rand index at most 0.28). On log flows with ties of at least 100 people they match them closely
  (adjusted Rand index 0.95 at k = 4-6, silhouette 0.50-0.52): logs make valued REGE behave like
  binary REGE. The direction classes stay as the simpler statement of the same roles. (Corrected
  23 December 2026; an earlier version of this paragraph reported only the raw-flow result.)

Outputs: `output/undesa_valued/`.

## Scripts

| Script | What it does | Output |
|---|---|---|
| `analysis/role_identification_tests.R` | baselines (ARI, unexplained entropy), degree-preserving nulls, weight-permutation nulls, persistence, class shares, small counts | `baselines.csv`, `null_binary.csv`, `null_weighted.csv`, `persistence.csv`, `class_shares.csv`, `migrant_estimates.csv`, `small_counts.csv` |
| `analysis/role_profile_baseline.R` | weighted roles vs k-means on own volumes and partners | `profile_baseline.csv` |
| `analysis/role_perturbation.R` | noise, tie removal, small-flow removal (combined data, 2000/2010/2020) | `perturbation.csv` |
| `analysis/second_order_classes.R` | what the finer REGE roles are; mixing vs random networks (`[config] [dataset]`, dataset unhcr or unhcr_displacement) | `second_order_rules.csv`, `second_order_null.csv`, `second_order_persistence.csv` |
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

## Since manuscript v8 (16 Nov 2026): the main refugee data and classes

The refugee analysis now uses the broader UNHCR data (`unhcr_displacement`:
refugees + refugee-like + new asylum applications + other people in need of
international protection, 2000-2020), because refugee arrivals alone leave out
the main asylum countries (Germany, Spain and Sweden never appear in that
network; the United States appears in 3 years).

* Roles are computed directly as direction classes (`roles: method: direction`
  in `config.yml`, `R/roles.R`): a tie is a flow of at least 100 people a year.
  At one person, 74% of country-years are two-way, largely through rounded
  small counts (21% of flows are exactly 5).
* Four classes: R1 sender only (918 country-years), R2 two-way (1,379), R3
  receiver only (735), R4 no substantial flow (883; recorded flows all below 100
  people). R4 is kept, not dropped.
* Role changes: a country sends in R1-R2 and hosts in R2-R3; start sending =
  from R3/R4 to R1/R2, stop sending = from R1/R2 to R3/R4, start hosting = from
  R1/R4 to R2/R3.
* Robustness: ties of 10 and 1,000 people (`regression_robustness.R`, part "data").
* The arrivals-only analysis of drafts v1-v7: `configs/config_arrivals.yml`
  (outputs in `output_arrivals/`).

Migrant backbone: two classes, sources (no country's principal net destination)
and principal destinations. The former M3 "terminal destinations" (17
country-periods with a net outflow of 0-2 migrants: Papua New Guinea in every
period, Western Sahara, Equatorial Guinea and five small territories) are
counted with the principal destinations; several look like artefacts of the
flow estimates. `analysis/migrant_terminal_sensitivity.R` refits the source
model without them (no material change) and reports the agreement of the two
classes across estimation methods (ARI 0.86) and backbone shares (0.64, 0.57).
