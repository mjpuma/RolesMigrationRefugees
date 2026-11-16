# =============================================================================
# migrant_terminal_sensitivity.R — do the 17 "terminal destination" country-periods
# matter for the migrant role model?
#
#   Rscript analysis/migrant_terminal_sensitivity.R [config.yml]   (after migrant_backbone.R)
#
# On the backbone of net migration (10% of each origin's net outflow), 17 of 1,350
# country-periods are principal destinations with no net outflow at all (net
# outflow of 0-2 migrants per five-year period): Papua New Guinea in every period,
# Western Sahara, Equatorial Guinea, Andorra, Cambodia (1995), Northern Mariana
# Islands, Montserrat and St Helena. Several look like artefacts of the stock data
# behind the flow estimates (PNG: net immigration of 120,000-240,000 per period,
# gross emigration of 250-630). Since manuscript v8 they are counted with the
# principal destinations, and the migrant model is sources vs principal
# destinations (= the M1 model of migrant_backbone.R).
#
# The source model is refitted (same data, covariates and fitting rules):
#   all                      all country-periods (reproduces binary_role_models.csv)
#   without no-outflow cases the 17 country-periods left out
#   without PNG, ESH, GNQ    these three countries left out in every period
# Writes <output_dir>/undesa_backbone/terminal_sensitivity.csv and two_class_agreement.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
roles <- read_csv(out_path(cfg, "undesa_backbone", "backbone_roles.csv"), show_col_types = FALSE)
drivers <- read_csv(out_path(cfg, "undesa", "drivers_by_country_period.csv"), show_col_types = FALSE)
fit_source <- function(r, label) {
  md <- prepare_model_data(cfg, r |> mutate(role = ifelse(role == 1, 1L, 2L)), drivers)
  fit_binary_role_models(cfg, md) |> filter(role == 1) |> mutate(version = label)
}
res <- bind_rows(
  fit_source(roles, "all"),
  fit_source(roles |> filter(role != 3), "without no-outflow cases"),
  fit_source(roles |> filter(!iso3 %in% c("PNG", "ESH", "GNQ")), "without PNG, ESH, GNQ"))
write_csv(res, out_path(cfg, "undesa_backbone", "terminal_sensitivity.csv"))
w <- res |> filter(!grepl("Intercept|period|wald", term)) |> select(version, term, odds_ratio) |>
  tidyr::pivot_wider(names_from = version, values_from = odds_ratio)
print(as.data.frame(w |> mutate(across(where(is.double), \(x) round(x, 3)))))
msg("largest relative change in an odds ratio: ",
    round(max(abs(log(w[[3]] / w[[2]])), abs(log(w[[4]] / w[[2]])), na.rm = TRUE), 3), " (log scale)")

# Agreement of the two classes (source / principal destination) across Abel & Cohen's
# estimation methods and backbone shares (same rules as migrant_backbone.R:
# >= s of the origin's net outflow, >= 1 migrant). Nodes: country-periods on both backbones.
two_class <- function(method, s) {
  c2 <- cfg; c2$flows$undesa$value <- method; c2$flows$undesa$net <- TRUE
  b <- read_flows(c2, "undesa") |> group_by(origin, period) |> filter(flow >= s * sum(flow)) |> ungroup() |> filter(flow >= 1)
  nodes <- bind_rows(b |> transmute(iso3 = origin, period), b |> transmute(iso3 = destination, period)) |> distinct()
  nodes |> mutate(dest = paste(iso3, period) %in% paste(b$destination, b$period))
}
ref <- two_class("da_pb_closed", 0.10)
agr <- map_dfr(list(c("da_min_closed", 0.10), c("da_pb_closed", 0.05), c("da_pb_closed", 0.20)), function(v) {
  x <- two_class(v[1], as.numeric(v[2])) |> inner_join(ref, by = c("iso3", "period"), suffix = c("", "_ref"))
  tibble(method = v[1], share = as.numeric(v[2]), n = nrow(x), ari = adjusted_rand(x$dest, x$dest_ref), same = mean(x$dest == x$dest_ref))
})
write_csv(agr, out_path(cfg, "undesa_backbone", "two_class_agreement.csv")); print(agr)
