# =============================================================================
# role_profile_baseline.R — are the weighted REGE roles more than a grouping of
# countries by how much they send and receive and with how many partners?
#
#   Rscript analysis/role_profile_baseline.R [config.yml]
#   (after displacement_weighted_roles.R and migrant_rege_luczkovich.R)
#
# For each weighted classification fitted per year or period (combined UNHCR
# data: ratio REGE on raw, log and share flows, 3 roles; gross migrant flows:
# ratio REGE and REGGE, number of roles k by the R-squared scree), a transparent
# baseline with the same number of groups is built in the same year from each
# country's own profile only:
#   log(1 + outflow), log(1 + inflow), number of destinations, number of origins
# (standardised; k-means, 25 starts, fixed seed). The baseline knows nothing about
# whom a country is linked to. Reported, averaged over years:
#   ari           agreement between the REGE roles and the profile groups
#   unexplained   H(role | profile group) / H(role)
#   unexplained_2 the same with a profile grouping into 2k groups (a generous
#                 baseline: if roles are still unexplained, they hold information
#                 that a country's own volumes and partner counts do not)
#
# Writes <output_dir>/role_identification/profile_baseline.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
O <- function(...) file.path(cfg$root, cfg$output_dir, ...)
H <- function(x) { p <- table(x) / length(x); -sum(p * log2(p)) }
Hcond <- function(x, y) { d <- tibble(x = x, y = y); sum(table(d$y) / nrow(d) * tapply(d$x, d$y, H)) }

profile_groups <- function(d, k) {
  X <- scale(cbind(log1p(d$out_flow), log1p(d$in_flow), d$out_partners, d$in_partners))
  X[is.na(X)] <- 0
  set.seed(cfg$seed); kmeans(X, k, nstart = 25, iter.max = 100)$cluster
}
compare <- function(d, k) {
  g1 <- profile_groups(d, k); g2 <- profile_groups(d, min(2 * k, nrow(d) - 1))
  tibble(ari = adjusted_rand(d$role, g1), unexplained = Hcond(d$role, g1) / H(d$role), unexplained_2 = Hcond(d$role, g2) / H(d$role))
}
rv <- read_csv(O("unhcr_displacement_weighted", "roles_by_year.csv"), show_col_types = FALSE) |> filter(grepl("^ratio", version))
r1 <- rv |> group_by(version, year) |> group_modify(\(d, g) compare(d, 3)) |> ungroup() |>
  mutate(network = "Refugees + asylum 2000-2020 (per year, 3 roles)")
lc <- read_csv(O("undesa_luczkovich", "classes_period.csv"), show_col_types = FALSE) |> filter(method == "da_pb_closed") |> rename(role = class, year = period)
r2 <- lc |> group_by(version, year) |> group_modify(\(d, g) compare(d, d$k[1])) |> ungroup() |>
  mutate(network = "Migrants, gross flows (per period, k by R-squared)")
res <- bind_rows(r1, r2) |> group_by(network, version) |>
  summarise(units = n(), ari = mean(ari), unexplained = mean(unexplained), unexplained_2 = mean(unexplained_2), .groups = "drop")
write_csv(res, O("role_identification", "profile_baseline.csv"))
print(as.data.frame(res |> mutate(across(where(is.double), \(x) round(x, 3)))))
