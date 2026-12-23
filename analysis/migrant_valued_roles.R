# =============================================================================
# migrant_valued_roles.R — migrant roles from flow sizes (White's REGGE), all periods
#
#   Rscript analysis/migrant_valued_roles.R [config.yml]     (after run_pipeline.R; ~20 min on 2 cores)
#
# Main migrant analysis since 18 Dec 2026. Earlier drafts rejected valued REGE for
# migrants because no groups appeared; that run used another denominator (see
# src/rege_valued.cpp and "REGE formula" in README.md).
#
#   1. Network: gross Abel & Cohen flows (pseudo-Bayesian, closed), no threshold, no
#      transformation, six five-year periods stacked (ties only within a period).
#   2. REGE: White's REGGE, 3 iterations (UCINET default). At 3 iterations pairs in
#      different periods are as similar on average as pairs in the same period, so
#      roles share one scale over time; with more iterations they drift apart.
#   3. Roles: average linkage on 1 - REGE; number of clusters = the smallest within
#      0.005 of the peak of the R-squared of Luczkovich et al. (2003); the curve is
#      flat near its peak, where extra clusters only split off single countries.
#      Clusters with fewer than 5 country-periods are not used as roles (role = NA).
#      A finer cut at 10 clusters (role_fine) is kept as an alternative.
#   4. Roles are numbered by median total flow (1 = largest).
#   5. Checks: second estimate (minimisation), iterations, linkage, clustering each
#      period alone, finer cut, persistence, share explained by volume.
#
# Writes to <output_dir>/undesa_valued/: roles_by_country_period.csv, role_profile.csv,
#   k_diagnostics.csv, role_transitions.csv, role_flows.csv, robustness.csv,
#   similarity.rds. Drivers: analysis/migrant_valued_drivers.R; what makes countries
#   similar: analysis/migrant_valued_geography.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
outdir <- dirname(out_path(cfg, "undesa_valued", "x"))
if (Sys.info()[["sysname"]] == "Linux") Sys.setenv(PKG_CXXFLAGS = "-fopenmp -O3", PKG_LIBS = "-fopenmp")
Rcpp::sourceCpp("src/rege_stacked.cpp")
ITER <- 3L; MIN_ROLE <- 5; KS <- 2:12

read_gross <- function(method) { c2 <- cfg; c2$flows$undesa$value <- method; c2$flows$undesa$net <- FALSE
  read_flows(c2, "undesa") |> filter(origin != destination, flow > 0) }
stack <- function(fl) {
  nodes <- fl |> select(period, origin, destination) |> pivot_longer(-period, values_to = "iso3") |>
    distinct(period, iso3) |> arrange(period, iso3) |> mutate(node = paste(iso3, period, sep = "_"))
  W <- matrix(0, nrow(nodes), nrow(nodes), dimnames = list(nodes$node, nodes$node))
  W[cbind(match(paste(fl$origin, fl$period, sep = "_"), nodes$node), match(paste(fl$destination, fl$period, sep = "_"), nodes$node))] <- fl$flow
  list(W = W, nodes = nodes, block = match(nodes$period, sort(unique(nodes$period))) - 1L)
}
rege_s <- function(x, it = ITER) { r <- rege_stacked_cpp(x$W, x$block, it); dimnames(r$similarity) <- dimnames(x$W); r }
tree <- function(S, linkage = "average") hclust(as.dist(1 - S), linkage)
diagnose <- function(S, hc) { u <- upper.tri(S); D <- as.dist(1 - S)
  map_dfr(KS, \(k) { cl <- cutree(hc, k); tibble(k = k, r2 = cor(S[u], as.numeric(outer(cl, cl, "==")[u]))^2,
    silhouette = mean(cluster::silhouette(cl, D)[, "sil_width"]), sizes = paste(sort(table(cl), decreasing = TRUE), collapse = "/")) }) }
# number clusters by median total flow; clusters below MIN_ROLE become NA
label_roles <- function(cl, vol, min_n = MIN_ROLE) {
  t <- table(cl); big <- names(t)[t >= min_n]; o <- big[order(-tapply(vol, cl, median)[big])]
  match(as.character(cl), o) }

x <- stack(read_gross("da_pb_closed")); r <- rege_s(x); S <- r$similarity
msg("within/between-period mean similarity: ", paste(round(r$within, 3), round(r$between, 3), sep = "/", collapse = "  "))
saveRDS(S, file.path(outdir, "similarity.rds"))
vol <- rowSums(x$W) + colSums(x$W); hc <- tree(S); kd <- diagnose(S, hc)
write_csv(kd, file.path(outdir, "k_diagnostics.csv")); print(as.data.frame(kd))
pick <- \(d) min(d$k[d$r2 >= max(d$r2) - 0.005]); K <- pick(kd); role <- label_roles(cutree(hc, K), vol)
msg("clusters (smallest k within 0.005 of the R-squared peak): ", K, "; roles with at least ", MIN_ROLE, " country-periods: ", max(role, na.rm = TRUE))
fine <- label_roles(cutree(hc, 10), vol)
ref <- read_csv(in_root(cfg, cfg$country_list), show_col_types = FALSE)
base <- read_csv(out_path(cfg, "undesa", "roles_by_country_period.csv"), show_col_types = FALSE) |> select(iso3, country, region) |> distinct()
roles <- x$nodes |> mutate(role = role, role_fine = fine, outflow = rowSums(x$W), inflow = colSums(x$W), label = paste0("V", role)) |>
  left_join(base, by = "iso3") |> select(iso3, country, region, period, role, role_fine, label, outflow, inflow, node)
write_csv(roles, file.path(outdir, "roles_by_country_period.csv"))
prof <- roles |> group_by(role) |> summarise(n = n(), countries = n_distinct(iso3), median_out = median(outflow), median_in = median(inflow),
  net_receiving = mean(inflow > outflow), examples = paste(head(names(sort(table(iso3), decreasing = TRUE)), 12), collapse = " "), .groups = "drop")
write_csv(prof, file.path(outdir, "role_profile.csv")); print(as.data.frame(prof))

# flows between roles (share of all migrants)
fl <- read_gross("da_pb_closed"); rk <- setNames(roles$role, paste(roles$iso3, roles$period))
rf <- fl |> mutate(from = rk[paste(origin, period)], to = rk[paste(destination, period)]) |> group_by(from, to) |> summarise(flow = sum(flow), .groups = "drop") |> mutate(share = flow / sum(flow))
write_csv(rf, file.path(outdir, "role_flows.csv")); print(as.data.frame(rf))

# persistence between consecutive periods
steps <- \(v) roles |> mutate(v = .env$v) |> arrange(iso3, period) |> group_by(iso3) |> mutate(prev = lag(v), gap = period - lag(period)) |> ungroup() |> filter(gap == 5, !is.na(v), !is.na(prev))
tr <- steps(roles$role) |> count(from = prev, to = v) |> group_by(from) |> mutate(prob = n / sum(n)) |> ungroup()
write_csv(tr, file.path(outdir, "role_transitions.csv")); print(as.data.frame(tr))

# ---- robustness of the roles ------------------------------------------------------
agree <- function(v, nodes = x$nodes$node) { m <- match(nodes, x$nodes$node); ok <- !is.na(m) & !is.na(v) & !is.na(role[m]); adjusted_rand(v[ok], role[m][ok]) }
vt <- cut(rank(-vol), c(0, cumsum(table(role))[seq_len(max(role, na.rm = TRUE) - 1)], Inf), labels = FALSE)
rob <- tibble(check = c("Main roles persist to the next period", "Finer cut (10 clusters) persists", "Same number of classes from total flow alone"),
              value = c(mean(steps(role)$v == steps(role)$prev), mean(steps(fine)$v == steps(fine)$prev), agree(vt)), measure = c("share", "share", "ARI"))
for (it in c(2L, 5L, 10L)) { Si <- rege_s(x, it)$similarity; rob <- add_row(rob, check = paste(it, "iterations"), value = agree(label_roles(cutree(tree(Si), K), vol)), measure = "ARI") }
for (lk in c("complete", "mcquitty", "ward.D2")) rob <- add_row(rob, check = paste("linkage", lk), value = agree(label_roles(cutree(tree(S, lk), K), vol)), measure = "ARI")
own <- map(sort(unique(x$nodes$period)), \(p) { i <- x$nodes$period == p; h <- tree(S[i, i]); d <- diagnose(S[i, i], h); label_roles(cutree(h, pick(d)), vol[i], 2) })
rob <- add_row(rob, check = "Each period clustered alone (mean over periods)", measure = "ARI",
  value = mean(map2_dbl(own, sort(unique(x$nodes$period)), \(v, p) agree(v, x$nodes$node[x$nodes$period == p]))))
Lx <- x; Lx$W <- log1p(x$W); rob <- add_row(rob, check = "Log flows", value = agree(label_roles(cutree(tree(rege_s(Lx)$similarity), K), vol)), measure = "ARI")
y <- stack(read_gross("da_min_closed")); Sy <- rege_s(y)$similarity; hy <- tree(Sy); dy <- diagnose(Sy, hy); vy <- rowSums(y$W) + colSums(y$W)
m <- intersect(x$nodes$node, y$nodes$node); u <- upper.tri(S[m, m])
rob <- add_row(rob, check = "Minimisation estimate, same number of clusters", value = agree(label_roles(cutree(hy, K), vy), y$nodes$node), measure = "ARI") |>
  add_row(check = "Minimisation estimate, its own number of clusters", value = agree(label_roles(cutree(hy, pick(dy)), vy), y$nodes$node), measure = "ARI") |>
  add_row(check = "Minimisation estimate, similarity matrices", value = cor(S[m, m][u], Sy[m, m][u]), measure = "correlation") |>
  add_row(check = "Log total flow explained by role", value = summary(lm(log10(vol) ~ factor(role)))$r.squared, measure = "R-squared")
write_csv(rob, file.path(outdir, "robustness.csv")); print(as.data.frame(rob |> mutate(value = round(value, 2))))

msg("Done: ", outdir)
