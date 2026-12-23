# =============================================================================
# migrant_valued_geography.R — what makes two countries similar in White's REGGE?
#
#   Rscript analysis/migrant_valued_geography.R [config.yml]   (after migrant_valued_roles.R)
#
# For every period, the REGE similarity of each pair of countries is regressed on
# size (differences in log outflow, log inflow and their balance, with squares and
# the product), distance between countries, a shared border, the same region, and
# differences in income and conflict. Variables are standardized, so coefficients are
# in SD of similarity per SD. p-values: Dekker double-semi-partialling QAP (500
# permutations of countries), which respects the dependence between pairs.
#
# data_ref/country_location.csv: latitude, longitude and land borders (world-countries).
# Writes to <output_dir>/undesa_valued/: geography_qap.csv, geography_neighbours.csv
# Variants (same models on another similarity matrix): environment variables SIM_FILE (an .rds
# with country-period node names), FLOW_FILE (an .rds of the matching flow matrix, for the size
# terms) and TAG (appended to the output names), e.g. the minimisation estimate.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE); cfg <- read_config(if (length(a)) a[1] else "config.yml"); set.seed(cfg$seed)
outdir <- dirname(out_path(cfg, "undesa_valued", "x")); NPERM <- 500
tag <- Sys.getenv("TAG"); S <- readRDS(Sys.getenv("SIM_FILE", file.path(outdir, "similarity.rds")))
ro <- read_csv(file.path(outdir, "roles_by_country_period.csv"), show_col_types = FALSE)
loc <- read_csv(in_root(cfg, "data_ref/country_location.csv"), show_col_types = FALSE, na = "")
# historical codes take the location of their successor (config: iso3_successors)
suc <- unlist(cfg$iso3_successors); loc <- bind_rows(loc, map_dfr(names(suc), \(o) loc |> filter(iso3 == suc[[o]]) |> mutate(iso3 = o)) |> filter(!iso3 %in% loc$iso3))
drv <- read_csv(out_path(cfg, "undesa", "drivers_by_country_period.csv"), show_col_types = FALSE)
if (nzchar(Sys.getenv("FLOW_FILE"))) { Wf <- readRDS(Sys.getenv("FLOW_FILE")); ro <- ro |> filter(node %in% rownames(Wf)) |> mutate(outflow = rowSums(Wf)[node], inflow = colSums(Wf)[node]) }
ro <- ro |> filter(node %in% rownames(S))
km <- function(la, lo) { la <- la * pi / 180; lo <- lo * pi / 180; h <- outer(la, la, \(x, y) sin((x - y) / 2)^2) + outer(cos(la), cos(la)) * outer(lo, lo, \(x, y) sin((x - y) / 2)^2); 2 * 6371 * asin(sqrt(pmin(h, 1) |> array(dim(h)))) }
qap <- list(); nb <- list()
for (p in sort(unique(ro$period))) {
  d <- ro |> filter(period == p) |> inner_join(loc, by = "iso3") |> left_join(drv |> select(iso3, period, gdp_pc, conflict_deaths, pop), by = c("iso3", "period"))
  D <- km(d$lat, d$lon); B <- sapply(d$borders, \(b) d$iso3 %in% strsplit(b, " ")[[1]]); s <- S[d$node, d$node]
  # most similar country, compared with the country closest in size
  lo <- log10(d$outflow + 1); li <- log10(d$inflow + 1); s0 <- s; diag(s0) <- -1; V <- sqrt(outer(lo, lo, "-")^2 + outer(li, li, "-")^2); diag(V) <- Inf
  i1 <- cbind(seq_len(nrow(d)), max.col(s0, "first")); i2 <- cbind(seq_len(nrow(d)), max.col(-V, "first")); R <- outer(d$region, d$region, "==")
  nb[[as.character(p)]] <- tibble(period = p, countries = nrow(d), comparison = c("most similar in REGE", "closest in size", "any other country"),
    median_km = c(median(D[i1]), median(D[i2]), median(D[upper.tri(D)])), share_border = c(mean(B[i1]), mean(B[i2]), mean(B[upper.tri(B)])), same_region = c(mean(R[i1], na.rm = TRUE), mean(R[i2], na.rm = TRUE), mean(R[upper.tri(R)], na.rm = TRUE)))
  # QAP regression on countries with income data
  d$ok <- !is.na(d$gdp_pc) & !is.na(d$region) & !is.na(d$conflict_deaths); k <- which(d$ok); u <- upper.tri(diag(length(k))); df <- \(v) abs(outer(v[k], v[k], "-"))
  M <- list(out = df(lo), inn = df(li), bal = df(lo - li)); M$out2 <- M$out^2; M$inn2 <- M$inn^2; M$oi <- M$out * M$inn
  M <- c(M, list(log_distance = log(D[k, k] + 50), shared_border = B[k, k] * 1, same_region = R[k, k] * 1, income_difference = df(log(d$gdp_pc)), conflict_difference = df(log1p(d$conflict_deaths * 1e5)), population_difference = df(log(d$pop))))
  z <- \(x) (x - mean(x)) / sd(x); Y <- z(s[k, k][u]); X <- sapply(M, \(m) z(m[u])); size <- 1:6; full <- lm.fit(cbind(1, X), Y); r2 <- \(f) 1 - sum(f$residuals^2) / sum((Y - mean(Y))^2)
  tst <- \(XX, j) { q <- qr(cbind(1, X[, -j])); e <- qr.resid(q, XX); ry <- qr.resid(q, Y); b <- sum(e * ry) / sum(e^2); b / sqrt(sum((ry - b * e)^2) / sum(e^2)) }
  for (j in (max(size) + 1):ncol(X)) {
    e <- matrix(0, length(k), length(k)); e[u] <- qr.resid(qr(cbind(1, X[, -j])), X[, j]); e <- e + t(e); t0 <- tst(X[, j], j)
    tp <- replicate(NPERM, { o <- sample(length(k)); tst(e[o, o][u], j) })
    qap[[paste(p, j)]] <- tibble(period = p, countries = length(k), term = colnames(X)[j], beta = full$coefficients[j + 1], p_qap = (1 + sum(abs(tp) >= abs(t0))) / (NPERM + 1), r2_size = r2(lm.fit(cbind(1, X[, size]), Y)), r2_full = r2(full))
  }
  msg("  ", p, " done")
}
qap <- bind_rows(qap); nb <- bind_rows(nb); write_csv(qap, file.path(outdir, paste0("geography_qap", tag, ".csv"))); write_csv(nb, file.path(outdir, paste0("geography_neighbours", tag, ".csv")))
print(as.data.frame(qap |> transmute(period, term, v = sprintf("%.2f (p %.3f)", beta, p_qap), r2_size = round(r2_size, 2), r2_full = round(r2_full, 2)) |> pivot_wider(names_from = term, values_from = v)))
print(as.data.frame(nb |> mutate(across(where(is.double), \(x) round(x, 2)))))
