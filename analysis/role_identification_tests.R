# =============================================================================
# role_identification_tests.R — what do the roles of the two networks contain
# beyond direction, degree and volume?
#
#   Rscript analysis/role_identification_tests.R [config.yml]
#   (after run_pipeline.R with unhcr and unhcr_displacement, migrant_backbone.R,
#    migrant_rege_luczkovich.R, displacement_weighted_roles.R; about 1 hour on 2 cores)
#   Environment: ROLE_NULLS number of null networks per test (default 19)
#                ROLE_PARTS parts to run, e.g. "2,4" (default all)
#   Companion scripts (same output folder): role_profile_baseline.R (roles vs
#   groupings on own volumes and partners), role_perturbation.R (noise and
#   small-flow removal), second_order_classes.R (what the finer REGE roles are).
#
# Direction class of a country in one year or period, on a given network:
#   send only (no inflow), receive only (no outflow), both; "no tie" if the
#   country has no tie on that network (e.g. below a size threshold).
#
# Part 1  Information beyond baselines. For every role classification already
#         computed: adjusted Rand index (ARI) with the direction classes, and the
#         share of the classification's entropy NOT explained by direction,
#         H(role | direction) / H(role), and by direction and strength terciles.
#         Classifications fitted per year or period are compared within each
#         year and averaged. For gross migrant flows nearly every country sends
#         and receives, so the baseline is tiers of partner counts (and volume).
#
# Part 2  Relational structure beyond degrees (binary networks). REGE similarity
#         (src/rege_ratio.cpp on 0/1 ties, which is the binary REGE of R/rege.R;
#         checked below) after 3 iterations and at convergence. Statistics:
#           R2_dir    share of the variance of pair similarities explained by the
#                     pair's direction classes (unordered pair of classes)
#           within    inside each direction class with >= 8 countries, the best
#                     two-group split (average linkage on 1 - similarity) and the
#                     share of within-class similarity variance it explains;
#                     pair-weighted mean over classes
#         Null: directed networks rewired with the same in- and out-degree of
#         every country (igraph::rewire, keeping_degseq), which keeps the
#         direction classes. If the observed `within` is not above the null,
#         REGE finds no structure beyond what the degrees imply.
#
# Part 3  Do flow sizes add relational structure? Ratio REGE on log flows to
#         convergence; statistic = the largest R-squared of Luczkovich et al.
#         over 2-8 classes. Null: the same network with the flow sizes permuted
#         across its ties (topology and size distribution kept, placement broken).
#
# Part 4  Temporal comparability and sensitivity of the direction classes:
#         persistence between consecutive observations; share of each class
#         under each tie rule; agreement across tie rules and flow estimates.
#
# Writes to <output_dir>/role_identification/: baselines.csv, null_binary.csv,
#   null_weighted.csv, persistence.csv, class_shares.csv, migrant_estimates.csv,
#   small_counts.csv
#
# Run log (16 Nov 2026, 2 cores): Parts 1-2 about 5 minutes, Part 3 about
# 30 minutes (mostly the migrant weight-permutation test), Part 4 under a minute.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr); library(igraph) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
outdir <- dirname(out_path(cfg, "role_identification", "x"))
NN <- as.integer(Sys.getenv("ROLE_NULLS", "19"))
PARTS <- as.integer(strsplit(Sys.getenv("ROLE_PARTS", "1,2,3,4"), ",")[[1]])   # e.g. ROLE_PARTS=4
if (Sys.info()[["sysname"]] == "Linux") Sys.setenv(PKG_CXXFLAGS = "-fopenmp", PKG_LIBS = "-fopenmp")
invisible(capture.output(Rcpp::sourceCpp("src/rege_ratio.cpp")))
set.seed(cfg$seed)
O <- function(...) file.path(cfg$root, cfg$output_dir, ...)

# ---- helpers ---------------------------------------------------------------------
direction <- function(nodes, e) {     # e: data frame origin, destination (one year)
  so <- nodes %in% e$origin; si <- nodes %in% e$destination
  ifelse(!so & !si, "no tie", ifelse(so & si, "both", ifelse(so, "send only", "receive only")))
}
H <- function(x) { p <- table(x) / length(x); -sum(p * log2(p)) }
Hcond <- function(x, y) { d <- tibble(x = x, y = y); sum(table(d$y) / nrow(d) * tapply(d$x, d$y, H)) }
info <- function(role, base) c(ari = adjusted_rand(role, base), unexplained = if (H(role) > 0) Hcond(role, base) / H(role) else NA_real_)
# for classifications fitted separately in each year or period: the same measures
# within each year, averaged over years (labels are not comparable across years)
info_by <- function(role, base, by) {
  r <- map_dfr(split(seq_along(role), by), \(i) as_tibble(as.list(info(role[i], base[i]))))
  c(ari = mean(r$ari, na.rm = TRUE), unexplained = mean(r$unexplained, na.rm = TRUE))
}
adj <- function(e, nodes, w = NULL) {
  A <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  A[cbind(match(e$origin, nodes), match(e$destination, nodes))] <- if (is.null(w)) 1 else w
  A
}
rege_bin <- function(A) {             # 3 iterations and convergence in one run
  invisible(capture.output(r <- rege_ratio_cpp(A, 300, 1e-4, 1, 3L)))
  list(s3 = r$snapshots[[1]], sc = r$similarity, it = length(r$change))
}
r2_dir <- function(S, D) {
  u <- which(upper.tri(S), arr.ind = TRUE); s <- S[u]
  key <- paste(pmin(D[u[, 1]], D[u[, 2]]), pmax(D[u[, 1]], D[u[, 2]]))
  if (var(s) == 0) return(NA_real_)
  1 - sum(tapply(s, key, \(x) sum((x - mean(x))^2))) / sum((s - mean(s))^2)
}
within_split <- function(S, D, min_n = 8) {
  res <- map_dfr(unique(D), function(c0) {
    i <- which(D == c0); if (length(i) < min_n) return(NULL)
    Sc <- S[i, i]; u <- upper.tri(Sc); s <- Sc[u]
    if (var(s) < 1e-12) return(tibble(n = length(i), r2 = 0, smallest = 0))
    cl <- cutree(hclust(as.dist(1 - Sc), "average"), 2); same <- outer(cl, cl, "==")[u]
    tibble(n = length(i), r2 = if (sd(same) == 0) 0 else cor(s, same)^2, smallest = min(table(cl)) / length(i))
  })
  if (!nrow(res)) return(c(within = NA, smallest = NA))
  w <- res$n * (res$n - 1) / 2
  c(within = sum(w * res$r2) / sum(w), smallest = sum(w * res$smallest) / sum(w))
}
best_r2 <- function(S, K = 2:8) {
  hc <- hclust(as.dist(1 - S), "average"); u <- upper.tri(S)
  max(map_dbl(K, function(k) { cl <- cutree(hc, k); same <- outer(cl, cl, "==")[u]; if (sd(same) == 0) 0 else cor(S[u], same)^2 }))
}

# ---- networks --------------------------------------------------------------------
ref <- read_flows(cfg, "unhcr") |> filter(origin != destination, flow >= 1)
dis <- read_flows(cfg, "unhcr_displacement") |> filter(origin != destination, flow >= 1)
read_net <- function(method) { c2 <- cfg; c2$flows$undesa$value <- method; c2$flows$undesa$net <- TRUE; read_flows(c2, "undesa") |> filter(origin != destination, flow > 0) }
# backbone as in migrant_backbone.R: links with at least s of the origin's net outflow,
# then ties of at least one migrant (build_stacked_network(bb, 1) in that script)
backbone <- function(fl, s) fl |> group_by(origin, period) |> filter(flow >= s * sum(flow)) |> ungroup() |> filter(flow >= 1)
mig_pb <- read_net("da_pb_closed"); mig_min <- read_net("da_min_closed")
bb <- backbone(mig_pb, 0.10)

# check: the C++ ratio REGE on 0/1 ties equals the R binary REGE (3 iterations)
e0 <- ref |> filter(period == 2010); n0 <- sort(unique(c(e0$origin, e0$destination))); A0 <- adj(e0, n0)
d_check <- max(abs(rege_bin(A0)$s3 - rege(A0, 3, verbose = FALSE)$similarity))
msg("C++ vs R binary REGE, 3 iterations: largest difference ", signif(d_check, 3)); stopifnot(d_check < 1e-8)

# ---- Part 1: information beyond baselines ----------------------------------------
if (1 %in% PARTS) {
base_rows <- list()
rr <- read_csv(O("unhcr", "roles_by_country_period.csv"), show_col_types = FALSE)
D_rr <- ifelse(rr$in_degree == 0, "send only", ifelse(rr$out_degree == 0, "receive only", "both"))
base_rows$ref <- c(network = "Refugee arrivals 1990-2020", classification = "REGE roles of the manuscript (binary, 3 iterations, k = 3)", info(rr$role, D_rr))
br <- read_csv(O("undesa_backbone", "backbone_roles.csv"), show_col_types = FALSE)
D_br <- ifelse(br$in_degree == 0, "send only", ifelse(br$out_degree == 0, "receive only", "both"))
base_rows$mig <- c(network = "Migrants, 10% net backbone", classification = "REGE roles of the manuscript (binary, 3 iterations, k = 3)", info(br$role, D_br))
# combined refugee data: every version of displacement_weighted_roles.R, direction on its own graph
rv <- read_csv(O("unhcr_displacement_weighted", "roles_by_year.csv"), show_col_types = FALSE)
graph_of <- function(v, e) {
  if (grepl("^ties of at least", v)) return(e |> filter(flow >= as.numeric(gsub("[^0-9]", "", sub(", binary.*", "", v)))))
  if (grepl("^backbone", v)) { s <- as.numeric(sub("backbone (\\d+)%.*", "\\1", v)) / 100
    return(e |> group_by(origin) |> mutate(so = flow / sum(flow)) |> group_by(destination) |> mutate(si = flow / sum(flow)) |> ungroup() |> filter(so >= s | si >= s)) }
  e
}
for (v in unique(rv$version)) {
  x <- rv |> filter(version == v) |> group_by(year) |> group_modify(function(d, k) {
    e <- graph_of(v, dis |> filter(period == k$year))
    d |> mutate(D = direction(iso3, e), st = dplyr::ntile(out_flow + in_flow, 3)) }) |> ungroup()
  # roles are fitted per year: compare within years and average
  i1 <- info_by(x$role, x$D, x$year); i2 <- info_by(x$role, paste(x$D, x$st), x$year)
  base_rows[[v]] <- c(network = "Refugee arrivals + asylum 2000-2020 (per year)", classification = v, i1,
                      unexplained_by_direction_and_strength = unname(i2["unexplained"]))
}
# migrants, gross flows: Luczkovich REGE per period vs partner-count and volume tiers
lc <- read_csv(O("undesa_luczkovich", "classes_period.csv"), show_col_types = FALSE) |> filter(method == "da_pb_closed")
for (v in unique(lc$version)) {
  x <- lc |> filter(version == v) |> group_by(period) |>
    mutate(deg_tier = dplyr::ntile(out_partners + in_partners, first(k)), vol_tier = dplyr::ntile(out_flow + in_flow, 3)) |> ungroup()
  base_rows[[paste("mig", v)]] <- c(network = "Migrants, gross flows (per period)", classification = paste0(v, " (k by R-squared)"),
    info_by(x$class, x$deg_tier, x$period),
    unexplained_by_direction_and_strength = unname(info_by(x$class, paste(x$deg_tier, x$vol_tier), x$period)["unexplained"]))
}
baselines <- bind_rows(map(base_rows, \(r) as_tibble(as.list(r)))) |> mutate(across(c(ari, unexplained, any_of("unexplained_by_direction_and_strength")), as.numeric))
write_csv(baselines, file.path(outdir, "baselines.csv"))
msg("Part 1 done"); print(as.data.frame(baselines |> mutate(across(where(is.double), \(x) round(x, 3)))))
}

# ---- Part 2: binary REGE vs degree-preserving nulls --------------------------------
if (2 %in% PARTS) {
rewire_A <- function(A) {
  g <- graph_from_adjacency_matrix(A, mode = "directed")
  g2 <- rewire(g, keeping_degseq(loops = FALSE, niter = 20 * ecount(g)))
  m <- as_adjacency_matrix(g2, sparse = FALSE); dimnames(m) <- dimnames(A); m
}
test_binary <- function(label, unit, e, nodes) {
  A <- adj(e, nodes); keep <- rowSums(A) + colSums(A) > 0; A <- A[keep, keep]
  D <- direction(rownames(A), tibble(origin = rownames(A)[row(A)[A > 0]], destination = rownames(A)[col(A)[A > 0]]))
  stat <- function(A) { r <- rege_bin(A)
    c(r2dir_3 = r2_dir(r$s3, D), within_3 = unname(within_split(r$s3, D)["within"]),
      r2dir_c = r2_dir(r$sc, D), within_c = unname(within_split(r$sc, D)["within"]), smallest_c = unname(within_split(r$sc, D)["smallest"]), iterations = r$it) }
  obs <- stat(A)
  nul <- do.call(rbind, parallel::mclapply(seq_len(NN), function(i) { set.seed(cfg$seed + i); stat(rewire_A(A)) }, mc.cores = 2))
  tibble(network = label, unit = unit, nodes = nrow(A), ties = sum(A),
         obs_r2dir_3 = obs["r2dir_3"], null_r2dir_3 = mean(nul[, "r2dir_3"]),
         obs_within_3 = obs["within_3"], null_within_3 = mean(nul[, "within_3"]), p_within_3 = (1 + sum(nul[, "within_3"] >= obs["within_3"])) / (NN + 1),
         obs_r2dir_c = obs["r2dir_c"], obs_within_c = obs["within_c"], null_within_c = mean(nul[, "within_c"]),
         p_within_c = (1 + sum(nul[, "within_c"] >= obs["within_c"])) / (NN + 1), smallest_c = obs["smallest_c"], iterations = obs["iterations"])
}
nb <- list()
for (y in sort(unique(ref$period))) { e <- ref |> filter(period == y); nb[[paste("ref", y)]] <- test_binary("Refugee arrivals", y, e, sort(unique(c(e$origin, e$destination)))) }
msg("  refugee arrivals done")
for (y in c(2000, 2010, 2020)) for (th in c(10, 100)) {
  e <- dis |> filter(period == y, flow >= th); nb[[paste("dis", y, th)]] <- test_binary(paste0("Refugees + asylum, ties >= ", th), y, e, sort(unique(c(e$origin, e$destination)))) }
msg("  combined refugee pilot done")
for (p in sort(unique(bb$period))) { e <- bb |> filter(period == p); nb[[paste("bb", p)]] <- test_binary("Migrants, 10% net backbone", p, e, sort(unique(c(e$origin, e$destination)))) }
null_bin <- bind_rows(nb); write_csv(null_bin, file.path(outdir, "null_binary.csv"))
msg("Part 2 done"); print(as.data.frame(null_bin |> mutate(across(where(is.double), \(x) round(x, 3)))))
}

# ---- Part 3: do flow sizes add relational structure? (weight-permutation null) -----
if (3 %in% PARTS) {
# tol / max_iter: 1e-4 / 300 for refugee years; 1e-3 / 60 for the dense migrant network,
# as in migrant_rege_luczkovich.R (at 1e-4 one migrant fit takes far longer)
test_weighted <- function(label, unit, e, n_null, threads, tol = 1e-4, max_iter = 300) {
  nodes <- sort(unique(c(e$origin, e$destination))); W <- adj(e, nodes, log1p(e$flow))
  fit <- function(W) { invisible(capture.output(r <- rege_ratio_cpp(W, max_iter, tol, threads))); c(best = best_r2(r$similarity), it = length(r$change)) }
  obs <- fit(W); idx <- which(W > 0)
  nul <- do.call(rbind, lapply(seq_len(n_null), function(i) { set.seed(cfg$seed + 1000 + i); W2 <- W; W2[idx] <- sample(W[idx]); fit(W2) }))
  tibble(network = label, unit = unit, nodes = length(nodes), ties = length(idx), obs_best_r2 = obs["best"], null_best_r2 = mean(nul[, "best"]),
         null_max = max(nul[, "best"]), p = (1 + sum(nul[, "best"] >= obs["best"])) / (n_null + 1), iterations = obs["it"])
}
nw <- list()
for (y in c(2000, 2010, 2020)) nw[[paste("dis", y)]] <- test_weighted("Refugees + asylum, log flows", y, dis |> filter(period == y), NN, 2)
write_csv(bind_rows(nw), file.path(outdir, "null_weighted.csv"))
msg("  combined weighted pilot done"); t0 <- Sys.time()
nw$mig <- test_weighted("Migrants, gross log flows", 2015, read_csv(file.path(cfg$root, "data/raw/bilat_mig.csv"), show_col_types = FALSE) |>
  filter(year0 == 2010, orig != dest, da_pb_closed > 0) |> transmute(origin = orig, destination = dest, flow = da_pb_closed), 9, 2, tol = 1e-3, max_iter = 60)
msg("  migrant weighted test: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
null_w <- bind_rows(nw); write_csv(null_w, file.path(outdir, "null_weighted.csv"))
msg("Part 3 done"); print(as.data.frame(null_w |> mutate(across(where(is.double), \(x) round(x, 3)))))
}

# ---- Part 4: direction classes over time and across tie rules ----------------------
if (4 %in% PARTS) {
classes <- function(e_all, nodes_all, rule) e_all |> group_split(period) |> map_dfr(function(e) {
  y <- e$period[1]; nd <- nodes_all |> filter(period == y) |> pull(iso3)
  tibble(period = y, iso3 = nd, class = direction(nd, rule(e)))
})
nodes_of <- function(e) bind_rows(e |> transmute(iso3 = origin, period), e |> transmute(iso3 = destination, period)) |> distinct()
rules <- list(
  list("Refugee arrivals", "at least 1 (all recorded)", ref, \(e) e),
  list("Refugees + asylum", "at least 1 (all recorded)", dis, \(e) e),
  list("Refugees + asylum", "at least 10", dis, \(e) filter(e, flow >= 10)),
  list("Refugees + asylum", "at least 100", dis, \(e) filter(e, flow >= 100)),
  list("Refugees + asylum", "at least 1,000", dis, \(e) filter(e, flow >= 1000)),
  list("Refugees + asylum", "backbone 10%", dis, \(e) e |> group_by(origin) |> mutate(so = flow / sum(flow)) |> group_by(destination) |> mutate(si = flow / sum(flow)) |> ungroup() |> filter(so >= .1 | si >= .1)),
  list("Migrants (pseudo-Bayesian)", "net backbone 5%", mig_pb, \(e) backbone(e, .05)),
  list("Migrants (pseudo-Bayesian)", "net backbone 10%", mig_pb, \(e) backbone(e, .10)),
  list("Migrants (pseudo-Bayesian)", "net backbone 20%", mig_pb, \(e) backbone(e, .20)),
  list("Migrants (minimisation)", "net backbone 10%", mig_min, \(e) backbone(e, .10)))
cl_all <- map_dfr(rules, function(r) classes(r[[3]], nodes_of(r[[3]]), r[[4]]) |> mutate(network = r[[1]], rule = r[[2]]))
step <- function(nw) if (grepl("Migrant", nw)) 5 else 1
pers <- cl_all |> arrange(network, rule, iso3, period) |> group_by(network, rule, iso3) |>
  mutate(same = ifelse(period == lag(period) + step(network[1]), class == lag(class), NA)) |>
  group_by(network, rule) |> summarise(country_periods = n(), consecutive_pairs = sum(!is.na(same)), persistence = mean(same, na.rm = TRUE), .groups = "drop")
shares <- cl_all |> count(network, rule, class) |> group_by(network, rule) |> mutate(share = n / sum(n)) |> ungroup()
write_csv(pers, file.path(outdir, "persistence.csv")); write_csv(shares, file.path(outdir, "class_shares.csv"))
# agreement of the migrant direction classes across flow estimates and backbone shares
m <- cl_all |> filter(grepl("Migrant", network)) |> mutate(v = paste(network, rule)) |> select(v, iso3, period, class) |> pivot_wider(names_from = v, values_from = class)
vv <- setdiff(names(m), c("iso3", "period")); ref_v <- "Migrants (pseudo-Bayesian) net backbone 10%"
mig_est <- map_dfr(setdiff(vv, ref_v), \(v) { ok <- !is.na(m[[v]]) & !is.na(m[[ref_v]]); tibble(compared_with_reference = v, ari = adjusted_rand(m[[v]][ok], m[[ref_v]][ok]), same_class = mean(m[[v]][ok] == m[[ref_v]][ok])) })
write_csv(mig_est, file.path(outdir, "migrant_estimates.csv"))
# refugee small counts and asylum coverage
rc <- tibble(dataset = c("Refugee arrivals", "Refugees + asylum"), flows = c(nrow(ref), nrow(dis)),
             share_exactly_5 = c(mean(ref$flow == 5), mean(dis$flow == 5)), share_at_most_10 = c(mean(ref$flow <= 10), mean(dis$flow <= 10)))
write_csv(rc, file.path(outdir, "small_counts.csv"))
options(width = 220)
print(as.data.frame(pers |> mutate(across(where(is.double), \(x) round(x, 3)))))
print(as.data.frame(shares |> select(-n) |> pivot_wider(names_from = class, values_from = share) |> mutate(across(where(is.double), \(x) round(x, 3)))))
print(as.data.frame(mig_est |> mutate(across(where(is.double), \(x) round(x, 3))))); print(as.data.frame(rc))
msg("Done: ", outdir)
}
