# =============================================================================
# role_perturbation.R — do weighted REGE roles survive small changes to the data?
#
#   Rscript analysis/role_perturbation.R [config.yml]
#
# Combined UNHCR data (refugees, refugee-like, asylum applications, others of
# concern), years 2000, 2010, 2020; ratio REGE (src/rege_ratio.cpp) on log(1 + flow)
# to convergence; 3 roles by average linkage, as in displacement_weighted_roles.R.
# Each perturbation is compared with the unperturbed roles of the same year
# (adjusted Rand index on the countries present in both):
#   drop_le10   remove flows of 10 people or fewer (UNHCR rounds small counts)
#   noise_10    multiply every flow by exp(e), e ~ N(0, 0.1^2)   (about +-10%)
#   noise_30    the same with sd 0.3
#   drop_5pct   remove 5% of the ties at random
# Each random perturbation is repeated 10 times (fixed seeds). For reference, the
# same is done for the direction classes (send only / receive only / both) of the
# graph of all recorded flows.
#
# Writes <output_dir>/role_identification/perturbation.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
if (Sys.info()[["sysname"]] == "Linux") Sys.setenv(PKG_CXXFLAGS = "-fopenmp", PKG_LIBS = "-fopenmp")
invisible(capture.output(Rcpp::sourceCpp("src/rege_ratio.cpp")))
O <- function(...) file.path(cfg$root, cfg$output_dir, ...)
dis <- read_flows(cfg, "unhcr_displacement") |> filter(origin != destination, flow >= 1)

roles_of <- function(e) {
  nodes <- sort(unique(c(e$origin, e$destination)))
  W <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  W[cbind(match(e$origin, nodes), match(e$destination, nodes))] <- log1p(e$flow)
  invisible(capture.output(r <- rege_ratio_cpp(W, 300, 1e-4, 1)))
  so <- nodes %in% e$origin; si <- nodes %in% e$destination
  list(role = setNames(cutree(hclust(as.dist(1 - r$similarity), "average"), 3), nodes),
       dir = setNames(ifelse(so & si, "both", ifelse(so, "send only", "receive only")), nodes))
}
cmp <- function(a, b) { n <- intersect(names(a$role), names(b$role))
  c(roles = adjusted_rand(a$role[n], b$role[n]), direction = adjusted_rand(a$dir[n], b$dir[n])) }
perturb <- list(
  drop_le10 = function(e, i) filter(e, flow > 10),
  noise_10  = function(e, i) { set.seed(cfg$seed + i); mutate(e, flow = flow * exp(rnorm(n(), 0, 0.1))) },
  noise_30  = function(e, i) { set.seed(cfg$seed + i); mutate(e, flow = flow * exp(rnorm(n(), 0, 0.3))) },
  drop_5pct = function(e, i) { set.seed(cfg$seed + i); e[-sample(nrow(e), round(0.05 * nrow(e))), ] })
res <- list()
for (y in c(2000, 2010, 2020)) {
  e <- dis |> filter(period == y); base <- roles_of(e)
  for (p in names(perturb)) {
    reps <- if (p == "drop_le10") 1 else 10
    x <- map(seq_len(reps), \(i) cmp(base, roles_of(perturb[[p]](e, i))))
    res[[paste(y, p)]] <- tibble(year = y, perturbation = p, reps = reps,
      ari_roles = mean(map_dbl(x, "roles")), min_ari_roles = min(map_dbl(x, "roles")), ari_direction = mean(map_dbl(x, "direction")))
  }
  msg("  ", y, " done")
}
res <- bind_rows(res); write_csv(res, O("role_identification", "perturbation.csv"))
print(as.data.frame(res |> mutate(across(where(is.double), \(x) round(x, 3)))))
print(as.data.frame(res |> group_by(perturbation) |> summarise(across(c(ari_roles, min_ari_roles, ari_direction), mean)) |> mutate(across(where(is.double), \(x) round(x, 3)))))
