# =============================================================================
# migrant_valued_drivers.R — drivers of the valued migrant roles
#
#   Rscript analysis/migrant_valued_drivers.R [config.yml]    (after migrant_valued_roles.R)
#
# The refugee specification (mixed logit with a country random intercept, R/models.R)
# cannot be used here: countries almost never change role, so the random intercept
# absorbs the outcome (its SD is 13 to 71 on the log-odds scale; see mixed_check.csv).
# Two questions that the data can answer:
#
#   1. Who holds a role? Pooled logit, country-clustered: hub (V1) vs others, and
#      small or micro (V3, V4) vs others. Mostly differences between countries.
#      With and without log population, because the roles follow size.
#   2. What goes with change over time? Linear model with country and period fixed
#      effects for log10 outflow, log10 inflow and log10 total flow. Within countries.
#
# Short driver list (one term per family; the largest role has only 25 countries).
# Covariates are transformed and standardized as in prepare_model_data().
# Intervals: 95% percentile, country cluster bootstrap (1,000 resamples).
# Writes to <output_dir>/undesa_valued/: role_drivers.csv, change_drivers.csv,
#   mixed_check.csv, model_sample.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE); cfg <- read_config(if (length(a)) a[1] else "config.yml"); set.seed(cfg$seed)
outdir <- dirname(out_path(cfg, "undesa_valued", "x")); B <- 1000
X <- c("gdp_pc", "conflict_deaths", "drought12_ext", "spei48_dec", "flood_affected", "storm_affected")
ro <- read_csv(file.path(outdir, "roles_by_country_period.csv"), show_col_types = FALSE)
drv <- read_csv(out_path(cfg, "undesa", "drivers_by_country_period.csv"), show_col_types = FALSE)
c2 <- cfg; c2$models$within_between <- NULL; c2$models$income_groups <- NULL; c2$models$slopes_by_group <- NULL; c2$models$baseline <- NULL; c2$models$covariates <- X
d <- prepare_model_data(c2, ro |> filter(!is.na(role)), drv)$data |>
  left_join(ro |> select(iso3, period, outflow, inflow), by = c("iso3", "period")) |> left_join(drv |> select(iso3, period, pop), by = c("iso3", "period")) |>
  filter(!is.na(pop)) |> mutate(log_pop = as.numeric(scale(log(pop))), hub = as.integer(role == 1), small = as.integer(role >= 3),
    log_out = log10(outflow + 1), log_in = log10(inflow + 1), log_total = log10(outflow + inflow + 1))
write_csv(d, file.path(outdir, "model_sample.csv"))
msg("sample: ", nrow(d), " country-periods, ", n_distinct(d$iso3), " countries; hubs ", sum(d$hub), " (", n_distinct(d$iso3[d$hub == 1]), " countries), small or micro ", sum(d$small), " (", n_distinct(d$iso3[d$small == 1]), ")")
rows <- split(seq_len(nrow(d)), d$iso3)
boot <- \(fun) { o <- fun(d); b <- replicate(B, { k <- sample(length(rows), replace = TRUE); e <- d[unlist(rows[k]), ]; e$iso3 <- rep(seq_along(k), lengths(rows[k])); tryCatch(fun(e), error = \(e) o * NA) })
  b[abs(b) > 10] <- NA
  tibble(term = names(o), estimate = o, low = apply(b, 1, quantile, .025, na.rm = TRUE), high = apply(b, 1, quantile, .975, na.rm = TRUE), usable = rowSums(!is.na(b))) }
logit <- \(y, cv) \(e) { g <- suppressWarnings(glm.fit(cbind(1, as.matrix(e[cv]), model.matrix(~ factor(e$period, levels = sort(unique(d$period))))[, -1]), e[[y]], family = binomial())); if (!g$converged) stop("no"); setNames(g$coefficients[seq_along(cv) + 1], cv) }
r1 <- bind_rows(map(c("hub", "small"), \(y) bind_rows(boot(logit(y, X)) |> mutate(model = "drivers"), boot(logit(y, c(X, "log_pop"))) |> mutate(model = "drivers + population")) |> mutate(role = y))) |>
  mutate(odds_ratio = exp(estimate), or_low = exp(low), or_high = exp(high))
write_csv(r1, file.path(outdir, "role_drivers.csv")); print(as.data.frame(r1 |> transmute(role, model, term, OR = round(odds_ratio, 2), low = round(or_low, 2), high = round(or_high, 2), usable, clear = or_low > 1 | or_high < 1)))
# country effects removed by demeaning within country; period effects as (demeaned) dummies
PD <- model.matrix(~ factor(d$period))[, -1]; colnames(PD) <- paste0("p", seq_len(ncol(PD))); d <- bind_cols(d, as_tibble(PD))
fe <- \(y, cv) \(e) { M <- as.matrix(e[c(y, cv, colnames(PD))]); g <- as.integer(factor(e$iso3)); M <- M - (rowsum(M, g) / tabulate(g))[g, ]
  setNames(lm.fit(M[, -1], M[, 1])$coefficients[seq_along(cv)], cv) }
r2 <- bind_rows(map(c("log_out", "log_in", "log_total"), \(y) boot(fe(y, c(X, "log_pop"))) |> mutate(outcome = y))) |> mutate(percent = 100 * (10^estimate - 1), pct_low = 100 * (10^low - 1), pct_high = 100 * (10^high - 1))
write_csv(r2, file.path(outdir, "change_drivers.csv")); print(as.data.frame(r2 |> transmute(outcome, term, percent = round(percent, 1), low = round(pct_low, 1), high = round(pct_high, 1), clear = low > 0 | high < 0)))
# why the mixed logit is not used
mc <- map_dfr(1:4, \(r) { md <- prepare_model_data(cfg, ro |> filter(!is.na(role)), drv); e <- md$data; e$y <- as.integer(e$role == r)
  f <- suppressWarnings(glmmTMB::glmmTMB(model_formula("y", md$covariates, "factor"), data = e, family = binomial)); s <- e |> group_by(iso3) |> summarise(v = n_distinct(y))
  tibble(role = r, country_periods = sum(e$y), countries_that_switch = sum(s$v > 1), random_intercept_sd = sqrt(as.numeric(glmmTMB::VarCorr(f)$cond$iso3)), hessian_ok = isTRUE(f$sdr$pdHess)) })
write_csv(mc, file.path(outdir, "mixed_check.csv")); print(as.data.frame(mc)); msg("Done")

# ---- checks on the change models ----------------------------------------------------
# other estimate (minimisation), no small or micro countries, country trends, no conflict or
# income terms, and a placebo: the driver value of the NEXT period (should show nothing)
gross <- \(m) { c3 <- cfg; c3$flows$undesa$value <- m; c3$flows$undesa$net <- FALSE; f <- read_flows(c3, "undesa") |> filter(origin != destination)
  full_join(f |> group_by(iso3 = origin, period) |> summarise(o = sum(flow), .groups = "drop"), f |> group_by(iso3 = destination, period) |> summarise(i = sum(flow), .groups = "drop"), by = c("iso3", "period")) |>
    mutate(across(c(o, i), \(x) coalesce(x, 0))) }
d <- d |> left_join(gross("da_min_closed") |> transmute(iso3, period, min_out = log10(o + 1), min_in = log10(i + 1), min_total = log10(o + i + 1)), by = c("iso3", "period"))
full <- d; KEY <- c("gdp_pc", "conflict_deaths", "drought12_ext")
run <- \(data, ys, cv, lab, trend = FALSE) { d <<- data; rows <<- split(seq_len(nrow(d)), d$iso3)
  bind_rows(map(ys, \(y) { f <- if (!trend) fe(y, cv) else \(e) { g <- as.integer(factor(e$iso3)); t <- e$period / 5; M <- as.matrix(e[c(y, cv, colnames(PD))])
      dt <- \(v) { m <- \(q) (rowsum(q, g) / tabulate(g))[g, ]; tc <- t - ave(t, g); v <- v - m(v); b <- rowsum(v * tc, g) / pmax(rowsum(tc^2, g)[, 1], 1e-9); v - b[g, ] * tc }
      M <- dt(M); setNames(lm.fit(M[, -1], M[, 1])$coefficients[seq_along(cv)], cv) }
    boot(f) |> mutate(outcome = sub("min_", "log_", y)) })) |> mutate(check = lab) }
ys <- c("log_out", "log_in", "log_total"); cv <- c(X, "log_pop")
lead1 <- full |> arrange(iso3, period) |> group_by(iso3) |> mutate(across(all_of(X), \(v) ifelse(lead(period) - period == 5, lead(v), NA))) |> ungroup() |> filter(!is.na(gdp_pc))
ck <- bind_rows(run(full, ys, cv, "main"), run(full |> filter(!is.na(min_out)), c("min_out", "min_in", "min_total"), cv, "minimisation estimate"), run(full |> filter(role <= 2), ys, cv, "without small and micro countries"),
  run(full, ys, cv, "country trends", TRUE), run(full, ys, c("drought12_ext", "log_pop"), "drought and population only"), run(lead1, ys, cv, "placebo: next period's drivers")) |> filter(term %in% KEY) |>
  mutate(percent = 100 * (10^estimate - 1), pct_low = 100 * (10^low - 1), pct_high = 100 * (10^high - 1))
write_csv(ck, file.path(outdir, "change_drivers_checks.csv"))
print(as.data.frame(ck |> transmute(term, outcome, check, v = sprintf("%.0f (%.0f, %.0f)%s", percent, pct_low, pct_high, ifelse(low > 0 | high < 0, "*", ""))) |> pivot_wider(names_from = outcome, values_from = v) |> arrange(term)))
