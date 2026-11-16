# =============================================================================
# second_order_classes.R — what the finer REGE roles of the refugee network are
#
#   Rscript analysis/second_order_classes.R [config.yml] [dataset]
#   (after run_pipeline.R). dataset: unhcr (arrivals, REGE roles; default) or
#   unhcr_displacement (direction classes, ties >= 100 people; part 1 skipped,
#   class 4 "no substantial flow" left out of the partner rules)
#
# Cutting the regular-equivalence tree of the refugee network below three roles
# (k = 4-6) splits the direction classes by the direction classes of partners:
#   sender only   -> sends only to two-way countries  /  sends to at least one receiver-only country
#   receiver only -> hosts refugees from at least one two-way country  /  only from sender-only countries
# This script (1) checks that the k = 4 and k = 6 groups are exactly these rules,
# (2) asks whether these partner patterns are more or less common than in random
# networks with the same in- and out-degrees (99 rewirings per year; the direction
# classes are kept), and (3) reports year-to-year persistence of the five
# "second-order" classes (consecutive years only).
#
# Writes <output_dir>/role_identification/second_order_{rules,null,persistence}.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr); library(igraph) })
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
a <- commandArgs(trailingOnly = TRUE)
cfg <- read_config(if (length(a)) a[1] else "config.yml")
ds <- if (length(a) > 1) a[2] else "unhcr"
O <- function(...) file.path(cfg$root, cfg$output_dir, ...)
rc <- modifyList(cfg$roles, cfg$flows[[ds]]$roles %||% list())
THR <- if (identical(rc$method, "direction")) max(unlist(rc$thresholds)) else 1
sfx <- if (ds == "unhcr") "" else paste0("_", ds)
NN <- 99; set.seed(cfg$seed)

rr <- read_csv(O(ds, "roles_by_country_period.csv"), show_col_types = FALSE)
has_rege <- file.exists(O(ds, "rege_similarity.rds")) && !identical(rc$method, "direction")
if (has_rege) {
  S <- readRDS(O(ds, "rege_similarity.rds")); if (is.list(S) && !is.matrix(S)) S <- S$similarity
  hc <- hclust(as.dist(1 - S), "average"); key <- paste0(rr$iso3, "_", rr$period)
  rr$k4 <- cutree(hc, 4)[key]; rr$k6 <- cutree(hc, 6)[key]
}
fl <- read_flows(cfg, ds) |> filter(origin != destination, flow >= THR)

# second-order class of every node of one year's edge list
second_order <- function(e) {
  nodes <- sort(unique(c(e$origin, e$destination)))
  so <- nodes %in% e$origin; si <- nodes %in% e$destination
  D <- setNames(ifelse(so & si, "two-way", ifelse(so, "sender only", "receiver only")), nodes)
  dd <- tapply(D[e$destination] == "two-way", e$origin, all)        # all destinations two-way
  oo <- tapply(D[e$origin] == "two-way", e$destination, any)        # any origin two-way
  tibble(iso3 = nodes, D = unname(D),
         C = case_when(D == "sender only" & dd[nodes] %in% TRUE ~ "sender only, to two-way only",
                       D == "sender only" ~ "sender only, to a receiver-only",
                       D == "receiver only" & oo[nodes] %in% TRUE ~ "receiver only, from a two-way",
                       D == "receiver only" ~ "receiver only, from senders only",
                       TRUE ~ "two-way"))
}
cl <- fl |> group_by(period) |> group_modify(\(e, k) second_order(e)) |> ungroup()
x <- rr |> left_join(cl, by = c("iso3", "period"))
x <- x |> filter(!is.na(C))      # class 4 (no tie of THR people) has no partners
rules <- if (has_rege) bind_rows(x |> filter(role == 1) |> count(k = "k = 4", group = k4, class = C),
                   x |> filter(role == 3) |> count(k = "k = 6", group = k6, class = C)) else x |> count(class = C)
write_csv(rules, O("role_identification", paste0("second_order_rules", sfx, ".csv"))); print(as.data.frame(rules))

# null: share of sender-only countries sending only to two-way countries, and of
# receiver-only countries hosting someone from a two-way country
stat <- function(e) { c2 <- second_order(e)
  c(s_twoway_only = mean(c2$C[c2$D == "sender only"] == "sender only, to two-way only"),
    r_from_twoway = mean(c2$C[c2$D == "receiver only"] == "receiver only, from a two-way")) }
rew <- function(e) {
  g <- graph_from_data_frame(e |> select(origin, destination), directed = TRUE)
  g2 <- rewire(g, keeping_degseq(loops = FALSE, niter = 20 * ecount(g)))
  as_data_frame(g2) |> transmute(origin = from, destination = to)
}
nul <- fl |> group_split(period) |> map_dfr(function(e) {
  ob <- stat(e); nl <- do.call(rbind, map(seq_len(NN), \(i) { set.seed(cfg$seed + i); stat(rew(e)) }))
  tibble(period = e$period[1], stat = names(ob), observed = ob, null_mean = colMeans(nl),
         p_high = (1 + colSums(t(t(nl) >= ob))) / (NN + 1), p_low = (1 + colSums(t(t(nl) <= ob))) / (NN + 1))
})
write_csv(nul, O("role_identification", paste0("second_order_null", sfx, ".csv")))
print(as.data.frame(nul |> group_by(stat) |> summarise(observed = mean(observed), null = mean(null_mean),
  years_high = sum(p_high <= .05), years_low = sum(p_low <= .05), n = n()) |> mutate(across(where(is.double), \(v) round(v, 3)))))

ps <- x |> arrange(iso3, period) |> group_by(iso3) |>
  mutate(consec = period == lag(period) + 1, same = C == lag(C), prev = lag(C)) |> ungroup() |> filter(consec %in% TRUE) |>
  group_by(class = prev) |> summarise(pairs = n(), persistence = mean(same), .groups = "drop")
ps <- bind_rows(ps, tibble(class = "all", pairs = sum(ps$pairs), persistence = weighted.mean(ps$persistence, ps$pairs)))
write_csv(ps, O("role_identification", paste0("second_order_persistence", sfx, ".csv"))); print(as.data.frame(ps))
print(x |> count(C) |> mutate(share = round(n / sum(n), 3)))
