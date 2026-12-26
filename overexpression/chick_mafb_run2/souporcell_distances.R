## Pairwise cluster genotype distances for the k=6 run, at a grid of depth cuts.
## The two arms share no birds, so every B x M pair is a known different-bird
## comparison -- a measured null, not an assumed one.
suppressPackageStartupMessages({ library(tidyverse); library(qs2) })
STABLE_R <- path.expand("~/ssd/rstudio/stable/R")
for (f in c("souporcell_helpers.R", "souporcell_qc.R")) source(file.path(STABLE_R, f))
select <- dplyr::select; filter <- dplyr::filter; count <- dplyr::count

OUT <- "/ssd/brad/rstudio/multiome/song-system-grn/overexpression/chick_mafb_run2/souporcell"
gt_raw <- qs_read(file.path(OUT, "gt_raw.qs2"), nthreads = 8)

masked_at <- function(d) imap(gt_raw, function(x, nm) {
  m <- mask_low_depth(x$gt, x$depth, min_depth = d)
  rownames(m) <- paste0(nm, "_cl", rownames(m)); m
})

depth_grid <- c(3, 5, 10, 20)
sweep <- map(set_names(depth_grid, depth_grid), ~ cluster_pair_distances(masked_at(.x)))
qs_save(sweep, file.path(OUT, "pair_dists_sweep.qs2"), nthreads = 8)

arm <- function(x) substr(sub("_cl.*", "", x), 1, 1)

long <- imap_dfr(sweep, function(pd, d) {
  imap_dfr(pd, function(x, pair) {
    expand_grid(i = rownames(x$dist), j = colnames(x$dist)) |>
      mutate(dist = as.vector(t(x$dist)), n_sites = as.vector(t(x$n_sites)))
  }) |> mutate(min_depth = as.integer(d))
}) |>
  mutate(comparison = if_else(arm(i) == arm(j), "within-arm", "cross-arm (known different birds)"))

cat("\n=== distance distribution by comparison type ===\n")
long |> group_by(min_depth, comparison) |>
  summarise(n = n(), min = round(min(dist, na.rm = TRUE), 3),
            q05 = round(quantile(dist, .05, na.rm = TRUE), 3),
            median = round(median(dist, na.rm = TRUE), 3),
            max = round(max(dist, na.rm = TRUE), 3),
            med_sites = median(n_sites), .groups = "drop") |> print(n = 20)

cat("\n=== within-arm: the smallest distance each cluster has in each other library ===\n")
best <- long |> filter(comparison == "within-arm") |>
  mutate(lib_j = sub("_cl.*", "", j)) |>
  group_by(min_depth, i, lib_j) |> slice_min(dist, n = 1, with_ties = FALSE) |> ungroup()
best |> group_by(min_depth) |>
  summarise(n = n(), min = round(min(dist), 3), median = round(median(dist), 3),
            q95 = round(quantile(dist, .95), 3), max = round(max(dist), 3), .groups = "drop") |> print()

cat("\n=== separation: best within-arm match vs the cross-arm null ===\n")
long |> group_by(min_depth) |>
  summarise(cross_min = round(min(dist[comparison != "within-arm"], na.rm = TRUE), 3),
            cross_q01 = round(quantile(dist[comparison != "within-arm"], .01, na.rm = TRUE), 3),
            .groups = "drop") |>
  left_join(best |> group_by(min_depth) |> summarise(best_max = round(max(dist), 3)), by = "min_depth") |>
  mutate(gap = cross_min - best_max) |> print()
