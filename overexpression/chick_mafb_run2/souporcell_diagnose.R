suppressPackageStartupMessages({ library(tidyverse); library(qs2) })
STABLE_R <- path.expand("~/ssd/rstudio/stable/R")
for (f in c("souporcell_helpers.R", "souporcell_qc.R")) source(file.path(STABLE_R, f))
OUT <- "/ssd/brad/rstudio/multiome/song-system-grn/overexpression/chick_mafb_run2/souporcell"
gt_raw <- qs_read(file.path(OUT, "gt_raw.qs2"), nthreads = 8)
m10 <- imap(gt_raw, function(x, nm) {
  m <- mask_low_depth(x$gt, x$depth, min_depth = 10); rownames(m) <- paste0(nm, "_cl", rownames(m)); m })

cat("=== distances between a library's OWN 6 clusters (min_depth=10) ===\n")
print(within_library_distances(m10))

cat("\n=== genotype composition per library (fraction of called sites) ===\n")
print(imap_dfr(m10, function(m, nm) {
  v <- as.vector(m); v <- v[!is.na(v)]
  tibble(lib = nm, n = length(v), hom_ref = mean(v == 0), het = mean(v == 1), hom_alt = mean(v == 2))
}))

cat("\n=== full B1 within-library distance matrix ===\n")
print(round(cross_run_distance(m10$B1, m10$B1)$dist, 3))
cat("\n=== B1 vs B2 (same arm, should hold the same 6 birds) ===\n")
print(round(cross_run_distance(m10$B1, m10$B2)$dist, 3))
cat("\n=== B1 vs M2 (different birds, the null) ===\n")
print(round(cross_run_distance(m10$B1, m10$M2)$dist, 3))
