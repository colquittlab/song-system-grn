## Load the seven k=6 souporcell VCFs into genotype + depth matrices and cache them.
## Split out from the analysis because the read is the expensive step (~200 MB VCF each).
suppressPackageStartupMessages({
  library(tidyverse); library(furrr); library(qs2)
})
STABLE_R <- path.expand("~/ssd/rstudio/stable/R")
for (f in c("souporcell_helpers.R", "souporcell_qc.R")) {
  p <- file.path(STABLE_R, f)
  if (!file.exists(p)) stop("Missing helper: ", p, call. = FALSE)
  source(p)
}

DATA   <- "/hdd/brad/pipseq/261223_chicken_mafb"
LIBS   <- c("B1", "B2", "B3", "B4", "M2", "M3", "M4")
K      <- 6L
OUT    <- "/ssd/brad/rstudio/multiome/song-system-grn/overexpression/chick_mafb_run2/souporcell"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

vcfs <- set_names(file.path(DATA, LIBS, paste0("souporcell_", K), "cluster_genotypes.vcf"), LIBS)
stopifnot(all(file.exists(vcfs)))

## genome= is only a label for readVcf; these are UCSC-named chicken contigs.
plan(multisession, workers = 7)
gt_raw <- future_map(vcfs, ~ load_gt_matrix(.x, genome = "bGalGal1_ucsc", slim = TRUE),
                     .options = furrr_options(seed = TRUE))
plan(sequential)

qs_save(gt_raw, file.path(OUT, "gt_raw.qs2"), nthreads = 8)
cat("saved", file.path(OUT, "gt_raw.qs2"), "\n")
print(depth_summary(gt_raw))
