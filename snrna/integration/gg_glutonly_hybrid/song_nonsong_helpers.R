## Shared song vs non-song definitions and statistics for the gg_glutonly_hybrid
## plots (RPCA, SAMap, GSI), so every method groups clusters and tests them the
## same way.
##
##   source(here::here("snrna/integration/gg_glutonly_hybrid/song_nonsong_helpers.R"))
##
## Expects config/figure_theme.R to be sourced first (for FIG_PAL).

suppressMessages(library(dplyr))

## Matches position_palette.py: the hvc/lman/ra-position clusters are song.
## HVCra-Int is excluded outright (transcriptionally intermediate; see
## position_palette.EXCLUDED_CLUSTERS). Glut-SATB2-1 counts as non-song.
SONG_CLUSTERS <- c("Glut-DACH2-HVCra", "Glut-DACH2-HVCx", "Glut-DACH2-LMANco",
                   "Glut-DACH2-LMANsh", "Glut-CACNA1H-RA")
EXCLUDED_CLUSTERS <- "Glut-DACH2-HVCra-Int"

GROUP_COL <- c(song = FIG_PAL[2], `non-song` = FIG_PAL[1])

## Per finch cluster, its best score against any chicken cluster.
## `m` is a finch x chicken matrix (rows = finch clusters).
best_per_finch <- function(m) {
  m <- as.matrix(m)
  tibble(cluster = rownames(m), score = apply(m, 1, max)) |>
    filter(!cluster %in% EXCLUDED_CLUSTERS) |>
    mutate(group = if_else(cluster %in% SONG_CLUSTERS, "song", "non-song"))
}

sem <- function(x) sd(x) / sqrt(length(x))

cliffs_delta <- function(x, y) mean(sign(outer(x, y, "-")))

stars <- function(p) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", .default = "")
}

## Two-sided Mann-Whitney rank-sum test of song vs non-song within each level
## of `by`. Clusters are the unit (not cells), so Cliff's delta goes alongside p.
song_nonsong_stats <- function(scores, by) {
  scores |>
    group_by(across(all_of(by))) |>
    group_modify(function(d, key) {
      song <- d$score[d$group == "song"]
      non <- d$score[d$group == "non-song"]
      mw <- suppressWarnings(wilcox.test(song, non, alternative = "two.sided"))
      tibble(
        n_song = length(song), n_nonsong = length(non),
        song_mean = mean(song), song_sem = sem(song),
        nonsong_mean = mean(non), nonsong_sem = sem(non),
        cliffs_delta = cliffs_delta(song, non),
        U = unname(mw$statistic), p_mannwhitney = mw$p.value
      )
    }) |>
    ungroup()
}

## Group mean +/- SEM, plus the star labels positioned just above the higher
## error bar at each level of `by`.
song_nonsong_means <- function(scores, by) {
  scores |>
    group_by(across(all_of(c("group", by)))) |>
    summarise(mean = mean(score), sem = sem(score), .groups = "drop")
}

song_nonsong_stars <- function(means, stats, by) {
  means |>
    group_by(across(all_of(by))) |>
    summarise(y = max(mean + sem), .groups = "drop") |>
    left_join(select(stats, all_of(by), p_mannwhitney), by = by) |>
    mutate(label = stars(p_mannwhitney)) |>
    filter(label != "")
}

## --- Per-method score readers -----------------------------------------------
## Each returns best_per_finch() output for one run.

gg_hybrid_dir <- here::here("snrna/integration/gg_glutonly_hybrid")

read_score_mat <- function(path) as.matrix(read.csv(path, row.names = 1, check.names = FALSE))

## RPCA: reciprocity-weighted score, sqrt(fwd * t(rev)), from
## finch-integration-toolkit's reciprocal_score.symmetrize via reticulate. The
## toolkit is found by snrna/integration/integration_paths.py.
rpca_reciprocal_score <- local({
  mod <- NULL
  function() {
    if (is.null(mod)) {
      reticulate::py_require(c("numpy", "pandas"))
      paths <- reticulate::import_from_path("integration_paths",
                                            here::here("snrna/integration"))
      if (is.null(paths$TOOLKIT_DIR)) {
        stop("finch-integration-toolkit not found; clone colquittlab/finch-integration-toolkit ",
             "next to this repo or set FINCH_INTEGRATION_TOOLKIT.", call. = FALSE)
      }
      mod <<- reticulate::import("reciprocal_score")
    }
    mod
  }
})

rpca_scores <- function(tag, ka, kf = 200, dims = 40) {
  stub <- sprintf("%s_rpca_SCT_%%s_ka%d_kf%d_d%d_matrix.csv", tag, ka, kf, dims)
  cca_dir <- file.path(gg_hybrid_dir, "rpca/results/cca")
  fwd <- file.path(cca_dir, sprintf(stub, "finch_from_mouse"))
  rev <- file.path(cca_dir, sprintf(stub, "mouse_from_finch"))
  if (!file.exists(fwd) || !file.exists(rev)) {
    warning("missing ", tag, " ka=", ka, "; skipped", call. = FALSE)
    return(NULL)
  }
  mutate(best_per_finch(rpca_reciprocal_score()$symmetrize(fwd, rev)), k_anchor = ka)
}

## SAMap: raw MappingTable, finch-row x chicken-col block, bf_/gg_ prefixes
## dropped. Already symmetric between species, so no reciprocal correction.
samap_scores <- function(run_dir) {
  m <- read_score_mat(file.path(gg_hybrid_dir, "samap/results", run_dir, "samap_mapping_table.csv"))
  m <- m[startsWith(rownames(m), "bf_"), startsWith(colnames(m), "gg_"), drop = FALSE]
  dimnames(m) <- list(sub("^bf_", "", rownames(m)), sub("^gg_", "", colnames(m)))
  best_per_finch(m)
}

## GSI: Spearman r from gsi/run_gsi_sct.py.
gsi_scores <- function(file) {
  best_per_finch(read_score_mat(file.path(gg_hybrid_dir, "gsi/results", file)))
}

## Composite: 0-1 mapping confidence from composite/assemble_*.py (zaremba_sum /
## n_methods). Row max, like the per-method readers -- which can differ from the
## assemble script's "confidence at the rank-aggregate winner" when the two
## calls disagree.
composite_scores <- function(run_dir) {
  best_per_finch(read_score_mat(file.path(gg_hybrid_dir, "composite/results", run_dir,
                                          "composite_confidence_matrix.csv")))
}
