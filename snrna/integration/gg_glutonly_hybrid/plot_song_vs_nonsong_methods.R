## Song vs non-song best-match score for SAMap and GSI -- the counterpart of
## rpca/plot_song_vs_nonsong_ka.R for the two methods that have no k.anchor.
## The x axis is the finch/chicken subset instead.
##
## Score per finch cluster = its best score against any chicken cluster:
##   SAMap  raw MappingTable (bf x gg block). Already symmetric between the two
##          species, so no reciprocal correction (see
##          samap/plot_samap_transfer_heatmap_plusSATB2_noPre.py).
##   GSI    Spearman r from gsi/run_gsi_sct.py.
## Scores are method-specific: compare the song/non-song pattern across
## methods, not the absolute values.
##
## Mean +/- SEM over clusters; two-sided Mann-Whitney rank-sum per subset
## (* p < 0.05, ** p < 0.01, *** p < 0.001; unadjusted). Groups and tests come
## from song_nonsong_helpers.R, shared with the RPCA plot.
##
## Run from anywhere inside the repo:
##   Rscript snrna/integration/gg_glutonly_hybrid/plot_song_vs_nonsong_methods.R

suppressMessages({
  library(here)
  library(dplyr)
  library(purrr)
})
source(here("config/figure_theme.R"))
source(here("snrna/integration/gg_glutonly_hybrid/song_nonsong_helpers.R"))

gg_dir <- gg_hybrid_dir

## plusSATB2_noPreKCNH7 is left out: it was the incomplete first pass at
## removing the chicken Ex_Pre_* clusters, superseded by plusSATB2_noPre.
METHODS <- list(
  samap = list(
    title = "SAMap",
    y_lab = "Best SAMap mapping score",
    y_from_zero = TRUE,
    runs = list(
      "base\nlog-norm"            = \() samap_scores("hybrid"),
      "base\nSCT"                 = \() samap_scores("SCT"),
      "plusSATB2_noPre\nlog-norm" = \() samap_scores("plusSATB2_noPre"),
      "plusSATB2_noPre\nSCT"      = \() samap_scores("SCT_plusSATB2_noPre")
    )
  ),
  gsi = list(
    title = "GSI",
    y_lab = "Best GSI correlation (r)",
    y_from_zero = FALSE,
    runs = list(
      "base"            = \() gsi_scores("gsi_corr_gg_glutonly_hybrid_SCT.csv"),
      "plusSATB2"       = \() gsi_scores("gsi_corr_gg_glutonly_hybrid_plusSATB2_SCT.csv"),
      "noMeso"          = \() gsi_scores("gsi_corr_gg_glutonly_hybrid_noMeso_SCT.csv"),
      "plusSATB2_noPre" = \() gsi_scores("gsi_corr_gg_glutonly_hybrid_plusSATB2_noPre_SCT.csv")
    )
  )
)

plot_method <- function(scores, stats, spec, method) {
  means <- song_nonsong_means(scores, "run")
  sig <- song_nonsong_stars(means, stats, "run")
  lab <- means |> filter(run == last(levels(run)))
  dodge <- position_dodge(width = 0.35)
  n_lab <- stats |>
    distinct(n_song, n_nonsong) |>
    mutate(txt = sprintf("%d / %d", n_song, n_nonsong)) |>
    pull(txt) |>
    paste(collapse = ", ")

  y_scale <- if (spec$y_from_zero) {
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.1)))
  } else {
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.1)))
  }

  ggplot(means, aes(run, mean, colour = group)) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem), width = 0.15,
                  linewidth = 0.3, position = dodge) +
    geom_point(size = 1.1, position = dodge) +
    geom_text(data = sig, aes(run, y, label = label), inherit.aes = FALSE,
              vjust = -0.2, size = fig_pt(6), colour = FIG_INK_SECONDARY) +
    geom_text(data = lab, aes(label = group), hjust = 0, nudge_x = 0.28,
              size = fig_pt(5), show.legend = FALSE) +
    scale_colour_manual(values = GROUP_COL, guide = "none") +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    y_scale +
    coord_cartesian(clip = "off") +
    labs(title = spec$title,
         caption = sprintf("Mean ± SEM over clusters (song / non-song n = %s); Mann-Whitney, two-sided.",
                           n_lab),
         x = NULL, y = spec$y_lab) +
    theme_fig() +
    theme(plot.margin = margin(2, 22, 2, 2),
          panel.grid.major.x = element_blank())
}

iwalk(METHODS, function(spec, method) {
  scores <- imap(spec$runs, \(read, run) mutate(read(), run = run)) |>
    list_rbind() |>
    mutate(run = factor(run, levels = names(spec$runs)))
  stats <- song_nonsong_stats(scores, "run")

  out_dir <- file.path(gg_dir, method, "results/song_vs_nonsong")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  fig_save(plot_method(scores, stats, spec, method),
           file.path(out_dir, paste0("song_vs_nonsong_", method)),
           width = 3, height = 2.1)
  stats_out <- mutate(stats, run = gsub("\n", " ", as.character(run)))
  write.csv(stats_out, file.path(out_dir, paste0("song_vs_nonsong_", method, "_stats.csv")),
            row.names = FALSE)

  message("== ", method)
  print(as.data.frame(stats_out |>
    select(run, n_song, n_nonsong, song_mean, nonsong_mean, cliffs_delta, U, p_mannwhitney) |>
    mutate(across(where(is.double), \(x) signif(x, 3)))))
})
