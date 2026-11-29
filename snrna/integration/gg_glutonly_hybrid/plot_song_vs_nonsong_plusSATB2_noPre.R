## Song vs non-song best-match score for the plusSATB2_noPre finch/chicken
## subset (finch hybrid labels + Glut-SATB2-1; chicken Ex_* minus Ex_Pre_*),
## one panel per method, built to sit side by side:
##
##   RPCA   reciprocal transfer score across the k.anchor sweep (SCT, k.filter
##          200, dims 40)
##   GSI    Spearman r (library-size-normalized counts, run_gsi.py)
##   SAMap  mapping score (native SAM preprocessing; samap/results/plusSATB2_noPre)
##   Composite  3-method (GSI + SAMap + RPCA ka 20) mapping confidence, 0-1
##          (composite/results/composite_plusSATB2_noPre)
##
## Each method uses its own recommended normalization (RPCA SCT, GSI library-size, SAMap native). Score per finch cluster = its best score
## against any chicken cluster; scores are method-specific, so compare the
## song/non-song pattern across panels, not the y values.
##
## Mean +/- SEM over clusters; two-sided Mann-Whitney rank-sum (RPCA: per
## k.anchor; * p < 0.05, ** p < 0.01, *** p < 0.001, unadjusted). Groups and
## tests come from song_nonsong_helpers.R, shared with the other song/non-song
## plots.
##
## Panels have matched height, type and margins and no per-panel caption, so
## they can be placed together as-is. The figure-legend text belongs in the
## assembled figure; a combined preview is also written.
##
## Run from anywhere inside the repo:
##   Rscript snrna/integration/gg_glutonly_hybrid/plot_song_vs_nonsong_plusSATB2_noPre.R

suppressMessages({
  library(here)
  library(dplyr)
  library(purrr)
  library(patchwork)
})
source(here("config/figure_theme.R"))
source(here("snrna/integration/gg_glutonly_hybrid/song_nonsong_helpers.R"))
## The library-size GSI table predates the HVCra-Pre -> -Int rename (087e732); map it on
## read so EXCLUDED_CLUSTERS drops it, as the assemble scripts do (PR #26).
read_score_mat <- function(path) {
  m <- as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  rownames(m) <- sub("^Glut-DACH2-HVCra-Pre$", "Glut-DACH2-HVCra-Int", rownames(m))
  m
}

out_dir <- file.path(gg_hybrid_dir, "song_vs_nonsong_plusSATB2_noPre")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

KA <- c(2, 5, 10, 20, 30, 50, 75, 100)
PANEL_H <- 2
RPCA_W <- 2.4
GROUP_W <- 1.15

## --- Scores and tests ---------------------------------------------------------

rpca <- map(KA, \(ka) rpca_scores("gg_glutonly_hybrid_plusSATB2_noPre", ka)) |>
  list_rbind()
gsi <- gsi_scores("gsi_corr_gg_glutonly_hybrid_plusSATB2_noPre_log.csv") |>
  mutate(method = "GSI")
samap <- samap_scores("plusSATB2_noPre") |>
  mutate(method = "SAMap")
composite <- composite_scores("composite_plusSATB2_noPre") |>
  mutate(method = "Composite")

rpca_stats <- song_nonsong_stats(rpca, "k_anchor")
gsi_stats <- song_nonsong_stats(gsi, "method")
samap_stats <- song_nonsong_stats(samap, "method")
composite_stats <- song_nonsong_stats(composite, "method")

## --- Panels -------------------------------------------------------------------

panel_theme <- function() {
  theme_fig() +
    theme(plot.title = element_text(size = FIG_PT_AXIS_TITLE + 1),
          plot.margin = margin(2, 3, 2, 2))
}

rpca_panel <- function(scores, stats) {
  means <- song_nonsong_means(scores, "k_anchor")
  sig <- song_nonsong_stars(means, stats, "k_anchor")
  lab <- means |> filter(k_anchor == max(k_anchor))
  dodge <- position_dodge(width = 0.06)

  ggplot(means, aes(k_anchor, mean, colour = group)) +
    geom_line(linewidth = 0.4, position = dodge) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem), width = 0.05,
                  linewidth = 0.3, position = dodge) +
    geom_point(size = 0.9, position = dodge) +
    geom_text(data = sig, aes(k_anchor, y, label = label), inherit.aes = FALSE,
              vjust = -0.2, size = fig_pt(6), colour = FIG_INK_SECONDARY) +
    geom_text(data = lab, aes(label = group), hjust = 0, nudge_x = 0.06,
              size = fig_pt(5), show.legend = FALSE) +
    scale_colour_manual(values = GROUP_COL, guide = "none") +
    scale_x_log10(breaks = KA, expand = fig_expand(0.04)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.08))) +
    coord_cartesian(clip = "off") +
    labs(title = "RPCA", x = "k.anchor", y = "Best reciprocal score") +
    panel_theme() +
    theme(plot.margin = margin(2, 20, 2, 2))
}

## Two-group panel: the x axis names the groups, so no legend is needed. Every
## panel's y axis starts at 0 so the gaps are not exaggerated side by side.
group_panel <- function(scores, stats, title, y_lab, y_from_zero) {
  means <- song_nonsong_means(scores, "method") |>
    mutate(group = factor(group, levels = c("song", "non-song")))
  p <- stats$p_mannwhitney
  top <- max(means$mean + means$sem)
  span <- top - if (y_from_zero) 0 else min(means$mean - means$sem)
  bracket_y <- top + 0.06 * span
  sig_lab <- if (stars(p) == "") sprintf("p = %.2f", p) else stars(p)

  y_scale <- if (y_from_zero) {
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.1)))
  } else {
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.1)))
  }

  ggplot(means, aes(group, mean, colour = group)) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem), width = 0.2,
                  linewidth = 0.3) +
    geom_point(size = 1.1) +
    annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y,
             colour = FIG_INK_SECONDARY, linewidth = 0.3) +
    annotate("text", x = 1.5, y = bracket_y, label = sig_lab, vjust = -0.3,
             size = fig_pt(if (stars(p) == "") 5 else 6), colour = FIG_INK_SECONDARY) +
    scale_colour_manual(values = GROUP_COL, guide = "none") +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    y_scale +
    coord_cartesian(clip = "off") +
    ## Invisible x title, same text as the RPCA panel's, so every panel's
    ## plotting area has the same height when the files are placed together.
    labs(title = title, x = "k.anchor", y = y_lab) +
    panel_theme() +
    theme(panel.grid.major.x = element_blank(),
          axis.title.x = element_text(colour = NA))
}

p_rpca <- rpca_panel(rpca, rpca_stats)
p_gsi <- group_panel(gsi, gsi_stats, "GSI", "Best GSI correlation (r)", TRUE)
p_samap <- group_panel(samap, samap_stats, "SAMap", "Best SAMap mapping score", TRUE)
p_composite <- group_panel(composite, composite_stats, "Composite", "Best composite confidence", TRUE)

fig_save(p_rpca, file.path(out_dir, "song_vs_nonsong_rpca"), RPCA_W, PANEL_H)
fig_save(p_gsi, file.path(out_dir, "song_vs_nonsong_gsi"), GROUP_W, PANEL_H)
fig_save(p_samap, file.path(out_dir, "song_vs_nonsong_samap"), GROUP_W, PANEL_H)
fig_save(p_composite, file.path(out_dir, "song_vs_nonsong_composite"), GROUP_W, PANEL_H)

combined <- (p_rpca | p_gsi | p_samap | p_composite) +
  plot_layout(widths = c(RPCA_W, GROUP_W, GROUP_W, GROUP_W))
fig_save(combined, file.path(out_dir, "song_vs_nonsong_combined"),
         RPCA_W + 3 * GROUP_W, PANEL_H)

## --- Stats --------------------------------------------------------------------

stats <- bind_rows(
  mutate(rpca_stats, method = "RPCA", .before = 1),
  mutate(gsi_stats, k_anchor = NA_real_),
  mutate(samap_stats, k_anchor = NA_real_),
  mutate(composite_stats, k_anchor = NA_real_)
) |>
  relocate(method, k_anchor)
write.csv(stats, file.path(out_dir, "song_vs_nonsong_plusSATB2_noPre_stats.csv"), row.names = FALSE)

print(as.data.frame(stats |>
  select(method, k_anchor, n_song, n_nonsong, song_mean, nonsong_mean,
         cliffs_delta, U, p_mannwhitney) |>
  mutate(across(where(is.double), \(x) signif(x, 3)))))
