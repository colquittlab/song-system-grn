#!/usr/bin/env Rscript
# Figure 1 supplement (fig:sfigXenium, fig1-s5) -- per-section Xenium tiles for the GABA and oligodendrocyte rows.
#
# One PNG per (cell type, section): cells labelled by RCTD label transfer from the snRNA-seq hybrid labels (confident calls: singlet or confident
# doublet; >= 400 transcripts) in black over every profiled cell of the section in grey, posterior left, dorsal up. Same plotting as
# panel_F_xenium_spatial_maps.R / figure2/panel_C_xenium_spatial_maps.R, but each section is drawn on its own so the tiles drop straight into the
# type-by-section grid laid out in Inkscape, matching the Glut grid of fig2-s3 (figure2-s4/fig2-s3_glut-xenium_v1.svg).
#
# Columns are the five sections of bird OR52YW26 used in fig2-s3, ordered medial to lateral as labelled there (identified by matching the
# fig2-s3 Glut-DACH2-1 row against the ten-section map):
#   1.2 mm OR52YW26_1_4 | 1.7 mm OR52YW26_2_2 | 2.4 mm OR52YW26_1_7 | 2.7 mm OR52YW26_2_4 | 2.9 mm OR52YW26_2_7
#
# Tiles are 22.62 x 15.45 mm in the figure (the fig2-s3 tile size). Each is drawn at the physical size a section had in the ten-section maps
# (3.4 in wide, 250 dpi) so dot size and density match the fig2-s3 tiles, then scaled down in the SVG.
#
# Input: the RCTD calls, proseg centroids and transcript counts (common.R).
# Output: FIG1_OUT/sfig_xenium_tiles/<type>__<mm>.png and tile_counts.csv (cells drawn per tile)
#
#   Rscript figures/figure1/sfig_xenium_section_tiles.R
source(here::here("figures/figure1/common.R"))
MIN_TRANSCRIPTS <- 400
TYPES <- c("GABA-MGE-PVALB-3", "GABA-MGE-SST-1", "GABA-MGE-SST-2", "GABA-MGE-SST-3", "Oligo-1", "Oligo-2", "Oligo-3")
COLUMNS <- c("1.2mm" = "OR52YW26_1_4", "1.7mm" = "OR52YW26_2_2", "2.4mm" = "OR52YW26_1_7", "2.7mm" = "OR52YW26_2_4", "2.9mm" = "OR52YW26_2_7")
TILE_ASPECT <- 15.45 / 22.62   # height / width
TILE_W_IN <- 3.4
PAD <- 0.02                     # fraction of the section's extent left blank around it
# Point sizes enlarged from the ten-section maps (0.03 / 0.3) so dots match the fig2-s3 tiles at print size, which were cropped from
# lower-resolution renders
BG_SIZE <- 0.06
HL_SIZE <- 0.6

out_dir <- file.path(FIG1_OUT, "sfig_xenium_tiles")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

d <- read_xenium_calls() %>%
  filter(section_id %in% COLUMNS) %>%
  group_by(section_id) %>% group_modify(~ orient_xy(.x, .y$section_id, "x_centroid", "y_centroid")) %>% ungroup() %>%
  mutate(confident = spot_class %in% CONFIDENT_CLASSES)
stopifnot(all(TYPES %in% d$first_type), all(COLUMNS %in% d$section_id))

# Fixed window per section: the section's bounding box, padded, widened along one axis to the tile aspect
windows <- d %>% group_by(section_id) %>%
  summarise(x0 = min(x_centroid), x1 = max(x_centroid), y0 = min(y_centroid), y1 = max(y_centroid)) %>%
  mutate(w = (x1 - x0) * (1 + 2 * PAD), h = (y1 - y0) * (1 + 2 * PAD),
         w2 = pmax(w, h / TILE_ASPECT), h2 = pmax(h, w * TILE_ASPECT),
         cx = (x0 + x1) / 2, cy = (y0 + y1) / 2)

tile_plot <- function(sid, hl) {
  win <- windows[windows$section_id == sid, ]
  ggplot() +
    geom_point(data = d %>% filter(section_id == sid), aes(x_centroid, y_centroid), colour = "grey85", size = BG_SIZE, alpha = 0.5) +
    geom_point(data = hl, aes(x_centroid, y_centroid), colour = "#000000", size = HL_SIZE, alpha = 0.9) +
    coord_equal(xlim = win$cx + c(-1, 1) * win$w2 / 2, ylim = win$cy + c(-1, 1) * win$h2 / 2, expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
}

counts <- list()
for (ty in TYPES) {
  for (mm in names(COLUMNS)) {
    sid <- COLUMNS[[mm]]
    hl <- d %>% filter(section_id == sid, confident, nCount >= MIN_TRANSCRIPTS, first_type == ty)
    out <- file.path(out_dir, paste0(str_replace_all(ty, "[/-]", "_"), "__", mm, ".png"))
    ggsave(out, tile_plot(sid, hl), width = TILE_W_IN, height = TILE_W_IN * TILE_ASPECT, dpi = 250, bg = "transparent")
    counts[[length(counts) + 1]] <- tibble(cell_type = ty, column = mm, section_id = sid, n_cells = nrow(hl))
  }
  message("saved ", ty)
}
write_csv(bind_rows(counts), file.path(out_dir, "tile_counts.csv"))
