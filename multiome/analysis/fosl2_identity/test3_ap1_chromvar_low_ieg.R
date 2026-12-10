#!/usr/bin/env Rscript
# Test 3 -- is AP-1 motif accessibility higher in C1H-RA than C1H-1 even in cells with little recent activity?
#
# Chromatin is slower than transcription: if the AP-1 signature of C1H-RA is a stable state, chromVAR AP-1 deviations should separate
# C1H-RA from C1H-1 within the lowest immediate-early-gene quartile; if it is a recent-activity readout, the difference should collapse
# there. Per cell: chromVAR deviation z-scores (CIS-BP human motifs; the cached glutamatergic subset of multiome/archr/chromvar.qmd) for
# the AP-1 motifs (AP1_TFS) and NFIA, and an IEG score from the paired gene expression (GeneExpressionMatrix; as in test 2).
#
# Input: ARCHR_GLUT_SUB (common.R). Outputs (OUT/): test3_cells.csv.gz, test3_by_quartile.csv, test3_ap1_by_ieg_quartile.pdf
#
#   Rscript multiome/analysis/fosl2_identity/test3_ap1_chromvar_low_ieg.R        (ArchR; ~10 min)
source(here::here("multiome/analysis/fosl2_identity/common.R"))
suppressMessages({library(ArchR); library(SummarizedExperiment)})   # ArchR attaches plyr: dplyr verbs below are namespaced
addArchRThreads(threads = 16)
proj <- loadArchRProject(ARCHR_GLUT_SUB, showLogo = FALSE)
stopifnot("MotifHSMatrix" %in% getAvailableMatrices(proj), "GeneExpressionMatrix" %in% getAvailableMatrices(proj))
cd <- as.data.frame(getCellColData(proj)); cells_use <- rownames(cd)[cd$cluster_hybrid %in% c(RA, C1H1)]

dev <- getMatrixFromProject(proj, useMatrix = "MotifHSMatrix")
z <- assay(dev, "z")[, intersect(colnames(dev), cells_use), drop = FALSE]
mot <- rownames(z)
pick <- function(tfs) mot[sub("_[0-9]+$", "", mot) %in% tfs]
ap1 <- pick(AP1_TFS); nfia <- pick("NFIA"); message("AP-1 motifs: ", paste(ap1, collapse = ", "), "\nNFIA motifs: ", paste(nfia, collapse = ", "))

ge <- getMatrixFromProject(proj, useMatrix = "GeneExpressionMatrix")
gm <- assay(ge, "GeneExpressionMatrix"); rownames(gm) <- rowData(ge)$name
gm <- gm[, colnames(z), drop = FALSE]
ieg <- intersect(IEGS, rownames(gm)); message("IEG score from: ", paste(ieg, collapse = ", "))
lg <- log1p(as.matrix(gm[ieg, , drop = FALSE]))            # ArchR gene expression is depth-normalized; log1p then z per gene
Z <- t(scale(t(lg))); Z[is.na(Z)] <- 0

cells <- tibble(cell = colnames(z), cluster = cd[colnames(z), "cluster_hybrid"], ieg_score = colMeans(Z),
                ap1_z = colMeans(z[ap1, , drop = FALSE]), nfia_z = if (length(nfia)) colMeans(z[nfia, , drop = FALSE]) else NA_real_,
                bird = if ("assignment" %in% names(cd)) paste(cd[colnames(z), "Sample"], cd[colnames(z), "assignment"], sep = "|") else NA)   # assignment is within-library
q <- quantile(cells$ieg_score, c(.25, .5, .75))
cells <- cells %>% mutate(ieg_quartile = cut(ieg_score, c(-Inf, q, Inf), labels = c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)")))
write_csv(cells, file.path(OUT, "test3_cells.csv.gz"))

byq <- cells %>% pivot_longer(c(ap1_z, nfia_z), names_to = "motif", values_to = "z") %>% dplyr::group_by(motif, ieg_quartile) %>%
  dplyr::summarise(n_RA = sum(cluster == RA), n_C1H1 = sum(cluster == C1H1),
            mean_RA = mean(z[cluster == RA]), mean_C1H1 = mean(z[cluster == C1H1]),
            p_cells = tryCatch(wilcox.test(z[cluster == RA], z[cluster == C1H1])$p.value, error = function(e) NA_real_), .groups = "drop")
write_csv(byq, file.path(OUT, "test3_by_quartile.csv")); print(as.data.frame(byq))
cat(sprintf("Spearman rho(AP-1 deviation, IEG score): C1H-RA %.2f, C1H-1 %.2f\n",
            with(filter(cells, cluster == RA), cor(ap1_z, ieg_score, method = "spearman")),
            with(filter(cells, cluster == C1H1), cor(ap1_z, ieg_score, method = "spearman"))))

p <- ggplot(cells, aes(ieg_quartile, ap1_z, fill = cluster)) + geom_boxplot(outlier.size = .2, linewidth = .3) +
  scale_fill_manual(values = setNames(c("#e31a1c", "#fb9a99"), c(RA, C1H1))) +
  labs(x = "immediate-early gene score quartile (pooled C1H-RA + C1H-1 cells)", y = "AP-1 chromVAR deviation (mean z)") +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave(file.path(OUT, "test3_ap1_by_ieg_quartile.pdf"), p, width = 4, height = 3)
message("wrote ", OUT)
