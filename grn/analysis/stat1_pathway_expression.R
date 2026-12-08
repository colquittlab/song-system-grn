#!/usr/bin/env Rscript
# Expression of JAK-STAT / interferon pathway components (STAT1's pathway) across neuron types, with microglia and astrocytes for reference.
#   1. per cell type: mean SCT log-normalized expression and % of cells with any expression (dot plot + table)
#   2. RA vs C1H-1 (where STAT1 is a predicted input to MAFB; Figure 6B): pseudobulk DESeq2, one sample per library x bird x cell type with >= 10 cells,
#      design ~ library + group -- birds, not cells, are the replicates
#   3. the same contrast for every neuron type against all other neurons, for STAT1 only (where is STAT1 itself enriched)
# Genes not in the object (IRF9, SOCS3, IFNGR2, the IFN ligands, ...) are absent from the annotation or filtered and are not shown.
#
#   Rscript grn/analysis/stat1_pathway_expression.R
suppressMessages({library(Seurat); library(qs2); library(DESeq2); library(Matrix); library(tidyverse); library(here)})
source(here::here("config/figure_theme.R"))
fig_check_font()
OBJ <- Sys.getenv("STAT1_SEURAT_OBJ", "/ssd/brad/rstudio/multiome/song-system-grn/multiome/seurat/reduction_viz/combined_all_umap_hybrid/obj_clustered.qs2")
OUT <- here::here("grn/analysis")
GENES <- c(receptor = "IFNAR1", receptor = "IFNAR2", receptor = "IFNGR1", receptor = "IL6ST", receptor = "IL6R", receptor = "CNTFR",
           kinase = "JAK1", kinase = "JAK2", kinase = "TYK2", STAT = "STAT1", STAT = "STAT2", STAT = "STAT3",
           target = "IRF1", target = "IRF7", target = "IFI35", target = "IFIH1", feedback = "SOCS1", feedback = "PIAS1", feedback = "PTPN2")
o <- qs_read(OBJ, nthreads = 8); DefaultAssay(o) <- "SCT"
GENES <- GENES[GENES %in% rownames(o)]
ct <- as.character(o$cluster_hybrid)
NEURON <- sort(unique(ct[grepl("^(Glut|GABA)-", ct) & !grepl("-(Im|NB|NSC)$", ct)]))
ORDER <- c(sort(grep("HVC", NEURON, value = TRUE)), sort(grep("DACH2-[0-9]", NEURON, value = TRUE)), grep("CACNA1H-RA", NEURON, value = TRUE),
           sort(grep("CACNA1H-[0-9]", NEURON, value = TRUE)), sort(grep("^GABA", NEURON, value = TRUE)), "Astro", "Micro")

## 1. per cell type
ex <- FetchData(o, vars = unname(GENES), layer = "data")
per <- map_dfr(ORDER, function(k) { i <- ct == k; tibble(cluster = k, gene = colnames(ex), mean = colMeans(ex[i, , drop = FALSE]), pct = 100 * colMeans(ex[i, , drop = FALSE] > 0), n_cells = sum(i)) }) %>%
  mutate(module = names(GENES)[match(gene, GENES)])
write_csv(per %>% mutate(across(c(mean, pct), ~ round(.x, 3))), file.path(OUT, "stat1_pathway_expression_by_celltype.csv"))

## 2-3. pseudobulk DESeq2
meta <- o@meta.data; cnt <- GetAssayData(o, assay = "RNA", layer = "counts"); rm(o); invisible(gc())
f <- factor(paste(meta$sample_short, meta$assignment, ct, sep = "|"))
pb <- cnt %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f))); colnames(pb) <- levels(f)
parts <- do.call(rbind, strsplit(levels(f), "|", fixed = TRUE))
info <- tibble(id = levels(f), lib = parts[, 1], cluster = parts[, 3], n = as.integer(table(f)))
de <- function(fg, bg, genes) {
  s <- info %>% filter(cluster %in% c(fg, bg), n >= 10) %>% mutate(g = ifelse(cluster %in% fg, "fg", "bg"))
  cd <- data.frame(row.names = s$id, lib = factor(s$lib), grp = factor(s$g, levels = c("bg", "fg")))
  if (sum(cd$grp == "fg") < 2 || sum(cd$grp == "bg") < 2) {           # too few bird samples to test (a rare cell type)
    return(tibble(gene = genes, log2FC = NA_real_, padj = NA_real_, n_fg = sum(cd$grp == "fg"), n_bg = sum(cd$grp == "bg")))
  }
  mm <- model.matrix(~ lib + grp, cd); design <- if (qr(mm)$rank == ncol(mm)) ~ lib + grp else ~ grp
  dds <- DESeqDataSetFromMatrix(round(as.matrix(pb[, s$id])), cd, design)
  dds <- DESeq(dds[rowSums(counts(dds) >= 5) >= 2, ], quiet = TRUE)
  r <- results(dds, contrast = c("grp", "fg", "bg"))
  tibble(gene = rownames(r), log2FC = r$log2FoldChange, padj = r$padj, n_fg = sum(cd$grp == "fg"), n_bg = sum(cd$grp == "bg")) %>% filter(gene %in% genes)
}
ra <- de("Glut-CACNA1H-RA", "Glut-CACNA1H-1", GENES) %>% mutate(module = names(GENES)[match(gene, GENES)]) %>% arrange(match(gene, GENES))
write_csv(ra %>% mutate(log2FC = round(log2FC, 3), padj = signif(padj, 3)), file.path(OUT, "stat1_pathway_ra_vs_c1h1_deseq2.csv"))
neurons <- setdiff(ORDER, c("Astro", "Micro"))
stat1 <- map_dfr(neurons, function(k) de(k, setdiff(neurons, k), "STAT1") %>% mutate(cluster = k))
write_csv(stat1 %>% mutate(log2FC = round(log2FC, 3), padj = signif(padj, 3)), file.path(OUT, "stat1_vs_other_neurons_deseq2.csv"))

## dot plot
d <- per %>% group_by(gene) %>% mutate(scaled = mean / max(mean)) %>% ungroup() %>%
  mutate(cluster = factor(cluster, ORDER), gene = factor(gene, rev(unname(GENES))))
p <- ggplot(d, aes(cluster, gene)) + geom_point(aes(size = pct, color = scaled), stroke = 0) +
  scale_color_gradient(low = "#dbe9f6", high = "#08306b", name = "mean expr.\n(scaled per gene)", breaks = c(0, 0.5, 1)) +
  scale_size_area(max_size = 3, name = "% cells", breaks = c(10, 40, 70)) +
  labs(x = NULL, y = NULL) + theme_fig() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), plot.background = element_blank(), panel.background = element_blank(),
        legend.key.size = unit(0.15, "cm"), legend.title = element_text(size = FIG_PT_AXIS_TEXT), legend.text = element_text(size = FIG_PT_AXIS_TEXT))
fig_save(p, file.path(OUT, "stat1_pathway_dotplot"), width = 4.2, height = 3)

options(width = 200)
cat("\nRA vs C1H-1 (pseudobulk DESeq2,", ra$n_fg[1], "vs", ra$n_bg[1], "bird samples):\n"); print(as.data.frame(ra %>% transmute(module, gene, log2FC = round(log2FC, 2), padj = signif(padj, 2))), row.names = FALSE)
cat("\nSTAT1, each neuron type vs all other neurons:\n"); print(as.data.frame(stat1 %>% arrange(desc(log2FC)) %>% transmute(cluster, log2FC = round(log2FC, 2), padj = signif(padj, 2), n_fg)), row.names = FALSE)
cat("\nSTAT1 by cell type (mean SCT log expr, % cells):\n"); print(as.data.frame(per %>% filter(gene == "STAT1") %>% transmute(cluster, mean = round(mean, 3), pct = round(pct, 1))), row.names = FALSE)
