# multiome/analysis/fosl2_identity/common.R -- settings shared by the three tests of whether FOSL2 (and NFIA) in C1H-RA neurons reflect
# a cell-type identity program rather than recent neural activity. Every test sources this file. Edit the FEMALE_* settings once the
# location and metadata of the female AAV dataset are known (test 1 only); tests 2 and 3 use the male multiome data.
suppressMessages({library(here); library(tidyverse); library(Matrix)})
source(here::here("config/paths.R"))
OUT <- Sys.getenv("FOSL2_OUT", here::here("multiome/analysis/fosl2_identity/output"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- male multiome (song system; birds sing) -------------------------------------------------------------------------------------------------------
SEURAT_HYBRID_OBJ <- Sys.getenv("MALE_SEURAT_OBJ", here::here("multiome/seurat/reduction_viz/combined_all_umap_hybrid/obj_clustered.qs2"))
MALE_CLUSTER_COL <- "cluster_hybrid"; MALE_BIRD_COL <- "assignment"; MALE_LIB_COL <- "sample_short"
# ArchR glutamatergic subset with chromVAR deviations (CIS-BP human motifs), cached by multiome/archr/chromvar.qmd
ARCHR_GLUT_SUB <- Sys.getenv("ARCHR_GLUT_SUB", here::here("multiome/archr/chromvar_hybrid/proj_glut_sub"))

# ---- female AAV dataset (control vs MAFB overexpression; snRNA-seq) -- FILL IN -------------------------------------------------------------------------
FEMALE_OBJ <- Sys.getenv("FEMALE_OBJ", "")                     # Seurat object (.qs2 or .rds)
FEMALE_CLUSTER_COL <- Sys.getenv("FEMALE_CLUSTER_COL", "cluster_hybrid")
FEMALE_BIRD_COL <- Sys.getenv("FEMALE_BIRD_COL", "bird")
FEMALE_CONDITION_COL <- Sys.getenv("FEMALE_CONDITION_COL", "condition")
FEMALE_CONTROL <- Sys.getenv("FEMALE_CONTROL", "control")     # level of FEMALE_CONDITION_COL
FEMALE_OE <- Sys.getenv("FEMALE_OE", "MAFB")                   # level of FEMALE_CONDITION_COL
FEMALE_TRANSGENE <- Sys.getenv("FEMALE_TRANSGENE", "")         # optional: feature name of the AAV MAFB transcript, to split OE cells by uptake

# ---- cell types and genes ------------------------------------------------------------------------------------------------------------------------------
RA <- "Glut-CACNA1H-RA"; C1H1 <- "Glut-CACNA1H-1"
TFS <- c("FOSL2", "NFIA", "MAFB", "AR")
# rapid immediate-early genes: transcribed within minutes of firing (EGR1 = ZENK, induced in RA by singing). FOSL2 is a delayed,
# sustained AP-1 gene and is deliberately not in the score.
IEGS <- c("FOS", "FOSB", "EGR1", "EGR2", "EGR3", "NR4A1", "NR4A3", "ARC", "NPAS4", "JUNB", "ATF3")
AP1_TFS <- c("FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "ATF3", "BATF")

read_obj <- function(path) {
  if (grepl("\\.qs2$", path)) { suppressMessages(library(qs2)); qs_read(path, nthreads = 8) } else readRDS(path)
}

#' log1p(counts per 10,000) from raw RNA counts, for the genes asked for that exist (missing ones are reported)
lognorm <- function(obj, genes) {
  suppressMessages(library(Seurat))
  cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
  have <- intersect(genes, rownames(cnt)); miss <- setdiff(genes, rownames(cnt))
  if (length(miss)) message("  not in the annotation: ", paste(miss, collapse = ", "))
  lib <- Matrix::colSums(cnt)
  t(log1p(t(as.matrix(cnt[have, , drop = FALSE])) / lib * 1e4))   # genes x cells
}

#' Pseudobulk counts per (group columns) for all genes, with cell numbers: one sample per bird x cell type (x condition)
pseudobulk <- function(obj, cols) {
  suppressMessages(library(Seurat))
  cnt <- GetAssayData(obj, assay = "RNA", layer = "counts"); md <- obj@meta.data
  f <- factor(do.call(paste, c(lapply(cols, function(cc) md[[cc]]), sep = "|")))
  pb <- cnt %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  colnames(pb) <- levels(f)
  info <- as_tibble(do.call(rbind, strsplit(levels(f), "|", fixed = TRUE)), .name_repair = ~ cols) %>%
    mutate(id = levels(f), n = as.integer(table(f)))
  list(pb = pb, info = info)
}

cpm <- function(pb) t(t(as.matrix(pb)) / Matrix::colSums(pb) * 1e6)
