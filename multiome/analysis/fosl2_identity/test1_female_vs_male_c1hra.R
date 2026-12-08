#!/usr/bin/env Rscript
# Test 1 -- is FOSL2 (and NFIA) elevated in C1H-RA relative to C1H-1 in females, which do not sing?
#
# Female Bengalese finches do not sing, so song-driven activity is largely absent from their RA. If FOSL2's RA > C1H-1 difference in males
# reflects singing, it should shrink or vanish in control females; if it is part of the C1H-RA program, it should persist. Because the
# male (multiome) and female (AAV snRNA-seq) datasets differ in chemistry and batch, the comparison is the WITHIN-dataset RA vs C1H-1
# log2 ratio per bird, not absolute expression. The female MAFB-overexpression arm also asks the direction question (test 4): does MAFB
# induce FOSL2 / AP-1 genes in C1H-RA (or other glutamatergic types) of a matched genome?
#
# Inputs: the male hybrid-labeled Seurat object and the female AAV object (FEMALE_* settings in common.R).
# Outputs (OUT/): test1_ratio_per_bird.csv (log2 CPM ratio RA / C1H-1 per bird, males and control females), test1_ratio_summary.csv,
#   test1_female_oe_vs_control.csv (pseudobulk DESeq2, OE vs control, per cell type, for TFS + AP1_TFS + IEGS), test1_ratio.pdf
#
#   Rscript multiome/analysis/fosl2_identity/test1_female_vs_male_c1hra.R
source(here::here("multiome/analysis/fosl2_identity/common.R"))
stopifnot("set FEMALE_OBJ (and the FEMALE_* columns) in common.R or the environment" = nzchar(FEMALE_OBJ))
GENES <- unique(c(TFS, AP1_TFS, IEGS))

ratio_per_bird <- function(obj, cluster_col, bird_col, label) {
  obj$..cl <- obj@meta.data[[cluster_col]]; obj$..bird <- obj@meta.data[[bird_col]]
  obj <- subset(obj, cells = colnames(obj)[obj$..cl %in% c(RA, C1H1)])
  p <- pseudobulk(obj, c("..bird", "..cl")); x <- cpm(p$pb)
  have <- intersect(GENES, rownames(x))
  as_tibble(t(x[have, , drop = FALSE]), rownames = "id") %>% left_join(p$info, by = "id") %>%
    filter(n >= 10) %>% pivot_longer(all_of(have), names_to = "gene", values_to = "cpm") %>%
    select(bird = ..bird, cluster = ..cl, n, gene, cpm) %>%
    pivot_wider(names_from = cluster, values_from = c(cpm, n)) %>%
    filter(!is.na(.data[[paste0("cpm_", RA)]]), !is.na(.data[[paste0("cpm_", C1H1)]])) %>%
    mutate(log2_RA_over_C1H1 = log2((.data[[paste0("cpm_", RA)]] + 1) / (.data[[paste0("cpm_", C1H1)]] + 1)), dataset = label)
}

message("male multiome: ", SEURAT_HYBRID_OBJ)
male <- read_obj(SEURAT_HYBRID_OBJ)
r_m <- ratio_per_bird(male, MALE_CLUSTER_COL, MALE_BIRD_COL, "male (sings)"); rm(male); invisible(gc())
message("female AAV: ", FEMALE_OBJ)
fem <- read_obj(FEMALE_OBJ)
ctl <- subset(fem, cells = colnames(fem)[fem@meta.data[[FEMALE_CONDITION_COL]] == FEMALE_CONTROL])
r_f <- ratio_per_bird(ctl, FEMALE_CLUSTER_COL, FEMALE_BIRD_COL, "female control (does not sing)")
R <- bind_rows(r_m, r_f); write_csv(R, file.path(OUT, "test1_ratio_per_bird.csv"))
S <- R %>% group_by(dataset, gene) %>%
  summarise(n_birds = n(), mean_log2 = mean(log2_RA_over_C1H1), sd = sd(log2_RA_over_C1H1),
            p_one_sample = if (n() >= 3) t.test(log2_RA_over_C1H1)$p.value else NA_real_, .groups = "drop")
SS <- R %>% group_by(gene) %>% filter(n_distinct(dataset) == 2) %>%
  summarise(p_male_vs_female = tryCatch(wilcox.test(log2_RA_over_C1H1 ~ dataset)$p.value, error = function(e) NA_real_), .groups = "drop")
write_csv(S %>% left_join(SS, by = "gene"), file.path(OUT, "test1_ratio_summary.csv"))
print(S %>% filter(gene %in% c(TFS, "FOS", "EGR1", "ARC", "NPAS4")) %>% arrange(gene, dataset), n = 50)

p <- ggplot(R %>% filter(gene %in% c(TFS, "FOS", "EGR1", "NR4A1", "ARC")), aes(dataset, log2_RA_over_C1H1, colour = dataset)) +
  geom_hline(yintercept = 0, linewidth = .3) + geom_point(position = position_jitter(width = .1, height = 0), size = 1.5) +
  stat_summary(fun = mean, geom = "crossbar", width = .4, linewidth = .3, colour = "black") +
  facet_wrap(~ gene, nrow = 2) + labs(x = NULL, y = "log2 CPM ratio, C1H-RA / C1H-1 (per bird)") +
  theme_bw(base_size = 8) + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(OUT, "test1_ratio.pdf"), p, width = 7, height = 3.6)

# ---- MAFB overexpression vs control in females (direction: does MAFB induce AP-1?) -------------------------------------------------------------------
suppressMessages(library(DESeq2))
fem$..cl <- fem@meta.data[[FEMALE_CLUSTER_COL]]; fem$..bird <- fem@meta.data[[FEMALE_BIRD_COL]]; fem$..cond <- fem@meta.data[[FEMALE_CONDITION_COL]]
p <- pseudobulk(fem, c("..bird", "..cond", "..cl"))
de <- map_dfr(c(RA, C1H1, setdiff(unique(p$info$..cl[grepl("^Glut", p$info$..cl)]), c(RA, C1H1))), function(cl) {
  s <- p$info %>% filter(..cl == cl, n >= 10, ..cond %in% c(FEMALE_CONTROL, FEMALE_OE))
  if (sum(s$..cond == FEMALE_OE) < 2 || sum(s$..cond == FEMALE_CONTROL) < 2) return(NULL)
  cd <- data.frame(row.names = s$id, cond = factor(s$..cond, levels = c(FEMALE_CONTROL, FEMALE_OE)))
  dds <- DESeqDataSetFromMatrix(round(as.matrix(p$pb[, s$id])), cd, ~ cond)
  dds <- DESeq(dds[rowSums(counts(dds) >= 5) >= 2, ], quiet = TRUE)
  r <- results(dds, contrast = c("cond", FEMALE_OE, FEMALE_CONTROL))
  tibble(cluster = cl, gene = rownames(r), log2FC = r$log2FoldChange, padj = r$padj, n_oe = sum(cd$cond == FEMALE_OE), n_ctl = sum(cd$cond == FEMALE_CONTROL))
})
write_csv(de, file.path(OUT, "test1_female_oe_vs_control_all_genes.csv"))
de_k <- de %>% filter(gene %in% GENES); write_csv(de_k, file.path(OUT, "test1_female_oe_vs_control.csv"))
print(de_k %>% filter(cluster %in% c(RA, C1H1), gene %in% c(TFS, AP1_TFS)) %>% arrange(cluster, padj), n = 60)
message("wrote ", OUT)
