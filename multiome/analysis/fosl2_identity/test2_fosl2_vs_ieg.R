#!/usr/bin/env Rscript
# Test 2 -- does FOSL2 in C1H-RA track recent activity (rapid immediate-early genes), or stay high regardless?
#
# Per cell: an immediate-early-gene score (mean z-scored log1p CP10k of IEGS, z computed across all C1H-RA and C1H-1 cells; FOSL2 itself is
# not in the score). Within C1H-RA and within C1H-1: Spearman correlation of FOSL2 (and NFIA, MAFB) with the score, and FOSL2 by IEG-score
# quartile. The key number: the RA vs C1H-1 difference in FOSL2 within the LOWEST IEG quartile (quartiles cut on the pooled RA + C1H-1
# cells), i.e. among cells with little recent activity. Per bird: pseudobulk IEG score vs FOSL2 in C1H-RA (birds that sang recently
# should have high RA EGR1/FOS).
#
# Input: the male hybrid-labeled Seurat object (common.R). Outputs (OUT/): test2_cells.csv.gz, test2_correlations.csv, test2_by_quartile.csv,
#   test2_per_bird.csv, test2_fosl2_by_ieg_quartile.pdf
#
#   Rscript multiome/analysis/fosl2_identity/test2_fosl2_vs_ieg.R
source(here::here("multiome/analysis/fosl2_identity/common.R"))
obj <- read_obj(SEURAT_HYBRID_OBJ)
md <- obj@meta.data; keep <- md[[MALE_CLUSTER_COL]] %in% c(RA, C1H1)
obj <- subset(obj, cells = colnames(obj)[keep])
X <- lognorm(obj, unique(c(TFS, IEGS)))
ieg <- intersect(IEGS, rownames(X)); message("IEG score from: ", paste(ieg, collapse = ", "))
Z <- t(scale(t(X[ieg, , drop = FALSE]))); Z[is.na(Z)] <- 0
cells <- tibble(cell = colnames(X), cluster = obj@meta.data[[MALE_CLUSTER_COL]], bird = paste(obj@meta.data[[MALE_LIB_COL]], obj@meta.data[[MALE_BIRD_COL]], sep = "|"),   # souporcell assignment indexes birds within a library
                lib = obj@meta.data[[MALE_LIB_COL]], ieg_score = colMeans(Z)) %>%
  bind_cols(as_tibble(t(X[intersect(TFS, rownames(X)), , drop = FALSE])))
q <- quantile(cells$ieg_score, c(.25, .5, .75))
cells <- cells %>% mutate(ieg_quartile = cut(ieg_score, c(-Inf, q, Inf), labels = c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)")))
write_csv(cells, file.path(OUT, "test2_cells.csv.gz"))

tf <- intersect(TFS, names(cells))
cors <- cells %>% pivot_longer(all_of(tf), names_to = "gene", values_to = "expr") %>% group_by(cluster, gene) %>%
  summarise(n_cells = n(), rho_with_ieg = cor(expr, ieg_score, method = "spearman"),
            p = cor.test(expr, ieg_score, method = "spearman", exact = FALSE)$p.value, .groups = "drop")
write_csv(cors, file.path(OUT, "test2_correlations.csv")); print(cors)

byq <- cells %>% pivot_longer(all_of(tf), names_to = "gene", values_to = "expr") %>% group_by(gene, ieg_quartile, cluster) %>%
  summarise(n = n(), mean_expr = mean(expr), frac_expr = mean(expr > 0), .groups = "drop")
# RA vs C1H-1 within each quartile: Wilcoxon on cells, and per bird (mean per bird x cluster x quartile, paired by bird)
wq <- cells %>% pivot_longer(all_of(tf), names_to = "gene", values_to = "expr") %>% group_by(gene, ieg_quartile) %>%
  summarise(p_cells = tryCatch(wilcox.test(expr[cluster == RA], expr[cluster == C1H1])$p.value, error = function(e) NA_real_),
            .groups = "drop")
pb <- cells %>% pivot_longer(all_of(tf), names_to = "gene", values_to = "expr") %>% group_by(gene, ieg_quartile, bird, cluster) %>%
  summarise(m = mean(expr), n = n(), .groups = "drop") %>% filter(n >= 10) %>%
  pivot_wider(id_cols = c(gene, ieg_quartile, bird), names_from = cluster, values_from = m) %>%
  filter(!is.na(.data[[RA]]), !is.na(.data[[C1H1]])) %>% group_by(gene, ieg_quartile) %>%
  summarise(n_birds = n(), mean_diff_RA_minus_C1H1 = mean(.data[[RA]] - .data[[C1H1]]),
            p_paired_birds = if (n() >= 3) t.test(.data[[RA]], .data[[C1H1]], paired = TRUE)$p.value else NA_real_, .groups = "drop")
byq <- byq %>% left_join(wq, by = c("gene", "ieg_quartile")) %>% left_join(pb, by = c("gene", "ieg_quartile"))
write_csv(byq, file.path(OUT, "test2_by_quartile.csv"))
print(byq %>% filter(gene %in% c("FOSL2", "NFIA")) %>% arrange(gene, ieg_quartile, cluster), n = 40)

birds <- cells %>% filter(cluster == RA) %>% group_by(bird) %>%
  summarise(n = n(), ieg_score = mean(ieg_score), across(all_of(tf), mean), .groups = "drop") %>% filter(n >= 20)
write_csv(birds, file.path(OUT, "test2_per_bird.csv"))
if (nrow(birds) >= 4) message(sprintf("per bird (C1H-RA, n = %d birds): Spearman rho(FOSL2, IEG score) = %.2f", nrow(birds),
                                      cor(birds$FOSL2, birds$ieg_score, method = "spearman")))

p <- ggplot(byq %>% filter(gene %in% c("FOSL2", "NFIA", "MAFB")), aes(ieg_quartile, mean_expr, colour = cluster, group = cluster)) +
  geom_line() + geom_point() + facet_wrap(~ gene, scales = "free_y") +
  scale_colour_manual(values = setNames(c("#e31a1c", "#fb9a99"), c(RA, C1H1))) +
  labs(x = "immediate-early gene score quartile (pooled C1H-RA + C1H-1 cells)", y = "mean log1p CP10k") +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave(file.path(OUT, "test2_fosl2_by_ieg_quartile.pdf"), p, width = 6.5, height = 2.8)
message("wrote ", OUT)
