#!/usr/bin/env Rscript
# Visualization of Aim 2 True Single-Cell HMA Causality (GSE255339 scNMT-seq, n=177 joint cells)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

IN_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_scNMT_GSE255339"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim2"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cells <- fread(file.path(IN_DIR, "GSE255339_joint_scNMT_cell_metrics.tsv"))[pass_dnam_qc == TRUE]
genes <- fread(file.path(IN_DIR, "GSE255339_scNMT_within_cell_causality_table.tsv"))

cells[, treatment := factor(treatment, levels = c("Unt", "AZA", "DAC"))]

# Panel A: Single-cell global CpG demethylation mosaicism (10-11x SD explosion!)
pA <- ggplot(cells, aes(x = treatment, y = global_cpg_meth, fill = treatment)) +
  geom_violin(alpha = 0.65, width = 0.75, trim = FALSE) +
  geom_jitter(width = 0.14, size = 1.4, alpha = 0.65, color = "grey20") +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", alpha = 0.85) +
  scale_fill_manual(values = c("Unt" = "grey65", "AZA" = "#FF7F0E", "DAC" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "A. Single-Cell Global Demethylation Mosaicism (n=177 Cells)",
       subtitle = "SD expands 10-11x: Unt 0.010 -> AZA 0.103 / DAC 0.118",
       x = NULL, y = "Single-Cell Global CpG Methylation")

# Panel B: Single-Cell Global Hypomethylation -> LTR/ERV Viral Mimicry (log10 y-axis avoids 2-cell linear leverage distortion)
pB <- ggplot(cells[ltr_erv_frac > 0], aes(x = global_cpg_meth, y = 100 * ltr_erv_frac, color = treatment)) +
  geom_point(alpha = 0.75, size = 2.0) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", se = TRUE, alpha = 0.15) +
  scale_y_log10(breaks = c(0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0)) +
  scale_color_manual(values = c("Unt" = "grey45", "AZA" = "#FF7F0E", "DAC" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = "B. Single-Cell Hypomethylation Drives LTR/ERV Mimicry",
       subtitle = "All cells rho = -0.271 (p=2.65e-4) | Within-HMA rho = -0.191 (p=0.019)",
       x = "Single-Cell Global CpG Methylation", y = "LTR / ERV Transcript Fraction (%, log10 scale)", color = NULL)

# Panel C: True Single-Cell Variance Decomposition (Cis Promoter vs Trans Global+ERV across 468 Core Prognostic Genes)
core_sc <- genes[group %in% c("Core_Adverse", "Core_Favorable") & is.finite(R2_sc_cis_prom) & is.finite(R2_sc_trans_global_ERV)]
r2_long <- melt(
  core_sc[, .(gene, group,
              `Cis Promoter\nDNAm` = 100 * R2_sc_cis_prom,
              `Cis Promoter +\nGene Body` = 100 * R2_sc_cis_prom_body,
              `Trans: Global\nMeth + LTR/ERV` = 100 * R2_sc_trans_global_ERV,
              `Full Model\n(Cis+Trans+Drug)` = 100 * R2_sc_full)],
  id.vars = c("gene", "group"), variable.name = "Model", value.name = "R2_pct"
)
pC <- ggplot(r2_long, aes(x = Model, y = R2_pct, fill = Model)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, width = 0.62) +
  scale_fill_manual(values = c("#1F77B4", "#6BAED6", "#D62728", "#7F7F7F")) +
  coord_cartesian(ylim = c(0, 22)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1), legend.position = "none") +
  labs(title = "C. Within-Cell Variance Explained Across 468 Prognostic Genes",
       subtitle = "Trans (Global+ERV) > Cis Promoter in 75.4% of genes (p = 2.86e-32)",
       x = NULL, y = "Single-Cell mRNA Variance Explained (R^2, %)")

# Panel D: Aim 1 -> Aim 2 SC Bridge (TCGA Baseline Coupling Class predicts single-cell cis rho!)
cc_sub <- core_sc[coupling_class %in% c("Classic_Negative_Coupled", "Epigenetically_Uncoupled", "GeneBody_Positive_Coupled")]
cc_sub[, coupling_class := factor(coupling_class, levels = c("Classic_Negative_Coupled", "Epigenetically_Uncoupled", "GeneBody_Positive_Coupled"))]
pD <- ggplot(cc_sub, aes(x = coupling_class, y = rho_sc_prom_all, fill = coupling_class)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, width = 0.58) +
  scale_fill_manual(values = c("#D62728", "grey70", "#2CA02C")) +
  scale_x_discrete(labels = c("Classic\nNeg Coupled\n(n=157)", "Epigenetically\nUncoupled\n(n=284)", "GeneBody\nPos Coupled\n(n=22)")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "D. Bulk Aim 1 Taxonomy Predicts SC HMA Cis Coupling",
       subtitle = "Median single-cell rho: -0.042 vs -0.010 vs +0.028",
       x = "TCGA-LAML Baseline Coupling Class", y = "Single-Cell Cis Spearman rho (Promoter vs mRNA)")

p_comb <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1, 1.05))
ggsave(file.path(FIG_DIR, "Fig2D_GSE255339_True_SingleCell_HMA_Cis_vs_Trans.pdf"), p_comb, width = 13, height = 9.0)
ggsave(file.path(FIG_DIR, "Fig2D_GSE255339_True_SingleCell_HMA_Cis_vs_Trans.png"), p_comb, width = 13, height = 9.0, dpi = 300)
cat("DONE Fig2D GSE255339!\n")
