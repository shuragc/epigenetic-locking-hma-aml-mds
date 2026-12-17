#!/usr/bin/env Rscript
# Visualization of GSE158067 True Joint Single-Cell DNAm (scRRBS) + scRNA-seq
# Human CD34+ HSPCs: Normal WT vs DNMT3A R882H Mutant across Hierarchy States
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

IN_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_sc_GSE158067"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim3"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

sc_res <- fread(file.path(IN_DIR, "GSE158067_joint_scDNAm_scRNA_gene_summary.tsv"))
st_df  <- fread(file.path(IN_DIR, "GSE158067_HSPC_hierarchy_WT_vs_DNMT3A_trajectories.tsv.gz"))

# Panel A: Promoter_TSS methylation shift across the 4 HSPC hierarchy states (Normal WT vs DNMT3A R882H)
st_core <- st_df[compartment == "Promoter_TSS" & group %in% c("Core_Adverse", "Core_Favorable")]
st_core[, HSPC_State := factor(HSPC_State, levels = c("HSC_MPP", "LMPP_Lymph", "GMP_Myeloid", "EMP_MEP"))]
st_sum <- st_core[, .(
  med_meth = median(mean_meth, na.rm = TRUE),
  mean_meth = mean(mean_meth, na.rm = TRUE),
  se_meth = sd(mean_meth, na.rm = TRUE) / sqrt(.N),
  rho_across = cor(mean_meth, mean_expr, method = "spearman", use = "complete.obs")
), by = .(group, genotype, HSPC_State)]

pA <- ggplot(st_sum, aes(x = HSPC_State, y = mean_meth, color = genotype, group = genotype)) +
  geom_ribbon(aes(ymin = mean_meth - 1.96 * se_meth, ymax = mean_meth + 1.96 * se_meth, fill = genotype), alpha = 0.16, color = NA) +
  geom_line(linewidth = 1.1) + geom_point(size = 2.5) +
  facet_wrap(~ group) +
  scale_color_manual(values = c("Normal_WT" = "#2CA02C", "DNMT3A_R882_Mut" = "#D62728")) +
  scale_fill_manual(values = c("Normal_WT" = "#2CA02C", "DNMT3A_R882_Mut" = "#D62728")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "A. Single-Cell Promoter DNAm Across Human CD34+ HSPC Hierarchy (GSE158067 Joint scRRBS+scRNA, n=516 cells)",
       x = NULL, y = "Mean Promoter DNA Methylation (±95% CI)", color = NULL, fill = NULL)

# Panel B: Across-gene Promoter Methylation-Expression Coupling inside each HSPC state (WT vs DNMT3A R882H)
st_rho <- st_df[compartment == "Promoter_TSS" & group %in% c("Core_Adverse", "Core_Favorable"), .(
  rho = cor(mean_meth, mean_expr, method = "spearman", use = "complete.obs"),
  n_genes = .N
), by = .(genotype, HSPC_State)]
st_rho[, HSPC_State := factor(HSPC_State, levels = c("HSC_MPP", "LMPP_Lymph", "GMP_Myeloid", "EMP_MEP"))]

pB <- ggplot(st_rho, aes(x = HSPC_State, y = rho, fill = genotype)) +
  geom_col(position = position_dodge(0.75), width = 0.65, alpha = 0.88) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text(aes(label = sprintf("%.3f", rho)), position = position_dodge(0.75), vjust = 1.35, size = 3.0, color = "black", fontface = "bold") +
  expand_limits(y = -0.20) +
  scale_fill_manual(values = c("Normal_WT" = "#2CA02C", "DNMT3A_R882_Mut" = "#D62728")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none") +
  labs(title = "B. Pre-Leukemic Rewiring of Promoter Coupling",
       subtitle = "DNMT3A R882H weakens HSC/GMP coupling, tightens EMP/MEP",
       x = NULL, y = "Across-Gene Coupling (Spearman rho)")

# Panel C: Gene Body Selective Hypomethylation in DNMT3A R882H (Core Adverse vs Favorable vs BG)
gb <- sc_res[compartment == "Gene_Body" & group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background") & is.finite(dMeth_Mut_vs_WT)]
pC <- ggplot(gb, aes(x = group, y = dMeth_Mut_vs_WT, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, width = 0.6) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none") +
  labs(title = "C. Selective Gene-Body Hypomethylation",
       subtitle = "Core Adverse vs Matched BG Wilcoxon p = 4.57e-03",
       x = NULL, y = "Single-Cell Delta DNAm (DNMT3A Mut - WT)")

p_comb <- pA / (pB + pC) + plot_layout(heights = c(1.05, 1))
ggsave(file.path(FIG_DIR, "Fig3E_GSE158067_Joint_scRRBS_scRNA_WT_vs_DNMT3A.pdf"), p_comb, width = 12.6, height = 8.4)
ggsave(file.path(FIG_DIR, "Fig3E_GSE158067_Joint_scRRBS_scRNA_WT_vs_DNMT3A.png"), p_comb, width = 12.6, height = 8.4, dpi = 300)
cat("DONE Fig3E GSE158067!\n")
