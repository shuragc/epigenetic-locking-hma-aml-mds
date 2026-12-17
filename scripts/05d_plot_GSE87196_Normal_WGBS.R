#!/usr/bin/env Rscript
# Visualization of Aim 3 Normal Hematopoietic Hierarchy WGBS (GSE87196 122 scWGBS + 10 deep 1000-cell WGBS + GSE87195 RNA-seq)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

IN_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim3_scWGBS_GSE87196"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim3"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

sc_meta <- fread(file.path(IN_DIR, "GSE87196_scWGBS_cell_metadata.tsv"))
sc_het  <- fread(file.path(IN_DIR, "GSE87196_normal_scWGBS_gene_heterogeneity.tsv"))
df_1k   <- fread(file.path(IN_DIR, "GSE87196_1000cell_full_myeloid_WGBS_trajectories.tsv.gz"))
c1k     <- fread(file.path(IN_DIR, "GSE87196_1000cell_GSE87195_stage_coupling_full.tsv"))

# Panel A: Single-cell global CpG methylation wave across Normal Hematopoiesis (122 scWGBS cells)
sc_meta[, stage := factor(stage, levels = c("HSC", "MPP", "MLP0", "CMP", "GMP", "CLP"))]
pA <- ggplot(sc_meta, aes(x = stage, y = global_meth, fill = stage)) +
  geom_violin(alpha = 0.6, width = 0.8, trim = FALSE) +
  geom_jitter(width = 0.14, size = 1.5, alpha = 0.7) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", alpha = 0.85) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "A. Physiological De Novo Methylation Wave (122 Normal scWGBS Cells)",
       subtitle = "Normal HSC (0.695) -> MPP/MLP0/CMP/GMP/CLP (0.805-0.821): +11.9% wave",
       x = NULL, y = "Single-Cell Global CpG Methylation")

# Panel B: Normal Single-Cell Cell-to-Cell DNAm SD (Promoter vs Gene_Body)
het_sub <- sc_het[compartment %in% c("Promoter_TSS", "Gene_Body") & group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")]
pB <- ggplot(het_sub, aes(x = group, y = sc_sd_meth, fill = group)) +
  geom_boxplot(outlier.size = 0.35, alpha = 0.85, width = 0.62) +
  facet_wrap(~ compartment, scales = "free_y") +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 22, hjust = 1), legend.position = "none") +
  labs(title = "B. Normal scWGBS Heterogeneity: Promoter Static vs Gene-Body Primed",
       subtitle = "Promoter Adv vs BG p=0.89 (NS) | Gene_Body Adv vs BG p=1.24e-03",
       x = NULL, y = "Normal Single-Cell Methylation SD")

# Panel C: Deep 1000-cell WGBS Full Normal Myeloid Trajectory (HSCbm -> Neut)
myel_stages <- c("HSCbm", "MPPbm", "MLP0", "CMP", "GMP", "MEP", "Mono", "Neut")
tr_1k <- df_1k[stage %in% myel_stages & group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background") & compartment %in% c("Promoter_TSS", "Gene_Body"), .(
  med_meth = median(meth, na.rm = TRUE),
  mean_meth = mean(meth, na.rm = TRUE),
  se_meth = sd(meth, na.rm = TRUE) / sqrt(sum(is.finite(meth)))
), by = .(compartment, group, stage)]
tr_1k[, stage := factor(stage, levels = myel_stages)]

pC <- ggplot(tr_1k, aes(x = stage, y = mean_meth, color = group, group = group)) +
  geom_ribbon(aes(ymin = mean_meth - 1.96 * se_meth, ymax = mean_meth + 1.96 * se_meth, fill = group), alpha = 0.14, color = NA) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.2) +
  facet_wrap(~ compartment, scales = "free_y") +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey55")) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey55")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "C. Full Normal Myeloid Differentiation WGBS Trajectory (1000-Cell BLUEPRINT)",
       x = NULL, y = "Mean DNA Methylation (±95% CI)", color = NULL, fill = NULL)

# Panel D: Normal Stage-by-Stage Promoter & Gene_Body Coupling (Deep WGBS x GSE87195 GENCODE v32)
c1k_sub <- c1k[compartment %in% c("Promoter_TSS", "Gene_Body") & group %in% c("Core_Adverse", "Core_Favorable") & stage %in% c("HSCbm", "MPP", "MLP0", "CMP", "GMP")]
c1k_sub[, stage := factor(stage, levels = c("HSCbm", "MPP", "MLP0", "CMP", "GMP"))]
pD <- ggplot(c1k_sub, aes(x = stage, y = spearman_rho, color = group, group = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1.0) + geom_point(size = 2.4) +
  facet_wrap(~ compartment) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "D. Normal Physiological Coupling Across Myeloid Hierarchy (WGBS + RNA)",
       subtitle = "GENCODE v32 full-transcriptome pairing (GSE87196 + GSE87195)",
       x = NULL, y = "Across-Gene Coupling (Spearman rho)")

p_comb <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1, 1.05))
ggsave(file.path(FIG_DIR, "Fig3F_GSE87196_BLUEPRINT_Normal_scWGBS_and_Myeloid_Hierarchy.pdf"), p_comb, width = 13.5, height = 9.2)
ggsave(file.path(FIG_DIR, "Fig3F_GSE87196_BLUEPRINT_Normal_scWGBS_and_Myeloid_Hierarchy.png"), p_comb, width = 13.5, height = 9.2, dpi = 300)
cat("DONE Fig3F GSE87196!\n")
