#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
OUT_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_MDS_GSE256396"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim1_bulk"

mds_comp  <- fread(file.path(OUT_DIR, "GSE256396_MDS_Aim1_gene_compartment_coupling.tsv.gz"))
tcga_comp <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"))
drv_dt    <- fread(file.path(OUT_DIR, "GSE256396_MDS_driver_stratified_coupling.tsv.gz"))

cmp_aml_mds <- merge(
  mds_comp[, .(gene, compartment, group, mds_sd = sd_beta, mds_rho = rho_adj)],
  tcga_comp[, .(gene, compartment, aml_sd = meth_sd, aml_rho = rho_adj)],
  by = c("gene", "compartment")
)

p1 <- ggplot(mds_comp[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")],
             aes(x = compartment, y = sd_beta, fill = group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.78), width = 0.68) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  coord_cartesian(ylim = c(0, 0.25)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 22, hjust = 1), legend.position = "top") +
  labs(title = "A. Primary MDS CD34+ DNAm Heterogeneity (n=127 Paired)",
       subtitle = "UTR5_1stExon Adv vs Fav p=1.77e-7 | Promoter_CGI p=1.93e-9",
       x = NULL, y = "Between-Patient Methylation SD (Beta)", fill = NULL)

sub_sd <- cmp_aml_mds[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable") & is.finite(aml_sd) & is.finite(mds_sd)]
r_sd <- cor(sub_sd$aml_sd, sub_sd$mds_sd, method = "spearman")
top_sd <- sub_sd[aml_sd > 0.16 & mds_sd > 0.08][order(-(aml_sd + mds_sd))][1:min(12, .N)]
p2 <- ggplot(sub_sd, aes(x = aml_sd, y = mds_sd, color = group)) +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  ggrepel::geom_text_repel(data = top_sd, aes(label = gene), size = 2.7, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = sprintf("B. Conserved Methylation Instability: AML vs MDS (rho = %.3f)", r_sd),
       subtitle = "UTR5_1stExon SD across 531 Core Prognostic genes (Coupling rho = +0.258, p=2.9e-9)",
       x = "TCGA-LAML Methylation SD (Beta)",
       y = "GSE256396 MDS CD34+ Methylation SD (Beta)", color = NULL)

drv_plot <- drv_dt[group == "Core_Adverse" & compartment %in% c("Enhancer", "Gene_Body", "Promoter_NonCGI", "UTR5_1stExon")]
drv_plot[, epi_group := factor(epi_group, levels = c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(TET2/IDH)"))]
p3 <- ggplot(drv_plot, aes(x = compartment, y = mean_beta, fill = epi_group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.78), width = 0.68) +
  scale_fill_manual(values = c("Hypo_Driver(DNMT3A_only)" = "#1F77B4", "Epigenetic_WT" = "grey75", "Hyper_Driver(TET2/IDH)" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1), legend.position = "top") +
  labs(title = "C. Replicated Opposing Epigenetic Driver Polarity in MDS CD34+ (Core Adverse)",
       subtitle = "Enhancer: DNMT3A_only 0.667 < WT 0.690 < TET2/IDH 0.713 | Gene_Body: 0.596 < 0.607 < 0.619",
       x = NULL, y = "Mean Methylation Beta", fill = NULL)

p_comb <- (p1 + p2) / p3 + plot_layout(heights = c(1.05, 1))
ggsave(file.path(FIG_DIR, "Fig1F_MDS_CD34_External_Validation_and_Progression.pdf"), p_comb, width = 13.5, height = 9.0)
ggsave(file.path(FIG_DIR, "Fig1F_MDS_CD34_External_Validation_and_Progression.png"), p_comb, width = 13.5, height = 9.0, dpi = 300)
cat("DONE polished Fig1F!\n")
