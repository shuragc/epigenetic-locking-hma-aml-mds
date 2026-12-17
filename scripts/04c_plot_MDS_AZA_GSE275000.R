#!/usr/bin/env Rscript
# Visualization of Aim 2 In Vivo AZA Clinical Trial in Purified CD34+ HSPCs (GSE275000: GSE274997 WGBS + GSE274999 RNA-seq)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

IN_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_MDS_AZA_GSE275000"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim2"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

g_df <- fread(file.path(IN_DIR, "GSE274997_paired_global_demethylation_by_response.tsv"))
t_df <- fread(file.path(IN_DIR, "GSE275000_invivo_AZA_paired_WGBS_RNA_table.tsv.gz"))

# Panel A: Patient-level paired global CD34+ HSPC demethylation (C1D1 -> C1D8 Inj AZA & C7D1 -> C7D22 Oral AZA) by Response
g_c1 <- g_df[contrast == "C1D8_vs_C1D1_InjAZA"]
g_long <- melt(g_c1, id.vars = c("patient", "disease", "response", "dGlobal_meth"),
               measure.vars = c("meth_pre", "meth_post"), variable.name = "Timepoint", value.name = "Global_Meth")
g_long[, Timepoint := ifelse(Timepoint == "meth_pre", "C1D1 (Pre-AZA)", "C1D8 (Post-7d AZA)")]

pA <- ggplot(g_long, aes(x = Timepoint, y = Global_Meth, group = patient, color = response)) +
  geom_line(linewidth = 0.9, alpha = 0.8) +
  geom_point(size = 2.6) +
  facet_wrap(~ response) +
  scale_color_manual(values = c("responder" = "#2CA02C", "non-responder" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "A. In Vivo CD34+ HSPC Global Methylation (C1D1 -> C1D8 AZA)",
       subtitle = "Baseline Resp < Non-Resp (p=0.0062) | On-treatment dGlobal NS (p=0.24)",
       x = NULL, y = "Genome-Wide CpG Methylation")

# Panel B: Delta Promoter & Delta Body vs Delta Expression in C1D8 vs C1D1 (All Core Prognostic Genes)
c1_all <- t_df[contrast == "C1D8_vs_C1D1_All" & group %in% c("Core_Adverse", "Core_Favorable") & is.finite(dProm_mean) & is.finite(dExpr_mean)]
r_all <- suppressWarnings(cor(c1_all$dProm_mean, c1_all$dExpr_mean, method = "spearman"))
p_all <- suppressWarnings(cor.test(c1_all$dProm_mean, c1_all$dExpr_mean, method = "spearman")$p.value)
pB <- ggplot(c1_all, aes(x = dProm_mean, y = dExpr_mean, color = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = "B. In Vivo AZA CD34+ Cis Delta Promoter vs Delta RNA",
       subtitle = sprintf("Core Prognostic (n=%d): Spearman rho = %+.3f (p = %.2e)", nrow(c1_all), r_all, p_all),
       x = "Mean In Vivo Delta Promoter Methylation (C1D8 - C1D1)",
       y = "Mean In Vivo Delta Log2 Expression (C1D8 - C1D1)", color = NULL)

# Panel C: Responder vs Non-Responder comparison of Delta Promoter, Delta Body, and Delta Expr (Core Adverse vs Core Favorable)
rnr <- t_df[contrast %in% c("C1D8_vs_C1D1_Responder", "C1D8_vs_C1D1_NonResponder") & group %in% c("Core_Adverse", "Core_Favorable")]
rnr[, Resp := ifelse(grepl("_Responder$", contrast), "Responder", "Non-Responder")]
pC <- ggplot(rnr, aes(x = group, y = dExpr_mean, fill = Resp)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Responder" = "#2CA02C", "Non-Responder" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = "C. In Vivo AZA Transcriptional Shift: Responders vs Non-Responders",
       subtitle = "Core Adverse suppression / Core Favorable shift in purified CD34+ HSPCs",
       x = NULL, y = "Mean In Vivo Delta Log2 Expr (C1D8 - C1D1)", fill = NULL)

# Panel D: In Vivo Gene-Body Demethylation in Responders vs Non-Responders (proves pharmacodynamic demethylation != clinical response)
rnr_b <- t_df[contrast %in% c("C1D8_vs_C1D1_Responder", "C1D8_vs_C1D1_NonResponder") & group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background") & is.finite(dBody_mean)]
rnr_b[, Resp := ifelse(grepl("_Responder$", contrast), "Responder", "Non-Responder")]
pD <- ggplot(rnr_b, aes(x = group, y = dBody_mean, fill = Resp)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_boxplot(outlier.size = 0.35, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Responder" = "#2CA02C", "Non-Responder" = "#D62728")) +
  coord_cartesian(ylim = c(-0.22, 0.05)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1), legend.position = "top") +
  labs(title = "D. In Vivo Gene-Body Demethylation: Responders vs Non-Responders",
       subtitle = "Non-Responders demethylate Core Adverse equally/more (-0.066 vs -0.044, p=5.98e-4)",
       x = NULL, y = "Mean In Vivo Delta Gene-Body DNAm (C1D8 - C1D1)", fill = NULL)

p_comb <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1, 1))
ggsave(file.path(FIG_DIR, "Fig2E_GSE275000_InVivo_AZA_CD34_Responders_vs_NonResponders.pdf"), p_comb, width = 13, height = 9.0)
ggsave(file.path(FIG_DIR, "Fig2E_GSE275000_InVivo_AZA_CD34_Responders_vs_NonResponders.png"), p_comb, width = 13, height = 9.0, dpi = 300)
cat("DONE Fig2E GSE275000!\n")
