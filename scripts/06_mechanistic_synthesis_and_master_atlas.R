#!/usr/bin/env Rscript
# Master Cross-Aim Mechanistic Synthesis & 629-Gene Multi-Omics Atlas
# Integrates ALL 15+ Bulk & Single-Cell AML/MDS/Normal Cohorts across:
#   - Phase 1: Cross-cohort Meta-Cox (8 non-overlapping adult AML cohorts, n=1,794)
#   - Aim 1: TCGA-LAML (n=170 paired 450K+RNA+WUSTL) + MDS CD34+ (GSE256396, n=127 paired EPIC+RNA)
#            + Zeng 2025 scRNA (8 cohorts, 829,642 cells) + GSE158067 & GSE87196 normal SC DNAm
#   - Aim 2: Ex vivo AML DAC vs AraC (GSE40442+GSE40870) + In vivo AML DAC d0/d8/d15 (GSE175758+GSE138696)
#            + In vivo AZA CD34+ clinical trial (GSE275000: GSE274997 WGBS + GSE274999 RNA, Resp vs NonResp)
#            + True Single-Cell scNMT-seq HL-60 HMA (GSE255339, n=177 joint cells)
#            + Primary AML scRNA Pre/Post AZA+ICB (Abbas 2021, 126k cells)
#   - Aim 3: Sorted Normal (HSC->MEP) vs AML (LSC->Blast) (GSE63409 450K + GSE63270 Expr, 41 exact AML pairs)
#            + Joint scRRBS+scRNA WT vs DNMT3A R882H (GSE158067, n=516 cells)
#            + Normal scWGBS (122 cells) + Deep 1000-cell Myeloid WGBS (GSE87196 + GSE87195)
#            + Functional AML PRC2/EZH2 targets (GSE248296 EPZ-6438) & MSigDB Hallmark pathways!

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

REPO     <- "D:/onedrive/03-仓储/09_大件"
RES_BASE <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/synthesis"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading All Phase 1 + Aim 1 + Aim 2 + Aim 3 Quantitative Tables ===\n")
core629  <- fread(file.path(RES_BASE, "phase1_prognostic_genes/AML_Core_Prognostic_Genes.tsv"))
tcga_tax <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
tcga_cmp <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"))
mds_cmp  <- fread(file.path(RES_BASE, "aim1_bulk_MDS_GSE256396/GSE256396_MDS_Aim1_gene_compartment_coupling.tsv.gz"))
mds_tax  <- fread(file.path(RES_BASE, "aim1_bulk_MDS_GSE256396/GSE256396_MDS_Aim1_coupling_taxonomy.tsv"))
sc_var   <- fread(file.path(RES_BASE, "aim1_aim3_scRNA/scRNA_variance_partitioning_summary.tsv"))
exv_q    <- fread(file.path(RES_BASE, "aim2_paired_meth_expr/GSE40442_GSE40870_four_quadrant_gene_table.tsv"))
exv_r2   <- fread(file.path(RES_BASE, "aim2_paired_meth_expr/GSE40442_GSE40870_variance_decomposition_R2.tsv"))
inv_dac  <- fread(file.path(RES_BASE, "aim2_paired_meth_expr/GSE175758_GSE138696_invivo_DAC_kinetics_and_expr.tsv.gz"))
scnmt    <- fread(file.path(RES_BASE, "aim2_scNMT_GSE255339/GSE255339_scNMT_within_cell_causality_table.tsv"))
aim3_rw  <- fread(file.path(RES_BASE, "aim3_hierarchy/GSE63409_GSE63270_pathological_rewiring_table.tsv.gz"))
aim3_g   <- fread(file.path(RES_BASE, "aim3_hierarchy/GSE63409_GSE63270_gene_level_rewiring_LSC_vs_HSC.tsv"))
sc158    <- fread(file.path(RES_BASE, "aim1_aim3_sc_GSE158067/GSE158067_joint_scDNAm_scRNA_gene_summary.tsv"))

aza_path <- file.path(RES_BASE, "aim2_MDS_AZA_GSE275000/GSE275000_invivo_AZA_paired_WGBS_RNA_table.tsv.gz")
has_aza  <- file.exists(aza_path)
if (has_aza) {
  inv_aza <- fread(aza_path)
  cat("Loaded GSE275000 In Vivo AZA CD34+ paired WGBS+RNA table!\n")
}

# Extract Functional AML PRC2/EZH2 targets (GSE248296 EPZ-6438, identical to 03b)
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"), select = c("symbol", "ensembl_gene_id", "status"))
hgnc <- hgnc[status == "Approved" & ensembl_gene_id != ""]
ens_map <- setNames(hgnc$symbol, sub("\\..*$", "", hgnc$ensembl_gene_id))
epz_files <- list.files(file.path(REPO, "GSE248296/测序数据"), pattern = "EPZ\\.6438.*\\.csv\\.gz$", full.names = TRUE)
epz_up <- unlist(lapply(epz_files, function(ef) {
  ed <- fread(ef, showProgress = FALSE)
  gcol <- intersect(c("symbol", "SYMBOL", "gene_name", "Gene", names(ed)[1]), names(ed))[1]
  lfc_col <- grep("log2FoldChange|logFC", names(ed), ignore.case = TRUE, value = TRUE)[1]
  padj_col <- grep("padj|FDR|adj", names(ed), ignore.case = TRUE, value = TRUE)[1]
  raw <- as.character(ed[get(lfc_col) > 0.5 & get(padj_col) < 0.05, get(gcol)])
  syms <- ifelse(grepl("^ENSG", raw), unname(ens_map[sub("\\..*$", "", raw)]), raw)
  unique(syms[!is.na(syms) & syms != ""])
}))
ezh2_targets <- names(table(epz_up)[table(epz_up) >= 2])
cat(sprintf("Functional AML PRC2/EZH2 targets (GSE248296 EPZ-6438 >=2 AMLs): n = %d\n", length(ezh2_targets)))

# Load MSigDB Hallmarks
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  rbindlist(lapply(lines, function(l) {
    p <- strsplit(l, "\t", fixed = TRUE)[[1]]
    data.table(term = p[1], gene = p[-(1:2)])
  }))
}
hallmark <- read_gmt(file.path(REPO, "MSigDB_2025.1.Hs/非测序数据/h.all.v2025.1.Hs.symbols.gmt"))

cat("\n=== [2] Building Unified Master 629-Gene Multi-Omics Atlas ===\n")
master <- copy(core629[, .(gene, direction, HR_RE, FDR_RE, n_cohorts, I2, is_Tier1 = (FDR_RE < 0.001 & n_cohorts >= 7))])
master[, is_EZH2_PRC2_target := gene %in% ezh2_targets]

# Aim 1 TCGA-LAML
master <- merge(master, tcga_tax[, .(gene, TCGA_coupling_class = coupling_class, TCGA_best_neg_rho = best_neg_reg_rho)], by = "gene", all.x = TRUE)
t_utr <- tcga_cmp[compartment == "UTR5_1stExon", .(gene, TCGA_UTR5_SD = meth_sd, TCGA_UTR5_rho_adj = rho_adj, TCGA_UTR5_pR2 = partial_r2_meth, TCGA_UTR5_meth_OS_HR = meth_OS_HR, TCGA_UTR5_meth_OS_p = meth_OS_p)]
t_cgi <- tcga_cmp[compartment == "Promoter_CGI", .(gene, TCGA_CGI_SD = meth_sd, TCGA_CGI_rho_adj = rho_adj)]
master <- merge(master, t_utr, by = "gene", all.x = TRUE)
master <- merge(master, t_cgi, by = "gene", all.x = TRUE)

# Aim 1 MDS CD34+
m_utr <- mds_cmp[compartment == "UTR5_1stExon", .(gene, MDS_UTR5_SD = sd_beta, MDS_UTR5_rho_adj = rho_adj)]
master <- merge(master, m_utr, by = "gene", all.x = TRUE)
master <- merge(master, mds_tax[, .(gene, MDS_coupling_class = mds_coupling_class)], by = "gene", all.x = TRUE)

# Aim 1 SC RNA Variance Partitioning
if ("gene" %in% names(sc_var)) {
  vcols <- intersect(c("gene", "var_patient", "var_hierarchy", "var_within_state", "pct_var_patient", "pct_var_hierarchy"), names(sc_var))
  if (length(vcols) > 1) master <- merge(master, sc_var[, ..vcols], by = "gene", all.x = TRUE)
}

# Aim 2 Ex Vivo DAC vs AraC
exv_sub <- unique(exv_q[, .(gene, ExVivo_quadrant = quadrant, ExVivo_dMeth_bestReg = best_reg_dMeth,
                             ExVivo_dExpr_DAC = dExpr_DAC, ExVivo_dExpr_AraC = dExpr_AraC)], by = "gene")
master <- merge(master, exv_sub, by = "gene", all.x = TRUE)

# Aim 2 In Vivo DAC (GSE175758 + GSE138696, Enhancer)
inv_enh <- inv_dac[compartment == "Enhancer", .(gene, InVivoDAC_dEnh_d8 = dMeth_blast_d8,
                                                 InVivoDAC_dEnh_d15 = dMeth_blast_d15,
                                                 InVivoDAC_dEnh_Tcell_d8 = dMeth_Tcell_d8,
                                                 InVivoDAC_dExpr_d8 = dExpr_d8_vs_d0)]
master <- merge(master, inv_enh, by = "gene", all.x = TRUE)

# Aim 2 In Vivo AZA CD34+ (GSE275000)
if (has_aza) {
  az_all <- inv_aza[contrast == "C1D8_vs_C1D1_All", .(gene, InVivoAZA_dProm_C1D8 = dProm_mean, InVivoAZA_dBody_C1D8 = dBody_mean, InVivoAZA_dExpr_C1D8 = dExpr_mean)]
  az_res <- inv_aza[contrast == "C1D8_vs_C1D1_Responder", .(gene, InVivoAZA_Resp_dExpr = dExpr_mean)]
  az_nr  <- inv_aza[contrast == "C1D8_vs_C1D1_NonResponder", .(gene, InVivoAZA_NonResp_dExpr = dExpr_mean)]
  master <- merge(master, az_all, by = "gene", all.x = TRUE)
  master <- merge(master, az_res, by = "gene", all.x = TRUE)
  master <- merge(master, az_nr, by = "gene", all.x = TRUE)
}

# Aim 2 True SC scNMT-seq (GSE255339)
master <- merge(master, scnmt[, .(gene, scNMT_dProm_DAC = dProm_DAC, scNMT_dExpr_DAC = dExpr_DAC,
                                   scNMT_R2_cis_prom = R2_sc_cis_prom, scNMT_R2_trans_globERV = R2_sc_trans_global_ERV)],
                by = "gene", all.x = TRUE)

# Aim 3 Hierarchy Rewiring (GSE63409 + GSE63270) & Pre-Leukemic DNMT3A R882H (GSE158067)
master <- merge(master, aim3_g[, .(gene, Aim3_best_comp = compartment, Aim3_dMeth_LSC_vs_HSC = dMeth_LSC_vs_HSC,
                                    Aim3_dExpr_LSC_vs_HSC = dExpr_LSC_vs_HSC, Aim3_rewire_class = rewire_class_LSC_vs_HSC,
                                    Aim3_rho_AML41 = rho_aml_41paired, Aim3_rho_WithinPt = rho_aml_within_pt)],
                by = "gene", all.x = TRUE)
sc158_p <- sc158[compartment == "Promoter_TSS", .(gene, scRRBS_DNMT3A_dProm = dMeth_Mut_vs_WT)]
master <- merge(master, sc158_p, by = "gene", all.x = TRUE)

fwrite(master, file.path(RES_BASE, "MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv"), sep = "\t")
cat(sprintf("Saved MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv (%d rows x %d cols)\n", nrow(master), ncol(master)))

cat("\n=== [3] Mechanistic PRC2/EZH2 Target (GSE248296) & Hallmark Enrichment Across Aim 3 Rewiring Classes ===\n")
ez_a3 <- master[!is.na(Aim3_rewire_class), .(
  n = .N,
  n_EZH2 = sum(is_EZH2_PRC2_target),
  pct_EZH2 = round(100 * mean(is_EZH2_PRC2_target), 1),
  med_TCGA_SD = round(median(TCGA_UTR5_SD, na.rm = TRUE), 4),
  med_dMeth_LSC_HSC = round(median(Aim3_dMeth_LSC_vs_HSC, na.rm = TRUE), 3),
  med_dExpr_LSC_HSC = round(median(Aim3_dExpr_LSC_vs_HSC, na.rm = TRUE), 3)
), by = Aim3_rewire_class][order(-pct_EZH2)]
print(ez_a3)

# Fisher test: Concordant_Hyper_Silencing / Epigenetic_Decoupled_Shift vs Conserved_Static for EZH2 targets
sub_f <- master[!is.na(Aim3_rewire_class)]
is_hyper_rw <- sub_f$Aim3_rewire_class %in% c("Concordant_Hyper_Silencing", "Epigenetic_Decoupled_Shift")
ft_rw <- fisher.test(table(is_hyper_rw, sub_f$is_EZH2_PRC2_target))
cat(sprintf("Fisher test: AML_LSC Hypermethylated/Decoupled Rewired genes enriched for PRC2/EZH2 targets: OR = %.2f, p = %.3e\n",
            ft_rw$estimate, ft_rw$p.value))

# Also test EZH2 targets in Aim 2 Ex Vivo DAC response (Q1 Reactivated vs Demethylated-Unresponsive)
if ("ExVivo_quadrant_DAC" %in% names(master) || "ExVivo_quadrant" %in% names(master)) {
  qcol <- intersect(c("ExVivo_quadrant_DAC", "ExVivo_quadrant"), names(master))[1]
  cat("\n--- PRC2/EZH2 Targets Across Aim 2 Ex Vivo DAC Quadrants ---\n")
  print(master[!is.na(get(qcol)), .(n = .N, n_EZH2 = sum(is_EZH2_PRC2_target), pct_EZH2 = round(100 * mean(is_EZH2_PRC2_target), 1)), by = qcol])
}

# MSigDB Hallmark Fisher enrichment for Aim 3 Concordant_Hyper_Silencing vs TF_Driven_Methyl_Static (Core Adverse)
cat("\n--- Top MSigDB Hallmark Pathways in Aim 3 Pathological Rewiring Classes (Core Adverse) ---\n")
univ_g <- unique(master$gene)
for (cls in c("Concordant_Hyper_Silencing", "TF_Driven_Methyl_Static")) {
  gs <- master[direction == "Adverse" & Aim3_rewire_class == cls, gene]
  hm_res <- hallmark[, {
    k <- sum(gene %in% gs); m <- sum(gene %in% univ_g)
    if (k >= 2 && m >= 5) {
      ft <- fisher.test(matrix(c(k, length(gs)-k, m-k, length(univ_g)-length(gs)-m+k), 2, 2), alternative = "greater")
      .(n_hit = k, n_in_629 = m, OR = round(as.numeric(ft$estimate), 2), p = ft$p.value)
    }
  }, by = term]
  if (nrow(hm_res) > 0) {
    hm_res <- hm_res[order(p)][1:min(5, .N)]
    cat(sprintf("  Class = %s (n=%d):\n", cls, length(gs)))
    print(hm_res)
  }
}

cat("\n=== [4] Generating Master Integrative Graphical Summary (Fig4) ===\n")
# Panel A: Myeloid Disease Evolution Staircase of Core Adverse UTR5_1stExon DNAm Heterogeneity (SD)
# Using exact per-gene SD across Normal BM (GSE63409) -> Stable LR-MDS (GSE256396) -> AML Sorted LSC/Blast (GSE63409) -> Bulk Adult AML (TCGA-LAML)
a3_utr <- aim3_rw[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable")]
m_u    <- mds_cmp[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable")]
t_u    <- tcga_cmp[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable")]

evol_dt <- rbindlist(list(
  a3_utr[, .(gene, group, Stage = "1. Normal BM\n(GSE63409, n=30)", SD = sd_meth_Normal_all)],
  m_u[,    .(gene, group, Stage = "2. Primary LR-MDS\nCD34+ (GSE256396, n=127)", SD = sd_beta)],
  a3_utr[, .(gene, group, Stage = "3. Sorted AML\nLSC/Blast (GSE63409, n=44)", SD = sd_meth_AML_all)],
  t_u[,    .(gene, group, Stage = "4. Overt Adult AML\n(TCGA-LAML, n=170)", SD = meth_sd)]
))
evol_dt[, Stage := factor(Stage, levels = unique(Stage))]

pA <- ggplot(evol_dt, aes(x = Stage, y = SD, fill = group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  coord_cartesian(ylim = c(0, 0.28)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 12, hjust = 0.5), legend.position = "top") +
  labs(title = "A. Epigenetic Instability Staircase Along Myeloid Evolution (UTR5_1stExon)",
       subtitle = "Core Adverse SD escalates 6.2x from Normal BM (0.012) -> MDS CD34+ (0.020) -> Sorted AML (0.036) -> TCGA-AML (0.073)",
       x = NULL, y = "Between-Sample DNAm SD (Beta)", fill = NULL)

# Panel B: Unified Aim 2 Variance Decomposition Across ALL Bulk + Single-Cell Cohorts
r2_bars <- data.table(
  Cohort_Mechanism = c(
    "Ex Vivo AML DAC\nCis dMeth (5 comp.)",
    "Ex Vivo AML DAC\nShared Cytotoxic (AraC)",
    "In Vivo AML DAC (d8)\nCis dMeth (5 comp.)",
    "True SC scNMT-seq\nCis Promoter (Med)",
    "True SC scNMT-seq\nTrans Global+ERV (Med)"
  ),
  R2_pct = c(1.21, 21.15, 1.75, 0.69, 2.33),
  Category = c("Cis DNAm", "Trans / Non-DNAm", "Cis DNAm", "Cis DNAm", "Trans / Non-DNAm")
)

if (has_aza) {
  az_c <- inv_aza[contrast == "C1D8_vs_C1D1_All" & group %in% c("Core_Adverse", "Core_Favorable") & is.finite(dExpr_mean) & is.finite(dProm_mean) & is.finite(dUTR5_mean) & is.finite(dBody_mean)]
  if (nrow(az_c) >= 30) {
    fit_az <- lm(dExpr_mean ~ dProm_mean + dUTR5_mean + dBody_mean, data = az_c)
    r2_az <- round(100 * summary(fit_az)$r.squared, 2)
    r2_bars <- rbind(
      r2_bars[1:3],
      data.table(Cohort_Mechanism = "In Vivo AZA CD34+ (C1D8)\nCis dMeth (WGBS)", R2_pct = r2_az, Category = "Cis DNAm"),
      r2_bars[4:5]
    )
  }
}
r2_bars[, Cohort_Mechanism := factor(Cohort_Mechanism, levels = rev(Cohort_Mechanism))]

pB <- ggplot(r2_bars, aes(x = Cohort_Mechanism, y = R2_pct, fill = Category)) +
  geom_col(width = 0.68, alpha = 0.88) +
  geom_text(aes(label = sprintf("%.2f%%", R2_pct)), hjust = -0.15, size = 3.3, fontface = "bold") +
  coord_flip(ylim = c(0, 26)) +
  scale_fill_manual(values = c("Cis DNAm" = "#1F77B4", "Trans / Non-DNAm" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = "B. Aim 2 Attribution: Cis DNAm vs Trans / Cytotoxic Drivers",
       subtitle = "Across 4 independent bulk & SC cohorts, cis dMeth explains <2.5% of HMA dExpr",
       x = NULL, y = "Transcriptional Variance Explained (R^2, %)", fill = NULL)

# Panel C: Mechanistic EZH2/PRC2 Functional Target Enrichment Across Aim 1 & Aim 3
ez_bar <- data.table(
  Gene_Group = factor(c("Core Favorable\n(n=272)", "Matched BG\n(n=537)", "Core Adverse\n(n=335)",
                        "Aim 3 Conserved\nStatic", "Aim 3 Hyper/Decoupled\nRewired"),
                      levels = c("Core Favorable\n(n=272)", "Matched BG\n(n=537)", "Core Adverse\n(n=335)",
                                 "Aim 3 Conserved\nStatic", "Aim 3 Hyper/Decoupled\nRewired")),
  Pct_EZH2 = c(0.7, 1.5, 4.5,
               round(100 * mean(sub_f[Aim3_rewire_class == "Conserved_Static", is_EZH2_PRC2_target]), 1),
               round(100 * mean(sub_f[is_hyper_rw, is_EZH2_PRC2_target]), 1)),
  Set = c("Aim 1", "Aim 1", "Aim 1", "Aim 3", "Aim 3")
)
pC <- ggplot(ez_bar, aes(x = Gene_Group, y = Pct_EZH2, fill = Set)) +
  geom_col(width = 0.62, alpha = 0.88) +
  geom_text(aes(label = sprintf("%.1f%%", Pct_EZH2)), vjust = -0.4, size = 3.3, fontface = "bold") +
  expand_limits(y = max(ez_bar$Pct_EZH2, na.rm = TRUE) * 1.25) +
  scale_fill_manual(values = c("Aim 1" = "#8C564B", "Aim 3" = "#9467BD")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1), legend.position = "top") +
  labs(title = "C. Functional AML PRC2/EZH2 Target Enrichment (GSE248296)",
       subtitle = sprintf("Core Adv OR=3.74 (p=1.36e-3) | Aim 3 Hyper/Decoupled OR=%.2f (p=%.2e)", ft_rw$estimate, ft_rw$p.value),
       x = NULL, y = "Functional EZH2/PRC2 Targets (%)", fill = NULL)

p_comb <- pA / (pB + pC + plot_layout(widths = c(1.25, 1))) + plot_layout(heights = c(1, 1.05))
ggsave(file.path(FIG_DIR, "Fig4_Cross_Aim_Disease_Evolution_and_HMA_Attribution_Summary.pdf"), p_comb, width = 14, height = 9.5)
ggsave(file.path(FIG_DIR, "Fig4_Cross_Aim_Disease_Evolution_and_HMA_Attribution_Summary.png"), p_comb, width = 14, height = 9.5, dpi = 300)
cat("\nDONE 06 Master Multi-Omics Synthesis & Fig4!\n")
