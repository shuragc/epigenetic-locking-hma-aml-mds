#!/usr/bin/env Rscript
# ==============================================================================
# Aim 2 (Bulk In Vivo Primary AML Cohort B: GSE175758 450K Meth + GSE138696 Expr)
# Serially sorted primary AML patient blasts (n=100) + autologous T cells (n=32)
# treated in vivo with Decitabine (DAC): Course 1 Day 0 -> Day 8 -> Day 15
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
RES_TR   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_HMA_transcriptome"
RES_SC   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_paired_meth_expr"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim2"

cat("=== [1] Loading 450K Probe Map, Gene Panel & GSE138696 In Vivo DAC Expression ===\n")
comp_map <- fread(file.path(RES_AIM1, "450K_probe_to_gene_compartment_map.tsv.gz"))
panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
tax_dt   <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
panel_dt <- merge(panel_dt, tax_dt[, .(gene, coupling_class, best_neg_reg_rho, max_partial_r2, HR_RE, direction)], by = "gene", all.x = TRUE)

de_all <- fread(file.path(RES_TR, "Aim2_HMA_all_genes_DE_5cohorts.tsv.gz"))
de_138 <- de_all[cohort == "GSE138696_AML_DAC_d8_vs_d0", .(gene, dExpr_d8_vs_d0 = logFC, p_dExpr_d8 = P.Value, FDR_dExpr_d8 = adj.P.Val)]

cat("=== [2] Streaming GSE175758_GEO_processed.txt.gz (Beta columns only, mapped probes) ===\n")
gz_fp <- file.path(REPO, "GSE175758/测序数据/GSE175758_GEO_processed.txt.gz")
hdr <- names(fread(gz_fp, nrows = 0))
beta_cols <- hdr[!grepl("Detection\\.Pval$", hdr)]
cat(sprintf("Total columns: %d | Beta columns (+ ID_REF): %d\n", length(hdr), length(beta_cols)))

dt175 <- fread(gz_fp, select = beta_cols, showProgress = FALSE)
setnames(dt175, 1, "probe")
need_probes <- unique(comp_map$probe)
dt175 <- dt175[probe %in% need_probes]
m_probes <- dt175$probe
m_mat <- as.matrix(dt175[, -1, with = FALSE]); storage.mode(m_mat) <- "numeric"
rownames(m_mat) <- m_probes
rm(dt175); gc(verbose = FALSE)

# Parse sample metadata from column names: e.g. S01001.c1.blasts.d0
snames <- colnames(m_mat)
parts <- strsplit(snames, "\\.")
meta175 <- data.table(
  col = snames,
  patient = sapply(parts, `[`, 1),
  course = sapply(parts, `[`, 2),
  cell_type = sapply(parts, `[`, 3),
  day = sapply(parts, `[`, 4)
)
cat("GSE175758 Course x CellType x Day breakdown:\n")
print(meta175[, .N, by = .(course, cell_type, day)][order(course, cell_type, day)])
fwrite(meta175, file.path(OUT_DIR, "GSE175758_parsed_sample_metadata.tsv"), sep = "\t")

# Identify paired Course 1 patients for blasts (d0 vs d8, d0 vs d15) and T_cells (d0 vs d8)
c1_bl <- meta175[course == "c1" & grepl("blast", cell_type, ignore.case = TRUE)]
pts_bl_d8  <- intersect(c1_bl[day == "d0", patient], c1_bl[day == "d8", patient])
pts_bl_d15 <- intersect(c1_bl[day == "d0", patient], c1_bl[day == "d15", patient])
c1_tc <- meta175[course == "c1" & grepl("T_?cell", cell_type, ignore.case = TRUE)]
pts_tc_d8  <- intersect(c1_tc[day == "d0", patient], c1_tc[day == "d8", patient])
cat(sprintf("Paired Course 1 patients -> Blasts d0-d8: n=%d | Blasts d0-d15: n=%d | T_cells d0-d8: n=%d\n",
            length(pts_bl_d8), length(pts_bl_d15), length(pts_tc_d8)))

# ==============================================================================
# [3] Compute Gene x Compartment In Vivo DAC Demethylation Kinetics
# ==============================================================================
cat("\n=== [3] Computing Paired In Vivo Demethylation Kinetics (d0 -> d8 -> d15) ===\n")
comp_valid <- comp_map[probe %in% rownames(m_mat)]
compartments <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")

col_bl_d0  <- c1_bl[match(pts_bl_d8, patient) & day == "d0"] # use explicit lookup below
get_cols <- function(sub_dt, pts, d) sapply(pts, function(p) sub_dt[patient == p & day == d, col][1])

bl_d0_for8  <- get_cols(c1_bl, pts_bl_d8, "d0")
bl_d8_for8  <- get_cols(c1_bl, pts_bl_d8, "d8")
bl_d0_for15 <- get_cols(c1_bl, pts_bl_d15, "d0")
bl_d15_for15 <- get_cols(c1_bl, pts_bl_d15, "d15")
tc_d0_for8  <- get_cols(c1_tc, pts_tc_d8, "d0")
tc_d8_for8  <- get_cols(c1_tc, pts_tc_d8, "d8")

res_list <- list()
for (comp in compartments) {
  cm <- comp_valid[compartment == comp]
  split_p <- split(cm$probe, cm$gene)
  gs <- names(split_p)
  rows_c <- vector("list", length(gs))
  for (i in seq_along(gs)) {
    g <- gs[i]; ps <- split_p[[g]]
    mv <- if (length(ps) == 1) m_mat[ps, ] else apply(m_mat[ps, , drop = FALSE], 2, median, na.rm = TRUE)

    dm_d8  <- mv[bl_d8_for8]  - mv[bl_d0_for8]
    dm_d15 <- mv[bl_d15_for15] - mv[bl_d0_for15]
    dm_tc8 <- if (length(pts_tc_d8) >= 3) mv[tc_d8_for8] - mv[tc_d0_for8] else NA_real_

    ok8 <- is.finite(dm_d8)
    if (sum(ok8) < 5) next
    p_d8 <- tryCatch(t.test(dm_d8[ok8])$p.value, error = function(e) NA_real_)
    p_d15 <- if (sum(is.finite(dm_d15)) >= 5) tryCatch(t.test(dm_d15, na.rm = TRUE)$p.value, error = function(e) NA_real_) else NA_real_

    rows_c[[i]] <- data.table(
      gene = g, compartment = comp, n_probes = length(ps),
      n_pts_d8 = sum(ok8), n_pts_d15 = sum(is.finite(dm_d15)),
      meth_d0_blast = mean(mv[bl_d0_for8][ok8]),
      meth_d0_sd = sd(mv[bl_d0_for8][ok8]),
      dMeth_blast_d8 = mean(dm_d8[ok8]),
      dMeth_blast_d8_sd = sd(dm_d8[ok8]),
      p_dMeth_d8 = p_d8,
      dMeth_blast_d15 = mean(dm_d15, na.rm = TRUE),
      p_dMeth_d15 = p_d15,
      dMeth_Tcell_d8 = mean(dm_tc8, na.rm = TRUE)
    )
  }
  res_list[[comp]] <- rbindlist(rows_c)
}

dt_invivo <- rbindlist(res_list)
dt_invivo[, FDR_dMeth_d8 := p.adjust(p_dMeth_d8, method = "BH"), by = compartment]
dt_invivo[, FDR_dMeth_d15 := p.adjust(p_dMeth_d15, method = "BH"), by = compartment]
dt_invivo <- merge(dt_invivo, de_138, by = "gene", all.x = TRUE)
dt_invivo <- merge(dt_invivo, panel_dt, by = "gene", all.x = TRUE)
fwrite(dt_invivo, file.path(OUT_DIR, "GSE175758_GSE138696_invivo_DAC_kinetics_and_expr.tsv.gz"), sep = "\t")

# ==============================================================================
# [4] Summary & Variance Explained (In Vivo Blasts d8 vs d0)
# ==============================================================================
cat("\n================ AIM 2 COHORT B (IN VIVO PRIMARY AML DAC: GSE175758 + GSE138696) ================\n")
core_iv <- dt_invivo[group %in% c("Core_Adverse", "Core_Favorable")]
s_iv <- core_iv[, .(
  n = .N,
  med_m0_blast = round(median(meth_d0_blast, na.rm = TRUE), 3),
  med_dM_d8 = round(median(dMeth_blast_d8, na.rm = TRUE), 4),
  med_dM_d15 = round(median(dMeth_blast_d15, na.rm = TRUE), 4),
  med_dM_Tcell_d8 = round(median(dMeth_Tcell_d8, na.rm = TRUE), 4),
  pct_sig_demeth_d8 = round(100 * mean(dMeth_blast_d8 < -0.02 & FDR_dMeth_d8 < 0.05, na.rm = TRUE), 1),
  rho_dM8_dExpr8 = round(cor(dMeth_blast_d8, dExpr_d8_vs_d0, method = "spearman", use = "complete.obs"), 3),
  p_rho = signif(cor.test(dMeth_blast_d8, dExpr_d8_vs_d0, method = "spearman")$p.value, 3)
), by = .(compartment, group)]
print(s_iv[order(compartment, group)])
fwrite(s_iv, file.path(OUT_DIR, "GSE175758_GSE138696_invivo_summary.tsv"), sep = "\t")

# Multi-compartment R^2 explaining in vivo dExpr_d8_vs_d0 across Core Prognostic Genes
wide_iv <- dcast(core_iv[is.finite(dExpr_d8_vs_d0)], gene + group + coupling_class + dExpr_d8_vs_d0 ~ compartment,
                 value.var = "dMeth_blast_d8", fun.aggregate = mean)
for (c in compartments) if (c %in% names(wide_iv)) wide_iv[is.na(get(c)), (c) := 0]
fit_iv <- lm(dExpr_d8_vs_d0 ~ Promoter_CGI + Promoter_NonCGI + UTR5_1stExon + Gene_Body + Enhancer, data = wide_iv)
cat(sprintf("\nIn Vivo Primary AML DAC (Day 8 vs Day 0, n=%d Core Prognostic Genes):\n  5-Compartment Cis Delta-Meth R^2 = %.4f (Adj R^2 = %.4f, F-test p = %.2e)\n",
            nrow(wide_iv), summary(fit_iv)$r.squared, summary(fit_iv)$adj.r.squared,
            pf(summary(fit_iv)$fstatistic[1], summary(fit_iv)$fstatistic[2], summary(fit_iv)$fstatistic[3], lower.tail = FALSE)))

# Stratified by baseline TCGA-LAML coupling class
reg_cols <- intersect(c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer"), names(wide_iv))
wide_iv[, best_reg_dM8 := apply(.SD, 1, min, na.rm = TRUE), .SDcols = reg_cols]
print(wide_iv[!is.na(coupling_class), .(
  n = .N,
  med_dM8 = round(median(best_reg_dM8, na.rm = TRUE), 4),
  med_dExpr8 = round(median(dExpr_d8_vs_d0, na.rm = TRUE), 4),
  rho_dM8_dE8 = round(cor(best_reg_dM8, dExpr_d8_vs_d0, method = "spearman", use = "complete.obs"), 3)
), by = coupling_class])

# Plot Fig 2C: In Vivo Demethylation Kinetics (Blasts d8, Blasts d15, vs T cells d8) + dM vs dExpr
kin_dt <- melt(core_iv, id.vars = c("gene", "group", "compartment"),
               measure.vars = c("dMeth_blast_d8", "dMeth_blast_d15", "dMeth_Tcell_d8"),
               variable.name = "condition", value.name = "dMeth")
kin_dt[, condition := factor(condition,
  levels = c("dMeth_blast_d8", "dMeth_blast_d15", "dMeth_Tcell_d8"),
  labels = c("AML Blasts (Day 8 vs Day 0)", "AML Blasts (Day 15 vs Day 0)", "Autologous T Cells (Day 8 vs Day 0)"))]
kin_dt[, compartment := factor(compartment, levels = compartments)]

p2c <- ggplot(kin_dt, aes(x = compartment, y = dMeth, fill = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  facet_wrap(~ group) +
  scale_fill_manual(values = c("#D62728", "#8B0000", "#4DAF4A")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "In Vivo Decitabine Demethylation Kinetics in Primary AML Blasts vs Autologous T Cells (GSE175758)",
       subtitle = sprintf("Paired Course 1: Blasts d0->d8 (n=%d), d0->d15 (n=%d), Autologous T cells d0->d8 (n=%d)",
                          length(pts_bl_d8), length(pts_bl_d15), length(pts_tc_d8)),
       x = NULL, y = "Paired Delta Methylation Beta", fill = NULL)
ggsave(file.path(FIG_DIR, "Fig2C_GSE175758_InVivo_DAC_Kinetics_Blasts_vs_Tcells.pdf"), p2c, width = 10.5, height = 5.2)
ggsave(file.path(FIG_DIR, "Fig2C_GSE175758_InVivo_DAC_Kinetics_Blasts_vs_Tcells.png"), p2c, width = 10.5, height = 5.2, dpi = 300)

cat("\nDONE Aim 2 In Vivo GSE175758 + GSE138696 Analysis!\n")
