#!/usr/bin/env Rscript
# ==============================================================================
# Aim 2 (Bulk Primary AML Paired Cohort A: GSE40442 Expr + GSE40870 450K Meth)
# Primary AML blasts treated ex vivo with Decitabine (DAC) vs Mock vs Cytarabine
# (AraC non-HMA cytotoxic negative control) — Klco et al. Blood 2013 (GSE40871)
#
# Core Questions:
#   1. Does DAC demethylate AML prognostic genes across all 5 compartments,
#      while AraC leaves methylation unchanged?
#   2. What exact fraction (R^2) of DAC-induced Delta-Expression of AML
#      prognostic genes is explained by cis Delta-Methylation vs shared AraC
#      cytotoxic/stress response vs residual methylation-independent (trans) effects?
#   3. Classify prognostic genes into 4 attribution quadrants (Q1-Q4) and test
#      whether baseline TCGA-LAML coupling class predicts HMA epigenetic response!
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
RES_TR   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_HMA_transcriptome"
RES_SC   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_paired_meth_expr"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim2"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading 450K Probe Map, Gene Panel & GSE40442 Expression ===\n")
comp_map <- fread(file.path(RES_AIM1, "450K_probe_to_gene_compartment_map.tsv.gz"))
panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
tax_dt   <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
panel_dt <- merge(panel_dt, tax_dt[, .(gene, coupling_class, best_neg_reg_rho, max_partial_r2, HR_RE, direction)], by = "gene", all.x = TRUE)

e404 <- readRDS(file.path(RES_TR, "GSE40442_processed_expr_and_meta.rds"))
expr_mat <- e404$expr
expr_meta <- e404$meta

cat("=== [2] Parsing GSE40870 450K Methylation Matrix ===\n")
lines <- readLines(gzfile(file.path(REPO, "GSE40870/测序数据/GSE40870_series_matrix.txt.gz")), warn = FALSE)
beg <- which(grepl("^!series_matrix_table_begin", lines))[1]
end <- which(grepl("^!series_matrix_table_end", lines))[1]
hdr <- lines[1:(beg - 1)]
get_row <- function(prefix) {
  idx <- which(grepl(paste0("^", prefix, "\t"), hdr))
  lapply(idx, function(k) gsub('^"|"$', '', strsplit(hdr[k], "\t", fixed = TRUE)[[1]][-1]))
}
gsm408 <- get_row("!Sample_geo_accession")[[1]]
desc408 <- get_row("!Sample_description")[[1]] # e.g. 410324_DAC_3
meta408 <- data.table(
  gsm = gsm408,
  desc = desc408,
  patient = sub("_.*$", "", desc408),
  trt = sapply(strsplit(desc408, "_"), `[`, 2)
)
cat("GSE40870 patient x treatment counts:\n")
print(table(meta408$patient, meta408$trt))

# Read beta table and immediately subset to mapped probes
need_probes <- unique(comp_map$probe)
tbl_lines <- lines[(beg + 1):(end - 1)]
dt408 <- fread(text = tbl_lines, sep = "\t", data.table = TRUE, check.names = FALSE, showProgress = FALSE)
setnames(dt408, 1, "probe")
dt408[, probe := gsub('^"|"$', '', as.character(probe))]
dt408 <- dt408[probe %in% need_probes]
m_probes <- dt408$probe
m_mat <- as.matrix(dt408[, -1, with = FALSE]); storage.mode(m_mat) <- "numeric"
rownames(m_mat) <- m_probes
colnames(m_mat) <- gsub('^"|"$', '', colnames(m_mat))

# Collapse duplicate array plates per patient x treatment
meta408[, pt_trt := paste(patient, trt, sep = "__")]
uk <- unique(meta408$pt_trt)
m_pt <- sapply(uk, function(k) {
  cols <- meta408[pt_trt == k, gsm]
  if (length(cols) == 1) m_mat[, cols] else rowMeans(m_mat[, cols, drop = FALSE], na.rm = TRUE)
})
rownames(m_pt) <- m_probes

# Match patient x treatment with GSE40442 expression
expr_meta[, pt_trt := paste(patient, trt, sep = "__")]
shared_pt_trt <- intersect(colnames(m_pt), expr_meta$pt_trt)
# Paired patients having BOTH Mock and DAC in BOTH methylation and expression
pts_all <- unique(sub("__.*$", "", shared_pt_trt))
pts_dac <- pts_all[sapply(pts_all, function(p) all(paste0(p, c("__Mock", "__DAC")) %in% shared_pt_trt))]
pts_arac <- pts_all[sapply(pts_all, function(p) all(paste0(p, c("__Mock", "__AraC")) %in% shared_pt_trt))]
cat(sprintf("Exact paired patients (Meth + Expr): Mock+DAC n = %d | Mock+AraC n = %d\n", length(pts_dac), length(pts_arac)))

# Build matched expression matrix indexed by pt_trt
e_pt <- sapply(shared_pt_trt, function(k) {
  cols <- expr_meta[pt_trt == k, sample_col]
  if (length(cols) == 1) expr_mat[, cols] else rowMeans(expr_mat[, cols, drop = FALSE], na.rm = TRUE)
})
rownames(e_pt) <- rownames(expr_mat)

# ==============================================================================
# [3] Compute Gene x Compartment Paired Delta-Methylation & Delta-Expression
# ==============================================================================
cat("\n=== [3] Computing Paired Delta-Meth & Delta-Expr Across 5 Compartments ===\n")
comp_valid <- comp_map[probe %in% rownames(m_pt) & gene %in% rownames(e_pt)]
compartments <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")

res_list <- list()
for (comp in compartments) {
  cm <- comp_valid[compartment == comp]
  split_p <- split(cm$probe, cm$gene)
  gs <- names(split_p)
  rows_c <- vector("list", length(gs))

  for (i in seq_along(gs)) {
    g <- gs[i]
    ps <- split_p[[g]]
    mv <- if (length(ps) == 1) m_pt[ps, ] else apply(m_pt[ps, , drop = FALSE], 2, median, na.rm = TRUE)
    ev <- e_pt[g, ]

    # Paired DAC - Mock across pts_dac
    m_mock_d <- mv[paste0(pts_dac, "__Mock")]; m_dac <- mv[paste0(pts_dac, "__DAC")]
    e_mock_d <- ev[paste0(pts_dac, "__Mock")]; e_dac <- ev[paste0(pts_dac, "__DAC")]
    dm_dac <- m_dac - m_mock_d
    de_dac <- e_dac - e_mock_d

    # Paired AraC - Mock across pts_arac
    m_mock_a <- mv[paste0(pts_arac, "__Mock")]; m_arac <- mv[paste0(pts_arac, "__AraC")]
    e_mock_a <- ev[paste0(pts_arac, "__Mock")]; e_arac <- ev[paste0(pts_arac, "__AraC")]
    dm_arac <- m_arac - m_mock_a
    de_arac <- e_arac - e_mock_a

    ok_d <- is.finite(dm_dac) & is.finite(de_dac)
    if (sum(ok_d) < 4) next

    # Paired t-tests across patients
    p_dm_dac <- tryCatch(t.test(dm_dac[ok_d])$p.value, error = function(e) NA_real_)
    p_de_dac <- tryCatch(t.test(de_dac[ok_d])$p.value, error = function(e) NA_real_)
    p_dm_arac <- if (sum(is.finite(dm_arac)) >= 4) tryCatch(t.test(dm_arac, na.rm = TRUE)$p.value, error = function(e) NA_real_) else NA_real_
    p_de_arac <- if (sum(is.finite(de_arac)) >= 4) tryCatch(t.test(de_arac, na.rm = TRUE)$p.value, error = function(e) NA_real_) else NA_real_

    # Within-gene across-patient correlation: does patient's delta-meth predict patient's delta-expr?
    r_pt <- if (sum(ok_d) >= 5 && sd(dm_dac[ok_d]) > 1e-4 && sd(de_dac[ok_d]) > 1e-4) {
      suppressWarnings(cor(dm_dac[ok_d], de_dac[ok_d], method = "spearman"))
    } else NA_real_

    rows_c[[i]] <- data.table(
      gene = g, compartment = comp, n_probes = length(ps), n_pts_dac = sum(ok_d),
      meth_Mock_mean = mean(m_mock_d[ok_d]),
      expr_Mock_mean = mean(e_mock_d[ok_d]),
      dMeth_DAC = mean(dm_dac[ok_d]),
      dExpr_DAC = mean(de_dac[ok_d]),
      p_dMeth_DAC = p_dm_dac,
      p_dExpr_DAC = p_de_dac,
      dMeth_AraC = mean(dm_arac, na.rm = TRUE),
      dExpr_AraC = mean(de_arac, na.rm = TRUE),
      p_dMeth_AraC = p_dm_arac,
      p_dExpr_AraC = p_de_arac,
      dExpr_DAC_specific = mean(de_dac[ok_d]) - mean(de_arac, na.rm = TRUE),
      within_gene_pt_rho = r_pt
    )
  }
  res_list[[comp]] <- rbindlist(rows_c)
}

dt_res <- rbindlist(res_list)
dt_res[, FDR_dMeth_DAC := p.adjust(p_dMeth_DAC, method = "BH"), by = compartment]
dt_res[, FDR_dExpr_DAC := p.adjust(p_dExpr_DAC, method = "BH"), by = compartment]
dt_res <- merge(dt_res, panel_dt, by = "gene", all.x = TRUE)
fwrite(dt_res, file.path(OUT_DIR, "GSE40442_GSE40870_paired_DAC_vs_AraC_by_compartment.tsv.gz"), sep = "\t")

# ==============================================================================
# [4] Quantitative Variance Decomposition (R^2) & Four-Quadrant Attribution
# ==============================================================================
cat("\n================ AIM 2 COHORT A (GSE40442 + GSE40870, Primary AML DAC vs AraC) ================\n")
cat("\n--- 1. DAC vs AraC Global Methylation & Expression Shifts by Compartment (Core Prognostic Genes) ---\n")
core_res <- dt_res[group %in% c("Core_Adverse", "Core_Favorable")]
s1 <- core_res[, .(
  n_genes = .N,
  med_dMeth_DAC = round(median(dMeth_DAC, na.rm = TRUE), 4),
  med_dMeth_AraC = round(median(dMeth_AraC, na.rm = TRUE), 4),
  med_dExpr_DAC = round(median(dExpr_DAC, na.rm = TRUE), 4),
  med_dExpr_AraC = round(median(dExpr_AraC, na.rm = TRUE), 4),
  across_gene_rho_dM_dE_DAC = round(cor(dMeth_DAC, dExpr_DAC, method = "spearman", use = "complete.obs"), 3),
  across_gene_p_DAC = signif(cor.test(dMeth_DAC, dExpr_DAC, method = "spearman")$p.value, 3),
  across_gene_rho_DACspec = round(cor(dMeth_DAC, dExpr_DAC_specific, method = "spearman", use = "complete.obs"), 3),
  med_within_gene_pt_rho = round(median(within_gene_pt_rho, na.rm = TRUE), 3)
), by = .(compartment, group)]
print(s1[order(compartment, group)])
fwrite(s1, file.path(OUT_DIR, "GSE40442_GSE40870_compartment_summary.tsv"), sep = "\t")

# Multi-compartment gene-level variance decomposition (R^2) for Core Prognostic Genes!
wide_dm <- dcast(core_res, gene + group + coupling_class + dExpr_DAC + dExpr_AraC + expr_Mock_mean ~ compartment,
                 value.var = "dMeth_DAC", fun.aggregate = mean)
wide_m0 <- dcast(core_res, gene ~ compartment, value.var = "meth_Mock_mean", fun.aggregate = mean)
setnames(wide_m0, setdiff(names(wide_m0), "gene"), paste0("m0_", setdiff(names(wide_m0), "gene")))
wide_all <- merge(wide_dm, wide_m0, by = "gene")

# Compute R^2 of explaining dExpr_DAC across Core Prognostic Genes using:
#   Model 1: Single best regulatory compartment dMeth (or 5-compartment dMeth imputed with 0 where absent)
for (c in compartments) {
  if (c %in% names(wide_all)) wide_all[is.na(get(c)), (c) := 0]
  m0c <- paste0("m0_", c)
  if (m0c %in% names(wide_all)) wide_all[is.na(get(m0c)), (m0c) := median(wide_all[[m0c]], na.rm = TRUE)]
}
# Best cis regulatory delta-meth per gene (most negative across Prom/5UTR/Enh)
reg_cols <- intersect(c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer"), names(wide_all))
wide_all[, best_reg_dMeth := apply(.SD, 1, min, na.rm = TRUE), .SDcols = reg_cols]
wide_all[, dExpr_DAC_spec := dExpr_DAC - dExpr_AraC]

ok_w <- wide_all[is.finite(dExpr_DAC) & is.finite(dExpr_AraC)]
f_dm_only   <- lm(dExpr_DAC ~ Promoter_CGI + Promoter_NonCGI + UTR5_1stExon + Gene_Body + Enhancer, data = ok_w)
f_dm_m0     <- lm(dExpr_DAC ~ Promoter_CGI + Promoter_NonCGI + UTR5_1stExon + Gene_Body + Enhancer +
                    m0_Promoter_CGI + m0_Promoter_NonCGI + m0_UTR5_1stExon + m0_Gene_Body + m0_Enhancer, data = ok_w)
f_arac_only <- lm(dExpr_DAC ~ dExpr_AraC, data = ok_w)
f_full      <- lm(dExpr_DAC ~ dExpr_AraC + Promoter_CGI + Promoter_NonCGI + UTR5_1stExon + Gene_Body + Enhancer, data = ok_w)
f_spec_dm   <- lm(dExpr_DAC_spec ~ Promoter_CGI + Promoter_NonCGI + UTR5_1stExon + Gene_Body + Enhancer, data = ok_w)

r2_tab <- data.table(
  Model = c(
    "M1: Cis Delta-Meth only (5 compartments)",
    "M2: Cis Delta-Meth + Baseline Meth (5 compartments)",
    "M3: Shared Cytotoxic/Stress Response only (AraC Delta-Expr)",
    "M4: AraC Delta-Expr + Cis Delta-Meth (Full)",
    "M5: DAC-Specific Delta-Expr (DAC - AraC) explained by Cis Delta-Meth"
  ),
  R2 = round(c(
    summary(f_dm_only)$r.squared,
    summary(f_dm_m0)$r.squared,
    summary(f_arac_only)$r.squared,
    summary(f_full)$r.squared,
    summary(f_spec_dm)$r.squared
  ), 4),
  Adj_R2 = round(c(
    summary(f_dm_only)$adj.r.squared,
    summary(f_dm_m0)$adj.r.squared,
    summary(f_arac_only)$adj.r.squared,
    summary(f_full)$adj.r.squared,
    summary(f_spec_dm)$adj.r.squared
  ), 4),
  n_genes = nrow(ok_w)
)
cat("\n--- 2. Variance Decomposition (R^2) of DAC-Induced Delta-Expression in Core Prognostic Genes ---\n")
print(r2_tab)
fwrite(r2_tab, file.path(OUT_DIR, "GSE40442_GSE40870_variance_decomposition_R2.tsv"), sep = "\t")

# Four-quadrant classification (using best regulatory compartment dMeth <= -0.05 & |dExpr_DAC| >= 0.20)
ok_w[, quadrant := fifelse(
  best_reg_dMeth <= -0.05 & dExpr_DAC >= 0.20,  "Q1_Cis_Demeth_Activated",
  fifelse(best_reg_dMeth <= -0.05 & abs(dExpr_DAC) < 0.20, "Q2_Demeth_Silent_Poised",
  fifelse(best_reg_dMeth > -0.05 & abs(dExpr_DAC) >= 0.20, "Q3_Meth_Independent_Remodel",
  fifelse(best_reg_dMeth <= -0.05 & dExpr_DAC <= -0.20, "Q4_Demeth_Downregulated", "Unchanged")))
)]
q_tab <- ok_w[, .N, by = .(group, quadrant)]
q_tab[, pct := round(100 * N / sum(N), 1), by = group]
cat("\n--- 3. Four-Quadrant Attribution of Core Prognostic Genes After DAC ---\n")
print(dcast(q_tab, group ~ quadrant, value.var = "pct", fill = 0))
fwrite(ok_w, file.path(OUT_DIR, "GSE40442_GSE40870_four_quadrant_gene_table.tsv"), sep = "\t")

# Stratified by baseline TCGA-LAML coupling class!
cat("\n--- 4. Does Baseline TCGA-LAML Coupling Class Predict DAC Delta-Expr vs Delta-Meth? ---\n")
c_strat <- ok_w[!is.na(coupling_class), .(
  n = .N,
  med_dMeth_reg = round(median(best_reg_dMeth, na.rm = TRUE), 4),
  med_dExpr_DAC = round(median(dExpr_DAC, na.rm = TRUE), 4),
  rho_dM_dE = round(cor(best_reg_dMeth, dExpr_DAC, method = "spearman", use = "complete.obs"), 3),
  pct_Q1 = round(100 * mean(quadrant == "Q1_Cis_Demeth_Activated"), 1)
), by = coupling_class]
print(c_strat)

# Plot Fig 2B: Four-Quadrant Scatter (DAC vs AraC) + Variance Decomposition Bar
p_a <- ggplot(ok_w, aes(x = best_reg_dMeth, y = dExpr_DAC, color = quadrant)) +
  geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = -0.05, linetype = "dashed", color = "grey60") +
  geom_point(alpha = 0.7, size = 1.8) +
  ggrepel::geom_text_repel(
    data = rbind(ok_w[quadrant == "Q1_Cis_Demeth_Activated"][order(-dExpr_DAC)][1:8],
                 ok_w[quadrant == "Q4_Demeth_Downregulated"][order(dExpr_DAC)][1:6],
                 ok_w[quadrant == "Q3_Meth_Independent_Remodel"][order(-abs(dExpr_DAC))][1:6]),
    aes(label = gene), size = 2.6, max.overlaps = 20, show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Q1_Cis_Demeth_Activated" = "#D62728",
    "Q2_Demeth_Silent_Poised" = "#1F77B4",
    "Q3_Meth_Independent_Remodel" = "#FF7F0E",
    "Q4_Demeth_Downregulated" = "#9467BD",
    "Unchanged" = "grey80"
  )) +
  theme_classic(base_size = 10.5) +
  labs(title = "A. Primary AML Paired Delta-Methylation vs Delta-Expression (DAC vs Mock)",
       subtitle = sprintf("GSE40442 + GSE40870 (n=%d paired AML patients, %d Core Prognostic Genes)", length(pts_dac), nrow(ok_w)),
       x = "Strongest Regulatory Compartment Delta-Beta (DAC - Mock)", y = "Delta Expression log2FC (DAC - Mock)", color = NULL)

p_b <- ggplot(r2_tab[c(1, 3, 4, 5)], aes(x = reorder(Model, R2), y = R2 * 100, fill = Model)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", R2 * 100)), hjust = -0.15, size = 3.3) +
  coord_flip(ylim = c(0, max(r2_tab$R2 * 100) * 1.25)) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic(base_size = 10.5) +
  labs(title = "B. Variance Explained (R²) of DAC-Induced Transcriptional Shifts",
       x = NULL, y = "Variance Explained R² (%)")

p_2b <- p_a / p_b + plot_layout(heights = c(1.5, 0.85))
ggsave(file.path(FIG_DIR, "Fig2B_GSE40442_GSE40870_DAC_vs_AraC_Attribution.pdf"), p_2b, width = 9.5, height = 8.5)
ggsave(file.path(FIG_DIR, "Fig2B_GSE40442_GSE40870_DAC_vs_AraC_Attribution.png"), p_2b, width = 9.5, height = 8.5, dpi = 300)

cat("\nDONE Aim 2 Paired GSE40442 + GSE40870 Analysis!\n")
