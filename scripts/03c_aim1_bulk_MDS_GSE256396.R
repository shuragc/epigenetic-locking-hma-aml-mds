#!/usr/bin/env Rscript
# Aim 1 Bulk External Validation in Primary MDS CD34+ HSPCs (GSE256396 SuperSeries)
# Paired EPIC DNA Methylation (GSE256394, n=182) + RNA-seq (GSE220518, n=192)
# Plus 10 curated driver mutations (TET2, DNMT3A, IDH1/2, ASXL1, EZH2, RUNX1, SF3B1, SRSF2, U2AF1)
# and clinical MDS -> AML progression status (MDS vs MDSp)!

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
})

REPO     <- "D:/onedrive/03-仓储/09_大件"
RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
RES_SC   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_MDS_GSE256396"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim1_bulk"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading HGNC Harmonizer, 450K/EPIC Shared Probe Map & TCGA-LAML Benchmark ===\n")
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"),
              select = c("symbol", "prev_symbol", "status"))
hgnc_app <- hgnc[status == "Approved" & !is.na(symbol) & symbol != ""]
approved_set <- unique(hgnc_app$symbol)
prev_dt <- hgnc_app[!is.na(prev_symbol) & prev_symbol != "",
                    .(prev = trimws(unlist(strsplit(gsub('"', '', prev_symbol), "\\|")))), by = symbol]
prev_dt <- prev_dt[!prev %in% approved_set]
prev_uniq <- prev_dt[, if (uniqueN(symbol) == 1) .(symbol = symbol[1]), by = prev]
prev_map <- setNames(prev_uniq$symbol, prev_uniq$prev)
harm <- function(x) ifelse(x %in% approved_set, x, ifelse(x %in% names(prev_map), prev_map[x], x))

pmap <- fread(file.path(RES_AIM1, "450K_probe_to_gene_compartment_map.tsv.gz"))
panel <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
tcga_tax <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
tcga_comp <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"))
panel <- merge(panel, tcga_tax[, .(gene, tcga_coupling_class = coupling_class,
                                   tcga_best_neg_rho = best_neg_reg_rho, HR_RE, direction)],
               by = "gene", all.x = TRUE)
eval_genes <- unique(panel$gene)
pmap <- pmap[gene %in% eval_genes]
target_probes <- unique(pmap$probe)

cat("=== [2] Extracting & Normalizing GSE220518 MDS CD34+ RNA-seq + Mutation Metadata ===\n")
tmp_ext <- file.path(OUT_DIR, "_gse220518_tmp")
dir.create(tmp_ext, recursive = TRUE, showWarnings = FALSE)
untar(file.path(REPO, "GSE220518/测序数据/GSE220518_count_MDS.tar.gz"), exdir = tmp_ext)

cnt_dt <- fread(file.path(tmp_ext, "count_MDS.txt"))
meta_mds <- fread(file.path(tmp_ext, "meta_MDS.txt"))
cat(sprintf("GSE220518 counts: %d rows x %d cols; meta_MDS: %d patients\n", nrow(cnt_dt), ncol(cnt_dt), nrow(meta_mds)))

# Map gene_name -> HGNC & collapse duplicates by sum
upn_cols <- setdiff(names(cnt_dt), c("gene_id", "gene_name"))
cnt_dt[, sym := harm(gene_name)]
cnt_g <- cnt_dt[!is.na(sym) & sym != "", lapply(.SD, sum, na.rm = TRUE), by = sym, .SDcols = upn_cols]
cnt_mat <- as.matrix(cnt_g[, -1, with = FALSE])
rownames(cnt_mat) <- cnt_g$sym
dge <- DGEList(counts = cnt_mat)
dge <- calcNormFactors(dge)
expr_mds <- cpm(dge, log = TRUE, prior.count = 1)
rm(cnt_dt, cnt_g, cnt_mat, dge); gc()

cat("=== [3] Parsing GSE256394 MDS CD34+ EPIC Methylation (BMIQ) ===\n")
# Parse GSE256394 series_matrix for batch / gender / progression metadata
sm_m <- file.path(REPO, "GSE256394/非测序数据/GSE256394_series_matrix.txt.gz")
con <- gzfile(sm_m, "rt")
hdr <- character()
while (TRUE) {
  ln <- readLines(con, n = 1, warn = FALSE)
  if (length(ln) == 0 || grepl("^!series_matrix_table_begin", ln)) break
  hdr <- c(hdr, ln)
}
close(con)
get_f <- function(pref) {
  h <- hdr[startsWith(hdr, pref)]
  if (!length(h)) return(NULL)
  lapply(h, function(x) gsub('^"|"$', "", strsplit(x, "\t", fixed = TRUE)[[1]][-1]))
}
m_gsm <- get_f("!Sample_geo_accession")[[1]]
m_title <- get_f("!Sample_title")[[1]]
m_ch <- get_f("!Sample_characteristics_ch1")
ext_ch <- function(pat) sapply(seq_along(m_gsm), function(i) {
  v <- sapply(m_ch, function(x) x[i])
  h <- v[grepl(pat, v, ignore.case = TRUE)]
  if (!length(h)) NA_character_ else trimws(sub("^[^:]+:\\s*", "", h[1]))
})
meta_meth <- data.table(
  gsm_meth = m_gsm,
  title_meth = m_title,
  UPN = sub("_.*$", "", m_title),
  progression_sm = ext_ch("^progression:"),
  mdsdiag = ext_ch("^mdsdiag:"),
  gender = ext_ch("^gender:"),
  methyl_batch = ext_ch("^methyl batch:")
)

# Read BMIQ matrix, filtering to target_probes immediately
bmiq_path <- file.path(REPO, "GSE256394/测序数据/GSE256394_BMIQ_all.tsv.gz")
cat("Reading GSE256394_BMIQ_all.tsv.gz (1.07 GB)...\n")
bmiq <- fread(bmiq_path, data.table = TRUE)
probe_col <- names(bmiq)[1]
setnames(bmiq, probe_col, "probe")
bmiq <- bmiq[probe %in% target_probes]
cat(sprintf("Matched %d / %d shared 450K-EPIC target probes in GSE256394!\n", nrow(bmiq), length(target_probes)))

# Standardize column names to UPN IDs (headers in BMIQ_all are bare integers like "2", "3", ...)
m_cols <- setdiff(names(bmiq), "probe")
m_clean <- gsub('^"|"$', "", m_cols)
m_upns <- ifelse(grepl("^UPN", m_clean, ignore.case = TRUE), sub("_.*$", "", m_clean), paste0("UPN", m_clean))
# Handle possible duplicate UPNs by keeping first
keep_mc <- !duplicated(m_upns)
m_cols <- m_cols[keep_mc]; m_upns <- m_upns[keep_mc]
meth_mat <- as.matrix(bmiq[, ..m_cols])
storage.mode(meth_mat) <- "numeric"
rownames(meth_mat) <- bmiq$probe
colnames(meth_mat) <- m_upns
rm(bmiq); gc()

# Exact 1-to-1 UPN pairing across EPIC Methylation & RNA-seq
paired_upns <- intersect(colnames(meth_mat), colnames(expr_mds))
cat(sprintf("EXACT 1-to-1 paired primary MDS CD34+ patients (EPIC ∩ RNA-seq): n = %d\n", length(paired_upns)))
meth_mat <- meth_mat[, paired_upns, drop = FALSE]
expr_mds <- expr_mds[, paired_upns, drop = FALSE]

# Merge clinical + driver mutation metadata
clin <- data.table(UPN = paired_upns)
clin <- merge(clin, meta_mds, by = "UPN", all.x = TRUE, sort = FALSE)
clin <- merge(clin, meta_meth[!duplicated(UPN)], by = "UPN", all.x = TRUE, sort = FALSE)
clin <- clin[match(paired_upns, UPN)]
clin[, progression := ifelse(!is.na(MDSProgression), MDSProgression, progression_sm)]

# Define Clean Epigenetic Driver Polarity Groups (mirroring TCGA-LAML 03b!)
clin[, is_DNMT3A := DNMT3A == "MUT"]
clin[, is_TET2_IDH := TET2 == "MUT" | IDH1 == "MUT" | IDH2 == "MUT"]
clin[, is_PRC2_ASXL1 := EZH2 == "MUT" | ASXL1 == "MUT"]
clin[, is_SF3B1 := SF3B1 == "MUT"]
clin[, is_SRSF2 := SRSF2 == "MUT"]
clin[, Epi_Group := fcase(
  is_DNMT3A & !is_TET2_IDH, "Hypo_Driver(DNMT3A_only)",
  is_TET2_IDH & !is_DNMT3A, "Hyper_Driver(TET2/IDH)",
  !is_DNMT3A & !is_TET2_IDH, "Epigenetic_WT",
  is_DNMT3A & is_TET2_IDH, "Dual_DNMT3A_TET2IDH",
  default = NA_character_
)]
cat("\nMDS Clinical Progression Breakdown:\n"); print(table(clin$progression, useNA = "ifany"))
cat("MDS Epigenetic Driver Polarity Breakdown:\n"); print(table(clin$Epi_Group, useNA = "ifany"))
cat("MDS Splicing & Chromatin Drivers: SF3B1=", sum(clin$is_SF3B1, na.rm=TRUE),
    ", SRSF2=", sum(clin$is_SRSF2, na.rm=TRUE),
    ", ASXL1=", sum(clin$ASXL1=="MUT", na.rm=TRUE),
    ", EZH2=", sum(clin$EZH2=="MUT", na.rm=TRUE), "\n", sep="")
fwrite(clin, file.path(OUT_DIR, "GSE256396_MDS_paired_clinical_mutations.tsv"), sep = "\t")

# Bimodality coefficient helper
calc_bc <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 20 || sd(x) < 1e-5) return(NA_real_)
  m <- mean(x); s <- sd(x)
  g1 <- mean(((x - m) / s)^3)
  g2 <- mean(((x - m) / s)^4) - 3
  denom <- g2 + 3 * ((n - 1)^2) / ((n - 2) * (n - 3))
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  (g1^2 + 1) / denom
}

cat("\n=== [4] Computing MDS Compartment-Specific Heterogeneity, Coupling, Driver Polarity & Progression ===\n")
comps <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")
mds_comp_list <- list()
drv_list <- list()
prog_list <- list()
comp_beta_mds <- list()

batch_vec <- factor(ifelse(is.na(clin$methyl_batch), "B0", clin$methyl_batch))

for (cp in comps) {
  sub_m <- unique(pmap[compartment == cp & probe %in% rownames(meth_mat), .(gene, probe)])
  g_list <- sort(unique(sub_m$gene))
  sp <- split(sub_m$probe, sub_m$gene)
  g_mat <- do.call(rbind, lapply(g_list, function(g) {
    pr <- sp[[g]]
    if (length(pr) == 1L) meth_mat[pr, , drop = FALSE] else matrix(colMeans(meth_mat[pr, , drop = FALSE], na.rm = TRUE), nrow = 1)
  }))
  rownames(g_mat) <- g_list
  colnames(g_mat) <- colnames(meth_mat)
  comp_beta_mds[[cp]] <- g_mat

  cg <- intersect(g_list, rownames(expr_mds))
  gm <- g_mat[cg, , drop = FALSE]
  ge <- expr_mds[cg, , drop = FALSE]
  ps <- panel[match(cg, gene)]

  # Batch-residualized coupling + raw coupling + heterogeneity
  mean_b <- rowMeans(gm, na.rm = TRUE)
  sd_b   <- apply(gm, 1, sd, na.rm = TRUE)
  iqr_b  <- apply(gm, 1, IQR, na.rm = TRUE)
  bc_b   <- apply(gm, 1, calc_bc)
  mean_e <- rowMeans(ge, na.rm = TRUE)
  sd_e   <- apply(ge, 1, sd, na.rm = TRUE)

  rho_raw <- rep(NA_real_, length(cg)); p_raw <- rep(NA_real_, length(cg))
  rho_adj <- rep(NA_real_, length(cg)); p_adj <- rep(NA_real_, length(cg))
  dM_prog <- rep(NA_real_, length(cg)); p_dM_prog <- rep(NA_real_, length(cg))
  dE_prog <- rep(NA_real_, length(cg)); p_dE_prog <- rep(NA_real_, length(cg))

  idx_mds  <- which(clin$progression == "MDS")
  idx_mdsp <- which(clin$progression == "MDSp")

  for (i in seq_along(cg)) {
    mv <- gm[i, ]; ev <- ge[i, ]
    ok <- is.finite(mv) & is.finite(ev)
    if (sum(ok) >= 30 && sd(mv[ok]) > 1e-4 && sd(ev[ok]) > 1e-4) {
      ct <- suppressWarnings(cor.test(mv[ok], ev[ok], method = "spearman"))
      rho_raw[i] <- as.numeric(ct$estimate); p_raw[i] <- ct$p.value
      # Adjust for methylation batch
      if (uniqueN(batch_vec[ok]) >= 2) {
        rm_v <- residuals(lm(mv[ok] ~ batch_vec[ok]))
        re_v <- residuals(lm(ev[ok] ~ batch_vec[ok]))
        ct2 <- suppressWarnings(cor.test(rm_v, re_v, method = "spearman"))
        rho_adj[i] <- as.numeric(ct2$estimate); p_adj[i] <- ct2$p.value
      } else {
        rho_adj[i] <- rho_raw[i]; p_adj[i] <- p_raw[i]
      }
    }
    if (length(idx_mds) >= 10 && length(idx_mdsp) >= 10) {
      dM_prog[i] <- mean(mv[idx_mdsp], na.rm = TRUE) - mean(mv[idx_mds], na.rm = TRUE)
      dE_prog[i] <- mean(ev[idx_mdsp], na.rm = TRUE) - mean(ev[idx_mds], na.rm = TRUE)
      p_dM_prog[i] <- suppressWarnings(wilcox.test(mv[idx_mdsp], mv[idx_mds])$p.value)
      p_dE_prog[i] <- suppressWarnings(wilcox.test(ev[idx_mdsp], ev[idx_mds])$p.value)
    }
  }

  mds_comp_list[[cp]] <- data.table(
    gene = cg, compartment = cp, group = ps$group,
    tcga_coupling_class = ps$tcga_coupling_class, HR_RE = ps$HR_RE,
    mean_beta = mean_b, sd_beta = sd_b, iqr_beta = iqr_b, bc_beta = bc_b,
    mean_expr = mean_e, sd_expr = sd_e,
    rho_raw = rho_raw, p_raw = p_raw, fdr_raw = p.adjust(p_raw, "BH"),
    rho_adj = rho_adj, p_adj = p_adj, fdr_adj = p.adjust(p_adj, "BH"),
    dMeth_MDSp_vs_MDS = dM_prog, p_dMeth_prog = p_dM_prog,
    dExpr_MDSp_vs_MDS = dE_prog, p_dExpr_prog = p_dE_prog
  )

  # Driver polarity mean beta & coupling slope
  for (eg in c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(TET2/IDH)")) {
    ix <- which(clin$Epi_Group == eg)
    if (length(ix) >= 8) {
      mb <- rowMeans(gm[, ix, drop = FALSE], na.rm = TRUE)
      rh <- sapply(seq_along(cg), function(i) {
        v1 <- gm[i, ix]; v2 <- ge[i, ix]; ok <- is.finite(v1) & is.finite(v2)
        if (sum(ok) >= 8 && sd(v1[ok]) > 1e-4 && sd(v2[ok]) > 1e-4) suppressWarnings(cor(v1[ok], v2[ok], method = "spearman")) else NA_real_
      })
      drv_list[[paste0(cp, "_", eg)]] <- data.table(
        gene = cg, compartment = cp, group = ps$group, epi_group = eg, n_pts = length(ix),
        mean_beta = mb, rho_within = rh
      )
    }
  }
}

mds_comp <- rbindlist(mds_comp_list)
drv_dt <- rbindlist(drv_list)

# 4-Class Coupling Taxonomy in MDS (same rules as TCGA-LAML!)
reg_m <- mds_comp[compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer")]
gb_m  <- mds_comp[compartment == "Gene_Body", .(gene, gb_rho_adj = rho_adj, gb_fdr_adj = fdr_adj)]
reg_best <- reg_m[order(rho_adj), .SD[1], by = gene]
mds_tax <- merge(reg_best[, .(gene, group, tcga_coupling_class, best_neg_comp = compartment,
                              mds_best_neg_rho = rho_adj, mds_best_neg_fdr = fdr_adj)],
                 gb_m, by = "gene", all.x = TRUE)
mds_tax[, mds_coupling_class := fcase(
  !is.na(mds_best_neg_rho) & mds_best_neg_rho <= -0.25 & mds_best_neg_fdr < 0.05 & !is.na(gb_rho_adj) & gb_rho_adj >= 0.25 & gb_fdr_adj < 0.05, "Dual_Opposing_Coupled",
  !is.na(mds_best_neg_rho) & mds_best_neg_rho <= -0.25 & mds_best_neg_fdr < 0.05, "Classic_Negative_Coupled",
  !is.na(gb_rho_adj) & gb_rho_adj >= 0.25 & gb_fdr_adj < 0.05, "GeneBody_Positive_Coupled",
  default = "Epigenetically_Uncoupled"
)]

saveRDS(comp_beta_mds, file.path(OUT_DIR, "GSE256394_MDS_gene_compartment_beta_matrices.rds"))
fwrite(mds_comp, file.path(OUT_DIR, "GSE256396_MDS_Aim1_gene_compartment_coupling.tsv.gz"), sep = "\t")
fwrite(mds_tax, file.path(OUT_DIR, "GSE256396_MDS_Aim1_coupling_taxonomy.tsv"), sep = "\t")
fwrite(drv_dt, file.path(OUT_DIR, "GSE256396_MDS_driver_stratified_coupling.tsv.gz"), sep = "\t")

cat("\n=== [5] SUMMARY: Primary MDS CD34+ External Validation of Aim 1 ===\n")
het_sum <- mds_comp[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n = .N,
  med_beta = round(median(mean_beta, na.rm = TRUE), 4),
  med_SD   = round(median(sd_beta, na.rm = TRUE), 4),
  pct_bimodal = round(100 * mean(bc_beta > 0.555, na.rm = TRUE), 1),
  med_rho_adj = round(median(rho_adj, na.rm = TRUE), 3),
  pct_sig_neg = round(100 * mean(rho_adj <= -0.25 & fdr_adj < 0.05, na.rm = TRUE), 1)
), by = .(compartment, group)]
print(het_sum)
fwrite(het_sum, file.path(OUT_DIR, "MDS_Aim1_heterogeneity_summary.tsv"), sep = "\t")

for (cp in comps) {
  a <- mds_comp[compartment == cp & group == "Core_Adverse", sd_beta]
  b <- mds_comp[compartment == cp & group == "Matched_Background", sd_beta]
  f <- mds_comp[compartment == cp & group == "Core_Favorable", sd_beta]
  cat(sprintf("  MDS SD %-15s: Adv=%.4f vs BG=%.4f (p=%.2e) | vs Fav=%.4f (p=%.2e)\n",
              cp, median(a, na.rm=TRUE), median(b, na.rm=TRUE), wilcox.test(a, b)$p.value,
              median(f, na.rm=TRUE), wilcox.test(a, f)$p.value))
}

cat("\n--- MDS 4-Class Coupling Taxonomy ---\n")
t_mds <- mds_tax[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .N, by = .(group, mds_coupling_class)]
t_mds[, pct := round(100 * N / sum(N), 1), by = group]
print(dcast(t_mds, group ~ mds_coupling_class, value.var = "pct", fill = 0))

cat("\n--- Cross-Disease Concordance: MDS CD34+ (GSE256396) vs Adult AML (TCGA-LAML) ---\n")
cmp_aml_mds <- merge(
  mds_comp[, .(gene, compartment, group, mds_sd = sd_beta, mds_rho = rho_adj)],
  tcga_comp[, .(gene, compartment, aml_sd = meth_sd, aml_rho = rho_adj)],
  by = c("gene", "compartment")
)
for (cp in comps) {
  sub <- cmp_aml_mds[compartment == cp & group %in% c("Core_Adverse", "Core_Favorable")]
  r_sd  <- suppressWarnings(cor(sub$aml_sd, sub$mds_sd, method = "spearman", use = "complete.obs"))
  r_rho <- suppressWarnings(cor(sub$aml_rho, sub$mds_rho, method = "spearman", use = "complete.obs"))
  p_rho <- suppressWarnings(cor.test(sub$aml_rho, sub$mds_rho, method = "spearman")$p.value)
  cat(sprintf("  AML vs MDS %-15s (n=%d Core Prog): SD rho = %+.3f | Coupling rho = %+.3f (p = %.2e)\n",
              cp, nrow(sub), r_sd, r_rho, p_rho))
}

cat("\n--- MDS Progression (MDSp n=23 vs Stable MDS n=104): DNAm SD Escalation ---\n")
idx_mds_s <- which(clin$progression == "MDS")
idx_mdsp_s <- which(clin$progression == "MDSp")
for (cp in comps) {
  gm <- comp_beta_mds[[cp]]
  cg <- intersect(rownames(gm), panel[group == "Core_Adverse", gene])
  sd_s <- apply(gm[cg, idx_mds_s, drop = FALSE], 1, sd, na.rm = TRUE)
  sd_p <- apply(gm[cg, idx_mdsp_s, drop = FALSE], 1, sd, na.rm = TRUE)
  pv <- suppressWarnings(wilcox.test(sd_p, sd_s, paired = TRUE)$p.value)
  cat(sprintf("  Core_Adverse %-15s: Stable MDS SD=%.4f -> Progressing MDSp SD=%.4f (paired Wilcoxon p=%.2e)\n",
              cp, median(sd_s, na.rm=TRUE), median(sd_p, na.rm=TRUE), pv))
}

cat("\n--- MDS Opposing Epigenetic Driver Polarity (DNMT3A_only vs WT vs TET2/IDH) ---\n")
drv_sum <- drv_dt[group %in% c("Core_Adverse", "Core_Favorable"), .(
  med_beta = round(median(mean_beta, na.rm = TRUE), 4),
  med_rho  = round(median(rho_within, na.rm = TRUE), 3)
), by = .(group, compartment, epi_group)]
print(dcast(drv_sum, group + compartment ~ epi_group, value.var = "med_beta"))

cat("\n--- MDS Progression (MDSp -> AML vs Stable MDS): Methylation vs Expression Coupling ---\n")
for (cp in comps) {
  sub <- mds_comp[compartment == cp & group == "Core_Adverse"]
  ct <- suppressWarnings(cor.test(sub$dMeth_MDSp_vs_MDS, sub$dExpr_MDSp_vs_MDS, method = "spearman"))
  cat(sprintf("  MDSp vs MDS (Core_Adverse) %-15s: med_dM=%+.4f, med_dE=%+.3f, rho=%+.3f (p=%.2e)\n",
              cp, median(sub$dMeth_MDSp_vs_MDS, na.rm=TRUE), median(sub$dExpr_MDSp_vs_MDS, na.rm=TRUE),
              as.numeric(ct$estimate), ct$p.value))
}

cat("\n=== [6] Generating Fig1F (MDS CD34+ External Validation & Cross-Disease Concordance) ===\n")
p1 <- ggplot(mds_comp[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")],
             aes(x = compartment, y = sd_beta, fill = group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.78), width = 0.68) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  coord_cartesian(ylim = c(0, 0.28)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 22, hjust = 1), legend.position = "top") +
  labs(title = sprintf("A. Primary MDS CD34+ DNAm Heterogeneity (GSE256396, n=%d Paired)", length(paired_upns)),
       x = NULL, y = "Between-Patient Methylation SD (Beta)", fill = NULL)

sub_utr <- cmp_aml_mds[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable")]
r_utr <- cor(sub_utr$aml_rho, sub_utr$mds_rho, method = "spearman", use = "complete.obs")
top_c <- sub_utr[aml_rho < -0.55 & mds_rho < -0.50][order(aml_rho + mds_rho)][1:min(12, .N)]
p2 <- ggplot(sub_utr, aes(x = aml_rho, y = mds_rho, color = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  ggrepel::geom_text_repel(data = top_c, aes(label = gene), size = 2.8, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = sprintf("B. Conserved Cis Coupling: AML (TCGA) vs MDS CD34+ (UTR5_1stExon, rho = %.3f)", r_utr),
       x = "TCGA-LAML Adjusted Cis Coupling (Spearman rho)",
       y = "GSE256396 MDS CD34+ Cis Coupling (Spearman rho)", color = NULL)

drv_plot <- drv_dt[group == "Core_Adverse" & compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")]
drv_plot[, epi_group := factor(epi_group, levels = c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(TET2/IDH)"))]
p3 <- ggplot(drv_plot, aes(x = compartment, y = mean_beta, fill = epi_group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.78), width = 0.68) +
  scale_fill_manual(values = c("Hypo_Driver(DNMT3A_only)" = "#1F77B4", "Epigenetic_WT" = "grey75", "Hyper_Driver(TET2/IDH)" = "#D62728")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "top") +
  labs(title = "C. Replicated Opposing Epigenetic Driver Polarity in MDS CD34+ (Core Adverse)",
       x = NULL, y = "Mean Methylation Beta", fill = NULL)

p_comb <- (p1 + p2) / p3 + plot_layout(heights = c(1.05, 1))
ggsave(file.path(FIG_DIR, "Fig1F_MDS_CD34_External_Validation_and_Progression.pdf"), p_comb, width = 13.5, height = 9.0)
ggsave(file.path(FIG_DIR, "Fig1F_MDS_CD34_External_Validation_and_Progression.png"), p_comb, width = 13.5, height = 9.0, dpi = 300)

unlink(tmp_ext, recursive = TRUE)
cat("\nDONE 03c Primary MDS CD34+ External Validation!\n")
