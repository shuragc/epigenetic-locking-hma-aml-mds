#!/usr/bin/env Rscript
# Aim 3 Crown Jewel: Sorted Normal Hematopoiesis (HSC->MPP->LMPP->CMP->GMP->MEP)
# vs Sorted AML Hierarchy (LSC->LPC->Blast)
# Exact Matched 450K Methylome (GSE63409, n=74) + Transcriptome (GSE63270, n=104)
# Includes:
#   - 30 Normal BM 450K (5 donors x 6 FACS stages) + 42 Normal BM Expr (7 donors x 6 FACS stages)
#   - 44 AML 450K (15 pts x LSC/LPC/Blast) + 62 AML Expr (21 pts x LSC/LPC/Blast)
#   - 41 EXACT 1-to-1 patient+stage paired AML samples (14 AML pts x LSC/LPC/Blast)!
#   - Tests:
#     (1) Stage-by-stage DNAm & Expr trajectories across 5 functional compartments
#     (2) Stage-by-stage Methylation-Expression coupling slope (Normal 6 stages vs AML 3 stages)
#     (3) Normal HSC->GMP/MEP dynamic remodeling vs AML intra-patient LSC->Blast epigenetic LOCKING!
#     (4) 4-Class Pathological Rewiring Taxonomy (AML_LSC vs Normal_HSC & AML_Blast vs Normal_GMP)
#     (5) Functional PRC2/EZH2 (GSE248296) & GO BP mechanistic enrichment of rewiring classes!

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

REPO     <- "D:/onedrive/03-仓储/09_大件"
RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
RES_SC   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
RES_AIM3 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim3_hierarchy"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim3"
dir.create(RES_AIM3, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading 450K Probe Map, Gene Panel & GSE63270 Expression ===\n")
pmap <- fread(file.path(RES_AIM1, "450K_probe_to_gene_compartment_map.tsv.gz"))
panel <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
tax <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
panel <- merge(panel, tax[, .(gene, coupling_class, best_neg_reg_rho, HR_RE, direction)], by = "gene", all.x = TRUE)
eval_genes <- unique(panel$gene)
pmap <- pmap[gene %in% eval_genes]
target_probes <- unique(pmap$probe)
cat(sprintf("Target 450K probes covering %d genes: %d probes\n", length(unique(pmap$gene)), length(target_probes)))

gse632 <- readRDS(file.path(RES_AIM3, "GSE63270_processed_expr_and_meta.rds"))
expr_mat <- gse632$expr
meta_e <- as.data.table(gse632$meta)
# Harmonize stage names in meta_e
meta_e[, donor := sub(" .*$", "", title)]
meta_e[, stage := fcase(
  grepl("L MPP|LMPP", title, ignore.case = TRUE), "Normal_LMPP",
  grepl("^BM", donor) & grepl("\\bHSC\\b", title), "Normal_HSC",
  grepl("^BM", donor) & grepl("\\bMPP\\b", title), "Normal_MPP",
  grepl("^BM", donor) & grepl("\\bCMP\\b", title), "Normal_CMP",
  grepl("^BM", donor) & grepl("\\bGMP\\b", title), "Normal_GMP",
  grepl("^BM", donor) & grepl("\\bMEP\\b", title), "Normal_MEP",
  grepl("^SU", donor) & grepl("\\bLSC\\b", title), "AML_LSC",
  grepl("^SU", donor) & grepl("\\bLPC\\b", title), "AML_LPC",
  grepl("^SU", donor) & grepl("\\bBlast\\b", title, ignore.case = TRUE), "AML_Blast",
  default = "Other"
)]
meta_e[, disease := ifelse(grepl("^Normal_", stage), "Normal", "AML")]
meta_e[, pair_key := paste0(donor, "__", stage)]
cat("GSE63270 parsed stages (n=", nrow(meta_e), "):\n", sep = "")
print(table(meta_e$stage))

cat("\n=== [2] Parsing GSE63409 450K Methylation Matrix ===\n")
sm_path <- file.path(REPO, "GSE63409/测序数据/GSE63409_series_matrix.txt.gz")
con <- gzfile(sm_path, "rt")
hdr_lines <- character()
skip_n <- 0L
while (TRUE) {
  ln <- readLines(con, n = 1, warn = FALSE)
  if (length(ln) == 0) break
  skip_n <- skip_n + 1L
  hdr_lines <- c(hdr_lines, ln)
  if (grepl("^!series_matrix_table_begin", ln)) break
}
close(con)

get_field <- function(prefix) {
  hits <- hdr_lines[startsWith(hdr_lines, prefix)]
  if (length(hits) == 0) return(NULL)
  lapply(hits, function(h) {
    v <- strsplit(h, "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", v)
  })
}

gsms <- get_field("!Sample_geo_accession")[[1]]
titles <- get_field("!Sample_title")[[1]]
ch_list <- get_field("!Sample_characteristics_ch1")

extract_ch <- function(key_pat) {
  sapply(seq_along(gsms), function(i) {
    vals <- sapply(ch_list, function(x) x[i])
    hit <- vals[grepl(key_pat, vals, ignore.case = TRUE)]
    if (length(hit) == 0) return(NA_character_)
    trimws(sub("^[^:]+:\\s*", "", hit[1]))
  })
}

meta_m <- data.table(
  gsm = gsms,
  title = titles,
  donor = extract_ch("^subject id:"),
  status = extract_ch("^subject status:"),
  gender = extract_ch("^gender:"),
  xenograft_pheno = extract_ch("^phenotype:")
)
meta_m[, stage := fcase(
  tolower(status) == "normal" & grepl("L-MPP", title), "Normal_LMPP",
  tolower(status) == "normal" & grepl("\\bHSC\\b", title), "Normal_HSC",
  tolower(status) == "normal" & grepl("\\bMPP\\b", title), "Normal_MPP",
  tolower(status) == "normal" & grepl("\\bCMP\\b", title), "Normal_CMP",
  tolower(status) == "normal" & grepl("\\bGMP\\b", title), "Normal_GMP",
  tolower(status) == "normal" & grepl("\\bMEP\\b", title), "Normal_MEP",
  tolower(status) == "aml" & grepl("CD34\\+38-", title), "AML_LSC",
  tolower(status) == "aml" & grepl("CD34\\+38\\+", title), "AML_LPC",
  tolower(status) == "aml" & grepl("CD34-", title), "AML_Blast",
  default = "Other"
)]
meta_m[, disease := ifelse(grepl("^Normal_", stage), "Normal", "AML")]
meta_m[, pair_key := paste0(donor, "__", stage)]
cat("GSE63409 parsed stages (n=", nrow(meta_m), "):\n", sep = "")
print(table(meta_m$stage))

# Read 450K matrix (filter immediately to target_probes)
dt_m <- fread(sm_path, skip = skip_n, sep = "\t", header = TRUE, data.table = TRUE)
dt_m <- dt_m[!grepl("^!", ID_REF)]
dt_m[, ID_REF := gsub('^"|"$', "", ID_REF)]
dt_m <- dt_m[ID_REF %in% target_probes]
setnames(dt_m, gsub('^"|"$', "", names(dt_m)))
probe_ids <- dt_m$ID_REF
meth_mat <- as.matrix(dt_m[, -1, with = FALSE])
storage.mode(meth_mat) <- "numeric"
rownames(meth_mat) <- probe_ids
rm(dt_m); gc()

# Align columns to meta_m$gsm
common_m <- intersect(meta_m$gsm, colnames(meth_mat))
meta_m <- meta_m[match(common_m, gsm)]
meth_mat <- meth_mat[, common_m, drop = FALSE]

# Exact 1-to-1 paired AML samples (donor + stage)
paired_keys <- intersect(meta_m$pair_key, meta_e$pair_key)
cat(sprintf("\nExact 1-to-1 (donor, stage) paired samples (GSE63409 ∩ GSE63270): n = %d\n", length(paired_keys)))
m_pair_idx <- match(paired_keys, meta_m$pair_key)
e_pair_idx <- match(paired_keys, meta_e$pair_key)
meta_pair <- data.table(
  pair_key = paired_keys,
  donor = meta_m$donor[m_pair_idx],
  stage = meta_m$stage[m_pair_idx],
  gsm_meth = meta_m$gsm[m_pair_idx],
  gsm_expr = meta_e$gsm[e_pair_idx],
  xenograft_pheno = meta_m$xenograft_pheno[m_pair_idx]
)
print(table(meta_pair$stage))
fwrite(meta_m, file.path(RES_AIM3, "GSE63409_sample_metadata.tsv"), sep = "\t")
fwrite(meta_pair, file.path(RES_AIM3, "GSE63409_GSE63270_exact_paired41_AML.tsv"), sep = "\t")

# Aggregate 450K probes to gene x compartment beta matrices
comps <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")
stages_all <- c("Normal_HSC", "Normal_MPP", "Normal_LMPP", "Normal_CMP", "Normal_GMP", "Normal_MEP",
                "AML_LSC", "AML_LPC", "AML_Blast")
normal_stages <- stages_all[1:6]
aml_stages <- stages_all[7:9]

cat("\n=== [3] Computing Compartment Gene Methylation Matrices, Trajectories & Rewiring ===\n")
comp_beta_list <- list()
stage_long_list <- list()
stage_coup_list <- list()
gene_rewire_list <- list()
intra_lock_list <- list()

for (cp in comps) {
  sub_map <- unique(pmap[compartment == cp & probe %in% rownames(meth_mat), .(gene, probe)])
  g_list <- sort(unique(sub_map$gene))
  cat(sprintf("  Processing %-16s (%d genes, %d probes)...\n", cp, length(g_list), nrow(sub_map)))
  # Fast matrix aggregation by gene
  sp <- split(sub_map$probe, sub_map$gene)
  g_mat <- do.call(rbind, lapply(g_list, function(g) {
    pr <- sp[[g]]
    if (length(pr) == 1L) meth_mat[pr, , drop = FALSE] else matrix(colMeans(meth_mat[pr, , drop = FALSE], na.rm = TRUE), nrow = 1)
  }))
  rownames(g_mat) <- g_list
  colnames(g_mat) <- colnames(meth_mat)
  comp_beta_list[[cp]] <- g_mat

  common_g <- intersect(g_list, rownames(expr_mat))
  g_m <- g_mat[common_g, , drop = FALSE]
  g_e <- expr_mat[common_g, , drop = FALSE]

  # (A) Stage means & within-stage SD across all 9 stages
  m_st_mean <- sapply(stages_all, function(st) rowMeans(g_m[, meta_m$stage == st, drop = FALSE], na.rm = TRUE))
  m_st_sd   <- sapply(stages_all, function(st) apply(g_m[, meta_m$stage == st, drop = FALSE], 1, sd, na.rm = TRUE))
  e_st_mean <- sapply(stages_all, function(st) rowMeans(g_e[, meta_e$stage == st, drop = FALSE], na.rm = TRUE))
  e_st_sd   <- sapply(stages_all, function(st) apply(g_e[, meta_e$stage == st, drop = FALSE], 1, sd, na.rm = TRUE))

  for (st in stages_all) {
    dt_st <- data.table(
      gene = common_g, compartment = cp, stage = st,
      disease = ifelse(grepl("^Normal_", st), "Normal", "AML"),
      mean_meth = m_st_mean[, st], sd_meth = m_st_sd[, st],
      mean_expr = e_st_mean[, st], sd_expr = e_st_sd[, st]
    )
    stage_long_list[[paste0(cp, "_", st)]] <- dt_st
  }

  # (B) Stage-by-stage across-gene coupling (Normal 6 stages vs AML 3 stages)
  p_sub <- panel[match(common_g, gene)]
  for (st in stages_all) {
    for (glab in c("All_Core_Prognostic", "Core_Adverse", "Core_Favorable", "Matched_Background")) {
      idx_g <- if (glab == "All_Core_Prognostic") which(p_sub$group %in% c("Core_Adverse", "Core_Favorable")) else which(p_sub$group == glab)
      mv <- m_st_mean[idx_g, st]; ev <- e_st_mean[idx_g, st]
      ok <- is.finite(mv) & is.finite(ev)
      if (sum(ok) >= 20) {
        ct <- suppressWarnings(cor.test(mv[ok], ev[ok], method = "spearman"))
        stage_coup_list[[paste(cp, st, glab, sep = "_")]] <- data.table(
          compartment = cp, stage = st, disease = ifelse(grepl("^Normal_", st), "Normal", "AML"),
          group = glab, n_genes = sum(ok),
          med_meth = median(mv[ok]), med_sd_meth = median(m_st_sd[idx_g, st][ok], na.rm = TRUE),
          med_expr = median(ev[ok]),
          spearman_rho = as.numeric(ct$estimate), p_value = ct$p.value
        )
      }
    }
  }

  # (C) Per-gene Normal differentiation remodeling vs AML intra-patient LSC->Blast locking & rewiring!
  # Normal differentiation range across HSC..MEP (and donor-paired HSC->GMP & HSC->MEP delta!)
  norm_donors <- unique(meta_m[disease == "Normal", donor])
  aml_donors_full <- intersect(
    meta_m[stage == "AML_LSC", donor],
    meta_m[stage == "AML_Blast", donor]
  )
  # Per-gene Normal dynamic range (across 6 Normal stage means)
  norm_meth_range <- apply(m_st_mean[, normal_stages, drop = FALSE], 1, function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  norm_expr_range <- apply(e_st_mean[, normal_stages, drop = FALSE], 1, function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  aml_meth_range  <- apply(m_st_mean[, aml_stages, drop = FALSE], 1, function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  aml_expr_range  <- apply(e_st_mean[, aml_stages, drop = FALSE], 1, function(x) max(x, na.rm = TRUE) - min(x, na.rm = TRUE))

  # Within-donor absolute methylation shift: Normal |GMP - HSC| & |MEP - HSC| vs AML intra-patient |Blast - LSC|
  norm_hsc_gmp_abs <- rowMeans(abs(sapply(norm_donors, function(d) {
    i1 <- which(meta_m$donor == d & meta_m$stage == "Normal_HSC")
    i2 <- which(meta_m$donor == d & meta_m$stage == "Normal_GMP")
    if (length(i1) == 1 && length(i2) == 1) g_m[, i2] - g_m[, i1] else rep(NA_real_, nrow(g_m))
  })), na.rm = TRUE)
  norm_hsc_mep_abs <- rowMeans(abs(sapply(norm_donors, function(d) {
    i1 <- which(meta_m$donor == d & meta_m$stage == "Normal_HSC")
    i2 <- which(meta_m$donor == d & meta_m$stage == "Normal_MEP")
    if (length(i1) == 1 && length(i2) == 1) g_m[, i2] - g_m[, i1] else rep(NA_real_, nrow(g_m))
  })), na.rm = TRUE)
  aml_lsc_blast_abs <- rowMeans(abs(sapply(aml_donors_full, function(d) {
    i1 <- which(meta_m$donor == d & meta_m$stage == "AML_LSC")
    i2 <- which(meta_m$donor == d & meta_m$stage == "AML_Blast")
    if (length(i1) == 1 && length(i2) == 1) g_m[, i2] - g_m[, i1] else rep(NA_real_, nrow(g_m))
  })), na.rm = TRUE)

  # Same for expression: Normal |GMP - HSC| vs AML intra-patient |Blast - LSC|
  norm_e_donors <- unique(meta_e[disease == "Normal", donor])
  aml_e_donors  <- intersect(meta_e[stage == "AML_LSC", donor], meta_e[stage == "AML_Blast", donor])
  norm_e_hsc_gmp_abs <- rowMeans(abs(sapply(norm_e_donors, function(d) {
    i1 <- which(meta_e$donor == d & meta_e$stage == "Normal_HSC")
    i2 <- which(meta_e$donor == d & meta_e$stage == "Normal_GMP")
    if (length(i1) == 1 && length(i2) == 1) g_e[, i2] - g_e[, i1] else rep(NA_real_, nrow(g_e))
  })), na.rm = TRUE)
  aml_e_lsc_blast_abs <- rowMeans(abs(sapply(aml_e_donors, function(d) {
    i1 <- which(meta_e$donor == d & meta_e$stage == "AML_LSC")
    i2 <- which(meta_e$donor == d & meta_e$stage == "AML_Blast")
    if (length(i1) == 1 && length(i2) == 1) g_e[, i2] - g_e[, i1] else rep(NA_real_, nrow(g_e))
  })), na.rm = TRUE)

  # Cross-stage Spearman rho in Normal (across 6 Normal stages) vs Exact 41-sample paired AML Spearman rho!
  gm_p41 <- g_m[, meta_pair$gsm_meth, drop = FALSE]
  ge_p41 <- g_e[, meta_pair$gsm_expr, drop = FALSE]
  # Also patient-demeaned (within-patient LSC->LPC->Blast) correlation across the 41 paired samples!
  pts41 <- meta_pair$donor
  gm_p41_w <- gm_p41
  ge_p41_w <- ge_p41
  for (pt in unique(pts41)) {
    ix <- which(pts41 == pt)
    if (length(ix) >= 2) {
      gm_p41_w[, ix] <- gm_p41[, ix, drop = FALSE] - rowMeans(gm_p41[, ix, drop = FALSE], na.rm = TRUE)
      ge_p41_w[, ix] <- ge_p41[, ix, drop = FALSE] - rowMeans(ge_p41[, ix, drop = FALSE], na.rm = TRUE)
    }
  }

  # Between-patient SD in Normal_HSC vs AML_LSC, Normal_GMP vs AML_Blast
  sd_norm_all <- apply(g_m[, meta_m$disease == "Normal", drop = FALSE], 1, sd, na.rm = TRUE)
  sd_aml_all  <- apply(g_m[, meta_m$disease == "AML", drop = FALSE], 1, sd, na.rm = TRUE)
  sd_aml_between_pt <- apply(sapply(unique(meta_m[disease == "AML", donor]), function(d) {
    rowMeans(g_m[, meta_m$donor == d, drop = FALSE], na.rm = TRUE)
  }), 1, sd, na.rm = TRUE)

  # Exact AML vs Normal shifts at matched hierarchy anchors:
  #   1. Primitive root: AML_LSC vs Normal_HSC
  #   2. Committed myeloid: AML_Blast vs Normal_GMP
  dm_lsc_hsc   <- m_st_mean[, "AML_LSC"]   - m_st_mean[, "Normal_HSC"]
  de_lsc_hsc   <- e_st_mean[, "AML_LSC"]   - e_st_mean[, "Normal_HSC"]
  dm_blast_gmp <- m_st_mean[, "AML_Blast"] - m_st_mean[, "Normal_GMP"]
  de_blast_gmp <- e_st_mean[, "AML_Blast"] - e_st_mean[, "Normal_GMP"]

  # Per-gene Wilcoxon p-values for AML_LSC vs Normal_HSC
  idx_nhsc_m <- which(meta_m$stage == "Normal_HSC"); idx_alsc_m <- which(meta_m$stage == "AML_LSC")
  idx_nhsc_e <- which(meta_e$stage == "Normal_HSC"); idx_alsc_e <- which(meta_e$stage == "AML_LSC")

  rho_norm_6st <- rep(NA_real_, length(common_g))
  rho_aml_41   <- rep(NA_real_, length(common_g))
  p_aml_41     <- rep(NA_real_, length(common_g))
  rho_aml_within <- rep(NA_real_, length(common_g))
  p_dm_lsc_hsc <- rep(NA_real_, length(common_g))
  p_de_lsc_hsc <- rep(NA_real_, length(common_g))

  for (i in seq_along(common_g)) {
    mv6 <- m_st_mean[i, normal_stages]; ev6 <- e_st_mean[i, normal_stages]
    if (all(is.finite(mv6)) && all(is.finite(ev6)) && sd(mv6) > 1e-4 && sd(ev6) > 1e-4) {
      rho_norm_6st[i] <- suppressWarnings(cor(mv6, ev6, method = "spearman"))
    }
    mv41 <- gm_p41[i, ]; ev41 <- ge_p41[i, ]
    ok41 <- is.finite(mv41) & is.finite(ev41)
    if (sum(ok41) >= 20 && sd(mv41[ok41]) > 1e-4 && sd(ev41[ok41]) > 1e-4) {
      ct <- suppressWarnings(cor.test(mv41[ok41], ev41[ok41], method = "spearman"))
      rho_aml_41[i] <- as.numeric(ct$estimate); p_aml_41[i] <- ct$p.value
    }
    mvw <- gm_p41_w[i, ]; evw <- ge_p41_w[i, ]
    okw <- is.finite(mvw) & is.finite(evw)
    if (sum(okw) >= 20 && sd(mvw[okw]) > 1e-4 && sd(evw[okw]) > 1e-4) {
      rho_aml_within[i] <- suppressWarnings(cor(mvw[okw], evw[okw], method = "spearman"))
    }
    xm <- g_m[i, idx_alsc_m]; ym <- g_m[i, idx_nhsc_m]
    if (sum(is.finite(xm)) >= 3 && sum(is.finite(ym)) >= 3) p_dm_lsc_hsc[i] <- suppressWarnings(wilcox.test(xm, ym)$p.value)
    xe <- g_e[i, idx_alsc_e]; ye <- g_e[i, idx_nhsc_e]
    if (sum(is.finite(xe)) >= 3 && sum(is.finite(ye)) >= 3) p_de_lsc_hsc[i] <- suppressWarnings(wilcox.test(xe, ye)$p.value)
  }

  # 4-Class Pathological Rewiring Taxonomy (at AML_LSC vs Normal_HSC)
  rewire_cls <- fcase(
    dm_lsc_hsc <= -0.10 & de_lsc_hsc >= 0.50,  "Concordant_Hypo_Activation",
    dm_lsc_hsc >=  0.10 & de_lsc_hsc <= -0.50, "Concordant_Hyper_Silencing",
    abs(dm_lsc_hsc) >= 0.10 & abs(de_lsc_hsc) < 0.50, "Epigenetic_Decoupled_Shift",
    abs(dm_lsc_hsc) <  0.10 & abs(de_lsc_hsc) >= 0.50, "TF_Driven_Methyl_Static",
    dm_lsc_hsc >=  0.10 & de_lsc_hsc >= 0.50,  "Paradoxical_Hyper_Activation",
    dm_lsc_hsc <= -0.10 & de_lsc_hsc <= -0.50, "Paradoxical_Hypo_Repression",
    default = "Conserved_Static"
  )

  gene_rewire_list[[cp]] <- data.table(
    gene = common_g, compartment = cp,
    group = p_sub$group, coupling_class = p_sub$coupling_class,
    tcga_best_neg_rho = p_sub$best_neg_reg_rho, HR_RE = p_sub$HR_RE,
    norm_HSC_meth = m_st_mean[, "Normal_HSC"], norm_GMP_meth = m_st_mean[, "Normal_GMP"], norm_MEP_meth = m_st_mean[, "Normal_MEP"],
    aml_LSC_meth  = m_st_mean[, "AML_LSC"],    aml_LPC_meth  = m_st_mean[, "AML_LPC"],    aml_Blast_meth = m_st_mean[, "AML_Blast"],
    norm_HSC_expr = e_st_mean[, "Normal_HSC"], norm_GMP_expr = e_st_mean[, "Normal_GMP"],
    aml_LSC_expr  = e_st_mean[, "AML_LSC"],    aml_Blast_expr = e_st_mean[, "AML_Blast"],
    dMeth_LSC_vs_HSC = dm_lsc_hsc, p_dMeth_LSC_HSC = p_dm_lsc_hsc,
    dExpr_LSC_vs_HSC = de_lsc_hsc, p_dExpr_LSC_HSC = p_de_lsc_hsc,
    dMeth_Blast_vs_GMP = dm_blast_gmp, dExpr_Blast_vs_GMP = de_blast_gmp,
    norm_meth_range = norm_meth_range, aml_meth_range = aml_meth_range,
    norm_expr_range = norm_expr_range, aml_expr_range = aml_expr_range,
    abs_dMeth_Norm_HSC_GMP = norm_hsc_gmp_abs,
    abs_dMeth_Norm_HSC_MEP = norm_hsc_mep_abs,
    abs_dMeth_AML_LSC_Blast = aml_lsc_blast_abs,
    abs_dExpr_Norm_HSC_GMP = norm_e_hsc_gmp_abs,
    abs_dExpr_AML_LSC_Blast = aml_e_lsc_blast_abs,
    sd_meth_Normal_all = sd_norm_all,
    sd_meth_AML_all = sd_aml_all,
    sd_meth_AML_between_pt = sd_aml_between_pt,
    rho_norm_6stage = rho_norm_6st,
    rho_aml_41paired = rho_aml_41, p_aml_41paired = p_aml_41,
    rho_aml_within_pt = rho_aml_within,
    rewire_class_LSC_vs_HSC = rewire_cls
  )
}

stage_long <- rbindlist(stage_long_list)
stage_long <- merge(stage_long, panel[, .(gene, group, coupling_class)], by = "gene", all.x = TRUE)
stage_coup <- rbindlist(stage_coup_list)
gene_rewire <- rbindlist(gene_rewire_list)

saveRDS(comp_beta_list, file.path(RES_AIM3, "GSE63409_gene_compartment_beta_matrices.rds"))
fwrite(stage_long, file.path(RES_AIM3, "GSE63409_GSE63270_9stage_trajectories.tsv.gz"), sep = "\t")
fwrite(stage_coup, file.path(RES_AIM3, "GSE63409_GSE63270_stage_coupling_summary.tsv"), sep = "\t")
fwrite(gene_rewire, file.path(RES_AIM3, "GSE63409_GSE63270_pathological_rewiring_table.tsv.gz"), sep = "\t")

cat("\n=== [4] KEY QUANTITATIVE FINDINGS (AIM 3 CROWN JEWEL) ===\n")

cat("\n--- 4A. Epigenetic Locking: Normal HSC->GMP/MEP Methylation Remodeling vs AML Intra-Patient LSC->Blast ---\n")
lock_sum <- gene_rewire[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n = .N,
  med_SD_Normal = round(median(sd_meth_Normal_all, na.rm = TRUE), 4),
  med_SD_AML_All = round(median(sd_meth_AML_all, na.rm = TRUE), 4),
  med_SD_AML_BetweenPt = round(median(sd_meth_AML_between_pt, na.rm = TRUE), 4),
  med_Norm_HSC_GMP_dMeth = round(median(abs_dMeth_Norm_HSC_GMP, na.rm = TRUE), 4),
  med_Norm_HSC_MEP_dMeth = round(median(abs_dMeth_Norm_HSC_MEP, na.rm = TRUE), 4),
  med_AML_LSC_Blast_dMeth = round(median(abs_dMeth_AML_LSC_Blast, na.rm = TRUE), 4),
  med_Norm_HSC_GMP_dExpr = round(median(abs_dExpr_Norm_HSC_GMP, na.rm = TRUE), 3),
  med_AML_LSC_Blast_dExpr = round(median(abs_dExpr_AML_LSC_Blast, na.rm = TRUE), 3),
  med_rho_AML41 = round(median(rho_aml_41paired, na.rm = TRUE), 3),
  med_rho_AML_WithinPt = round(median(rho_aml_within_pt, na.rm = TRUE), 3)
), by = .(compartment, group)]
print(lock_sum)
fwrite(lock_sum, file.path(RES_AIM3, "GSE63409_GSE63270_epigenetic_locking_summary.tsv"), sep = "\t")

# Paired Wilcoxon: AML inter-patient SD vs Normal SD, and Normal |HSC->GMP| vs AML |LSC->Blast|
for (cp in comps) {
  sub <- gene_rewire[compartment == cp & group == "Core_Adverse"]
  p_sd <- suppressWarnings(wilcox.test(sub$sd_meth_AML_all, sub$sd_meth_Normal_all, paired = TRUE)$p.value)
  p_lk <- suppressWarnings(wilcox.test(sub$abs_dMeth_Norm_HSC_GMP, sub$abs_dMeth_AML_LSC_Blast, paired = TRUE)$p.value)
  cat(sprintf("  Core_Adverse %-15s: AML_SD vs Norm_SD p=%.2e | Norm|HSC->GMP| vs AML|LSC->Blast| p=%.2e\n", cp, p_sd, p_lk))
}

cat("\n--- 4B. Stage-by-Stage Across-Gene Coupling Slope (Normal 6 Stages vs AML 3 Stages) ---\n")
print(dcast(stage_coup[group %in% c("Core_Adverse", "Core_Favorable")],
            compartment + group ~ stage, value.var = "spearman_rho")[, c("compartment", "group", stages_all), with = FALSE])

cat("\n--- 4C. Pathological Rewiring Across Genes (AML_LSC vs Normal_HSC & AML_Blast vs Normal_GMP) ---\n")
for (cp in comps) {
  for (grp in c("Core_Adverse", "Core_Favorable", "Matched_Background")) {
    sub <- gene_rewire[compartment == cp & group == grp]
    ok1 <- is.finite(sub$dMeth_LSC_vs_HSC) & is.finite(sub$dExpr_LSC_vs_HSC)
    ok2 <- is.finite(sub$dMeth_Blast_vs_GMP) & is.finite(sub$dExpr_Blast_vs_GMP)
    r1 <- suppressWarnings(cor(sub$dMeth_LSC_vs_HSC[ok1], sub$dExpr_LSC_vs_HSC[ok1], method = "spearman"))
    p1 <- suppressWarnings(cor.test(sub$dMeth_LSC_vs_HSC[ok1], sub$dExpr_LSC_vs_HSC[ok1], method = "spearman")$p.value)
    r2 <- suppressWarnings(cor(sub$dMeth_Blast_vs_GMP[ok2], sub$dExpr_Blast_vs_GMP[ok2], method = "spearman"))
    p2 <- suppressWarnings(cor.test(sub$dMeth_Blast_vs_GMP[ok2], sub$dExpr_Blast_vs_GMP[ok2], method = "spearman")$p.value)
    cat(sprintf("  %-15s %-18s | LSC-HSC: med_dM=%+.4f, med_dE=%+.3f, rho=%+.3f (p=%.2e) | Blast-GMP: med_dM=%+.4f, med_dE=%+.3f, rho=%+.3f (p=%.2e)\n",
                cp, grp, median(sub$dMeth_LSC_vs_HSC, na.rm=TRUE), median(sub$dExpr_LSC_vs_HSC, na.rm=TRUE), r1, p1,
                median(sub$dMeth_Blast_vs_GMP, na.rm=TRUE), median(sub$dExpr_Blast_vs_GMP, na.rm=TRUE), r2, p2))
  }
}

cat("\n--- 4D. 4-Class Pathological Rewiring Breakdown (AML_LSC vs Normal_HSC, Regulatory Compartments Best-Shift) ---\n")
reg_rw <- gene_rewire[compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer")]
# Pick compartment with max |dMeth_LSC_vs_HSC| per gene for non-redundant gene-level rewiring summary
reg_best <- reg_rw[order(-abs(dMeth_LSC_vs_HSC)), .SD[1], by = gene]
rw_tab <- reg_best[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .N, by = .(group, rewire_class_LSC_vs_HSC)]
rw_tab[, pct := round(100 * N / sum(N), 1), by = group]
print(dcast(rw_tab, group ~ rewire_class_LSC_vs_HSC, value.var = "pct", fill = 0))
fwrite(reg_best, file.path(RES_AIM3, "GSE63409_GSE63270_gene_level_rewiring_LSC_vs_HSC.tsv"), sep = "\t")

# Mechanistic check: Functional AML EZH2/PRC2 targets (GSE248296) enrichment in AML_LSC vs Normal_HSC rewiring classes!
cat("\n--- 4E. Mechanistic Check: Functional AML PRC2/EZH2 Targets (GSE248296) in Rewiring Classes ---\n")
# Re-derive EZH2 targets quickly from GSE248296 if present
ezh_dir <- file.path(REPO, "GSE248296/测序数据")
ezh_files <- list.files(ezh_dir, pattern = "\\.csv\\.gz$", full.names = TRUE)
if (length(ezh_files) >= 2) {
  hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"), select = c("symbol", "ensembl_gene_id", "status"))
  hgnc <- hgnc[status == "Approved" & !is.na(ensembl_gene_id) & ensembl_gene_id != ""]
  hgnc[, ens := sub("\\..*$", "", ensembl_gene_id)]
  ens_map <- setNames(hgnc$symbol, hgnc$ens)
  ezh_hits <- unlist(lapply(ezh_files, function(f) {
    d <- fread(f)
    id_col <- names(d)[1]
    lfc_col <- names(d)[grep("log2FoldChange|logFC", names(d), ignore.case = TRUE)[1]]
    padj_col <- names(d)[grep("padj|FDR", names(d), ignore.case = TRUE)[1]]
    if (is.na(lfc_col) || is.na(padj_col)) return(character())
    ids <- sub("\\..*$", "", as.character(d[[id_col]]))
    syms <- ifelse(ids %in% names(ens_map), ens_map[ids], ids)
    unique(syms[!is.na(d[[lfc_col]]) & d[[lfc_col]] >= 1 & !is.na(d[[padj_col]]) & d[[padj_col]] < 0.05])
  }))
  ezh_tab <- table(ezh_hits)
  ezh_targets <- names(ezh_tab[ezh_tab >= 2])
  reg_best[, is_EZH2_target := gene %in% ezh_targets]
  ezh_rw <- reg_best[group %in% c("Core_Adverse", "Core_Favorable"), .(
    n = .N, n_EZH2 = sum(is_EZH2_target), pct_EZH2 = round(100 * mean(is_EZH2_target), 1),
    med_dMeth = round(median(dMeth_LSC_vs_HSC, na.rm = TRUE), 3),
    med_dExpr = round(median(dExpr_LSC_vs_HSC, na.rm = TRUE), 3)
  ), by = rewire_class_LSC_vs_HSC]
  print(ezh_rw)
}

cat("\n=== [5] Generating Aim 3 Crown Jewel Figures (Fig3C & Fig3D) ===\n")
stage_long[, stage := factor(stage, levels = stages_all)]
stage_coup[, stage := factor(stage, levels = stages_all)]

# Fig 3C: Stage-by-stage Methylation, Expression & Coupling across Normal (HSC->MEP) vs AML (LSC->Blast)
tr_sum <- stage_long[group %in% c("Core_Adverse", "Core_Favorable") & compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer", "Gene_Body"), .(
  med_meth = median(mean_meth, na.rm = TRUE),
  iqr_lo   = quantile(mean_meth, 0.25, na.rm = TRUE),
  iqr_hi   = quantile(mean_meth, 0.75, na.rm = TRUE),
  med_sd   = median(sd_meth, na.rm = TRUE),
  med_expr = median(mean_expr, na.rm = TRUE)
), by = .(compartment, group, stage, disease)]

pC1 <- ggplot(tr_sum[compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer")],
              aes(x = stage, y = med_sd, color = group, group = interaction(group, disease))) +
  geom_vline(xintercept = 6.5, linetype = "dashed", color = "grey45") +
  geom_line(linewidth = 1.0) + geom_point(size = 2.4) +
  facet_wrap(~ compartment, nrow = 1) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top") +
  labs(title = "A. DNA Methylation Heterogeneity (Between-Donor SD) Explodes at AML Transformation (GSE63409)",
       subtitle = "Normal HSC->MEP (left of dashed line) shows tightly canalized methylation; AML LSC->Blast shows massive Core Adverse epigenetic divergence",
       x = NULL, y = "Median Between-Sample Methylation SD", color = NULL)

pC2 <- ggplot(stage_coup[group %in% c("Core_Adverse", "Core_Favorable") & compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer")],
              aes(x = stage, y = spearman_rho, color = group, group = interaction(group, disease))) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 6.5, linetype = "dashed", color = "grey45") +
  geom_line(linewidth = 1.0) + geom_point(size = 2.3) +
  facet_wrap(~ compartment, nrow = 1) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "none") +
  labs(title = "B. Methylation-Expression Coupling Across Normal Hematopoiesis vs AML Hierarchy (GSE63409 + GSE63270)",
       subtitle = "Across-gene Spearman rho at each sorted FACS stage (Normal 6 stages vs AML 3 stages)",
       x = NULL, y = "Stage-Level Coupling (Spearman rho)")

p3C <- pC1 / pC2 + plot_layout(heights = c(1, 1))
ggsave(file.path(FIG_DIR, "Fig3C_GSE63409_GSE63270_Normal_vs_AML_Trajectories_and_Coupling.pdf"), p3C, width = 13, height = 8.8)
ggsave(file.path(FIG_DIR, "Fig3C_GSE63409_GSE63270_Normal_vs_AML_Trajectories_and_Coupling.png"), p3C, width = 13, height = 8.8, dpi = 300)

# Fig 3D: Epigenetic Locking (Normal |HSC->GMP| vs AML Intra-Patient |LSC->Blast|) + Pathological Rewiring Quadrant (AML_LSC vs Normal_HSC)
lk_df <- melt(
  gene_rewire[group == "Core_Adverse" & compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer", "Gene_Body"),
              .(gene, compartment,
                `Normal Differentiation\n|GMP - HSC|` = abs_dMeth_Norm_HSC_GMP,
                `Normal Differentiation\n|MEP - HSC|` = abs_dMeth_Norm_HSC_MEP,
                `AML Intra-Patient\n|Blast - LSC|` = abs_dMeth_AML_LSC_Blast,
                `AML Inter-Patient\nSD` = sd_meth_AML_between_pt)],
  id.vars = c("gene", "compartment"), variable.name = "Axis", value.name = "Delta_Beta"
)

pD1 <- ggplot(lk_df, aes(x = Axis, y = Delta_Beta, fill = Axis)) +
  geom_boxplot(outlier.size = 0.35, alpha = 0.85, width = 0.65) +
  facet_wrap(~ compartment, nrow = 1) +
  scale_fill_manual(values = c("#2CA02C", "#66C2A5", "#D62728", "#8C564B")) +
  coord_cartesian(ylim = c(0, 0.35)) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
  labs(title = "A. Epigenetic Locking in AML Hierarchy vs Physiological Remodeling in Normal Hematopoiesis (Core Adverse)",
       subtitle = "Normal HSC->GMP/MEP dynamically remodels DNAm, whereas AML intra-patient LSC->Blast stays epigenetically frozen despite huge inter-patient divergence",
       x = NULL, y = "Absolute Methylation Shift (|Delta Beta| or SD)")

# Panel B: Pathological Rewiring Scatter (AML_LSC vs Normal_HSC) in Enhancer & UTR5_1stExon
sc_rw <- gene_rewire[group %in% c("Core_Adverse", "Core_Favorable") & compartment %in% c("UTR5_1stExon", "Enhancer")]
top_lbl <- sc_rw[abs(dMeth_LSC_vs_HSC) >= 0.15 & abs(dExpr_LSC_vs_HSC) >= 1.2][order(-abs(dMeth_LSC_vs_HSC * dExpr_LSC_vs_HSC))][, head(.SD, 10), by = compartment]

pD2 <- ggplot(sc_rw, aes(x = dMeth_LSC_vs_HSC, y = dExpr_LSC_vs_HSC, color = group)) +
  geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey75") +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", color = "grey75") +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  ggrepel::geom_text_repel(data = top_lbl, aes(label = gene), size = 2.7, max.overlaps = 15, show.legend = FALSE) +
  facet_wrap(~ compartment, nrow = 1) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top") +
  labs(title = "B. Pathological Transformation Rewiring: AML LSC vs Normal HSC (Delta Methylation vs Delta Expression)",
       x = "Delta Methylation Beta (AML_LSC - Normal_HSC)",
       y = "Delta Log2 Expression (AML_LSC - Normal_HSC)", color = NULL)

# Panel C: AML Exact 41-Sample Paired Coupling: Between-Patient vs Within-Patient (LSC->LPC->Blast)
cmp41 <- melt(
  gene_rewire[group == "Core_Adverse" & compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer"),
              .(gene, compartment,
                `Total AML 41-Sample\n(Between + Within Pt)` = rho_aml_41paired,
                `Within-Patient Only\n(LSC->LPC->Blast)` = rho_aml_within_pt)],
  id.vars = c("gene", "compartment"), variable.name = "Scope", value.name = "rho"
)
pD3 <- ggplot(cmp41, aes(x = compartment, y = rho, fill = Scope)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.35, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("#D62728", "#FF9896")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "top") +
  labs(title = "C. Exact 41-Paired AML Samples: Total vs Within-Patient Coupling",
       subtitle = "Cis coupling is strong across AML patients, but collapses within-patient (LSC->Blast)",
       x = NULL, y = "Spearman rho (Meth vs Expr)", fill = NULL)

p3D <- pD1 / (pD2 + pD3 + plot_layout(widths = c(1.5, 1))) + plot_layout(heights = c(1, 1.15))
ggsave(file.path(FIG_DIR, "Fig3D_GSE63409_GSE63270_Epigenetic_Locking_and_Pathological_Rewiring.pdf"), p3D, width = 14, height = 9.5)
ggsave(file.path(FIG_DIR, "Fig3D_GSE63409_GSE63270_Epigenetic_Locking_and_Pathological_Rewiring.png"), p3D, width = 14, height = 9.5, dpi = 300)

cat("\nDONE 05c Aim 3 Crown Jewel!\n")
