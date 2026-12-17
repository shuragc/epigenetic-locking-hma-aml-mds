#!/usr/bin/env Rscript
# ==============================================================================
# Single-Cell Transcriptomic Analysis Across Local Zeng_2025_AML_21cohorts Atlas
# Covers:
#   - Aim 1 (SC): Transcriptional heterogeneity & variance partitioning
#     (Inter-patient vs Intra-patient Hierarchy vs Within-state Noise) of the
#     629 Core AML Prognostic Genes vs 629 expression-matched background genes
#   - Aim 3 (SC): Normal Hematopoiesis Hierarchy vs Malignant AML Hierarchy
#     expression & pseudotime trajectories across unified BoneMarrowMap states
#   - Aim 2 (SC primary patient HMA): Pre- vs Post-AZA+ICB (Abbas_2021)
#     unstratified vs hierarchy-matched cell-intrinsic transcriptional changes
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
ZENG_DIR <- file.path(REPO, "Zeng_2025_AML_21cohorts/测序数据")
RES_P1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/phase1_prognostic_genes"
OUT_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim1_sc"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading Core Prognostic Genes & Selecting Expression-Matched Background ===\n")
meta_all <- fread(file.path(RES_P1, "AML_meta_cox_all_genes.tsv.gz"))
core_dt <- meta_all[is_Core_Prognostic == TRUE]
anchor_dt <- meta_all[is_Anchor == TRUE]
target_genes <- unique(c(core_dt$gene, anchor_dt$gene))

# Compute mean expression in TCGA-LAML to build an expression-matched non-prognostic background set
tcga_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/HiSeqV2.gz"), data.table = FALSE)
tcga_means <- rowMeans(as.matrix(tcga_dt[, -1, drop = FALSE]), na.rm = TRUE)
names(tcga_means) <- tcga_dt[[1]]

bg_pool <- meta_all[n_cohorts >= 6 & is_Core_Prognostic == FALSE & p_RE > 0.2 & !(gene %in% target_genes)]
bg_pool[, tcga_mean := tcga_means[gene]]
bg_pool <- bg_pool[is.finite(tcga_mean)]
core_means <- tcga_means[core_dt$gene]
core_means <- core_means[is.finite(core_means)]

set.seed(2026)
# Match 1:1 by nearest TCGA mean expression without replacement
bg_selected <- character(0)
avail <- copy(bg_pool)
for (cm in sort(core_means)) {
  idx <- which.min(abs(avail$tcga_mean - cm))
  bg_selected <- c(bg_selected, avail$gene[idx])
  avail <- avail[-idx]
}
bg_selected <- unique(bg_selected)
all_eval_genes <- unique(c(target_genes, bg_selected))

gene_class_dt <- data.table(gene = all_eval_genes)
gene_class_dt[, group := ifelse(gene %in% core_dt[direction == "Adverse", gene], "Core_Adverse",
                         ifelse(gene %in% core_dt[direction == "Favorable", gene], "Core_Favorable",
                         ifelse(gene %in% anchor_dt$gene, "Classic_Anchor", "Matched_Background")))]
fwrite(gene_class_dt, file.path(OUT_DIR, "scRNA_evaluated_gene_panel.tsv"), sep = "\t")
cat(sprintf("Panel ready: %d Core Adverse, %d Core Favorable, %d extra Anchors, %d Matched Background (total %d)\n",
            sum(gene_class_dt$group == "Core_Adverse"),
            sum(gene_class_dt$group == "Core_Favorable"),
            sum(gene_class_dt$group == "Classic_Anchor"),
            sum(gene_class_dt$group == "Matched_Background"),
            nrow(gene_class_dt)))

# Unified hematopoietic hierarchy ordering (myeloid + erythroid stem-to-mature trajectory)
HIERARCHY_LEVELS <- c(
  "HSC", "MPP-MyLy", "MPP-MkEry", "LMPP",
  "Early GMP", "GMP-Neut", "GMP-Mono",
  "Early ProMono", "Late ProMono", "CD14 Mono", "CD16 Mono",
  "Pre-cDC", "cDC2", "MEP", "BFU-E", "Pro-Erythroblast"
)

# Cohorts to analyze (covering both Healthy BM and Adult Diagnosis AML, plus Abbas_2021 pre/post AZA+ICB!)
# Order moderate size first, then Lasry_2022 (largest)
cohorts_to_run <- c(
  "scAML_Bailur_2020_projected_cleaned.rds",
  "scAML_Petti_2019_projected_cleaned.rds",
  "scAML_Wang_2024_projected_cleaned.rds",
  "scAML_BeneytoCalabuig_2023_projected_cleaned.rds",
  "scAML_Zeng_2025_projected_cleaned.rds",
  "scAML_Naldini_2023_projected_cleaned.rds",
  "scAML_Abbas_2021_projected_cleaned.rds",
  "scAML_Lasry_2022_projected_cleaned.rds",
  "scAML_vanGalen_2019_projected_cleaned.rds"
)

# Accumulators
hier_stats_list <- list()
pt_het_list <- list()
varpart_list <- list()
abbas_hma_list <- list()

# Helper to extract log-normalized RNA matrix cleanly for Seurat v4/v5
get_rna_data_mat <- function(obj, genes_keep) {
  rn <- rownames(obj)
  g_use <- intersect(genes_keep, rn)
  mat <- tryCatch(
    LayerData(obj, assay = "RNA", layer = "data")[g_use, , drop = FALSE],
    error = function(e) GetAssayData(obj, assay = "RNA", slot = "data")[g_use, , drop = FALSE]
  )
  mat
}

# Fast row variance for sparse dgCMatrix
sparse_row_stats <- function(M) {
  n <- ncol(M)
  if (n < 2) return(list(mean = rep(NA_real_, nrow(M)), sd = rep(NA_real_, nrow(M)), pct = rep(NA_real_, nrow(M))))
  mu <- Matrix::rowMeans(M)
  mu2 <- Matrix::rowMeans(M^2)
  v <- pmax(0, (mu2 - mu^2) * (n / (n - 1)))
  pct <- Matrix::rowMeans(M > 0)
  list(mean = as.numeric(mu), sd = sqrt(as.numeric(v)), pct = as.numeric(pct))
}

for (rds_fn in cohorts_to_run) {
  fp <- file.path(ZENG_DIR, rds_fn)
  if (!file.exists(fp)) { cat("SKIP missing:", rds_fn, "\n"); next }
  cname <- sub("_projected_cleaned\\.rds$", "", sub("^scAML_", "", rds_fn))
  cat(sprintf("\n=== Processing %s (%s) ===\n", cname, rds_fn))
  t0 <- Sys.time()
  obj <- tryCatch(readRDS(fp), error = function(e) {
    cat(sprintf("  [WARN] Failed to read %s: %s (skipping)\n", rds_fn, conditionMessage(e)))
    NULL
  })
  if (is.null(obj)) next
  md <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
  mat <- get_rna_data_mat(obj, all_eval_genes)
  rm(obj); gc(verbose = FALSE)

  genes_here <- rownames(mat)
  cat(sprintf("  Loaded %d genes x %d cells in %.1fs\n", nrow(mat), ncol(mat), as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  # Standardize Normal vs Malignant label
  md[, is_healthy_donor := tolower(as.character(Diagnosis)) %in% c("healthy", "control", "normal")]
  md[, is_malignant := !is_healthy_donor & tolower(as.character(NormalvsMalignant)) %in% c("malignant", "aml")]
  # Fallback for cohorts where NormalvsMalignant is "Patient" or NA: use AML diagnosis + myeloid/HSPC hierarchy states
  if (sum(md$is_malignant) < 500 && any(md$Diagnosis == "AML")) {
    md[, is_malignant := Diagnosis == "AML" & predicted_CellType %in% HIERARCHY_LEVELS]
  }
  md[, state_clean := as.character(predicted_CellType)]

  # --- A. Hierarchy Stage Summary (Normal Healthy vs Malignant AML Diagnosis) ---
  for (cond in c("Normal_Healthy", "Malignant_AML_Dx")) {
    if (cond == "Normal_Healthy") {
      sub_idx <- which(md$is_healthy_donor & md$state_clean %in% HIERARCHY_LEVELS)
    } else {
      sub_idx <- which(md$is_malignant & md$Diagnosis == "AML" &
                       (is.na(md$Timepoint) | md$Timepoint %in% c("Diagnosis", "Relapse Pre-ICB")) &
                       md$state_clean %in% HIERARCHY_LEVELS)
    }
    if (length(sub_idx) < 50) next
    sub_md <- md[sub_idx]
    for (st in unique(sub_md$state_clean)) {
      idx_st <- sub_idx[sub_md$state_clean == st]
      if (length(idx_st) < 20) next
      s <- sparse_row_stats(mat[, idx_st, drop = FALSE])
      hier_stats_list[[length(hier_stats_list) + 1]] <- data.table(
        cohort = cname, condition = cond, hierarchy_stage = st,
        n_cells = length(idx_st), n_patients = uniqueN(md$PatientID[idx_st]),
        gene = genes_here, mean_expr = s$mean, sd_expr = s$sd, pct_expr = s$pct
      )
    }
  }

  # --- B. Aim 1: Within-Patient Cell-to-Cell Heterogeneity & Variance Partitioning (Diagnosis AML) ---
  dx_idx <- which(md$is_malignant & md$Diagnosis == "AML" &
                  (is.na(md$Timepoint) | md$Timepoint %in% c("Diagnosis")) &
                  md$state_clean %in% HIERARCHY_LEVELS)
  if (length(dx_idx) >= 500 && uniqueN(md$PatientID[dx_idx]) >= 3) {
    dx_md <- md[dx_idx]
    # Keep patients with >= 100 malignant cells
    pt_counts <- dx_md[, .N, by = PatientID][N >= 100]
    if (nrow(pt_counts) >= 3) {
      for (pt in pt_counts$PatientID) {
        idx_p <- dx_idx[dx_md$PatientID == pt]
        s <- sparse_row_stats(mat[, idx_p, drop = FALSE])
        cv <- ifelse(s$mean > 0.05, s$sd / s$mean, NA_real_)
        fano <- ifelse(s$mean > 0.05, (s$sd^2) / s$mean, NA_real_)
        pt_het_list[[length(pt_het_list) + 1]] <- data.table(
          cohort = cname, patient = pt, n_cells = length(idx_p),
          gene = genes_here, mean_expr = s$mean, sd_expr = s$sd,
          cv_expr = cv, fano_expr = fano, pct_expr = s$pct
        )
      }

      # Variance Partitioning (Exact nested Sum of Squares: Total = SS_patient + SS_state_within_pt + SS_within_state)
      keep_vp <- dx_idx[dx_md$PatientID %in% pt_counts$PatientID]
      # Subsample up to 40,000 cells if huge for speed while remaining representative
      if (length(keep_vp) > 40000) {
        set.seed(2026)
        keep_vp <- sample(keep_vp, 40000)
      }
      vp_md <- md[keep_vp]
      vp_mat <- as.matrix(mat[, keep_vp, drop = FALSE])
      N_tot <- ncol(vp_mat)
      grand_mean <- rowMeans(vp_mat)
      ss_tot <- rowSums((vp_mat - grand_mean)^2)

      # SS_between_patients
      pt_fac <- factor(vp_md$PatientID)
      pt_n <- as.numeric(table(pt_fac))
      # Group means via indicator matrix
      G_pt <- sparse.model.matrix(~ 0 + pt_fac)
      pt_means <- as.matrix(vp_mat %*% G_pt) %*% diag(1 / pt_n)
      ss_patient <- rowSums(sweep((pt_means - grand_mean)^2, 2, pt_n, "*"))

      # SS_between_patient_x_state (cells grouped by PatientID + state_clean)
      ps_fac <- factor(paste(vp_md$PatientID, vp_md$state_clean, sep = "__"))
      ps_n <- as.numeric(table(ps_fac))
      G_ps <- sparse.model.matrix(~ 0 + ps_fac)
      ps_means <- as.matrix(vp_mat %*% G_ps) %*% diag(1 / ps_n)
      ss_pt_state_total <- rowSums(sweep((ps_means - grand_mean)^2, 2, ps_n, "*"))

      ss_state_within_pt <- pmax(0, ss_pt_state_total - ss_patient)
      ss_within_state <- pmax(0, ss_tot - ss_pt_state_total)

      valid_v <- ss_tot > 1e-6
      varpart_list[[cname]] <- data.table(
        cohort = cname, n_cells = N_tot, n_patients = nlevels(pt_fac),
        gene = genes_here[valid_v],
        var_total = ss_tot[valid_v] / (N_tot - 1),
        frac_inter_patient = ss_patient[valid_v] / ss_tot[valid_v],
        frac_intra_hierarchy = ss_state_within_pt[valid_v] / ss_tot[valid_v],
        frac_within_state_noise = ss_within_state[valid_v] / ss_tot[valid_v]
      )
      rm(vp_mat); gc(verbose = FALSE)
    }
  }

  # --- C. Aim 2 SC Primary Patient Pre vs Post AZA+ICB (Abbas_2021) ---
  if (cname == "Abbas_2021") {
    cat("  [Abbas_2021] Running Pre- vs Post-AZA+ICB (unstratified vs hierarchy-matched)...\n")
    ab_idx <- which(md$Diagnosis == "AML" & md$Timepoint %in% c("Relapse Pre-ICB", "Relapse Post-ICB") &
                    md$state_clean %in% HIERARCHY_LEVELS)
    ab_md <- md[ab_idx]
    # 1. Unstratified malignant myeloid/HSPC
    pre_all <- ab_idx[ab_md$Timepoint == "Relapse Pre-ICB"]
    post_all <- ab_idx[ab_md$Timepoint == "Relapse Post-ICB"]
    s_pre <- sparse_row_stats(mat[, pre_all, drop = FALSE])
    s_post <- sparse_row_stats(mat[, post_all, drop = FALSE])
    # Per-patient pseudobulk paired delta (more rigorous than cell-level p-value!)
    pts_both <- intersect(unique(ab_md[Timepoint == "Relapse Pre-ICB", PatientID]),
                          unique(ab_md[Timepoint == "Relapse Post-ICB", PatientID]))
    pb_deltas <- matrix(NA_real_, nrow = length(genes_here), ncol = length(pts_both))
    rownames(pb_deltas) <- genes_here; colnames(pb_deltas) <- pts_both
    for (j in seq_along(pts_both)) {
      pt <- pts_both[j]
      i1 <- ab_idx[ab_md$PatientID == pt & ab_md$Timepoint == "Relapse Pre-ICB"]
      i2 <- ab_idx[ab_md$PatientID == pt & ab_md$Timepoint == "Relapse Post-ICB"]
      if (length(i1) >= 20 && length(i2) >= 20) {
        pb_deltas[, j] <- Matrix::rowMeans(mat[, i2, drop = FALSE]) - Matrix::rowMeans(mat[, i1, drop = FALSE])
      }
    }
    abbas_hma_list[["Unstratified_All_Myeloid"]] <- data.table(
      stratum = "Unstratified_All_Myeloid",
      n_pre = length(pre_all), n_post = length(post_all), n_paired_pts = ncol(pb_deltas),
      gene = genes_here,
      mean_pre = s_pre$mean, mean_post = s_post$mean,
      delta_pooled = s_post$mean - s_pre$mean,
      delta_paired_pt_mean = rowMeans(pb_deltas, na.rm = TRUE),
      delta_paired_pt_sd = apply(pb_deltas, 1, sd, na.rm = TRUE),
      p_paired_t = apply(pb_deltas, 1, function(v) {
        v <- v[is.finite(v)]
        if (length(v) >= 4 && sd(v) > 1e-6) t.test(v)$p.value else NA_real_
      })
    )

    # 2. Hierarchy-matched strata (Primitive: HSC+MPP+LMPP; GMP: Early GMP+GMP-Mono+GMP-Neut; Monocytic: ProMono+Mono)
    ab_md[, broad_h := ifelse(state_clean %in% c("HSC","MPP-MyLy","MPP-MkEry","LMPP"), "Primitive_HSPC",
                       ifelse(state_clean %in% c("Early GMP","GMP-Neut","GMP-Mono"), "GMP_like",
                       ifelse(state_clean %in% c("Early ProMono","Late ProMono","CD14 Mono","CD16 Mono"), "Monocytic_like", "Other")))]
    # Save cell composition shift per patient
    comp_dt <- ab_md[, .N, by = .(PatientID, Timepoint, broad_h)]
    comp_dt[, frac := N / sum(N), by = .(PatientID, Timepoint)]
    fwrite(comp_dt, file.path(OUT_DIR, "Abbas2021_AZA_ICB_hierarchy_composition_shift.tsv"), sep = "\t")

    for (bh in c("Primitive_HSPC", "GMP_like", "Monocytic_like")) {
      i_pre <- ab_idx[ab_md$Timepoint == "Relapse Pre-ICB" & ab_md$broad_h == bh]
      i_post <- ab_idx[ab_md$Timepoint == "Relapse Post-ICB" & ab_md$broad_h == bh]
      if (length(i_pre) < 50 || length(i_post) < 50) next
      sp1 <- sparse_row_stats(mat[, i_pre, drop = FALSE])
      sp2 <- sparse_row_stats(mat[, i_post, drop = FALSE])
      pb_d <- matrix(NA_real_, nrow = length(genes_here), ncol = length(pts_both))
      for (j in seq_along(pts_both)) {
        pt <- pts_both[j]
        k1 <- ab_idx[ab_md$PatientID == pt & ab_md$Timepoint == "Relapse Pre-ICB" & ab_md$broad_h == bh]
        k2 <- ab_idx[ab_md$PatientID == pt & ab_md$Timepoint == "Relapse Post-ICB" & ab_md$broad_h == bh]
        if (length(k1) >= 15 && length(k2) >= 15) {
          pb_d[, j] <- Matrix::rowMeans(mat[, k2, drop = FALSE]) - Matrix::rowMeans(mat[, k1, drop = FALSE])
        }
      }
      abbas_hma_list[[bh]] <- data.table(
        stratum = bh,
        n_pre = length(i_pre), n_post = length(i_post),
        n_paired_pts = sum(colSums(is.finite(pb_d)) > 0),
        gene = genes_here,
        mean_pre = sp1$mean, mean_post = sp2$mean,
        delta_pooled = sp2$mean - sp1$mean,
        delta_paired_pt_mean = rowMeans(pb_d, na.rm = TRUE),
        delta_paired_pt_sd = apply(pb_d, 1, sd, na.rm = TRUE),
        p_paired_t = apply(pb_d, 1, function(v) {
          v <- v[is.finite(v)]
          if (length(v) >= 4 && sd(v) > 1e-6) t.test(v)$p.value else NA_real_
        })
      )
    }
  }

  rm(mat, md); gc(verbose = FALSE)
}

# ==============================================================================
# AGGREGATE & SAVE RESULTS
# ==============================================================================
cat("\n=== [2] Aggregating Multi-Cohort Single-Cell Results ===\n")
hier_all <- rbindlist(hier_stats_list)
pt_het_all <- rbindlist(pt_het_list)
vp_all <- rbindlist(varpart_list)
abbas_all <- rbindlist(abbas_hma_list)

fwrite(hier_all, file.path(OUT_DIR, "scRNA_hierarchy_stage_per_cohort.tsv.gz"), sep = "\t")
fwrite(pt_het_all, file.path(OUT_DIR, "scRNA_patient_heterogeneity_per_cohort.tsv.gz"), sep = "\t")
fwrite(vp_all, file.path(OUT_DIR, "scRNA_variance_partitioning_per_cohort.tsv.gz"), sep = "\t")
fwrite(abbas_all, file.path(OUT_DIR, "Abbas2021_AZA_ICB_scRNA_delta.tsv.gz"), sep = "\t")

# Weighted cross-cohort variance partitioning summary
vp_sum <- vp_all[, .(
  n_cohorts = .N,
  total_cells = sum(n_cells),
  mean_var_total = weighted.mean(var_total, n_cells, na.rm = TRUE),
  frac_inter_patient = weighted.mean(frac_inter_patient, n_cells, na.rm = TRUE),
  frac_intra_hierarchy = weighted.mean(frac_intra_hierarchy, n_cells, na.rm = TRUE),
  frac_within_state_noise = weighted.mean(frac_within_state_noise, n_cells, na.rm = TRUE)
), by = gene]
vp_sum <- merge(vp_sum, gene_class_dt, by = "gene", all.x = TRUE)
vp_sum <- merge(vp_sum, meta_all[, .(gene, HR_RE, beta_RE, FDR_RE, direction)], by = "gene", all.x = TRUE)
fwrite(vp_sum, file.path(OUT_DIR, "scRNA_variance_partitioning_summary.tsv"), sep = "\t")

# Cross-cohort Normal vs Malignant hierarchy expression summary
hier_sum <- hier_all[, .(
  n_cohorts = .N,
  total_cells = sum(n_cells),
  mean_expr = weighted.mean(mean_expr, n_cells, na.rm = TRUE),
  sd_expr = weighted.mean(sd_expr, n_cells, na.rm = TRUE),
  pct_expr = weighted.mean(pct_expr, n_cells, na.rm = TRUE)
), by = .(condition, hierarchy_stage, gene)]
hier_sum <- merge(hier_sum, gene_class_dt, by = "gene", all.x = TRUE)
fwrite(hier_sum, file.path(OUT_DIR, "scRNA_hierarchy_Normal_vs_AML_summary.tsv.gz"), sep = "\t")

# Print key findings!
cat("\n=== AIM 1 SC VARIANCE PARTITIONING SUMMARY BY GENE GROUP ===\n")
print(vp_sum[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n_genes = .N,
  med_var_total = round(median(mean_var_total, na.rm = TRUE), 4),
  med_inter_pt = round(median(frac_inter_patient, na.rm = TRUE), 4),
  med_intra_hier = round(median(frac_intra_hierarchy, na.rm = TRUE), 4),
  med_within_noise = round(median(frac_within_state_noise, na.rm = TRUE), 4)
), by = group])

# Wilcoxon tests: Core Adverse / Favorable vs Matched Background
for (col in c("mean_var_total", "frac_inter_patient", "frac_intra_hierarchy", "frac_within_state_noise")) {
  p_adv <- wilcox.test(vp_sum[group == "Core_Adverse", get(col)], vp_sum[group == "Matched_Background", get(col)])$p.value
  p_fav <- wilcox.test(vp_sum[group == "Core_Favorable", get(col)], vp_sum[group == "Matched_Background", get(col)])$p.value
  cat(sprintf("  Wilcoxon %-24s | Adverse vs BG p=%.2e | Favorable vs BG p=%.2e\n", col, p_adv, p_fav))
}

# Plot Aim 1 SC Variance Partitioning comparison
vp_plot <- melt(vp_sum[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")],
                id.vars = c("gene", "group"),
                measure.vars = c("frac_inter_patient", "frac_intra_hierarchy", "frac_within_state_noise"),
                variable.name = "component", value.name = "fraction")
vp_plot[, component := factor(component,
  levels = c("frac_inter_patient", "frac_intra_hierarchy", "frac_within_state_noise"),
  labels = c("Inter-Patient\n(Genetic/Patient)", "Intra-Patient\n(Hierarchy State)", "Within-State\n(Cell-to-Cell Noise)"))]

p_vp <- ggplot(vp_plot, aes(x = group, y = fraction, fill = group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.6) +
  facet_wrap(~ component, scales = "free_y") +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey70")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none") +
  labs(title = "Single-Cell Transcriptional Variance Partitioning of AML Prognostic Genes",
       subtitle = sprintf("Across %d cohorts (Zeng 2025 BoneMarrowMap projection)", uniqueN(vp_all$cohort)),
       x = NULL, y = "Fraction of Total Single-Cell Expression Variance")
ggsave(file.path(FIG_DIR, "Fig1B_scRNA_Variance_Partitioning.pdf"), p_vp, width = 9.5, height = 4.5)
ggsave(file.path(FIG_DIR, "Fig1B_scRNA_Variance_Partitioning.png"), p_vp, width = 9.5, height = 4.5, dpi = 300)

# Plot Aim 3 Preview: Normal vs Malignant Hierarchy Trajectory for Core Adverse vs Core Favorable Mean Z-score
hier_myel <- hier_sum[hierarchy_stage %in% c("HSC","MPP-MyLy","LMPP","Early GMP","GMP-Neut","GMP-Mono","Early ProMono","Late ProMono","CD14 Mono")]
hier_myel[, stage := factor(hierarchy_stage, levels = c("HSC","MPP-MyLy","LMPP","Early GMP","GMP-Neut","GMP-Mono","Early ProMono","Late ProMono","CD14 Mono"))]
# Normalize each gene across stages+conditions to Z-score so genes are on comparable scale
hier_myel[, z_expr := (mean_expr - mean(mean_expr, na.rm = TRUE)) / (sd(mean_expr, na.rm = TRUE) + 1e-6), by = gene]
traj_dt <- hier_myel[group %in% c("Core_Adverse", "Core_Favorable"), .(
  mean_z = mean(z_expr, na.rm = TRUE),
  se_z = sd(z_expr, na.rm = TRUE) / sqrt(.N)
), by = .(group, condition, stage)]

p_traj <- ggplot(traj_dt, aes(x = stage, y = mean_z, color = condition, group = condition)) +
  geom_ribbon(aes(ymin = mean_z - 1.96 * se_z, ymax = mean_z + 1.96 * se_z, fill = condition), alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.2) +
  facet_wrap(~ group, ncol = 1) +
  scale_color_manual(values = c("Normal_Healthy" = "#2CA02C", "Malignant_AML_Dx" = "#D62728")) +
  scale_fill_manual(values = c("Normal_Healthy" = "#2CA02C", "Malignant_AML_Dx" = "#D62728")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "Normal vs Malignant AML Hematopoietic Hierarchy Trajectories of Prognostic Genes",
       subtitle = "Mean standardized expression across 7 projected scRNA-seq cohorts (95% CI across genes)",
       x = "Hematopoietic Differentiation Hierarchy (BoneMarrowMap)", y = "Standardized Expression (Z-score)",
       color = NULL, fill = NULL)
ggsave(file.path(FIG_DIR, "Fig3A_scRNA_Normal_vs_AML_Hierarchy_Trajectory.pdf"), p_traj, width = 8.5, height = 6.5)
ggsave(file.path(FIG_DIR, "Fig3A_scRNA_Normal_vs_AML_Hierarchy_Trajectory.png"), p_traj, width = 8.5, height = 6.5, dpi = 300)

cat("\nDONE Aim 1/2/3 Single-Cell Transcriptomic Module!\n")
