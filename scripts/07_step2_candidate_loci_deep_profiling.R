#!/usr/bin/env Rscript
# STEP 2: Deep Locus-Level Multi-Omics Profiling & Wet-Lab Prioritization
# Selects 14 flagship candidate genes spanning 3 mechanistic tiers:
#   - Tier A (PRC2/EZH2 + DNAm Dual-Locked Synergy Targets): ELN, MLF1, SLITRK5, MFAP2, SETBP1
#   - Tier B (Survival-Mediating Conserved AML/MDS Cis Switches): MPO, CD52, CALCRL, IFI44L, DPPA4, HOXA5, REC8
#   - Tier C (Methylation-Static JAK-STAT/Stress Negative Controls): DDIT4, PIM1
# Generates:
#   1. Candidate_14Genes_MultiCohort_Deep_Profile.tsv
#   2. Candidate_14Genes_CpG_Target_Coordinates_hg19.tsv (exact GPL13534 bisulfite windows)
#   3. Fig5A_Candidate_MultiCohort_Matrix_and_KM_Survival.png/.pdf
#   4. Fig5B_Candidate_Hierarchy_Trajectories_Drivers_and_Kinetics.png/.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

RES_BASE <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results"
OUT_DIR  <- file.path(RES_BASE, "step2_candidates")
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/step2_candidates"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

tier_dt <- data.table(
  gene = c("ELN", "MLF1", "SLITRK5", "MFAP2", "SETBP1",
           "MPO", "CD52", "CALCRL", "IFI44L", "DPPA4", "HOXA5", "REC8",
           "DDIT4", "PIM1"),
  Tier = c(rep("TierA_PRC2_DualLocked", 5),
           rep("TierB_Conserved_CisSwitch", 7),
           rep("TierC_MethylStatic_Control", 2)),
  Tier_Short = c(rep("Tier A: PRC2+DNAm Dual-Locked", 5),
                 rep("Tier B: Conserved Cis Switch", 7),
                 rep("Tier C: Methyl-Static Control", 2))
)
cands <- tier_dt$gene

cat("=== [1] Building 14-Gene Multi-Cohort Deep Profile Table ===\n")
master <- fread(file.path(RES_BASE, "MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv"))
prof <- merge(tier_dt, master, by = "gene", all.x = TRUE, sort = FALSE)
prof <- prof[match(cands, gene)]

# Pull TCGA-LAML beta matrices & clinical WUSTL table
tcga_betas <- readRDS(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_gene_compartment_beta_matrices.rds"))
tcga_clin  <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_paired170_clinical_WUSTL_mutations.tsv"))
tcga_drv   <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_WUSTL_driver_stratified_coupling.tsv.gz"))

# Add exact TCGA-LAML UTR5_1stExon methylation OS log-rank p & median split HR for all 14 genes
utr_mat <- tcga_betas[["UTR5_1stExon"]]
common_pts <- intersect(tcga_clin$patientId, colnames(utr_mat))
clin_ok <- tcga_clin[match(common_pts, patientId)]
utr_ok  <- utr_mat[, common_pts, drop = FALSE]

km_stats <- rbindlist(lapply(cands, function(g) {
  if (!g %in% rownames(utr_ok)) return(data.table(gene = g, km_med_beta = NA_real_, km_logrank_p = NA_real_, km_hi_vs_lo_HR = NA_real_))
  bv <- as.numeric(utr_ok[g, ])
  ok <- is.finite(bv) & is.finite(clin_ok$OS_MONTHS) & !is.na(clin_ok$OS_EVENT)
  med <- median(bv[ok])
  grp <- factor(ifelse(bv[ok] >= med, "High_Meth", "Low_Meth"), levels = c("Low_Meth", "High_Meth"))
  sd_fit <- survdiff(Surv(clin_ok$OS_MONTHS[ok], clin_ok$OS_EVENT[ok]) ~ grp)
  lr_p <- 1 - pchisq(sd_fit$chisq, df = 1)
  cx <- coxph(Surv(clin_ok$OS_MONTHS[ok], clin_ok$OS_EVENT[ok]) ~ grp)
  data.table(gene = g, km_med_beta = round(med, 4), km_logrank_p = lr_p, km_hi_vs_lo_HR = round(exp(coef(cx)[1]), 3))
}))
prof <- merge(prof, km_stats, by = "gene", all.x = TRUE, sort = FALSE)
prof <- prof[match(cands, gene)]

fwrite(prof, file.path(OUT_DIR, "Candidate_14Genes_MultiCohort_Deep_Profile.tsv"), sep = "\t")
print(prof[, .(gene, Tier, direction, HR_RE = round(HR_RE, 2), is_EZH2_PRC2_target,
               TCGA_SD = round(TCGA_UTR5_SD, 3), TCGA_rho = round(TCGA_UTR5_rho_adj, 3),
               MDS_SD = round(MDS_UTR5_SD, 3), km_HR = km_hi_vs_lo_HR, km_p = signif(km_logrank_p, 3),
               ExVivo_Q = ExVivo_quadrant, Aim3_class = Aim3_rewire_class)])

cat("\n=== [2] Extracting Exact hg19 CpG Coordinates & Wet-Lab Bisulfite Target Windows (GPL13534) ===\n")
pmap <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/450K_probe_to_gene_compartment_map.tsv.gz"))
pmap_c <- pmap[gene %in% cands]
gpl_path <- "C:/omics_data_repos/GPL13534/非测序数据/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"
if (file.exists(gpl_path)) {
  # Skip header lines until IlmnID
  con <- gzfile(gpl_path, "rt")
  sk <- 0L
  while (TRUE) {
    ln <- readLines(con, n = 1, warn = FALSE)
    if (length(ln) == 0 || startsWith(ln, "IlmnID,")) break
    sk <- sk + 1L
  }
  close(con)
  gpl <- fread(gpl_path, skip = sk, select = c("IlmnID", "CHR", "MAPINFO", "Strand", "UCSC_RefGene_Group", "Relation_to_UCSC_CpG_Island", "Enhancer", "DHS"), showProgress = FALSE)
  cpg_coords <- merge(pmap_c, gpl, by.x = "probe", by.y = "IlmnID", all.x = TRUE)
  cpg_coords <- merge(tier_dt, cpg_coords, by = "gene", all.y = TRUE)
  cpg_coords <- cpg_coords[order(match(gene, cands), compartment, MAPINFO)]
  fwrite(cpg_coords, file.path(OUT_DIR, "Candidate_14Genes_CpG_Target_Coordinates_hg19.tsv"), sep = "\t")
  # Summarize recommended bisulfite amplicon window (UTR5_1stExon / Promoter_CGI) per candidate
  win_sum <- cpg_coords[compartment %in% c("UTR5_1stExon", "Promoter_CGI", "Promoter_NonCGI"), .(
    n_450K_probes = .N,
    chr = paste0("chr", CHR[1]),
    min_hg19 = min(MAPINFO, na.rm = TRUE),
    max_hg19 = max(MAPINFO, na.rm = TRUE),
    span_bp  = max(MAPINFO, na.rm = TRUE) - min(MAPINFO, na.rm = TRUE),
    cgi_relation = paste(unique(Relation_to_UCSC_CpG_Island[Relation_to_UCSC_CpG_Island != ""]), collapse = "/"),
    example_probes = paste(head(probe, 4), collapse = ",")
  ), by = .(gene, Tier, compartment)][order(match(gene, cands), compartment)]
  fwrite(win_sum, file.path(OUT_DIR, "Candidate_14Genes_Recommended_Bisulfite_Amplicon_Windows.tsv"), sep = "\t")
  cat(sprintf("Extracted %d exact 450K CpG coordinates across 14 candidate genes!\n", nrow(cpg_coords)))
  print(win_sum[compartment == "UTR5_1stExon", .(gene, chr, min_hg19, max_hg19, n_450K_probes, cgi_relation, example_probes)])
}

cat("\n=== [3] Generating Fig5A: Multi-Cohort Candidate Matrix + Methylation-Stratified KM OS Curves ===\n")
# Panel A: Standardized multi-cohort heatmap across 14 genes x 10 quantitative axes
hm_dt <- prof[, .(
  gene, Tier_Short,
  `1. Meta-Cox\nlog(HR)` = log(HR_RE) / 0.25,
  `2. TCGA AML\nUTR5 SD` = (TCGA_UTR5_SD - 0.05) / 0.12,
  `3. TCGA AML\nCis (-rho)` = -TCGA_UTR5_rho_adj / 0.45,
  `4. MDS CD34+\nUTR5 SD` = (MDS_UTR5_SD - 0.03) / 0.08,
  `5. Aim3 LSC-HSC\ndMeth` = Aim3_dMeth_LSC_vs_HSC / 0.20,
  `6. Aim3 LSC-HSC\ndExpr` = Aim3_dExpr_LSC_vs_HSC / 2.0,
  `7. ExVivo DAC\ndExpr` = ExVivo_dExpr_DAC / 0.40,
  `8. InVivo DAC\nd8 dEnh` = InVivoDAC_dEnh_d8 / 0.08,
  `9. InVivo AZA\nC1D8 dExpr` = InVivoAZA_dExpr_C1D8 / 0.30,
  `10. DNMT3A SC\ndProm` = scRRBS_DNMT3A_dProm / 0.08
)]

raw_lbl <- prof[, .(
  gene,
  `1. Meta-Cox\nlog(HR)` = sprintf("%.2f", HR_RE),
  `2. TCGA AML\nUTR5 SD` = sprintf("%.2f", TCGA_UTR5_SD),
  `3. TCGA AML\nCis (-rho)` = sprintf("%+.2f", TCGA_UTR5_rho_adj),
  `4. MDS CD34+\nUTR5 SD` = ifelse(is.na(MDS_UTR5_SD), "-", sprintf("%.2f", MDS_UTR5_SD)),
  `5. Aim3 LSC-HSC\ndMeth` = ifelse(is.na(Aim3_dMeth_LSC_vs_HSC), "-", sprintf("%+.2f", Aim3_dMeth_LSC_vs_HSC)),
  `6. Aim3 LSC-HSC\ndExpr` = ifelse(is.na(Aim3_dExpr_LSC_vs_HSC), "-", sprintf("%+.1f", Aim3_dExpr_LSC_vs_HSC)),
  `7. ExVivo DAC\ndExpr` = ifelse(is.na(ExVivo_dExpr_DAC), "-", sprintf("%+.2f", ExVivo_dExpr_DAC)),
  `8. InVivo DAC\nd8 dEnh` = ifelse(is.na(InVivoDAC_dEnh_d8), "-", sprintf("%+.2f", InVivoDAC_dEnh_d8)),
  `9. InVivo AZA\nC1D8 dExpr` = ifelse(is.na(InVivoAZA_dExpr_C1D8), "-", sprintf("%+.2f", InVivoAZA_dExpr_C1D8)),
  `10. DNMT3A SC\ndProm` = ifelse(is.na(scRRBS_DNMT3A_dProm), "-", sprintf("%+.2f", scRRBS_DNMT3A_dProm))
)]

hm_long <- melt(hm_dt, id.vars = c("gene", "Tier_Short"), variable.name = "Metric", value.name = "Z_val")
lbl_long <- melt(raw_lbl, id.vars = "gene", variable.name = "Metric", value.name = "Raw_Label")
hm_long <- merge(hm_long, lbl_long, by = c("gene", "Metric"))
hm_long[, Z_clip := pmax(-2.2, pmin(2.2, Z_val))]
hm_long[, gene := factor(gene, levels = rev(cands))]
hm_long[, Tier_Short := factor(Tier_Short, levels = c("Tier A: PRC2+DNAm Dual-Locked", "Tier B: Conserved Cis Switch", "Tier C: Methyl-Static Control"))]

p_hm <- ggplot(hm_long, aes(x = Metric, y = gene, fill = Z_clip)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = Raw_Label), size = 2.75, color = "black") +
  facet_grid(Tier_Short ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       na.value = "grey90", limits = c(-2.2, 2.2), name = "Scaled\nSignal") +
  theme_minimal(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        strip.text.y = element_text(angle = 0, face = "bold", hjust = 0),
        panel.grid = element_blank(), legend.position = "right") +
  labs(title = "A. 14 Priority Translational Candidate Loci Across 10 Bulk & Single-Cell Multi-Omics Axes",
       subtitle = "Cell labels display unscaled raw values (HR, Beta SD, Spearman rho, Delta Beta, or Delta Log2 Expression); Tier A are all functional AML PRC2/EZH2 targets (GSE248296)",
       x = NULL, y = NULL)

# Panel B: 4 Kaplan-Meier OS Curves stratified by UTR5_1stExon DNA Methylation (MPO, CD52, CALCRL, IFI44L)
km_genes <- c("MPO", "CD52", "CALCRL", "IFI44L")
km_plots <- lapply(km_genes, function(g) {
  bv <- as.numeric(utr_ok[g, ])
  ok <- is.finite(bv) & is.finite(clin_ok$OS_MONTHS) & !is.na(clin_ok$OS_EVENT)
  med <- median(bv[ok])
  df_k <- data.table(time = clin_ok$OS_MONTHS[ok], status = clin_ok$OS_EVENT[ok],
                     Meth_Group = factor(ifelse(bv[ok] >= med, "High Methylation", "Low Methylation"),
                                         levels = c("Low Methylation", "High Methylation")))
  fit <- survfit(Surv(time, status) ~ Meth_Group, data = df_k)
  sd_f <- survdiff(Surv(time, status) ~ Meth_Group, data = df_k)
  lr_p <- 1 - pchisq(sd_f$chisq, df = 1)
  cx <- coxph(Surv(time, status) ~ Meth_Group, data = df_k)
  hr <- exp(coef(cx)[1])
  # Build tidy step dataframe
  s_df <- data.table(
    time = fit$time, surv = fit$surv,
    group = rep(names(fit$strata), fit$strata)
  )
  s_df[, group := sub("^Meth_Group=", "", group)]
  # Add t=0 starting point
  t0 <- data.table(time = 0, surv = 1.0, group = unique(s_df$group))
  s_df <- rbind(t0, s_df)[order(group, time)]
  rho_g <- prof[gene == g, TCGA_UTR5_rho_adj]
  dir_g <- prof[gene == g, direction]
  ggplot(s_df, aes(x = time, y = surv, color = group)) +
    geom_step(linewidth = 1.05) +
    scale_color_manual(values = c("Low Methylation" = "#1F77B4", "High Methylation" = "#D62728")) +
    coord_cartesian(xlim = c(0, 72), ylim = c(0, 1)) +
    theme_classic(base_size = 9.0) +
    theme(legend.position = c(0.68, 0.85), legend.background = element_blank(),
          legend.title = element_blank(), legend.text = element_text(size = 8),
          plot.title = element_text(size = 9.5, face = "bold"),
          plot.subtitle = element_text(size = 8.5)) +
    labs(title = sprintf("%s (%s | rho=%.2f)", g, dir_g, rho_g),
         subtitle = sprintf("High vs Low Meth: HR=%.2f, p=%.4f", hr, lr_p),
         x = "Overall Survival (Months)", y = "Survival Probability")
})

p_km_grid <- wrap_plots(km_plots, ncol = 4)
p5A <- p_hm / p_km_grid + plot_layout(heights = c(1.65, 1))
ggsave(file.path(FIG_DIR, "Fig5A_Candidate_MultiCohort_Matrix_and_KM_Survival.pdf"), p5A, width = 15, height = 10.5)
ggsave(file.path(FIG_DIR, "Fig5A_Candidate_MultiCohort_Matrix_and_KM_Survival.png"), p5A, width = 15, height = 10.5, dpi = 300)

cat("\n=== [4] Generating Fig5B: 6 Showcase Loci — 9-Stage Hierarchy + Driver Polarity + SC Atlas ===\n")
show6 <- c("MLF1", "SLITRK5", "MPO", "CD52", "DPPA4", "DDIT4")
st9 <- fread(file.path(RES_BASE, "aim3_hierarchy/GSE63409_GSE63270_9stage_trajectories.tsv.gz"))
stages_ord <- c("Normal_HSC", "Normal_MPP", "Normal_LMPP", "Normal_CMP", "Normal_GMP", "Normal_MEP",
                "AML_LSC", "AML_LPC", "AML_Blast")

sub_st <- st9[gene %in% show6 & compartment == "UTR5_1stExon"]
sub_st[, stage := factor(stage, levels = stages_ord)]
sub_st[, gene := factor(gene, levels = show6)]
# Normalize expression per gene to [0, 1] for clean dual-curve overlay alongside Beta [0, 1]
sub_st[, expr_scaled := (mean_expr - min(mean_expr, na.rm = TRUE)) / pmax(max(mean_expr, na.rm = TRUE) - min(mean_expr, na.rm = TRUE), 0.1), by = gene]

dual_long <- melt(sub_st[, .(gene, stage, disease, `UTR5 Methylation (Beta)` = mean_meth, `Scaled mRNA Expression (0-1)` = expr_scaled)],
                  id.vars = c("gene", "stage", "disease"), variable.name = "Modality", value.name = "Value")

pB1 <- ggplot(dual_long, aes(x = stage, y = Value, color = Modality, group = interaction(Modality, disease))) +
  geom_vline(xintercept = 6.5, linetype = "dashed", color = "grey45") +
  geom_line(linewidth = 0.95) + geom_point(size = 2.0) +
  facet_wrap(~ gene, nrow = 1) +
  scale_color_manual(values = c("UTR5 Methylation (Beta)" = "#D62728", "Scaled mRNA Expression (0-1)" = "#1F77B4")) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.8), legend.position = "top") +
  labs(title = "A. Locus-Level Normal (HSC->MEP) vs AML (LSC->Blast) Methylation-Expression Trajectories (GSE63409 + GSE63270)",
       subtitle = "MLF1/SLITRK5/CD52/DPPA4 gain promoter/UTR5 DNAm & lose expression at AML transformation; MPO flips inversely; DDIT4 stays methylation-flat (~0.02)",
       x = NULL, y = "Beta Value / Scaled Expression", color = NULL)

# Panel B: Patient-level TCGA-LAML UTR5 Methylation by Epigenetic Driver Genotype (n=167 WUSTL curated)
drv_pts <- clin_ok[Epi_Group_Clean %in% c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(IDH/TET2)")]
drv_pts[, Epi_Group_Clean := factor(Epi_Group_Clean, levels = c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(IDH/TET2)"))]
drv_long <- rbindlist(lapply(show6, function(g) {
  if (!g %in% rownames(utr_ok)) return(NULL)
  data.table(gene = g, patientId = drv_pts$patientId, Epi_Group = drv_pts$Epi_Group_Clean,
             beta = as.numeric(utr_ok[g, drv_pts$patientId]))
}))
drv_long[, gene := factor(gene, levels = show6)]

pB2 <- ggplot(drv_long, aes(x = Epi_Group, y = beta, fill = Epi_Group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.62) +
  geom_jitter(width = 0.12, size = 0.7, alpha = 0.45) +
  facet_wrap(~ gene, nrow = 1) +
  scale_fill_manual(values = c("Hypo_Driver(DNMT3A_only)" = "#1F77B4", "Epigenetic_WT" = "grey75", "Hyper_Driver(IDH/TET2)" = "#D62728")) +
  scale_x_discrete(labels = c("DNMT3A", "WT", "IDH/TET2")) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "B. Opposing Epigenetic Driver Polarity at Single-Gene Resolution (TCGA-LAML WUSTL, n=167)",
       x = NULL, y = "UTR5_1stExon Methylation Beta", fill = NULL)

# Panel C: Zeng_2025 829,642 Single-Cell Normal vs AML Hierarchy Expression for the same 6 showcase loci
sc_h <- fread(file.path(RES_BASE, "aim1_aim3_scRNA/scRNA_hierarchy_Normal_vs_AML_summary.tsv.gz"))
cat("scRNA hierarchy columns:", paste(names(sc_h), collapse = ", "), "\n")
# Inspect stage & disease column names cleanly
st_col <- intersect(c("hierarchy_stage", "stage", "Hierarchy_Stage", "predicted_CellType", "cell_state", "lineage_stage"), names(sc_h))[1]
val_col <- intersect(c("mean_expr", "mean_lognorm", "expr_mean", "avg_expr"), names(sc_h))[1]
dis_col <- intersect(c("condition", "status", "NormalvsMalignant", "disease", "origin"), names(sc_h))[1]

if (!is.na(st_col) && !is.na(val_col) && !is.na(dis_col)) {
  sc6 <- sc_h[gene %in% show6]
  sc6[, gene := factor(gene, levels = show6)]
  pref_ord <- c("HSC", "MPP-MyLy", "MPP-MkEry", "LMPP", "Early GMP", "GMP-Neut", "GMP-Mono", "Early ProMono", "Late ProMono", "CD14 Mono", "MEP", "Pro-Erythroblast")
  sc6 <- sc6[get(st_col) %in% pref_ord]
  sc6[, Stage_F := factor(get(st_col), levels = pref_ord)]
  sc6[, Cond_Lbl := ifelse(get(dis_col) == "Normal_Healthy", "Normal Healthy", "AML Diagnosis")]
  pB3 <- ggplot(sc6, aes(x = Stage_F, y = get(val_col), color = Cond_Lbl, group = Cond_Lbl)) +
    geom_line(linewidth = 0.95) + geom_point(size = 1.9) +
    facet_wrap(~ gene, nrow = 1, scales = "free_y") +
    scale_color_manual(values = c("Normal Healthy" = "#2CA02C", "AML Diagnosis" = "#D62728")) +
    theme_classic(base_size = 9.5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5), legend.position = "top") +
    labs(title = "C. Single-Cell Normal vs AML Hierarchy Expression Across 829,642 Cells (Zeng 2025 Meta-Atlas)",
         x = NULL, y = "Mean Single-Cell Expression", color = NULL)
  p5B <- pB1 / pB2 / pB3 + plot_layout(heights = c(1.1, 0.95, 1.05))
  h_fig <- 11.5
} else {
  p5B <- pB1 / pB2 + plot_layout(heights = c(1.15, 1))
  h_fig <- 8.2
}

ggsave(file.path(FIG_DIR, "Fig5B_Candidate_Hierarchy_Trajectories_Drivers_and_Kinetics.pdf"), p5B, width = 15, height = h_fig)
ggsave(file.path(FIG_DIR, "Fig5B_Candidate_Hierarchy_Trajectories_Drivers_and_Kinetics.png"), p5B, width = 15, height = h_fig, dpi = 300)
cat("\nDONE Step 2 Candidate Deep Profiling & Fig5A/Fig5B!\n")
