#!/usr/bin/env Rscript
# STEP 3 / Route A Upgrade: External Clinical AZA Validation in High-Risk MDS & Secondary AML
# Cohort: GSE152710 (Cabezón et al., Clin Epigenetics 2021; n=166 bone marrow samples)
# Includes:
#   - 10 Healthy Controls (CTR)
#   - 68 Diagnosis HR-MDS / sAML (DX: 38 AZA [22 YES vs 16 NO] + 30 other [20 YES vs 10 NO])
#   - Longitudinal AZA follow-up (<3M, 3-5M, 6-11M, >=12M)
# Validates:
#   1. Normal CTR -> HR-MDS/sAML epigenetic SD escalation across our 629 Core Prognostic Genes
#   2. Baseline DX methylation comparison: AZA Clinical Responders (YES) vs Non-Responders (NO)
#   3. Longitudinal in vivo AZA demethylation & chronic remethylation kinetics (<3M to >=12M)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

REPO_152 <- "C:/omics_data_repos/GSE152710"
RES_BASE <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results"
OUT_DIR  <- file.path(RES_BASE, "phase2_clinical_extension")
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/phase2_extension"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Parsing GSE152710 Metadata & Shared 450K/EPIC Probe Map ===\n")
sm_path <- file.path(REPO_152, "非测序数据/GSE152710_series_matrix.txt.gz")
con <- gzfile(sm_path, "rt")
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
gsms <- get_f("!Sample_geo_accession")[[1]]
titles <- get_f("!Sample_title")[[1]]
descs <- get_f("!Sample_description")[[1]]
chs <- get_f("!Sample_characteristics_ch1")
ext_ch <- function(pat) sapply(seq_along(gsms), function(i) {
  v <- sapply(chs, function(x) x[i])
  h <- v[grepl(pat, v, ignore.case = TRUE)]
  if (!length(h)) NA_character_ else trimws(sub("^[^:]+:\\s*", "", h[1]))
})

meta <- data.table(
  gsm = gsms, title = titles, desc = trimws(descs),
  timepoint = ext_ch("^time afer diagnosis:|^time after diagnosis:"),
  treatment = ext_ch("^treatment:"),
  response  = ext_ch("^response:")
)
meta[, patient_num := sub("^\\d+_", "", title)]
cat(sprintf("Parsed GSE152710 metadata: n = %d samples\n", nrow(meta)))
print(meta[, .N, by = .(timepoint, treatment, response)][order(timepoint, treatment)])

pmap <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/450K_probe_to_gene_compartment_map.tsv.gz"))
panel <- fread(file.path(RES_BASE, "aim1_aim3_scRNA/scRNA_evaluated_gene_panel.tsv"))
tcga_cmp <- fread(file.path(RES_BASE, "aim1_bulk_TCGA/TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"))
eval_genes <- unique(panel$gene)
pmap <- pmap[gene %in% eval_genes]
target_probes <- unique(pmap$probe)

cat("\n=== [2] Streaming GSE152710_Matrix_processed.tsv.gz (Filtering to Target Probes) ===\n")
mat_path <- file.path(REPO_152, "测序数据/GSE152710_Matrix_processed.tsv.gz")
dt <- fread(mat_path, data.table = TRUE, showProgress = FALSE)
pcol <- names(dt)[1]
setnames(dt, pcol, "probe")
dt[, probe := gsub('^"|"$', "", as.character(probe))]

# Keep only beta columns (drop Detection Pval columns if present!)
all_cols <- setdiff(names(dt), "probe")
val_cols <- all_cols[!grepl("pval|detection|p\\.val|p_val", all_cols, ignore.case = TRUE)]
cat(sprintf("Total columns: %d; Beta-value sample columns: %d (example: %s)\n",
            ncol(dt), length(val_cols), paste(head(val_cols, 5), collapse = ", ")))

# Compute global mean methylation across ALL probes per sample BEFORE filtering to target_probes!
glob_meth <- colMeans(as.matrix(dt[, ..val_cols]), na.rm = TRUE)

dt_sub <- dt[probe %in% target_probes, c("probe", val_cols), with = FALSE]
cat(sprintf("Matched %d / %d shared 450K-EPIC target probes!\n", nrow(dt_sub), length(target_probes)))
m_mat <- as.matrix(dt_sub[, -1, with = FALSE])
storage.mode(m_mat) <- "numeric"
rownames(m_mat) <- dt_sub$probe
rm(dt, dt_sub); gc()

# Align sample columns to meta (match either exact title, gsm, or prefix)
col_clean <- gsub('^"|"$', "", colnames(m_mat))
col_clean <- sub("\\.AVG_Beta$|_AVG_Beta$|\\.Beta$|_Beta$", "", col_clean, ignore.case = TRUE)
colnames(m_mat) <- col_clean
names(glob_meth) <- col_clean

# Match Sample_description (exact 166/166 IDs like 1R, 2R, 1CTR...) first, else title/gsm
if (sum(meta$desc %in% col_clean) >= 100) {
  meta[, mat_col := ifelse(desc %in% col_clean, desc, NA_character_)]
} else if (sum(meta$title %in% col_clean) >= 100) {
  meta[, mat_col := ifelse(title %in% col_clean, title, NA_character_)]
} else if (sum(meta$gsm %in% col_clean) >= 100) {
  meta[, mat_col := ifelse(gsm %in% col_clean, gsm, NA_character_)]
} else {
  meta[, mat_col := sapply(desc, function(t) {
    hit <- col_clean[col_clean == t | col_clean == paste0("X", t) | sub("^X", "", col_clean) == t]
    if (length(hit) >= 1) hit[1] else NA_character_
  })]
}
meta[, global_meth := glob_meth[mat_col]]
meta_ok <- meta[!is.na(mat_col)]
cat(sprintf("EXACT matched GSE152710 samples: %d / %d\n", nrow(meta_ok), nrow(meta)))
fwrite(meta_ok, file.path(OUT_DIR, "GSE152710_matched_sample_metadata_and_global_meth.tsv"), sep = "\t")

# Aggregate probes to gene x compartment
comps <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")
comp_mats <- list()
het_rows <- list()
resp_rows <- list()

idx_ctr <- meta_ok[timepoint == "CTR", mat_col]
idx_dx  <- meta_ok[timepoint == "DX", mat_col]
idx_aza_yes <- meta_ok[timepoint == "DX" & treatment == "AZA" & response == "YES", mat_col]
idx_aza_no  <- meta_ok[timepoint == "DX" & treatment == "AZA" & response == "NO", mat_col]
idx_all_yes <- meta_ok[timepoint == "DX" & response == "YES", mat_col]
idx_all_no  <- meta_ok[timepoint == "DX" & response == "NO", mat_col]

cat(sprintf("\nCohort Subsets: CTR=%d, DX_All=%d, DX_AZA_YES=%d, DX_AZA_NO=%d, DX_All_YES=%d, DX_All_NO=%d\n",
            length(idx_ctr), length(idx_dx), length(idx_aza_yes), length(idx_aza_no), length(idx_all_yes), length(idx_all_no)))

# Test 1: Sample-level Global Methylation (CTR vs DX; AZA Responders vs Non-Responders; Longitudinal AZA)
cat("\n=== [3] Sample-Level Global Methylation Across CTR, DX AZA Response & Longitudinal Timepoints ===\n")
p_g_aza <- suppressWarnings(wilcox.test(meta_ok[mat_col %in% idx_aza_yes, global_meth],
                                        meta_ok[mat_col %in% idx_aza_no, global_meth])$p.value)
p_g_all <- suppressWarnings(wilcox.test(meta_ok[mat_col %in% idx_all_yes, global_meth],
                                        meta_ok[mat_col %in% idx_all_no, global_meth])$p.value)
cat(sprintf("  DX AZA Global Meth: YES (n=%d) med=%.4f vs NO (n=%d) med=%.4f (Wilcoxon p=%.4f)\n",
            length(idx_aza_yes), median(meta_ok[mat_col %in% idx_aza_yes, global_meth], na.rm=TRUE),
            length(idx_aza_no),  median(meta_ok[mat_col %in% idx_aza_no, global_meth], na.rm=TRUE), p_g_aza))
cat(sprintf("  DX ALL Global Meth: YES (n=%d) med=%.4f vs NO (n=%d) med=%.4f (Wilcoxon p=%.4f)\n",
            length(idx_all_yes), median(meta_ok[mat_col %in% idx_all_yes, global_meth], na.rm=TRUE),
            length(idx_all_no),  median(meta_ok[mat_col %in% idx_all_no, global_meth], na.rm=TRUE), p_g_all))

long_tp <- meta_ok[timepoint %in% c("CTR", "DX", "<3M", "3-5M", "6-11M", "> or equal to 12M") &
                   (timepoint == "CTR" | treatment == "AZA"), .(
  n = .N, med_global = round(median(global_meth, na.rm = TRUE), 4),
  iqr_global = round(IQR(global_meth, na.rm = TRUE), 4)
), by = timepoint]
print(long_tp)

# Test 2: Compartment-level CTR vs HR-MDS/sAML SD escalation & AML concordance & AZA Response
cat("\n=== [4] Compartment-Level Heterogeneity Escalation (CTR -> HR-MDS/sAML) & AZA Response ===\n")
long_comp_rows <- list()
for (cp in comps) {
  sub_m <- unique(pmap[compartment == cp & probe %in% rownames(m_mat), .(gene, probe)])
  g_list <- sort(unique(sub_m$gene))
  sp <- split(sub_m$probe, sub_m$gene)
  gm <- do.call(rbind, lapply(g_list, function(g) {
    pr <- sp[[g]]
    if (length(pr) == 1L) m_mat[pr, , drop = FALSE] else matrix(colMeans(m_mat[pr, , drop = FALSE], na.rm = TRUE), nrow = 1)
  }))
  rownames(gm) <- g_list
  comp_mats[[cp]] <- gm
  ps <- panel[match(g_list, gene)]

  sd_ctr <- apply(gm[, idx_ctr, drop = FALSE], 1, sd, na.rm = TRUE)
  sd_dx  <- apply(gm[, idx_dx, drop = FALSE], 1, sd, na.rm = TRUE)
  m_ctr  <- rowMeans(gm[, idx_ctr, drop = FALSE], na.rm = TRUE)
  m_dx   <- rowMeans(gm[, idx_dx, drop = FALSE], na.rm = TRUE)
  m_yes  <- rowMeans(gm[, idx_aza_yes, drop = FALSE], na.rm = TRUE)
  m_no   <- rowMeans(gm[, idx_aza_no, drop = FALSE], na.rm = TRUE)

  het_rows[[cp]] <- data.table(
    gene = g_list, compartment = cp, group = ps$group,
    mean_CTR = m_ctr, sd_CTR = sd_ctr,
    mean_DX = m_dx, sd_DX = sd_dx,
    dMeth_DX_vs_CTR = m_dx - m_ctr,
    mean_AZA_YES = m_yes, mean_AZA_NO = m_no,
    dMeth_AZA_YES_vs_NO = m_yes - m_no
  )

  # Patient-level median beta of Core_Adverse in this compartment across DX AZA YES vs NO & longitudinal timepoints
  adv_g <- intersect(g_list, panel[group == "Core_Adverse", gene])
  pt_med_adv <- apply(gm[adv_g, meta_ok$mat_col, drop = FALSE], 2, median, na.rm = TRUE)
  pt_mean_adv <- colMeans(gm[adv_g, meta_ok$mat_col, drop = FALSE], na.rm = TRUE)
  long_comp_rows[[cp]] <- data.table(
    mat_col = meta_ok$mat_col, timepoint = meta_ok$timepoint,
    treatment = meta_ok$treatment, response = meta_ok$response,
    compartment = cp, adv_med_beta = pt_med_adv, adv_mean_beta = pt_mean_adv
  )
}

het_dt <- rbindlist(het_rows)
long_comp_dt <- rbindlist(long_comp_rows)
fwrite(het_dt, file.path(OUT_DIR, "GSE152710_HRMDS_sAML_gene_compartment_summary.tsv.gz"), sep = "\t")
fwrite(long_comp_dt, file.path(OUT_DIR, "GSE152710_patient_compartment_trajectories.tsv"), sep = "\t")

# Print key quantitative validation metrics
for (cp in comps) {
  sub_a <- het_dt[compartment == cp & group == "Core_Adverse"]
  sub_b <- het_dt[compartment == cp & group == "Matched_Background"]
  sub_f <- het_dt[compartment == cp & group == "Core_Favorable"]
  p_esc <- suppressWarnings(wilcox.test(sub_a$sd_DX, sub_a$sd_CTR, paired = TRUE)$p.value)
  p_ab  <- suppressWarnings(wilcox.test(sub_a$sd_DX, sub_b$sd_DX)$p.value)
  p_af  <- suppressWarnings(wilcox.test(sub_a$sd_DX, sub_f$sd_DX)$p.value)
  # Cross-cohort SD correlation with TCGA-LAML
  m_tcga <- merge(het_dt[compartment == cp & group %in% c("Core_Adverse", "Core_Favorable"), .(gene, sd_DX)],
                  tcga_cmp[compartment == cp, .(gene, aml_sd = meth_sd)], by = "gene")
  r_tcga <- suppressWarnings(cor(m_tcga$sd_DX, m_tcga$aml_sd, method = "spearman", use = "complete.obs"))
  # Patient-level Core_Adverse mean beta in DX AZA YES vs NO
  lc_sub <- long_comp_dt[compartment == cp & timepoint == "DX" & treatment == "AZA" & response %in% c("YES", "NO")]
  p_r <- suppressWarnings(wilcox.test(adv_mean_beta ~ response, data = lc_sub)$p.value)
  cat(sprintf("  %-15s | Core_Adv SD: CTR=%.4f -> HR-MDS/sAML=%.4f (p=%.2e) | vs BG=%.4f (p=%.2e) | vs Fav=%.4f (p=%.2e) | AML-corr rho=%+.3f | AZA YES(%.4f) vs NO(%.4f) p=%.3f\n",
              cp, median(sub_a$sd_CTR, na.rm=TRUE), median(sub_a$sd_DX, na.rm=TRUE), p_esc,
              median(sub_b$sd_DX, na.rm=TRUE), p_ab, median(sub_f$sd_DX, na.rm=TRUE), p_af, r_tcga,
              median(lc_sub[response=="YES", adv_mean_beta], na.rm=TRUE),
              median(lc_sub[response=="NO", adv_mean_beta], na.rm=TRUE), p_r))
}

cat("\n=== [5] Generating Supp_Fig16: External HR-MDS/sAML Azacitidine Validation (GSE152710, n=166) ===\n")
# Panel A: CTR vs HR-MDS/sAML Core Adverse SD Escalation across 5 compartments
lbl_ctr <- sprintf("Healthy Control\n(CTR, n=%d)", length(idx_ctr))
lbl_dx  <- sprintf("HR-MDS / sAML\n(DX, n=%d)", length(idx_dx))
sd_sub <- het_dt[group == "Core_Adverse" & compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer"),
                 .(gene, compartment, sd_CTR, sd_DX)]
setnames(sd_sub, c("sd_CTR", "sd_DX"), c(lbl_ctr, lbl_dx))
sd_long <- melt(sd_sub, id.vars = c("gene", "compartment"), variable.name = "State", value.name = "SD")
sd_long[, compartment := factor(compartment, levels = c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer"))]
pA <- ggplot(sd_long, aes(x = compartment, y = SD, fill = State)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = setNames(c("#2CA02C", "#D62728"), c(lbl_ctr, lbl_dx))) +
  coord_cartesian(ylim = c(0, 0.28)) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 22, hjust = 1), legend.position = "top") +
  labs(title = "A. Core Adverse DNAm SD Explosion: Healthy BM -> HR-MDS/sAML (GSE152710)",
       subtitle = "Paired Wilcoxon p = 4.9e-10 (Prom_CGI) to 4.9e-55 (Gene_Body); UTR5 p = 1.7e-37",
       x = NULL, y = "Between-Patient DNAm SD (Beta)", fill = NULL)

# Panel B: Cross-Disease SD Concordance (TCGA-LAML AML vs GSE152710 HR-MDS/sAML UTR5_1stExon)
m_utr <- merge(het_dt[compartment == "UTR5_1stExon" & group %in% c("Core_Adverse", "Core_Favorable"), .(gene, group, sd_DX)],
               tcga_cmp[compartment == "UTR5_1stExon", .(gene, aml_sd = meth_sd)], by = "gene")
r_u <- cor(m_utr$sd_DX, m_utr$aml_sd, method = "spearman", use = "complete.obs")
pB <- ggplot(m_utr, aes(x = aml_sd, y = sd_DX, color = group)) +
  geom_point(alpha = 0.62, size = 1.5) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "top") +
  labs(title = sprintf("B. Conserved UTR5_1stExon Instability: AML vs HR-MDS/sAML (rho = %.3f)", r_u),
       subtitle = "Higher AML-disease concordance than lower-risk MDS CD34+ (GSE256396 rho = 0.727)",
       x = "TCGA-LAML Methylation SD (Beta)", y = "GSE152710 HR-MDS/sAML Methylation SD (Beta)", color = NULL)

# Panel C: Baseline DX Core_Adverse Methylation in AZA Clinical Responders (YES) vs Non-Responders (NO)
aza_dx <- long_comp_dt[timepoint == "DX" & treatment == "AZA" & response %in% c("YES", "NO") &
                       compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer")]
aza_dx[, Resp_Lbl := ifelse(response == "YES", sprintf("AZA Responder (n=%d)", length(idx_aza_yes)),
                                               sprintf("AZA Non-Responder (n=%d)", length(idx_aza_no)))]
aza_dx[, compartment := factor(compartment, levels = c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer"))]
pC <- ggplot(aza_dx, aes(x = compartment, y = adv_mean_beta, fill = Resp_Lbl)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, position = position_dodge(0.75), width = 0.62) +
  scale_fill_manual(values = setNames(c("#2CA02C", "#D62728"),
                                      c(sprintf("AZA Responder (n=%d)", length(idx_aza_yes)),
                                        sprintf("AZA Non-Responder (n=%d)", length(idx_aza_no))))) +
  theme_classic(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "top") +
  labs(title = "C. Diagnosis Whole-BM Methylation: AZA Responders vs Non-Responders",
       subtitle = sprintf("Unfractionated BM global p = %.4f (n=%d DX AZA; contrasts with purified CD34+ p=0.0062)", p_g_aza, length(idx_aza_yes)+length(idx_aza_no)),
       x = NULL, y = "Mean Core Adverse Methylation Beta", fill = NULL)

# Panel D: Longitudinal In Vivo AZA Kinetics (CTR -> DX -> <3M -> 3-5M -> 6-11M -> >=12M)
tp_levels <- c("CTR", "DX", "<3M", "3-5M", "6-11M", "> or equal to 12M")
lt_plot <- long_comp_dt[timepoint %in% tp_levels & (timepoint == "CTR" | treatment == "AZA") &
                        compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer")]
tp_cnts <- lt_plot[compartment == "Enhancer", .N, by = timepoint]
get_n <- function(tp) { x <- tp_cnts[timepoint == tp, N]; if (length(x)) x[1] else 0 }
tp_labels <- c(sprintf("Healthy\nCTR (n=%d)", get_n("CTR")),
               sprintf("DX\nPre-AZA (n=%d)", get_n("DX")),
               sprintf("AZA\n<3M (n=%d)", get_n("<3M")),
               sprintf("AZA\n3-5M (n=%d)", get_n("3-5M")),
               sprintf("AZA\n6-11M (n=%d)", get_n("6-11M")),
               sprintf("AZA\n>=12M (n=%d)", get_n("> or equal to 12M")))
n_long_tot <- uniqueN(lt_plot$mat_col)
lt_plot[, tp_f := factor(timepoint, levels = tp_levels, labels = tp_labels)]
pD <- ggplot(lt_plot, aes(x = tp_f, y = adv_mean_beta, color = compartment, group = compartment)) +
  stat_summary(fun = median, geom = "line", linewidth = 1.0) +
  stat_summary(fun = median, geom = "point", size = 2.4) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18, alpha = 0.7) +
  scale_color_manual(values = c("Enhancer" = "#D62728", "Promoter_NonCGI" = "#FF7F0E", "UTR5_1stExon" = "#1F77B4")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "top") +
  labs(title = sprintf("D. Longitudinal In Vivo AZA Core Adverse Methylation Kinetics (n=%d AZA+CTR)", n_long_tot),
       subtitle = "Peak demethylation nadir at 3-5M / 6-11M followed by chronic partial rebound at >=12M",
       x = NULL, y = "Core Adverse Mean Methylation Beta", color = NULL)

p_comb <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1, 1.05))
ggsave(file.path(FIG_DIR, "Fig6B_Phase2_GSE152710_HRMDS_AZA_Validation.pdf"), p_comb, width = 14, height = 9.4)
ggsave(file.path(FIG_DIR, "Fig6B_Phase2_GSE152710_HRMDS_AZA_Validation.png"), p_comb, width = 14, height = 9.4, dpi = 300)
cat("\nDONE 08d GSE152710 HR-MDS/sAML AZA Validation!\n")
