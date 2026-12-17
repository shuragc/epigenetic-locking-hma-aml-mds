#!/usr/bin/env Rscript
# STEP 3 (Phase 2 Open-Access Clinical Combination-Therapy Translation)
# Cohort: Finland_VENHMA (113 clinical primary AML patients treated with Venetoclax + HMA; 74 with RNA-seq)
# Tests:
#   1. Do our Aim 1 Epigenetic Coupling Signatures (Core_Adverse_Coupled vs Core_Adverse_Uncoupled vs
#      PRC2_DualLocked vs Core_Favorable) predict Venetoclax + HMA clinical response (CR/CRi vs RD) and OS?
#   2. How do epigenetic driver mutations (DNMT3A, IDH1/2, TET2, EZH2, ASXL1, TP53) & LSC immunophenotype
#      (CD34+CD38-) interact with these epigenetic signatures under Ven+HMA?
#   3. Single-gene validation of our 14 Step 2 Priority Candidates in Ven+HMA clinical outcomes!

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(org.Hs.eg.db)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

REPO_VEN <- "C:/omics_data_repos/Finland_VENHMA"
RES_BASE <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results"
OUT_DIR  <- file.path(RES_BASE, "phase2_clinical_extension")
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/phase2_extension"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading Finland_VENHMA Clinical Annotations & Log2CPM Expression ===\n")
clin <- as.data.table(read_excel(file.path(REPO_VEN, "非测序数据/File1_Cohort_annotation_113pts.xlsx")))
expr_df <- as.data.table(read_excel(file.path(REPO_VEN, "测序数据/File2_Log2CPM_filteredgenes_74pts.xlsx")))
setnames(expr_df, 1, "ENSG")
expr_df[, ENSG_clean := sub("\\..*$", "", as.character(ENSG))]

# Map ENSEMBL -> SYMBOL via org.Hs.eg.db
mp <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(expr_df$ENSG_clean),
                                             keytype = "ENSEMBL", columns = "SYMBOL"))
mp <- as.data.table(mp)[!is.na(SYMBOL) & SYMBOL != ""][!duplicated(ENSEMBL)]
expr_df <- merge(expr_df, mp, by.x = "ENSG_clean", by.y = "ENSEMBL")
s_cols <- setdiff(names(expr_df), c("ENSG", "ENSG_clean", "SYMBOL"))
# Collapse duplicate symbols by mean
expr_g <- expr_df[, lapply(.SD, mean, na.rm = TRUE), by = SYMBOL, .SDcols = s_cols]
expr_mat <- as.matrix(expr_g[, -1, with = FALSE])
rownames(expr_mat) <- expr_g$SYMBOL
colnames(expr_mat) <- as.character(colnames(expr_mat))

clin[, subj_id := as.character(Study_subject)]
common_pts <- intersect(clin$subj_id, colnames(expr_mat))
clin_rna <- clin[match(common_pts, subj_id)]
expr_mat <- expr_mat[, common_pts, drop = FALSE]
cat(sprintf("Matched Finland_VENHMA RNA-seq + Clinical patients: n = %d (genes = %d)\n", ncol(expr_mat), nrow(expr_mat)))

clin_rna[, OS_EVENT := ifelse(tolower(status) == "dead", 1L, ifelse(tolower(status) == "alive", 0L, NA_integer_))]
clin_rna[, OS_MONTHS := as.numeric(OS_time_months)]
clin_rna[, is_Resp := ifelse(tolower(Response_group) == "responder", 1L,
                             ifelse(tolower(Response_group) == "refractory", 0L, NA_integer_))]
cat("Response_group breakdown:\n"); print(table(clin_rna$Response_group, useNA = "ifany"))
cat("Best_response_VEN/HMA breakdown:\n"); print(table(clin_rna$`Best_response_VEN/HMA`, useNA = "ifany"))

# Define Clean Epigenetic Driver Polarity in Finland_VENHMA
clin_rna[, is_DNMT3A := DNMT3A == "Yes"]
clin_rna[, is_IDH_TET2 := IDH1 == "Yes" | IDH2 == "Yes" | TET2 == "Yes"]
clin_rna[, is_TP53 := TP53 == "Yes"]
clin_rna[, is_EZH2_ASXL1 := EZH2 == "Yes" | ASXL1 == "Yes"]
clin_rna[, Epi_Group := fcase(
  is_DNMT3A & !is_IDH_TET2, "DNMT3A_only",
  is_IDH_TET2 & !is_DNMT3A, "IDH_TET2",
  !is_DNMT3A & !is_IDH_TET2, "Epi_WT",
  is_DNMT3A & is_IDH_TET2, "Dual_DNMT3A_IDH_TET2",
  default = NA_character_
)]
cat("Epigenetic driver breakdown:\n"); print(table(clin_rna$Epi_Group, useNA = "ifany"))

cat("\n=== [2] Scoring Aim 1 / Aim 3 / Step 2 Epigenetic Signatures in Finland_VENHMA ===\n")
master <- fread(file.path(RES_BASE, "MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv"))
cand14 <- fread(file.path(RES_BASE, "step2_candidates/Candidate_14Genes_MultiCohort_Deep_Profile.tsv"))

# Z-score each gene across the 74 patients
z_mat <- t(scale(t(expr_mat)))
z_mat[!is.finite(z_mat)] <- 0

score_sig <- function(gset) {
  g_ok <- intersect(gset, rownames(z_mat))
  if (length(g_ok) < 3) return(rep(NA_real_, ncol(z_mat)))
  colMeans(z_mat[g_ok, , drop = FALSE], na.rm = TRUE)
}

sig_defs <- list(
  Core_Adverse_All        = master[direction == "Adverse", gene],
  Core_Adverse_Coupled    = master[direction == "Adverse" & TCGA_coupling_class %in% c("Classic_Negative_Coupled", "Dual_Opposing_Coupled"), gene],
  Core_Adverse_Uncoupled  = master[direction == "Adverse" & TCGA_coupling_class == "Epigenetically_Uncoupled", gene],
  Core_Favorable_All      = master[direction == "Favorable", gene],
  PRC2_EZH2_Adverse       = master[direction == "Adverse" & is_EZH2_PRC2_target == TRUE, gene],
  Aim3_HyperSilenced_Adv  = master[direction == "Adverse" & Aim3_rewire_class == "Concordant_Hyper_Silencing", gene],
  Aim3_TFStatic_Adv       = master[direction == "Adverse" & Aim3_rewire_class == "TF_Driven_Methyl_Static", gene],
  TierA_PRC2_DualLocked   = cand14[Tier == "TierA_PRC2_DualLocked", gene],
  TierB_CisSwitch_Adv     = cand14[Tier == "TierB_Conserved_CisSwitch" & direction == "Adverse", gene]
)

sig_res <- list()
for (sn in names(sig_defs)) {
  sc <- score_sig(sig_defs[[sn]])
  clin_rna[[paste0("sig_", sn)]] <- sc
  # Test Response (Refractory vs Responder) via Wilcoxon + AUC
  ok_r <- !is.na(clin_rna$is_Resp) & is.finite(sc)
  sc_resp <- sc[ok_r & clin_rna$is_Resp == 1]
  sc_ref  <- sc[ok_r & clin_rna$is_Resp == 0]
  wt <- suppressWarnings(wilcox.test(sc_ref, sc_resp))
  # AUC for predicting Refractory (high score -> refractory)
  auc_ref <- as.numeric(wt$statistic) / (length(sc_ref) * length(sc_resp))
  # Test OS via univariate Cox (per 1 SD of signature)
  ok_s <- is.finite(clin_rna$OS_MONTHS) & !is.na(clin_rna$OS_EVENT) & is.finite(sc)
  sc_z <- as.numeric(scale(sc[ok_s]))
  cx <- coxph(Surv(clin_rna$OS_MONTHS[ok_s], clin_rna$OS_EVENT[ok_s]) ~ sc_z)
  cs <- summary(cx)$coefficients[1, ]
  # Also TP53-adjusted Cox!
  cx_adj <- coxph(Surv(clin_rna$OS_MONTHS[ok_s], clin_rna$OS_EVENT[ok_s]) ~ sc_z + clin_rna$is_TP53[ok_s])
  cs_adj <- summary(cx_adj)$coefficients[1, ]
  sig_res[[sn]] <- data.table(
    signature = sn, n_genes_avail = length(intersect(sig_defs[[sn]], rownames(z_mat))),
    med_Responder = round(median(sc_resp), 3), med_Refractory = round(median(sc_ref), 3),
    wilcox_p_Ref_vs_Resp = wt$p.value, AUC_Refractory = round(auc_ref, 3),
    OS_HR_perSD = round(exp(cs["coef"]), 3), OS_p = cs["Pr(>|z|)"],
    OS_HR_TP53adj = round(exp(cs_adj["coef"]), 3), OS_p_TP53adj = cs_adj["Pr(>|z|)"]
  )
}
sig_tab <- rbindlist(sig_res)
print(sig_tab)
fwrite(sig_tab, file.path(OUT_DIR, "Finland_VENHMA_Epigenetic_Signatures_Response_and_OS.tsv"), sep = "\t")
fwrite(clin_rna, file.path(OUT_DIR, "Finland_VENHMA_74pts_Clinical_and_Scores.tsv"), sep = "\t")

# Single-gene Ven+HMA validation for all 14 Step 2 Priority Candidates
cat("\n=== [3] 14 Priority Candidates in Clinical Venetoclax + HMA (Finland_VENHMA, n=74) ===\n")
c14_res <- rbindlist(lapply(cand14$gene, function(g) {
  if (!g %in% rownames(expr_mat)) return(data.table(gene = g, in_cohort = FALSE))
  v <- as.numeric(expr_mat[g, ])
  ok_r <- !is.na(clin_rna$is_Resp) & is.finite(v)
  wt <- suppressWarnings(wilcox.test(v[ok_r & clin_rna$is_Resp == 0], v[ok_r & clin_rna$is_Resp == 1]))
  d_ref <- median(v[ok_r & clin_rna$is_Resp == 0]) - median(v[ok_r & clin_rna$is_Resp == 1])
  ok_s <- is.finite(clin_rna$OS_MONTHS) & !is.na(clin_rna$OS_EVENT) & is.finite(v)
  cx <- coxph(Surv(clin_rna$OS_MONTHS[ok_s], clin_rna$OS_EVENT[ok_s]) ~ scale(v[ok_s]))
  cs <- summary(cx)$coefficients[1, ]
  data.table(gene = g, in_cohort = TRUE, Tier = cand14[gene == g, Tier],
             dExpr_Refractory_vs_Resp = round(d_ref, 3), p_resp = wt$p.value,
             OS_HR_perSD = round(exp(cs["coef"]), 3), OS_p = cs["Pr(>|z|)"])
}), fill = TRUE)
print(c14_res)
fwrite(c14_res, file.path(OUT_DIR, "Finland_VENHMA_14Candidates_Validation.tsv"), sep = "\t")

# Check Epigenetic Driver Polarity -> Ven+HMA Response & Signature levels
cat("\n=== [4] Epigenetic Drivers & LSC Phenotype vs Ven+HMA Clinical Outcome ===\n")
print(clin_rna[!is.na(Epi_Group), .(
  n = .N,
  CR_CRi_pct = round(100 * mean(is_Resp, na.rm = TRUE), 1),
  med_OS = round(median(OS_MONTHS, na.rm = TRUE), 1),
  med_Coupled_Adv = round(median(sig_Core_Adverse_Coupled, na.rm = TRUE), 3),
  med_Uncoupled_Adv = round(median(sig_Core_Adverse_Uncoupled, na.rm = TRUE), 3)
), by = Epi_Group])

cat("\n=== [5] Generating Fig6A: Clinical Venetoclax + HMA Translation (Finland_VENHMA, n=74) ===\n")
# Panel A: Forest plot of OS HR (univariate & TP53-adjusted) across Epigenetic Signatures
s_plot <- sig_tab[signature %in% c("Core_Adverse_Coupled", "Core_Adverse_Uncoupled", "PRC2_EZH2_Adverse",
                                    "Aim3_HyperSilenced_Adv", "Aim3_TFStatic_Adv", "Core_Favorable_All")]
s_plot[, label := fcase(
  signature == "Core_Adverse_Coupled",   "Core Adverse: Cis-Coupled (n=173)",
  signature == "Core_Adverse_Uncoupled", "Core Adverse: Uncoupled (n=143)",
  signature == "PRC2_EZH2_Adverse",      "PRC2/EZH2 Dual-Locked Adverse",
  signature == "Aim3_HyperSilenced_Adv", "Aim 3 LSC Hypermethylated Adverse",
  signature == "Aim3_TFStatic_Adv",      "Aim 3 TF-Static JAK-STAT Adverse",
  signature == "Core_Favorable_All",     "Core Favorable Signature"
)]
s_plot[, label := factor(label, levels = rev(label))]
pA <- ggplot(s_plot, aes(x = label, y = OS_HR_perSD, fill = OS_HR_perSD > 1)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45") +
  geom_col(width = 0.62, alpha = 0.88) +
  geom_text(aes(label = sprintf("HR=%.2f (p=%.3f)\nAUC=%.2f", OS_HR_perSD, OS_p, AUC_Refractory)),
            hjust = -0.08, size = 3.0, fontface = "bold") +
  coord_flip(ylim = c(0, max(s_plot$OS_HR_perSD) * 1.48)) +
  scale_fill_manual(values = c("TRUE" = "#D62728", "FALSE" = "#1F77B4")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none") +
  labs(title = "A. Epigenetic Signatures Predict Ven+HMA Survival & Refractory AML",
       subtitle = "Finland_VENHMA clinical cohort (n=74 primary AML treated with Venetoclax + HMA)",
       x = NULL, y = "Overall Survival Hazard Ratio (per 1 SD)")

# Panel B: Refractory vs Responder Signature Scores (Core_Adverse_Coupled vs Uncoupled vs Core_Favorable)
r_dt <- melt(clin_rna[!is.na(is_Resp), .(subj_id, Response = ifelse(is_Resp == 1, "CR/CRi Responder", "Refractory (RD)"),
                                         `Core Adverse\nCis-Coupled` = sig_Core_Adverse_Coupled,
                                         `Core Adverse\nUncoupled` = sig_Core_Adverse_Uncoupled,
                                         `PRC2/EZH2\nDual-Locked` = sig_PRC2_EZH2_Adverse,
                                         `Core Favorable` = sig_Core_Favorable_All)],
             id.vars = c("subj_id", "Response"), variable.name = "Signature", value.name = "Score")
pB <- ggplot(r_dt, aes(x = Signature, y = Score, fill = Response)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55") +
  geom_boxplot(outlier.size = 0.6, alpha = 0.85, position = position_dodge(0.75), width = 0.62) +
  scale_fill_manual(values = c("CR/CRi Responder" = "#2CA02C", "Refractory (RD)" = "#D62728")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "top") +
  labs(title = "B. Baseline Epigenetic Signature Scores: Ven+HMA Responders vs Refractory",
       x = NULL, y = "Mean Standardized Expression Score (Z)", fill = NULL)

# Panel C: KM Survival Curve in Finland_VENHMA stratified by Tier A PRC2/EZH2 target MFAP2 (median split)
ok_km <- is.finite(clin_rna$OS_MONTHS) & !is.na(clin_rna$OS_EVENT)
df_km <- copy(clin_rna[ok_km])
mfap2_v <- as.numeric(expr_mat["MFAP2", df_km$subj_id])
df_km[, MFAP2_Grp := factor(ifelse(mfap2_v >= median(mfap2_v, na.rm = TRUE), "High MFAP2", "Low MFAP2"),
                            levels = c("Low MFAP2", "High MFAP2"))]
fit_km <- survfit(Surv(OS_MONTHS, OS_EVENT) ~ MFAP2_Grp, data = df_km)
lr_p <- 1 - pchisq(survdiff(Surv(OS_MONTHS, OS_EVENT) ~ MFAP2_Grp, data = df_km)$chisq, df = 1)
hr_km <- exp(coef(coxph(Surv(OS_MONTHS, OS_EVENT) ~ MFAP2_Grp, data = df_km))[1])
s_km <- data.table(time = fit_km$time, surv = fit_km$surv, group = sub("^MFAP2_Grp=", "", rep(names(fit_km$strata), fit_km$strata)))
s_km <- rbind(data.table(time = 0, surv = 1, group = unique(s_km$group)), s_km)[order(group, time)]

pC <- ggplot(s_km, aes(x = time, y = surv, color = group)) +
  geom_step(linewidth = 1.1) +
  scale_color_manual(values = c("Low MFAP2" = "#1F77B4", "High MFAP2" = "#D62728")) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = c(0.72, 0.84), legend.background = element_blank(), legend.title = element_blank()) +
  labs(title = "C. Tier A PRC2 Target MFAP2 Predicts Ven+HMA OS",
       subtitle = sprintf("High vs Low: HR=%.2f, log-rank p=%.4f (Cont. HR=1.39, p=0.033)", hr_km, lr_p),
       x = "Overall Survival Under Ven+HMA (Months)", y = "Survival Probability")

# Panel D: Clinical CR/CRi Rate & Cis-Coupled Adverse Score by Epigenetic Driver Polarity
drv_bar <- clin_rna[!is.na(Epi_Group), .(
  n = .N,
  CR_pct = 100 * mean(is_Resp, na.rm = TRUE),
  med_Coupled = median(sig_Core_Adverse_Coupled, na.rm = TRUE)
), by = Epi_Group]
drv_bar[, Epi_Group := factor(Epi_Group, levels = c("Epi_WT", "DNMT3A_only", "IDH_TET2", "Dual_DNMT3A_IDH_TET2"))]
pD <- ggplot(drv_bar, aes(x = Epi_Group, y = CR_pct, fill = Epi_Group)) +
  geom_col(width = 0.62, alpha = 0.88) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", CR_pct, n)), vjust = -0.25, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Epi_WT" = "grey55", "DNMT3A_only" = "#1F77B4", "IDH_TET2" = "#D62728", "Dual_DNMT3A_IDH_TET2" = "#9467BD")) +
  scale_x_discrete(labels = c("Epi_WT\n(Coupled +0.32)", "DNMT3A_only\n(Coupled +0.21)", "IDH/TET2\n(Coupled -0.09)", "Dual Mut\n(Coupled -0.13)")) +
  coord_cartesian(ylim = c(0, 108)) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none") +
  labs(title = "D. Epigenetic Driver Polarity Stratifies Ven+HMA CR/CRi Rate",
       subtitle = "IDH/TET2 hypermethylators silence Cis-Coupled Adv & reach 86-87% CR/CRi vs 50% in Epi_WT",
       x = NULL, y = "Ven+HMA Clinical CR/CRi Rate (%)")

p6A <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1.1, 1))
ggsave(file.path(FIG_DIR, "Fig6A_Phase2_Finland_VENHMA_Clinical_Translation.pdf"), p6A, width = 14, height = 9.4)
ggsave(file.path(FIG_DIR, "Fig6A_Phase2_Finland_VENHMA_Clinical_Translation.png"), p6A, width = 14, height = 9.4, dpi = 300)
cat("\nDONE 08b Finland_VENHMA Clinical Ven+HMA Translation!\n")
