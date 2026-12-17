#!/usr/bin/env Rscript
# ==============================================================================
# Phase 1: Cross-Cohort Meta-Cox Definition of AML Prognostic Gene Set
# ==============================================================================
# Strictly independent, non-overlapping adult AML cohorts (8 cohorts, n > 1,650):
#   1. TCGA-LAML          (USA, RNA-seq HiSeqV2)
#   2. BeatAML2           (USA, RNA-seq normalized, Initial Diagnosis deduplicated)
#   3. GSE37642-GPL96     (Germany AMLCG-1999 cohort 1, Affy U133A)
#   4. GSE37642-GPL570    (Germany AMLCG-1999 cohort 2, Affy U133 Plus 2.0, 0 overlap with GPL96)
#   5. GSE146173          (Germany AMLCG-2008 RNA-seq, raw counts -> TMM logCPM)
#   6. GSE71014           (Taiwan NTUH CN-AML, Illumina GPL10558)
#   7. FIMM_AML_Malani2022(Finland Helsinki, RNA-seq CPM, Diagnosis/earliest deduplicated)
#   8. GSE165656          (Canada PMCC/MDACC, RNA-seq raw counts -> TMM logCPM)
# External Pediatric Consistency Check (NOT pooled in adult meta-analysis):
#   9. TARGET-AML         (Pediatric AML, RNA-seq RPKM)
#
# Avoided overlaps:
#   - GSE106291 excluded (237/246 overlap with GSE146173)
#   - GSE12417 excluded (CN-AML subset overlapping AMLCG-1999 GSE37642)
#   - GSE10358 excluded (WashU cohort overlapping TCGA-LAML)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(edgeR)
  library(readxl)
  library(dplyr)
  library(stringr)
  library(ggplot2)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
OUT_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/phase1_prognostic_genes"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/phase1"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading HGNC Official Symbol & Ensembl Mapping ===\n")
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"),
              sep = "\t", quote = "", data.table = TRUE, showProgress = FALSE)
hgnc_app <- hgnc[status == "Approved" & symbol != ""]

# Direct approved symbols
approved_set <- unique(hgnc_app$symbol)
ensembl_to_sym <- hgnc_app[ensembl_gene_id != "", .(ens = ensembl_gene_id, sym = symbol)]
ensembl_to_sym <- ensembl_to_sym[!duplicated(ens)]
ens_map <- setNames(ensembl_to_sym$sym, ensembl_to_sym$ens)

# Previous symbol -> Approved symbol (only unambiguous mappings)
prev_dt <- hgnc_app[prev_symbol != "", .(sym = symbol, prev = unlist(strsplit(gsub('"', '', prev_symbol), "\\|"))), by = hgnc_id]
prev_dt <- prev_dt[prev != "" & !(prev %in% approved_set)]
prev_counts <- prev_dt[, .N, by = prev]
prev_dt <- prev_dt[prev %in% prev_counts[N == 1, prev]]
prev_map <- setNames(prev_dt$sym, prev_dt$prev)

# Alias symbol -> Approved symbol (only unambiguous, not already approved or prev)
alias_dt <- hgnc_app[alias_symbol != "", .(sym = symbol, al = unlist(strsplit(gsub('"', '', alias_symbol), "\\|"))), by = hgnc_id]
alias_dt <- alias_dt[al != "" & !(al %in% approved_set) & !(al %in% names(prev_map))]
alias_counts <- alias_dt[, .N, by = al]
alias_dt <- alias_dt[al %in% alias_counts[N == 1, al]]
alias_map <- setNames(alias_dt$sym, alias_dt$al)

harmonize_symbols <- function(syms) {
  syms <- trimws(gsub('^"|"$', '', as.character(syms)))
  out <- syms
  # Keep approved as-is
  need <- !(out %in% approved_set) & out != "" & !is.na(out)
  if (any(need)) {
    m1 <- prev_map[out[need]]
    hit1 <- !is.na(m1)
    idx_need <- which(need)
    out[idx_need[hit1]] <- unname(m1[hit1])
    rem <- idx_need[!hit1]
    if (length(rem) > 0) {
      m2 <- alias_map[out[rem]]
      hit2 <- !is.na(m2)
      out[rem[hit2]] <- unname(m2[hit2])
    }
  }
  out
}

locus_map <- setNames(hgnc_app$locus_group, hgnc_app$symbol)

# Helper: collapse duplicate genes in matrix by highest IQR
collapse_by_iqr <- function(mat, genes) {
  valid <- !is.na(genes) & genes != "" & !grepl("///", genes)
  mat <- mat[valid, , drop = FALSE]
  genes <- harmonize_symbols(genes[valid])
  valid2 <- !is.na(genes) & genes != ""
  mat <- mat[valid2, , drop = FALSE]
  genes <- genes[valid2]
  if (!anyDuplicated(genes)) {
    rownames(mat) <- genes
    return(mat)
  }
  iqrs <- apply(mat, 1, IQR, na.rm = TRUE)
  ord <- order(genes, -iqrs)
  mat <- mat[ord, , drop = FALSE]
  genes <- genes[ord]
  keep <- !duplicated(genes)
  mat <- mat[keep, , drop = FALSE]
  rownames(mat) <- genes[keep]
  mat
}

# Helper: read GEO series matrix expression block
read_series_matrix_expr <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  beg <- which(grepl("^!series_matrix_table_begin", lines))[1]
  end <- which(grepl("^!series_matrix_table_end", lines))[1]
  tbl_lines <- lines[(beg + 1):(end - 1)]
  dt <- fread(text = tbl_lines, sep = "\t", data.table = FALSE, check.names = FALSE)
  probes <- gsub('^"|"$', '', as.character(dt[[1]]))
  mat <- as.matrix(dt[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  colnames(mat) <- gsub('^"|"$', '', colnames(mat))
  rownames(mat) <- probes
  # Log2 transform if raw linear scale
  if (quantile(mat, 0.99, na.rm = TRUE) > 50) {
    mat[mat < 0] <- NA
    mat <- log2(mat + 1)
  }
  mat
}

# Helper: read GEO GPL annot probe -> symbol map
read_gpl_map <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  beg <- which(grepl("^!platform_table_begin", lines))[1]
  end <- which(grepl("^!platform_table_end", lines))[1]
  dt <- fread(text = lines[(beg + 1):(end - 1)], sep = "\t", quote = "", data.table = TRUE, showProgress = FALSE)
  sym_col <- intersect(c("Gene symbol", "Symbol", "SYMBOL", "ILMN_Gene"), names(dt))[1]
  dt <- dt[, .(ID = as.character(ID), sym = as.character(get(sym_col)))]
  dt <- dt[sym != "" & !is.na(sym) & !grepl("///", sym)]
  setNames(dt$sym, dt$ID)
}

# Helper: fast vectorized Cox regression via survival::coxph.fit
run_cohort_cox <- function(expr_mat, os_time, os_event, age = NULL, cohort_name = "") {
  keep_s <- is.finite(os_time) & os_time > 0 & is.finite(os_event) & os_event %in% c(0, 1)
  expr_mat <- expr_mat[, keep_s, drop = FALSE]
  os_time <- os_time[keep_s]
  os_event <- os_event[keep_s]
  if (!is.null(age)) age <- as.numeric(age[keep_s])

  n_samp <- ncol(expr_mat)
  n_evt <- sum(os_event == 1)
  cat(sprintf("  [%s] Running Cox on %d genes x %d samples (%d events)\n", cohort_name, nrow(expr_mat), n_samp, n_evt))

  # Filter genes with too many NAs or zero variance
  row_na <- rowMeans(is.na(expr_mat))
  row_sd <- apply(expr_mat, 1, sd, na.rm = TRUE)
  valid_g <- row_na < 0.2 & is.finite(row_sd) & row_sd > 1e-4
  expr_mat <- expr_mat[valid_g, , drop = FALSE]

  # Z-score per gene
  rmean <- rowMeans(expr_mat, na.rm = TRUE)
  rsd <- apply(expr_mat, 1, sd, na.rm = TRUE)
  z_mat <- (expr_mat - rmean) / rsd

  y_surv <- Surv(os_time, os_event)
  ctrl <- coxph.control(iter.max = 20)
  n_g <- nrow(z_mat)

  beta_u <- rep(NA_real_, n_g)
  se_u   <- rep(NA_real_, n_g)
  p_u    <- rep(NA_real_, n_g)

  has_age <- !is.null(age) && sum(is.finite(age)) >= 0.7 * n_samp
  beta_a <- rep(NA_real_, n_g)
  se_a   <- rep(NA_real_, n_g)
  p_a    <- rep(NA_real_, n_g)

  if (has_age) {
    ok_age <- is.finite(age)
    age_z <- (age[ok_age] - mean(age[ok_age])) / sd(age[ok_age])
    y_age <- Surv(os_time[ok_age], os_event[ok_age])
  }

  for (i in seq_len(n_g)) {
    zi <- z_mat[i, ]
    ok <- is.finite(zi)
    if (sum(ok) < 30 || sum(os_event[ok] == 1) < 10) next
    fit <- tryCatch(
      coxph.fit(x = matrix(zi[ok], ncol = 1), y = if (all(ok)) y_surv else Surv(os_time[ok], os_event[ok]),
                strata = NULL, offset = rep(0, sum(ok)), init = 0, control = ctrl,
                weights = rep(1, sum(ok)), method = "efron", rownames = NULL),
      error = function(e) NULL
    )
    if (!is.null(fit) && is.finite(fit$coefficients[1]) && is.finite(fit$var[1, 1]) && fit$var[1, 1] > 0) {
      b <- fit$coefficients[1]
      s <- sqrt(fit$var[1, 1])
      if (abs(b) < 5 && s < 2) {
        beta_u[i] <- b
        se_u[i]   <- s
        p_u[i]    <- 2 * pnorm(-abs(b / s))
      }
    }

    if (has_age) {
      ok2 <- ok & ok_age
      if (sum(ok2) >= 30 && sum(os_event[ok2] == 1) >= 10) {
        a2 <- (age[ok2] - mean(age[ok2])) / sd(age[ok2])
        fit2 <- tryCatch(
          coxph.fit(x = cbind(zi[ok2], a2), y = Surv(os_time[ok2], os_event[ok2]),
                    strata = NULL, offset = rep(0, sum(ok2)), init = c(0, 0), control = ctrl,
                    weights = rep(1, sum(ok2)), method = "efron", rownames = NULL),
          error = function(e) NULL
        )
        if (!is.null(fit2) && is.finite(fit2$coefficients[1]) && is.finite(fit2$var[1, 1]) && fit2$var[1, 1] > 0) {
          b2 <- fit2$coefficients[1]
          s2 <- sqrt(fit2$var[1, 1])
          if (abs(b2) < 5 && s2 < 2) {
            beta_a[i] <- b2
            se_a[i]   <- s2
            p_a[i]    <- 2 * pnorm(-abs(b2 / s2))
          }
        }
      }
    }
  }

  # Self-check first valid gene against coxph()
  chk_i <- which(is.finite(beta_u))[1]
  if (!is.na(chk_i)) {
    ref <- summary(coxph(Surv(os_time, os_event) ~ z_mat[chk_i, ]))$coefficients[1, ]
    stopifnot(abs(ref["coef"] - beta_u[chk_i]) < 1e-6, abs(ref["se(coef)"] - se_u[chk_i]) < 1e-6)
  }

  data.table(
    gene = rownames(z_mat),
    cohort = cohort_name,
    n_samples = n_samp,
    n_events = n_evt,
    beta_uni = beta_u,
    se_uni = se_u,
    p_uni = p_u,
    beta_ageadj = beta_a,
    se_ageadj = se_a,
    p_ageadj = p_a
  )[is.finite(beta_uni)]
}

cohort_results <- list()
cohort_summary <- list()

# ==============================================================================
# COHORT 1: TCGA-LAML
# ==============================================================================
cat("\n=== [2] Loading Cohort 1: TCGA-LAML ===\n")
tcga_expr_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/HiSeqV2.gz"), data.table = FALSE)
tcga_genes <- tcga_expr_dt[[1]]
tcga_mat <- as.matrix(tcga_expr_dt[, -1, drop = FALSE])
storage.mode(tcga_mat) <- "numeric"
tcga_mat <- collapse_by_iqr(tcga_mat, tcga_genes)
tcga_pts <- substr(colnames(tcga_mat), 1, 12)
# Deduplicate if any patient appears twice
keep_pt <- !duplicated(tcga_pts)
tcga_mat <- tcga_mat[, keep_pt, drop = FALSE]
colnames(tcga_mat) <- tcga_pts[keep_pt]

tcga_clin <- fread(file.path(REPO, "TCGA-LAML/非测序数据/cbioportal_laml_tcga_pan_can_atlas_2018_clinical_patient.tsv"))
tcga_meta <- fread(file.path(REPO, "TCGA_LAML/非测序数据/LAML_clinicalMatrix.txt"))
tcga_meta[, patientId := substr(sampleID, 1, 12)]
tcga_clin <- merge(tcga_clin, tcga_meta[!duplicated(patientId), .(patientId, age = age_at_initial_pathologic_diagnosis)], by = "patientId", all.x = TRUE)
tcga_clin[, os_time := as.numeric(OS_MONTHS) * 30.4375]
tcga_clin[, os_event := ifelse(grepl("^1", OS_STATUS), 1L, ifelse(grepl("^0", OS_STATUS), 0L, NA_integer_))]

common1 <- intersect(colnames(tcga_mat), tcga_clin$patientId)
c1_df <- tcga_clin[match(common1, patientId)]
cohort_results[["TCGA_LAML"]] <- run_cohort_cox(tcga_mat[, common1], c1_df$os_time, c1_df$os_event, c1_df$age, "TCGA_LAML")

# ==============================================================================
# COHORT 2: BeatAML2 (Initial Diagnosis / earliest deduplicated)
# ==============================================================================
cat("\n=== [3] Loading Cohort 2: BeatAML2 ===\n")
ba_expr_dt <- fread(file.path(REPO, "BeatAML2/测序数据/BeatAML_normalized_expression.txt"), data.table = FALSE)
ba_genes <- ba_expr_dt$display_label
ba_mat <- as.matrix(ba_expr_dt[, -(1:4), drop = FALSE])
storage.mode(ba_mat) <- "numeric"
ba_mat <- collapse_by_iqr(ba_mat, ba_genes)

ba_clin <- as.data.table(read_excel(file.path(REPO, "BeatAML2/非测序数据/BeatAML_clinical.xlsx"), sheet = "summary"))
ba_clin <- ba_clin[!is.na(dbgap_rnaseq_sample) & dbgap_rnaseq_sample %in% colnames(ba_mat)]
# Prefer Initial Diagnosis, then earliest specimen per patient; exclude healthy/remission
ba_clin <- ba_clin[!grepl("Healthy|Remission", diseaseStageAtSpecimenCollection, ignore.case = TRUE)]
ba_clin[, stage_rank := ifelse(diseaseStageAtSpecimenCollection == "Initial Diagnosis", 1L, 2L)]
ba_clin[, time_rel := suppressWarnings(as.numeric(timeOfSampleCollectionRelativeToInclusion))]
ba_clin[is.na(time_rel), time_rel := 999999]
setorder(ba_clin, dbgap_subject_id, stage_rank, time_rel)
ba_clin <- ba_clin[!duplicated(dbgap_subject_id)]
ba_clin[, os_time := suppressWarnings(as.numeric(overallSurvival))]
ba_clin[, os_event := ifelse(vitalStatus == "Dead", 1L, ifelse(vitalStatus == "Alive", 0L, NA_integer_))]
ba_clin[, age := suppressWarnings(as.numeric(ageAtDiagnosis))]

cohort_results[["BeatAML2"]] <- run_cohort_cox(ba_mat[, ba_clin$dbgap_rnaseq_sample], ba_clin$os_time, ba_clin$os_event, ba_clin$age, "BeatAML2")

# ==============================================================================
# COHORT 3 & 4: GSE37642-GPL96 & GSE37642-GPL570 (0 overlap between them)
# ==============================================================================
cat("\n=== [4] Loading Cohorts 3 & 4: GSE37642-GPL96 & GSE37642-GPL570 ===\n")
g376_clin <- fread(file.path(REPO, "GSE37642/非测序数据/GSE37642_GEO_clinical_table.tsv"), encoding = "Latin-1")
g376_clin[, os_time := suppressWarnings(as.numeric(`char_overall_survival_(days)`))]
g376_clin[, os_event := ifelse(tolower(char_life_status) == "dead", 1L, ifelse(tolower(char_life_status) == "alive", 0L, NA_integer_))]
g376_clin[, age := suppressWarnings(as.numeric(char_age))]

gpl96_map <- read_gpl_map(file.path(REPO, "GPL96/非测序数据/GPL96.annot.gz"))
mat96 <- read_series_matrix_expr(file.path(REPO, "GSE37642/测序数据/GSE37642-GPL96_series_matrix.txt.gz"))
mat96 <- collapse_by_iqr(mat96, unname(gpl96_map[rownames(mat96)]))
c3 <- g376_clin[Sample_geo_accession %in% colnames(mat96)]
cohort_results[["GSE37642_GPL96"]] <- run_cohort_cox(mat96[, c3$Sample_geo_accession], c3$os_time, c3$os_event, c3$age, "GSE37642_GPL96")

gpl570_map <- read_gpl_map(file.path(REPO, "GPL570/非测序数据/GPL570.annot.gz"))
mat570 <- read_series_matrix_expr(file.path(REPO, "GSE37642/测序数据/GSE37642-GPL570_series_matrix.txt.gz"))
mat570 <- collapse_by_iqr(mat570, unname(gpl570_map[rownames(mat570)]))
c4 <- g376_clin[Sample_geo_accession %in% colnames(mat570)]
cohort_results[["GSE37642_GPL570"]] <- run_cohort_cox(mat570[, c4$Sample_geo_accession], c4$os_time, c4$os_event, c4$age, "GSE37642_GPL570")

# ==============================================================================
# COHORT 5: GSE146173 (AMLCG-2008 RNA-seq raw counts -> TMM logCPM)
# ==============================================================================
cat("\n=== [5] Loading Cohort 5: GSE146173 (AMLCG-2008) ===\n")
g146_cnt <- fread(file.path(REPO, "GSE146173/测序数据/GSE146173_GEO_raw_gene_counts.txt.gz"), data.table = FALSE)
g146_ens <- sub("\\..*$", "", g146_cnt[[1]])
g146_mat <- as.matrix(g146_cnt[, -1, drop = FALSE])
storage.mode(g146_mat) <- "numeric"
keep_g146 <- rowSums(g146_mat >= 10) >= 0.1 * ncol(g146_mat)
dge146 <- calcNormFactors(DGEList(counts = g146_mat[keep_g146, , drop = FALSE]), method = "TMM")
g146_lcpm <- cpm(dge146, log = TRUE, prior.count = 1)
g146_lcpm <- collapse_by_iqr(g146_lcpm, unname(ens_map[g146_ens[keep_g146]]))

g146_clin <- fread(file.path(REPO, "GSE146173/非测序数据/GSE146173_GEO_clinical_table.tsv"), encoding = "Latin-1")
g146_clin[, geo_id := trimws(sub(":.*$", "", Sample_title))]
g146_clin[, os_time := suppressWarnings(as.numeric(`char_overall_survival_(days)`))]
g146_clin[, os_event := ifelse(tolower(char_life_status) == "dead", 1L, ifelse(tolower(char_life_status) == "alive", 0L, NA_integer_))]
g146_clin[, age := suppressWarnings(as.numeric(`char_age_(years)`))]
# Keep AMLCG-2008 only to ensure zero overlap with AMLCG-1999 GSE37642!
g146_clin <- g146_clin[char_study == "AMLCG-2008" & geo_id %in% colnames(g146_lcpm)]
cohort_results[["GSE146173_AMLCG2008"]] <- run_cohort_cox(g146_lcpm[, g146_clin$geo_id], g146_clin$os_time, g146_clin$os_event, g146_clin$age, "GSE146173_AMLCG2008")

# ==============================================================================
# COHORT 6: GSE71014 (NTUH Taiwan, Illumina GPL10558)
# ==============================================================================
cat("\n=== [6] Loading Cohort 6: GSE71014 (NTUH) ===\n")
gpl10558_map <- read_gpl_map(file.path(REPO, "GPL10558/非测序数据/GPL10558.annot.gz"))
mat710 <- read_series_matrix_expr(file.path(REPO, "GSE71014/测序数据/GSE71014_series_matrix.txt.gz"))
mat710 <- collapse_by_iqr(mat710, unname(gpl10558_map[rownames(mat710)]))
g710_clin <- fread(file.path(REPO, "GSE71014/非测序数据/GSE71014_GEO_clinical_table.tsv"), encoding = "Latin-1")
g710_clin[, os_time := suppressWarnings(as.numeric(`char_overall_survival_(months)`)) * 30.4375]
evt_col <- grep("event", names(g710_clin), value = TRUE)[1]
g710_clin[, os_event := suppressWarnings(as.integer(str_extract(as.character(get(evt_col)), "[01]$")))]
c6 <- g710_clin[Sample_geo_accession %in% colnames(mat710)]
cohort_results[["GSE71014_NTUH"]] <- run_cohort_cox(mat710[, c6$Sample_geo_accession], c6$os_time, c6$os_event, NULL, "GSE71014_NTUH")

# ==============================================================================
# COHORT 7: FIMM_AML_Malani2022 (Helsinki Finland RNA-seq CPM)
# ==============================================================================
cat("\n=== [7] Loading Cohort 7: FIMM_AML_Malani2022 ===\n")
fimm_zip <- file.path(REPO, "FIMM_AML_Malani2022/测序数据/FIMM_AML_Zenodo7274740_RNAseq.zip")
fimm_tmp <- tempdir()
unzip(fimm_zip, files = "File_7_RNA_seq_CPM_163S_4Healthy.csv", exdir = fimm_tmp, overwrite = TRUE)
fimm_dt <- fread(file.path(fimm_tmp, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), data.table = FALSE)
fimm_ens <- sub("\\..*$", "", fimm_dt[[1]])
fimm_mat <- as.matrix(fimm_dt[, -1, drop = FALSE])
storage.mode(fimm_mat) <- "numeric"
fimm_mat <- log2(fimm_mat + 1)
fimm_mat <- collapse_by_iqr(fimm_mat, unname(ens_map[fimm_ens]))

fimm_sann <- as.data.table(read_excel(file.path(REPO, "FIMM_AML_Malani2022/非测序数据/File_0_Common_sample_annotation_252S.xlsx")))
fimm_clin <- as.data.table(read_excel(file.path(REPO, "FIMM_AML_Malani2022/非测序数据/File_1.1_Clinical_summary_186_Patients.xlsx")))
# Match sample_id prefix (e.g. AML_019_01 -> AML_019) to Patient_ID in File_1.1
fimm_sann[, pid_short := sub("_[0-9]+$", "", Sample_ID)]
fimm_m <- merge(fimm_sann[Sample_ID %in% colnames(fimm_mat)], fimm_clin, by.x = "pid_short", by.y = "Patient_ID")
fimm_m[, stage_rank := ifelse(grepl("Diagnosis", `Disease status`, ignore.case = TRUE), 1L, 2L)]
setorder(fimm_m, pid_short, stage_rank, Sample_ID)
fimm_m <- fimm_m[!duplicated(pid_short)]
fimm_m[, os_time := suppressWarnings(as.numeric(os_time))]
fimm_m[, os_event := suppressWarnings(as.integer(os_event))]
fimm_m[, age := suppressWarnings(as.numeric(`Age at diagnosis`))]
cohort_results[["FIMM_AML"]] <- run_cohort_cox(fimm_mat[, fimm_m$Sample_ID], fimm_m$os_time, fimm_m$os_event, fimm_m$age, "FIMM_AML")

# ==============================================================================
# COHORT 8: GSE165656 (PMCC/MDACC RNA-seq raw counts -> TMM logCPM)
# ==============================================================================
cat("\n=== [8] Loading Cohort 8: GSE165656 ===\n")
g165_cnt <- fread(file.path(REPO, "GSE165656/测序数据/GSE165656_81sample_RNAseq_count_protein_coding.txt.gz"), data.table = FALSE)
g165_genes <- g165_cnt[[1]]
g165_mat <- as.matrix(g165_cnt[, -1, drop = FALSE])
storage.mode(g165_mat) <- "numeric"
keep_g165 <- rowSums(g165_mat >= 10) >= 0.1 * ncol(g165_mat)
dge165 <- calcNormFactors(DGEList(counts = g165_mat[keep_g165, , drop = FALSE]), method = "TMM")
g165_lcpm <- cpm(dge165, log = TRUE, prior.count = 1)
g165_lcpm <- collapse_by_iqr(g165_lcpm, g165_genes[keep_g165])

g165_clin <- as.data.table(read_excel(file.path(REPO, "GSE165656/非测序数据/GSE165656_Clinical_metadata.xlsx")))
g165_clin <- g165_clin[Patient_ID %in% colnames(g165_lcpm)]
g165_clin[, os_time := suppressWarnings(as.numeric(`New OS`)) * 7] # weeks -> days (scale invariant for Cox!)
g165_clin[, os_event := suppressWarnings(as.integer(`vital.status New-numeric`))]
g165_clin[, age := suppressWarnings(as.numeric(`Age.at.Dx`))]
cohort_results[["GSE165656"]] <- run_cohort_cox(g165_lcpm[, g165_clin$Patient_ID], g165_clin$os_time, g165_clin$os_event, g165_clin$age, "GSE165656")

# ==============================================================================
# EXTERNAL CHECK (NOT POOLED IN ADULT META): TARGET-AML (Pediatric)
# ==============================================================================
cat("\n=== [9] Loading External Pediatric Check: TARGET-AML ===\n")
tgt_dt <- fread(file.path(REPO, "TARGET-AML/测序数据/aml_target_2018_pub_data_mrna_seq_rpkm.txt"), data.table = FALSE)
tgt_genes <- tgt_dt$Hugo_Symbol
tgt_mat <- as.matrix(tgt_dt[, -(1:2), drop = FALSE])
storage.mode(tgt_mat) <- "numeric"
tgt_mat <- log2(tgt_mat + 1)
tgt_mat <- collapse_by_iqr(tgt_mat, tgt_genes)
tgt_pts <- sub("-[0-9]{2}$", "", colnames(tgt_mat))
keep_tp <- !duplicated(tgt_pts)
tgt_mat <- tgt_mat[, keep_tp, drop = FALSE]
colnames(tgt_mat) <- tgt_pts[keep_tp]

tgt_clin <- fread(file.path(REPO, "TARGET-AML/非测序数据/cbioportal_aml_target_2018_pub_clinical_patient.tsv"))
tgt_clin[, os_time := suppressWarnings(as.numeric(OS_MONTHS)) * 30.4375]
tgt_clin[, os_event := ifelse(grepl("^1", OS_STATUS), 1L, ifelse(grepl("^0", OS_STATUS), 0L, NA_integer_))]
tgt_clin[, age := suppressWarnings(as.numeric(AGE))]
common_t <- intersect(colnames(tgt_mat), tgt_clin$patientId)
ct_df <- tgt_clin[match(common_t, patientId)]
target_res <- run_cohort_cox(tgt_mat[, common_t], ct_df$os_time, ct_df$os_event, ct_df$age, "TARGET_AML_Pediatric")

# Save per-cohort Cox table
all_adult_dt <- rbindlist(cohort_results)
fwrite(all_adult_dt, file.path(OUT_DIR, "per_cohort_adult_cox.tsv.gz"), sep = "\t")
fwrite(target_res, file.path(OUT_DIR, "external_pediatric_TARGET_AML_cox.tsv.gz"), sep = "\t")

# ==============================================================================
# META-ANALYSIS (DerSimonian-Laird Random Effects + Fixed Effects)
# ==============================================================================
cat("\n=== [10] Running DerSimonian-Laird Random-Effects Meta-Cox ===\n")

dl_meta <- function(beta, se) {
  ok <- is.finite(beta) & is.finite(se) & se > 0
  beta <- beta[ok]; se <- se[ok]
  k <- length(beta)
  if (k < 2) return(list(k = k, b_fe = NA_real_, se_fe = NA_real_, p_fe = NA_real_,
                         b_re = NA_real_, se_re = NA_real_, p_re = NA_real_,
                         Q = NA_real_, I2 = NA_real_, n_pos = sum(beta > 0), n_neg = sum(beta < 0)))
  w <- 1 / (se^2)
  b_fe <- sum(w * beta) / sum(w)
  se_fe <- sqrt(1 / sum(w))
  p_fe <- 2 * pnorm(-abs(b_fe / se_fe))

  Q <- sum(w * (beta - b_fe)^2)
  df <- k - 1
  C_val <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - df) / C_val)
  I2 <- if (Q > 0) max(0, (Q - df) / Q) * 100 else 0

  w_re <- 1 / (se^2 + tau2)
  b_re <- sum(w_re * beta) / sum(w_re)
  se_re <- sqrt(1 / sum(w_re))
  p_re <- 2 * pnorm(-abs(b_re / se_re))

  list(k = k, b_fe = b_fe, se_fe = se_fe, p_fe = p_fe,
       b_re = b_re, se_re = se_re, p_re = p_re,
       Q = Q, I2 = I2, n_pos = sum(beta > 0), n_neg = sum(beta < 0))
}

meta_uni <- all_adult_dt[, {
  m <- dl_meta(beta_uni, se_uni)
  dir_sign <- ifelse(is.na(m$b_re), 0, sign(m$b_re))
  n_same <- if (dir_sign > 0) m$n_pos else if (dir_sign < 0) m$n_neg else 0L
  n_sig_same <- sum(p_uni < 0.05 & sign(beta_uni) == dir_sign, na.rm = TRUE)
  .(
    n_cohorts = m$k,
    total_n = sum(n_samples),
    beta_RE = m$b_re,
    se_RE = m$se_re,
    HR_RE = exp(m$b_re),
    z_RE = m$b_re / m$se_re,
    p_RE = m$p_re,
    beta_FE = m$b_fe,
    p_FE = m$p_fe,
    I2 = m$I2,
    n_same_dir = n_same,
    prop_same_dir = n_same / m$k,
    n_sig_p05_same = n_sig_same
  )
}, by = gene]

meta_adj <- all_adult_dt[is.finite(beta_ageadj), {
  m <- dl_meta(beta_ageadj, se_ageadj)
  .(
    n_cohorts_adj = m$k,
    beta_RE_adj = m$b_re,
    se_RE_adj = m$se_re,
    HR_RE_adj = exp(m$b_re),
    p_RE_adj = m$p_re,
    I2_adj = m$I2
  )
}, by = gene]

meta_all <- merge(meta_uni, meta_adj, by = "gene", all.x = TRUE)
meta_all <- merge(meta_all, target_res[, .(gene, TARGET_beta = beta_uni, TARGET_p = p_uni, TARGET_HR = exp(beta_uni))], by = "gene", all.x = TRUE)

# Filter to genes measured in >= 4 adult cohorts for FDR calculation
meta_eval <- meta_all[n_cohorts >= 4]
meta_eval[, FDR_RE := p.adjust(p_RE, method = "BH")]
meta_eval[, FDR_RE_adj := p.adjust(p_RE_adj, method = "BH")]
meta_eval[, locus_group := unname(locus_map[gene])]
meta_eval[, direction := ifelse(beta_RE > 0, "Adverse", "Favorable")]
meta_eval[, age_adj_consistent := !is.na(beta_RE_adj) & sign(beta_RE_adj) == sign(beta_RE) & FDR_RE_adj < 0.05]
meta_eval[, ped_consistent := !is.na(TARGET_beta) & sign(TARGET_beta) == sign(beta_RE) & TARGET_p < 0.05]

# Define Classic Anchor Panel (LSC17 harmonized + key AML prognostic/epigenetic anchors)
lsc17_raw <- c("DNMT3B","ZBTB46","NYNRIN","ARHGAP22","LAPTM4B","MMRN1","DPYSL3",
               "FAM30A","CDK6","CPXM1","SOCS2","SMIM24","EMP1","BEX3","CD34","AKR1C3","ADGRG1")
zeng_anchors <- c("HOXA9","HOXA10","MEIS1","MN1","ERG","BAALC","EVI1","MECOM","HLF","GPR56",
                  "MPO","ELANE","AZU1","CD14","S100A8","S100A9","LILRB4","FLT3","WT1","KIT","NPM1",
                  "CEBPA","RUNX1","GATA2","DNMT3A","TET2","EZH2","BCL2","MCL1","SPINK2","PROM1")
lsc17_harm <- unique(harmonize_symbols(lsc17_raw))
anchor_harm <- unique(harmonize_symbols(c(lsc17_raw, zeng_anchors)))

meta_eval[, is_LSC17 := gene %in% lsc17_harm]
meta_eval[, is_Anchor := gene %in% anchor_harm]

# Tier definitions:
# Core Prognostic Set: n_cohorts >= 6, FDR_RE < 0.01, prop_same_dir >= 0.75, I2 < 60, age_adj_consistent == TRUE
meta_eval[, is_Core_Prognostic := n_cohorts >= 6 & FDR_RE < 0.01 & prop_same_dir >= 0.75 & I2 < 60 & age_adj_consistent]
# High-Confidence Tier 1: Core + FDR_RE < 0.001 + |beta_RE| >= 0.12 + n_sig_p05_same >= 3
meta_eval[, is_Tier1_Prognostic := is_Core_Prognostic & FDR_RE < 0.001 & abs(beta_RE) >= 0.12 & n_sig_p05_same >= 3]

setorder(meta_eval, p_RE)

fwrite(meta_eval, file.path(OUT_DIR, "AML_meta_cox_all_genes.tsv.gz"), sep = "\t")
fwrite(meta_eval[is_Core_Prognostic == TRUE], file.path(OUT_DIR, "AML_Core_Prognostic_Genes.tsv"), sep = "\t")
fwrite(meta_eval[is_Tier1_Prognostic == TRUE], file.path(OUT_DIR, "AML_Tier1_Prognostic_Genes.tsv"), sep = "\t")
fwrite(meta_eval[is_Anchor == TRUE], file.path(OUT_DIR, "AML_Classic_Anchor_Genes_MetaCox.tsv"), sep = "\t")

# Print comprehensive summary
cat("\n================ META-COX SUMMARY ================\n")
coh_tab <- all_adult_dt[, .(n_genes = .N, n_samples = n_samples[1], n_events = n_events[1]), by = cohort]
print(coh_tab)
fwrite(coh_tab, file.path(OUT_DIR, "cohort_summary.tsv"), sep = "\t")

cat(sprintf("\nTotal evaluated genes (>=4 adult cohorts): %d\n", nrow(meta_eval)))
cat(sprintf("Core Prognostic Genes (n_coh>=6, FDR<0.01, >=75%% dir, I2<60, age-adj FDR<0.05): %d\n", sum(meta_eval$is_Core_Prognostic)))
cat(sprintf("  - Adverse (HR>1): %d | Favorable (HR<1): %d\n",
            sum(meta_eval$is_Core_Prognostic & meta_eval$direction == "Adverse"),
            sum(meta_eval$is_Core_Prognostic & meta_eval$direction == "Favorable")))
cat(sprintf("Tier 1 High-Confidence Prognostic Genes (FDR<0.001, |beta|>=0.12, >=3 sig cohorts): %d\n", sum(meta_eval$is_Tier1_Prognostic)))
cat(sprintf("  - Adverse (HR>1): %d | Favorable (HR<1): %d\n",
            sum(meta_eval$is_Tier1_Prognostic & meta_eval$direction == "Adverse"),
            sum(meta_eval$is_Tier1_Prognostic & meta_eval$direction == "Favorable")))
cat(sprintf("Pediatric TARGET-AML consistent among Core Prognostic: %d / %d (%.1f%%)\n",
            sum(meta_eval$is_Core_Prognostic & meta_eval$ped_consistent),
            sum(meta_eval$is_Core_Prognostic & !is.na(meta_eval$TARGET_beta)),
            100 * sum(meta_eval$is_Core_Prognostic & meta_eval$ped_consistent) / max(1, sum(meta_eval$is_Core_Prognostic & !is.na(meta_eval$TARGET_beta)))))

cat("\n--- Top 20 Adverse Prognostic Genes ---\n")
print(meta_eval[is_Core_Prognostic == TRUE & direction == "Adverse"][1:20, .(gene, n_cohorts, HR_RE = round(HR_RE, 3), p_RE = signif(p_RE, 3), FDR_RE = signif(FDR_RE, 3), I2 = round(I2, 1), n_same_dir, n_sig_p05_same, is_LSC17)])

cat("\n--- Top 20 Favorable Prognostic Genes ---\n")
print(meta_eval[is_Core_Prognostic == TRUE & direction == "Favorable"][1:20, .(gene, n_cohorts, HR_RE = round(HR_RE, 3), p_RE = signif(p_RE, 3), FDR_RE = signif(FDR_RE, 3), I2 = round(I2, 1), n_same_dir, n_sig_p05_same)])

cat("\n--- LSC17 Anchor Verification ---\n")
print(meta_eval[is_LSC17 == TRUE, .(gene, n_cohorts, HR_RE = round(HR_RE, 3), FDR_RE = signif(FDR_RE, 3), I2 = round(I2, 1), n_same_dir, is_Core_Prognostic)][order(-HR_RE)])

# Generate Meta-Cox Volcano Plot
plot_dt <- meta_eval[n_cohorts >= 6]
plot_dt[, status := ifelse(is_Core_Prognostic & direction == "Adverse", "Core Adverse",
                    ifelse(is_Core_Prognostic & direction == "Favorable", "Core Favorable", "Background"))]
top_labels <- rbind(
  plot_dt[status == "Core Adverse"][order(p_RE)][1:15],
  plot_dt[status == "Core Favorable"][order(p_RE)][1:15]
)

p <- ggplot(plot_dt, aes(x = beta_RE, y = -log10(pmax(FDR_RE, 1e-30)), color = status)) +
  geom_point(alpha = 0.55, size = 1.2) +
  scale_color_manual(values = c("Core Adverse" = "#D62728", "Core Favorable" = "#1F77B4", "Background" = "grey80")) +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey40") +
  ggrepel::geom_text_repel(data = top_labels, aes(label = gene), size = 2.8, max.overlaps = 30, show.legend = FALSE) +
  theme_classic(base_size = 11) +
  labs(title = "Cross-Cohort Adult AML Meta-Cox (8 Non-Overlapping Cohorts, DerSimonian-Laird RE)",
       subtitle = sprintf("Core Adverse: %d | Core Favorable: %d (FDR<0.01, >=75%% dir, I2<60%%, Age-adj FDR<0.05)",
                          sum(plot_dt$status == "Core Adverse"), sum(plot_dt$status == "Core Favorable")),
       x = "Pooled Log Hazard Ratio per 1-SD Expression (Random Effects)",
       y = "-log10(BH-FDR)", color = NULL) +
  theme(legend.position = "top")
ggsave(file.path(FIG_DIR, "Fig1A_AML_MetaCox_Volcano.pdf"), p, width = 8, height = 6)
ggsave(file.path(FIG_DIR, "Fig1A_AML_MetaCox_Volcano.png"), p, width = 8, height = 6, dpi = 300)
cat("\nDONE Phase 1 Meta-Cox!\n")
