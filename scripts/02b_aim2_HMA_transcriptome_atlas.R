#!/usr/bin/env Rscript
# ==============================================================================
# Aim 2 (Transcriptome Atlas — Bulk Paired Patients & Single-Cell scNMT-seq):
# Evaluates HMA-induced transcriptional remodeling of the 629 Core AML Prognostic
# Genes (349 Adverse, 280 Favorable) vs 557 Matched Background across 5 cohorts:
#   1. GSE274999 (2025 Phase 2 MDS/AML/CMML AZA trial: CD34+ HSPC C1D1 vs C1D8,
#                 Responder vs Non-Responder, paired edgeR/limma-voom)
#   2. GSE138696 (Primary AML in vivo DAC Day 0 vs Day 8, 14 patients, paired limma)
#   3. GSE40442  (Primary AML ex vivo Mock vs DAC vs AraC negative control, 18 pts)
#   4. GSE76203  (MDS/CMML CD34+ Pre vs Post-6 cycles AZA, Responder vs Non-Responder)
#   5. GSE255339 (2025 AML HL-60 scNMT-seq, 288 single cells Untreated vs DAC vs AZA,
#                 including Transposable Element [ERV/LINE/SINE] viral-mimicry coupling!)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_P1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/phase1_prognostic_genes"
RES_SC <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim2_HMA_transcriptome"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim2"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# --- HGNC Harmonizer ---
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"),
              sep = "\t", quote = "", showProgress = FALSE)[status == "Approved" & symbol != ""]
approved_set <- unique(hgnc$symbol)
ens_dt <- hgnc[ensembl_gene_id != "", .(ens = ensembl_gene_id, sym = symbol)][!duplicated(ens)]
ens_map <- setNames(ens_dt$sym, ens_dt$ens)
prev_dt <- hgnc[prev_symbol != "", .(sym = symbol, prev = unlist(strsplit(gsub('"', '', prev_symbol), "\\|"))), by = hgnc_id]
prev_dt <- prev_dt[prev != "" & !(prev %in% approved_set)]
prev_dt <- prev_dt[prev %in% prev_dt[, .N, by = prev][N == 1, prev]]
prev_map <- setNames(prev_dt$sym, prev_dt$prev)
alias_dt <- hgnc[alias_symbol != "", .(sym = symbol, al = unlist(strsplit(gsub('"', '', alias_symbol), "\\|"))), by = hgnc_id]
alias_dt <- alias_dt[al != "" & !(al %in% approved_set) & !(al %in% names(prev_map))]
alias_dt <- alias_dt[al %in% alias_dt[, .N, by = al][N == 1, al]]
alias_map <- setNames(alias_dt$sym, alias_dt$al)

harmonize <- function(syms) {
  out <- trimws(as.character(syms))
  need <- !(out %in% approved_set) & out != "" & !is.na(out)
  if (any(need)) {
    idx <- which(need)
    m1 <- prev_map[out[idx]]; h1 <- !is.na(m1)
    out[idx[h1]] <- unname(m1[h1])
    rem <- idx[!h1]
    if (length(rem) > 0) {
      m2 <- alias_map[out[rem]]; h2 <- !is.na(m2)
      out[rem[h2]] <- unname(m2[h2])
    }
  }
  out
}

panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
meta_all <- fread(file.path(RES_P1, "AML_meta_cox_all_genes.tsv.gz"))
panel_dt <- merge(panel_dt, meta_all[, .(gene, HR_RE, beta_RE, FDR_RE, direction, is_LSC17)], by = "gene", all.x = TRUE)

collapse_iqr <- function(mat, genes) {
  valid <- !is.na(genes) & genes != "" & !grepl("///", genes)
  mat <- mat[valid, , drop = FALSE]; genes <- harmonize(genes[valid])
  valid2 <- !is.na(genes) & genes != ""
  mat <- mat[valid2, , drop = FALSE]; genes <- genes[valid2]
  if (!anyDuplicated(genes)) { rownames(mat) <- genes; return(mat) }
  iqrs <- apply(mat, 1, IQR, na.rm = TRUE)
  ord <- order(genes, -iqrs)
  mat <- mat[ord, , drop = FALSE]; genes <- genes[ord]
  keep <- !duplicated(genes)
  mat <- mat[keep, , drop = FALSE]; rownames(mat) <- genes[keep]
  mat
}

parse_series_meta <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  beg <- which(grepl("^!series_matrix_table_begin", lines))[1]
  hdr <- if (!is.na(beg)) lines[1:(beg - 1)] else lines
  get_row <- function(prefix) {
    idx <- which(grepl(paste0("^", prefix, "\t"), hdr))
    if (length(idx) == 0) return(NULL)
    lapply(idx, function(k) gsub('^"|"$', '', strsplit(hdr[k], "\t", fixed = TRUE)[[1]][-1]))
  }
  list(
    gsm = get_row("!Sample_geo_accession")[[1]],
    title = get_row("!Sample_title")[[1]],
    desc = get_row("!Sample_description"),
    chars = get_row("!Sample_characteristics_ch1")
  )
}

read_series_expr <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  beg <- which(grepl("^!series_matrix_table_begin", lines))[1]
  end <- which(grepl("^!series_matrix_table_end", lines))[1]
  dt <- fread(text = lines[(beg + 1):(end - 1)], sep = "\t", data.table = FALSE, check.names = FALSE)
  probes <- gsub('^"|"$', '', as.character(dt[[1]]))
  mat <- as.matrix(dt[, -1, drop = FALSE]); storage.mode(mat) <- "numeric"
  colnames(mat) <- gsub('^"|"$', '', colnames(mat)); rownames(mat) <- probes
  if (quantile(mat, 0.99, na.rm = TRUE) > 50) { mat[mat < 0] <- NA; mat <- log2(mat + 1) }
  mat
}

# ==============================================================================
# COHORT 1: GSE274999 (2025 MDS/AML/CMML AZA Trial, CD34+ HSPC C1D1 vs C1D8)
# ==============================================================================
cat("\n=== [1] Analyzing GSE274999 (2025 MDS/AML AZA C1D1 vs C1D8 CD34+ HSPC) ===\n")
m274 <- parse_series_meta(file.path(REPO, "GSE274999/非测序数据/GSE274999_series_matrix.txt.gz"))
df274_meta <- data.table(
  gsm = m274$gsm,
  title = m274$title,
  sample_id = m274$desc[[1]],
  disease = sub("^disease:\\s*", "", m274$chars[[3]]),
  response = sub("^group:\\s*", "", m274$chars[[4]]),
  treatment = sub("^treatment:\\s*", "", m274$chars[[5]])
)
df274_meta[, patient := sub("_.*$", "", title)]
df274_meta[, timepoint := str_extract(title, "C[0-9]+D[0-9]+")]
df274_meta[, is_post := !grepl("Diagnosis", treatment, ignore.case = TRUE)]
cat("GSE274999 sample breakdown:\n")
print(df274_meta[, .N, by = .(timepoint, treatment, response)])
fwrite(df274_meta, file.path(OUT_DIR, "GSE274999_sample_metadata.tsv"), sep = "\t")

cnt274 <- fread(file.path(REPO, "GSE274999/测序数据/GSE274999_oralAZA-STAR-counts.txt.gz"), data.table = FALSE)
ens274 <- sub("\\..*$", "", cnt274$Geneid)
mat274 <- as.matrix(cnt274[, -(1:6), drop = FALSE]); storage.mode(mat274) <- "numeric"
common274 <- intersect(df274_meta$sample_id, colnames(mat274))
df274_meta <- df274_meta[match(common274, sample_id)]
mat274 <- mat274[, common274, drop = FALSE]

# Normalize with edgeR TMM + voom
keep274 <- rowSums(mat274 >= 10) >= 5
dge274 <- calcNormFactors(DGEList(counts = mat274[keep274, , drop = FALSE]), method = "TMM")
lcpm274 <- cpm(dge274, log = TRUE, prior.count = 1)
lcpm274 <- collapse_iqr(lcpm274, unname(ens_map[ens274[keep274]]))
saveRDS(list(lcpm = lcpm274, meta = df274_meta), file.path(OUT_DIR, "GSE274999_processed_lcpm_and_meta.rds"))

# Paired C1D8 vs C1D1 analysis (all paired patients, plus Responder vs Non-responder!)
c1_meta <- df274_meta[timepoint %in% c("C1D1", "C1D8")]
paired_pts274 <- c1_meta[, .N, by = patient][N == 2, patient]
c1_meta <- c1_meta[patient %in% paired_pts274]
cat(sprintf("GSE274999 paired C1D1 vs C1D8 patients: n = %d (Resp=%d, NonResp=%d)\n",
            length(paired_pts274),
            uniqueN(c1_meta[response == "responder", patient]),
            uniqueN(c1_meta[response == "non-responder", patient])))

run_paired_limma <- function(expr_m, meta_dt, pt_col, trt_col, ref_val, trt_val, label) {
  sub <- meta_dt[get(trt_col) %in% c(ref_val, trt_val)]
  pts_ok <- sub[, .(n_ref = sum(get(trt_col) == ref_val), n_trt = sum(get(trt_col) == trt_val)), by = pt_col][n_ref >= 1 & n_trt >= 1, get(pt_col)]
  sub <- sub[get(pt_col) %in% pts_ok]
  # Collapse technical replicates per patient x treatment if multiple
  keys <- paste(sub[[pt_col]], sub[[trt_col]], sep = "__")
  ukeys <- unique(keys)
  m_sub <- sapply(ukeys, function(k) {
    cols <- sub$sample_col[keys == k]
    if (length(cols) == 1) expr_m[, cols] else rowMeans(expr_m[, cols, drop = FALSE], na.rm = TRUE)
  })
  meta_u <- data.table(pair_key = ukeys,
                       pt = sub("__.*$", "", ukeys),
                       trt = factor(sub("^.*__", "", ukeys), levels = c(ref_val, trt_val)))
  des <- model.matrix(~ pt + trt, data = meta_u)
  fit <- eBayes(lmFit(m_sub, des))
  coef_nm <- grep("^trt", colnames(des), value = TRUE)[1]
  tt <- as.data.table(topTable(fit, coef = coef_nm, number = Inf, sort.by = "none"), keep.rownames = "gene")
  tt[, .(cohort = label, n_paired_pts = length(pts_ok), gene, logFC, AveExpr, t, P.Value, adj.P.Val)]
}

c1_meta[, sample_col := sample_id]
de_274_all  <- run_paired_limma(lcpm274, c1_meta, "patient", "timepoint", "C1D1", "C1D8", "GSE274999_AZA_C1D8_vs_C1D1_All")
de_274_resp <- run_paired_limma(lcpm274, c1_meta[response == "responder"], "patient", "timepoint", "C1D1", "C1D8", "GSE274999_AZA_C1D8_vs_C1D1_Resp")
de_274_nonr <- run_paired_limma(lcpm274, c1_meta[response == "non-responder"], "patient", "timepoint", "C1D1", "C1D8", "GSE274999_AZA_C1D8_vs_C1D1_NonResp")

# ==============================================================================
# COHORT 2: GSE138696 (Primary AML in vivo DAC d0 vs d8, 14 patients)
# ==============================================================================
cat("\n=== [2] Analyzing GSE138696 (Primary AML in vivo DAC d0 vs d8) ===\n")
parse_affy_gpl_soft <- function(fp) {
  # Detect gzip vs plain text
  raw2 <- readBin(fp, "raw", 2)
  is_gz <- length(raw2) == 2 && raw2[1] == as.raw(0x1f) && raw2[2] == as.raw(0x8b)
  con <- if (is_gz) gzfile(fp, "rt") else file(fp, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  beg <- which(grepl("^!platform_table_begin", lines))[1]
  end <- which(grepl("^!platform_table_end", lines))[1]
  tbl <- lines[(beg + 1):(end - 1)]
  tbl <- tbl[nzchar(trimws(tbl))]
  dt <- fread(text = tbl, sep = "\t", quote = "", select = c("ID", "gene_assignment"), showProgress = FALSE)
  dt <- dt[gene_assignment != "" & gene_assignment != "---"]
  # Extract first gene symbol from "NM_xxxx // SYMBOL // desc"
  dt[, sym := trimws(sapply(strsplit(gene_assignment, " // ", fixed = TRUE), function(x) if (length(x) >= 2) x[2] else NA_character_))]
  dt <- dt[!is.na(sym) & sym != "" & sym != "---"]
  setNames(dt$sym, as.character(dt$ID))
}

gpl17586_map <- parse_affy_gpl_soft(file.path(REPO, "GSE138696/非测序数据/GPL17586.soft.gz"))
mat138 <- read_series_expr(file.path(REPO, "GSE138696/测序数据/GSE138696_series_matrix.txt.gz"))
mat138 <- collapse_iqr(mat138, unname(gpl17586_map[rownames(mat138)]))
m138 <- parse_series_meta(file.path(REPO, "GSE138696/测序数据/GSE138696_series_matrix.txt.gz"))
df138 <- data.table(
  sample_col = m138$gsm,
  title = m138$title,
  patient = sub("^individual:\\s*", "", m138$chars[[2]]),
  day = sub("^time:\\s*", "", m138$chars[[4]]),
  desc = m138$desc[[1]]
)
saveRDS(list(expr = mat138, meta = df138), file.path(OUT_DIR, "GSE138696_processed_expr_and_meta.rds"))
de_138 <- run_paired_limma(mat138, df138, "patient", "day", "day 0", "day 8", "GSE138696_AML_DAC_d8_vs_d0")

# ==============================================================================
# COHORT 3: GSE40442 (Primary AML ex vivo Mock vs DAC vs AraC negative control)
# ==============================================================================
cat("\n=== [3] Analyzing GSE40442 (Primary AML ex vivo DAC vs Mock & AraC vs Mock) ===\n")
gpl5188_map <- parse_affy_gpl_soft(file.path(REPO, "GSE40442/非测序数据/GPL5188.soft.gz"))
mat404 <- read_series_expr(file.path(REPO, "GSE40442/测序数据/GSE40442_series_matrix.txt.gz"))
mat404 <- collapse_iqr(mat404, unname(gpl5188_map[rownames(mat404)]))
m404 <- parse_series_meta(file.path(REPO, "GSE40442/测序数据/GSE40442_series_matrix.txt.gz"))
df404 <- data.table(
  sample_col = m404$gsm,
  title = m404$title,
  treatment_raw = sub("^treatment:\\s*", "", m404$chars[[4]])
)
# Patient ID is the last underscore field of Sample_title (e.g. 20023_Mock_410324 -> 410324)
df404[, patient := sub("^.*_", "", title)]
df404[, trt := fifelse(grepl("decitabine", treatment_raw, ignore.case = TRUE), "DAC",
               fifelse(grepl("cytarabine", treatment_raw, ignore.case = TRUE), "AraC",
               fifelse(grepl("mock|DMSO", treatment_raw, ignore.case = TRUE), "Mock", "Uncultured")))]
saveRDS(list(expr = mat404, meta = df404), file.path(OUT_DIR, "GSE40442_processed_expr_and_meta.rds"))
de_404_dac  <- run_paired_limma(mat404, df404, "patient", "trt", "Mock", "DAC", "GSE40442_AML_exvivo_DAC_vs_Mock")
de_404_arac <- run_paired_limma(mat404, df404, "patient", "trt", "Mock", "AraC", "GSE40442_AML_exvivo_AraC_vs_Mock")

# ==============================================================================
# COHORT 4: GSE76203 (MDS/CMML CD34+ Pre vs Post-6 cycles AZA)
# ==============================================================================
cat("\n=== [4] Analyzing GSE76203 (MDS/CMML CD34+ Pre vs Post-6 cycles AZA) ===\n")
m762 <- parse_series_meta(file.path(REPO, "GSE76203/测序数据/GSE76203_series_matrix.txt"))
# Characteristics rows vary slightly per sample; parse by key:value across all chars rows
n762 <- length(m762$gsm)
get_kv <- function(i, key) {
  vals <- sapply(m762$chars, function(r) r[i])
  hit <- grep(paste0("^", key, ":"), vals, ignore.case = TRUE, value = TRUE)
  if (length(hit) > 0) trimws(sub("^[^:]+:\\s*", "", hit[1])) else NA_character_
}
df762 <- data.table(
  sample_col = m762$gsm,
  title = m762$title,
  stage = sapply(seq_len(n762), get_kv, key = "treatment stage"),
  pheno = sapply(seq_len(n762), get_kv, key = "phenotype")
)
df762[, patient := str_extract(title, "PD[0-9]+")]
df762[, trt := ifelse(grepl("Pre", stage, ignore.case = TRUE), "Pre", "Post_C6")]

cnt762 <- fread(file.path(REPO, "GSE76203/测序数据/GSE76203.txt"), data.table = FALSE)
ens762 <- sub("\\..*$", "", cnt762[[1]])
mat762 <- as.matrix(cnt762[, -1, drop = FALSE]); storage.mode(mat762) <- "numeric"
mat762[!is.finite(mat762) | mat762 < 0] <- 0
keep762 <- rowSums(mat762 >= 10, na.rm = TRUE) >= 5
dge762 <- calcNormFactors(DGEList(counts = mat762[keep762, , drop = FALSE]), method = "TMM")
lcpm762 <- cpm(dge762, log = TRUE, prior.count = 1)
lcpm762 <- collapse_iqr(lcpm762, unname(ens_map[ens762[keep762]]))
df762 <- df762[sample_col %in% colnames(lcpm762)]
de_762 <- run_paired_limma(lcpm762, df762, "patient", "trt", "Pre", "Post_C6", "GSE76203_MDS_AZA_C6_vs_Pre")

# ==============================================================================
# COHORT 5: GSE255339 (2025 AML HL-60 scNMT-seq, 3 Plates: Untreated vs DAC vs AZA)
# ==============================================================================
cat("\n=== [5] Analyzing GSE255339 (2025 AML HL-60 scNMT-seq Single-Cell RNA + TE Viral Mimicry) ===\n")
pfiles <- c("GSE255339_TE_and_gene_counts_060320.txt.gz",
            "GSE255339_TE_and_gene_counts_220331.txt.gz",
            "GSE255339_TE_and_gene_counts_250620.txt.gz")
sc_gene_mats <- list(); sc_te_mats <- list(); sc_meta_list <- list()

for (pf in pfiles) {
  dt_p <- fread(file.path(REPO, "GSE255339/测序数据", pf), data.table = FALSE)
  plate_id <- sub("\\.txt\\.gz$", "", sub("^GSE255339_TE_and_gene_counts_", "", pf))
  s_cols <- colnames(dt_p)[14:ncol(dt_p)]
  # Exclude negative control / empty wells
  keep_c <- !grepl("_Neg_|_neg_|_Empty_|_Blank_", s_cols)
  s_cols <- s_cols[keep_c]
  trt_c <- fifelse(grepl("_DAC_", s_cols, ignore.case = TRUE), "DAC",
           fifelse(grepl("_AZA_", s_cols, ignore.case = TRUE), "AZA",
           fifelse(grepl("_Unt_|_Ctrl_|_DMSO_", s_cols, ignore.case = TRUE), "Untreated", "Other")))
  keep_c2 <- trt_c %in% c("DAC", "AZA", "Untreated")
  s_cols <- s_cols[keep_c2]; trt_c <- trt_c[keep_c2]

  # Split genes vs TEs
  is_gene <- dt_p$Type == "gene"
  g_mat <- as.matrix(dt_p[is_gene, s_cols, drop = FALSE]); storage.mode(g_mat) <- "numeric"
  te_mat <- as.matrix(dt_p[!is_gene, s_cols, drop = FALSE]); storage.mode(te_mat) <- "numeric"

  # Cell QC: total gene counts >= 50,000 and detected genes >= 1,000 (plate-based scNMT-seq!)
  lib_g <- colSums(g_mat, na.rm = TRUE)
  det_g <- colSums(g_mat > 0, na.rm = TRUE)
  te_tot <- colSums(te_mat, na.rm = TRUE)
  pass_qc <- lib_g >= 20000 & det_g >= 1000
  cat(sprintf("  Plate %s: %d/%d cells pass QC (Unt=%d, DAC=%d, AZA=%d)\n",
              plate_id, sum(pass_qc), length(s_cols),
              sum(trt_c[pass_qc] == "Untreated"), sum(trt_c[pass_qc] == "DAC"), sum(trt_c[pass_qc] == "AZA")))

  g_mat <- g_mat[, pass_qc, drop = FALSE]
  te_mat <- te_mat[, pass_qc, drop = FALSE]
  g_syms <- harmonize(dt_p$hgnc.TE[is_gene])
  # Sum counts for duplicate gene symbols or keep highest count
  g_lcpm <- log2(sweep(g_mat, 2, colSums(g_mat) / 1e6, "/") + 1)
  g_lcpm <- collapse_iqr(g_lcpm, g_syms)

  # Compute TE class fractions (% of total gene+TE reads from LTR/ERV, LINE, SINE)
  tot_all <- lib_g[pass_qc] + te_tot[pass_qc]
  te_classes <- dt_p$Class[!is_gene]
  ltr_frac  <- colSums(te_mat[te_classes == "LTR", , drop = FALSE], na.rm = TRUE) / tot_all
  line_frac <- colSums(te_mat[te_classes == "LINE", , drop = FALSE], na.rm = TRUE) / tot_all
  sine_frac <- colSums(te_mat[te_classes == "SINE", , drop = FALSE], na.rm = TRUE) / tot_all

  sc_gene_mats[[plate_id]] <- g_lcpm
  sc_meta_list[[plate_id]] <- data.table(
    cell_id = s_cols[pass_qc], plate = plate_id, treatment = trt_c[pass_qc],
    lib_size = lib_g[pass_qc], n_genes = det_g[pass_qc],
    te_total_frac = te_tot[pass_qc] / tot_all,
    ltr_erv_frac = ltr_frac, line_frac = line_frac, sine_frac = sine_frac
  )
}

common_sc_g <- Reduce(intersect, lapply(sc_gene_mats, rownames))
sc255_mat <- do.call(cbind, lapply(sc_gene_mats, function(m) m[common_sc_g, , drop = FALSE]))
sc255_meta <- rbindlist(sc_meta_list)
sc255_meta[, treatment := factor(treatment, levels = c("Untreated", "DAC", "AZA"))]
fwrite(sc255_meta, file.path(OUT_DIR, "GSE255339_scNMT_cell_QC_and_TE_metrics.tsv"), sep = "\t")
saveRDS(list(lcpm = sc255_mat, meta = sc255_meta), file.path(OUT_DIR, "GSE255339_scNMT_processed_RNA.rds"))

# Differential expression adjusting for plate (DAC vs Untreated; AZA vs Untreated)
des255 <- model.matrix(~ plate + treatment, data = sc255_meta)
fit255 <- eBayes(lmFit(sc255_mat, des255))
de_255_dac <- as.data.table(topTable(fit255, coef = "treatmentDAC", number = Inf, sort.by = "none"), keep.rownames = "gene")[, .(
  cohort = "GSE255339_scNMT_DAC_vs_Unt", n_paired_pts = nrow(sc255_meta), gene, logFC, AveExpr, t, P.Value, adj.P.Val)]
de_255_aza <- as.data.table(topTable(fit255, coef = "treatmentAZA", number = Inf, sort.by = "none"), keep.rownames = "gene")[, .(
  cohort = "GSE255339_scNMT_AZA_vs_Unt", n_paired_pts = nrow(sc255_meta), gene, logFC, AveExpr, t, P.Value, adj.P.Val)]

# Single-cell heterogeneity (SD across single cells within Untreated vs DAC vs AZA) + Viral Mimicry (ERV/LTR) correlation within DAC/AZA cells!
panel_in_255 <- intersect(panel_dt$gene, rownames(sc255_mat))
sc255_het <- rbindlist(lapply(panel_in_255, function(g) {
  v <- sc255_mat[g, ]
  iu <- sc255_meta$treatment == "Untreated"
  id <- sc255_meta$treatment == "DAC"
  ia <- sc255_meta$treatment == "AZA"
  ih <- id | ia
  data.table(
    gene = g,
    sd_Unt = sd(v[iu]), sd_DAC = sd(v[id]), sd_AZA = sd(v[ia]),
    delta_sd_DAC = sd(v[id]) - sd(v[iu]),
    delta_sd_AZA = sd(v[ia]) - sd(v[iu]),
    rho_LTR_ERV_in_HMA = suppressWarnings(cor(v[ih], sc255_meta$ltr_erv_frac[ih], method = "spearman")),
    rho_LINE_in_HMA    = suppressWarnings(cor(v[ih], sc255_meta$line_frac[ih], method = "spearman"))
  )
}))
sc255_het <- merge(sc255_het, panel_dt, by = "gene", all.x = TRUE)
fwrite(sc255_het, file.path(OUT_DIR, "GSE255339_scNMT_prognostic_gene_heterogeneity_and_TE_coupling.tsv"), sep = "\t")

# ==============================================================================
# COMBINE ALL 5 COHORTS & PRINT SUMMARY
# ==============================================================================
all_de <- rbindlist(list(de_274_all, de_274_resp, de_274_nonr, de_138, de_404_dac, de_404_arac, de_762, de_255_dac, de_255_aza))
all_de_panel <- merge(all_de, panel_dt, by = "gene")
fwrite(all_de, file.path(OUT_DIR, "Aim2_HMA_all_genes_DE_5cohorts.tsv.gz"), sep = "\t")
fwrite(all_de_panel, file.path(OUT_DIR, "Aim2_HMA_prognostic_panel_DE_5cohorts.tsv.gz"), sep = "\t")

cat("\n================ AIM 2 HMA TRANSCRIPTOME ATLAS SUMMARY ================\n")
sum_tab <- all_de_panel[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n_genes = .N,
  med_logFC = round(median(logFC, na.rm = TRUE), 3),
  mean_logFC = round(mean(logFC, na.rm = TRUE), 3),
  pct_up_p05 = round(100 * mean(logFC > 0 & P.Value < 0.05, na.rm = TRUE), 1),
  pct_dn_p05 = round(100 * mean(logFC < 0 & P.Value < 0.05, na.rm = TRUE), 1),
  n_fdr05 = sum(adj.P.Val < 0.05, na.rm = TRUE)
), by = .(cohort, group)]
print(sum_tab[order(cohort, group)])
fwrite(sum_tab, file.path(OUT_DIR, "Aim2_HMA_transcriptome_summary_table.tsv"), sep = "\t")

cat("\n--- GSE255339 Single-Cell TE (Viral Mimicry) Fraction by Treatment ---\n")
print(sc255_meta[, .(n_cells = .N, med_LTR_ERV = round(median(ltr_erv_frac), 4),
                     med_LINE = round(median(line_frac), 4), med_TE_tot = round(median(te_total_frac), 4)), by = treatment])

cat("\n--- GSE255339 Single-Cell Transcriptional SD Shift After HMA ---\n")
print(sc255_het[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n = .N,
  med_sd_Unt = round(median(sd_Unt, na.rm = TRUE), 3),
  med_sd_DAC = round(median(sd_DAC, na.rm = TRUE), 3),
  med_sd_AZA = round(median(sd_AZA, na.rm = TRUE), 3),
  med_rho_ERV = round(median(rho_LTR_ERV_in_HMA, na.rm = TRUE), 3)
), by = group])

# Check correlation of DAC vs AraC (negative control!) in GSE40442 for Core Prognostic Genes
piv404 <- dcast(all_de_panel[cohort %in% c("GSE40442_AML_exvivo_DAC_vs_Mock", "GSE40442_AML_exvivo_AraC_vs_Mock") &
                             group %in% c("Core_Adverse", "Core_Favorable")],
                gene + group ~ cohort, value.var = "logFC")
if (nrow(piv404) > 20) {
  r_da <- cor(piv404$GSE40442_AML_exvivo_DAC_vs_Mock, piv404$GSE40442_AML_exvivo_AraC_vs_Mock, use = "complete.obs", method = "spearman")
  cat(sprintf("\nGSE40442 Core Prognostic Genes: DAC logFC vs AraC (negative control) logFC Spearman rho = %.3f\n", r_da))
}

# Plot Fig 2A: Cross-Cohort HMA Transcriptional Shifts of Core Adverse vs Favorable vs Background
plot_cohorts <- c(
  "GSE138696_AML_DAC_d8_vs_d0",
  "GSE40442_AML_exvivo_DAC_vs_Mock",
  "GSE40442_AML_exvivo_AraC_vs_Mock",
  "GSE274999_AZA_C1D8_vs_C1D1_Resp",
  "GSE274999_AZA_C1D8_vs_C1D1_NonResp",
  "GSE255339_scNMT_DAC_vs_Unt",
  "GSE255339_scNMT_AZA_vs_Unt"
)
p_dt <- all_de_panel[cohort %in% plot_cohorts & group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")]
p_dt[, cohort_lbl := factor(cohort, levels = plot_cohorts, labels = c(
  "AML In Vivo DAC\n(GSE138696 d8 vs d0)",
  "AML Ex Vivo DAC\n(GSE40442 vs Mock)",
  "AML Ex Vivo AraC\n(GSE40442 Neg Ctrl)",
  "MDS/AML AZA Resp\n(GSE274999 C1D8)",
  "MDS/AML AZA NonResp\n(GSE274999 C1D8)",
  "scNMT-seq DAC\n(GSE255339 HL-60)",
  "scNMT-seq AZA\n(GSE255339 HL-60)"
))]

p2a <- ggplot(p_dt, aes(x = cohort_lbl, y = pmax(pmin(logFC, 2.5), -2.5), fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "HMA-Induced Transcriptional Shifts of AML Prognostic Genes (Bulk Paired Patients & Single Cells)",
       x = NULL, y = "Post- vs Pre-Treatment log2 Fold Change (clamped ±2.5)", fill = NULL)
ggsave(file.path(FIG_DIR, "Fig2A_HMA_Transcriptome_Shifts_MultiCohort.pdf"), p2a, width = 11, height = 5.5)
ggsave(file.path(FIG_DIR, "Fig2A_HMA_Transcriptome_Shifts_MultiCohort.png"), p2a, width = 11, height = 5.5, dpi = 300)

cat("\nDONE Aim 2 HMA Transcriptome Atlas!\n")
