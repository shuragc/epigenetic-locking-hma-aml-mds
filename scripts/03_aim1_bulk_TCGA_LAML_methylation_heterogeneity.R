#!/usr/bin/env Rscript
# ==============================================================================
# Aim 1 (Bulk Main Discovery): TCGA-LAML Paired DNA Methylation (450K) &
# Transcriptome (HiSeqV2) Heterogeneity, Confounder-Adjusted Coupling Taxonomy,
# Driver-Mutation Stratification, and Methylation Survival Analysis (n = 170)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_P1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/phase1_prognostic_genes"
RES_SC <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim1_bulk"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== [1] Loading HGNC Harmonizer & Prognostic / Background Gene Panel ===\n")
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"),
              sep = "\t", quote = "", showProgress = FALSE)[status == "Approved" & symbol != ""]
approved_set <- unique(hgnc$symbol)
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

meta_all <- fread(file.path(RES_P1, "AML_meta_cox_all_genes.tsv.gz"))
panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
panel_dt <- merge(panel_dt, meta_all[, .(gene, HR_RE, beta_RE, FDR_RE, direction, is_LSC17, is_Tier1_Prognostic)], by = "gene", all.x = TRUE)
eval_genes <- unique(panel_dt$gene)
cat(sprintf("Evaluating %d genes (%d Core Adverse, %d Core Favorable, %d Anchors, %d Matched BG)\n",
            length(eval_genes),
            sum(panel_dt$group == "Core_Adverse"),
            sum(panel_dt$group == "Core_Favorable"),
            sum(panel_dt$group == "Classic_Anchor"),
            sum(panel_dt$group == "Matched_Background")))

# ==============================================================================
# [2] Parse Illumina 450K Manifest (GPL13534) -> 5 Functional Compartments
# ==============================================================================
cat("\n=== [2] Parsing Illumina 450K Manifest (GPL13534) ===\n")
annot_gz <- file.path(REPO, "GPL13534/非测序数据/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz")
stopifnot("GPL13534 manifest not downloaded yet!" = file.exists(annot_gz))

man <- fread(annot_gz, skip = "IlmnID", select = c(
  "IlmnID", "CHR", "MAPINFO", "UCSC_RefGene_Name", "UCSC_RefGene_Group",
  "Relation_to_UCSC_CpG_Island", "Enhancer", "DHS"
), showProgress = FALSE)
# Keep autosomal CpG probes only
man <- man[grepl("^cg", IlmnID) & !(CHR %in% c("X", "Y", "")) & UCSC_RefGene_Name != ""]
cat(sprintf("Autosomal gene-annotated 450K probes: %d\n", nrow(man)))

# Expand semicolon-separated UCSC_RefGene_Name & UCSC_RefGene_Group 1-to-1
expand_450k <- function(dt) {
  gn_list <- strsplit(dt$UCSC_RefGene_Name, ";", fixed = TRUE)
  gp_list <- strsplit(dt$UCSC_RefGene_Group, ";", fixed = TRUE)
  lens <- lengths(gn_list)
  lens2 <- lengths(gp_list)
  ok <- lens == lens2 & lens > 0
  dt <- dt[ok]; gn_list <- gn_list[ok]; gp_list <- gp_list[ok]; lens <- lens[ok]
  res <- data.table(
    probe = rep(dt$IlmnID, lens),
    chr = rep(dt$CHR, lens),
    pos = rep(dt$MAPINFO, lens),
    gene_raw = unlist(gn_list),
    region = unlist(gp_list),
    cgi_rel = rep(dt$Relation_to_UCSC_CpG_Island, lens),
    enhancer = rep(tolower(as.character(dt$Enhancer)) == "true", lens),
    dhs = rep(tolower(as.character(dt$DHS)) == "true", lens)
  )
  res[, gene := harmonize(gene_raw)]
  res <- res[gene %in% eval_genes]
  unique(res[, .(probe, chr, pos, gene, region, cgi_rel, enhancer, dhs)])
}

probe_map <- expand_450k(man)
probe_map[is.na(cgi_rel) | cgi_rel == "", cgi_rel := "OpenSea"]
probe_map[, compartment := fifelse(
  region %in% c("TSS200", "TSS1500") & cgi_rel == "Island", "Promoter_CGI",
  fifelse(region %in% c("TSS200", "TSS1500") & cgi_rel != "Island", "Promoter_NonCGI",
  fifelse(region %in% c("5'UTR", "1stExon"), "UTR5_1stExon",
  fifelse(region == "Body", "Gene_Body", "UTR3")))
)]
# Also create an Enhancer compartment (probes with Enhancer==TRUE linked to the gene)
enh_map <- unique(probe_map[enhancer == TRUE, .(probe, gene, compartment = "Enhancer")])
comp_map <- rbind(
  unique(probe_map[compartment != "UTR3", .(probe, gene, compartment)]),
  enh_map
)
fwrite(comp_map, file.path(OUT_DIR, "450K_probe_to_gene_compartment_map.tsv.gz"), sep = "\t")
cat("Probe-to-compartment counts:\n")
print(comp_map[, .(n_probes = uniqueN(probe), n_genes = uniqueN(gene)), by = compartment])

# ==============================================================================
# [3] Load Paired TCGA-LAML Methylation, Expression, CNV, MAF, Clinical & Hierarchy
# ==============================================================================
cat("\n=== [3] Loading Paired TCGA-LAML Multi-Omics ===\n")
expr_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/HiSeqV2.gz"), data.table = FALSE)
expr_genes <- harmonize(expr_dt[[1]])
expr_mat <- as.matrix(expr_dt[, -1, drop = FALSE])
storage.mode(expr_mat) <- "numeric"
# Deduplicate harmonized symbols by IQR
iqrs <- apply(expr_mat, 1, IQR, na.rm = TRUE)
ord <- order(expr_genes, -iqrs)
expr_mat <- expr_mat[ord, , drop = FALSE]; expr_genes <- expr_genes[ord]
keep_e <- !duplicated(expr_genes) & expr_genes != ""
expr_mat <- expr_mat[keep_e, , drop = FALSE]; rownames(expr_mat) <- expr_genes[keep_e]
colnames(expr_mat) <- substr(colnames(expr_mat), 1, 12)
expr_mat <- expr_mat[, !duplicated(colnames(expr_mat)), drop = FALSE]

# Load 450K methylation subsetted to relevant probes for speed & memory!
need_probes <- unique(comp_map$probe)
meth_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/HumanMethylation450.gz"), showProgress = FALSE)
setnames(meth_dt, 1, "probe")
meth_sub <- meth_dt[probe %in% need_probes]
rm(meth_dt); gc(verbose = FALSE)
m_probes <- meth_sub$probe
meth_mat <- as.matrix(meth_sub[, -1, with = FALSE])
storage.mode(meth_mat) <- "numeric"
rownames(meth_mat) <- m_probes
colnames(meth_mat) <- substr(colnames(meth_mat), 1, 12)
meth_mat <- meth_mat[, !duplicated(colnames(meth_mat)), drop = FALSE]

# Paired patients
pts <- intersect(colnames(expr_mat), colnames(meth_mat))
expr_mat <- expr_mat[, pts, drop = FALSE]
meth_mat <- meth_mat[, pts, drop = FALSE]
# Drop probes with >20% missing across paired samples
meth_mat <- meth_mat[rowMeans(is.na(meth_mat)) <= 0.2, , drop = FALSE]
cat(sprintf("Paired TCGA-LAML cohort: n = %d patients | %d retained CpG probes | %d genes\n",
            length(pts), nrow(meth_mat), nrow(expr_mat)))

# Load GISTIC2 CNV
cnv_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/Gistic2_CopyNumber_Gistic2_all_data_by_genes.gz"), data.table = FALSE)
cnv_genes <- harmonize(cnv_dt[[1]])
cnv_mat <- as.matrix(cnv_dt[, -1, drop = FALSE]); storage.mode(cnv_mat) <- "numeric"
colnames(cnv_mat) <- substr(colnames(cnv_mat), 1, 12)
keep_c <- !duplicated(cnv_genes) & cnv_genes != ""
cnv_mat <- cnv_mat[keep_c, !duplicated(colnames(cnv_mat)), drop = FALSE]
rownames(cnv_mat) <- cnv_genes[keep_c]

# Clinical covariates (OS, Age, BM Blast %, Cytogenetic Risk)
clin_os <- fread(file.path(REPO, "TCGA-LAML/非测序数据/cbioportal_laml_tcga_pan_can_atlas_2018_clinical_patient.tsv"))
clin_meta <- fread(file.path(REPO, "TCGA_LAML/非测序数据/LAML_clinicalMatrix.txt"))
clin_meta[, patientId := substr(sampleID, 1, 12)]
clin_meta <- clin_meta[!duplicated(patientId)]
clin <- data.table(patientId = pts)
clin <- merge(clin, clin_os[, .(patientId, OS_MONTHS = as.numeric(OS_MONTHS),
                                OS_EVENT = ifelse(grepl("^1", OS_STATUS), 1L, ifelse(grepl("^0", OS_STATUS), 0L, NA_integer_)),
                                SEX)], by = "patientId", all.x = TRUE)
clin <- merge(clin, clin_meta[, .(patientId,
                                  Age = as.numeric(age_at_initial_pathologic_diagnosis),
                                  BM_Blast = as.numeric(lab_procedure_bone_marrow_blast_cell_outcome_percent_value),
                                  PB_Blast = as.numeric(lab_procedure_blast_cell_outcome_percentage_value),
                                  CytoRisk = acute_myeloid_leukemia_calgb_cytogenetics_risk_category)],
              by = "patientId", all.x = TRUE)

# Bulk Hierarchy Composition Scores (Zeng 2025 / van Galen canonical markers, Z-scored across patients)
calc_sig <- function(glist) {
  g <- intersect(harmonize(glist), rownames(expr_mat))
  if (length(g) < 3) return(rep(0, length(pts)))
  z <- t(scale(t(expr_mat[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}
clin[, LSPC_score := calc_sig(c("CD34","SPINK2","PROM1","HLF","AVP","MECOM","DNMT3B","ADGRG1","LAPTM4B","SOCS2","HOXA9","MEIS1"))]
clin[, GMP_score  := calc_sig(c("MPO","ELANE","AZU1","PRTN3","CTSG","MS4A3","CEBPE"))]
clin[, Mono_score := calc_sig(c("CD14","S100A8","S100A9","FCN1","VCAN","LYZ","LILRB4","CSF1R","MAFB"))]
clin[, Ery_score  := calc_sig(c("GATA1","KLF1","GYPA","HBB","HBA1","ALAS2","EPOR","TFRC"))]
clin[, Hierarchy_Dominant := c("Primitive_LSPC", "GMP_like", "Monocytic_like", "Erythroid_like")[
  max.col(as.matrix(.SD), ties.method = "first")], .SDcols = c("LSPC_score", "GMP_score", "Mono_score", "Ery_score")]

# Parse MuTect MAF for epigenetic & canonical AML drivers
maf <- fread(file.path(REPO, "TCGA_LAML/测序数据/TCGA.LAML.mutect.somatic.maf.gz"),
             select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"), showProgress = FALSE)
maf[, patientId := substr(Tumor_Sample_Barcode, 1, 12)]
maf_ns <- maf[!(Variant_Classification %in% c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA"))]
drivers <- c("DNMT3A", "TET2", "IDH1", "IDH2", "NPM1", "FLT3", "TP53", "RUNX1", "ASXL1", "CEBPA", "WT1", "EZH2")
for (d in drivers) {
  mut_pts <- unique(maf_ns[Hugo_Symbol == d, patientId])
  clin[, (paste0("mut_", d)) := patientId %in% mut_pts]
}
clin[, Epigenetic_Group := fifelse(mut_IDH1 | mut_IDH2, "IDH1/2_mut",
                           fifelse(mut_TET2, "TET2_mut",
                           fifelse(mut_DNMT3A, "DNMT3A_mut", "Epigenetic_WT")))]
setkey(clin, patientId)
clin <- clin[pts]
fwrite(clin, file.path(OUT_DIR, "TCGA_LAML_paired170_clinical_hierarchy_mutations.tsv"), sep = "\t")
cat("Epigenetic driver distribution in paired n=170:\n")
print(table(clin$Epigenetic_Group))
cat("Dominant hierarchy subtype distribution in paired n=170:\n")
print(table(clin$Hierarchy_Dominant))

# ==============================================================================
# [4] Compute Gene x Compartment Methylation Matrix, Heterogeneity & Coupling
# ==============================================================================
cat("\n=== [4] Computing Compartment Methylation, Heterogeneity & Confounder-Adjusted Coupling ===\n")
comp_valid <- comp_map[probe %in% rownames(meth_mat) & gene %in% rownames(expr_mat)]

# Bimodality coefficient helper (Sarle's bimodality coefficient; >0.555 indicates bimodality)
bimod_coef <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 20 || sd(x) < 1e-6) return(NA_real_)
  z <- (x - mean(x)) / sd(x)
  skew <- mean(z^3)
  kurt_ex <- mean(z^4) - 3
  denom <- kurt_ex + 3 * ((n - 1)^2) / ((n - 2) * (n - 3))
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  (skew^2 + 1) / denom
}

# Build gene x compartment median-beta matrices & run heterogeneity + raw/adjusted coupling + methylation OS Cox
compartments <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")
res_rows <- list()
comp_meth_mats <- list()

# Pre-build covariate data frame (impute rare missing Age/Blast with median for regression)
cov_df <- data.frame(
  Age = ifelse(is.finite(clin$Age), clin$Age, median(clin$Age, na.rm = TRUE)),
  BM_Blast = ifelse(is.finite(clin$BM_Blast), clin$BM_Blast, median(clin$BM_Blast, na.rm = TRUE)),
  LSPC = clin$LSPC_score,
  GMP = clin$GMP_score,
  Mono = clin$Mono_score
)
os_ok <- is.finite(clin$OS_MONTHS) & clin$OS_MONTHS > 0 & is.finite(clin$OS_EVENT)
y_os <- Surv(clin$OS_MONTHS[os_ok], clin$OS_EVENT[os_ok])
ctrl_cox <- coxph.control(iter.max = 20)

for (comp in compartments) {
  cm <- comp_valid[compartment == comp]
  gs <- unique(cm$gene)
  cat(sprintf("  Processing compartment %-16s (%d genes, %d probe-gene pairs)...\n", comp, length(gs), nrow(cm)))
  g_mat <- matrix(NA_real_, nrow = length(gs), ncol = length(pts), dimnames = list(gs, pts))

  # Group probes by gene
  split_p <- split(cm$probe, cm$gene)
  out_dt_list <- vector("list", length(gs))

  for (i in seq_along(gs)) {
    g <- gs[i]
    ps <- split_p[[g]]
    if (length(ps) == 1) {
      mv <- as.numeric(meth_mat[ps, ])
    } else {
      mv <- apply(meth_mat[ps, , drop = FALSE], 2, median, na.rm = TRUE)
    }
    g_mat[i, ] <- mv
    ev <- as.numeric(expr_mat[g, ])

    ok <- is.finite(mv) & is.finite(ev)
    if (sum(ok) < 50 || sd(mv[ok]) < 1e-4 || sd(ev[ok]) < 1e-4) next

    # Heterogeneity metrics
    m_mean <- mean(mv[ok]); m_sd <- sd(mv[ok]); m_iqr <- IQR(mv[ok])
    m_r90 <- unname(diff(quantile(mv[ok], c(0.05, 0.95))))
    m_bc <- bimod_coef(mv[ok])
    e_mean <- mean(ev[ok]); e_sd <- sd(ev[ok]); e_iqr <- IQR(ev[ok]); e_bc <- bimod_coef(ev[ok])

    # Raw Spearman correlation
    sp <- suppressWarnings(cor.test(mv[ok], ev[ok], method = "spearman"))
    rho_raw <- unname(sp$estimate); p_raw <- sp$p.value

    # Confounder-adjusted regression: expr ~ meth + CNV + Age + BM_Blast + LSPC + GMP + Mono
    # Note: remove gene's own contribution from hierarchy score? Here using fixed canonical markers;
    # for the few genes inside the signature, sensitivity check still valid across 170 samples
    cnv_v <- if (g %in% rownames(cnv_mat)) as.numeric(cnv_mat[g, match(pts, colnames(cnv_mat))]) else rep(0, length(pts))
    cnv_v[!is.finite(cnv_v)] <- 0

    df_lm <- data.frame(
      y = as.numeric(scale(ev[ok])),
      m = as.numeric(scale(mv[ok])),
      cnv = cnv_v[ok],
      Age = cov_df$Age[ok],
      BM_Blast = cov_df$BM_Blast[ok],
      LSPC = cov_df$LSPC[ok],
      GMP = cov_df$GMP[ok],
      Mono = cov_df$Mono[ok]
    )
    fit_full <- lm(y ~ m + cnv + Age + BM_Blast + LSPC + GMP + Mono, data = df_lm)
    fit_red  <- lm(y ~ cnv + Age + BM_Blast + LSPC + GMP + Mono, data = df_lm)
    sm <- summary(fit_full)$coefficients
    beta_adj <- if ("m" %in% rownames(sm)) sm["m", "Estimate"] else NA_real_
    p_adj    <- if ("m" %in% rownames(sm)) sm["m", "Pr(>|t|)"] else NA_real_
    r2_full  <- summary(fit_full)$r.squared
    r2_red   <- summary(fit_red)$r.squared
    partial_r2_meth <- max(0, (r2_full - r2_red) / max(1e-8, 1 - r2_red))
    # Partial correlation (signed sqrt of partial R2)
    rho_adj <- sign(beta_adj) * sqrt(partial_r2_meth)

    # Also compute partial correlation adjusted ONLY for CNV + Age + Blast (no hierarchy, to isolate hierarchy confounding!)
    fit_nohier <- lm(y ~ m + cnv + Age + BM_Blast, data = df_lm)
    sm_nh <- summary(fit_nohier)$coefficients
    beta_nohier <- if ("m" %in% rownames(sm_nh)) sm_nh["m", "Estimate"] else NA_real_
    p_nohier    <- if ("m" %in% rownames(sm_nh)) sm_nh["m", "Pr(>|t|)"] else NA_real_

    # Methylation OS Cox (univariable on z-scored methylation & joint with expression)
    ok_s <- ok & os_ok
    meth_hr <- NA_real_; meth_cox_p <- NA_real_; joint_meth_p <- NA_real_; joint_expr_p <- NA_real_
    if (sum(ok_s) >= 50) {
      mz <- as.numeric(scale(mv[ok_s]))
      ez <- as.numeric(scale(ev[ok_s]))
      ys <- Surv(clin$OS_MONTHS[ok_s], clin$OS_EVENT[ok_s])
      fc1 <- tryCatch(coxph.fit(matrix(mz, ncol = 1), ys, NULL, rep(0, sum(ok_s)), 0, ctrl_cox, rep(1, sum(ok_s)), "efron", NULL), error = function(e) NULL)
      if (!is.null(fc1) && is.finite(fc1$coefficients[1]) && fc1$var[1, 1] > 0) {
        meth_hr <- exp(fc1$coefficients[1])
        meth_cox_p <- 2 * pnorm(-abs(fc1$coefficients[1] / sqrt(fc1$var[1, 1])))
      }
      fc2 <- tryCatch(coxph.fit(cbind(mz, ez), ys, NULL, rep(0, sum(ok_s)), c(0, 0), ctrl_cox, rep(1, sum(ok_s)), "efron", NULL), error = function(e) NULL)
      if (!is.null(fc2) && all(is.finite(fc2$coefficients)) && all(diag(fc2$var) > 0)) {
        joint_meth_p <- 2 * pnorm(-abs(fc2$coefficients[1] / sqrt(fc2$var[1, 1])))
        joint_expr_p <- 2 * pnorm(-abs(fc2$coefficients[2] / sqrt(fc2$var[2, 2])))
      }
    }

    # Driver-mutation stratified Spearman coupling (IDH1/2+TET2 vs DNMT3A vs Epigenetic_WT)
    sub_rho <- function(mask) {
      idx <- ok & mask
      if (sum(idx) >= 15 && sd(mv[idx]) > 1e-4 && sd(ev[idx]) > 1e-4) suppressWarnings(cor(mv[idx], ev[idx], method = "spearman")) else NA_real_
    }
    rho_idh_tet <- sub_rho(clin$Epigenetic_Group %in% c("IDH1/2_mut", "TET2_mut"))
    rho_dnmt3a  <- sub_rho(clin$Epigenetic_Group == "DNMT3A_mut")
    rho_epiwt   <- sub_rho(clin$Epigenetic_Group == "Epigenetic_WT")

    # Mean methylation by epigenetic driver group
    m_idh_tet <- mean(mv[ok & clin$Epigenetic_Group %in% c("IDH1/2_mut", "TET2_mut")], na.rm = TRUE)
    m_dnmt3a  <- mean(mv[ok & clin$Epigenetic_Group == "DNMT3A_mut"], na.rm = TRUE)
    m_epiwt   <- mean(mv[ok & clin$Epigenetic_Group == "Epigenetic_WT"], na.rm = TRUE)

    out_dt_list[[i]] <- data.table(
      gene = g, compartment = comp, n_probes = length(ps), n_paired = sum(ok),
      meth_mean = m_mean, meth_sd = m_sd, meth_iqr = m_iqr, meth_range90 = m_r90, meth_bimod = m_bc,
      expr_mean = e_mean, expr_sd = e_sd, expr_iqr = e_iqr, expr_bimod = e_bc,
      rho_raw = rho_raw, p_raw = p_raw,
      beta_nohier = beta_nohier, p_nohier = p_nohier,
      beta_adj = beta_adj, rho_adj = rho_adj, partial_r2_meth = partial_r2_meth,
      r2_covariates_only = r2_red, r2_full = r2_full, p_adj = p_adj,
      meth_OS_HR = meth_hr, meth_OS_p = meth_cox_p, joint_meth_p = joint_meth_p, joint_expr_p = joint_expr_p,
      rho_IDH_TET2 = rho_idh_tet, rho_DNMT3A = rho_dnmt3a, rho_EpiWT = rho_epiwt,
      delta_meth_IDH_TET2_vs_WT = m_idh_tet - m_epiwt,
      delta_meth_DNMT3A_vs_WT = m_dnmt3a - m_epiwt
    )
  }
  comp_meth_mats[[comp]] <- g_mat
  res_rows[[comp]] <- rbindlist(out_dt_list)
}

all_res <- rbindlist(res_rows)
all_res[, FDR_raw := p.adjust(p_raw, method = "BH"), by = compartment]
all_res[, FDR_adj := p.adjust(p_adj, method = "BH"), by = compartment]
all_res[, meth_OS_FDR := p.adjust(meth_OS_p, method = "BH"), by = compartment]
all_res <- merge(all_res, panel_dt, by = "gene", all.x = TRUE)

fwrite(all_res, file.path(OUT_DIR, "TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"), sep = "\t")
saveRDS(comp_meth_mats, file.path(OUT_DIR, "TCGA_LAML_gene_compartment_beta_matrices.rds"))

# ==============================================================================
# [5] Build Gene-Level 4-Class Coupling Taxonomy
# ==============================================================================
cat("\n=== [5] Building 4-Class Methylation-Transcription Coupling Taxonomy ===\n")
reg_comps <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Enhancer")
gene_tax <- all_res[, .(
  n_compartments = .N,
  best_neg_reg_rho = {
    v <- rho_adj[compartment %in% reg_comps]
    if (length(v) > 0 && any(is.finite(v))) min(v, na.rm = TRUE) else NA_real_
  },
  best_neg_reg_fdr = {
    idx <- which(compartment %in% reg_comps & is.finite(rho_adj))
    if (length(idx) > 0) FDR_adj[idx[which.min(rho_adj[idx])]] else NA_real_
  },
  best_neg_reg_comp = {
    idx <- which(compartment %in% reg_comps & is.finite(rho_adj))
    if (length(idx) > 0) compartment[idx[which.min(rho_adj[idx])]] else NA_character_
  },
  best_neg_raw_rho = {
    v <- rho_raw[compartment %in% reg_comps]
    if (length(v) > 0 && any(is.finite(v))) min(v, na.rm = TRUE) else NA_real_
  },
  body_rho_adj = {
    v <- rho_adj[compartment == "Gene_Body"]
    if (length(v) > 0) v[1] else NA_real_
  },
  body_fdr_adj = {
    v <- FDR_adj[compartment == "Gene_Body"]
    if (length(v) > 0) v[1] else NA_real_
  },
  max_meth_sd = max(meth_sd, na.rm = TRUE),
  max_meth_iqr = max(meth_iqr, na.rm = TRUE),
  max_partial_r2 = max(partial_r2_meth, na.rm = TRUE),
  expr_sd = expr_sd[1],
  any_bimodal_meth = any(meth_bimod > 0.555, na.rm = TRUE)
), by = .(gene, group, direction, HR_RE, FDR_RE, is_LSC17)]

gene_tax[, has_neg_reg := is.finite(best_neg_reg_rho) & best_neg_reg_rho <= -0.20 & best_neg_reg_fdr < 0.05]
gene_tax[, has_pos_body := is.finite(body_rho_adj) & body_rho_adj >= 0.20 & body_fdr_adj < 0.05]
gene_tax[, coupling_class := fifelse(
  has_neg_reg & has_pos_body, "Dual_Opposing_Coupled",
  fifelse(has_neg_reg & !has_pos_body, "Classic_Negative_Coupled",
  fifelse(!has_neg_reg & has_pos_body, "GeneBody_Positive_Coupled",
          "Epigenetically_Uncoupled")))
]
fwrite(gene_tax, file.path(OUT_DIR, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"), sep = "\t")

# ==============================================================================
# [6] Print Key Quantitative Findings & Generate Publication Figures
# ==============================================================================
cat("\n================ AIM 1 BULK (TCGA-LAML n=170) KEY FINDINGS ================\n")
cat("\n--- 1. Inter-patient Methylation SD by Compartment & Gene Group ---\n")
het_tab <- all_res[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  n = .N,
  med_meth_sd = round(median(meth_sd, na.rm = TRUE), 4),
  med_meth_iqr = round(median(meth_iqr, na.rm = TRUE), 4),
  pct_bimodal = round(100 * mean(meth_bimod > 0.555, na.rm = TRUE), 1),
  med_rho_raw = round(median(rho_raw, na.rm = TRUE), 3),
  med_rho_adj = round(median(rho_adj, na.rm = TRUE), 3),
  med_partial_r2 = round(median(partial_r2_meth, na.rm = TRUE), 4)
), by = .(compartment, group)]
print(het_tab[order(compartment, group)])
fwrite(het_tab, file.path(OUT_DIR, "Aim1_bulk_heterogeneity_by_compartment.tsv"), sep = "\t")

cat("\n--- 2. Wilcoxon Tests: Prognostic Genes vs Expression-Matched Background ---\n")
for (comp in compartments) {
  sub <- all_res[compartment == comp]
  p_adv_sd <- wilcox.test(sub[group == "Core_Adverse", meth_sd], sub[group == "Matched_Background", meth_sd])$p.value
  p_fav_sd <- wilcox.test(sub[group == "Core_Favorable", meth_sd], sub[group == "Matched_Background", meth_sd])$p.value
  p_adv_r2 <- wilcox.test(sub[group == "Core_Adverse", partial_r2_meth], sub[group == "Matched_Background", partial_r2_meth])$p.value
  p_fav_r2 <- wilcox.test(sub[group == "Core_Favorable", partial_r2_meth], sub[group == "Matched_Background", partial_r2_meth])$p.value
  cat(sprintf("  %-16s | Meth SD: Adv vs BG p=%.2e, Fav vs BG p=%.2e | Partial R2: Adv vs BG p=%.2e, Fav vs BG p=%.2e\n",
              comp, p_adv_sd, p_fav_sd, p_adv_r2, p_fav_r2))
}

cat("\n--- 3. Coupling Taxonomy Proportions by Gene Group ---\n")
tax_tab <- gene_tax[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .N, by = .(group, coupling_class)]
tax_tab[, pct := round(100 * N / sum(N), 1), by = group]
print(dcast(tax_tab, group ~ coupling_class, value.var = "pct", fill = 0))
fwrite(tax_tab, file.path(OUT_DIR, "Aim1_bulk_coupling_taxonomy_summary.tsv"), sep = "\t")

cat("\n--- 4. Raw vs Hierarchy-Adjusted Coupling Attenuation (Core Prognostic Genes) ---\n")
att <- all_res[group %in% c("Core_Adverse", "Core_Favorable"), .(
  n = .N,
  n_raw_sig = sum(FDR_raw < 0.05 & abs(rho_raw) >= 0.2, na.rm = TRUE),
  n_adj_sig = sum(FDR_adj < 0.05 & abs(rho_adj) >= 0.2, na.rm = TRUE),
  med_abs_raw = round(median(abs(rho_raw), na.rm = TRUE), 3),
  med_abs_adj = round(median(abs(rho_adj), na.rm = TRUE), 3)
), by = compartment]
print(att)

cat("\n--- 5. Epigenetic Driver Methylation Shifts (Core Prognostic Genes) ---\n")
drv_tab <- all_res[group %in% c("Core_Adverse", "Core_Favorable"), .(
  med_dMeth_IDH_TET2 = round(median(delta_meth_IDH_TET2_vs_WT, na.rm = TRUE), 4),
  med_dMeth_DNMT3A   = round(median(delta_meth_DNMT3A_vs_WT, na.rm = TRUE), 4),
  med_rho_IDH_TET2   = round(median(rho_IDH_TET2, na.rm = TRUE), 3),
  med_rho_DNMT3A     = round(median(rho_DNMT3A, na.rm = TRUE), 3),
  med_rho_EpiWT      = round(median(rho_EpiWT, na.rm = TRUE), 3)
), by = .(group, compartment)]
print(drv_tab)

cat("\n--- 6. Top 15 Strongest Cis-Methylation Coupled Core Prognostic Genes ---\n")
print(all_res[group %in% c("Core_Adverse", "Core_Favorable") & compartment %in% reg_comps][order(rho_adj)][1:15,
      .(gene, group, compartment, meth_sd = round(meth_sd, 3), rho_raw = round(rho_raw, 3), rho_adj = round(rho_adj, 3), partial_r2 = round(partial_r2_meth, 3), meth_OS_HR = round(meth_OS_HR, 2), meth_OS_p = signif(meth_OS_p, 2))])

# Generate Figures
# Fig 1C: Methylation SD & Partial Coupling across 5 genomic compartments
p_df <- all_res[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")]
p_df[, compartment := factor(compartment, levels = compartments)]

p1 <- ggplot(p_df, aes(x = compartment, y = meth_sd, fill = group)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "A. Inter-Patient Methylation Heterogeneity by Genomic Compartment",
       x = NULL, y = "Methylation Beta SD (TCGA-LAML n=170)", fill = NULL)

p2 <- ggplot(p_df, aes(x = compartment, y = rho_adj, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4", "Matched_Background" = "grey75")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none") +
  labs(title = "B. Confounder-Adjusted Methylation-Expression Coupling",
       subtitle = "Adjusted for Gene CNV, Age, BM Blast %, and BoneMarrowMap Hierarchy Scores",
       x = NULL, y = "Adjusted Partial Correlation (rho_adj)")

p_comb <- p1 / p2
ggsave(file.path(FIG_DIR, "Fig1C_TCGA_LAML_Compartment_Heterogeneity_Coupling.pdf"), p_comb, width = 9.5, height = 8.5)
ggsave(file.path(FIG_DIR, "Fig1C_TCGA_LAML_Compartment_Heterogeneity_Coupling.png"), p_comb, width = 9.5, height = 8.5, dpi = 300)

# Fig 1D: Coupling Taxonomy Stacked Bar + Raw vs Adjusted Scatter
p3 <- ggplot(tax_tab, aes(x = group, y = pct, fill = coupling_class)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = c(
    "Classic_Negative_Coupled" = "#2B5C8F",
    "Dual_Opposing_Coupled" = "#7B3294",
    "GeneBody_Positive_Coupled" = "#E66101",
    "Epigenetically_Uncoupled" = "#CCCCCC"
  )) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(title = "A. Methylation-Transcription Coupling Taxonomy", x = NULL, y = "Percentage of Genes (%)", fill = "Coupling Class")

scat_df <- all_res[group %in% c("Core_Adverse", "Core_Favorable") & compartment == "UTR5_1stExon"]
top_sc <- rbind(scat_df[order(rho_adj)][1:8], scat_df[order(-abs(rho_raw - rho_adj))][1:6])
p4 <- ggplot(scat_df, aes(x = rho_raw, y = rho_adj, color = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
  geom_point(alpha = 0.6, size = 1.6) +
  ggrepel::geom_text_repel(data = unique(top_sc), aes(label = gene), size = 2.6, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 11) +
  labs(title = "B. Raw vs Hierarchy/CNV-Adjusted Coupling (5'UTR/1stExon)",
       x = "Raw Spearman rho", y = "Adjusted Partial Correlation (rho_adj)", color = NULL)

p_tax_fig <- p3 + p4 + plot_layout(widths = c(1, 1.3))
ggsave(file.path(FIG_DIR, "Fig1D_TCGA_LAML_Coupling_Taxonomy_and_Confounding.pdf"), p_tax_fig, width = 11, height = 5)
ggsave(file.path(FIG_DIR, "Fig1D_TCGA_LAML_Coupling_Taxonomy_and_Confounding.png"), p_tax_fig, width = 11, height = 5, dpi = 300)

cat("\nDONE Aim 1 Bulk TCGA-LAML Analysis!\n")
