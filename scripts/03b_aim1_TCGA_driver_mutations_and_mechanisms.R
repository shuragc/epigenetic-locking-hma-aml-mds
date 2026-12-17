#!/usr/bin/env Rscript
# ==============================================================================
# Aim 1 & Aim 3 Mechanism Deep-Dive on Full TCGA-LAML (n=170 paired):
#   1. Full WUSTL curated mutations (DNMT3A n~44, IDH1/2 n~34, TET2 n~15,
#      NPM1 n~48, FLT3 n~48, TP53 n~14, RUNX1 n~16, CEBPA n~12, WT1 n~10)
#   2. Driver-Mutation-Specific Methylation Shifts & Rewiring of Methylation-
#      Expression Coupling Slopes (IDH1/2 vs TET2 vs DNMT3A vs WT)
#   3. Hierarchy-Subtype-Specific (Primitive_LSPC vs GMP_like vs Monocytic_like
#      vs Erythroid_like) Methylation & Coupling Rewiring (Aim 3 Bulk Anchor)
#   4. Mechanistic Enrichment of Coupling Classes (Classic_Negative vs
#      Epigenetically_Uncoupled vs GeneBody_Positive) using GO/KEGG/Reactome/
#      Hallmark + CpG Island Density + Promoter Architecture + PRC2/Bivalent
#      chromatin signatures!
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_AIM1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
RES_SC   <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_bulk_TCGA"
FIG_DIR  <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim1_bulk"

cat("=== [1] Loading Full WUSTL Mutation Calls & Paired TCGA-LAML Matrices ===\n")
clin <- fread(file.path(RES_AIM1, "TCGA_LAML_paired170_clinical_hierarchy_mutations.tsv"))
pts <- clin$patientId

wustl <- fread(file.path(REPO, "TCGA_LAML/测序数据/mutation_wustl_gene.txt"), data.table = FALSE)
w_genes <- wustl[[1]]
w_mat <- as.matrix(wustl[, -1, drop = FALSE]); storage.mode(w_mat) <- "numeric"
rownames(w_mat) <- w_genes
colnames(w_mat) <- substr(colnames(w_mat), 1, 12)
w_mat <- w_mat[, !duplicated(colnames(w_mat)), drop = FALSE]

drivers <- c("DNMT3A", "TET2", "IDH1", "IDH2", "NPM1", "FLT3", "TP53", "RUNX1", "ASXL1", "CEBPA", "WT1", "EZH2")
has_wes <- pts %in% colnames(w_mat)
cat(sprintf("Patients with WUSTL curated mutation calls: %d / %d\n", sum(has_wes), length(pts)))
for (d in drivers) {
  v <- rep(NA, length(pts))
  if (d %in% rownames(w_mat)) {
    v[has_wes] <- w_mat[d, pts[has_wes]] > 0
  }
  clin[, (paste0("wustl_", d)) := v]
}
clin[, Epi_Driver := fifelse(wustl_IDH1 == TRUE | wustl_IDH2 == TRUE, "IDH1/2_mut",
                     fifelse(wustl_TET2 == TRUE, "TET2_mut",
                     fifelse(wustl_DNMT3A == TRUE, "DNMT3A_mut",
                     fifelse(has_wes, "Epigenetic_WT", NA_character_))))]
# Also separate pure DNMT3A vs co-mutated DNMT3A+IDH/TET2
clin[, Epi_Group_Clean := fifelse(wustl_IDH1 == TRUE | wustl_IDH2 == TRUE | wustl_TET2 == TRUE, "Hyper_Driver(IDH/TET2)",
                          fifelse(wustl_DNMT3A == TRUE, "Hypo_Driver(DNMT3A_only)",
                          fifelse(has_wes, "Epigenetic_WT", NA_character_)))]

cat("\nWUSTL Driver counts in paired n=170:\n")
for (d in drivers) cat(sprintf("  %-8s: %2d / %d\n", d, sum(clin[[paste0("wustl_", d)]] == TRUE, na.rm = TRUE), sum(has_wes)))
cat("\nClean Epigenetic Driver Groups:\n")
print(table(clin$Epi_Group_Clean, useNA = "ifany"))
fwrite(clin, file.path(OUT_DIR, "TCGA_LAML_paired170_clinical_WUSTL_mutations.tsv"), sep = "\t")

# Load expression & compartment beta matrices
comp_mats <- readRDS(file.path(RES_AIM1, "TCGA_LAML_gene_compartment_beta_matrices.rds"))
expr_dt <- fread(file.path(REPO, "TCGA_LAML/测序数据/HiSeqV2.gz"), data.table = FALSE)
# Quick HGNC harmonize matching 03
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"), sep = "\t", quote = "", showProgress = FALSE)[status == "Approved" & symbol != ""]
approved_set <- unique(hgnc$symbol)
prev_dt <- hgnc[prev_symbol != "", .(sym = symbol, prev = unlist(strsplit(gsub('"', '', prev_symbol), "\\|"))), by = hgnc_id]
prev_dt <- prev_dt[prev != "" & !(prev %in% approved_set)]
prev_dt <- prev_dt[prev %in% prev_dt[, .N, by = prev][N == 1, prev]]
prev_map <- setNames(prev_dt$sym, prev_dt$prev)
e_genes <- ifelse(expr_dt[[1]] %in% approved_set, expr_dt[[1]], ifelse(expr_dt[[1]] %in% names(prev_map), prev_map[expr_dt[[1]]], expr_dt[[1]]))
expr_mat <- as.matrix(expr_dt[, -1, drop = FALSE]); storage.mode(expr_mat) <- "numeric"
colnames(expr_mat) <- substr(colnames(expr_mat), 1, 12)
keep_e <- !duplicated(e_genes) & !is.na(e_genes) & e_genes != ""
expr_mat <- expr_mat[keep_e, !duplicated(colnames(expr_mat)), drop = FALSE]
rownames(expr_mat) <- e_genes[keep_e]
expr_mat <- expr_mat[, pts, drop = FALSE]

panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))
tax_dt   <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"))
all_res  <- fread(file.path(RES_AIM1, "TCGA_LAML_Aim1_gene_compartment_coupling.tsv.gz"))

# ==============================================================================
# [2] Full Driver-Stratified & Hierarchy-Stratified Methylation & Coupling Slopes
# ==============================================================================
cat("\n=== [2] Driver-Mutation & Hierarchy-Subtype Stratified Methylation & Coupling ===\n")
compartments <- c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon", "Gene_Body", "Enhancer")
core_genes <- panel_dt[group %in% c("Core_Adverse", "Core_Favorable"), gene]

drv_rows <- list()
hier_rows <- list()

for (comp in compartments) {
  M <- comp_mats[[comp]]
  gs <- intersect(core_genes, intersect(rownames(M), rownames(expr_mat)))
  for (g in gs) {
    mv <- M[g, pts]; ev <- expr_mat[g, pts]
    ok <- is.finite(mv) & is.finite(ev)
    # By Epigenetic Driver Group
    for (eg in c("Hyper_Driver(IDH/TET2)", "Hypo_Driver(DNMT3A_only)", "Epigenetic_WT")) {
      mk <- ok & !is.na(clin$Epi_Group_Clean) & clin$Epi_Group_Clean == eg
      if (sum(mk) < 15) next
      r <- if (sd(mv[mk]) > 1e-4 && sd(ev[mk]) > 1e-4) suppressWarnings(cor(mv[mk], ev[mk], method = "spearman")) else NA_real_
      drv_rows[[length(drv_rows) + 1]] <- data.table(
        gene = g, compartment = comp, epi_group = eg, n = sum(mk),
        mean_meth = mean(mv[mk]), sd_meth = sd(mv[mk]), mean_expr = mean(ev[mk]), rho = r
      )
    }
    # By Dominant AML Hierarchy Subtype
    for (hs in c("Primitive_LSPC", "GMP_like", "Monocytic_like", "Erythroid_like")) {
      mk <- ok & !is.na(clin$Hierarchy_Dominant) & clin$Hierarchy_Dominant == hs
      if (sum(mk) < 15) next
      r <- if (sd(mv[mk]) > 1e-4 && sd(ev[mk]) > 1e-4) suppressWarnings(cor(mv[mk], ev[mk], method = "spearman")) else NA_real_
      hier_rows[[length(hier_rows) + 1]] <- data.table(
        gene = g, compartment = comp, hierarchy_subtype = hs, n = sum(mk),
        mean_meth = mean(mv[mk]), sd_meth = sd(mv[mk]), mean_expr = mean(ev[mk]), rho = r
      )
    }
  }
}

drv_dt <- merge(rbindlist(drv_rows), panel_dt, by = "gene")
hier_dt <- merge(rbindlist(hier_rows), panel_dt, by = "gene")
fwrite(drv_dt, file.path(OUT_DIR, "TCGA_LAML_WUSTL_driver_stratified_coupling.tsv.gz"), sep = "\t")
fwrite(hier_dt, file.path(OUT_DIR, "TCGA_LAML_hierarchy_subtype_stratified_coupling.tsv.gz"), sep = "\t")

cat("\n--- A. Epigenetic Driver Stratified Mean Beta & Coupling Slope (Core Adverse vs Favorable) ---\n")
d_sum <- drv_dt[, .(
  n_genes = .N,
  med_meth = round(median(mean_meth, na.rm = TRUE), 4),
  med_sd = round(median(sd_meth, na.rm = TRUE), 4),
  med_rho = round(median(rho, na.rm = TRUE), 3)
), by = .(group, compartment, epi_group)]
print(dcast(d_sum, group + compartment ~ epi_group, value.var = "med_meth"))
cat("\n--- B. Coupling Slope (Median Spearman rho) by Epigenetic Driver ---\n")
print(dcast(d_sum, group + compartment ~ epi_group, value.var = "med_rho"))

cat("\n--- C. AML Hierarchy Subtype Stratified Methylation (Median Beta) ---\n")
h_sum <- hier_dt[, .(
  med_meth = round(median(mean_meth, na.rm = TRUE), 4),
  med_expr = round(median(mean_expr, na.rm = TRUE), 3),
  med_rho = round(median(rho, na.rm = TRUE), 3)
), by = .(group, compartment, hierarchy_subtype)]
print(dcast(h_sum, group + compartment ~ hierarchy_subtype, value.var = "med_meth"))
cat("\n--- D. Coupling Slope (Median Spearman rho) by AML Hierarchy Subtype ---\n")
print(dcast(h_sum, group + compartment ~ hierarchy_subtype, value.var = "med_rho"))

# ==============================================================================
# [3] Mechanistic Enrichment: What Separates Coupled vs Uncoupled Prognostic Genes?
#     (Testing PRC2/EZH2/H3K27me3 targets, Promoter CGI status, Reactome/Hallmark)
# ==============================================================================
cat("\n=== [3] Mechanistic Enrichment: Coupled vs Epigenetically Uncoupled Prognostic Genes ===\n")
# 1. Compare structural architecture: CGI promoter presence & baseline beta
arch <- all_res[group %in% c("Core_Adverse", "Core_Favorable") & compartment %in% c("Promoter_CGI", "Promoter_NonCGI", "UTR5_1stExon")]
arch <- merge(arch, tax_dt[, .(gene, coupling_class)], by = "gene")
print(arch[, .(n = .N, med_beta = round(median(meth_mean, na.rm = TRUE), 3),
               med_sd = round(median(meth_sd, na.rm = TRUE), 3),
               med_expr = round(median(expr_mean, na.rm = TRUE), 2)), by = .(compartment, coupling_class)][order(compartment, coupling_class)])

# 2. Pathway enrichment via MSigDB Hallmark + Reactome (local GMT!) + GO BP (clusterProfiler)
read_gmt <- function(fp) {
  lines <- readLines(fp, warn = FALSE)
  rbindlist(lapply(lines, function(l) {
    p <- strsplit(l, "\t", fixed = TRUE)[[1]]
    data.table(term = p[1], gene = p[-(1:2)])
  }))
}
hallmark_gmt <- read_gmt(file.path(REPO, "MSigDB_2025.1.Hs/非测序数据/h.all.v2025.1.Hs.symbols.gmt"))
reactome_gmt <- read_gmt(file.path(REPO, "MSigDB_2025.1.Hs/非测序数据/c2.cp.reactome.v2025.1.Hs.symbols.gmt"))

# Also check PRC2/EZH2-repressed/bivalent gene enrichment!
# Test using local EZH2-KO / EPZ-6438 differential genes in GSE248296 (AML cells treated with EZH2i EPZ-6438!)
ens_dt <- hgnc[ensembl_gene_id != "", .(ens = ensembl_gene_id, sym = symbol)][!duplicated(ens)]
ens_map <- setNames(ens_dt$sym, ens_dt$ens)
epz_files <- list.files(file.path(REPO, "GSE248296/测序数据"), pattern = "EPZ\\.6438.*\\.csv\\.gz$", full.names = TRUE)
ezh2_targets <- character(0)
if (length(epz_files) > 0) {
  epz_up_counts <- list()
  for (ef in epz_files) {
    ed <- tryCatch(fread(ef, showProgress = FALSE), error = function(e) NULL)
    if (is.null(ed)) next
    gcol <- intersect(c("symbol", "SYMBOL", "gene_name", "Gene", names(ed)[1]), names(ed))[1]
    lfc_col <- grep("log2FoldChange|logFC", names(ed), ignore.case = TRUE, value = TRUE)[1]
    padj_col <- grep("padj|FDR|adj", names(ed), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(lfc_col) && !is.na(padj_col)) {
      up_raw <- as.character(ed[get(lfc_col) > 0.5 & get(padj_col) < 0.05, get(gcol)])
      up_g <- ifelse(grepl("^ENSG", up_raw), unname(ens_map[sub("\\..*$", "", up_raw)]), up_raw)
      epz_up_counts[[ef]] <- unique(up_g[!is.na(up_g) & up_g != ""])
    }
  }
  if (length(epz_up_counts) > 0) {
    tab_ez <- table(unlist(epz_up_counts))
    ezh2_targets <- names(tab_ez[tab_ez >= 2])
    cat(sprintf("Functional AML PRC2/EZH2 targets (derepressed by EPZ-6438 in >=2 primary AMLs, GSE248296): n = %d genes\n", length(ezh2_targets)))
  }
}

if (length(ezh2_targets) > 20) {
  tax_core <- tax_dt[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background")]
  tax_core[, is_EZH2_target := gene %in% ezh2_targets]
  cat("\n--- Functional AML PRC2/EZH2 Target Enrichment by Prognostic Group & Coupling Class ---\n")
  print(tax_core[, .(n = .N, n_EZH2 = sum(is_EZH2_target), pct_EZH2 = round(100 * mean(is_EZH2_target), 1)), by = .(group)][order(group)])
  print(tax_core[group %in% c("Core_Adverse", "Core_Favorable"), .(n = .N, n_EZH2 = sum(is_EZH2_target), pct_EZH2 = round(100 * mean(is_EZH2_target), 1)), by = .(group, coupling_class)][order(group, coupling_class)])
  if (sum(tax_core$is_EZH2_target) > 0) {
    ft_adv <- fisher.test(table(tax_core$group == "Core_Adverse", tax_core$is_EZH2_target))
    cat(sprintf("  Fisher test: Core_Adverse enriched for functional AML EZH2/PRC2 targets: OR = %.2f, p = %.2e\n", ft_adv$estimate, ft_adv$p.value))
    ft_cpl <- fisher.test(table(tax_core[group == "Core_Adverse", coupling_class %in% c("Classic_Negative_Coupled", "Dual_Opposing_Coupled")],
                                tax_core[group == "Core_Adverse", is_EZH2_target]))
    cat(sprintf("  Fisher test (within Core_Adverse): Coupled vs Uncoupled EZH2/PRC2 targets: OR = %.2f, p = %.2e\n", ft_cpl$estimate, ft_cpl$p.value))
  }
}

# Run GO BP enrichment for Coupled vs Uncoupled Core Adverse & Favorable genes
univ <- unique(all_res$gene)
for (grp_lbl in c("Core_Adverse_Coupled", "Core_Adverse_Uncoupled", "Core_Favorable_Coupled", "Core_Favorable_Uncoupled")) {
  gset <- switch(grp_lbl,
    "Core_Adverse_Coupled"     = tax_dt[group == "Core_Adverse" & coupling_class %in% c("Classic_Negative_Coupled", "Dual_Opposing_Coupled"), gene],
    "Core_Adverse_Uncoupled"   = tax_dt[group == "Core_Adverse" & coupling_class == "Epigenetically_Uncoupled", gene],
    "Core_Favorable_Coupled"   = tax_dt[group == "Core_Favorable" & coupling_class %in% c("Classic_Negative_Coupled", "Dual_Opposing_Coupled"), gene],
    "Core_Favorable_Uncoupled" = tax_dt[group == "Core_Favorable" & coupling_class == "Epigenetically_Uncoupled", gene]
  )
  ego <- tryCatch(enrichGO(gene = gset, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                           pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1), error = function(e) NULL)
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    df_go <- as.data.frame(ego)[1:min(6, nrow(as.data.frame(ego))), c("Description", "GeneRatio", "p.adjust")]
    cat(sprintf("\n  Top GO BP for %s (n=%d):\n", grp_lbl, length(gset)))
    print(df_go, row.names = FALSE)
    fwrite(as.data.table(as.data.frame(ego)), file.path(OUT_DIR, paste0("GO_BP_", grp_lbl, ".tsv")), sep = "\t")
  }
}

# Plot Fig 1E: Epigenetic Driver Polarity (Hyper IDH/TET2 vs Hypo DNMT3A vs WT) & Hierarchy Subtype Shifts
d_plot <- drv_dt[compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer", "Gene_Body")]
d_plot[, epi_group := factor(epi_group, levels = c("Hypo_Driver(DNMT3A_only)", "Epigenetic_WT", "Hyper_Driver(IDH/TET2)"))]
p_drv <- ggplot(d_plot, aes(x = compartment, y = mean_meth, fill = epi_group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, position = position_dodge(0.75), width = 0.65) +
  facet_wrap(~ group) +
  scale_fill_manual(values = c("#377EB8", "grey75", "#E41A1C")) +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top") +
  labs(title = "A. Opposing Epigenetic Driver Polarity on AML Prognostic Genes (WUSTL Curated n=170)",
       x = NULL, y = "Mean Methylation Beta", fill = NULL)

h_plot <- hier_dt[compartment %in% c("Promoter_NonCGI", "UTR5_1stExon", "Enhancer")]
h_plot[, hierarchy_subtype := factor(hierarchy_subtype, levels = c("Primitive_LSPC", "GMP_like", "Monocytic_like", "Erythroid_like"))]
p_hier <- ggplot(h_plot, aes(x = hierarchy_subtype, y = rho, fill = hierarchy_subtype)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85, width = 0.65) +
  facet_grid(group ~ compartment) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
  labs(title = "B. AML Hierarchy-Subtype-Specific Methylation-Expression Coupling Slopes",
       x = NULL, y = "Within-Subtype Spearman rho (Meth vs Expr)")

p_1e <- p_drv / p_hier + plot_layout(heights = c(1, 1.35))
ggsave(file.path(FIG_DIR, "Fig1E_TCGA_Driver_Polarity_and_Hierarchy_Coupling.pdf"), p_1e, width = 10.5, height = 9.0)
ggsave(file.path(FIG_DIR, "Fig1E_TCGA_Driver_Polarity_and_Hierarchy_Coupling.png"), p_1e, width = 10.5, height = 9.0, dpi = 300)

cat("\nDONE 03b Driver & Mechanism Analysis!\n")
