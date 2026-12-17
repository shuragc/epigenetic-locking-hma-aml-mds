#!/usr/bin/env Rscript
# ==============================================================================
# Aim 3 (Part A — FACS-Sorted Normal vs AML Hierarchy Expression Validation):
#   1. GSE63270 (Jung et al. Cell Reports 2015, n=104):
#      Normal sorted HSC, MPP, LMPP, CMP, GMP, MEP (n=42)
#      vs Primary AML sorted LSC (CD34+CD38-), LPC (CD34+CD38+), Blast (CD34-) (n=62)
#      [Exact 1-to-1 matched cohort for GSE63409 450K DNA methylation!]
#   2. GSE87195 (BLUEPRINT / Farlik et al. Cell Stem Cell 2016):
#      Normal sorted HSC, HSCbm, MPP, MLP0-3, CMP, GMP, CLP RNA-seq
#      [Exact matched cohort for GSE87196 WGBS!]
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

REPO <- "D:/onedrive/03-仓储/09_大件"
RES_P1 <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/phase1_prognostic_genes"
RES_SC <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_scRNA"
OUT_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim3_hierarchy"
FIG_DIR <- "d:/onedrive/01-研究/2026-34 methylation_mRNA/figures/aim3"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# HGNC Entrez -> Official Symbol map
hgnc <- fread(file.path(REPO, "HGNC/非测序数据/hgnc_complete_set.txt"),
              sep = "\t", quote = "", showProgress = FALSE)[status == "Approved" & symbol != ""]
entrez_dt <- hgnc[!is.na(entrez_id) & entrez_id != "", .(eid = as.character(entrez_id), sym = symbol)][!duplicated(eid)]
entrez_map <- setNames(entrez_dt$sym, entrez_dt$eid)

panel_dt <- fread(file.path(RES_SC, "scRNA_evaluated_gene_panel.tsv"))

cat("=== [1] Parsing GSE63270 (Sorted Normal HSPC + AML LSC/LPC/Blast Expression) ===\n")
lines63 <- readLines(gzfile(file.path(REPO, "GSE63270/测序数据/GSE63270_series_matrix.txt.gz")), warn = FALSE)
beg <- which(grepl("^!series_matrix_table_begin", lines63))[1]
end <- which(grepl("^!series_matrix_table_end", lines63))[1]
hdr <- lines63[1:(beg - 1)]
get_row <- function(prefix) {
  idx <- which(grepl(paste0("^", prefix, "\t"), hdr))
  lapply(idx, function(k) gsub('^"|"$', '', strsplit(hdr[k], "\t", fixed = TRUE)[[1]][-1]))
}
gsm <- get_row("!Sample_geo_accession")[[1]]
title <- get_row("!Sample_title")[[1]]
src <- get_row("!Sample_source_name_ch1")[[1]]
chars <- get_row("!Sample_characteristics_ch1")
surf <- sub("^surface markers:\\s*", "", chars[[1]])
ctype <- sub("^cell type:\\s*", "", chars[[2]])

meta63 <- data.table(
  gsm = gsm, title = title,
  donor_or_patient = sub("\\s+.*$", "", title),
  disease = ifelse(grepl("AML", src), "AML", "Normal"),
  surface_markers = surf,
  cell_type_raw = ctype
)
meta63[, stage := fifelse(grepl("\\(HSC\\)", cell_type_raw), "Normal_HSC",
                  fifelse(grepl("\\(MPP\\)", cell_type_raw), "Normal_MPP",
                  fifelse(grepl("\\(LMPP\\)", cell_type_raw), "Normal_LMPP",
                  fifelse(grepl("\\(CMP\\)", cell_type_raw), "Normal_CMP",
                  fifelse(grepl("Granulocyte-macrophage", cell_type_raw), "Normal_GMP",
                  fifelse(grepl("\\(MEP\\)", cell_type_raw), "Normal_MEP",
                  fifelse(grepl("\\(LSC\\)", cell_type_raw), "AML_LSC",
                  fifelse(grepl("\\(LPC\\)", cell_type_raw), "AML_LPC",
                  fifelse(grepl("\\(Blast\\)", cell_type_raw), "AML_Blast", "Other")))))))))]
fwrite(meta63, file.path(OUT_DIR, "GSE63270_sample_metadata.tsv"), sep = "\t")
print(table(meta63$stage))

dt63 <- fread(text = lines63[(beg + 1):(end - 1)], sep = "\t", data.table = FALSE, check.names = FALSE)
probes <- gsub('^"|"$', '', as.character(dt63[[1]]))
eids <- sub("_at$", "", probes)
syms <- unname(entrez_map[eids])
mat63 <- as.matrix(dt63[, -1, drop = FALSE]); storage.mode(mat63) <- "numeric"
colnames(mat63) <- gsub('^"|"$', '', colnames(mat63))
if (quantile(mat63, 0.99, na.rm = TRUE) > 50) { mat63[mat63 < 0] <- NA; mat63 <- log2(mat63 + 1) }

ok_g <- !is.na(syms) & syms != ""
mat63 <- mat63[ok_g, , drop = FALSE]; syms <- syms[ok_g]
iqrs <- apply(mat63, 1, IQR, na.rm = TRUE)
ord <- order(syms, -iqrs)
mat63 <- mat63[ord, , drop = FALSE]; syms <- syms[ord]
keep <- !duplicated(syms)
mat63 <- mat63[keep, , drop = FALSE]; rownames(mat63) <- syms[keep]
saveRDS(list(expr = mat63, meta = meta63), file.path(OUT_DIR, "GSE63270_processed_expr_and_meta.rds"))

# Stage mean expression for our prognostic panel
eval_g <- intersect(panel_dt$gene, rownames(mat63))
stage_order <- c("Normal_HSC", "Normal_MPP", "Normal_LMPP", "Normal_CMP", "Normal_GMP", "Normal_MEP", "AML_LSC", "AML_LPC", "AML_Blast")
st_rows <- list()
for (st in stage_order) {
  cols <- meta63[stage == st, gsm]
  sub_m <- mat63[eval_g, cols, drop = FALSE]
  st_rows[[st]] <- data.table(
    stage = st, n_samples = length(cols), gene = eval_g,
    mean_expr = rowMeans(sub_m, na.rm = TRUE),
    sd_expr = apply(sub_m, 1, sd, na.rm = TRUE)
  )
}
st_dt <- rbindlist(st_rows)
st_dt <- merge(st_dt, panel_dt, by = "gene")
st_dt[, z_expr := (mean_expr - mean(mean_expr, na.rm = TRUE)) / (sd(mean_expr, na.rm = TRUE) + 1e-6), by = gene]
st_dt[, stage := factor(stage, levels = stage_order)]
fwrite(st_dt, file.path(OUT_DIR, "GSE63270_stage_expression_summary.tsv.gz"), sep = "\t")

# Print Normal HSC -> GMP vs AML LSC -> Blast summary
sum63 <- st_dt[group %in% c("Core_Adverse", "Core_Favorable", "Matched_Background"), .(
  mean_z = round(mean(z_expr, na.rm = TRUE), 3),
  se_z = round(sd(z_expr, na.rm = TRUE) / sqrt(.N), 3)
), by = .(group, stage)]
print(dcast(sum63, group ~ stage, value.var = "mean_z"))

# Quick check: AML_LSC vs Normal_HSC paired/group difference for Core_Adverse vs Core_Favorable
p_df <- sum63[group %in% c("Core_Adverse", "Core_Favorable")]
p_df[, condition := ifelse(grepl("^Normal", stage), "Normal_Hierarchy", "AML_Hierarchy")]
p3b <- ggplot(p_df, aes(x = stage, y = mean_z, color = group, group = interaction(group, condition))) +
  geom_vline(xintercept = 6.5, linetype = "dashed", color = "grey40") +
  geom_ribbon(aes(ymin = mean_z - 1.96 * se_z, ymax = mean_z + 1.96 * se_z, fill = group), alpha = 0.16, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  scale_fill_manual(values = c("Core_Adverse" = "#D62728", "Core_Favorable" = "#1F77B4")) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "FACS-Sorted Normal Hematopoietic Hierarchy vs Primary AML LSC/LPC/Blast (GSE63270)",
       subtitle = "Independent sorted-population validation of scRNA trajectory (paired with GSE63409 450K methylation)",
       x = NULL, y = "Standardized Expression (Z-score, mean ± 95% CI)", color = NULL, fill = NULL)
ggsave(file.path(FIG_DIR, "Fig3B_GSE63270_Sorted_Normal_vs_AML_Expression.pdf"), p3b, width = 8.5, height = 5)
ggsave(file.path(FIG_DIR, "Fig3B_GSE63270_Sorted_Normal_vs_AML_Expression.png"), p3b, width = 8.5, height = 5, dpi = 300)

cat("\nDONE GSE63270 Sorted Hierarchy Expression!\n")
