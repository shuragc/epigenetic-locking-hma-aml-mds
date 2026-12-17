#!/usr/bin/env python3
"""
Aim 1 (SC Normal Baseline) & Aim 3 (Normal Hematopoietic Hierarchy scWGBS + RNA-seq)
Datasets:
  - GSE87196 (Farlik et al., Cell Stem Cell 2016 — BLUEPRINT Human Hematopoietic scWGBS)
    122 true single-cell WGBS libraries across 6 normal human stages:
    HSC (18), MPP (18), MLP0 (24), CMP (19), GMP (22), CLP (21)
    (+ optional 1000-cell deep WGBS if downloaded)
  - GSE87195: Matched normal human hematopoietic RNA-seq (HSC, MPP, MLP0, CMP, GMP, CLP)

Outputs:
  - Auto-verified hg19 vs hg38 genome build via TSS hypomethylation dip
  - Per-cell global methylation + per-gene Promoter_TSS, UTR5_Proximal, Gene_Body methylation
  - Stage-level normal single-cell DNAm heterogeneity (cell-to-cell SD)
  - Stage-by-stage normal methylation & transcription trajectories and coupling
"""
import os, glob, gzip, bisect, subprocess
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim3_scWGBS_GSE87196"
os.makedirs(OUT_DIR, exist_ok=True)

print("=== [1] Loading HGNC Harmonizer & Target Gene Panel ===", flush=True)
hgnc = pd.read_csv(os.path.join(REPO, r"HGNC\非测序数据\hgnc_complete_set.txt"), sep="\t", low_memory=False)
hgnc_app = hgnc[(hgnc["status"] == "Approved") & hgnc["symbol"].notna()]
approved_set = set(hgnc_app["symbol"])
prev_map = {}
for _, r in hgnc_app[hgnc_app["prev_symbol"].notna()].iterrows():
    for p in str(r["prev_symbol"]).replace('"', '').split("|"):
        if p and p not in approved_set:
            prev_map.setdefault(p, []).append(r["symbol"])
prev_map = {k: v[0] for k, v in prev_map.items() if len(set(v)) == 1}

def harm(s):
    s = str(s).strip()
    if s in approved_set: return s
    return prev_map.get(s, s)

panel = pd.read_csv(os.path.join(RES_SC, "scRNA_evaluated_gene_panel.tsv"), sep="\t")
tax = pd.read_csv(os.path.join(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"), sep="\t")
panel = panel.merge(tax[["gene", "coupling_class", "best_neg_reg_rho", "HR_RE", "direction"]], on="gene", how="left")
eval_genes = set(panel["gene"])
print(f"Target panel: {len(eval_genes)} genes", flush=True)

def load_refgene_intervals(gz_path, target_set):
    gene_coords = {}
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 13: continue
            chrom = p[2]
            if chrom not in {f"chr{i}" for i in range(1, 23)}: continue
            sym = harm(p[12])
            if target_set is not None and sym not in target_set: continue
            strand = p[3]
            s, e = int(p[4]), int(p[5])
            tss = s if strand == "+" else e
            gene_coords.setdefault(sym, []).append((chrom, strand, s, e, tss))
    gene_list = sorted(gene_coords.keys())
    g2idx = {g: i for i, g in enumerate(gene_list)}
    prom_by_chr, utr5_by_chr, body_by_chr = {}, {}, {}
    for g, lst in gene_coords.items():
        gi = g2idx[g]
        chrom = lst[0][0]
        strand = lst[0][1]
        starts = [x[2] for x in lst if x[0] == chrom]
        ends = [x[3] for x in lst if x[0] == chrom]
        canon_tss = min(starts) if strand == "+" else max(ends)
        prom_by_chr.setdefault(chrom, []).append((max(0, canon_tss - 1500), canon_tss + 500, gi))
        if strand == "+":
            utr5_by_chr.setdefault(chrom, []).append((canon_tss, canon_tss + 1000, gi))
            b_s, b_e = canon_tss + 501, max(ends)
        else:
            utr5_by_chr.setdefault(chrom, []).append((max(0, canon_tss - 1000), canon_tss, gi))
            b_s, b_e = min(starts), max(0, canon_tss - 1501)
        if b_e > b_s + 200:
            body_by_chr.setdefault(chrom, []).append((b_s, b_e, gi))
    for d in (prom_by_chr, utr5_by_chr, body_by_chr):
        for c in d:
            d[c].sort()
    return gene_list, prom_by_chr, utr5_by_chr, body_by_chr

def build_fast_lookup(iv_by_chr):
    fast = {}
    for ch, ivs in iv_by_chr.items():
        starts = [x[0] for x in ivs]
        ends = [x[1] for x in ivs]
        gids = [x[2] for x in ivs]
        max_end = []
        mx = -1
        for e in ends:
            if e > mx: mx = e
            max_end.append(mx)
        fast[ch] = (starts, ends, gids, max_end)
    return fast

def query_pos(fast_chr, pos):
    starts, ends, gids, max_end = fast_chr
    idx = bisect.bisect_right(starts, pos) - 1
    hits = []
    while idx >= 0 and max_end[idx] >= pos:
        if ends[idx] >= pos:
            hits.append(gids[idx])
        idx -= 1
    return hits

ref19 = os.path.join(REPO, r"UCSC_RefSeq_hg19\非测序数据\EZH2项目归档_20261030\data\DLBCL_chromatin\hg19_refGene.txt.gz")
ref38 = os.path.join(REPO, r"UCSC_RefSeq_hg38\非测序数据\EZH2项目归档_20261030\data\DLBCL_ATAC\hg38_refGene.txt.gz")

sc_files = sorted(glob.glob(os.path.join(REPO, r"GSE87196\测序数据\scWGBS\*.txt.gz")))
print(f"Found {len(sc_files)} GSE87196 single-cell WGBS files", flush=True)

# Step 2: Auto-verify hg19 vs hg38 using TSS hypomethylation dip across first 3 scWGBS files
print("=== [2] Auto-Verifying Genome Build (hg19 vs hg38) via TSS Hypomethylation Dip ===", flush=True)
_, p19_all, _, _ = load_refgene_intervals(ref19, None)
_, p38_all, _, _ = load_refgene_intervals(ref38, None)
f19_all = build_fast_lookup(p19_all)
f38_all = build_fast_lookup(p38_all)

m19 = t19 = m38 = t38 = mg = tg = 0
for fn in sc_files[:5]:
    with gzip.open(fn, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4: continue
            ch = p[0]
            if not ch.startswith("chr"): ch = "chr" + ch
            pos = int(p[1])
            mc, tc = int(p[2]), int(p[3])
            mg += mc; tg += tc
            if ch in f19_all and query_pos(f19_all[ch], pos):
                m19 += mc; t19 += tc
            if ch in f38_all and query_pos(f38_all[ch], pos):
                m38 += mc; t38 += tc

rate_g = mg / max(tg, 1)
rate_19 = m19 / max(t19, 1)
rate_38 = m38 / max(t38, 1)
print(f"  Global CpG meth = {rate_g:.4f} (n={tg})")
print(f"  hg19 TSS meth   = {rate_19:.4f} (n={t19}, dip={rate_g - rate_19:+.4f})")
print(f"  hg38 TSS meth   = {rate_38:.4f} (n={t38}, dip={rate_g - rate_38:+.4f})", flush=True)

build = "hg19" if rate_19 < rate_38 else "hg38"
ref_use = ref19 if build == "hg19" else ref38
print(f"  ==> Auto-verified genome build: {build}", flush=True)

gene_list, prom_iv, utr5_iv, body_iv = load_refgene_intervals(ref_use, eval_genes)
f_prom = build_fast_lookup(prom_iv)
f_utr5 = build_fast_lookup(utr5_iv)
f_body = build_fast_lookup(body_iv)
n_genes = len(gene_list)
print(f"Mapped {n_genes} evaluated genes on {build}", flush=True)

# Step 3: Stream all 122 single-cell WGBS files
print("=== [3] Streaming 122 Single-Cell WGBS Libraries ===", flush=True)
n_cells = len(sc_files)
cell_meta = []
prom_m = np.zeros((n_genes, n_cells), dtype=np.float32)
prom_t = np.zeros((n_genes, n_cells), dtype=np.float32)
utr5_m = np.zeros((n_genes, n_cells), dtype=np.float32)
utr5_t = np.zeros((n_genes, n_cells), dtype=np.float32)
body_m = np.zeros((n_genes, n_cells), dtype=np.float32)
body_t = np.zeros((n_genes, n_cells), dtype=np.float32)

for ci, fn in enumerate(sc_files):
    bn = os.path.basename(fn)
    parts = bn.split("_")
    gsm, ct, nc, donor = parts[0], parts[1], parts[2], parts[3]
    g_m = g_t = 0
    with gzip.open(fn, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4: continue
            ch = p[0]
            if not ch.startswith("chr"): ch = "chr" + ch
            if ch not in f_prom and ch not in f_body: continue
            pos = int(p[1])
            mc, tc = int(p[2]), int(p[3])
            g_m += mc; g_t += tc
            if ch in f_prom:
                for gi in query_pos(f_prom[ch], pos):
                    prom_m[gi, ci] += mc
                    prom_t[gi, ci] += tc
            if ch in f_utr5:
                for gi in query_pos(f_utr5[ch], pos):
                    utr5_m[gi, ci] += mc
                    utr5_t[gi, ci] += tc
            if ch in f_body:
                for gi in query_pos(f_body[ch], pos):
                    body_m[gi, ci] += mc
                    body_t[gi, ci] += tc
    cell_meta.append({
        "cell_id": gsm, "file": bn, "stage": ct, "ncells": int(nc),
        "donor": donor, "total_cpgs": g_t, "global_meth": g_m / max(g_t, 1)
    })
    if (ci + 1) % 30 == 0 or (ci + 1) == n_cells:
        print(f"  Processed {ci+1}/{n_cells} single cells", flush=True)

meta_df = pd.DataFrame(cell_meta)
meta_df.to_csv(os.path.join(OUT_DIR, "GSE87196_scWGBS_cell_metadata.tsv"), sep="\t", index=False)
print("\nSingle-Cell WGBS QC Summary by Stage:")
print(meta_df.groupby("stage")[["total_cpgs", "global_meth"]].agg(["count", "median"]).to_string(), flush=True)

# Step 4: Load and map GSE87195 RNA-seq (ENST -> HGNC gene symbol via R org.Hs.eg.db)
print("\n=== [4] Processing Matched GSE87195 Normal Hierarchy RNA-seq ===", flush=True)
r_map = r'''
suppressPackageStartupMessages({
  library(data.table); library(org.Hs.eg.db); library(edgeR)
})
dt <- fread("D:/onedrive/03-仓储/09_大件/GSE87195/测序数据/GSE87195_rnaseq_ensT_all.csv.gz")
setnames(dt, 1, "ENST")
dt[, ENST_clean := sub("\\..*$", "", ENST)]
mp <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys=unique(dt$ENST_clean), keytype="ENSEMBLTRANS", columns="SYMBOL"))
mp <- as.data.table(mp)[!is.na(SYMBOL) & SYMBOL != ""]
mp <- mp[, .(SYMBOL = SYMBOL[1]), by = ENSEMBLTRANS]
dt <- merge(dt, mp, by.x = "ENST_clean", by.y = "ENSEMBLTRANS")
cols <- setdiff(names(dt), c("ENST", "ENST_clean", "SYMBOL"))
gene_dt <- dt[, lapply(.SD, sum, na.rm=TRUE), by = SYMBOL, .SDcols = cols]
mat <- as.matrix(gene_dt[, -1, with=FALSE])
rownames(mat) <- gene_dt$SYMBOL
dge <- DGEList(counts = mat)
dge <- calcNormFactors(dge)
lcpm <- cpm(dge, log = TRUE, prior.count = 1)
out <- data.table(gene = rownames(lcpm), as.data.table(lcpm))
fwrite(out, "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim3_scWGBS_GSE87196/GSE87195_gene_log2CPM.tsv.gz", sep="\t")
cat("Mapped", nrow(out), "genes across", ncol(lcpm), "samples in GSE87195\n")
'''
tmp_r = os.path.join(OUT_DIR, "_map_gse87195.R")
with open(tmp_r, "w", encoding="utf-8") as f: f.write(r_map)
subprocess.run([r"C:\Program Files\R\R-4.4.2\bin\Rscript.exe", tmp_r], check=True)
os.remove(tmp_r)

rna_df = pd.read_csv(os.path.join(OUT_DIR, "GSE87195_gene_log2CPM.tsv.gz"), sep="\t")
rna_df["gene"] = rna_df["gene"].map(harm)
rna_df = rna_df.groupby("gene", as_index=False).mean(numeric_only=True)
rna_df = rna_df.set_index("gene")

# Map stages to GSE87195 columns
stage_rna_cols = {
    "HSC":  [c for c in rna_df.columns if "_HSC_" in c or "_HSCbm_" in c],
    "MPP":  [c for c in rna_df.columns if "_MPP_" in c],
    "MLP0": [c for c in rna_df.columns if "_MLP0_" in c],
    "CMP":  [c for c in rna_df.columns if "_CMP_" in c],
    "GMP":  [c for c in rna_df.columns if "_GMP_" in c],
    "CLP":  [c for c in rna_df.columns if "_CLP_" in c],
}
print("Stage -> GSE87195 RNA-seq columns:", stage_rna_cols, flush=True)

# Step 5: Compute stage-level pseudo-bulk methylation, single-cell cell-to-cell SD, and RNA expression
stages_order = ["HSC", "MPP", "MLP0", "CMP", "GMP", "CLP"]
comp_mats = {
    "Promoter_TSS": (prom_m, prom_t),
    "UTR5_Proximal": (utr5_m, utr5_t),
    "Gene_Body": (body_m, body_t),
}

panel_idx = panel.set_index("gene")
stage_rows = []
gene_het_rows = []

for comp_name, (m_mat, t_mat) in comp_mats.items():
    # Per-cell beta matrix (require >= 2 CpGs in a cell for single-cell beta estimate)
    with np.errstate(divide="ignore", invalid="ignore"):
        sc_beta = np.where(t_mat >= 2, m_mat / t_mat, np.nan)
    # Save sc_beta for Promoter and Gene_Body
    if comp_name in ("Promoter_TSS", "Gene_Body"):
        out_b = pd.DataFrame(sc_beta, index=gene_list, columns=meta_df["cell_id"])
        out_b.index.name = "gene"
        out_b.to_csv(os.path.join(OUT_DIR, f"GSE87196_scWGBS_{comp_name}_beta.tsv.gz"), sep="\t", float_format="%.4f")

    # Overall single-cell heterogeneity across all 122 normal cells per gene
    for gi, g in enumerate(gene_list):
        if g not in panel_idx.index: continue
        vals = sc_beta[gi, :]
        ok = np.isfinite(vals)
        n_ok = int(ok.sum())
        if n_ok >= 15:
            grp = panel_idx.loc[g, "group"]
            cc = panel_idx.loc[g, "coupling_class"]
            # Pooled pseudo-bulk mean across all cells
            pb_mean = float(m_mat[gi, :].sum() / max(t_mat[gi, :].sum(), 1))
            gene_het_rows.append({
                "gene": g, "group": grp, "coupling_class": cc, "compartment": comp_name,
                "n_cells_cov": n_ok, "pb_mean_meth": pb_mean,
                "sc_mean_meth": float(np.nanmean(vals)),
                "sc_sd_meth": float(np.nanstd(vals, ddof=1)),
                "sc_iqr_meth": float(np.nanpercentile(vals[ok], 75) - np.nanpercentile(vals[ok], 25)),
                "total_cpg_reads": int(t_mat[gi, :].sum())
            })

    # Per-stage pooled methylation, within-stage sc SD, and matched RNA-seq expression
    for st in stages_order:
        idx_c = np.where(meta_df["stage"].values == st)[0]
        rcols = stage_rna_cols[st]
        st_m = m_mat[:, idx_c].sum(axis=1)
        st_t = t_mat[:, idx_c].sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            pb_beta = np.where(st_t >= 5, st_m / st_t, np.nan)
        sc_sub = sc_beta[:, idx_c]
        for gi, g in enumerate(gene_list):
            if g not in panel_idx.index: continue
            v = sc_sub[gi, :]
            n_ok = int(np.isfinite(v).sum())
            sc_sd = float(np.nanstd(v, ddof=1)) if n_ok >= 5 else np.nan
            expr_val = float(rna_df.loc[g, rcols].mean()) if (g in rna_df.index and len(rcols) > 0) else np.nan
            stage_rows.append({
                "gene": g, "group": panel_idx.loc[g, "group"],
                "coupling_class": panel_idx.loc[g, "coupling_class"],
                "compartment": comp_name, "stage": st,
                "pb_meth": float(pb_beta[gi]) if np.isfinite(pb_beta[gi]) else np.nan,
                "n_reads": int(st_t[gi]),
                "sc_n_cells": n_ok, "sc_sd": sc_sd,
                "expr_log2cpm": expr_val
            })

het_df = pd.DataFrame(gene_het_rows)
st_df = pd.DataFrame(stage_rows)
het_df.to_csv(os.path.join(OUT_DIR, "GSE87196_normal_scWGBS_gene_heterogeneity.tsv"), sep="\t", index=False)
st_df.to_csv(os.path.join(OUT_DIR, "GSE87196_GSE87195_normal_hierarchy_trajectories.tsv.gz"), sep="\t", index=False)

print("\n=== [5] SUMMARY: Normal Human Hematopoietic scWGBS Heterogeneity (122 Single Cells) ===")
for comp in ["Promoter_TSS", "UTR5_Proximal", "Gene_Body"]:
    sub = het_df[het_df["compartment"] == comp]
    print(f"\n  Compartment: {comp}")
    for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
        gsub = sub[sub["group"] == grp]
        print(f"    {grp:20s}: n={len(gsub):3d}, med_pb_meth={gsub['pb_mean_meth'].median():.4f}, med_sc_SD={gsub['sc_sd_meth'].median():.4f}")
    a = sub[sub["group"] == "Core_Adverse"]["sc_sd_meth"].dropna()
    b = sub[sub["group"] == "Matched_Background"]["sc_sd_meth"].dropna()
    f = sub[sub["group"] == "Core_Favorable"]["sc_sd_meth"].dropna()
    if len(a) > 10 and len(b) > 10:
        _, p_ab = stats.mannwhitneyu(a, b)
        _, p_af = stats.mannwhitneyu(a, f)
        print(f"    Wilcoxon sc_SD: Adv vs BG p = {p_ab:.3e} | Adv vs Fav p = {p_af:.3e}")

print("\n=== [6] SUMMARY: Normal Stage-by-Stage Methylation-Expression Coupling (Across Genes) ===")
coup_rows = []
for comp in ["Promoter_TSS", "UTR5_Proximal", "Gene_Body"]:
    for st in stages_order:
        for grp_label, grp_filter in [("All_Core_Prognostic", ["Core_Adverse", "Core_Favorable"]),
                                      ("Core_Adverse", ["Core_Adverse"]),
                                      ("Core_Favorable", ["Core_Favorable"]),
                                      ("Matched_Background", ["Matched_Background"])]:
            sub = st_df[(st_df["compartment"] == comp) & (st_df["stage"] == st) & (st_df["group"].isin(grp_filter))].dropna(subset=["pb_meth", "expr_log2cpm"])
            if len(sub) >= 20:
                rho, pval = stats.spearmanr(sub["pb_meth"], sub["expr_log2cpm"])
                coup_rows.append({
                    "compartment": comp, "stage": st, "group": grp_label,
                    "n_genes": len(sub), "med_meth": sub["pb_meth"].median(),
                    "med_expr": sub["expr_log2cpm"].median(),
                    "spearman_rho": rho, "p_value": pval
                })
coup_df = pd.DataFrame(coup_rows)
coup_df.to_csv(os.path.join(OUT_DIR, "GSE87196_GSE87195_stage_coupling_summary.tsv"), sep="\t", index=False)
print(coup_df[coup_df["group"].isin(["Core_Adverse", "Core_Favorable"])].to_string(index=False))

# Also dynamic cross-stage correlation per gene (across the 6 stages)
dyn_rows = []
for comp in ["Promoter_TSS", "UTR5_Proximal", "Gene_Body"]:
    sub_c = st_df[st_df["compartment"] == comp].dropna(subset=["pb_meth", "expr_log2cpm"])
    for g, gdf in sub_c.groupby("gene"):
        if len(gdf) >= 5 and gdf["pb_meth"].std() > 0.01 and gdf["expr_log2cpm"].std() > 0.05:
            rho, pval = stats.spearmanr(gdf["pb_meth"], gdf["expr_log2cpm"])
            dyn_rows.append({
                "gene": g, "group": gdf["group"].iloc[0],
                "coupling_class": gdf["coupling_class"].iloc[0],
                "compartment": comp, "n_stages": len(gdf),
                "stage_meth_range": gdf["pb_meth"].max() - gdf["pb_meth"].min(),
                "stage_expr_range": gdf["expr_log2cpm"].max() - gdf["expr_log2cpm"].min(),
                "cross_stage_rho": rho, "p_value": pval
            })
dyn_df = pd.DataFrame(dyn_rows)
dyn_df.to_csv(os.path.join(OUT_DIR, "GSE87196_GSE87195_cross_stage_dynamic_coupling.tsv"), sep="\t", index=False)
print("\n=== [7] Normal Cross-Stage Dynamic Methylation Range & Coupling ===")
print(dyn_df.groupby(["compartment", "group"])[["stage_meth_range", "stage_expr_range", "cross_stage_rho"]].median().to_string())
print("\nDONE 05d GSE87196+GSE87195 Normal scWGBS!", flush=True)
