#!/usr/bin/env python3
"""
Aim 2 TRUE SINGLE-CELL HMA CAUSALITY ANALYSIS
Dataset: GSE255339 (2025 scNMT-seq, HL-60 AML cells: Untreated vs DAC vs AZA)
Exact 1-to-1 single-cell matching of:
  - Single-cell whole-genome CpG methylation (Bismark CpG.cov.gz)
  - Single-cell gene mRNA expression (TE_and_gene_counts)
  - Single-cell Transposable Element / LTR-ERV viral mimicry expression

Tests:
  1. Single-cell global demethylation mosaicism (DAC vs AZA vs Unt) & coupling
     with single-cell LTR/ERV viral mimicry reactivation.
  2. Single-cell DNAm heterogeneity (cell-to-cell SD) of AML prognostic genes
     (Core Adverse vs Core Favorable vs Matched BG) before vs after HMA.
  3. Gene-level pseudo-bulk Delta_RNA vs Cis Delta_DNAm R^2 (DAC vs Unt, AZA vs Unt).
  4. True single-cell variance decomposition per gene:
     Gene-specific Cis DNAm vs Global hypomethylation / ERV trans state!
"""
import os, glob, gzip, bisect
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
RES_AIM2 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim2_HMA_transcriptome"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim2_scNMT_GSE255339"
os.makedirs(OUT_DIR, exist_ok=True)

print("=== [1] Loading HGNC Harmonizer, Prognostic Panel & GSE255339 scRNA+TE Data ===", flush=True)
hgnc = pd.read_csv(os.path.join(REPO, r"HGNC\非测序数据\hgnc_complete_set.txt"), sep="\t", low_memory=False)
hgnc_app = hgnc[(hgnc["status"] == "Approved") & hgnc["symbol"].notna()]
approved_set = set(hgnc_app["symbol"])
prev_map = {}
for _, r in hgnc_app[hgnc_app["prev_symbol"].notna()].iterrows():
    for p in str(r["prev_symbol"]).replace('"', '').split("|"):
        if p and p not in approved_set:
            prev_map.setdefault(p, []).append(r["symbol"])
prev_map = {k: v[0] for k, v in prev_map.items() if len(set(v)) == 1}
ens_map = {}
for _, r in hgnc_app[hgnc_app["ensembl_gene_id"].notna()].iterrows():
    ens_map[str(r["ensembl_gene_id"]).split(".")[0]] = r["symbol"]

def harm(s):
    s = str(s).strip()
    if s in approved_set: return s
    if s.startswith("ENSG"):
        e = s.split(".")[0]
        if e in ens_map: return ens_map[e]
    return prev_map.get(s, s)

panel = pd.read_csv(os.path.join(RES_SC, "scRNA_evaluated_gene_panel.tsv"), sep="\t")
tax = pd.read_csv(os.path.join(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"), sep="\t")
panel = panel.merge(tax[["gene", "coupling_class", "best_neg_reg_rho", "HR_RE", "direction"]], on="gene", how="left")
eval_genes = set(panel["gene"])

qc_rna = pd.read_csv(os.path.join(RES_AIM2, "GSE255339_scNMT_cell_QC_and_TE_metrics.tsv"), sep="\t")
qc_rna["cell_id"] = qc_rna["cell_id"].astype(str)
print(f"QC-passed scRNA cells in GSE255339: {len(qc_rna)}", flush=True)

# Find all completed CpG.cov.gz files (exclude .part)
cpg_files = sorted([f for f in glob.glob(os.path.join(REPO, r"GSE255339\测序数据\scDNAm_CpG\*.CpG.cov.gz")) if not f.endswith(".part")])
print(f"Completed CpG.cov.gz files found: {len(cpg_files)}", flush=True)

# Map filename -> exact cell_id matching qc_rna
# Example: GSM8069502_10A_DAC_060320_cytosine.NOMe.CpG.cov.gz -> 10A_DAC_060320
matched_files = []
rna_cell_set = set(qc_rna["cell_id"])
for fn in cpg_files:
    bn = os.path.basename(fn)
    parts = bn.split("_")
    # parts[0]=GSM..., parts[1]=well, parts[2]=trt, parts[3]=plate
    if len(parts) >= 4:
        cid = f"{parts[1]}_{parts[2]}_{parts[3]}"
        if cid in rna_cell_set:
            matched_files.append((cid, parts[0], parts[2], parts[3], fn))
print(f"Exact 1-to-1 matched joint DNAm + scRNA single cells: {len(matched_files)}", flush=True)
if len(matched_files) < 20:
    raise RuntimeError("Too few matched single cells found!")

# Load raw gene expression counts for the matched plates & normalize to log2(CPM + 1)
plates_needed = sorted(set(x[3] for x in matched_files))
print(f"Loading scRNA expression matrices for plates: {plates_needed}", flush=True)
expr_dfs = []
for pl in plates_needed:
    p_path = os.path.join(REPO, rf"GSE255339\测序数据\GSE255339_TE_and_gene_counts_{pl}.txt.gz")
    df_pl = pd.read_csv(p_path, sep="\t", index_col=0)
    # Keep non-TE gene rows (TE rows contain ':' in TEtranscripts format)
    gene_mask = ~df_pl.index.astype(str).str.contains(":")
    df_g = df_pl.loc[gene_mask].copy()
    # Map column names to cell_id if needed
    # Check if columns already match cell_id
    keep_cols = [c for c in df_g.columns if c in rna_cell_set]
    if len(keep_cols) == 0:
        # Try matching prefix well_trt_plate
        rename_map = {}
        for c in df_g.columns:
            for cid, _, _, _, _ in matched_files:
                if cid in c:
                    rename_map[c] = cid
                    break
        df_g = df_g.rename(columns=rename_map)
        keep_cols = [c for c in df_g.columns if c in rna_cell_set]
    df_g = df_g[keep_cols]
    # Library-size normalize to log2(CPM+1) using total gene counts per cell
    lib = df_g.sum(axis=0).replace(0, np.nan)
    lcpm = np.log2(df_g.div(lib, axis=1) * 1e6 + 1.0)
    lcpm.index = [harm(x) for x in lcpm.index]
    lcpm = lcpm.loc[lcpm.index.isin(eval_genes)]
    lcpm = lcpm.groupby(level=0).mean()
    expr_dfs.append(lcpm)

expr_mat = pd.concat(expr_dfs, axis=1)
expr_mat = expr_mat.loc[:, ~expr_mat.columns.duplicated()]
matched_files = [x for x in matched_files if x[0] in expr_mat.columns]
print(f"Final joint single cells with verified DNAm + Expr + TE: {len(matched_files)}", flush=True)

# Step 2: Load RefSeq hg19 & hg38 and auto-verify genome build via TSS hypomethylation dip on Untreated cells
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

print("=== [2] Auto-Verifying Genome Build (hg19 vs hg38) on Untreated Cells ===", flush=True)
ref19 = os.path.join(REPO, r"UCSC_RefSeq_hg19\非测序数据\EZH2项目归档_20261030\data\DLBCL_chromatin\hg19_refGene.txt.gz")
ref38 = os.path.join(REPO, r"UCSC_RefSeq_hg38\非测序数据\EZH2项目归档_20261030\data\DLBCL_ATAC\hg38_refGene.txt.gz")
_, p19_all, _, _ = load_refgene_intervals(ref19, None)
_, p38_all, _, _ = load_refgene_intervals(ref38, None)
f19_all = build_fast_lookup(p19_all)
f38_all = build_fast_lookup(p38_all)

unt_sample = [x[4] for x in matched_files if x[2] == "Unt"][:3]
if not unt_sample:
    unt_sample = [x[4] for x in matched_files[:3]]

m19 = t19 = m38 = t38 = mg = tg = 0
for fn in unt_sample:
    with gzip.open(fn, "rt", errors="replace") as f:
        for i, line in enumerate(f):
            if i > 200000: break
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            ch = p[0] if p[0].startswith("chr") else "chr" + p[0]
            pos = int(p[1])
            mc, uc = int(p[4]), int(p[5])
            tc = mc + uc
            if tc == 0: continue
            mg += mc; tg += tc
            if ch in f19_all and query_pos(f19_all[ch], pos):
                m19 += mc; t19 += tc
            if ch in f38_all and query_pos(f38_all[ch], pos):
                m38 += mc; t38 += tc

rg = mg / max(tg, 1)
r19 = m19 / max(t19, 1)
r38 = m38 / max(t38, 1)
print(f"  Global CpG meth = {rg:.4f} | hg19 TSS = {r19:.4f} (n={t19}) | hg38 TSS = {r38:.4f} (n={t38})", flush=True)
build = "hg19" if r19 < r38 else "hg38"
ref_use = ref19 if build == "hg19" else ref38
print(f"  ==> Auto-verified genome build: {build}", flush=True)

gene_list, prom_iv, utr5_iv, body_iv = load_refgene_intervals(ref_use, eval_genes)
f_prom = build_fast_lookup(prom_iv)
f_utr5 = build_fast_lookup(utr5_iv)
f_body = build_fast_lookup(body_iv)
n_genes = len(gene_list)
n_cells = len(matched_files)
print(f"Mapped {n_genes} evaluated genes on {build}; streaming {n_cells} joint single cells...", flush=True)

# Step 3: Stream all joint single-cell Bismark CpG.cov.gz files
prom_m = np.zeros((n_genes, n_cells), dtype=np.float32)
prom_t = np.zeros((n_genes, n_cells), dtype=np.float32)
utr5_m = np.zeros((n_genes, n_cells), dtype=np.float32)
utr5_t = np.zeros((n_genes, n_cells), dtype=np.float32)
body_m = np.zeros((n_genes, n_cells), dtype=np.float32)
body_t = np.zeros((n_genes, n_cells), dtype=np.float32)
valid_chrs = {f"chr{i}" for i in range(1, 23)}

cell_rows = []
for ci, (cid, gsm, trt, plate, fn) in enumerate(matched_files):
    g_m = g_t = cpg_sites = 0
    with gzip.open(fn, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            ch = p[0] if p[0].startswith("chr") else "chr" + p[0]
            if ch not in valid_chrs: continue
            pos = int(p[1])
            mc, uc = int(p[4]), int(p[5])
            tc = mc + uc
            if tc == 0: continue
            g_m += mc; g_t += tc; cpg_sites += 1
            if ch in f_prom:
                for gi in query_pos(f_prom[ch], pos):
                    prom_m[gi, ci] += mc; prom_t[gi, ci] += tc
            if ch in f_utr5:
                for gi in query_pos(f_utr5[ch], pos):
                    utr5_m[gi, ci] += mc; utr5_t[gi, ci] += tc
            if ch in f_body:
                for gi in query_pos(f_body[ch], pos):
                    body_m[gi, ci] += mc; body_t[gi, ci] += tc
    cell_rows.append({
        "cell_id": cid, "gsm": gsm, "treatment": trt, "plate": plate,
        "cpg_sites": cpg_sites, "total_cpg_reads": g_t,
        "global_cpg_meth": g_m / max(g_t, 1)
    })
    if (ci + 1) % 25 == 0 or (ci + 1) == n_cells:
        print(f"  Streamed {ci+1}/{n_cells} joint cells", flush=True)

cell_df = pd.DataFrame(cell_rows).merge(
    qc_rna[["cell_id", "lib_size", "n_genes", "te_total_frac", "ltr_erv_frac", "line_frac", "sine_frac"]],
    on="cell_id", how="left"
)
# QC filter for DNAm: require >= 10,000 covered CpG sites per single cell
cell_df["pass_dnam_qc"] = cell_df["cpg_sites"] >= 10000
cell_df.to_csv(os.path.join(OUT_DIR, "GSE255339_joint_scNMT_cell_metrics.tsv"), sep="\t", index=False)

keep_idx = np.where(cell_df["pass_dnam_qc"].values)[0]
print(f"\nSingle cells passing BOTH scRNA & scDNAm QC (>=10k CpGs): {len(keep_idx)} / {n_cells}")
cell_qc = cell_df.iloc[keep_idx].reset_index(drop=True)
print(cell_qc.groupby("treatment")[["cpg_sites", "global_cpg_meth", "ltr_erv_frac", "te_total_frac"]].agg(["count", "median", "std"]).to_string(), flush=True)

# Test 1: Global single-cell hypomethylation vs LTR/ERV viral mimicry reactivation
print("\n=== [3] TEST 1: Single-Cell Global Demethylation vs LTR/ERV Viral Mimicry ===", flush=True)
for trt_sub, label in [(["Unt", "DAC", "AZA"], "All_Cells"), (["DAC"], "Within_DAC"), (["AZA"], "Within_AZA"), (["DAC", "AZA"], "Within_HMA_Combined")]:
    sub = cell_qc[cell_qc["treatment"].isin(trt_sub)].dropna(subset=["global_cpg_meth", "ltr_erv_frac"])
    if len(sub) >= 10:
        r_erv, p_erv = stats.spearmanr(sub["global_cpg_meth"], sub["ltr_erv_frac"])
        r_te, p_te = stats.spearmanr(sub["global_cpg_meth"], sub["te_total_frac"])
        print(f"  {label:20s} (n={len(sub):3d}): global_meth vs LTR/ERV rho={r_erv:+.3f} (p={p_erv:.2e}) | vs Total_TE rho={r_te:+.3f} (p={p_te:.2e})")

# Slice matrices to QC-passed cells
prom_m, prom_t = prom_m[:, keep_idx], prom_t[:, keep_idx]
utr5_m, utr5_t = utr5_m[:, keep_idx], utr5_t[:, keep_idx]
body_m, body_t = body_m[:, keep_idx], body_t[:, keep_idx]
cids_qc = cell_qc["cell_id"].tolist()
expr_qc = expr_mat.reindex(index=gene_list, columns=cids_qc).values.astype(np.float64)

with np.errstate(divide="ignore", invalid="ignore"):
    prom_b = np.where(prom_t >= 3, prom_m / prom_t, np.nan)
    utr5_b = np.where(utr5_t >= 3, utr5_m / utr5_t, np.nan)
    body_b = np.where(body_t >= 5, body_m / body_t, np.nan)

# Save promoter & body matrices for downstream R plotting
pd.DataFrame(prom_b, index=gene_list, columns=cids_qc).to_csv(
    os.path.join(OUT_DIR, "GSE255339_scNMT_Promoter_beta.tsv.gz"), sep="\t", float_format="%.4f")
pd.DataFrame(body_b, index=gene_list, columns=cids_qc).to_csv(
    os.path.join(OUT_DIR, "GSE255339_scNMT_GeneBody_beta.tsv.gz"), sep="\t", float_format="%.4f")

# Step 4: Gene-level pseudo-bulk Delta_Meth, Delta_Expr, Single-Cell SD shift, AND True Single-Cell Variance Decomposition!
print("\n=== [4] Computing Gene-Level & Single-Cell Cis vs Trans Variance Decomposition ===", flush=True)
idx_unt = np.where(cell_qc["treatment"].values == "Unt")[0]
idx_dac = np.where(cell_qc["treatment"].values == "DAC")[0]
idx_aza = np.where(cell_qc["treatment"].values == "AZA")[0]
idx_hma = np.where(cell_qc["treatment"].isin(["DAC", "AZA"]).values)[0]

g_global = cell_qc["global_cpg_meth"].values
g_erv = np.log2(cell_qc["ltr_erv_frac"].values + 1e-4)
g_is_dac = (cell_qc["treatment"].values == "DAC").astype(float)
g_is_aza = (cell_qc["treatment"].values == "AZA").astype(float)
g_plate = (cell_qc["plate"].values == cell_qc["plate"].iloc[0]).astype(float)
has_multi_plate = len(cell_qc["plate"].unique()) > 1

def ols_r2(y, X):
    # X: (n, k) without intercept
    n = len(y)
    if n < X.shape[1] + 5 or np.std(y) < 1e-8:
        return np.nan, np.nan
    X_aug = np.column_stack([np.ones(n), X])
    # Drop zero-variance columns
    keep_c = [0] + [j for j in range(1, X_aug.shape[1]) if np.std(X_aug[:, j]) > 1e-10]
    X_aug = X_aug[:, keep_c]
    if X_aug.shape[1] < 2:
        return 0.0, 0.0
    beta, _, _, _ = np.linalg.lstsq(X_aug, y, rcond=None)
    yhat = X_aug @ beta
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    r2 = max(0.0, 1.0 - ss_res / ss_tot)
    p = X_aug.shape[1] - 1
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(n - p - 1, 1)
    return float(r2), float(adj_r2)

panel_idx = panel.set_index("gene")
gene_rows = []
for gi, g in enumerate(gene_list):
    if g not in panel_idx.index: continue
    grp = panel_idx.loc[g, "group"]
    cc = panel_idx.loc[g, "coupling_class"]
    y_all = expr_qc[gi, :]
    if not np.any(np.isfinite(y_all)): continue
    det_rate = float(np.nanmean(y_all > 0))

    # Mean & SD of expression by treatment
    e_unt = float(np.nanmean(y_all[idx_unt]))
    e_dac = float(np.nanmean(y_all[idx_dac]))
    e_aza = float(np.nanmean(y_all[idx_aza]))
    de_dac = e_dac - e_unt
    de_aza = e_aza - e_unt

    # Pooled & cell-level methylation by treatment for Promoter & Gene_Body
    def pb_stat(m_arr, t_arr, b_arr, idx):
        tt = t_arr[idx].sum()
        pb = float(m_arr[idx].sum() / tt) if tt >= 10 else np.nan
        bv = b_arr[idx]
        ok = np.isfinite(bv)
        sd_val = float(np.nanstd(bv[ok], ddof=1)) if ok.sum() >= 5 else np.nan
        return pb, sd_val, int(ok.sum())

    pm_unt, psd_unt, pn_unt = pb_stat(prom_m[gi], prom_t[gi], prom_b[gi], idx_unt)
    pm_dac, psd_dac, pn_dac = pb_stat(prom_m[gi], prom_t[gi], prom_b[gi], idx_dac)
    pm_aza, psd_aza, pn_aza = pb_stat(prom_m[gi], prom_t[gi], prom_b[gi], idx_aza)

    bm_unt, bsd_unt, bn_unt = pb_stat(body_m[gi], body_t[gi], body_b[gi], idx_unt)
    bm_dac, bsd_dac, bn_dac = pb_stat(body_m[gi], body_t[gi], body_b[gi], idx_dac)
    bm_aza, bsd_aza, bn_aza = pb_stat(body_m[gi], body_t[gi], body_b[gi], idx_aza)

    # Single-cell within-cell correlation & variance decomposition (on cells with both Promoter & Body & Expr)
    # Also separately on Promoter-observed cells (larger N)
    ok_p = np.isfinite(y_all) & np.isfinite(prom_b[gi]) & np.isfinite(g_global) & np.isfinite(g_erv)
    ok_pb = ok_p & np.isfinite(body_b[gi])
    ok_p_hma = ok_p & cell_qc["treatment"].isin(["DAC", "AZA"]).values

    rho_sc_prom_all = p_sc_prom_all = np.nan
    rho_sc_prom_hma = p_sc_prom_hma = np.nan
    rho_sc_glob_all = rho_sc_erv_all = np.nan
    r2_cis_prom = r2_cis_both = r2_trans_glob_erv = r2_trt = r2_full = np.nan
    adj_r2_cis_prom = adj_r2_cis_both = adj_r2_trans_glob_erv = adj_r2_full = np.nan

    if ok_p.sum() >= 25 and np.std(y_all[ok_p]) > 0.1 and np.std(prom_b[gi, ok_p]) > 0.01:
        rho_sc_prom_all, p_sc_prom_all = stats.spearmanr(prom_b[gi, ok_p], y_all[ok_p])
        rho_sc_glob_all, _ = stats.spearmanr(g_global[ok_p], y_all[ok_p])
        rho_sc_erv_all, _ = stats.spearmanr(g_erv[ok_p], y_all[ok_p])
        r2_cis_prom, adj_r2_cis_prom = ols_r2(y_all[ok_p], prom_b[gi, ok_p][:, None])
        r2_trans_glob_erv, adj_r2_trans_glob_erv = ols_r2(y_all[ok_p], np.column_stack([g_global[ok_p], g_erv[ok_p]]))
        r2_trt, _ = ols_r2(y_all[ok_p], np.column_stack([g_is_dac[ok_p], g_is_aza[ok_p]]))
        r2_full, adj_r2_full = ols_r2(y_all[ok_p], np.column_stack([prom_b[gi, ok_p], g_global[ok_p], g_erv[ok_p], g_is_dac[ok_p], g_is_aza[ok_p]]))

    if ok_pb.sum() >= 25 and np.std(y_all[ok_pb]) > 0.1:
        r2_cis_both, adj_r2_cis_both = ols_r2(y_all[ok_pb], np.column_stack([prom_b[gi, ok_pb], body_b[gi, ok_pb]]))

    if ok_p_hma.sum() >= 20 and np.std(y_all[ok_p_hma]) > 0.1 and np.std(prom_b[gi, ok_p_hma]) > 0.01:
        rho_sc_prom_hma, p_sc_prom_hma = stats.spearmanr(prom_b[gi, ok_p_hma], y_all[ok_p_hma])

    gene_rows.append({
        "gene": g, "group": grp, "coupling_class": cc, "det_rate": det_rate,
        "expr_Unt": e_unt, "expr_DAC": e_dac, "expr_AZA": e_aza,
        "dExpr_DAC": de_dac, "dExpr_AZA": de_aza,
        "prom_Unt": pm_unt, "prom_DAC": pm_dac, "prom_AZA": pm_aza,
        "dProm_DAC": pm_dac - pm_unt if (np.isfinite(pm_dac) and np.isfinite(pm_unt)) else np.nan,
        "dProm_AZA": pm_aza - pm_unt if (np.isfinite(pm_aza) and np.isfinite(pm_unt)) else np.nan,
        "prom_SD_Unt": psd_unt, "prom_SD_DAC": psd_dac, "prom_SD_AZA": psd_aza,
        "body_Unt": bm_unt, "body_DAC": bm_dac, "body_AZA": bm_aza,
        "dBody_DAC": bm_dac - bm_unt if (np.isfinite(bm_dac) and np.isfinite(bm_unt)) else np.nan,
        "dBody_AZA": bm_aza - bm_unt if (np.isfinite(bm_aza) and np.isfinite(bm_unt)) else np.nan,
        "body_SD_Unt": bsd_unt, "body_SD_DAC": bsd_dac, "body_SD_AZA": bsd_aza,
        "n_cells_prom_expr": int(ok_p.sum()),
        "rho_sc_prom_all": rho_sc_prom_all, "p_sc_prom_all": p_sc_prom_all,
        "rho_sc_prom_withinHMA": rho_sc_prom_hma, "p_sc_prom_withinHMA": p_sc_prom_hma,
        "rho_sc_global_all": rho_sc_glob_all, "rho_sc_erv_all": rho_sc_erv_all,
        "R2_sc_cis_prom": r2_cis_prom, "AdjR2_sc_cis_prom": adj_r2_cis_prom,
        "R2_sc_cis_prom_body": r2_cis_both, "AdjR2_sc_cis_prom_body": adj_r2_cis_both,
        "R2_sc_trans_global_ERV": r2_trans_glob_erv, "AdjR2_sc_trans_global_ERV": adj_r2_trans_glob_erv,
        "R2_sc_treatment": r2_trt, "R2_sc_full": r2_full, "AdjR2_sc_full": adj_r2_full
    })

res_df = pd.DataFrame(gene_rows)
res_df.to_csv(os.path.join(OUT_DIR, "GSE255339_scNMT_within_cell_causality_table.tsv"), sep="\t", index=False)

print("\n=== [5] TEST 2: Single-Cell DNAm Shift & Cell-to-Cell DNAm SD Expansion Under HMA ===")
for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
    sub = res_df[res_df["group"] == grp]
    print(f"  {grp:20s}: dProm_DAC={sub['dProm_DAC'].median():+.4f}, dProm_AZA={sub['dProm_AZA'].median():+.4f} | "
          f"dBody_DAC={sub['dBody_DAC'].median():+.4f}, dBody_AZA={sub['dBody_AZA'].median():+.4f} | "
          f"body_SD: Unt={sub['body_SD_Unt'].median():.4f} -> DAC={sub['body_SD_DAC'].median():.4f}, AZA={sub['body_SD_AZA'].median():.4f}")

print("\n=== [6] TEST 3: Gene-Level Pseudo-Bulk Delta_Expr vs Cis Delta_DNAm (All Core Prognostic Genes) ===")
core = res_df[res_df["group"].isin(["Core_Adverse", "Core_Favorable"])]
for drug, de_col, dp_col, db_col in [("DAC", "dExpr_DAC", "dProm_DAC", "dBody_DAC"),
                                      ("AZA", "dExpr_AZA", "dProm_AZA", "dBody_AZA")]:
    sub = core.dropna(subset=[de_col, dp_col, db_col])
    if len(sub) >= 20:
        rp, pp = stats.spearmanr(sub[dp_col], sub[de_col])
        rb, pb = stats.spearmanr(sub[db_col], sub[de_col])
        r2_cis, adj_r2_cis = ols_r2(sub[de_col].values, sub[[dp_col, db_col]].values)
        print(f"  {drug} (n={len(sub):3d} Core Prognostic): dProm vs dExpr rho={rp:+.3f} (p={pp:.2e}) | "
              f"dBody vs dExpr rho={rb:+.3f} (p={pb:.2e}) | Joint Cis R^2 = {100*r2_cis:.2f}% (Adj R^2 = {100*adj_r2_cis:.2f}%)")

print("\n=== [7] TEST 4: TRUE SINGLE-CELL VARIANCE DECOMPOSITION (Per-Gene Median Across Expressed Core Prognostic Genes) ===")
core_sc = core.dropna(subset=["R2_sc_cis_prom", "R2_sc_trans_global_ERV"])
print(f"  Evaluated Core Prognostic genes with >=25 joint cells: n = {len(core_sc)}")
print(f"    Median R^2 (Gene-specific Cis Promoter DNAm alone) : {100*core_sc['R2_sc_cis_prom'].median():.2f}% (Mean {100*core_sc['R2_sc_cis_prom'].mean():.2f}%)")
print(f"    Median R^2 (Cis Promoter + Body DNAm)              : {100*core_sc['R2_sc_cis_prom_body'].median():.2f}% (Mean {100*core_sc['R2_sc_cis_prom_body'].mean():.2f}%)")
print(f"    Median R^2 (Trans: Global Hypometh + LTR/ERV state): {100*core_sc['R2_sc_trans_global_ERV'].median():.2f}% (Mean {100*core_sc['R2_sc_trans_global_ERV'].mean():.2f}%)")
print(f"    Median R^2 (Full Cis + Trans + Treatment)          : {100*core_sc['R2_sc_full'].median():.2f}% (Mean {100*core_sc['R2_sc_full'].mean():.2f}%)")
_, p_cis_vs_trans = stats.wilcoxon(core_sc["R2_sc_trans_global_ERV"], core_sc["R2_sc_cis_prom"])
print(f"    Paired Wilcoxon (Trans Global/ERV R^2 vs Cis Promoter R^2): p = {p_cis_vs_trans:.3e}")
print(f"    Fraction of genes where Trans (Global+ERV) > Cis Promoter : {100*(core_sc['R2_sc_trans_global_ERV'] > core_sc['R2_sc_cis_prom']).mean():.1f}%")

print("\n  Stratified by TCGA-LAML Baseline Coupling Class (Aim 1 -> Aim 2 SC Bridge):")
for cc_name, cdf in core_sc.groupby("coupling_class"):
    if len(cdf) >= 5:
        print(f"    {cc_name:28s} (n={len(cdf):3d}): med rho_sc_prom={cdf['rho_sc_prom_all'].median():+.3f}, "
              f"med R2_cis={100*cdf['R2_sc_cis_prom'].median():.2f}%, med R2_trans={100*cdf['R2_sc_trans_global_ERV'].median():.2f}%")

print("\nDONE 04d GSE255339 True Single-Cell HMA Causality!", flush=True)
