#!/usr/bin/env python3
"""
Aim 2 In Vivo Clinical Trial Paired WGBS + RNA-seq in Purified CD34+ HSPCs (MDS / AML / CMML)
SuperSeries GSE275000:
  - Methylome: GSE274997 (52 Bismark .cov.gz files: C1D1 vs C1D8 injected AZA; C7D1 vs C7D22 oral AZA)
  - Transcriptome: GSE274999 (paired STAR counts, Responder vs Non-Responder, AML / MDS / CMML)

Tests:
  1. Auto-verify hg19 vs hg38 via TSS hypomethylation dip on C1D1 Diagnosis samples.
  2. Stream all 52 Bismark .cov.gz files across Promoter_TSS, UTR5_Proximal, Gene_Body,
     and Enhancer-proximal regions (plus global genome-wide CpG methylation per patient/timepoint).
  3. Exact 1-to-1 patient+timepoint pairing (C1D1 -> C1D8 injected AZA, n=18 paired:
     10 Responders vs 8 Non-Responders; plus C7D1 -> C7D22 oral AZA, n=8 paired!).
  4. Variance decomposition (R^2) of in vivo AZA Delta_Expr explained by Cis Delta_Meth
     in purified primary CD34+ HSPCs (overall + stratified by TCGA-LAML coupling class).
  5. Clinical Responder vs Non-Responder comparison:
     - Do Responders undergo deeper global or prognostic-gene demethylation by C1D8?
     - Or do Responders vs Non-Responders diverge in methylation-independent transcriptional remodeling?
"""
import os, glob, gzip, tarfile, bisect
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim2_MDS_AZA_GSE275000"
os.makedirs(OUT_DIR, exist_ok=True)

print("=== [1] Loading HGNC Harmonizer, Prognostic Panel & GSE274997/GSE274999 Metadata ===", flush=True)
hgnc = pd.read_csv(os.path.join(REPO, r"HGNC\非测序数据\hgnc_complete_set.txt"), sep="\t", low_memory=False)
hgnc_app = hgnc[(hgnc["status"] == "Approved") & hgnc["symbol"].notna()]
approved_set = set(hgnc_app["symbol"])
prev_map = {}
for _, r in hgnc_app[hgnc_app["prev_symbol"].notna()].iterrows():
    for p in str(r["prev_symbol"]).replace('"', '').split("|"):
        if p and p not in approved_set:
            prev_map.setdefault(p, []).append(r["symbol"])
prev_map = {k: v[0] for k, v in prev_map.items() if len(set(v)) == 1}
ens_map = {str(r["ensembl_gene_id"]).split(".")[0]: r["symbol"]
           for _, r in hgnc_app[hgnc_app["ensembl_gene_id"].notna()].iterrows()}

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

# Parse GSE274997 series_matrix metadata
sm97 = os.path.join(REPO, r"GSE274997\非测序数据\GSE274997_series_matrix.txt.gz")
gsm97, title97, ch97, suppl97 = [], [], [], []
with gzip.open(sm97, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"): gsm97 = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_title"): title97 = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"): ch97.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!Sample_supplementary_file"): suppl97 = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]

meta_rows = []
for i in range(len(gsm97)):
    cs = [c[i] for c in ch97]
    # Extract disease, response group, treatment
    diag = [x.split(": ",1)[1] for x in cs if x.startswith("cell type:") and "CD34" not in x]
    resp = [x.split(": ",1)[1] for x in cs if x.startswith("group:")]
    trt  = [x.split(": ",1)[1] for x in cs if x.startswith("treatment:")]
    fn   = suppl97[i].split("/")[-1] if i < len(suppl97) else ""
    t = title97[i]  # e.g., P24_C1D1
    pt, tp = t.split("_", 1) if "_" in t else (t, "")
    meta_rows.append({
        "gsm_meth": gsm97[i], "sample_key": t, "patient": pt, "timepoint": tp,
        "disease": diag[0] if diag else "Unknown",
        "response": resp[0] if resp else "Unknown",
        "treatment": trt[0] if trt else "Unknown",
        "bismark_file": fn
    })
meta97 = pd.DataFrame(meta_rows)

# Locate Bismark cov.gz files (either in bismark_cov/ OR extract from GSE274997_RAW.tar)
cov_dir = os.path.join(REPO, r"GSE274997\测序数据\bismark_cov")
tar_path = os.path.join(REPO, r"GSE274997\测序数据\GSE274997_RAW.tar")
cov_files_found = [f for f in glob.glob(os.path.join(cov_dir, "*.cov.gz")) if not f.endswith(".part")]
if len(cov_files_found) < 50 and os.path.exists(tar_path):
    print(f"Extracting {tar_path} into {cov_dir}...", flush=True)
    os.makedirs(cov_dir, exist_ok=True)
    with tarfile.open(tar_path, "r") as tf:
        tf.extractall(cov_dir)
    cov_files_found = [f for f in glob.glob(os.path.join(cov_dir, "*.cov.gz")) if not f.endswith(".part")]

cov_map = {os.path.basename(f): f for f in cov_files_found}
meta97["filepath"] = meta97["bismark_file"].map(cov_map)
meta97 = meta97.dropna(subset=["filepath"]).reset_index(drop=True)
print(f"Matched {len(meta97)} / 52 Bismark .cov.gz files to GSE274997 metadata", flush=True)
print(meta97.groupby(["timepoint", "response"]).size().to_string(), flush=True)

# Step 2: Load RefSeq hg19 & hg38 and auto-verify build via TSS hypomethylation dip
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
    prom_iv, utr5_iv, body_iv = {}, {}, {}
    for g, lst in gene_coords.items():
        gi = g2idx[g]; chrom = lst[0][0]; strand = lst[0][1]
        starts = [x[2] for x in lst if x[0] == chrom]; ends = [x[3] for x in lst if x[0] == chrom]
        canon_tss = min(starts) if strand == "+" else max(ends)
        prom_iv.setdefault(chrom, []).append((max(0, canon_tss - 1500), canon_tss + 500, gi))
        if strand == "+":
            utr5_iv.setdefault(chrom, []).append((canon_tss, canon_tss + 1000, gi))
            b_s, b_e = canon_tss + 501, max(ends)
        else:
            utr5_iv.setdefault(chrom, []).append((max(0, canon_tss - 1000), canon_tss, gi))
            b_s, b_e = min(starts), max(0, canon_tss - 1501)
        if b_e > b_s + 200:
            body_iv.setdefault(chrom, []).append((b_s, b_e, gi))
    return gene_list, prom_iv, utr5_iv, body_iv

def build_fast(d):
    fast = {}
    for ch, ivs in d.items():
        ivs.sort()
        starts = [x[0] for x in ivs]; ends = [x[1] for x in ivs]; gids = [x[2] for x in ivs]
        mx = -1; max_end = []
        for e in ends:
            if e > mx: mx = e
            max_end.append(mx)
        fast[ch] = (starts, ends, gids, max_end)
    return fast

def query_pos(fc, pos):
    starts, ends, gids, max_end = fc
    idx = bisect.bisect_right(starts, pos) - 1
    hits = []
    while idx >= 0 and max_end[idx] >= pos:
        if ends[idx] >= pos: hits.append(gids[idx])
        idx -= 1
    return hits

print("\n=== [2] Auto-Verifying Genome Build (hg19 vs hg38) on C1D1 Diagnosis Samples ===", flush=True)
ref19 = os.path.join(REPO, r"UCSC_RefSeq_hg19\非测序数据\EZH2项目归档_20261030\data\DLBCL_chromatin\hg19_refGene.txt.gz")
ref38 = os.path.join(REPO, r"UCSC_RefSeq_hg38\非测序数据\EZH2项目归档_20261030\data\DLBCL_ATAC\hg38_refGene.txt.gz")
_, p19_all, _, _ = load_refgene_intervals(ref19, None)
_, p38_all, _, _ = load_refgene_intervals(ref38, None)
f19_all, f38_all = build_fast(p19_all), build_fast(p38_all)

diag_files = meta97[meta97["timepoint"] == "C1D1"]["filepath"].tolist()[:2]
if not diag_files: diag_files = meta97["filepath"].tolist()[:2]
m19 = t19 = m38 = t38 = mg = tg = 0
for fn in diag_files:
    with gzip.open(fn, "rt", errors="replace") as f:
        for i, line in enumerate(f):
            if i > 250000: break
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            ch = p[0] if p[0].startswith("chr") else "chr" + p[0]
            pos = int(p[1]); mc, uc = int(p[4]), int(p[5]); tc = mc + uc
            if tc == 0: continue
            mg += mc; tg += tc
            if ch in f19_all and query_pos(f19_all[ch], pos): m19 += mc; t19 += tc
            if ch in f38_all and query_pos(f38_all[ch], pos): m38 += mc; t38 += tc

rg, r19, r38 = mg/max(tg,1), m19/max(t19,1), m38/max(t38,1)
print(f"  Global={rg:.4f} | hg19 TSS={r19:.4f} (n={t19}) | hg38 TSS={r38:.4f} (n={t38})", flush=True)
build = "hg19" if r19 < r38 else "hg38"
ref_use = ref19 if build == "hg19" else ref38
print(f"  ==> Auto-verified genome build: {build}", flush=True)

gene_list, prom_iv, utr5_iv, body_iv = load_refgene_intervals(ref_use, eval_genes)
f_prom, f_utr5, f_body = build_fast(prom_iv), build_fast(utr5_iv), build_fast(body_iv)
n_g, n_s = len(gene_list), len(meta97)
valid_chrs = {f"chr{i}" for i in range(1, 23)}

print(f"\n=== [3] Streaming {n_s} Bismark WGBS Samples ({n_g} evaluated genes on {build}) ===", flush=True)
prom_m = np.zeros((n_g, n_s), dtype=np.float64); prom_t = np.zeros((n_g, n_s), dtype=np.float64)
utr5_m = np.zeros((n_g, n_s), dtype=np.float64); utr5_t = np.zeros((n_g, n_s), dtype=np.float64)
body_m = np.zeros((n_g, n_s), dtype=np.float64); body_t = np.zeros((n_g, n_s), dtype=np.float64)
glob_meth, glob_cpgs = [], []

for si, row in meta97.iterrows():
    gm = gt = sites = 0
    with gzip.open(row["filepath"], "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            ch = p[0] if p[0].startswith("chr") else "chr" + p[0]
            if ch not in valid_chrs: continue
            pos = int(p[1]); mc, uc = int(p[4]), int(p[5]); tc = mc + uc
            if tc == 0: continue
            gm += mc; gt += tc; sites += 1
            if ch in f_prom:
                for gi in query_pos(f_prom[ch], pos): prom_m[gi, si] += mc; prom_t[gi, si] += tc
            if ch in f_utr5:
                for gi in query_pos(f_utr5[ch], pos): utr5_m[gi, si] += mc; utr5_t[gi, si] += tc
            if ch in f_body:
                for gi in query_pos(f_body[ch], pos): body_m[gi, si] += mc; body_t[gi, si] += tc
    glob_meth.append(gm / max(gt, 1))
    glob_cpgs.append(sites)
    if (si + 1) % 10 == 0 or (si + 1) == n_s:
        print(f"  Streamed {si+1}/{n_s} samples (last: {row['sample_key']} global={gm/max(gt,1):.4f}, {sites:,} CpGs)", flush=True)

meta97["global_meth"] = glob_meth
meta97["cpg_sites"] = glob_cpgs
meta97.to_csv(os.path.join(OUT_DIR, "GSE274997_WGBS_sample_global_metrics.tsv"), sep="\t", index=False)

with np.errstate(divide="ignore", invalid="ignore"):
    prom_b = np.where(prom_t >= 10, prom_m / prom_t, np.nan)
    utr5_b = np.where(utr5_t >= 10, utr5_m / utr5_t, np.nan)
    body_b = np.where(body_t >= 20, body_m / body_t, np.nan)

skeys = meta97["sample_key"].tolist()
for cname, mat in [("Promoter_TSS", prom_b), ("UTR5_Proximal", utr5_b), ("Gene_Body", body_b)]:
    pd.DataFrame(mat, index=gene_list, columns=skeys).to_csv(
        os.path.join(OUT_DIR, f"GSE274997_WGBS_{cname}_beta.tsv.gz"), sep="\t", float_format="%.4f")

# Step 4: Load GSE274999 STAR counts & normalize to log2(CPM+1)
print("\n=== [4] Pairing 1-to-1 with GSE274999 CD34+ HSPC RNA-seq ===", flush=True)
rna_raw = pd.read_csv(os.path.join(REPO, r"GSE274999\测序数据\GSE274999_oralAZA-STAR-counts.txt.gz"), sep="\t", index_col=0)
# Drop STAR summary rows (__no_feature etc.) if present
rna_raw = rna_raw.loc[~rna_raw.index.astype(str).str.startswith("__")]
rna_raw["gene"] = [harm(x) for x in rna_raw.index]
rna_g = rna_raw.groupby("gene").sum(numeric_only=True)
lib = rna_g.sum(axis=0).replace(0, np.nan)
rna_lcpm = np.log2(rna_g.div(lib, axis=1) * 1e6 + 1.0)
rna_lcpm = rna_lcpm.reindex(gene_list)

# Harmonize GSE274999 column names to match P##_C#D# sample_key
# Check overlap directly
rna_cols = set(rna_lcpm.columns)
print("GSE274999 RNA columns sample:", list(rna_lcpm.columns[:8]))
print("GSE274997 Meth keys sample  :", skeys[:8])

# Normalize column names if needed (e.g. P04_C1D1 vs P4_C1D1)
def norm_key(k):
    parts = str(k).replace("-", "_").split("_")
    if len(parts) >= 2 and parts[0].startswith("P") and parts[0][1:].isdigit():
        return f"P{int(parts[0][1:]):02d}_{parts[1]}"
    return str(k)

rna_col_map = {norm_key(c): c for c in rna_lcpm.columns}
meta97["norm_key"] = meta97["sample_key"].map(norm_key)
meta97["rna_col"] = meta97["norm_key"].map(rna_col_map)
print(f"Exact 1-to-1 paired samples (WGBS ∩ RNA-seq): {meta97['rna_col'].notna().sum()} / {len(meta97)}", flush=True)

# Global demethylation summary: C1D1 -> C1D8 (Responders vs Non-Responders) and C7D1 -> C7D22
print("\n=== [5] Global CD34+ HSPC Demethylation In Vivo (Responders vs Non-Responders) ===", flush=True)
def paired_global(tp0, tp1, label):
    m0 = meta97[meta97["timepoint"] == tp0].set_index("patient")
    m1 = meta97[meta97["timepoint"] == tp1].set_index("patient")
    pts = sorted(set(m0.index) & set(m1.index))
    rows = []
    for pt in pts:
        rows.append({
            "contrast": label, "patient": pt,
            "disease": m0.loc[pt, "disease"], "response": m0.loc[pt, "response"],
            "meth_pre": m0.loc[pt, "global_meth"], "meth_post": m1.loc[pt, "global_meth"],
            "dGlobal_meth": m1.loc[pt, "global_meth"] - m0.loc[pt, "global_meth"]
        })
    df = pd.DataFrame(rows)
    print(f"\n  {label} (n={len(df)} paired patients):")
    print(df.groupby("response")[["meth_pre", "meth_post", "dGlobal_meth"]].agg(["count", "median", "mean"]).to_string())
    r_vals = df[df["response"] == "responder"]["dGlobal_meth"]
    nr_vals = df[df["response"] == "non-responder"]["dGlobal_meth"]
    if len(r_vals) >= 3 and len(nr_vals) >= 3:
        _, p_rnr = stats.mannwhitneyu(r_vals, nr_vals)
        print(f"    Responder vs Non-Responder global dMeth Mann-Whitney p = {p_rnr:.4f}")
    return df

g_c1 = paired_global("C1D1", "C1D8", "C1D8_vs_C1D1_InjAZA")
g_c7 = paired_global("C7D1", "C7D22", "C7D22_vs_C7D1_OralAZA")
pd.concat([g_c1, g_c7], ignore_index=True).to_csv(
    os.path.join(OUT_DIR, "GSE274997_paired_global_demethylation_by_response.tsv"), sep="\t", index=False)

# Step 6: Gene-level paired Delta_Meth & Delta_Expr (C1D8 vs C1D1: All, Responders, Non-Responders; C7D22 vs C7D1)
panel_idx = panel.set_index("gene")
def analyze_contrast(tp0, tp1, subset_resp=None, label="C1D8_vs_C1D1_All"):
    sub = meta97.dropna(subset=["rna_col"]).copy()
    if subset_resp is not None:
        sub = sub[sub["response"] == subset_resp]
    m0 = sub[sub["timepoint"] == tp0].set_index("patient")
    m1 = sub[sub["timepoint"] == tp1].set_index("patient")
    pts = sorted(set(m0.index) & set(m1.index))
    if len(pts) < 4:
        return None
    i0 = [meta97.index[meta97["sample_key"] == m0.loc[p, "sample_key"]][0] for p in pts]
    i1 = [meta97.index[meta97["sample_key"] == m1.loc[p, "sample_key"]][0] for p in pts]
    r0 = [m0.loc[p, "rna_col"] for p in pts]
    r1 = [m1.loc[p, "rna_col"] for p in pts]

    de_mat = rna_lcpm[r1].values - rna_lcpm[r0].values
    dp_mat = prom_b[:, i1] - prom_b[:, i0]
    du_mat = utr5_b[:, i1] - utr5_b[:, i0]
    db_mat = body_b[:, i1] - body_b[:, i0]

    rows = []
    for gi, g in enumerate(gene_list):
        if g not in panel_idx.index: continue
        de = de_mat[gi]; dp = dp_mat[gi]; du = du_mat[gi]; db = db_mat[gi]
        if np.sum(np.isfinite(de)) < 4: continue
        # Within-gene patient-level correlation of dProm vs dExpr across patients
        ok_p = np.isfinite(de) & np.isfinite(dp)
        rho_pt_p = stats.spearmanr(dp[ok_p], de[ok_p])[0] if (ok_p.sum() >= 6 and np.nanstd(dp[ok_p]) > 1e-4 and np.nanstd(de[ok_p]) > 1e-4) else np.nan
        rows.append({
            "contrast": label, "n_paired_pts": len(pts), "gene": g,
            "group": panel_idx.loc[g, "group"],
            "coupling_class": panel_idx.loc[g, "coupling_class"],
            "HR_RE": panel_idx.loc[g, "HR_RE"],
            "dExpr_mean": float(np.nanmean(de)),
            "dProm_mean": float(np.nanmean(dp)) if np.any(np.isfinite(dp)) else np.nan,
            "dUTR5_mean": float(np.nanmean(du)) if np.any(np.isfinite(du)) else np.nan,
            "dBody_mean": float(np.nanmean(db)) if np.any(np.isfinite(db)) else np.nan,
            "base_Prom": float(np.nanmean(prom_b[gi, i0])) if np.any(np.isfinite(prom_b[gi, i0])) else np.nan,
            "base_Body": float(np.nanmean(body_b[gi, i0])) if np.any(np.isfinite(body_b[gi, i0])) else np.nan,
            "rho_pt_dProm_dExpr": rho_pt_p
        })
    return pd.DataFrame(rows)

res_list = []
for tp0, tp1, resp, lab in [
    ("C1D1", "C1D8", None, "C1D8_vs_C1D1_All"),
    ("C1D1", "C1D8", "responder", "C1D8_vs_C1D1_Responder"),
    ("C1D1", "C1D8", "non-responder", "C1D8_vs_C1D1_NonResponder"),
    ("C7D1", "C7D22", None, "C7D22_vs_C7D1_OralAZA")
]:
    df_c = analyze_contrast(tp0, tp1, resp, lab)
    if df_c is not None:
        res_list.append(df_c)

all_res = pd.concat(res_list, ignore_index=True)
all_res.to_csv(os.path.join(OUT_DIR, "GSE275000_invivo_AZA_paired_WGBS_RNA_table.tsv.gz"), sep="\t", index=False)

def ols_r2(y, X):
    X_aug = np.column_stack([np.ones(len(y)), X])
    beta, _, _, _ = np.linalg.lstsq(X_aug, y, rcond=None)
    yhat = X_aug @ beta
    r2 = max(0.0, 1.0 - np.sum((y - yhat)**2) / np.sum((y - np.mean(y))**2))
    p = X.shape[1]
    adj = 1.0 - (1.0 - r2) * (len(y) - 1) / max(len(y) - p - 1, 1)
    return r2, adj

print("\n=== [6] IN VIVO AZA VARIANCE DECOMPOSITION (R^2 of Cis Delta_Meth Explaining Delta_Expr in Core Prognostic Genes) ===")
for lab, df_c in all_res.groupby("contrast"):
    core = df_c[df_c["group"].isin(["Core_Adverse", "Core_Favorable"])].dropna(subset=["dExpr_mean", "dProm_mean", "dUTR5_mean", "dBody_mean"])
    if len(core) < 30: continue
    rp, pp = stats.spearmanr(core["dProm_mean"], core["dExpr_mean"])
    ru, pu = stats.spearmanr(core["dUTR5_mean"], core["dExpr_mean"])
    rb, pb = stats.spearmanr(core["dBody_mean"], core["dExpr_mean"])
    r2, adj = ols_r2(core["dExpr_mean"].values, core[["dProm_mean", "dUTR5_mean", "dBody_mean"]].values)
    print(f"  {lab:26s} (pts={core['n_paired_pts'].iloc[0]:2d}, genes={len(core):3d}): "
          f"dProm={core['dProm_mean'].median():+.4f} (rho={rp:+.3f}, p={pp:.2e}) | "
          f"dBody={core['dBody_mean'].median():+.4f} (rho={rb:+.3f}) | "
          f"Joint Cis R^2 = {100*r2:.2f}% (Adj R^2 = {100*adj:.2f}%)")
    # Also check stratified by Core_Adverse vs Core_Favorable and by TCGA coupling class
    if lab == "C1D8_vs_C1D1_All":
        for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
            gs = df_c[df_c["group"] == grp].dropna(subset=["dExpr_mean", "dProm_mean", "dBody_mean"])
            r_p, p_p = stats.spearmanr(gs["dProm_mean"], gs["dExpr_mean"])
            print(f"    -> {grp:20s}: dProm={gs['dProm_mean'].median():+.4f}, dBody={gs['dBody_mean'].median():+.4f}, dExpr={gs['dExpr_mean'].median():+.4f}, rho(dProm,dExpr)={r_p:+.3f} (p={p_p:.2e})")
        for cc, cs in core.groupby("coupling_class"):
            if len(cs) >= 8:
                r_c, p_c = stats.spearmanr(cs["dProm_mean"], cs["dExpr_mean"])
                print(f"    -> TCGA {cc:26s} (n={len(cs):3d}): dProm={cs['dProm_mean'].median():+.4f}, rho(dProm,dExpr)={r_c:+.3f} (p={p_c:.2e})")

print("\nDONE 04c In Vivo AZA Clinical Trial (GSE275000)!", flush=True)
