#!/usr/bin/env python3
"""Fast 1-to-1 pairing & statistical analysis of already-streamed GSE274997 RRBS/WGBS matrices
with GSE274999 CD34+ HSPC RNA-seq (via exact !Sample_description JT### -> P##_C#D# mapping)."""
import os, gzip
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim2_MDS_AZA_GSE275000"

# Load HGNC harmonizer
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
panel_idx = panel.set_index("gene")

# Load pre-streamed GSE274997 matrices
meta97 = pd.read_csv(os.path.join(OUT_DIR, "GSE274997_WGBS_sample_global_metrics.tsv"), sep="\t")
prom_df = pd.read_csv(os.path.join(OUT_DIR, "GSE274997_WGBS_Promoter_TSS_beta.tsv.gz"), sep="\t", index_col=0)
utr5_df = pd.read_csv(os.path.join(OUT_DIR, "GSE274997_WGBS_UTR5_Proximal_beta.tsv.gz"), sep="\t", index_col=0)
body_df = pd.read_csv(os.path.join(OUT_DIR, "GSE274997_WGBS_Gene_Body_beta.tsv.gz"), sep="\t", index_col=0)
gene_list = prom_df.index.tolist()

# Parse exact JT### -> P##_C#D# mapping from GSE274999 series_matrix
sm99 = os.path.join(REPO, r"GSE274999\非测序数据\GSE274999_series_matrix.txt.gz")
titles99, desc99 = [], []
with gzip.open(sm99, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles99 = [x.strip('"').replace(" [RNA-Seq]", "").strip() for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_description"):
            cand = [x.strip('"').strip() for x in line.rstrip("\n").split("\t")[1:]]
            if any(c.startswith("JT") for c in cand):
                desc99 = cand
jt_to_key = dict(zip(desc99, titles99))
key_to_jt = {v: k for k, v in jt_to_key.items()}
print(f"Mapped {len(jt_to_key)} GSE274999 RNA-seq samples (e.g. {list(jt_to_key.items())[:4]})")

# Load GSE274999 STAR counts (drop Length!)
rna_raw = pd.read_csv(os.path.join(REPO, r"GSE274999\测序数据\GSE274999_oralAZA-STAR-counts.txt.gz"), sep="\t", index_col=0)
rna_raw = rna_raw.loc[~rna_raw.index.astype(str).str.startswith("__")]
jt_cols = [c for c in rna_raw.columns if c in jt_to_key]
rna_raw = rna_raw[jt_cols].rename(columns=jt_to_key)
rna_raw["gene"] = [harm(x) for x in rna_raw.index]
rna_g = rna_raw.groupby("gene").sum(numeric_only=True)
lib = rna_g.sum(axis=0).replace(0, np.nan)
rna_lcpm = np.log2(rna_g.div(lib, axis=1) * 1e6 + 1.0).reindex(gene_list)

meta97["has_rna"] = meta97["sample_key"].isin(rna_lcpm.columns)
print(f"EXACT 1-to-1 paired CD34+ HSPC samples (GSE274997 Bisulfite ∩ GSE274999 RNA-seq): {meta97['has_rna'].sum()} / {len(meta97)}")
print(meta97[meta97["has_rna"]].groupby(["timepoint", "disease", "response"]).size().to_string())

# Also save per-patient global + Gene_Body + Promoter_TSS summary
print("\n=== [1] Patient-Level Global & Compartment Demethylation (C1D1->C1D8 Inj AZA & C7D1->C7D22 Oral AZA) ===")
def patient_paired_summary(tp0, tp1, label):
    sub = meta97[meta97["has_rna"]].copy()
    m0 = sub[sub["timepoint"] == tp0].set_index("patient")
    m1 = sub[sub["timepoint"] == tp1].set_index("patient")
    pts = sorted(set(m0.index) & set(m1.index))
    rows = []
    for pt in pts:
        k0, k1 = m0.loc[pt, "sample_key"], m1.loc[pt, "sample_key"]
        rows.append({
            "contrast": label, "patient": pt,
            "disease": m0.loc[pt, "disease"], "response": m0.loc[pt, "response"],
            "meth_pre": m0.loc[pt, "global_meth"], "meth_post": m1.loc[pt, "global_meth"],
            "dGlobal_meth": m1.loc[pt, "global_meth"] - m0.loc[pt, "global_meth"],
            "dBody_med": float(np.nanmedian(body_df[k1] - body_df[k0])),
            "dProm_med": float(np.nanmedian(prom_df[k1] - prom_df[k0]))
        })
    df = pd.DataFrame(rows)
    print(f"\n  {label} (n={len(df)} exact paired patients):")
    print(df.to_string(index=False))
    r_v = df[df["response"] == "responder"]
    nr_v = df[df["response"] == "non-responder"]
    if len(r_v) >= 3 and len(nr_v) >= 3:
        _, p_g = stats.mannwhitneyu(r_v["dGlobal_meth"], nr_v["dGlobal_meth"])
        _, p_b = stats.mannwhitneyu(r_v["dBody_med"], nr_v["dBody_med"])
        _, p_base = stats.mannwhitneyu(r_v["meth_pre"], nr_v["meth_pre"])
        print(f"    Responder vs Non-Responder: base_Global p={p_base:.4f} | dGlobal p={p_g:.4f} | dBody p={p_b:.4f}")
    return df

g_c1 = patient_paired_summary("C1D1", "C1D8", "C1D8_vs_C1D1_InjAZA")
g_c7 = patient_paired_summary("C7D1", "C7D22", "C7D22_vs_C7D1_OralAZA")
pd.concat([g_c1, g_c7], ignore_index=True).to_csv(
    os.path.join(OUT_DIR, "GSE274997_paired_global_demethylation_by_response.tsv"), sep="\t", index=False)

# Step 2: Gene-level paired Delta_Meth & Delta_Expr across ALL 4 contrasts
def analyze_contrast(tp0, tp1, subset_resp=None, label="C1D8_vs_C1D1_All"):
    sub = meta97[meta97["has_rna"]].copy()
    if subset_resp is not None:
        sub = sub[sub["response"] == subset_resp]
    m0 = sub[sub["timepoint"] == tp0].set_index("patient")
    m1 = sub[sub["timepoint"] == tp1].set_index("patient")
    pts = sorted(set(m0.index) & set(m1.index))
    if len(pts) < 3:
        return None
    k0 = [m0.loc[p, "sample_key"] for p in pts]
    k1 = [m1.loc[p, "sample_key"] for p in pts]

    de_mat = rna_lcpm[k1].values - rna_lcpm[k0].values
    dp_mat = prom_df[k1].values - prom_df[k0].values
    du_mat = utr5_df[k1].values - utr5_df[k0].values
    db_mat = body_df[k1].values - body_df[k0].values
    p0_mat = prom_df[k0].values
    b0_mat = body_df[k0].values

    rows = []
    for gi, g in enumerate(gene_list):
        if g not in panel_idx.index: continue
        de, dp, du, db = de_mat[gi], dp_mat[gi], du_mat[gi], db_mat[gi]
        if np.sum(np.isfinite(de)) < 3: continue
        ok_p = np.isfinite(de) & np.isfinite(dp)
        ok_b = np.isfinite(de) & np.isfinite(db)
        rho_pt_p = stats.spearmanr(dp[ok_p], de[ok_p])[0] if (ok_p.sum() >= 6 and np.nanstd(dp[ok_p]) > 1e-4 and np.nanstd(de[ok_p]) > 1e-4) else np.nan
        rho_pt_b = stats.spearmanr(db[ok_b], de[ok_b])[0] if (ok_b.sum() >= 6 and np.nanstd(db[ok_b]) > 1e-4 and np.nanstd(de[ok_b]) > 1e-4) else np.nan
        rows.append({
            "contrast": label, "n_paired_pts": len(pts), "gene": g,
            "group": panel_idx.loc[g, "group"],
            "coupling_class": panel_idx.loc[g, "coupling_class"],
            "HR_RE": panel_idx.loc[g, "HR_RE"],
            "dExpr_mean": float(np.nanmean(de)),
            "dProm_mean": float(np.nanmean(dp)) if np.any(np.isfinite(dp)) else np.nan,
            "dUTR5_mean": float(np.nanmean(du)) if np.any(np.isfinite(du)) else np.nan,
            "dBody_mean": float(np.nanmean(db)) if np.any(np.isfinite(db)) else np.nan,
            "base_Prom": float(np.nanmean(p0_mat[gi])) if np.any(np.isfinite(p0_mat[gi])) else np.nan,
            "base_Body": float(np.nanmean(b0_mat[gi])) if np.any(np.isfinite(b0_mat[gi])) else np.nan,
            "rho_pt_dProm_dExpr": rho_pt_p,
            "rho_pt_dBody_dExpr": rho_pt_b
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

print("\n=== [2] IN VIVO AZA CD34+ HSPC VARIANCE DECOMPOSITION (R^2 of Cis Delta_Meth -> Delta_Expr) ===")
for lab in ["C1D8_vs_C1D1_All", "C1D8_vs_C1D1_Responder", "C1D8_vs_C1D1_NonResponder", "C7D22_vs_C7D1_OralAZA"]:
    df_c = all_res[all_res["contrast"] == lab]
    core = df_c[df_c["group"].isin(["Core_Adverse", "Core_Favorable"])].dropna(subset=["dExpr_mean", "dProm_mean", "dUTR5_mean", "dBody_mean"])
    if len(core) < 30: continue
    rp, pp = stats.spearmanr(core["dProm_mean"], core["dExpr_mean"])
    ru, pu = stats.spearmanr(core["dUTR5_mean"], core["dExpr_mean"])
    rb, pb = stats.spearmanr(core["dBody_mean"], core["dExpr_mean"])
    r2, adj = ols_r2(core["dExpr_mean"].values, core[["dProm_mean", "dUTR5_mean", "dBody_mean"]].values)
    r2_base, adj_base = ols_r2(core["dExpr_mean"].values, core[["dProm_mean", "dUTR5_mean", "dBody_mean", "base_Prom", "base_Body"]].values)
    print(f"  {lab:26s} (pts={core['n_paired_pts'].iloc[0]:2d}, g={len(core):3d}): "
          f"dProm={core['dProm_mean'].median():+.4f} (rho={rp:+.3f}, p={pp:.2e}) | "
          f"dBody={core['dBody_mean'].median():+.4f} (rho={rb:+.3f}, p={pb:.2e}) | "
          f"Cis R^2={100*r2:.2f}% (Adj={100*adj:.2f}%) | +Base R^2={100*r2_base:.2f}%")

print("\n=== [3] Stratified by Prognostic Direction & Aim 1 Coupling Class (C1D8 vs C1D1 All, n=18 Paired) ===")
c1 = all_res[all_res["contrast"] == "C1D8_vs_C1D1_All"]
for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
    gs = c1[c1["group"] == grp].dropna(subset=["dExpr_mean", "dProm_mean", "dBody_mean"])
    r_p, p_p = stats.spearmanr(gs["dProm_mean"], gs["dExpr_mean"])
    r_b, p_b = stats.spearmanr(gs["dBody_mean"], gs["dExpr_mean"])
    print(f"  {grp:20s} (n={len(gs):3d}): dProm={gs['dProm_mean'].median():+.4f}, dBody={gs['dBody_mean'].median():+.4f}, "
          f"dExpr={gs['dExpr_mean'].median():+.4f} | rho(dProm)={r_p:+.3f} (p={p_p:.2e}) | rho(dBody)={r_b:+.3f} (p={p_b:.2e})")

core_c1 = c1[c1["group"].isin(["Core_Adverse", "Core_Favorable"])].dropna(subset=["dExpr_mean", "dProm_mean", "dBody_mean"])
for cc, cs in core_c1.groupby("coupling_class"):
    if len(cs) >= 8:
        r_c, p_c = stats.spearmanr(cs["dProm_mean"], cs["dExpr_mean"])
        print(f"  TCGA {cc:26s} (n={len(cs):3d}): base_Prom={cs['base_Prom'].median():.4f}, dProm={cs['dProm_mean'].median():+.4f}, "
              f"rho(dProm,dExpr)={r_c:+.3f} (p={p_c:.2e})")

print("\n=== [4] Clinical Responder vs Non-Responder Prognostic Gene Divergence (C1D8 vs C1D1) ===")
r_tab = all_res[all_res["contrast"] == "C1D8_vs_C1D1_Responder"].set_index("gene")
nr_tab = all_res[all_res["contrast"] == "C1D8_vs_C1D1_NonResponder"].set_index("gene")
for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
    gs = [g for g in r_tab.index if r_tab.loc[g, "group"] == grp and g in nr_tab.index]
    re = r_tab.loc[gs, "dExpr_mean"].dropna(); nre = nr_tab.loc[gs, "dExpr_mean"].dropna()
    rp = r_tab.loc[gs, "dProm_mean"].dropna(); nrp = nr_tab.loc[gs, "dProm_mean"].dropna()
    rb = r_tab.loc[gs, "dBody_mean"].dropna(); nrb = nr_tab.loc[gs, "dBody_mean"].dropna()
    cg = sorted(set(re.index) & set(nre.index))
    _, pe = stats.wilcoxon(r_tab.loc[cg, "dExpr_mean"], nr_tab.loc[cg, "dExpr_mean"])
    cgp = sorted(set(rp.index) & set(nrp.index))
    _, pp = stats.wilcoxon(r_tab.loc[cgp, "dProm_mean"], nr_tab.loc[cgp, "dProm_mean"])
    cgb = sorted(set(rb.index) & set(nrb.index))
    _, pb = stats.wilcoxon(r_tab.loc[cgb, "dBody_mean"], nr_tab.loc[cgb, "dBody_mean"])
    print(f"  {grp:20s}: dExpr Resp={re.median():+.4f} vs NonResp={nre.median():+.4f} (p={pe:.2e}) | "
          f"dProm Resp={rp.median():+.4f} vs NonResp={nrp.median():+.4f} (p={pp:.2e}) | "
          f"dBody Resp={rb.median():+.4f} vs NonResp={nrb.median():+.4f} (p={pb:.2e})")

print("\nDONE 04c Fast Pairing!", flush=True)
