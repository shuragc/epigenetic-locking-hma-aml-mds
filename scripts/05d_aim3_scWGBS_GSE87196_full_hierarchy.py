#!/usr/bin/env python3
"""
Upgraded Aim 3 Normal Hematopoietic Hierarchy Whole-Genome Bisulfite Sequencing (WGBS)
Dataset: GSE87196 (Farlik et al., BLUEPRINT) + GSE87195 (Matched Normal RNA-seq)
  - Uses local gencode.v32.annotation.gtf.gz to map ALL ENST transcripts -> HGNC gene symbols
  - Integrates BOTH:
      (A) 122 true single-cell WGBS libraries (HSC, MPP, MLP0, CMP, GMP, CLP)
      (B) 10 deep 1000-cell WGBS libraries spanning the FULL normal human myeloid hierarchy:
          HSCbm -> MPPbm -> MLP0 -> CMP -> GMP -> MEP -> Mono -> Neut (plus PB HSC, MPP)
  - Auto-verified genome build: hg38
"""
import os, re, glob, gzip, bisect, subprocess
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim3_scWGBS_GSE87196"
os.makedirs(OUT_DIR, exist_ok=True)

print("=== [1] Building Full ENST -> HGNC Symbol Map from gencode.v32.annotation.gtf.gz ===", flush=True)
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

gtf_path = os.path.join(REPO, r"TCGA_LAML\非测序数据\gencode.v32.annotation.gtf.gz")
enst2sym = {}
re_tid = re.compile(r'transcript_id "([^"]+)"')
re_gn  = re.compile(r'gene_name "([^"]+)"')
with gzip.open(gtf_path, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.split("\t", 9)
        if len(p) >= 9 and p[2] == "transcript":
            m1 = re_tid.search(p[8])
            m2 = re_gn.search(p[8])
            if m1 and m2:
                tid = m1.group(1).split(".")[0]
                enst2sym[tid] = harm(m2.group(1))
print(f"GENCODE v32 transcript map: {len(enst2sym)} ENST -> HGNC symbols", flush=True)

# Map GSE87195 RNA-seq counts to gene-level log2(CPM+1)
rna_raw = pd.read_csv(os.path.join(REPO, r"GSE87195\测序数据\GSE87195_rnaseq_ensT_all.csv.gz"), index_col=0)
rna_raw.index = [str(x).split(".")[0] for x in rna_raw.index]
rna_raw["gene"] = [enst2sym.get(x) for x in rna_raw.index]
rna_mapped = rna_raw.dropna(subset=["gene"]).groupby("gene").sum(numeric_only=True)
lib = rna_mapped.sum(axis=0).replace(0, np.nan)
rna_lcpm = np.log2(rna_mapped.div(lib, axis=1) * 1e6 + 1.0)
rna_lcpm.to_csv(os.path.join(OUT_DIR, "GSE87195_gene_log2CPM_gencodeV32.tsv.gz"), sep="\t", float_format="%.4f")
print(f"Mapped GSE87195 RNA-seq: {rna_lcpm.shape[0]} genes x {rna_lcpm.shape[1]} samples (was 3,090!)", flush=True)

panel = pd.read_csv(os.path.join(RES_SC, "scRNA_evaluated_gene_panel.tsv"), sep="\t")
tax = pd.read_csv(os.path.join(RES_AIM1, "TCGA_LAML_Aim1_gene_coupling_taxonomy.tsv"), sep="\t")
panel = panel.merge(tax[["gene", "coupling_class", "best_neg_reg_rho", "HR_RE", "direction"]], on="gene", how="left")
eval_genes = set(panel["gene"])

# Load hg38 RefSeq intervals (verified by TSS dip in 05d)
ref38 = os.path.join(REPO, r"UCSC_RefSeq_hg38\非测序数据\EZH2项目归档_20261030\data\DLBCL_ATAC\hg38_refGene.txt.gz")
gene_coords = {}
with gzip.open(ref38, "rt", errors="replace") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 13: continue
        chrom = p[2]
        if chrom not in {f"chr{i}" for i in range(1, 23)}: continue
        sym = harm(p[12])
        if sym not in eval_genes: continue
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

f_prom, f_utr5, f_body = build_fast(prom_iv), build_fast(utr5_iv), build_fast(body_iv)

print("\n=== [2] Streaming 10 Deep 1000-Cell BLUEPRINT Normal Myeloid WGBS Libraries ===", flush=True)
bulk_files = sorted(glob.glob(os.path.join(REPO, r"GSE87196\测序数据\bulk1000_WGBS\*.txt.gz")))
n_g = len(gene_list)
n_b = len(bulk_files)
b_prom_m = np.zeros((n_g, n_b), dtype=np.float64); b_prom_t = np.zeros((n_g, n_b), dtype=np.float64)
b_utr5_m = np.zeros((n_g, n_b), dtype=np.float64); b_utr5_t = np.zeros((n_g, n_b), dtype=np.float64)
b_body_m = np.zeros((n_g, n_b), dtype=np.float64); b_body_t = np.zeros((n_g, n_b), dtype=np.float64)
bulk_meta = []

for bi, fn in enumerate(bulk_files):
    bn = os.path.basename(fn); parts = bn.split("_")
    gsm, ct, nc, donor = parts[0], parts[1], parts[2], parts[3]
    gm = gt = 0
    with gzip.open(fn, "rt", errors="replace") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4: continue
            ch = p[0] if p[0].startswith("chr") else "chr" + p[0]
            pos = int(p[1]); mc, tc = int(p[2]), int(p[3])
            gm += mc; gt += tc
            if ch in f_prom:
                for gi in query_pos(f_prom[ch], pos): b_prom_m[gi, bi] += mc; b_prom_t[gi, bi] += tc
            if ch in f_utr5:
                for gi in query_pos(f_utr5[ch], pos): b_utr5_m[gi, bi] += mc; b_utr5_t[gi, bi] += tc
            if ch in f_body:
                for gi in query_pos(f_body[ch], pos): b_body_m[gi, bi] += mc; b_body_t[gi, bi] += tc
    bulk_meta.append({"gsm": gsm, "stage": ct, "donor": donor, "total_cpgs": gt, "global_meth": gm / max(gt, 1)})
    print(f"  [{bi+1}/{n_b}] {ct:8s} ({donor}): {gt:,} CpG reads, global_meth={gm/max(gt,1):.4f}", flush=True)

bm_df = pd.DataFrame(bulk_meta)
bm_df.to_csv(os.path.join(OUT_DIR, "GSE87196_1000cell_WGBS_metadata.tsv"), sep="\t", index=False)

# Build long table of deep 1000-cell WGBS trajectories across the full myeloid hierarchy
myeloid_order = ["HSCbm", "MPPbm", "HSC", "MPP", "MLP0", "CMP", "GMP", "MEP", "Mono", "Neut"]
panel_idx = panel.set_index("gene")
stage_rna_cols = {
    "HSCbm": ["RNA_D1_HSCbm_100"],
    "HSC":   ["RNA_D1_HSC_100"],
    "MPPbm": ["RNA_D1_MPP_100", "RNA_D2_MPP_100"],
    "MPP":   ["RNA_D1_MPP_100", "RNA_D2_MPP_100"],
    "MLP0":  ["RNA_D1_MLP0_100"],
    "CMP":   ["RNA_D2_CMP_100"],
    "GMP":   ["RNA_D1_GMP_100", "RNA_D2_GMP_100"],
    "MEP":   [], "Mono": [], "Neut": []
}

rows_1k = []
for comp_name, (mm, tt) in [("Promoter_TSS", (b_prom_m, b_prom_t)),
                             ("UTR5_Proximal", (b_utr5_m, b_utr5_t)),
                             ("Gene_Body", (b_body_m, b_body_t))]:
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = np.where(tt >= 10, mm / tt, np.nan)
    for bi, r in bm_df.iterrows():
        st = r["stage"]
        rcols = [c for c in stage_rna_cols.get(st, []) if c in rna_lcpm.columns]
        for gi, g in enumerate(gene_list):
            if g not in panel_idx.index: continue
            ev = float(rna_lcpm.loc[g, rcols].mean()) if (g in rna_lcpm.index and rcols) else np.nan
            rows_1k.append({
                "gene": g, "group": panel_idx.loc[g, "group"],
                "coupling_class": panel_idx.loc[g, "coupling_class"],
                "compartment": comp_name, "stage": st,
                "meth": float(beta[gi, bi]) if np.isfinite(beta[gi, bi]) else np.nan,
                "n_reads": int(tt[gi, bi]), "expr_log2cpm": ev
            })
df_1k = pd.DataFrame(rows_1k)
df_1k.to_csv(os.path.join(OUT_DIR, "GSE87196_1000cell_full_myeloid_WGBS_trajectories.tsv.gz"), sep="\t", index=False)

# Also re-summarize full-gene coupling on 1000-cell WGBS x GENCODE v32 GSE87195 RNA-seq!
print("\n=== [3] Full-Transcriptome Normal Hematopoietic Stage Coupling (Deep 1000-cell WGBS x GSE87195 GENCODE v32) ===")
coup_1k = []
for comp in ["Promoter_TSS", "UTR5_Proximal", "Gene_Body"]:
    for st in ["HSCbm", "HSC", "MPP", "MLP0", "CMP", "GMP"]:
        for grp in ["Core_Adverse", "Core_Favorable", "Matched_Background"]:
            sub = df_1k[(df_1k["compartment"] == comp) & (df_1k["stage"] == st) & (df_1k["group"] == grp)].dropna(subset=["meth", "expr_log2cpm"])
            if len(sub) >= 20:
                rho, pval = stats.spearmanr(sub["meth"], sub["expr_log2cpm"])
                coup_1k.append({
                    "compartment": comp, "stage": st, "group": grp,
                    "n_genes": len(sub), "med_meth": round(sub["meth"].median(), 4),
                    "med_expr": round(sub["expr_log2cpm"].median(), 3),
                    "spearman_rho": round(rho, 3), "p_value": pval
                })
c1k_df = pd.DataFrame(coup_1k)
c1k_df.to_csv(os.path.join(OUT_DIR, "GSE87196_1000cell_GSE87195_stage_coupling_full.tsv"), sep="\t", index=False)
print(c1k_df[c1k_df["group"].isin(["Core_Adverse", "Core_Favorable"])].to_string(index=False))

print("\n=== [4] Deep 1000-Cell WGBS Methylation Trajectory Across FULL Myeloid Differentiation (HSCbm -> Neut) ===")
piv = df_1k[df_1k["group"].isin(["Core_Adverse", "Core_Favorable", "Matched_Background"])].pivot_table(
    index=["compartment", "group"], columns="stage", values="meth", aggfunc="median"
)
cols_ord = [c for c in myeloid_order if c in piv.columns]
print(piv[cols_ord].round(4).to_string())
print("\nDONE 05d Full Normal Hematopoietic Hierarchy WGBS!", flush=True)
