#!/usr/bin/env python3
"""
Aim 1 (SC) & Aim 3 (SC Bridge: Normal WT vs DNMT3A R882H Pre-Leukemic HSPCs)
Dataset: GSE158067 (Nam et al., Nature 2022) — TRUE JOINT single-cell DNA
methylation (scRRBS, 563 cells) + scRNA-seq (528 cells) + genotyping in the
EXACT SAME human bone marrow CD34+ HSPCs!

Step 1: Auto-verify hg19 vs hg38 coordinate build against RefSeq TSSs.
Step 2: Stream GSE158067_all_CpG_meth.csv.gz line-by-line (low RAM, ~25s) and
        aggregate per-cell methylation rate & CpG coverage for all 1,220
        evaluated genes (629 Core Prognostic + Anchors + 557 Matched BG) across:
          - Promoter_TSS (TSS - 1500 to TSS + 500)
          - Gene_Body    (TSS + 500 to TES)
Step 3: Match 1-to-1 with GSE158067_gene_exp_mtx.txt.gz & genotype (WT vs Mutant),
        assign single-cell HSPC hierarchy states (HSC/MPP, EMP/MEP, GMP/Myeloid, LMPP),
        and compute:
          - Aim 1 SC: Cell-to-cell DNAm heterogeneity (SD across single cells)
            and single-cell cis methylation-expression coupling (Core Adverse vs
            Core Favorable vs Matched Background)
          - Aim 3 SC: Normal WT vs DNMT3A R882H Mutant methylation, expression,
            and methylation-expression coupling across HSPC hierarchy stages!
"""

import os, gzip, bisect, subprocess
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\onedrive\03-仓储\09_大件"
RES_SC = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_scRNA"
RES_AIM1 = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_bulk_TCGA"
OUT_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\aim1_aim3_sc_GSE158067"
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

# Export xlsx metadata via R readxl (avoids openpyxl empty-sheet quirk on this file)
r_export = r'''
library(readxl); library(data.table)
m1 <- read_excel("D:/onedrive/03-仓储/09_大件/GSE158067/非测序数据/GSE158067_scDNAme_cell_metadata.xlsx", skip=1)
m2 <- read_excel("D:/onedrive/03-仓储/09_大件/GSE158067/非测序数据/GSE158067_scRNA_cell_metadata.xlsx", skip=1)
fwrite(as.data.table(m1), "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_sc_GSE158067/meta_scDNAme.tsv", sep="\t")
fwrite(as.data.table(m2), "d:/onedrive/01-研究/2026-34 methylation_mRNA/results/aim1_aim3_sc_GSE158067/meta_scRNA.tsv", sep="\t")
'''
tmp_r = os.path.join(OUT_DIR, "_export_meta.R")
with open(tmp_r, "w", encoding="utf-8") as f: f.write(r_export)
subprocess.run([r"C:\Program Files\R\R-4.4.2\bin\Rscript.exe", tmp_r], check=True)
os.remove(tmp_r)

meta_dna = pd.read_csv(os.path.join(OUT_DIR, "meta_scDNAme.tsv"), sep="\t")
meta_rna = pd.read_csv(os.path.join(OUT_DIR, "meta_scRNA.tsv"), sep="\t")
key_df = pd.read_csv(os.path.join(REPO, r"GSE158067\非测序数据\GSE158067_scRNA_filename_key_to_scDNAme.csv.gz"))

# Load RefSeq hg19 & hg38 to verify exact genome build of GSE158067 CpG sites
def load_refgene_intervals(gz_path, target_set):
    # UCSC refGene cols: 1=name, 2=chrom, 3=strand, 4=txStart, 5=txEnd, 12=name2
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
    # Build merged promoter (TSS-1500..TSS+500) and body intervals per gene
    prom_by_chr = {}
    body_by_chr = {}
    gene_list = sorted(gene_coords.keys())
    g2idx = {g: i for i, g in enumerate(gene_list)}
    for g, lst in gene_coords.items():
        gi = g2idx[g]
        # Take longest transcript or union of TSSs on primary chr
        chrom = lst[0][0]
        tsss = sorted(set(x[4] for x in lst if x[0] == chrom))
        starts = [x[2] for x in lst if x[0] == chrom]
        ends = [x[3] for x in lst if x[0] == chrom]
        strand = lst[0][1]
        # Canonical TSS = min start (+) or max end (-)
        canon_tss = min(starts) if strand == "+" else max(ends)
        p_s, p_e = max(0, canon_tss - 1500), canon_tss + 500
        prom_by_chr.setdefault(chrom, []).append((p_s, p_e, gi))
        # Body: excluding promoter zone
        if strand == "+":
            b_s, b_e = canon_tss + 501, max(ends)
        else:
            b_s, b_e = min(starts), max(0, canon_tss - 1501)
        if b_e > b_s + 200:
            body_by_chr.setdefault(chrom, []).append((b_s, b_e, gi))
    for d in (prom_by_chr, body_by_chr):
        for c in d:
            d[c].sort()
    return gene_list, prom_by_chr, body_by_chr

ref19 = os.path.join(REPO, r"UCSC_RefSeq_hg19\非测序数据\EZH2项目归档_20261030\data\DLBCL_chromatin\hg19_refGene.txt.gz")
ref38 = os.path.join(REPO, r"UCSC_RefSeq_hg38\非测序数据\EZH2项目归档_20261030\data\DLBCL_ATAC\hg38_refGene.txt.gz")

# Quick genome build check on chr1 first 50,000 CpG sites: which build has higher Promoter TSS hit rate?
g19_all, prom19_all, _ = load_refgene_intervals(ref19, None)
g38_all, prom38_all, _ = load_refgene_intervals(ref38, None)

def build_fast_lookup(iv_by_chr):
    # Precompute starts list and prefix max_end for O(log N) interval lookup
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

f19_chk = build_fast_lookup(prom19_all)
f38_chk = build_fast_lookup(prom38_all)
cpg_gz = os.path.join(REPO, r"GSE158067\测序数据\GSE158067_all_CpG_meth.csv.gz")

h19 = h38 = 0
with gzip.open(cpg_gz, "rt", errors="replace") as f:
    header = f.readline().strip().split(",")
    for i in range(60000):
        line = f.readline()
        if not line: break
        site = line.split(",", 1)[0]
        ch, ps = site.split("-")
        pos = int(ps)
        if ch in f19_chk and query_pos(f19_chk[ch], pos): h19 += 1
        if ch in f38_chk and query_pos(f38_chk[ch], pos): h38 += 1

build = "hg19" if h19 >= h38 else "hg38"
print(f"Genome build auto-check (first 60k CpGs in RefSeq Promoters): hg19 hits={h19}, hg38 hits={h38} -> USING {build}", flush=True)
ref_use = ref19 if build == "hg19" else ref38

# Now build target-gene promoter + body lookups
gene_list, prom_iv, body_iv = load_refgene_intervals(ref_use, eval_genes)
f_prom = build_fast_lookup(prom_iv)
f_body = build_fast_lookup(body_iv)
n_g = len(gene_list)
print(f"Mapped {n_g} target genes to {build} Promoter & Gene Body intervals", flush=True)

# Parse cell columns
col_raw = header[1:]
dna_ids = [c.split(".")[0] + "." + c.split(".")[1] for c in col_raw]
n_c = len(dna_ids)

# Accumulators: sum of methylation values & count of covered CpGs per gene x cell
prom_sum = np.zeros((n_g, n_c), dtype=np.float32)
prom_cnt = np.zeros((n_g, n_c), dtype=np.int32)
body_sum = np.zeros((n_g, n_c), dtype=np.float32)
body_cnt = np.zeros((n_g, n_c), dtype=np.int32)

print("=== [2] Streaming GSE158067_all_CpG_meth.csv.gz into Gene Promoter & Body Matrices ===", flush=True)
n_lines = 0
n_prom_hits = 0
n_body_hits = 0
sample_vals = set()

with gzip.open(cpg_gz, "rt", errors="replace") as f:
    _ = f.readline()
    for line in f:
        n_lines += 1
        comma = line.find(",")
        site = line[:comma]
        dash = site.find("-")
        ch = site[:dash]
        if ch not in f_prom and ch not in f_body:
            continue
        pos = int(site[dash + 1:])
        ph = query_pos(f_prom[ch], pos) if ch in f_prom else []
        bh = query_pos(f_body[ch], pos) if ch in f_body else []
        if not ph and not bh:
            continue
        # Parse values only for hit sites!
        vals_str = line[comma + 1:].rstrip("\r\n").split(",")
        # Fast scan of non-'-' entries
        idxs = []
        vals = []
        for j, s in enumerate(vals_str):
            if s != "-" and s != "" and s != "NA":
                v = float(s)
                if len(sample_vals) < 10: sample_vals.add(v)
                idxs.append(j)
                vals.append(v)
        if not idxs:
            continue
        idx_arr = np.array(idxs, dtype=np.int32)
        val_arr = np.array(vals, dtype=np.float32)
        for gi in ph:
            prom_sum[gi, idx_arr] += val_arr
            prom_cnt[gi, idx_arr] += 1
            n_prom_hits += 1
        for gi in bh:
            body_sum[gi, idx_arr] += val_arr
            body_cnt[gi, idx_arr] += 1
            n_body_hits += 1
        if n_lines % 1000000 == 0:
            print(f"  Streamed {n_lines/1e6:.1f}M CpGs (prom hits={n_prom_hits}, body hits={n_body_hits})", flush=True)

print(f"Finished streaming {n_lines:,} CpGs | sample values={sorted(sample_vals)[:8]}", flush=True)
# Normalize if values are on 0-100 scale
scale_div = 100.0 if (sample_vals and max(sample_vals) > 1.5) else 1.0
prom_beta = np.where(prom_cnt >= 1, (prom_sum / np.maximum(prom_cnt, 1)) / scale_div, np.nan)
body_beta = np.where(body_cnt >= 1, (body_sum / np.maximum(body_cnt, 1)) / scale_div, np.nan)

# Save matrices
pd.DataFrame(prom_beta, index=gene_list, columns=dna_ids).to_csv(os.path.join(OUT_DIR, "GSE158067_scDNAm_Promoter_beta.tsv.gz"), sep="\t", float_format="%.4f")
pd.DataFrame(prom_cnt,  index=gene_list, columns=dna_ids).to_csv(os.path.join(OUT_DIR, "GSE158067_scDNAm_Promoter_cpg_cnt.tsv.gz"), sep="\t")
pd.DataFrame(body_beta, index=gene_list, columns=dna_ids).to_csv(os.path.join(OUT_DIR, "GSE158067_scDNAm_GeneBody_beta.tsv.gz"), sep="\t", float_format="%.4f")
pd.DataFrame(body_cnt,  index=gene_list, columns=dna_ids).to_csv(os.path.join(OUT_DIR, "GSE158067_scDNAm_GeneBody_cpg_cnt.tsv.gz"), sep="\t")

# ==============================================================================
# [3] Pair 1-to-1 with scRNA-seq, Assign HSPC Hierarchy States & Analyze Aim 1/3
# ==============================================================================
print("\n=== [3] Pairing Joint scRRBS + scRNA-seq & Assigning HSPC Hierarchy States ===", flush=True)
rna_df = pd.read_csv(os.path.join(REPO, r"GSE158067\测序数据\GSE158067_gene_exp_mtx.txt.gz"), sep=r"\s+", index_col=0)
# Harmonize RNA gene symbols
rna_df.index = [harm(g) for g in rna_df.index]
rna_df = rna_df[~rna_df.index.duplicated(keep="first")]
# Log2 CPM normalization per cell
lib = rna_df.sum(axis=0)
rna_lcpm = np.log2(rna_df.div(lib / 1e6, axis=1) + 1.0)

# Build joined cell metadata
cell_meta = key_df.merge(meta_dna, on="DNAme_cell_ID", how="inner").merge(meta_rna, on="RNA_cell_ID", how="inner", suffixes=("_dna", "_rna"))
cell_meta = cell_meta[cell_meta["DNAme_cell_ID"].isin(dna_ids) & cell_meta["RNA_cell_ID"].isin(rna_lcpm.columns)].copy()
# Consensus genotype (WT vs Mutant)
def cons_geno(r):
    g1 = str(r.get("Genotype_dna", ""))
    g2 = str(r.get("Genotype_rna", ""))
    if "Mutant" in (g1, g2): return "DNMT3A_R882_Mut"
    if "WT" in (g1, g2): return "Normal_WT"
    return "Unassigned"
cell_meta["Genotype_Consensus"] = cell_meta.apply(cons_geno, axis=1)

# Assign HSPC hierarchy state from canonical BoneMarrowMap lineage marker modules on scRNA-seq!
modules = {
    "HSC_MPP":     ["HLF", "AVP", "CRHBP", "MECOM", "MLLT3", "SPINK2", "HOPX", "CD34", "PROM1", "THY1"],
    "EMP_MEP":     ["GATA1", "KLF1", "GATA2", "HBB", "HBA1", "TFRC", "ITGA2B", "PF4", "APOC1", "CNRIP1", "BLVRB"],
    "GMP_Myeloid": ["MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "MS4A3", "CEBPE", "LYZ", "CSF3R", "S100A8", "S100A9"],
    "LMPP_Lymph":  ["FLT3", "IGLL1", "DNTT", "JCHAIN", "IRF8", "SATB1", "CD79A", "IL7R", "MME", "SELL"]
}
sub_rna = rna_lcpm[cell_meta["RNA_cell_ID"]]
for mname, gl in modules.items():
    gs = [g for g in gl if g in sub_rna.index]
    z = sub_rna.loc[gs].sub(sub_rna.loc[gs].mean(axis=1), axis=0).div(sub_rna.loc[gs].std(axis=1) + 1e-6, axis=0)
    cell_meta[f"score_{mname}"] = z.mean(axis=0).values

score_cols = [f"score_{m}" for m in modules]
cell_meta["HSPC_State"] = [list(modules.keys())[i] for i in np.argmax(cell_meta[score_cols].values, axis=1)]
cell_meta.to_csv(os.path.join(OUT_DIR, "GSE158067_joint_paired_cells_metadata.tsv"), sep="\t", index=False)

print(f"Matched joint single cells (DNAm + RNA): n = {len(cell_meta)}", flush=True)
print("Genotype x HSPC_State cross-tab:")
print(pd.crosstab(cell_meta["Genotype_Consensus"], cell_meta["HSPC_State"]), flush=True)

# Align matrices to paired cells
dna_idx = [dna_ids.index(x) for x in cell_meta["DNAme_cell_ID"]]
P_mat = pd.DataFrame(prom_beta[:, dna_idx], index=gene_list, columns=cell_meta["DNAme_cell_ID"])
B_mat = pd.DataFrame(body_beta[:, dna_idx], index=gene_list, columns=cell_meta["DNAme_cell_ID"])
E_mat = sub_rna.reindex(gene_list)
E_mat.columns = cell_meta["DNAme_cell_ID"].values

# Compute per-gene Single-Cell Methylation Heterogeneity & Joint Coupling (All cells, WT only, Mutant only)
wt_mask = (cell_meta["Genotype_Consensus"] == "Normal_WT").values
mut_mask = (cell_meta["Genotype_Consensus"] == "DNMT3A_R882_Mut").values

rows = []
for comp_name, M_df in [("Promoter_TSS", P_mat), ("Gene_Body", B_mat)]:
    M_arr = M_df.values
    E_arr = E_mat.values
    for i, g in enumerate(gene_list):
        mv = M_arr[i, :]
        ev = E_arr[i, :]
        ok = np.isfinite(mv) & np.isfinite(ev)
        if ok.sum() < 25: continue

        # All paired cells
        m_sd = np.std(mv[ok], ddof=1)
        m_mean = np.mean(mv[ok])
        e_sd = np.std(ev[ok], ddof=1)
        e_mean = np.mean(ev[ok])
        rho_all = stats.spearmanr(mv[ok], ev[ok]).statistic if (m_sd > 1e-4 and e_sd > 1e-4) else np.nan
        p_all   = stats.spearmanr(mv[ok], ev[ok]).pvalue if np.isfinite(rho_all) else np.nan

        # WT vs DNMT3A R882H Mutant
        ok_wt  = ok & wt_mask
        ok_mut = ok & mut_mask
        m_wt  = np.mean(mv[ok_wt])  if ok_wt.sum() >= 10 else np.nan
        m_mut = np.mean(mv[ok_mut]) if ok_mut.sum() >= 10 else np.nan
        m_sd_wt  = np.std(mv[ok_wt], ddof=1)  if ok_wt.sum() >= 10 else np.nan
        m_sd_mut = np.std(mv[ok_mut], ddof=1) if ok_mut.sum() >= 10 else np.nan
        e_wt  = np.mean(ev[ok_wt])  if ok_wt.sum() >= 10 else np.nan
        e_mut = np.mean(ev[ok_mut]) if ok_mut.sum() >= 10 else np.nan
        rho_wt  = stats.spearmanr(mv[ok_wt], ev[ok_wt]).statistic   if (ok_wt.sum() >= 15 and np.std(mv[ok_wt]) > 1e-4 and np.std(ev[ok_wt]) > 1e-4) else np.nan
        rho_mut = stats.spearmanr(mv[ok_mut], ev[ok_mut]).statistic if (ok_mut.sum() >= 15 and np.std(mv[ok_mut]) > 1e-4 and np.std(ev[ok_mut]) > 1e-4) else np.nan

        rows.append({
            "gene": g, "compartment": comp_name, "n_cells_cov": int(ok.sum()),
            "sc_meth_mean": m_mean, "sc_meth_sd": m_sd, "sc_expr_mean": e_mean, "sc_expr_sd": e_sd,
            "sc_rho_all": rho_all, "sc_p_all": p_all,
            "n_wt": int(ok_wt.sum()), "n_mut": int(ok_mut.sum()),
            "meth_WT": m_wt, "meth_DNMT3A_Mut": m_mut, "dMeth_Mut_vs_WT": m_mut - m_wt,
            "meth_sd_WT": m_sd_wt, "meth_sd_Mut": m_sd_mut,
            "expr_WT": e_wt, "expr_DNMT3A_Mut": e_mut, "dExpr_Mut_vs_WT": e_mut - e_wt,
            "sc_rho_WT": rho_wt, "sc_rho_Mut": rho_mut, "dRho_Mut_vs_WT": rho_mut - rho_wt
        })

sc_res = pd.DataFrame(rows).merge(panel, on="gene", how="left")
sc_res.to_csv(os.path.join(OUT_DIR, "GSE158067_joint_scDNAm_scRNA_gene_summary.tsv"), sep="\t", index=False)

# Also compute HSPC_State x Genotype pseudobulk & single-cell trajectories for Aim 3!
st_rows = []
for comp_name, M_df in [("Promoter_TSS", P_mat), ("Gene_Body", B_mat)]:
    M_arr = M_df.values
    E_arr = E_mat.values
    for geno in ["Normal_WT", "DNMT3A_R882_Mut"]:
        for st in ["HSC_MPP", "LMPP_Lymph", "GMP_Myeloid", "EMP_MEP"]:
            mask = ((cell_meta["Genotype_Consensus"] == geno) & (cell_meta["HSPC_State"] == st)).values
            if mask.sum() < 15: continue
            m_sub = M_arr[:, mask]; e_sub = E_arr[:, mask]
            cnt_cov = np.sum(np.isfinite(m_sub), axis=1)
            m_mu = np.nanmean(m_sub, axis=1)
            m_sd = np.nanstd(m_sub, axis=1)
            e_mu = np.nanmean(e_sub, axis=1)
            for i, g in enumerate(gene_list):
                if cnt_cov[i] >= 5:
                    st_rows.append({
                        "compartment": comp_name, "genotype": geno, "HSPC_State": st,
                        "n_cells_state": int(mask.sum()), "n_cells_cov": int(cnt_cov[i]),
                        "gene": g, "mean_meth": m_mu[i], "sd_meth": m_sd[i], "mean_expr": e_mu[i]
                    })
st_df = pd.DataFrame(st_rows).merge(panel[["gene", "group", "coupling_class"]], on="gene", how="left")
st_df.to_csv(os.path.join(OUT_DIR, "GSE158067_HSPC_hierarchy_WT_vs_DNMT3A_trajectories.tsv.gz"), sep="\t", index=False)

print("\n================ GSE158067 TRUE JOINT SINGLE-CELL SUMMARY ================", flush=True)
for comp in ["Promoter_TSS", "Gene_Body"]:
    sub = sc_res[(sc_res["compartment"] == comp) & (sc_res["group"].isin(["Core_Adverse", "Core_Favorable", "Matched_Background"]))]
    print(f"\n--- {comp} ---", flush=True)
    print(sub.groupby("group")[["sc_meth_mean", "sc_meth_sd", "sc_rho_all", "dMeth_Mut_vs_WT", "dExpr_Mut_vs_WT", "sc_rho_WT", "sc_rho_Mut"]].median().round(4))
    adv = sub[sub["group"] == "Core_Adverse"]["sc_meth_sd"].dropna()
    fav = sub[sub["group"] == "Core_Favorable"]["sc_meth_sd"].dropna()
    bg  = sub[sub["group"] == "Matched_Background"]["sc_meth_sd"].dropna()
    print(f"  Single-cell Meth SD Wilcoxon: Adv vs BG p={stats.mannwhitneyu(adv, bg).pvalue:.2e} | Adv vs Fav p={stats.mannwhitneyu(adv, fav).pvalue:.2e}")
    # Cross-gene coupling across HSPC states in WT vs DNMT3A R882H!
    adv_m = sub[sub["group"] == "Core_Adverse"]["dMeth_Mut_vs_WT"].dropna()
    bg_m  = sub[sub["group"] == "Matched_Background"]["dMeth_Mut_vs_WT"].dropna()
    print(f"  DNMT3A R882H dMeth Wilcoxon (Adv vs BG): p={stats.mannwhitneyu(adv_m, bg_m).pvalue:.2e}")

print("\n--- Across-Gene Methylation-Expression Coupling Inside Each HSPC State (WT vs DNMT3A Mut, Core Prognostic Promoter_TSS) ---")
st_core = st_df[(st_df["compartment"] == "Promoter_TSS") & (st_df["group"].isin(["Core_Adverse", "Core_Favorable"]))]
for (geno, st), grp in st_core.groupby(["genotype", "HSPC_State"]):
    ok = grp[["mean_meth", "mean_expr"]].dropna()
    r = stats.spearmanr(ok["mean_meth"], ok["mean_expr"])
    print(f"  {geno:16s} | {st:12s} | n_genes={len(ok):3d} | med_meth={ok['mean_meth'].median():.3f} | across-gene rho={r.statistic:+.3f} (p={r.pvalue:.2e})")

print("\nDONE GSE158067 Joint Single-Cell DNAm + scRNA Analysis!", flush=True)
