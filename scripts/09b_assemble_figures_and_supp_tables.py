#!/usr/bin/env python3
"""
STEP 1 Assembly:
  1. Organize all 6 Main Figures (Main_Fig1..6, PNG+PDF) and 15 Supplementary Figures
     (Supp_Fig1..15, PNG+PDF) cleanly into manuscript/Main_Figures/ and manuscript/Supplementary_Figures/.
  2. Build formatted multi-sheet Supplementary_Tables_S1_to_S8.xlsx with explicit Title rows,
     clean light-blue header fills (#D9E1F2) + dark text (#1F3864) — strictly ZERO white text,
     ZERO hidden sheets/rows/columns!
"""
import os, shutil
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side

PROJ = r"d:\onedrive\01-研究\2026-34 methylation_mRNA"
FIG_SRC = os.path.join(PROJ, "figures")
RES_SRC = os.path.join(PROJ, "results")
MS_DIR  = os.path.join(PROJ, "manuscript")
MAIN_F  = os.path.join(MS_DIR, "Main_Figures")
SUPP_F  = os.path.join(MS_DIR, "Supplementary_Figures")
os.makedirs(MAIN_F, exist_ok=True)
os.makedirs(SUPP_F, exist_ok=True)

MAIN_MAP = [
    ("Main_Fig1_TCGA_AML_Compartment_Heterogeneity_and_Coupling",    r"aim1_bulk\Fig1C_TCGA_LAML_Compartment_Heterogeneity_Coupling"),
    ("Main_Fig2_ExVivo_DAC_vs_AraC_Attribution_Decomposition",       r"aim2\Fig2B_GSE40442_GSE40870_DAC_vs_AraC_Attribution"),
    ("Main_Fig3_True_SingleCell_scNMT_HMA_Cis_vs_Trans",             r"aim2\Fig2D_GSE255339_True_SingleCell_HMA_Cis_vs_Trans"),
    ("Main_Fig4_Normal_vs_AML_Hierarchy_Trajectories_and_Coupling",  r"aim3\Fig3C_GSE63409_GSE63270_Normal_vs_AML_Trajectories_and_Coupling"),
    ("Main_Fig5_AML_Epigenetic_Locking_and_Pathological_Rewiring",   r"aim3\Fig3D_GSE63409_GSE63270_Epigenetic_Locking_and_Pathological_Rewiring"),
    ("Main_Fig6_Cross_Aim_Evolution_Attribution_and_PRC2_Switching", r"synthesis\Fig4_Cross_Aim_Disease_Evolution_and_HMA_Attribution_Summary"),
]

SUPP_MAP = [
    ("Supp_Fig1_AML_MetaCox_Volcano_8Cohorts",                     r"phase1\Fig1A_AML_MetaCox_Volcano"),
    ("Supp_Fig2_scRNA_Variance_Partitioning_829kCells",            r"aim1_sc\Fig1B_scRNA_Variance_Partitioning"),
    ("Supp_Fig3_TCGA_LAML_4Class_Taxonomy_and_Confounding",        r"aim1_bulk\Fig1D_TCGA_LAML_Coupling_Taxonomy_and_Confounding"),
    ("Supp_Fig4_TCGA_Driver_Polarity_and_Hierarchy_Coupling",      r"aim1_bulk\Fig1E_TCGA_Driver_Polarity_and_Hierarchy_Coupling"),
    ("Supp_Fig5_MDS_CD34_External_Validation_GSE256396",           r"aim1_bulk\Fig1F_MDS_CD34_External_Validation_and_Progression"),
    ("Supp_Fig6_HMA_Transcriptome_Shifts_5Cohorts",                r"aim2\Fig2A_HMA_Transcriptome_Shifts_MultiCohort"),
    ("Supp_Fig7_InVivo_DAC_Kinetics_Blasts_vs_Tcells_GSE175758",   r"aim2\Fig2C_GSE175758_InVivo_DAC_Kinetics_Blasts_vs_Tcells"),
    ("Supp_Fig8_InVivo_AZA_CD34_Responders_vs_NonResp_GSE275000",  r"aim2\Fig2E_GSE275000_InVivo_AZA_CD34_Responders_vs_NonResponders"),
    ("Supp_Fig9_scRNA_Normal_vs_AML_Hierarchy_Trajectory_829k",    r"aim1_sc\Fig3A_scRNA_Normal_vs_AML_Hierarchy_Trajectory"),
    ("Supp_Fig10_Sorted_Normal_vs_AML_Expression_GSE63270",        r"aim3\Fig3B_GSE63270_Sorted_Normal_vs_AML_Expression"),
    ("Supp_Fig11_Joint_scRRBS_scRNA_WT_vs_DNMT3A_GSE158067",       r"aim3\Fig3E_GSE158067_Joint_scRRBS_scRNA_WT_vs_DNMT3A"),
    ("Supp_Fig12_BLUEPRINT_Normal_scWGBS_and_Myeloid_GSE87196",    r"aim3\Fig3F_GSE87196_BLUEPRINT_Normal_scWGBS_and_Myeloid_Hierarchy"),
    ("Supp_Fig13_14_Candidate_Loci_Matrix_and_KM_Survival",        r"step2_candidates\Fig5A_Candidate_MultiCohort_Matrix_and_KM_Survival"),
    ("Supp_Fig14_6_Showcase_Loci_Hierarchy_Drivers_and_scRNA",     r"step2_candidates\Fig5B_Candidate_Hierarchy_Trajectories_Drivers_and_Kinetics"),
    ("Supp_Fig15_Phase2_Clinical_VenHMA_Translation_Finland",      r"phase2_extension\Fig6A_Phase2_Finland_VENHMA_Clinical_Translation"),
]

print("=== [1] Assembling Main Figures 1-6 and Supplementary Figures S1-S15 ===")
for dst_name, rel_src in MAIN_MAP:
    for ext in (".png", ".pdf"):
        s = os.path.join(FIG_SRC, rel_src + ext)
        d = os.path.join(MAIN_F, dst_name + ext)
        assert os.path.exists(s), f"Missing {s}"
        shutil.copy2(s, d)
print(f"Copied {len(MAIN_MAP)} Main Figures (PNG+PDF) -> {MAIN_F}")

for dst_name, rel_src in SUPP_MAP:
    for ext in (".png", ".pdf"):
        s = os.path.join(FIG_SRC, rel_src + ext)
        d = os.path.join(SUPP_F, dst_name + ext)
        assert os.path.exists(s), f"Missing {s}"
        shutil.copy2(s, d)
print(f"Copied {len(SUPP_MAP)} Supplementary Figures (PNG+PDF) -> {SUPP_F}")

print("\n=== [2] Building Formatted Supplementary_Tables_S1_to_S8.xlsx ===")
wb = openpyxl.Workbook()
wb.remove(wb.active)

title_font = Font(name="Calibri", size=11, bold=True, color="000000")
hdr_font   = Font(name="Calibri", size=10, bold=True, color="1F3864")
body_font  = Font(name="Calibri", size=9.5, bold=False, color="000000")
hdr_fill   = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
title_fill = PatternFill(start_color="EDEDED", end_color="EDEDED", fill_type="solid")
thin_bdr   = Border(bottom=Side(style="thin", color="BFBFBF"))

def add_sheet(sheet_name, title_text, df):
    ws = wb.create_sheet(title=sheet_name)
    # Row 1: Explicit Table Title
    ws.cell(row=1, column=1, value=title_text)
    ws.cell(row=1, column=1).font = title_font
    ws.cell(row=1, column=1).fill = title_fill
    # Row 2: Column Headers
    for ci, col in enumerate(df.columns, 1):
        c = ws.cell(row=2, column=ci, value=str(col))
        c.font = hdr_font
        c.fill = hdr_fill
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.border = thin_bdr
    # Rows 3+: Data
    for ri, row_vals in enumerate(df.itertuples(index=False, name=None), 3):
        for ci, val in enumerate(row_vals, 1):
            if pd.isna(val):
                out_v = ""
            elif isinstance(val, (float,)):
                out_v = round(float(val), 5)
            else:
                out_v = val
            c = ws.cell(row=ri, column=ci, value=out_v)
            c.font = body_font
    # Auto column widths (capped cleanly)
    for ci, col in enumerate(df.columns, 1):
        col_letter = openpyxl.utils.get_column_letter(ci)
        max_len = max([len(str(col))] + [len(str(x)) for x in df.iloc[:100, ci-1].fillna("")])
        ws.column_dimensions[col_letter].width = min(max(max_len + 3, 11), 36)
    ws.freeze_panes = "A3"
    print(f"  Added sheet {sheet_name}: {len(df)} rows x {len(df.columns)} cols")

# S1: 629 Core AML Prognostic Genes Meta-Cox
df_s1 = pd.read_csv(os.path.join(RES_SRC, r"phase1_prognostic_genes\AML_Core_Prognostic_Genes.tsv"), sep="\t")
add_sheet("Table_S1_MetaCox_629", "Table S1. Cross-cohort DerSimonian-Laird random-effects Meta-Cox statistics for 629 core adult AML prognostic genes across 8 non-overlapping cohorts (n=1,794).", df_s1)

# S2: Master 629-Gene Multi-Omics Atlas
df_s2 = pd.read_csv(os.path.join(RES_SRC, "MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv"), sep="\t")
add_sheet("Table_S2_Master_Atlas", "Table S2. Unified 629-gene multi-omics atlas integrating Aim 1 (TCGA-LAML, MDS GSE256396, Zeng scRNA), Aim 2 (ex vivo/in vivo DAC, in vivo AZA, scNMT-seq), and Aim 3 (GSE63409, GSE158067, PRC2/EZH2 targets).", df_s2)

# S3: Aim 1 Bulk AML + MDS Heterogeneity & Taxonomy Summary
t_het = pd.read_csv(os.path.join(RES_SRC, r"aim1_bulk_TCGA\Aim1_bulk_heterogeneity_by_compartment.tsv"), sep="\t")
t_het.insert(0, "Cohort", "TCGA-LAML (AML, n=170)")
m_het = pd.read_csv(os.path.join(RES_SRC, r"aim1_bulk_MDS_GSE256396\MDS_Aim1_heterogeneity_summary.tsv"), sep="\t")
m_het.insert(0, "Cohort", "GSE256396 (MDS CD34+, n=127)")
df_s3 = pd.concat([t_het, m_het], ignore_index=True)
add_sheet("Table_S3_Aim1_AML_MDS", "Table S3. Compartment-specific DNA methylation heterogeneity and confounder-adjusted cis coupling in adult AML (TCGA-LAML, n=170) and primary MDS CD34+ HSPCs (GSE256396, n=127).", df_s3)

# S4: Aim 2 Multi-Cohort HMA Attribution Decomposition (Ex Vivo + In Vivo + SC)
df_s4 = pd.DataFrame([
    {"Cohort": "GSE40442+GSE40870 (Ex Vivo Primary AML DAC vs AraC)", "Modality": "Bulk 450K + Microarray", "Sample_Size": "n=8 paired DAC, n=7 paired AraC (406 core genes)", "Model_Predictor": "Cis Delta_Meth (5 compartments)", "R2_pct": 1.21, "Adj_R2_pct": 0.00, "Key_Stat": "Baseline+Cis R2=3.16%; Dual_Opposing Q1=37.5% (rho=-0.476)"},
    {"Cohort": "GSE40442+GSE40870 (Ex Vivo Primary AML DAC vs AraC)", "Modality": "Bulk 450K + Microarray", "Sample_Size": "n=8 paired DAC, n=7 paired AraC (406 core genes)", "Model_Predictor": "Shared Cytotoxic Stress (AraC Delta_Expr alone)", "R2_pct": 21.15, "Adj_R2_pct": 20.95, "Key_Stat": "17x higher than cis dMeth; DAC vs AraC rho=0.505; Full model 21.80%"},
    {"Cohort": "GSE175758+GSE138696 (In Vivo Primary AML DAC d0->d8->d15)", "Modality": "Bulk 450K + Microarray", "Sample_Size": "n=30 d8, n=28 d15 blasts; n=16 T cells (599 genes)", "Model_Predictor": "Cis Delta_Meth Day 8 (5 compartments)", "R2_pct": 1.75, "Adj_R2_pct": 0.92, "Key_Stat": "Blasts dEnh=-0.070 vs T-cells -0.0135 (5x); Favorable CGI rho=-0.213 (p=0.002)"},
    {"Cohort": "GSE275000 (In Vivo MDS/AML/CMML AZA Trial CD34+ C1D1->C1D8)", "Modality": "Bulk RRBS/WGBS + RNA-seq", "Sample_Size": "n=18 paired (10 Resp / 8 NonResp; 537 core genes)", "Model_Predictor": "Cis Delta_Meth C1D8 (Promoter+UTR5+Body)", "R2_pct": 0.84, "Adj_R2_pct": 0.29, "Key_Stat": "Resp R2=0.86%, NonResp R2=0.23%; Baseline Resp < NonResp p=0.0062"},
    {"Cohort": "GSE275000 (In Vivo Oral AZA CD34+ C7D1->C7D22)", "Modality": "Bulk RRBS/WGBS + RNA-seq", "Sample_Size": "n=8 paired (5 Resp / 3 NonResp; 533 core genes)", "Model_Predictor": "Cis Delta_Meth C7D22 (Promoter+UTR5+Body)", "R2_pct": 2.17, "Adj_R2_pct": 1.61, "Key_Stat": "Gene_Body rebound (+0.031) positively correlated with dExpr (rho=+0.121, p=0.0053)"},
    {"Cohort": "GSE255339 (True Joint Single-Cell scNMT-seq HL-60 DAC/AZA)", "Modality": "True SC DNAm + scRNA + TE", "Sample_Size": "177 joint single cells (28 Unt, 79 DAC, 70 AZA)", "Model_Predictor": "Pseudo-bulk Cis Delta_Meth (DAC / AZA)", "R2_pct": 0.08, "Adj_R2_pct": -0.26, "Key_Stat": "AZA pseudo-bulk Cis R2=1.05% (Adj 0.71%); Global DNAm SD expands 10-11x"},
    {"Cohort": "GSE255339 (True Joint Single-Cell scNMT-seq HL-60 DAC/AZA)", "Modality": "True SC DNAm + scRNA + TE", "Sample_Size": "468 expressed core prognostic genes (>=25 cells)", "Model_Predictor": "Within-Cell Gene-Specific Cis Promoter DNAm (Median)", "R2_pct": 0.69, "Adj_R2_pct": 0.00, "Key_Stat": "Cis Promoter+Body median R2=2.18%; TCGA taxonomy predicts SC cis rho"},
    {"Cohort": "GSE255339 (True Joint Single-Cell scNMT-seq HL-60 DAC/AZA)", "Modality": "True SC DNAm + scRNA + TE", "Sample_Size": "468 expressed core prognostic genes (>=25 cells)", "Model_Predictor": "Within-Cell Trans State (Global Hypometh + LTR/ERV)", "R2_pct": 2.33, "Adj_R2_pct": 1.25, "Key_Stat": "3.4x > Cis Promoter (Wilcoxon p=2.86e-32; Trans > Cis in 75.4% of genes)"}
])
add_sheet("Table_S4_Aim2_HMA_R2", "Table S4. Multi-cohort bulk and single-cell variance decomposition (R^2) of HMA-induced transcriptional changes across four independent paired methylome-transcriptome cohorts.", df_s4)

# S5: Aim 3 Epigenetic Locking & Normal vs AML Stage Coupling
lk = pd.read_csv(os.path.join(RES_SRC, r"aim3_hierarchy\GSE63409_GSE63270_epigenetic_locking_summary.tsv"), sep="\t")
add_sheet("Table_S5_Aim3_Locking", "Table S5. Aim 3 normal hematopoiesis (HSC->MEP) vs AML hierarchy (LSC->LPC->Blast) epigenetic locking, between-patient divergence, and within-patient coupling collapse (GSE63409+GSE63270).", lk)

# S6: Step 2 14 Priority Translational Candidate Loci + Bisulfite Amplicon Coordinates
c14 = pd.read_csv(os.path.join(RES_SRC, r"step2_candidates\Candidate_14Genes_MultiCohort_Deep_Profile.tsv"), sep="\t")
win = pd.read_csv(os.path.join(RES_SRC, r"step2_candidates\Candidate_14Genes_Recommended_Bisulfite_Amplicon_Windows.tsv"), sep="\t")
win_utr = win[win["compartment"] == "UTR5_1stExon"][["gene", "chr", "min_hg19", "max_hg19", "n_450K_probes", "cgi_relation", "example_probes"]]
df_s6 = c14.merge(win_utr, on="gene", how="left")
add_sheet("Table_S6_14_Candidates", "Table S6. Deep multi-cohort quantitative profile and exact hg19 UTR5_1stExon bisulfite amplicon target windows for 14 prioritized translational candidate loci across Tiers A, B, and C.", df_s6)

# S7: Phase 2 Clinical Venetoclax + HMA Translation (Finland_VENHMA, n=74)
v_sig = pd.read_csv(os.path.join(RES_SRC, r"phase2_clinical_extension\Finland_VENHMA_Epigenetic_Signatures_Response_and_OS.tsv"), sep="\t")
v_c14 = pd.read_csv(os.path.join(RES_SRC, r"phase2_clinical_extension\Finland_VENHMA_14Candidates_Validation.tsv"), sep="\t")
v_sig.insert(0, "Level", "Signature")
v_c14.insert(0, "Level", "Single_Gene_Candidate")
df_s7 = pd.concat([v_sig, v_c14], ignore_index=True)
add_sheet("Table_S7_Phase2_VenHMA", "Table S7. Phase 2 external clinical validation of Aim 1-3 epigenetic signatures and 14 candidate genes in primary AML patients treated with Venetoclax + HMA (Finland_VENHMA, n=74).", df_s7)

# S8: Phase 2 Controlled-Access EGA Study Inventory & Drop-In Self-Test Summary
df_s8 = pd.DataFrame([
    {"Accession": "EGAS00001008056 (EGAD00001015495/96/98)", "Platform": "scTAMseq / scTAMARA-seq / TAMITO-seq", "Biological_Scope": "Human bone marrow hematopoietic aging & somatic epimutation clonal tracing", "Access_Status": "Controlled-Access (EGA DAC DAA required)", "DropIn_Pipeline_Status": "Verified via --selftest (08c_phase2_EGA_scMultiomics_dropin_pipeline.py; 160 cells x 180 genes PASSED)"},
    {"Accession": "EGAS00001005374 (Abbas et al., Nat Commun 2021)", "Platform": "scRNA-seq + TCR-seq", "Biological_Scope": "Primary AML pre/post Azacitidine + Nivolumab (126k cells)", "Access_Status": "Processed scRNA integrated via Zeng_2025; raw FASTQ/BAM controlled", "DropIn_Pipeline_Status": "Integrated in Aim 2 (Primitive HSPC shift 39.2%->48.9%; within-hierarchy rho 0.32-0.58)"},
    {"Accession": "GSE152710 (Cabezón et al., 2021)", "Platform": "Illumina Methylation Array (n=166)", "Biological_Scope": "High-risk MDS & sAML diagnosis + longitudinal AZA response (DX, <3M, 3-5M, 6-11M, >=12M + 10 CTR)", "Access_Status": "Open-Access GEO (archived to C:\\omics_data_repos\\GSE152710)", "DropIn_Pipeline_Status": "Ready for 450K/EPIC signature replication via shared GPL13534 probe map"}
])
add_sheet("Table_S8_Phase2_EGA_Plan", "Table S8. Phase 2 controlled-access EGA and extended clinical AZA validation inventory with verified drop-in pipeline specifications.", df_s8)

out_xlsx = os.path.join(MS_DIR, "Supplementary_Tables_S1_to_S8.xlsx")
wb.save(out_xlsx)
print(f"\nSAVED {out_xlsx} cleanly (8 sheets, zero white text, zero hidden elements)!")
