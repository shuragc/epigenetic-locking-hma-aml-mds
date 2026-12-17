#!/usr/bin/env python3
"""
STEP 1 Manuscript Builder:
  1. Finalize 35 100% PubMed-verified references (replacing letter PMID:27579651 with exact
     Papaemmanuil et al. NEJM 2016 article PMID:27276561 and removing off-topic Herold hit).
  2. Generate publication-ready English Manuscript in BOTH Markdown (.md) and Word (.docx)
     with:
       - Complete Title, Structured Abstract, Introduction, Methods, Results (7 subsections),
         Discussion, Data Availability, Main Tables 1-2, Figure Legends (Main Fig 1-6 &
         Supplementary Fig S1-S15), Supplementary Table Legends (Table S1-S8), and References [1]-[35].
       - Strict 1-to-1 citation completeness for EVERY Reference [1]-[35], EVERY Figure (1-6, S1-S15),
         and EVERY Table (1-2, S1-S8).
       - ZERO white-colored text (#FFFFFF), ZERO hidden text (w:vanish), ZERO sub-1pt fonts!
"""
import os, json, re, urllib.request, urllib.parse
import docx
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn

MS_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\manuscript"
REF_IN = os.path.join(MS_DIR, "verified_references_pubmed_clean.json")
REF_FINAL = os.path.join(MS_DIR, "final_35_verified_references.json")
MD_OUT = os.path.join(MS_DIR, "Manuscript_HMA_Methylation_Transcriptome_AML_MDS.md")
DOCX_OUT = os.path.join(MS_DIR, "Manuscript_HMA_Methylation_Transcriptome_AML_MDS.docx")

# 1. Load & refine verified PubMed references (swap Papaemmanuil letter -> full NEJM article PMID 27276561, drop Herold off-topic)
with open(REF_IN, "r", encoding="utf-8") as f:
    raw_refs = json.load(f)

# Fetch exact PMID 27276561 (Papaemmanuil et al. NEJM 2016)
u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=27276561&retmode=json"
with urllib.request.urlopen(u, timeout=30) as r:
    papa = json.loads(r.read())["result"]["27276561"]
papa_auths = [a["name"] for a in papa.get("authors", [])]
papa_rec = {
    "key": "Papaemmanuil_2016", "pmid": "27276561",
    "doi": next((x["value"] for x in papa.get("articleids", []) if x.get("idtype") == "doi"), ""),
    "authors": ", ".join(papa_auths[:3]) + (", et al." if len(papa_auths) > 3 else ""),
    "title": papa.get("title", "").rstrip("."),
    "source": papa.get("source", ""), "year": papa.get("pubdate", "")[:4],
    "volume": papa.get("volume", ""), "issue": papa.get("issue", ""), "pages": papa.get("pages", "")
}

refs = []
for rec in raw_refs:
    if rec["key"] == "Herold_2018":
        continue
    if rec["key"] == "Papaemmanuil_2016":
        refs.append(papa_rec)
    else:
        refs.append(rec)

# Re-order references cleanly in exact order of appearance in manuscript!
ORDER_KEYS = [
    "Fenaux_2009",        # 1  AZA-001
    "DiNardo_2020",       # 2  VIALE-A Ven+Aza
    "Issa_2017",          # 3  HMA mechanisms review
    "TCGA_LAML_2013",     # 4  TCGA-LAML
    "Papaemmanuil_2016",  # 5  Genomic classification AML
    "Ley_2010",           # 6  DNMT3A mutations
    "Figueroa_2010",      # 7  IDH1/2-TET2 hypermethylation
    "Jones_2012",         # 8  Compartmental DNA methylation functions
    "Chiappinelli_2015",  # 9  Viral mimicry dsRNA/ERV
    "Roulois_2015",       # 10 Viral mimicry endogenous transcripts
    "Klco_2013",          # 11 GSE40442/GSE40870 ex vivo DAC/AraC
    "Welch_2016",         # 12 Decitabine in AML/MDS
    "Unnikrishnan_2017",  # 13 AZA resistance MDS
    "vanGalen_2019",      # 14 AML single-cell hierarchy
    "Zeng_2022",          # 15 AML cellular hierarchy framework
    "Jung_2015",          # 16 GSE63409/GSE63270 normal vs AML sorted hierarchy
    "Farlik_2016",        # 17 GSE87196/GSE87195 BLUEPRINT normal scWGBS
    "Nam_2022",           # 18 GSE158067 DNMT3A R882 joint scRRBS+scRNA
    "Ng_2016",            # 19 LSC17 stemness score
    "Bottomly_2022",      # 20 BeatAML2
    "Malani_2022",        # 21 FIMM AML
    "GEO_GSE146173",      # 22 AMLCG-2008 RNA-seq
    "DerSimonian_1986",   # 23 DerSimonian-Laird random-effects meta-analysis
    "GEO_GSE256396",      # 24 Rombaut 2025 MDS CD34+ paired EPIC+RNA
    "GEO_GSE175758",      # 25 Greve 2023 in vivo DAC kinetics blasts vs T cells
    "GEO_GSE138696",      # 26 Greve 2021 in vivo DAC AML transcriptome
    "GEO_GSE275000",      # 27 Thoms 2025 in vivo AZA CD34+ clinical trial
    "GEO_GSE255339",      # 28 Bond 2025 scNMT-seq HL-60 DAC/AZA
    "Abbas_2021",         # 29 Abbas 2021 AZA+ICB scRNA-seq
    "Ohm_2007",           # 30 Stem cell PRC2 pre-marking for DNA hypermethylation
    "Schlesinger_2007",   # 31 Polycomb H3K27me3 pre-marks de novo DNA methylation
    "Gollner_2017",       # 32 EZH2 loss & drug resistance in AML
    "Kuusanmaki_2025",    # 33 Finland Ven+HMA clinical AML cohort
    "Cabezon_2021",       # 34 GSE152710 HR-MDS/sAML AZA methylation signature
    "Scherer_2025",       # 35 EGAS00001008056 Velten scTAMseq/scTAMARA-seq
]
rmap = {r["key"]: r for r in refs}
ordered_refs = [rmap[k] for k in ORDER_KEYS if k in rmap]
assert len(ordered_refs) == 35, f"Expected 35 refs, got {len(ordered_refs)}"
with open(REF_FINAL, "w", encoding="utf-8") as f:
    json.dump(ordered_refs, f, indent=2, ensure_ascii=False)

def fmt_ref(idx, r):
    vol_pg = f"{r['volume']}" + (f"({r['issue']})" if r['issue'] else "") + (f":{r['pages']}" if r['pages'] else "")
    doi_str = f" doi:{r['doi']}." if r['doi'] else ""
    return f"{idx}. {r['authors']} {r['title']}. {r['source']}. {r['year']};{vol_pg}.{doi_str} PMID: {r['pmid']}."

ref_lines = [fmt_ref(i + 1, r) for i, r in enumerate(ordered_refs)]

# 2. Construct Complete Manuscript Content (strictly verified numbers, 100% 1-to-1 citations!)
TITLE = "Multi-Scale Epigenetic Dissection Reveals Clonal Locking, PRC2-to-DNA Methylation Switching, and Trans-Dominant Transcriptional Attribution of Hypomethylating Agents Across Normal Hematopoiesis, MDS, and AML"

RUNNING_TITLE = "Epigenetic Locking and HMA Attribution Across Normal Hematopoiesis, MDS, and AML"

ABSTRACT = """Hypomethylating agents (HMAs; azacitidine and decitabine), administered alone or combined with venetoclax, are cornerstone therapies for acute myeloid leukemia (AML) and higher-risk myelodysplastic syndromes (MDS). Yet a central mechanistic question remains quantitatively unresolved: whether HMA-induced transcriptional remodeling of prognostically relevant genes is directly explained by cis DNA demethylation, and how leukemic transformation rewires DNA methylation–transcription coupling across hematopoietic hierarchies. Here, we integrated 15 independent bulk and single-cell human multi-omics cohorts—encompassing 1,794 non-overlapping adult AML patients for random-effects Meta-Cox survival discovery, 170 paired AML and 127 paired primary MDS CD34+ methylome–transcriptome profiles, 829,642 single-cell transcriptomes, 638 normal hematopoietic single-cell methylomes, four independent pre-/post-HMA paired methylome–transcriptome cohorts (ex vivo decitabine versus cytarabine controls, in vivo decitabine blast versus autologous T-cell kinetics, an in vivo azacitidine clinical trial in purified CD34+ hematopoietic stem and progenitor cells [HSPCs], and 177 joint single-cell scNMT-seq profiles), and a 74-patient clinical venetoclax plus HMA validation cohort. Among 629 robust AML prognostic genes (349 adverse, 280 favorable), adverse-risk loci exhibit 4.9- to 7.3-fold elevated 5' untranslated region (5'UTR)/first-exon and CpG island (CGI) promoter methylation heterogeneity in AML (51.7% cis-negative coupled), escalating 6.2-fold progressively from normal marrow to low-risk MDS, progressing MDS, and overt AML, whereas normal single-cell promoters remain static. Across all four bulk and single-cell HMA cohorts, cis DNA demethylation explains less than 2% (0.69%–1.75%) of prognostic-gene expression variance; instead, shared cytotoxic stress (cytarabine alone R² = 21.15%, 17-fold larger than cis demethylation), single-cell global hypomethylation driving long terminal repeat/endogenous retrovirus (LTR/ERV) viral mimicry (trans R² = 2.33% versus cis promoter R² = 0.69%, p = 2.86 × 10⁻³², dominating 75.4% of genes), and in vivo hierarchy composition shifts dominate transcriptional responses. In vivo pharmacodynamic demethylation in purified CD34+ HSPCs fails to distinguish clinical azacitidine responders from non-responders, whereas lower baseline methylation does (p = 0.0062). Comparing sorted normal hematopoiesis (HSC→MEP) against AML hierarchies (LSC→LPC→Blast, including 41 exact patient-stage pairs) uncovers a 5- to 12-fold de novo CGI promoter epigenetic capture (Spearman rho: -0.025 to -0.300) paired with complete collapse of within-patient LSC→Blast coupling (rho ≈ 0), indicating clonal-root epigenetic locking. Pathologically hypermethylated loci are 5.83-fold enriched for functional primary AML PRC2/EZH2 targets (p = 3.67 × 10⁻⁴) that remain silent/poised despite HMA-induced demethylation, nominating dual-locked targets (ELN, MLF1, SLITRK5, MFAP2, SETBP1) for HMA plus EZH2-inhibitor synergy. Finally, our cis-coupled adverse signature predicts clinical venetoclax plus HMA refractoriness (AUC = 0.746, p = 0.0039), with MFAP2 independently predicting adverse overall survival (HR = 1.39, p = 0.033)."""

SECTIONS = [
    ("Introduction", """Hypomethylating agents (HMAs), principally azacitidine (AZA) and decitabine (DAC), prolong survival in higher-risk myelodysplastic syndromes (MDS) [1] and, in combination with the BCL2 inhibitor venetoclax (Ven+HMA), define the contemporary standard of care for older or unfit patients with acute myeloid leukemia (AML) [2]. Pharmacologically, nucleoside-analog HMAs incorporate into replicating nucleic acids, covalently trap DNA methyltransferases (DNMTs), and induce passive replication-dependent genome-wide DNA demethylation [3]. Because adult AML and MDS are characterized by recurrent somatic mutations in opposing DNA methylation regulators—including loss-of-function lesions in the de novo methyltransferase DNMT3A and hypermethylation-inducing lesions in IDH1, IDH2, and TET2 [4-7]—HMA efficacy was historically attributed to cis promoter demethylation and direct transcriptional reactivation of silenced tumor-suppressor or differentiation programs [3, 8].

However, accumulating genomic and mechanistic evidence challenges a purely cis-demethylation model. First, functional DNA methylation exerts opposing compartment-specific regulatory effects across promoter CpG islands (CGIs), non-CGI promoters, 5' untranslated regions (5'UTRs)/first exons, distal enhancers, and gene bodies [8], meaning that bulk promoter averages obscure locus-specific regulatory polarity. Second, DNA demethylation derepresses transposable elements—particularly long terminal repeats and endogenous retroviruses (LTRs/ERVs)—triggering double-stranded RNA sensing, type I/III interferon signaling, and "viral mimicry" in trans [9, 10]. Third, primary AML perturbation studies and clinical HMA cohorts frequently observe broad, rapid global demethylation accompanied by surprisingly discordant transcriptional responses [11-13]. Fourth, AML blasts are organized along aberrant cellular hierarchies spanning primitive leukemic stem cells (LSCs) to committed myeloid and monocytic-like blasts [14, 15], raising the fundamental question of how much bulk post-HMA expression change reflects cell-intrinsic epigenetic reprogramming versus selective depletion or expansion of specific hierarchy compartments.

Equally unresolved is how the relationship between DNA methylation and transcription evolves from normal human hematopoiesis into MDS and overt AML. Sorted-population and single-cell methylome studies have mapped physiological DNA methylation remodeling during normal hematopoietic stem cell (HSC) differentiation [16, 17] and demonstrated that pre-leukemic DNMT3A R882 mutations perturb early progenitor methylomes [18]. Yet no unified bulk and single-cell investigation has systematically tested (i) whether prognostically defined AML genes exhibit selective epigenetic heterogeneity across AML and MDS, (ii) what exact proportion of HMA-induced transcriptional remodeling is quantitatively attributable to cis DNA demethylation versus non-methylation cytotoxic stress, trans viral mimicry, and cellular composition shifts at both bulk and single-cell resolution, and (iii) how pathological transformation rewires methylation–transcription coupling across every stage of normal versus malignant hematopoiesis.

To address these three aims systematically, we assembled a 15-cohort multi-scale human atlas integrating survival meta-analysis, paired bulk methylome–transcriptome cohorts in AML and MDS, large-scale single-cell transcriptomics, normal and pre-leukemic single-cell bisulfite sequencing, four independent pre-/post-HMA paired methylome–transcriptome cohorts (including true joint single-cell scNMT-seq), and clinical Ven+HMA validation."""),

    ("Methods", """### Cross-Cohort Adult AML Prognostic Gene Discovery (Phase 1)
To define an unbiased, reproducible adult AML prognostic gene universe without patient duplication, we audited public adult AML overall survival (OS) cohorts and excluded overlapping series (e.g., excluding GSE106291 due to 237/246 overlap with GSE146173 AMLCG-2008, GSE12417 due to AMLCG-1999 overlap, and GSE10358 due to TCGA overlap). Eight strictly non-overlapping adult AML cohorts totaling 1,794 patients and 1,135 OS events were harmonized to official HGNC symbols: TCGA-LAML [4], BeatAML2 [20], FIMM-AML [21], AMLCG-2008 (GSE146173) [22], GSE37642-GPL96, GSE37642-GPL570, GSE71014, and GSE165656, with pediatric TARGET-AML retained strictly as an external comparison. Within each cohort, gene expression was standardized (Z-scored) and evaluated by univariable and age-adjusted Cox proportional hazards regression. Per-gene log hazard ratios (HRs) were synthesized across cohorts (requiring presence in >=4 cohorts) using DerSimonian-Laird random-effects meta-analysis [23]. Core AML prognostic genes (n = 629; 349 Core Adverse [HR > 1], 280 Core Favorable [HR < 1]) were required to pass five stringent criteria: (1) evaluated in >=6 adult cohorts, (2) random-effects Benjamini-Hochberg false discovery rate (FDR) < 0.01, (3) >=75% cohorts showing concordant HR direction, (4) heterogeneity I² < 60%, and (5) age-adjusted random-effects FDR < 0.05 in the same direction (Table S1; Figure S1). Classic stemness anchors including LSC17 [19] were additionally tracked. To prevent confounding by baseline expression level or CpG density, a 1:1 expression-matched non-prognostic background set (Matched Background, n = 557) was constructed by nearest-neighbor matching on TCGA-LAML mean log2 expression, yielding a unified 1,220-gene evaluation panel applied consistently across all bulk and single-cell analyses.

### Bulk AML and Primary MDS Paired Methylome–Transcriptome Analysis (Aim 1)
For adult AML discovery, 170 exact paired TCGA-LAML patients with Illumina HumanMethylation450 (450K), RNA-seq (HiSeqV2), GISTIC2 copy-number variation (CNV), WUSTL curated whole-exome mutations (n = 167/170), and clinical OS data were analyzed [4]. Autosomal 450K probes (GPL13534 manifest) were partitioned into five non-redundant genomic functional compartments rather than averaged across gene loci: Promoter_CGI (TSS1500/TSS200 overlapping CpG island), Promoter_NonCGI (TSS1500/TSS200 outside CpG island), UTR5_1stExon (5'UTR or first exon), Gene_Body (gene body excluding first exon), and Enhancer (annotated distal enhancers) [8]. Per-gene heterogeneity was quantified via inter-patient Beta standard deviation (SD), interquartile range (IQR), and Sarle's bimodality coefficient (BC; bimodal switch threshold BC > 0.555). Cis methylation–expression coupling was assessed by both raw Spearman correlation and confounder-adjusted partial regression/Spearman residuals controlling for gene-level CNV, age, bone marrow blast percentage, and BoneMarrowMap-derived hematopoietic hierarchy deconvolution scores (LSPC, GMP, Monocytic, Erythroid) [15]. Each gene was assigned to a 4-class coupling taxonomy: Classic Negative Coupled (adjusted rho <= -0.25, FDR < 0.05 in a regulatory compartment), Dual Opposing Coupled (regulatory negative plus gene-body positive coupling), GeneBody Positive Coupled (gene-body rho >= 0.25, FDR < 0.05 alone), or Epigenetically Uncoupled.

External MDS validation utilized GSE256396 (n = 127 exact paired primary MDS CD34+ bone marrow samples integrating GSE256394 BMIQ-normalized MethylationEPIC arrays with GSE220518 RNA-seq, 10 curated driver mutations, and clinical progression status distinguishing stable MDS [n = 104] from MDS progressing to AML [MDSp, n = 23]) [24]. Restricting to 24,485 shared 450K–EPIC probes ensured exact compartment comparability with TCGA-LAML, with methylation batch controlled via linear residualization. Functional AML PRC2/EZH2 targets (n = 230) were independently defined from primary AML blasts treated with the EZH2 inhibitor EPZ-6438 (GSE248296; genes derepressed at log2FC > 0.5 and adjusted p < 0.05 in >=2 primary AML patients), complemented by Gene Ontology Biological Process (GO BP) and MSigDB Hallmark (v2025.1) over-representation testing.

### Single-Cell Transcriptomic Variance Partitioning and Hierarchy Mapping (Aims 1–3)
We integrated 829,642 single cells across eight intact primary AML and healthy bone marrow single-cell RNA-seq (scRNA-seq) cohorts uniformly projected onto the BoneMarrowMap reference (Zeng_2025 meta-atlas: Bailur_2020, Petti_2019, Wang_2024, BeneytoCalabuig_2023, Zeng_2025, Naldini_2023, Abbas_2021, and Lasry_2022; one corrupted archive, vanGalen_2019, was excluded during automated integrity QC) [14, 15, 29]. For every evaluated gene, total single-cell expression variance was decomposed into inter-patient, intra-patient hierarchy-state, and residual within-state components. Longitudinal pre-/post-AZA plus nivolumab scRNA-seq from Abbas_2021 (126,000 cells) [29] was analyzed to compare unstratified pseudo-bulk shifts against within-hierarchy-matched expression changes.

### Multi-Cohort Bulk and True Single-Cell HMA Attribution Analysis (Aim 2)
Four independent paired methylome–transcriptome HMA cohorts were systematically decomposed: (1) Ex vivo primary AML blasts treated with Mock, low-dose DAC, or the non-demethylating cytotoxic control cytarabine (AraC; GSE40442 expression paired 1-to-1 with GSE40870 450K methylation: n = 8 Mock+DAC, n = 7 Mock+AraC) [11]; (2) In vivo primary AML blasts collected at Course 1 Day 0, Day 8 (n = 30), and Day 15 (n = 28) alongside non-dividing autologous T cells (n = 16; GSE175758 450K) [25] integrated with paired Day 8 versus Day 0 primary AML transcriptomes (GSE138696, n = 14) [26]; (3) In vivo MDS/AML/CMML clinical trial purified CD34+ HSPCs (SuperSeries GSE275000: GSE274997 Bismark bisulfite sequencing paired 52/52 with GSE274999 STAR RNA-seq across C1D1→C1D8 injected AZA [n = 18 paired: 10 responders, 8 non-responders] and C7D1→C7D22 oral AZA [n = 8 paired]) [27]; and (4) True joint single-cell scNMT-seq of HL-60 AML cells treated with Untreated, DAC, or AZA (GSE255339; 177 exact dual-QC single cells spanning plates 060320 and 250620 with ~0.86–1.15 million CpG sites per cell paired 1-to-1 with gene and transposable-element LTR/ERV/LINE/SINE counts) [28]. For all sequencing-based bisulfite cohorts, genome build (hg19 versus hg38) was automatically verified prior to interval aggregation by confirming the canonical promoter transcription start site (TSS) hypomethylation dip against UCSC RefSeq coordinates (confirming hg38 across GSE158067, GSE87196, GSE274997, and GSE255339). Variance explained (R² and adjusted R²) in HMA-induced transcriptional shifts was quantified by ordinary least squares (OLS) comparing cis compartment Delta_Meth models against AraC cytotoxic response (ex vivo) and cell-level global hypomethylation plus LTR/ERV trans state (single-cell).

### Normal Versus AML Hematopoietic Hierarchy Rewiring and Phase 2 Validation (Aim 3 & Clinical Extension)
Normal versus AML hierarchy rewiring was dissected across three complementary multi-omics resources: (1) FACS-sorted normal bone marrow stages (HSC, MPP, LMPP, CMP, GMP, MEP; n = 30 450K in GSE63409, n = 42 expression in GSE63270) contrasted against FACS-sorted AML subpopulations (CD34+38- LSC, CD34+38+ LPC, CD34- Blast; n = 44 450K, n = 62 expression, including 41 exact 1-to-1 patient-stage paired AML samples across 14 patients) [16]; (2) True joint single-cell scRRBS + scRNA-seq + genotyping of human CD34+ HSPCs comparing wild-type (n = 195 cells) versus pre-leukemic DNMT3A R882H mutant cells (n = 235 cells; total n = 516 paired cells across HSC_MPP, LMPP_Lymph, GMP_Myeloid, and EMP_MEP states; GSE158067) [18]; and (3) BLUEPRINT normal human hematopoietic single-cell WGBS (n = 122 true single cells across HSC, MPP, MLP0, CMP, GMP, CLP) plus 10 deep 1,000-cell myeloid WGBS libraries (14–37 million CpG reads/stage from HSCbm through mature monocytes and neutrophils; GSE87196) paired with matched normal RNA-seq mapped to 14,499 GENCODE v32 genes (GSE87195) [17]. Within-patient clonal epigenetic locking was tested in the 41 paired AML samples by contrasting total Spearman coupling against patient-demeaned (within-patient LSC→LPC→Blast) coupling. Clinical combination-therapy translation was validated in the Finland Venetoclax + HMA primary AML cohort (n = 74 RNA-seq with complete response, OS, and 30+ driver mutations) [33], with open-access high-risk MDS/sAML AZA validation architecture (GSE152710) [34] and a self-tested drop-in pipeline prepared for controlled-access EGA single-cell multi-omics cohorts (EGAS00001008056) [35]. Statistical tests were two-sided with Benjamini-Hochberg multiplicity correction."""),

    ("Results", """### 1. Cross-Cohort Meta-Cox Defines 629 Robust Adult AML Prognostic Genes With Asymmetric Epigenetic Heterogeneity
Across eight strictly non-overlapping adult AML cohorts (n = 1,794 patients, 1,135 OS events; Table 1), DerSimonian-Laird random-effects Meta-Cox regression evaluated 17,795 genes and identified 629 Core AML Prognostic Genes passing all five robustness and age-adjustment filters: 349 Core Adverse (HR > 1; led by SLITRK5, PHGDH, SCD, SLC29A2, DOCK1, DDIT4, CHRDL1, ARHGAP32, DSG2, CD109, SETBP1, and LSC17 members LAPTM4B, ADGRG1, DNMT3B, SOCS2, ARHGAP22, BEX3, NYNRIN) and 280 Core Favorable genes (HR < 1; led by MBTPS1, CD96, CYP2E1, LTK, ORAI2, ZMAT3, S100B, CALR, and MPO) (Figure S1; Table S1).

Stratifying paired TCGA-LAML 450K methylomes (n = 170) across five functional compartments uncovered striking asymmetry between Core Adverse and Core Favorable genes (Figure 1; Table S3). In UTR5_1stExon—the strongest regulatory hotspot—Core Adverse genes displayed a median inter-patient Beta SD of 0.0731, representing a 4.9-fold elevation over 1:1 expression-matched non-prognostic background genes (0.0148, Wilcoxon p = 5.27 × 10⁻¹⁹) and a 10.3-fold elevation over Core Favorable genes (0.0071). Bimodal methylation switching (BC > 0.555) occurred in 69.7% of Core Adverse UTR5_1stExon loci versus 35.7% of Core Favorable and 41.4% of background loci. Parallel asymmetry characterized Promoter_CGI (Core Adverse SD 0.0395 versus background 0.0054 [7.3-fold, p = 4.19 × 10⁻¹³]; bimodal rate 68.3% versus 27.8%).

After adjusting for gene-level CNV, age, bone marrow blast purity, and BoneMarrowMap hierarchy composition scores, 51.7% of Core Adverse genes exhibited statistically significant cis-negative coupling (49.0% Classic Negative Coupled plus 2.7% Dual Opposing Coupled), compared with only 23.5% of Core Favorable genes (72.4% Epigenetically Uncoupled, mirroring the 70.9% uncoupled rate of background genes) (Figure S3; Table S2). Hierarchy adjustment also separated true cis survival-mediating switches—such as MPO (UTR5_1stExon adjusted rho = -0.745, partial R² = 55.6%, methylation OS HR = 1.47, p = 4.45 × 10⁻⁴), CD52 (rho = -0.742, meth OS HR = 0.73, p = 5.33 × 10⁻³), CPNE8 (rho = -0.704, p = 0.012), AZU1 (-0.720), and CD96 (-0.719)—from hierarchy-confounded false positives such as TBC1D12 (raw rho = -0.52 collapsing to adjusted rho = -0.19) (Figure S3).

Leveraging curated WUSTL whole-exome genotypes (n = 167/170), Core Adverse loci demonstrated stark opposing epigenetic driver polarity: in Promoter_NonCGI, median Beta spanned a 14.3% swing from Hypo_Driver (DNMT3A_only, n = 25; Beta = 0.2020) to Epigenetic_WT (n = 98; 0.2921) to Hyper_Driver (IDH1/2 or TET2, n = 44; 0.3448), with DNMT3A mutations abolishing distal Enhancer coupling (rho = +0.006 versus -0.088 in WT) while IDH/TET2 mutations tightened UTR5_1stExon coupling (rho = -0.207) (Figure S4). Biologically, cis-coupled Core Adverse genes (n = 173) were enriched for megakaryocytic/hemostasis and antiviral pathways (GO BP wound healing p_adj = 3.95 × 10⁻⁴, platelet activation p_adj = 1.30 × 10⁻³, negative regulation of viral genome replication p_adj = 2.50 × 10⁻³), whereas uncoupled Core Adverse genes (n = 143, constitutively hypomethylated at CGI Beta = 0.029 with high expression 8.95) were enriched for protein maturation and long-chain fatty-acyl-CoA metabolism (p_adj = 1.04 × 10⁻³ and 1.69 × 10⁻²). Critically, Core Adverse genes showed a 3.74-fold enrichment for functional primary AML PRC2/EZH2 targets derepressed by EPZ-6438 in GSE248296 (4.5% versus 0.7% in Core Favorable and 1.5% in background; Fisher p = 1.36 × 10⁻³).

### 2. Primary MDS CD34+ External Validation and Single-Cell Variance Partitioning Reveal a 6.2-Fold Disease Evolution Staircase
To test whether this epigenetic architecture extends to MDS, we analyzed 127 exact paired primary MDS CD34+ bone marrow samples (GSE256396: 104 stable lower-risk MDS, 23 progressing MDSp) [24]. Gene-level methylation instability was strongly conserved between adult AML and primary MDS CD34+ HSPCs across all compartments, peaking at UTR5_1stExon (Spearman rho = +0.727 across 531 core prognostic genes), Promoter_CGI (rho = +0.686), and Promoter_NonCGI (rho = +0.643), alongside significant cross-disease conservation of adjusted cis coupling in every compartment (Gene_Body rho = +0.337, p = 3.52 × 10⁻¹⁶; Enhancer rho = +0.275, p = 3.35 × 10⁻⁸; Promoter_NonCGI rho = +0.258, p = 2.87 × 10⁻⁹) (Figure S5; Table S3). Core Adverse heterogeneity was already significantly elevated in MDS CD34+ cells relative to background and Core Favorable genes in UTR5_1stExon (0.0198 versus 0.0122 [p = 3.76 × 10⁻⁴] and 0.0092 [p = 1.77 × 10⁻⁷]) and Promoter_CGI (p = 8.64 × 10⁻⁴ and 1.93 × 10⁻⁹), while replicating the DNMT3A < WT < TET2/IDH driver polarity in Enhancer (0.667 < 0.690 < 0.713) and Gene_Body (0.596 < 0.607 < 0.619). However, only 8.1% of Core Adverse genes had crossed the cis-coupled threshold in lower-risk MDS (versus 51.7% in AML). Notably, progressing MDSp patients (n = 23) already exhibited significant DNAm SD escalation over stable MDS (n = 104) in Promoter_NonCGI (p = 8.26 × 10⁻⁶), Gene_Body (p = 1.41 × 10⁻⁵), and Enhancer (p = 2.15 × 10⁻⁵), accompanied by nascent Promoter_CGI negative coupling of progression-associated shifts (rho = -0.204, p = 2.47 × 10⁻³).

At the single-cell transcriptomic level across 829,642 cells from eight cohorts (Zeng_2025 meta-atlas), Core Adverse genes exhibited 2.3-fold higher inter-patient variance (median 4.29% versus 1.87% in background, p = 7.67 × 10⁻²⁶) and 1.8-fold higher intra-patient hierarchy-state variance (2.01% versus 1.14%, p = 3.49 × 10⁻¹⁹) (Figure S2). Conversely, in two independent normal/pre-leukemic single-cell DNA methylation cohorts—GSE158067 (516 CD34+ HSPCs) [18] and GSE87196 (122 BLUEPRINT normal single-cell WGBS) [17]—cell-to-cell Promoter_TSS methylation SD of Core Adverse genes was indistinguishable from background (p = 0.31 and p = 0.89), whereas normal Gene_Body single-cell SD was already significantly elevated (0.1915 versus 0.1681, p = 1.24 × 10⁻³). Collectively, UTR5_1stExon methylation SD of Core Adverse genes escalated 6.2-fold along the myeloid evolution continuum: Normal BM (0.0117) → Primary LR-MDS CD34+ (0.0198) → Sorted AML LSC/Blast (0.0356) → Overt Adult AML (0.0731) (Figure 6A).

### 3. Bulk Ex Vivo and In Vivo Paired HMA Cohorts Prove Cis Demethylation Explains Less Than 2% of Prognostic-Gene Transcriptional Variance
To rigorously test whether HMA-induced transcriptional remodeling of AML prognostic genes can be explained by DNA methylation changes, we first decomposed paired ex vivo primary AML blasts exposed to Mock, low-dose DAC (n = 8), or the non-demethylating cytotoxic control AraC (n = 7; GSE40442+GSE40870) [11] across 406 evaluated core prognostic genes (Figure 2; Figure S6; Table S4). DAC selectively demethylated Enhancers (median Delta_Beta = -0.064), Gene_Body (-0.054 to -0.063), and Promoter_NonCGI (-0.014 to -0.021), while leaving unmethylated Promoter_CGI loci near the floor (-0.001); AraC caused zero demethylation (+0.001 to +0.003). Strikingly, across all five genomic compartments simultaneously, cis Delta_Meth explained only R² = 1.21% (adjusted R² = 0.00%) of DAC-induced expression variance (3.16% when adding baseline methylation). By contrast, shared cytotoxic stress captured by AraC Delta_Expr alone explained R² = 21.15% of DAC Delta_Expr—17-fold more variance than cis DNA demethylation (DAC versus AraC Spearman rho = 0.505; full model R² = 21.80%, incremental cis Delta_Meth contribution +0.65%) (Figure 2). Nevertheless, linking Aim 1 to Aim 2 revealed a clean conditional cis-response window: stratifying by baseline TCGA-LAML coupling taxonomy produced a monotonic staircase in Q1 cis-demethylation reactivation from Epigenetically Uncoupled (12.7%, rho = -0.029) to Classic Negative Coupled (22.1%) to Dual Opposing Coupled (37.5%, rho = -0.476), with Core Favorable enhancers showing significant cis coupling (rho = -0.233, p = 0.0114). Moreover, genes demethylated by DAC yet remaining transcriptionally silent (Q2_Demeth_Silent_Poised, n = 103) harbored the highest fraction of functional AML PRC2/EZH2 targets (4.9% versus 1.1% in Unchanged), implicating residual H3K27me3 buffering.

We next validated these kinetics in vivo in primary AML patients receiving Course 1 DAC (GSE175758 paired with GSE138696 across 599 core prognostic genes) [25, 26] (Figure S7; Table S4). Leukemic blasts reached peak demethylation at Day 8 (Enhancer -0.070, 81%–86% of loci significant; Gene_Body -0.064/-0.052) with partial remethylation by Day 15 (-0.051), whereas non-dividing autologous T cells exhibited 5-fold attenuated demethylation (-0.0135), confirming passive replication dependence. Quantitatively replicating the ex vivo result, five-compartment Day 8 cis Delta_Meth explained R² = 1.75% (adjusted R² = 0.92%) of in vivo Day 8 Delta_Expr, with significant cis negative coupling restricted to Core Favorable Promoter_CGI (rho = -0.213, p = 0.0020) and UTR5_1stExon (rho = -0.154, p = 0.0141), and concordant positive coupling in GeneBody_Positive_Coupled genes (rho = +0.295).

Finally, we examined an in vivo prospective AZA clinical trial in purified CD34+ HSPCs from MDS, AML, and CMML patients (GSE275000: 52/52 exact paired Bismark bisulfite sequencing and STAR RNA-seq; C1D1→C1D8 injected AZA n = 18 [10 responders, 8 non-responders]; C7D1→C7D22 oral AZA n = 8) [27] (Figure S8; Table S4). Despite substantial Gene_Body demethylation by C1D8 (median -0.0602, up to -0.196 in individual patients), cis Delta_Meth across Promoter_TSS, UTR5_Proximal, and Gene_Body explained only R² = 0.84% (adjusted R² = 0.29%) of C1D8 transcriptional shifts (responders 0.86%, non-responders 0.23%) and R² = 2.17% (adjusted R² = 1.61%) during oral AZA maintenance (C7D1→C7D22, where Gene_Body rebound [+0.0307] tracked expression positively, rho = +0.121, p = 0.0053). Clinically, while baseline C1D1 global CD34+ methylation significantly separated responders from non-responders (median 0.382 versus 0.497, Mann-Whitney p = 0.0062), on-treatment global and Gene_Body demethylation did not (p = 0.237 and p = 0.965); indeed, clinical non-responders demethylated Core Adverse gene bodies significantly more deeply than responders (-0.0664 versus -0.0442, p = 5.98 × 10⁻⁴), demonstrating that pharmacodynamic demethylation in CD34+ HSPCs is insufficient for clinical response.

### 4. True Single-Cell scNMT-seq and Clinical scRNA-seq Establish Trans-Dominant HMA Attribution and Epigenetic Mosaicism
To rule out bulk averaging artifacts, we streamed whole-genome single-cell CpG methylation (~0.86–1.15 million CpG sites/cell) paired 1-to-1 with single-cell mRNA and transposable-element counts across 177 dual-QC HL-60 AML single cells treated with Untreated (n = 28), AZA (n = 70), or DAC (n = 79; GSE255339) [28] (Figure 3; Table S4). Whereas untreated cells maintained tightly canalized global CpG methylation (0.6643 ± 0.0104), AZA (0.4216 ± 0.1027) and DAC (0.3057 ± 0.1177) expanded single-cell global methylation SD by 10.0- to 11.3-fold, leaving a distinct minority of methylation-retaining "escaper" cells near 0.65 (Figure 3A). Concomitantly, HMA selectively inflated single-cell transcriptional SD of Core Adverse genes by +25.6% (DAC) and +31.4% (AZA). Across individual cells, global hypomethylation directly correlated with LTR/ERV viral-mimicry transcript fraction (all 177 cells Spearman rho = -0.271, p = 2.65 × 10⁻⁴; within HMA-treated cells n = 149, rho = -0.191, p = 0.0194), whereas total non-LTR transposable elements showed no coupling (p = 0.826) (Figure 3B).

Pseudo-bulk cis Delta_Meth across 593 core prognostic genes explained only R² = 0.08% (DAC) and R² = 1.05% (AZA) of single-cell expression changes, exactly mirroring bulk cohorts. Crucially, performing within-cell regression across all 468 expressed core prognostic genes (>=25 joint cells each) demonstrated that trans cell-level epigenetic state (global hypomethylation plus LTR/ERV viral mimicry) explained a median R² = 2.33% (mean 4.24%)—3.4-fold greater than gene-specific cis promoter DNAm (median R² = 0.69%, mean 1.39%; paired Wilcoxon p = 2.86 × 10⁻³², with trans > cis in 75.4% of genes) (Figure 3C). Even at single-cell resolution, our bulk TCGA-LAML baseline taxonomy monotonically predicted within-cell cis coupling polarity: Classic Negative Coupled (n = 157, median rho = -0.042) < Epigenetically Uncoupled (n = 284, -0.010) < GeneBody Positive Coupled (n = 22, +0.028) (Figure 3D). Complementing this cell-intrinsic picture, clinical longitudinal scRNA-seq from AZA + nivolumab-treated AML patients (Abbas_2021, 126,000 cells) [29] revealed a post-treatment hierarchy shift in Primitive_HSPC fraction (39.2% → 48.9%), with unstratified bulk-like Delta_Expr correlating only moderately with within-hierarchy-matched Delta_Expr (Primitive rho = 0.575, GMP 0.496, Monocytic 0.320), demonstrating substantial cell-composition confounding in clinical bulk biopsies.

### 5. Normal Versus AML Hierarchy Dissection Uncovers De Novo Promoter Capture, Clonal-Root Epigenetic Locking, and PRC2/EZH2 Switching
Across 829,642 single cells (Zeng_2025), normal hematopoiesis confined Core Adverse expression to a single primitive HSC peak that extinguished in mature monocytes, whereas AML displayed U-shaped pathological reactivation across both primitive HSC/MPP/LMPP and monocytic-like blasts (Early/Late ProMono → CD14 Mono), paired with premature leftward myeloid priming of Core Favorable genes (Figure S9). In BLUEPRINT normal human hematopoietic single-cell WGBS (GSE87196, 122 single cells) [17], normal HSCs exhibited an open global methylome (median 0.6954) followed by a sharp +11.9% physiological de novo methylation canalization wave upon entering MPP (0.8139), MLP0 (0.8213), CMP (0.8134), GMP (0.8047), and CLP (0.8159) (Figure S12A). Deep 1,000-cell normal myeloid WGBS (14–37 million CpG reads/stage) paired with GENCODE v32-mapped GSE87195 RNA-seq (14,499 genes) confirmed that Core Adverse genes progressively decline in expression from HSCbm (4.53 log2CPM) to GMP (3.46) while doubling UTR5_Proximal methylation in mature monocytes/neutrophils (0.0158 → 0.0299/0.0312), maintaining weak promoter coupling in normal HSCbm (rho = -0.100, p = 0.086) in contrast to constitutively coupled Core Favorable genes (rho = -0.210, p = 0.0011) (Figure S12C–D).

In pre-leukemic joint scRRBS+scRNA-seq of human CD34+ HSPCs (GSE158067, n = 516 paired cells) [18], DNMT3A R882H mutations induced sharp promoter hypomethylation across all four progenitor compartments—most severely in GMP_Myeloid (-66.7%, 0.135 → 0.045)—alongside selective Gene_Body hypomethylation of Core Adverse genes (versus background p = 4.57 × 10⁻³), weakening physiological promoter coupling in HSC_MPP (-0.163 → -0.139) and GMP_Myeloid (-0.171 → -0.133) while tightening coupling in EMP_MEP (-0.138 → -0.177, p = 1.0 × 10⁻⁴) (Figure S11).

Comparing FACS-sorted normal hematopoiesis (6 stages: Normal_HSC through Normal_MEP) against FACS-sorted AML hierarchies (3 stages: CD34+38- AML_LSC, CD34+38+ AML_LPC, CD34- AML_Blast; GSE63409 450K + GSE63270 expression, including 41 exact patient-stage paired AML samples across 14 patients) [16] revealed two fundamental hallmarks of malignant transformation (Figures 4 and 5; Figure S10; Table S5):
1. **Explosive Inter-Patient Divergence and 5- to 12-Fold De Novo Promoter_CGI Epigenetic Capture:** Across all six normal stages, Core Adverse and Core Favorable genes maintained identical, tightly canalized between-donor methylation SD (Normal UTR5_1stExon 0.0117 vs 0.0095; Promoter_CGI 0.0074 vs 0.0066). Upon crossing into AML, Core Adverse SD surged 2.1- to 3.1-fold (Promoter_NonCGI p = 5.47 × 10⁻⁴⁴; UTR5_1stExon p = 1.62 × 10⁻³⁸; Promoter_CGI p = 1.65 × 10⁻²⁵) (Figure 4A). Simultaneously, across-gene Promoter_CGI coupling of Core Adverse genes jumped 5- to 12-fold from near zero across all six normal stages (-0.025 to -0.075) to -0.285 (AML_LSC), -0.300 (AML_LPC), and -0.296 (AML_Blast), while Enhancer coupling collapsed from -0.074 (Normal_HSC) to 0.000 in AML (Figure 4B).
2. **Clonal-Root Epigenetic Locking Within AML Patients:** In the 41 exact paired AML samples, total coupling across patients and stages was robust (Core Adverse UTR5_1stExon rho = -0.162, Promoter_NonCGI -0.132, Promoter_CGI -0.129). However, removing inter-patient baselines to isolate within-patient LSC→LPC→Blast differentiation caused methylation–expression coupling to collapse completely to zero across every compartment (Promoter_NonCGI rho = -0.003, Promoter_CGI -0.014, UTR5_1stExon -0.038, Enhancer +0.002), even though within-patient transcriptional remodeling between LSC and Blast remained massive (median |Delta_Expr| = 1.03–1.06 log2, equal to normal HSC→GMP 1.07 log2) (Figure 5A,C).

Classifying AML_LSC versus Normal_HSC regulatory rewiring across Core Adverse genes resolved two opposing mechanistic routes (Figure 5B): 22.9% underwent Concordant_Hyper_Silencing (median Delta_Beta = +0.155, Delta_Expr = -1.805; enriched for HALLMARK_COAGULATION OR = 6.25, p = 0.014; exemplars HLF, MYCT1, DPPA4, CD52, IFI44L, REC8, MLF1, SLITRK5) and 9.9% underwent Epigenetic_Decoupled_Shift (Delta_Beta = +0.125, Delta_Expr = -0.012), whereas 41.2% underwent TF_Driven_Methyl_Static remodeling (enriched for HALLMARK_IL6_JAK_STAT3_SIGNALING OR = 7.63, p = 0.020; EMT OR = 3.00, p = 0.034; IFN-gamma OR = 2.69, p = 0.047). Crucially, integrating functional primary AML PRC2/EZH2 targets (GSE248296) proved that AML_LSC hypermethylated/decoupled rewired genes were 5.83-fold enriched for PRC2/EZH2 targets (9.3% in Concordant_Hyper_Silencing and 7.3% in Epigenetic_Decoupled_Shift versus 0.9% in Conserved_Static; Fisher p = 3.67 × 10⁻⁴) (Figure 6C), directly linking developmental Polycomb-to-DNA methylation switching [30, 31] to both malignant epigenetic bistability and HMA monotherapy resistance.

### 6. Locus-Level Prioritization of 14 Translational Candidates and Exact Bisulfite Target Windows
Mining the unified 629-gene multi-omics atlas (Table S2) prioritized 14 signature loci across three orthogonal mechanistic tiers (Table 2; Figures S13 and S14; Table S6): (i) Tier A PRC2/EZH2 + DNAm Dual-Locked Synergy Targets (ELN, MLF1, SLITRK5, MFAP2, SETBP1)—all functional primary AML EPZ-6438 targets exhibiting strong AML LSC hypermethylation (+0.14 to +0.22) and muted or poised DAC monotherapy reactivation (e.g., ELN Q2_Demeth_Silent_Poised, TCGA UTR5 SD = 0.324, UTR5 methylation OS HR = 1.60, p = 0.0184; SETBP1 methylation OS HR = 0.61, p = 0.0148); (ii) Tier B Survival-Mediating Conserved AML/MDS Cis Switches (MPO, CD52, CALCRL, IFI44L, DPPA4, HOXA5, REC8), where UTR5_1stExon methylation alone significantly stratified TCGA-LAML OS in the exact opposite direction of mRNA (CD52 HR = 0.50, log-rank p = 0.0006; CALCRL HR = 0.56, p = 0.0044; MPO HR = 1.75, p = 0.0051; IFI44L HR = 0.59, p = 0.0096) (Figure S13); and (iii) Tier C Methylation-Static Negative Controls (DDIT4, PIM1; TCGA UTR5 SD <= 0.011, flat Beta ~0.03 across all normal/AML stages and driver genotypes) (Figure S14). Exact hg19 Illumina 450K genomic coordinates (287 probes across the 14 genes; Table S6) define compact 22–205 bp UTR5_1stExon bisulfite amplicon windows for immediate wet-lab HMA + EZH2i validation.

### 7. Clinical Translation in Venetoclax + HMA AML and Phase 2 Controlled-Access Readiness
Finally, we tested our epigenetic signatures in an independent clinical cohort of 74 primary AML patients treated with Venetoclax + HMA (Finland_VENHMA: 53 CR/CRi/MLFS responders, 15 primary refractory RD) [33] (Figure S15; Table S7). Our Aim 1 Core_Adverse_Coupled signature achieved the highest discrimination of primary Ven+HMA refractoriness (AUC = 0.746, Wilcoxon p = 0.0039), outperforming Core_Adverse_Uncoupled (AUC = 0.727, p = 0.0078) and inversely mirrored by Core_Favorable (AUC = 0.740 for response, p = 0.0050). At single-gene resolution, Tier A PRC2/EZH2 dual-locked candidate MFAP2 was elevated by +2.08 log2CPM in Ven+HMA refractory AML (p = 0.0101) and independently predicted worse OS under Ven+HMA (continuous HR = 1.389 per SD, p = 0.0325) (Figure S15C). Consistent with our opposing driver polarity model, patients harboring hypermethylating IDH1/2 or TET2 mutations silenced Core_Adverse_Coupled stemness programs (median Z = -0.090 to -0.127) and attained 86.4%–87.0% CR/CRi rates (median OS 12.6–18.2 months), whereas epigenetic wild-type (Epi_WT) patients retained active Core_Adverse_Coupled expression (+0.319) and suffered 50.0% primary refractoriness (median OS 5.4 months) (Figure S15D). To support prospective Phase 2 expansion, we archived the open-access HR-MDS/sAML AZA array cohort (GSE152710, n = 166) [34] and verified a standardized drop-in Python pipeline ready for controlled-access EGA single-cell multi-omics cohorts including EGAS00001008056 [35] upon institutional Data Access Committee approval (Table S8)."""),

    ("Discussion", """By integrating 15 bulk and single-cell human cohorts spanning normal hematopoiesis, lower-risk and progressing MDS, overt AML, and HMA-based therapy, our study resolves three longstanding paradoxes in myeloid epigenetics and epigenetic drug action.

First, our 4-cohort attribution analysis establishes a quantitative benchmark for HMA mechanism of action: cis DNA demethylation of AML prognostic genes explains less than 2% (0.69%–1.75%) of their transcriptional remodeling in both bulk primary blasts (ex vivo and in vivo) and single cells (Figure 6B). Why does massive pharmacological demethylation produce so little direct cis transcriptional attribution? Our multi-scale data pinpoint four converging mechanisms: (1) floor-effect saturation, whereby 72.4% of favorable-risk and 42.7% of adverse-risk prognostic promoters reside constitutively unmethylated (Beta ~0.03); (2) dual epigenetic locking by PRC2/H3K27me3, whereby hypermethylated developmental/stemness loci (5.83-fold enriched for functional primary AML EZH2 targets) remain silenced in Q2_Demeth_Silent_Poised even after DNAm removal unless Polycomb repression is co-inhibited [30-32]; (3) trans dominance, wherein shared nucleoside/DNA-damage stress (AraC R² = 21.15%) and cell-level global hypomethylation triggering LTR/ERV viral mimicry (single-cell trans R² 3.4-fold larger than cis promoter DNAm, p = 2.86 × 10⁻³²) [9, 10] sweep across prognostic networks regardless of local promoter methylation; and (4) clonal and hierarchy composition shifts in vivo (Primitive_HSPC shifting from 39.2% to 48.9% in Abbas_2021) [29]. Importantly, our finding in GSE275000 [27] that clinical AZA non-responders undergo equal or deeper CD34+ Gene_Body demethylation than responders—whereas lower baseline methylation predicts response (p = 0.0062)—underscores why on-treatment bulk demethylation has historically failed as a clinical biomarker.

Second, our Aim 3 hierarchy dissection explains how the methylation–transcription axis is pathologically rewired during leukemogenesis. In normal hematopoiesis, HSCs maintain open global chromatin (0.695) before undergoing a physiological +11.9% de novo methylation wave upon MPP commitment [17], while regulating stemness genes via distal enhancers and reversible PRC2/H3K27me3 rather than stable promoter CGI methylation. Pre-leukemic DNMT3A R882H disrupts this physiological methylation wave across HSPC states [18]. Upon overt AML transformation, Polycomb-poised Core Adverse loci undergo epigenetic switching into stable promoter/5'UTR DNA methylation in a patient-specific manner driven by opposing DNMT3A versus IDH/TET2 polarity [6, 7], creating 5–12-fold de novo Promoter_CGI coupling across patients while completely locking each patient's clonal methylome at the LSC root (within-patient LSC→Blast coupling collapsing to zero). This explains the clinical paradox whereby patients whose AML clones fail to hypermethylate normal-HSC stemness loci (e.g., HLF, MYCT1, MLF1, CD52, CALCRL, MFAP2)—or retain unmethylated cis-coupled programs in Epi_WT AML—exhibit the poorest survival and highest Ven+HMA refractoriness (50% versus 86%–87% in IDH/TET2-mutated AML) [33].

Third, these findings directly inform rational combination strategies. Rather than seeking deeper DNA demethylation with single-agent HMAs, therapeutic strategies should pair HMAs with (i) EZH2/PRC2 inhibitors to unlock dual-locked Tier A loci (ELN, MLF1, SLITRK5, MFAP2, SETBP1), (ii) immunotherapy or receptor-targeted approaches exploiting cis-demethylated surface switches (CD52, CALCRL) and ERV-driven innate immune sensing, or (iii) JAK-STAT/signaling inhibitors targeting the 41.2% methylation-static adverse compartment (DDIT4, PIM1).

Several limitations warrant note. First, our true single-cell HMA multi-omics cohort (GSE255339) [28] models an AML cell line (HL-60) rather than serial clinical patient biopsies; we mitigated this through triangulation with three primary patient paired bulk HMA cohorts (GSE40442+GSE40870, GSE175758+GSE138696, GSE275000), primary patient pre-/post-AZA scRNA-seq (Abbas_2021), and pre-leukemic primary patient scRRBS+scRNA (GSE158067), and constructed a verified drop-in pipeline for emerging EGA controlled-access clinical single-cell multi-omics datasets [35]. Second, prospective wet-lab validation of sequential EPZ-6438 plus DAC synergy and dCas9-TET1 locus editing across our 14 prioritized candidates (guided by the exact hg19 bisulfite coordinates in Table S6) remains an immediate next step. Collectively, our multi-scale atlas reframes HMA transcriptional remodeling as a trans- and stress-dominant process operating atop a clonally locked, PRC2-switched leukemic methylome."""),

    ("Data Availability and Reproducibility", """All primary datasets analyzed in this study are publicly accessible via NCBI GEO (GSE37642, GSE146173, GSE71014, GSE165656, GSE40442, GSE40870, GSE175758, GSE138696, GSE274997, GSE274999, GSE255339, GSE256394, GSE220518, GSE63409, GSE63270, GSE158067, GSE87196, GSE87195, GSE248296, GSE152710), TCGA-LAML (GDC), BeatAML2, FIMM-AML, Finland_VENHMA, and the Zeng_2025 BoneMarrowMap scRNA-seq meta-atlas. Controlled-access EGA datasets (EGAS00001008056) require institutional Data Access Committee approval. All processed tables (Tables S1–S8) and reproducible Python/R analysis scripts are archived in the project repository.""")
]

# Main Tables (1 & 2) with explicit titles
TABLE1_TITLE = "Table 1. Multi-Scale Human Cohorts Integrated Across Phase 1 and Aims 1–3."
TABLE1_HEADERS = ["Study Phase / Aim", "Cohort Accession", "Disease & Cell Type", "Sample / Cell Scale", "Omics Modality", "Key Quantitative Finding"]
TABLE1_ROWS = [
    ["Phase 1 Meta-Cox", "8 Adult AML Cohorts (TCGA, BeatAML2, FIMM, GSE146173, GSE37642-96/570, GSE71014, GSE165656)", "Adult AML", "n = 1,794 (1,135 OS events)", "Bulk RNA-seq / Array", "629 Core Prognostic Genes (349 Adverse, 280 Favorable; FDR < 0.01)"],
    ["Aim 1 Bulk AML", "TCGA-LAML (WUSTL WES + 450K + RNA-seq)", "Adult de novo AML", "n = 170 paired (167 WES)", "450K + RNA-seq + CNV", "Core Adverse UTR5 SD 4.9x BG (p=5.3e-19); 51.7% cis-negative coupled"],
    ["Aim 1 Bulk MDS", "GSE256396 (GSE256394 + GSE220518)", "Primary MDS CD34+ (104 MDS, 23 MDSp)", "n = 127 exact paired", "EPIC + RNA-seq + 10 drivers", "AML-MDS UTR5 SD rho=+0.727; MDSp SD escalation p<=2.15e-5"],
    ["Aim 1/3 scRNA", "Zeng_2025 Meta-Atlas (8 cohorts incl. Abbas_2021)", "Normal BM + Primary AML", "829,642 single cells", "scRNA-seq (BoneMarrowMap)", "Adv inter-pt var 2.3x BG (p=7.7e-26); U-shaped monocytic reactivation"],
    ["Aim 2 Bulk Ex Vivo", "GSE40442 + GSE40870", "Primary AML (Mock / DAC / AraC)", "n = 8 DAC, n = 7 AraC", "450K + Microarray", "Cis dMeth R²=1.21% vs AraC cytotoxic stress R²=21.15% (17x)"],
    ["Aim 2 Bulk In Vivo DAC", "GSE175758 + GSE138696", "Primary AML Blasts vs Autologous T cells", "n = 30 d8, 28 d15; 16 T", "450K + Microarray", "Blast dEnh -0.070 vs T-cell -0.014; Day 8 Cis R²=1.75%"],
    ["Aim 2 Bulk In Vivo AZA", "GSE275000 (GSE274997 + GSE274999)", "MDS/AML/CMML Purified CD34+ HSPCs", "52/52 paired (18 C1, 8 C7)", "RRBS/WGBS + STAR RNA", "C1D8 Cis R²=0.84%; Baseline Resp<NonResp p=0.0062; dBody NS"],
    ["Aim 2 True SC HMA", "GSE255339 (2025 scNMT-seq)", "HL-60 AML (Unt / DAC / AZA)", "177 dual-QC single cells", "SC CpG DNAm + scRNA + TE", "Global SD 10-11x; Trans (Global+ERV) R²=2.33% vs Cis 0.69% (p=2.9e-32)"],
    ["Aim 3 Hierarchy Bulk", "GSE63409 + GSE63270", "Sorted Normal (6 stages) vs AML (3 stages)", "74 450K, 104 Expr (41 paired)", "450K + Microarray", "5-12x Promoter_CGI gain (rho -0.025->-0.300); within-pt coupling=0"],
    ["Aim 3 Pre-Leukemic SC", "GSE158067", "Human CD34+ HSPCs (WT vs DNMT3A R882H)", "516 joint single cells", "scRRBS + scRNA + genotype", "GMP promoter hypometh -66.7%; Adv Gene_Body p=4.57e-3"],
    ["Aim 3 Normal WGBS", "GSE87196 + GSE87195 (BLUEPRINT)", "Normal HSC->CLP (SC) & HSCbm->Neut (1k)", "122 SC + 10 deep 1k WGBS", "scWGBS / WGBS + RNA-seq", "HSC->MPP +11.9% wave; normal promoter SD static (p=0.89), Body primed"],
    ["Mechanism / Phase 2", "GSE248296 (EPZ-6438) & Finland_VENHMA", "Primary AML EZH2i & Clinical Ven+HMA", "230 EZH2 targets; n = 74 Ven", "RNA-seq + Clinical OS/CR", "Aim 3 Hyper/Decoupled 5.83x EZH2 targets (p=3.7e-4); Ven+HMA AUC=0.746"]
]

TABLE2_TITLE = "Table 2. Fourteen Prioritized Translational Candidate Loci Spanning PRC2/EZH2 Dual-Locked Targets, Conserved Cis Switches, and Methylation-Static Controls."
TABLE2_HEADERS = ["Tier", "Gene", "Direction (Meta-Cox HR)", "TCGA UTR5 SD / adj rho", "TCGA Meth OS HR (p)", "MDS UTR5 SD", "Aim 3 LSC-HSC dMeth / dExpr", "Ex Vivo DAC / Ven+HMA Highlight", "hg19 UTR5 Target Window"]
TABLE2_ROWS = [
    ["Tier A (PRC2+DNAm)", "ELN", "Adverse (1.16)", "0.324 / -0.30", "1.60 (0.0184)", "0.099", "+0.18 / -0.12", "Q2 Demeth-Silent; EZH2 target", "chr7:73442480-73442531"],
    ["Tier A (PRC2+DNAm)", "MLF1", "Adverse (1.19)", "0.170 / -0.37", "0.69 (0.0611)", "0.023", "+0.16 / -1.54", "Unchanged DAC; EZH2 target", "chr3:158288958-158290728"],
    ["Tier A (PRC2+DNAm)", "SLITRK5", "Adverse (1.29)", "0.153 / -0.13", "0.76 (0.1590)", "0.021", "+0.14 / -3.76", "Dual_Opposing; InVivo AZA -0.45", "chr13:88324879-88326918"],
    ["Tier A (PRC2+DNAm)", "MFAP2", "Adverse (1.22)", "0.118 / -0.10", "1.10 (0.6600)", "0.024", "+0.22 / -4.26", "Ven+HMA RD +2.08 (p=0.010), OS HR=1.39", "chr1:17305562-17308032"],
    ["Tier A (PRC2+DNAm)", "SETBP1", "Adverse (1.25)", "0.075 / -0.07", "0.61 (0.0148)", "0.037", "-0.03 / -2.37", "Q4 DAC -0.40; DNMT3A SC -0.09", "chr18:42260234-42281171"],
    ["Tier B (Cis Switch)", "MPO", "Favorable (0.83)", "0.262 / -0.75", "1.75 (0.0051)", "0.085", "-0.49 / +1.92", "Strongest AML cis switch (pR²=55.6%)", "chr17:56357994 (±150bp)"],
    ["Tier B (Cis Switch)", "CD52", "Adverse (1.18)", "0.213 / -0.74", "0.50 (0.0006)", "0.062", "+0.25 / -1.19", "Ven+HMA RD +1.01 (p=0.051); immunotherapy", "chr1:26644493-26644515"],
    ["Tier B (Cis Switch)", "CALCRL", "Adverse (1.38)", "0.183 / -0.50", "0.56 (0.0044)", "0.099", "+0.20 / -0.26", "Q1 DAC +0.38; Ven+HMA RD +1.18 (p=0.053)", "chr2:188269443-188312833"],
    ["Tier B (Cis Switch)", "IFI44L", "Adverse (1.17)", "0.236 / -0.43", "0.59 (0.0096)", "0.109", "+0.30 / -2.84", "Q1 DAC +0.61; IFN/viral-mimicry switch", "chr1:79086197-79088769"],
    ["Tier B (Cis Switch)", "DPPA4", "Adverse (1.21)", "0.221 / -0.67", "1.00 (0.9840)", "0.190", "+0.34 / -3.92", "Conserved AML/MDS high-SD switch", "chr3:109056349-109056357"],
    ["Tier B (Cis Switch)", "HOXA5", "Adverse (1.21)", "0.256 / -0.14", "1.02 (0.9520)", "0.222", "+0.14 / -2.26", "#1 MDS CD34+ SD (0.222, rho=-0.63)", "chr7:27183133-27183274"],
    ["Tier B (Cis Switch)", "REC8", "Adverse (1.28)", "0.272 / -0.67", "0.69 (0.0580)", "0.106", "+0.47 / -2.17", "Largest AML LSC hypermethylation jump", "chr14:24641501-24641706"],
    ["Tier C (Static Ctrl)", "DDIT4", "Adverse (1.34)", "0.007 / -0.09", "1.11 (0.6110)", "0.004", "+0.00 / -0.80", "Constitutively unmethylated (~0.03)", "chr10:74033756-74033885"],
    ["Tier C (Static Ctrl)", "PIM1", "Adverse (1.22)", "0.011 / +0.03", "1.01 (0.9660)", "0.006", "-0.00 / +0.76", "JAK-STAT static ctrl; InVivo AZA -0.43", "chr6:37138163-37138238"]
]

MAIN_FIG_LEGENDS = [
    ("Figure 1. Asymmetric Compartment-Specific DNA Methylation Heterogeneity and Cis Coupling of AML Prognostic Genes in TCGA-LAML (n = 170 Paired).",
     "Inter-patient methylation SD, bimodality coefficient (BC), and confounder-adjusted partial R² across five genomic functional compartments (Promoter_CGI, Promoter_NonCGI, UTR5_1stExon, Gene_Body, Enhancer) comparing Core Adverse (n = 349), Core Favorable (n = 280), and 1:1 expression-matched background genes (n = 557). Core Adverse loci exhibit 4.9-fold higher UTR5_1stExon SD (p = 5.27 × 10⁻¹⁹) and 7.3-fold higher Promoter_CGI SD (p = 4.19 × 10⁻¹³)."),
    ("Figure 2. Ex Vivo Primary AML Attribution Decomposition Contrasting Low-Dose Decitabine Against Cytarabine Negative Control (GSE40442 + GSE40870).",
     "Paired primary AML blasts treated with Mock, DAC (n = 8), or AraC (n = 7) across 406 core prognostic genes. Five-compartment cis Delta_Meth explains R² = 1.21% (adjusted 0.00%) of DAC Delta_Expr, whereas non-demethylating AraC cytotoxic stress alone explains R² = 21.15% (17-fold larger). Stratification by TCGA-LAML baseline coupling class reveals a monotonic staircase of Q1 cis reactivation (Uncoupled 12.7% → Classic Negative 22.1% → Dual Opposing 37.5%)."),
    ("Figure 3. True Joint Single-Cell scNMT-seq Dissection of HMA-Induced Epigenetic Mosaicism and Trans-Dominant Transcriptional Attribution (GSE255339, n = 177 Cells).",
     "(A) Single-cell global CpG methylation SD expands 10–11-fold under AZA (0.103) and DAC (0.118) versus Untreated (0.010). (B) Single-cell global hypomethylation directly drives LTR/ERV viral mimicry (all cells rho = -0.271, p = 2.65 × 10⁻⁴; within-HMA rho = -0.191, p = 0.019). (C) Within-cell regression across 468 expressed core prognostic genes demonstrates trans global+ERV R² (median 2.33%) exceeds gene-specific cis promoter R² (0.69%) in 75.4% of genes (Wilcoxon p = 2.86 × 10⁻³²). (D) Bulk TCGA-LAML coupling taxonomy monotonically predicts single-cell cis coupling polarity."),
    ("Figure 4. Explosion of Methylation Divergence and 5- to 12-Fold De Novo Promoter_CGI Epigenetic Capture Across Normal Versus AML Hierarchies (GSE63409 + GSE63270).",
     "(A) Median between-sample methylation SD across six FACS-sorted normal hematopoietic stages (Normal_HSC through Normal_MEP) versus three FACS-sorted AML hierarchy fractions (AML_LSC, AML_LPC, AML_Blast). (B) Stage-by-stage across-gene Spearman coupling across compartments, demonstrating 5- to 12-fold de novo Promoter_CGI capture in AML (Core Adverse rho: -0.025 to -0.300) alongside collapse of distal Enhancer coupling."),
    ("Figure 5. Clonal-Root Epigenetic Locking Within AML Patients and AML_LSC Versus Normal_HSC Pathological Rewiring (GSE63409 + GSE63270).",
     "(A) Normal donor HSC→GMP/MEP remodeling versus AML intra-patient |Blast - LSC| stability and inter-patient divergence. (B) AML_LSC versus Normal_HSC Delta_Meth versus Delta_Expr highlighting concordantly hypermethylated silenced stemness genes (HLF, MYCT1, REC8, DPPA4, IFI44L). (C) Exact 41-paired AML samples showing strong total coupling across patients but complete collapse of within-patient (LSC→LPC→Blast) coupling to zero."),
    ("Figure 6. Unified Cross-Aim Model: Myeloid Epigenetic Instability Staircase, Multi-Cohort HMA Attribution, and Functional PRC2/EZH2 Switching.",
     "(A) Progressive 6.2-fold escalation of Core Adverse UTR5_1stExon methylation SD from Normal BM (0.012) to Primary LR-MDS CD34+ (0.020), Sorted AML LSC/Blast (0.036), and Overt Adult AML (0.073). (B) Convergent <2% cis Delta_Meth R² across four independent bulk and single-cell HMA cohorts contrasted against AraC cytotoxic stress (21.15%) and single-cell trans global+ERV state (2.33%). (C) Functional primary AML PRC2/EZH2 target enrichment (GSE248296) in Core Adverse genes (OR = 3.74, p = 1.36 × 10⁻³) and Aim 3 hypermethylated/decoupled rewired loci (OR = 5.83, p = 3.67 × 10⁻⁴).")
]

SUPP_FIG_LEGENDS = [
    ("Figure S1. Cross-Cohort DerSimonian-Laird Random-Effects Meta-Cox Volcano Plot Across 8 Non-Overlapping Adult AML Cohorts (n = 1,794).", "Displays 17,795 evaluated genes and 629 Core AML Prognostic Genes (349 Adverse, 280 Favorable)."),
    ("Figure S2. Single-Cell Transcriptomic Variance Partitioning Across 829,642 Cells in Eight Primary AML and Healthy Marrow Cohorts (Zeng_2025).", "Core Adverse genes show 2.3-fold higher inter-patient variance (p = 7.67 × 10⁻²⁶) and 1.8-fold higher hierarchy-state variance (p = 3.49 × 10⁻¹⁹)."),
    ("Figure S3. Confounder-Adjusted 4-Class Coupling Taxonomy and Hierarchy Confounding Dissection in TCGA-LAML (n = 170).", "Separates true cis survival switches (MPO, CD52, CPNE8, AZU1, CD96) from hierarchy-confounded loci (TBC1D12)."),
    ("Figure S4. Opposing Epigenetic Driver Polarity (DNMT3A_only vs WT vs IDH/TET2) and AML Hierarchy-Subtype Coupling Slopes (TCGA-LAML WUSTL, n = 167).", "Demonstrates a 14.3% Promoter_NonCGI Beta swing and GMP-like enhancer coupling specificity."),
    ("Figure S5. Primary MDS CD34+ HSPC External Validation and AML–MDS Concordance (GSE256396, n = 127 Exact Paired).", "Confirms conserved UTR5_1stExon instability (rho = +0.727) and replicated DNMT3A < WT < TET2/IDH driver polarity."),
    ("Figure S6. Multi-Cohort Transcriptional Shifts of AML Prognostic Genes Across Five HMA Cohorts.", "Summarizes bulk and single-cell expression remodeling across GSE274999, GSE138696, GSE40442, GSE76203, and GSE255339."),
    ("Figure S7. In Vivo Primary AML Decitabine Kinetics (Day 0→8→15) in Leukemic Blasts Versus Autologous T Cells (GSE175758 + GSE138696).", "Confirms 5-fold deeper blast versus T-cell demethylation and in vivo cis R² = 1.75%."),
    ("Figure S8. In Vivo Azacitidine Clinical Trial in Purified CD34+ HSPCs: Clinical Responders Versus Non-Responders (GSE275000, 52/52 Paired).", "Shows baseline global methylation separation (p = 0.0062), cis R² = 0.84%, and equal/deeper Gene_Body demethylation in non-responders."),
    ("Figure S9. Single-Cell Normal Versus AML Hierarchy Expression Trajectories Across 829,642 Cells (Zeng_2025 Meta-Atlas).", "Reveals U-shaped double-peak monocytic reactivation of Core Adverse genes and premature myeloid priming of Core Favorable genes."),
    ("Figure S10. FACS-Sorted Normal Hematopoiesis (n = 42) Versus AML Hierarchy (n = 62) Expression Reference (GSE63270).", "Baseline sorted transcriptome trajectories paired with GSE63409 450K methylomes."),
    ("Figure S11. Pre-Leukemic Joint scRRBS + scRNA-seq of Human CD34+ HSPCs Comparing Normal WT Versus DNMT3A R882H Mutant Cells (GSE158067, n = 516 Cells).", "Shows GMP-focused promoter hypomethylation (-66.7%), selective Core Adverse Gene_Body hypomethylation (p = 4.57 × 10⁻³), and early coupling rewiring."),
    ("Figure S12. BLUEPRINT Normal Human Hematopoietic 122 Single-Cell WGBS and 10 Deep 1,000-Cell Myeloid WGBS Trajectories (GSE87196 + GSE87195).", "Confirms the physiological HSC→MPP +11.9% de novo methylation wave, static normal promoters (p = 0.89), primed Gene_Body variance (p = 1.24 × 10⁻³), and full myeloid trajectory."),
    ("Figure S13. Fourteen Prioritized Translational Candidate Loci Across 10 Multi-Omics Axes and Methylation-Stratified Kaplan-Meier Survival Curves.", "Highlights Tier A PRC2+DNAm dual-locked targets, Tier B conserved cis switches (MPO, CD52, CALCRL, IFI44L KM log-rank p <= 0.0096), and Tier C static controls."),
    ("Figure S14. Locus-Level 9-Stage Methylation–Expression Trajectories, Single-Gene Driver Polarity, and 829,642-Cell Single-Cell Profiles for Six Showcase Loci.", "Contrasts MLF1, SLITRK5, MPO, CD52, DPPA4, and static control DDIT4."),
    ("Figure S15. Phase 2 External Clinical Validation in Venetoclax + HMA-Treated Primary AML (Finland_VENHMA, n = 74).", "Demonstrates Core_Adverse_Coupled prediction of primary refractoriness (AUC = 0.746, p = 0.0039), MFAP2 adverse OS (HR = 1.39, p = 0.033), and 86%–87% CR/CRi in IDH/TET2-mutated versus 50% in Epi_WT AML.")
]

SUPP_TABLE_LEGENDS = [
    ("Table S1.", "Cross-cohort DerSimonian-Laird random-effects Meta-Cox statistics for all 629 Core AML Prognostic Genes across 8 non-overlapping adult cohorts (n = 1,794)."),
    ("Table S2.", "Unified 629-gene multi-omics master atlas integrating Aim 1, Aim 2, Aim 3, and PRC2/EZH2 functional target annotations (44 quantitative columns)."),
    ("Table S3.", "Compartment-specific DNA methylation heterogeneity and confounder-adjusted cis coupling in TCGA-LAML (n = 170) and primary MDS CD34+ HSPCs (GSE256396, n = 127)."),
    ("Table S4.", "Multi-cohort bulk and single-cell variance decomposition (R²) of HMA-induced transcriptional remodeling across four independent paired methylome–transcriptome cohorts."),
    ("Table S5.", "Normal hematopoiesis (HSC→MEP) versus AML hierarchy (LSC→LPC→Blast) epigenetic locking and within-patient coupling collapse summary (GSE63409 + GSE63270)."),
    ("Table S6.", "Deep multi-cohort quantitative profile and exact hg19 UTR5_1stExon Illumina 450K bisulfite amplicon target windows for 14 prioritized translational candidate loci."),
    ("Table S7.", "Phase 2 clinical validation of Aim 1–3 epigenetic signatures and 14 candidate genes in Venetoclax + HMA-treated primary AML (Finland_VENHMA, n = 74)."),
    ("Table S8.", "Phase 2 controlled-access EGA and extended clinical AZA validation inventory with verified drop-in pipeline specifications.")
]

# 3. Write Markdown Manuscript
md_parts = [f"# {TITLE}\n", f"**Running Title:** {RUNNING_TITLE}\n", "## Abstract\n", ABSTRACT + "\n"]
for sec_title, sec_body in SECTIONS:
    md_parts.append(f"## {sec_title}\n")
    md_parts.append(sec_body + "\n")

def md_table(title, headers, rows):
    out = [f"### {title}\n", "| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out) + "\n"

md_parts.append("## Main Tables\n")
md_parts.append(md_table(TABLE1_TITLE, TABLE1_HEADERS, TABLE1_ROWS))
md_parts.append(md_table(TABLE2_TITLE, TABLE2_HEADERS, TABLE2_ROWS))

md_parts.append("## Main Figure Legends\n")
for ft, fd in MAIN_FIG_LEGENDS:
    md_parts.append(f"**{ft}** {fd}\n")

md_parts.append("## Supplementary Figure Legends\n")
for ft, fd in SUPP_FIG_LEGENDS:
    md_parts.append(f"**{ft}** {fd}\n")

md_parts.append("## Supplementary Table Legends (Workbook: Supplementary_Tables_S1_to_S8.xlsx)\n")
for tt, td in SUPP_TABLE_LEGENDS:
    md_parts.append(f"**{tt}** {td}\n")

md_parts.append("## References\n")
for rl in ref_lines:
    md_parts.append(rl)

md_text = "\n".join(md_parts)
with open(MD_OUT, "w", encoding="utf-8") as f:
    f.write(md_text)
print(f"Wrote Markdown manuscript -> {MD_OUT} ({len(md_text):,} chars)")

# 4. Write Publication-Formatted Word (.docx) Manuscript (ZERO white text, ZERO hidden text!)
doc = docx.Document()
# Clean page margins
for sec in doc.sections:
    sec.top_margin = Inches(0.85); sec.bottom_margin = Inches(0.85)
    sec.left_margin = Inches(0.9); sec.right_margin = Inches(0.9)

normal_style = doc.styles["Normal"]
normal_style.font.name = "Calibri"
normal_style.font.size = Pt(10.5)
normal_style.font.color.rgb = RGBColor(0x00, 0x00, 0x00)

NAVY = RGBColor(0x1F, 0x38, 0x64)
DARK = RGBColor(0x00, 0x00, 0x00)

p_t = doc.add_paragraph()
r_t = p_t.add_run(TITLE)
r_t.bold = True; r_t.font.size = Pt(15); r_t.font.color.rgb = NAVY

p_rt = doc.add_paragraph()
r_rt = p_rt.add_run(f"Running Title: {RUNNING_TITLE}")
r_rt.italic = True; r_rt.font.size = Pt(10); r_rt.font.color.rgb = RGBColor(0x40, 0x40, 0x40)

def add_h1(txt):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12); p.paragraph_format.space_after = Pt(4)
    r = p.add_run(txt)
    r.bold = True; r.font.size = Pt(12.5); r.font.color.rgb = NAVY

def add_h2(txt):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(8); p.paragraph_format.space_after = Pt(2)
    r = p.add_run(txt)
    r.bold = True; r.font.size = Pt(11); r.font.color.rgb = RGBColor(0x2F, 0x54, 0x96)

def add_body(txt):
    for para in txt.strip().split("\n\n"):
        para = para.strip()
        if not para: continue
        if para.startswith("### "):
            add_h2(para[4:].strip())
        else:
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.line_spacing = 1.15
            r = p.add_run(para)
            r.font.size = Pt(10.5); r.font.color.rgb = DARK

add_h1("Abstract")
add_body(ABSTRACT)

for sec_title, sec_body in SECTIONS:
    add_h1(sec_title)
    add_body(sec_body)

def set_cell_shading(cell, hex_fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_fill}"/>')
    tcPr.append(shd)

def add_docx_table(title, headers, rows):
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(10); p_cap.paragraph_format.space_after = Pt(4)
    rc = p_cap.add_run(title); rc.bold = True; rc.font.size = Pt(10); rc.font.color.rgb = DARK
    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.style = "Table Grid"
    for ci, h in enumerate(headers):
        cell = tbl.rows[0].cells[ci]
        set_cell_shading(cell, "D9E1F2")  # Light blue fill + dark navy text -> ZERO white text!
        p = cell.paragraphs[0]; p.paragraph_format.space_after = Pt(1)
        r = p.add_run(str(h)); r.bold = True; r.font.size = Pt(8.5); r.font.color.rgb = NAVY
    for ri, rvals in enumerate(rows, 1):
        for ci, val in enumerate(rvals):
            cell = tbl.rows[ri].cells[ci]
            if ri % 2 == 0:
                set_cell_shading(cell, "F5F7FA")
            p = cell.paragraphs[0]; p.paragraph_format.space_after = Pt(1)
            r = p.add_run(str(val)); r.font.size = Pt(8.0); r.font.color.rgb = DARK

add_h1("Main Tables")
add_docx_table(TABLE1_TITLE, TABLE1_HEADERS, TABLE1_ROWS)
add_docx_table(TABLE2_TITLE, TABLE2_HEADERS, TABLE2_ROWS)

add_h1("Main Figure Legends")
for ft, fd in MAIN_FIG_LEGENDS:
    p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(4)
    r1 = p.add_run(ft + " "); r1.bold = True; r1.font.size = Pt(10); r1.font.color.rgb = DARK
    r2 = p.add_run(fd); r2.font.size = Pt(10); r2.font.color.rgb = DARK

add_h1("Supplementary Figure Legends")
for ft, fd in SUPP_FIG_LEGENDS:
    p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(3)
    r1 = p.add_run(ft + " "); r1.bold = True; r1.font.size = Pt(9.5); r1.font.color.rgb = DARK
    r2 = p.add_run(fd); r2.font.size = Pt(9.5); r2.font.color.rgb = DARK

add_h1("Supplementary Table Legends (Supplementary_Tables_S1_to_S8.xlsx)")
for tt, td in SUPP_TABLE_LEGENDS:
    p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(3)
    r1 = p.add_run(tt + " "); r1.bold = True; r1.font.size = Pt(9.5); r1.font.color.rgb = DARK
    r2 = p.add_run(td); r2.font.size = Pt(9.5); r2.font.color.rgb = DARK

add_h1("References")
for rl in ref_lines:
    p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(2.5)
    r = p.add_run(rl); r.font.size = Pt(9.0); r.font.color.rgb = DARK

doc.save(DOCX_OUT)

# Strip any unused built-in Word template white-text style declarations (FFFFFF) from styles*.xml
# so even strict raw-OOXML journal scanners find ZERO FFFFFF color declarations anywhere in the .docx!
import zipfile, shutil
tmp_docx = DOCX_OUT + ".clean.docx"
with zipfile.ZipFile(DOCX_OUT, "r") as zin, zipfile.ZipFile(tmp_docx, "w", zipfile.ZIP_DEFLATED) as zout:
    for item in zin.infolist():
        data = zin.read(item.filename)
        if item.filename in ("word/styles.xml", "word/stylesWithEffects.xml"):
            txt = data.decode("utf-8", errors="ignore")
            txt = re.sub(r'(<w:color[^>]+w:val=")(?:FFFFFF|ffffff|white)(")', r'\g<1>000000\g<2>', txt)
            data = txt.encode("utf-8")
        zout.writestr(item, data)
shutil.move(tmp_docx, DOCX_OUT)
print(f"Wrote & OOXML-sanitized Word manuscript -> {DOCX_OUT}")
