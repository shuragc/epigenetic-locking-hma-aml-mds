# Nature Portfolio Reporting Summary — Pre-Filled Draft (Route A Submission)

> **Purpose:** Ready-to-transfer responses for the mandatory *Nature Communications* Reporting Summary PDF form upon manuscript portal upload.

## Software and Code
- **Data collection:** Publicly available human multi-omics cohorts were downloaded programmatically via NCBI GEO/E-utilities (`urllib`, Python 3.12) and curated local institutional archives (`TCGA-LAML`, `BeatAML2`, `FIMM-AML`, `Finland_VENHMA`, `Zeng_2025` BoneMarrowMap meta-atlas).
- **Data analysis:** All analyses were executed in **R 4.4.2** (`survival`, `data.table`, `dplyr`, `tidyr`, `edgeR`, `limma`, `clusterProfiler`, `org.Hs.eg.db`, `ggplot2`, `patchwork`, `ggrepel`, `readxl`) and **Python 3.12** (`numpy 2.5.5`, `pandas 3.1.2`, `scipy 1.18.1`, `statsmodels 0.15.0`, `openpyxl 3.1.5`, `python-docx`). All 20+ end-to-end analysis scripts are archived in the project repository and ready for persistent GitHub + Zenodo DOI release upon acceptance/submission.

## Data
- **Data availability:** All primary datasets are publicly accessible under their official accessions:
  - Adult AML survival meta-analysis (n = 1,794 across 8 non-overlapping cohorts): `TCGA-LAML` (GDC), `BeatAML2`, `FIMM-AML`, `GSE146173`, `GSE37642` (GPL96 & GPL570), `GSE71014`, `GSE165656`, plus external pediatric `TARGET-AML`.
  - Bulk paired AML & MDS methylome–transcriptome: `TCGA-LAML` (n = 170 paired 450K + RNA-seq + GISTIC2 CNV + WUSTL WES), `GSE256396` (`GSE256394` EPIC + `GSE220518` RNA-seq, n = 127 paired primary MDS CD34+).
  - Single-cell transcriptomics: `Zeng_2025` BoneMarrowMap meta-atlas (8 intact cohorts totaling 829,642 single cells, including `Abbas_2021` `EGAS00001005374` pre-/post-AZA+nivolumab).
  - Pre-/post-HMA paired methylome–transcriptome: `GSE40442` + `GSE40870` (ex vivo primary AML DAC vs AraC), `GSE175758` + `GSE138696` (in vivo primary AML DAC d0/d8/d15 blasts vs autologous T cells), `GSE275000` (`GSE274997` Bismark RRBS/WGBS + `GSE274999` STAR RNA-seq, 52/52 paired purified CD34+ HSPCs), `GSE255339` (177 dual-QC HL-60 scNMT-seq single cells).
  - Normal vs AML hierarchy & pre-leukemic epigenomics: `GSE63409` + `GSE63270` (FACS-sorted normal 6 stages vs AML 3 stages, 41 exact AML patient-stage pairs), `GSE158067` (516 joint scRRBS+scRNA CD34+ HSPCs WT vs *DNMT3A* R882H), `GSE87196` + `GSE87195` (BLUEPRINT 122 normal scWGBS + 10 deep 1,000-cell myeloid WGBS + GENCODE v32 RNA-seq).
  - Mechanistic & Phase 2 clinical validation: `GSE248296` (primary AML blasts treated with EPZ-6438 EZH2 inhibitor), `Finland_VENHMA` (n = 74 primary AML treated with Venetoclax + HMA), `GSE152710` (n = 166 HR-MDS/sAML AZA methylation cohort).
  - Controlled-access EGA cohort (`EGAS00001008056`: `EGAD00001015495/96/98`): requires institutional Data Access Committee approval; drop-in ingestion script verified via synthetic self-test.

## Field-Specific Reporting (Life Sciences)
- **Sample size:** No prospective statistical power calculation was performed because this is an integrative multi-cohort analysis utilizing all eligible non-overlapping human patients and single cells meeting predefined QC criteria across 16 independent cohorts.
- **Data exclusions (pre-established):**
  1. Overlapping AML survival cohorts (`GSE106291`, `GSE12417`, `GSE10358`) were excluded a priori from Phase 1 Meta-Cox to eliminate patient duplication.
  2. One corrupted/truncated RDS archive (`scAML_vanGalen_2019_projected_cleaned.rds`, 6.8 MB) failed integrity check (`readRDS` connection error) and was excluded cleanly prior to analysis.
  3. `GSE76203` showed a ~20-fold raw library-depth drop in end-of-treatment samples (median background logFC = -2.2) and was flagged as batch-confounded and excluded from primary Aim 2 variance attribution.
  4. In `GSE255339` scNMT-seq, cells with `<10,000` covered CpG sites or failing RNA QC were excluded (177/177 exact dual-QC cells retained).
- **Replication:** Every major biological claim was replicated across >=2 independent cohorts, platforms, or biological scales (e.g., Aim 1 heterogeneity replicated in TCGA-LAML, MDS `GSE256396`, sorted `GSE63409`, and normal single-cell `GSE158067`/`GSE87196`; Aim 2 `<2%` cis attribution replicated across 4 independent bulk and single-cell HMA cohorts; Aim 3 normal promoter coupling replicated in `GSE63409` 450K and `GSE87196` WGBS).
- **Randomization & Blinding:** Not applicable to retrospective multi-cohort analysis of published datasets; all gene set definitions (629 Core Prognostic Genes and 557 1:1 expression-matched background genes) were locked in Phase 1 prior to Aim 1–3 epigenetic testing to prevent selection bias.
- **Statistical Reporting:** All hypothesis tests were two-sided with Benjamini-Hochberg FDR correction where multiple genes or compartments were tested. Exact test statistics, sample sizes (`n`), effect sizes (HR, Spearman $\rho$, partial $R^2$, OLS $R^2$, AUC, OR), and exact $p$-values are reported throughout the manuscript and Supplementary Tables S1–S8.
- **Genome Build Verification:** All bisulfite sequencing cohorts (`GSE158067`, `GSE87196`, `GSE274997`, `GSE255339`) underwent automated `hg19` vs `hg38` verification via canonical promoter TSS hypomethylation dip prior to interval aggregation.
- **Ethics:** All analyses utilized de-identified, publicly available human datasets previously approved by institutional review boards in their original publications; no new human subjects or animal experiments were conducted.
