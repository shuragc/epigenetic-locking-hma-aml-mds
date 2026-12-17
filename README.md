# Clonal Epigenetic Locking and Trans-Dominant Hypomethylating Agent Attribution Across Normal Hematopoiesis, MDS, and AML

<!-- ZENODO-DOI-BADGE:START -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25327486.svg)](https://doi.org/10.5281/zenodo.25327486)
<!-- ZENODO-DOI-BADGE:END -->

Multi-scale bulk and single-cell epigenomic–transcriptomic analysis codebase and processed resource atlas investigating DNA methylation heterogeneity, hypomethylating agent (HMA: azacitidine and decitabine) transcriptional variance attribution, and pathological methylation–transcription rewiring across normal human hematopoiesis, myelodysplastic syndromes (MDS), and acute myeloid leukemia (AML).

## Authors

- **Chao Guo**¹\* (`guochao@cjfh.org.cn`; ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594))
- **Ya-yue Gao**¹ (`gaoyayue19@163.com`)
- **Zhen-ling Li**¹ (`lizhenling03@163.com`)

¹ Department of Hematology, China-Japan Friendship Hospital  
\* Corresponding author

## Study Overview (16 Independent Human Cohorts)

1. **Phase 1 — Adult AML Prognostic Discovery (`n = 1,794`, 1,135 OS events):** DerSimonian–Laird random-effects Meta-Cox across 8 strictly non-overlapping adult AML cohorts defines **629 Core AML Prognostic Genes** (349 Core Adverse, 280 Core Favorable) plus 557 1:1 expression-matched non-prognostic background genes.
2. **Aim 1 — Compartment-Specific Epigenetic Heterogeneity & Cis Coupling:** Paired TCGA-LAML (`n = 170`, 167 WUSTL WES), primary MDS CD34+ HSPCs (`GSE256396`, `n = 127`), external high-risk MDS/sAML (`GSE152710`, `n = 166`), and `Zeng_2025` scRNA-seq meta-atlas (829,642 cells) establish a 6.2-fold myeloid epigenetic instability staircase from normal marrow to MDS and AML.
3. **Aim 2 — Quantitative Bulk & Single-Cell HMA Attribution (`<2%` Cis Variance):** Across four paired pre-/post-HMA cohorts—ex vivo DAC vs. AraC (`GSE40442+GSE40870`), in vivo DAC blasts vs. T cells (`GSE175758+GSE138696`), in vivo AZA clinical trial purified CD34+ HSPCs (`GSE275000`), and true joint single-cell scNMT-seq (`GSE255339`, 177 cells)—cis DNA demethylation explains `0.69%–1.75%` of prognostic-gene expression variance, whereas shared cytotoxic stress (`21.15%`), single-cell global hypomethylation driving LTR/ERV viral mimicry (`3.4×` larger than cis promoter DNAm, `p = 2.86e-32`), and hierarchy composition shifts dominate.
4. **Aim 3 — Normal vs. AML Hierarchy Rewiring & Clinical Ven+HMA Translation:** Sorted normal (6 stages) vs. AML (3 stages, 41 exact patient-stage pairs; `GSE63409+GSE63270`), pre-leukemic *DNMT3A* R882H joint scRRBS+scRNA (`GSE158067`, 516 cells), BLUEPRINT normal scWGBS/WGBS (`GSE87196+GSE87195`), functional primary AML PRC2/EZH2 targets (`GSE248296`), and clinical Venetoclax+HMA validation (`Finland_VENHMA`, `n = 74`; `AUC = 0.746`, `p = 0.0039`).

## Repository Structure

- `scripts/` — End-to-end reproducible R (`v4.4.2`) and Python (`v3.12`) pipeline scripts:
  - `00_*` — Public GEO cohort retrieval utilities
  - `01_meta_cox_aml_prognostic_genes.R` — Phase 1 random-effects Meta-Cox discovery
  - `02_*` — Single-cell variance partitioning (`Zeng_2025`) & multi-cohort HMA transcriptome shifts
  - `03_*` — Aim 1 TCGA-LAML compartmental coupling, WUSTL driver polarity, and MDS CD34+ (`GSE256396`) validation
  - `04a`–`04d` — Aim 2 four-cohort bulk & true single-cell (`GSE255339` scNMT-seq) HMA variance attribution
  - `05a`–`05d` — Aim 3 sorted normal vs. AML hierarchy rewiring, clonal-root locking, `GSE158067`, and BLUEPRINT `GSE87196`
  - `06_mechanistic_synthesis_and_master_atlas.R` — Cross-aim synthesis & 629-gene master multi-omics atlas
  - `07_step2_candidate_loci_deep_profiling.R` — 14 translational candidate loci & exact `hg19` bisulfite amplicon coordinates
  - `08a`–`08d` — Clinical Ven+HMA (`Finland_VENHMA`), external HR-MDS/sAML AZA (`GSE152710`), and self-tested EGA drop-in pipeline (`EGAS00001008056`)
- `results/` — Harmonized summary tables, including `MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv`
- `figures/` — Publication-resolution main and supplementary figures

## Software Requirements

- **R 4.4.2:** `survival`, `data.table`, `dplyr`, `tidyr`, `edgeR`, `limma`, `clusterProfiler`, `org.Hs.eg.db`, `ggplot2`, `patchwork`, `ggrepel`, `readxl`
- **Python 3.12:** `numpy`, `pandas`, `scipy`, `statsmodels`, `openpyxl`, `python-docx`

## Public Data Accessions

All raw public cohorts are retrievable via NCBI GEO (`GSE37642`, `GSE146173`, `GSE71014`, `GSE165656`, `GSE40442`, `GSE40870`, `GSE175758`, `GSE138696`, `GSE274997`, `GSE274999`, `GSE255339`, `GSE256394`, `GSE220518`, `GSE63409`, `GSE63270`, `GSE158067`, `GSE87196`, `GSE87195`, `GSE248296`, `GSE152710`), GDC (`TCGA-LAML`), BeatAML2, FIMM-AML, `Finland_VENHMA`, and the `Zeng_2025` BoneMarrowMap meta-atlas. Controlled-access EGA datasets (`EGAS00001008056`) require institutional Data Access Committee approval.

## License

Released under the [MIT License](LICENSE).
