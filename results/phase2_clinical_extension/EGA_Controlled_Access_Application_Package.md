# Phase 2 受控访问单细胞多组学数据申请包（EGA DAC Application Package）

## 一、目标受控数据集核验与科学定位

严格遵循 EGA[European Genome-phenome Archive，欧洲基因组-表型组档案馆] 受控访问合规流程，需由申请单位伦理与信息安全负责人向对应 DAC[Data Access Committee，数据访问委员会] 正式提交 DAA[Data Access Agreement，数据使用协议]。

| 目标研究编号 | 对应子数据集 | 技术平台与生物学聚焦 | 与本课题 Aim 1–3 的互补价值 |
| :--- | :--- | :--- | :--- |
| **`EGAS00001008056`**<br/>(*Clonal tracing with somatic epimutations reveals dynamics of blood aging*, Velten 实验室) | - `EGAD00001015498` (`scTAMseq`)<br/>- `EGAD00001015496` / `EGAD00001015495` (`scTAMARA-seq`)<br/>- `EGAD00001015494` (`TAMITO-seq`) | 靶向单细胞 DNA 甲基化 + 体细胞突变基因分型 + 靶向单细胞 RNA 表达 + 线粒体克隆追踪（人类骨髓衰老与克隆造血） | 作为 Aim 3 正常造血衰老与前白血病表观突变（epimutation）超高通量单细胞多组学外部验证，直接与本课题 `GSE158067`（*DNMT3A* R882H scRRBS+scRNA）与 `GSE87196`（122 单细胞 WGBS）互证 |
| **`EGAS00001005374`**<br/>(Abbas et al., *Nat Commun* 2021 — 已在本地复用公开单细胞转录组处理结果) | 原始 FASTQ/BAM（如需进一步做单细胞基因型-克隆整合） | 初诊/复发难治 AML 患者 AZA + Nivolumab 治疗前后单细胞转录组 | 增强 Aim 2 体内单细胞层级漂移与克隆选择分析 |
| **临床 HMA 单细胞多组学补充队列检索清单** | 提交 EGA Portal 检索 `azacitidine / decitabine + scRRBS / scNMT / scTAMseq + AML / MDS` 新入库受控项目 | 临床患者接受 HMA 治疗前后的真实配对单细胞甲基化+转录组 | 一旦获批下载，直接对接下方已通过自检的标准化接入管线 |

---

## 二、可直接粘贴至 EGA DAC 门户的英文申请摘要（Research Project Statement）

> **Project Title:** Multi-Scale Dissection of DNA Methylation–Transcription Coupling, Epigenetic Locking, and Hypomethylating Agent (HMA) Attribution Across Normal Hematopoiesis, MDS, and AML
>
> **Scientific Rationale & Aims:** Using open-access bulk and single-cell multi-omics cohorts across >1,794 adult AML patients, 127 paired primary MDS `CD34+` patients, and 829,642 single cells, we identified 629 robust AML prognostic genes exhibiting 5–7-fold asymmetric promoter/5'UTR methylation bistability in AML, PRC2/EZH2-linked epigenetic switching (`OR = 5.83, p = 3.67e-4`), clonal-root epigenetic locking along `LSC → Blast` differentiation, and `<2%` cis-demethylation variance attribution under HMA therapy. Controlled-access single-cell multi-omics datasets (`EGAS00001008056`: `EGAD00001015495`, `EGAD00001015496`, `EGAD00001015498`) will be strictly used for non-commercial academic research to validate clonal-resolution DNA methylation–transcription coupling and somatic epimutation stability across human hematopoietic stem/progenitor hierarchies.
>
> **Data Governance & Security:** All controlled-access files will be stored on encrypted institutional storage without redistribution or re-identification attempts, accessed solely by authorized investigators, and permanently deleted upon project completion per EGA DAA stipulations. Only aggregated summary statistics will be reported in peer-reviewed publications.

---

## 三、标准化一键接入管线（已完成端到端自检）

脚本路径：[08c_phase2_EGA_scMultiomics_dropin_pipeline.py](file:///d:/onedrive/01-研究/2026-34%20methylation_mRNA/scripts/08c_phase2_EGA_scMultiomics_dropin_pipeline.py)

获批并解密 EGA 数据后，仅需一行命令即可自动完成与全课题 629 核心预后基因总图谱（`MASTER_629`）的无缝对接（Aim 1 单细胞甲基化 SD、Aim 2 单细胞顺式 vs 反式 $R^2$ 拆解、Aim 3 层级耦合）：

```powershell
python "d:\onedrive\01-研究\2026-34 methylation_mRNA\scripts\08c_phase2_EGA_scMultiomics_dropin_pipeline.py" `
  --dnam-matrix "<path_to_ega_scDNAm_matrix.tsv.gz>" `
  --rna-matrix  "<path_to_ega_scRNA_matrix.tsv.gz>" `
  --cell-meta   "<path_to_ega_cell_metadata.tsv>" `
  --out-dir     "d:\onedrive\01-研究\2026-34 methylation_mRNA\results\phase2_clinical_extension\ega_validated"
```
