# 目标期刊投稿策略与封面信（Journal Submission Strategy & Cover Letter）

## 一、本研究综合评价（创新性、研究价值与局限性）

### 1. 核心创新性（Novelty）
1. **破解去甲基化药物（HMA[Hypomethylating Agent，去甲基化药物]）作用机制的“因果归因悖论”**：首次跨越 **4 项独立配对 Bulk 与真实单细胞队列**（体外原代 AML[Acute Myeloid Leukemia，急性髓系白血病] `DAC vs AraC` 阴性对照、体内原代 AML `DAC d0/d8/d15` 原始细胞 vs 自体 T 细胞、体内 MDS[Myelodysplastic Syndromes，骨髓增生异常综合征]/AML/CMML[Chronic Myelomonocytic Leukemia，慢性粒单核细胞白血病] 临床试验纯化 `CD34+` AZA 应答 vs 无应答组、以及 177 个真实同步单细胞 scNMT-seq[Single-Cell Nucleosome, Methylation and Transcription Sequencing，单细胞核小体、甲基化与转录同步测序]），证明顺式基因去甲基化仅解释 **`< 2%`（0.69%–1.75%）** 的预后基因转录变化，而**共享细胞毒应激（AraC $R^2 = 21.15\%$）、单细胞全局低甲基化驱动的 LTR/ERV 病毒模拟反式状态（$R^2_{\text{trans}}$ 为顺式 3.4 倍，$p = 2.86 \times 10^{-32}$，75.4% 基因反式占优）与体内细胞层级比例漂移**才是主导驱动力。
2. **揭示恶性转化中“克隆根部表观锁定（Epigenetic Locking）”与“PRC2/EZH2 表观切换”**：沿 **正常骨髓（`GSE63409`, `GSE87196`, `GSE158067`）→ 低危 MDS（`GSE256396`）→ 进展型 MDSp → 显性 AML（`TCGA-LAML`）** 勾勒出核心不良预后基因 `UTR5_1stExon` 甲基化不稳定性 **6.2 倍阶梯跃升**；证实在 AML 中启动子 CpG 岛发生 **5–12 倍 de novo 表观捕获**（$\rho: -0.025 \to -0.300$）而患者内 `LSC → LPC → Blast` 耦合归零，并首次通过原代 AML `EPZ-6438` 功能靶集证实该病理重布线 **5.83 倍富集 PRC2[Polycomb Repressive Complex 2，多梳抑制复合物 2]/EZH2[Enhancer of Zeste Homolog 2，Zeste 增强子同源物 2] 靶基因**（$p = 3.67 \times 10^{-4}$）。
3. **跨治疗时代的临床转化价值**：在 74 例现代标准一线 **Venetoclax + HMA** 原代 AML 队列（`Finland_VENHMA`）中，Aim 1 顺式负耦合不良特征以 **AUC = 0.746（$p = 0.0039$）** 精准预测原发耐药，Tier A 双锁基因 `MFAP2` 独立预测耐药与 OS[Overall Survival，总生存期]（HR = 1.39, $p = 0.033$），并阐明 *IDH/TET2* 高甲基化突变患者借由沉默顺式耦合干性基因获得 **86–87% CR/CRi**（vs 表观野生型 **50%**）。

### 2. 主要局限性与审稿人预判防线
- **局限 1（纯干实验验证）**：当前 HMA + EZH2i 协同解锁 Tier A 双锁基因（`ELN`, `MLF1`, `SLITRK5`, `MFAP2`）及 `dCas9-TET1` 因果验证停留在原代 `GSE248296` 功能靶基因富集层面，尚缺自产原代湿实验。
  - **预判防线**：在 *Nature Communications* / *Leukemia* / *Blood Advances* 层级，现有 15+ 队列（含原代 `EPZ-6438` 扰动、原代体外 `DAC vs AraC`、临床 `AZA` 试验纯化 `CD34+` 及 177 单细胞同步多组学）已构成极强计算与临床证据链；若冲刺 *Blood* / *Cancer Cell*，建议按 [WetLab_Validation_Blueprint_HMA_EZH2i.md](file:///d:/onedrive/01-研究/2026-34%20methylation_mRNA/results/step2_candidates/WetLab_Validation_Blueprint_HMA_EZH2i.md) 补做 2–3 周的 `HL-60 / MOLM-13 / SKM-1` `DAC + EPZ-6438` 协同 RT-qPCR + 靶向重亚硫酸盐 + `H3K27me3` ChIP-qPCR 验证。
- **局限 2（临床原代患者 HMA 治疗前后真实单细胞 DNAm+RNA 配对）**：目前 `GSE255339` 为 AML 细胞系（HL-60）scNMT-seq，原代患者单细胞以 `GSE158067`（前白血病 *DNMT3A* R882H）与 `Abbas_2021`（AZA+ICB scRNA-seq）互补。
  - **预判防线**：已在 Discussion 坦诚声明，并提供了面向 EGA[European Genome-phenome Archive，欧洲基因组-表型组档案馆] 受控队列（`EGAS00001008056` 等）的标准化即插即用接入管线。

---

## 二、分层目标期刊投稿梯队推荐

| 梯队 | 目标期刊 | 影响因子 / 定位 | 匹配度与投稿建议 |
| :---: | :--- | :--- | :--- |
| **第一梯队（补 1 组核心湿实验后冲击）** | ***Blood*** (ASH 旗舰) / ***Cancer Cell*** | 血液学顶刊 / 肿瘤学顶刊 | 极高度契合 *Blood* 的 AML/MDS 转化机制定位；补做 Tier A `ELN/MLF1/MFAP2` 的 `DAC + EPZ-6438` 协同解锁实验后极具竞争力 |
| **第二梯队（当前完整干实验即可直接投稿，强烈推荐首选）** | ***Nature Communications*** / ***Leukemia*** / ***Genome Biology*** | 综合与血液学 Q1 顶刊 | 15+ 队列跨 Bulk/单细胞、含严格混杂校正与阴性对照、且具 Ven+HMA 临床验证，无需额外湿实验即可直接以高完整度资源+机制论文送审；**首选 *Leukemia*（审稿快、血液学读者最精准）或 *Nature Communications*（跨学科高影响力）** |
| **第三梯队（保底高效率接收）** | ***Blood Advances*** / ***Haematologica*** / ***Clinical Epigenetics*** | 权威血液学 / 表观遗传学 Q1 | 审稿周期短，对多队列严谨方法学与清晰临床转化结论友好 |

---

## 三、可直接使用的英文 Cover Letter（面向 *Leukemia* / *Nature Communications*）

Dear Editors,

We are pleased to submit our manuscript entitled **"Multi-Scale Epigenetic Dissection Reveals Clonal Locking, PRC2-to-DNA Methylation Switching, and Trans-Dominant Transcriptional Attribution of Hypomethylating Agents Across Normal Hematopoiesis, MDS, and AML"** for consideration as an Original Article.

Hypomethylating agents (HMAs; azacitidine and decitabine), alone or combined with venetoclax, form the therapeutic backbone for older patients with acute myeloid leukemia (AML) and higher-risk myelodysplastic syndromes (MDS). Yet a foundational paradox remains unresolved: despite inducing widespread genome-wide DNA demethylation, whether HMA-driven transcriptional remodeling of prognostically relevant genes is directly mediated by cis DNA demethylation—and how pathological transformation rewires the methylation–transcription axis across the hematopoietic hierarchy—has never been quantitatively resolved across both bulk and single-cell scales.

By integrating more than 15 independent bulk and single-cell human multi-omics cohorts—including 1,794 non-overlapping adult AML patients, 170 paired AML and 127 paired primary MDS CD34+ multi-omics profiles, 829,642 single-cell transcriptomes, 638 normal single-cell methylomes, four independent pre-/post-HMA paired methylome–transcriptome cohorts (spanning ex vivo decitabine vs. cytarabine controls, in vivo decitabine blast vs. autologous T-cell kinetics, an in vivo azacitidine clinical trial in purified CD34+ HSPCs, and 177 joint single-cell scNMT-seq profiles), and a 74-patient clinical venetoclax plus HMA validation cohort—we establish three overarching principles:

1. **Asymmetric Epigenetic Instability Staircase Across Myeloid Evolution:** Among 629 robust AML prognostic genes, adverse-risk genes exhibit 4.9–7.3-fold elevated 5'UTR/promoter CpG island methylation heterogeneity in AML (51.7% cis-negative coupled), escalating 6.2-fold progressively from normal marrow to low-risk MDS CD34+ cells, progressing MDS, and overt AML, whereas normal single-cell promoters remain static.
2. **Trans-Dominant Attribution of HMA Transcriptional Remodeling (<2% Cis Variance Explained):** Across all four independent bulk and single-cell paired HMA cohorts, cis DNA demethylation explains only 0.69%–1.75% of prognostic-gene expression variance. Instead, shared cytotoxic stress (cytarabine alone $R^2 = 21.15\%$, 17-fold larger than cis demethylation), single-cell global hypomethylation driving LTR/ERV viral mimicry (trans $R^2$ 3.4-fold larger than cis promoter DNAm, $p = 2.86 \times 10^{-32}$, dominating 75.4% of genes), and in vivo hierarchy composition shifts drive the vast majority of transcriptional remodeling. In vivo pharmacodynamic demethylation in purified CD34+ HSPCs does not distinguish azacitidine responders from non-responders, whereas lower baseline methylation ($p = 0.0062$) does.
3. **Clonal-Root Epigenetic Locking and PRC2/EZH2 Switching:** Comparing FACS-sorted normal hematopoiesis (HSC→MEP) against AML hierarchies (LSC→LPC→Blast, including 41 exact patient-stage pairs) reveals a 5–12-fold de novo promoter CpG island epigenetic capture ($\rho: -0.025 \to -0.300$) coupled with complete collapse of within-patient LSC→Blast coupling ($\rho \approx 0$). Hypermethylated rewired loci are 5.83-fold enriched for functional primary AML PRC2/EZH2 targets ($p = 3.67 \times 10^{-4}$) that remain poised/silent after HMA monotherapy, nominating dual-locked targets (e.g., *ELN*, *MLF1*, *SLITRK5*, *MFAP2*) for HMA plus EZH2-inhibitor synergy. Finally, our cis-coupled adverse signature predicts clinical venetoclax plus HMA refractoriness (AUC = 0.746, $p = 0.0039$), with *MFAP2* independently predicting adverse overall survival (HR = 1.39, $p = 0.033$).

All analyses are built exclusively on verified open-access and institutional-grade datasets with fully reproducible scripts, and all authors have approved the manuscript. This manuscript has not been published and is not under consideration elsewhere. We believe these multi-scale insights will be of broad interest to translational hematologists, cancer epigenetics researchers, and clinicians optimizing HMA-based combination therapies.

Sincerely,  
The Authors
