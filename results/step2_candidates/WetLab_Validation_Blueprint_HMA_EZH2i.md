# Step 2 重点候选靶基因机制验证与湿实验方案（HMA + EZH2i 联合增敏及单基因表观因果检验）

## 一、三层候选靶基因遴选逻辑（共 14 个核心基因）

基于全课题 629 基因跨队列多组学总图谱（[MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv](file:///d:/onedrive/01-研究/2026-34%20methylation_mRNA/results/MASTER_629_AML_Prognostic_Genes_MultiOmics_Atlas.tsv)）与深度位点剖析表（[Candidate_14Genes_MultiCohort_Deep_Profile.tsv](file:///d:/onedrive/01-研究/2026-34%20methylation_mRNA/results/step2_candidates/Candidate_14Genes_MultiCohort_Deep_Profile.tsv)），遴选出覆盖三类截然不同表观调控模式的 **14 个重点基因**，构建可互为正负对照的转化医学实验面板：

| 分层 | 基因 | 预后方向（Meta-Cox HR） | 核心多组学特征与实验定位 | 推荐重亚硫酸盐扩增靶窗（`hg19` `UTR5_1stExon`） | 标志性 450K 探针 |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **Tier A：PRC2/EZH2 + DNAm 双锁协同靶标** | `ELN` | Adverse (`1.16`) | TCGA[The Cancer Genome Atlas，癌症基因组图谱] `UTR5` SD[Standard Deviation，标准差] 冠军（`0.324`）、MDS[Myelodysplastic Syndromes，骨髓增生异常综合征] 保守（`0.099`）、功能性 EZH2[Enhancer of Zeste Homolog 2，Zeste 增强子同源物 2] 靶标、DAC[Decitabine，地西他滨] 单药 `Q2` 去甲基化仍沉默（`+0.02`）、`UTR5` 高甲基化 OS[Overall Survival，总生存期] HR=`1.60` ($p=0.0184$) | `chr7:73,442,480–73,442,531` (51 bp) | `cg27360098`, `cg23129573`, `cg05822532` |
| **Tier A** | `MLF1` | Adverse (`1.19`) | 经典髓系白血病因子、`Classic_Negative_Coupled`（$\rho_{\text{adj}}=-0.369$）、EZH2 靶标、AML[Acute Myeloid Leukemia，急性髓系白血病] LSC[Leukemia Stem Cell，白血病干细胞] 高甲基化沉默（$\Delta\beta=+0.159, \Delta\text{Expr}=-1.54$）、DAC 单药无响应 | `chr3:158,288,958–158,290,728` (Island/S_Shore) | `cg16627395`, `cg20182358`, `cg17222452` |
| **Tier A** | `SLITRK5` | Adverse (`1.29`) | 双锁靶标中 Meta-Cox HR 最高、`Dual_Opposing_Coupled`、EZH2 靶标、AML LSC 强沉默（$\Delta\beta=+0.139, \Delta\text{Expr}=-3.76$）、体内 AZA[Azacitidine，阿扎胞苷] 显著下调（`-0.45`） | `chr13:88,324,879–88,326,918` (N_Shore/Island) | `cg06682197`, `cg19109538`, `cg07710481` |
| **Tier A** | `MFAP2` | Adverse (`1.22`) | 功能性 EZH2 靶标、AML LSC 极强高甲基化沉默（$\Delta\beta=+0.219, \Delta\text{Expr}=-4.26$）、*DNMT3A* R882H 单细胞启动子显著去甲基化（`-0.086`） | `chr1:17,305,562–17,308,032` (Island/Shore) | `cg04875062`, `cg04236263`, `cg02574421` |
| **Tier A** | `SETBP1` | Adverse (`1.25`) | 经典 AML/MDS/CMML[Chronic Myelomonocytic Leukemia，慢性粒单核细胞白血病] 干性癌基因、EZH2 靶标、`UTR5` 甲基化预测 OS（HR=`0.61`, $p=0.0148$）、*DNMT3A* R882H 单细胞去甲基化（`-0.094`） | `chr18:42,260,234–42,281,171` (Island/Shore) | `cg20127035`, `cg06907842`, `cg05154615` |
| **Tier B：跨 AML/MDS 保守顺式生存开关** | `MPO` | Favorable (`0.83`) | 全基因组最强顺式开关（$\rho_{\text{adj}}=-0.745$，偏 $R^2=55.6\%$）、**甲基化独立预测 OS**（HR=`1.75`, $p=0.0051$）、正常 GMP[Granulocyte-Macrophage Progenitor，粒-单核系祖细胞] 特异性去甲基化激活 | `chr17:56,357,994` (S_Shore, 扩增 ±150 bp) | `cg09421562` |
| **Tier B** | `CD52` | Adverse (`1.18`) | 免疫治疗靶标（阿仑单抗）、$\rho_{\text{adj}}=-0.742$（偏 $R^2=55.0\%$）、**甲基化强预测 OS**（HR=`0.50`, $p=0.00064$）、AML LSC 高甲基化锁定（`+0.246`） | `chr1:26,644,493–26,644,515` (22 bp) | `cg00813993`, `cg16068833` |
| **Tier B** | `CALCRL` | Adverse (`1.38`) | 已知 LSC 耐药受体、Meta-Cox 最高风险比（`1.38`）、$\rho_{\text{adj}}=-0.501$、**甲基化预测 OS**（HR=`0.56`, $p=0.0044$）、体外 DAC `Q1` 顺式激活（`+0.38`） | `chr2:188,269,443–188,312,833` | `cg00449067`, `cg16628093`, `cg21350115` |
| **Tier B** | `IFI44L` | Adverse (`1.17`) | 干扰素/病毒模拟应答开关、$\rho_{\text{adj}}=-0.433$、MDS 高度保守（SD=`0.109`, $\rho=-0.217$）、**甲基化预测 OS**（HR=`0.59`, $p=0.0096$）、体外 DAC `Q1` 强激活（`+0.61`） | `chr1:79,086,197–79,088,769` | `cg27315157`, `cg05696877` |
| **Tier B** | `DPPA4` | Adverse (`1.21`) | 多能干性开关、AML（SD=`0.221`, $\rho=-0.674$）与 MDS（SD=`0.190`, $\rho=-0.388$）双高保守、AML LSC 极强高甲基化锁定（$\Delta\beta=+0.338, \Delta\text{Expr}=-3.92$） | `chr3:109,056,349–109,056,357` (8 bp) | `cg07253829`, `cg00487142` |
| **Tier B** | `HOXA5` | Adverse (`1.21`) | **MDS `CD34+` 甲基化不稳定性冠军**（SD=`0.222`, $\rho_{\text{MDS}}=-0.632$）、AML SD=`0.256`、经典 `HOXA` 簇表观开关 | `chr7:27,183,133–27,183,274` (141 bp Island) | `cg23936031`, `cg02248486`, `cg25866143` |
| **Tier B** | `REC8` | Adverse (`1.28`) | $\rho_{\text{adj}}=-0.665$、AML LSC 最高绝对去/加甲基化跃迁（$\Delta\beta=+0.475, \Delta\text{Expr}=-2.17$） | `chr14:24,641,501–24,641,706` (205 bp Island) | `cg16473141`, `cg18512948` |
| **Tier C：甲基化静态阴性对照** | `DDIT4` | Adverse (`1.34`) | `FDR=1.1e-13`、全周期 `UTR5`/`CGI` 锁定未甲基化（SD=`0.007`）、`TF_Driven_Methyl_Static`、验证非甲基化应激调控通路 | `chr10:74,033,756–74,033,885` (129 bp Island) | `cg18605441`, `cg27106233`, `cg07471565` |
| **Tier C** | `PIM1` | Adverse (`1.22`) | 经典 JAK[Janus Kinase，Janus 激酶]-STAT[Signal Transducer and Activator of Transcription，信号转导与转录激活因子] 靶标、甲基化完全静态（SD=`0.011`）、体内 AZA 显著下调（`-0.43`）但零甲基化变化 | `chr6:37,138,163–37,138,238` (75 bp Island) | `cg16570995`, `cg25155006`, `cg01689029` |

完整 287 个精确探针坐标见：[Candidate_14Genes_CpG_Target_Coordinates_hg19.tsv](file:///d:/onedrive/01-研究/2026-34%20methylation_mRNA/results/step2_candidates/Candidate_14Genes_CpG_Target_Coordinates_hg19.tsv)。

---

## 二、可执行湿实验验证路线图（四模块闭环）

### 模块 1：HMA + EZH2i 协同解锁双锁基因（检验 Tier A 假说）
- **模型选择**：
  - 细胞系：选择具代表性表观驱动背景的 AML/MDS 细胞系：**MOLM-13 / MV4-11**（*MLL*/FLT3 野生型表观背景）、**OCI-AML3**（*DNMT3A* R882C 突变）、**SKM-1 / MDS-L**（高危 MDS/sAML 模型）、**HL-60**（与 `GSE255339` scNMT-seq 直接对齐）。
  - 原代验证：6–10 例初诊原代 AML/高危 MDS 骨髓 `CD34+` 细胞（按 *DNMT3A* vs *IDH1/2-TET2* 分层）。
- **给药设计（4 组 + 细胞毒对照）**：
  1. `DMSO` 溶剂对照；
  2. 低剂量非细胞毒 **HMA 单药**（DAC `100–250 nM` 或 AZA `0.5–1.0 μM`，每日换液持续 72 h）；
  3. **EZH2 抑制剂单药**（Tazemetostat / EPZ-6438 `2–5 μM`，持续 6 天先耗竭 H3K27me3[Histone H3 Lysine 27 Trimethylation，组蛋白 H3 第 27 位赖氨酸三甲基化]）；
  4. **序贯/联合组（EPZ-6438 预处理 72 h → 联合 DAC/AZA 72 h）**；
  5. **阴性细胞毒对照**：低剂量 **AraC**（`IC20–IC30` 浓度），重现 Aim 2 体外对照逻辑，剔除非特异性 DNA 损伤应激基因。
- **核心读出与判定标准**：
  - **靶向重亚硫酸盐测序（Amplicon BS-seq）或焦磷酸测序**：直接检测上表精确 `UTR5_1stExon` 坐标的 CpG 甲基化下降（预期 DAC 单药与联合组在 `ELN`, `MLF1`, `SLITRK5`, `MFAP2` 均实现 $\Delta\beta \le -0.25$）；
  - **ChIP-qPCR / CUT&Tag**：检测同一启动子/5'UTR 区域的 `H3K27me3` 与 `H3K4me3` 富集（预期 DAC 单药后 `ELN`/`MLF1` 仍保留高 `H3K27me3`，而 `EPZ-6438 + DAC` 联合清除双锁并获得 `H3K4me3`）；
  - **RT-qPCR / RNA-seq**：预期 Tier A（`ELN`, `MLF1`, `SLITRK5`, `MFAP2`）在联合组呈现 **Bliss 协同超加性转录变化**；Tier B（`CALCRL`, `IFI44L`）在 DAC 单药即可顺式激活；Tier C（`DDIT4`, `PIM1`）仅响应 AraC/应激且 CpG 甲基化维持 `< 5%`。

### 模块 2：位点特异性表观编辑因果确证（dCas9-TET1 / dCas9-DNMT3A）
- 针对 **Tier B 最强生存开关（`MPO` `chr17:56,357,994`、`CD52` `chr1:26,644,493–26,644,515`、`CALCRL`）** 与 **Tier A 双锁代表（`MLF1`）**，利用 `dCas9-TET1CD`（定向去甲基化，配催化失活 `dCas9-dTET1` 阴性对照）与 `dCas9-DNMT3A-3L`（定向加甲基化），在**不引入全局去甲基化或 ERV[Endogenous Retrovirus，内源性逆转录病毒] 病毒模拟混杂**的条件下，直接证明：
  1. 单独擦除 `CD52` / `CALCRL` / `MPO` 的 `UTR5_1stExon` 甲基化是否足以单向驱动 mRNA 剧烈开关；
  2. 单独擦除 `ELN` / `MLF1` 的 `UTR5` 甲基化在 `H3K27me3` 未清除时是否仍受阻，直至联用 `EPZ-6438` 才完全激活（终极正交证明 Aim 2 `Q2` 双锁机制！）。

### 模块 3：单细胞水平药效嵌合度与逃逸亚群追踪（验证 Aim 2 单细胞结论）
- 在 HL-60 或原代 AML 细胞经 72 h DAC/AZA 处理后，进行 **流式分选（`CD34+CD38-` LSC vs `CD34-` Blast）或单细胞靶向甲基化+转录组测序**，直接追踪 `GSE255339` 发现的“**甲基化保留逃逸细胞（global meth $\approx 0.65$）**”是否富集静止期 `G0` LSC 亚群并伴随较低的 LTR/ERV 激活与较高的 `CALCRL` / `SETBP1` 表达。
