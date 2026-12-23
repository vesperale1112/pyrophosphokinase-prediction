# HPPK 背景与序列调研摘要

**研究对象**：大肠杆菌 K-12 HPPK（folK，UniProt P26281；EC 2.7.6.3）。数据检索日期：2026-12-23。

## 1. 生物学功能与构象催化循环

HPPK 催化细菌叶酸从头生物合成中的焦磷酸基转移：ATP + 6-羟甲基-7,8-二氢蝶呤（HP）→ AMP + 6-羟甲基-7,8-二氢蝶呤二磷酸（HPPP）。反应中心由两个 Mg²⁺ 协调核苷酸磷酸基，随后 HPPP 供下游 DHPS 使用。哺乳动物依赖外源叶酸，缺少这一合成酶，因此 HPPK 是有依据的抗菌药物研究靶点。细菌必需性仍取决于物种和培养条件。

| 催化阶段 | 功能与环区变化 | 实验结构 |
|---|---|---|
| Apo 游离态 | 127 aa 核心保持折叠，Loop 2/3 具内部运动，底物可接近活性中心。 | [1HKA](https://www.rcsb.org/structure/1HKA)，1.50 Å |
| 核苷酸二元态 | MgATP 先结合；Loop 3 可大幅向外移动，Loop 2/3 维持构象可塑性以接纳 HP。 | [1EQM](https://www.rcsb.org/structure/1EQM) MgADP 晶体替代态；[2F65](https://www.rcsb.org/structure/2F65) MgAMPCPP NMR；[1EQ0](https://www.rcsb.org/structure/1EQ0) MgAMPPCP NMR |
| 三元催化态 | HP 后结合，Loop 2/3 重排并包覆底物，Loop 1 参与活性中心组织，两个 Mg²⁺、精确定位的 Arg82/Arg92 等支持磷酸基转移。 | [1Q0N](https://www.rcsb.org/structure/1Q0N) MgAMPCPP + HP，1.25 Å；[1DY3](https://www.rcsb.org/structure/1DY3) ATP + 底物类似物；[3IP0](https://www.rcsb.org/structure/3IP0) MgAMPCPP + 氧化蝶呤 |
| 产物态及释放 | 催化环进一步重排，先后脱离 AMP/HPPP；产物释放构成野生型反应的重要限速步骤。 | [1RAO](https://www.rcsb.org/structure/1RAO) AMP + HPPP 类似物；[1RB0](https://www.rcsb.org/structure/1RB0) 蝶呤二磷酸产物复合物 |

原始结构及动力学文献： [Xiao et al., 1999](https://doi.org/10.1016/S0969-2126(99)80065-3)，[Blaszczyk et al., 2000](https://doi.org/10.1016/S0969-2126(00)00502-5)，[Xiao et al., 2001](https://doi.org/10.1074/jbc.M103837200)，[Blaszczyk et al., 2004](https://doi.org/10.1016/j.str.2004.02.003)，[Yan & Ji, 2011](https://doi.org/10.2174/092986611794654003)。

**3IP0 的特殊性。** 2009 年提交的 0.89 Å 坐标关联 Blaszczyk 等 2003 年研究（[DOI](https://doi.org/10.1021/bi0267994)）。HHR 为 6-羟甲基蝶呤，HHS 为 6-羧基蝶呤，均为 HP 在结晶前孵育过程中产生的氧化衍生物；原文报告约0.50:0.50，现行项目坐标采用 HHS B 0.55、HHR A 0.45。AMPCPP 是 ATP 类似物，坐标含两枚 Mg²⁺。原文显示 Arg92 可从 α-磷酸移向 β-磷酸，Arg82 随后参与 α-磷酸相互作用，提供催化侧链动态协同的结构证据；W89 邻近蝶呤并参与封盖，W89A 使 MgATP/HP 的 Kd 分别增加3倍/6倍，正向/逆向化学步骤速率降低15倍/25倍（[Li et al., 2005](https://doi.org/10.1021/bi0503495)）。R82A/R92A 的化学步骤速率分别下降约380/35,000倍（[Li et al., 2003](https://doi.org/10.1021/bi026800z)），Loop 3 缺失使化学步骤降低约110,000倍（[Blaszczyk et al., 2004](https://doi.org/10.1021/bi036053l)）。封盖可能限制水进入，但不能把防止 ATP 水解归因于 W89 单独作用。HHS 是本项目的姿态参照，不能直接当作天然 HP 的反应性底物。

**动态证据。** [Lescop et al., 2009](https://doi.org/10.1021/bi8016262) 的 ¹⁵N 弛豫结果显示，核苷酸结合后的环区运动仍然活跃，三元复合物形成后明显减弱，仍保有催化相关局部可动性。Apo 的弱峰支持 Loop 2/3 的 ms 交换；[Gao et al., 2015](https://doi.org/10.1021/acs.biochem.5b01012) 的 MD 进一步显示多种开启程度可在 Apo 中访问。二者分别为实验和模拟证据，未直接测得本项目所设几何口袋命中的自由能势垒。[单分子 FRET](https://doi.org/10.1021/ja204644y) 也支持多步骤环门控动力学。

## 2. UniProt、保守性及结构数据库统计

[P26281](https://www.uniprot.org/uniprotkb/P26281/entry) 为 159 aa 翻译序列并明确记录 initiator methionine removed，成熟蛋白为 158 aa（THR1–TRP158）；项目残基编号等于 UniProt 编号减 1。家族 Pfam PF01288、InterPro IPR000550 与 IPR035907；核心为 αβα 三层折叠。跨物种同源代表包括 Francisella tularensis 的 HPPK-DHPS 融合蛋白 [3MCO](https://www.rcsb.org/structure/3MCO) 和植物双功能 HPPK/DHPS（[结构研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC9284294/)）。

本次下载 UniProt reviewed 且 EC=2.7.6.3 的 41 条序列。按成熟参考序列进行半全局参考锚定比对（匹配 +3、错配 −1、线性 gap −3；目标两端延伸免费；过滤覆盖率 <80%、以158为分母一致率 <25%及完全重复的投影序列），保留 31 条唯一序列投影。一致率以各位点非 gap 序列为分母，归一化 Shannon 保守性 C=1−H/log(20)。结果为独立小型家族样本，未复用组内 16,384 条 MSA，也不等同于 ConSurf 进化速率。

| 区段 | 平均与 E. coli 一致率 | 平均 C |
|---|---:|---:|
| 127 aa 核心 | 40.27% | 0.4962 |
| 14 口袋残基 | 71.30% | 0.7988 |
| Loop 1 | 48.46% | 0.6732 |
| Loop 2 | 40.86% | 0.4995 |
| Loop 3 | 62.08% | 0.6272 |

N55、R92、D95、D97 在 31 条有效序列中均一致；Y53 多为 Phe，体现芳香性质保守；F123 在覆盖该位点的 28 条中均一致。口袋残基与核心平均一致率之差为 31.03 个百分点，但两集合重叠且样本存在谱系偏倚。支持进化信息可能帮助定位关键侧链；不同模型的训练范式和原生精度也是混杂变量，不能单独归因于 MSA。

**Foldseek 实测同源搜索。** 使用公开 1HKA 链 A 坐标，PDB100 数据库、3Di+AA 模式（ticket TBWeIOrhOb5hsr2iiBLzhWJvQc_rutsgNWXbig），获得661条链/装配体命中，按 E≤10⁻⁵、参考跨度覆盖≥80%筛得42条。代表性同源物：金黄色葡萄球菌 [4CYU-B](https://www.rcsb.org/structure/4CYU)（35.6%序列一致，覆盖99.37%，E=1.147×10⁻¹⁴）；F. tularensis HPPK-DHPS [3MCO-A](https://www.rcsb.org/structure/3MCO)（31.0%，98.73%，E=1.393×10⁻¹²）；拟南芥融合酶 [7MPY-B](https://www.rcsb.org/structure/7MPY)（31.6%，93.67%，E=1.17×10⁻¹⁰）。这些远缘结构命中支持家族折叠的跨物种保守性。命中数包含同一 PDB 的不同装配体或链。

**PDB 实测统计。** 从 P26281 的 UniProt PDB 交叉引用筛得 56 个 X-ray 条目，逐一读取 RCSB entry JSON，结合标题和 bound component 信息判定有机底物/产物/类似物/抑制剂。42/56（75.00%）为有机配体复合物；12/56（21.43%）为 Apo 题名或无有机配体；2/56（3.57%）为仅金属或结晶组分配位。包含野生型及突变体、抑制剂研究的重复结构；复合物占优说明已解析结构的实验条件存在取样偏差，但不能据此声称模型训练集中 Holo 精确占比或实际溶液平衡占比。详见 `pdb_classification.csv`。

## 3. 可直接用于讨论的证据链

- **构象选择与诱导契合。** [Hammes et al., 2009](https://doi.org/10.1073/pnas.0907195106) 提供两种路径可并存的动力学框架。结合 FigS1 的 ATMOS AF3 起点29.8%和1HKA起点0%严格命中差异，可讨论起点依赖及有限采样的构象覆盖；没有动力学或自由能标定，不能把差异量化为能垒。FigS2 的 ASN55/ARG92 柔性对接改善表明侧链重排有利于恢复 HHS 姿态，与诱导契合相容，不能单独证明真实结合顺序。
- **隐藏口袋。** [Cimermancic et al., 2016](https://doi.org/10.1016/j.jmb.2016.01.029) 提出 CryptoSite 基准和隐藏位点预测方法；[Beglov 等对隐藏位点结构成因的研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5899430/) 讨论环移动、侧链遮挡及开放程度不足等原因。已核对原文补充材料 Table S1（[原文及附表 PDF，第36页](https://salilab.org/pdf/Cimermancic_JMolBiol_2016.pdf#page=36)）：训练集确实收录 1HKA-A/3IP0-A/HHS，158 aa，原基准定义17个隐藏位点残基，留一交叉验证 AUC 为0.80；项目采用独立的5 Å 14残基口袋定义，两个计数应分别报告。原文 Figure 3 对比中 fpocket 仅检测到约45%的隐藏位点残基。fpocket 基于几何 α 球识别空腔，表面槽、口袋匹配和体积排序可能受构象形状影响（[fpocket](https://doi.org/10.1186/1471-2105-10-168)）；体积、HHS 位点匹配、RMSD 和冲突分开解释。
- **无辅因子局限。** 3IP0 具有 MgAMPCPP/HHS 的联合结合条件，纯蛋白采样及仅 HHS 对接省略了核苷酸、金属和水介导互作。BioEmu2 含 HHS 消融的严格命中率 80%（20/25）与 Apo 43.2%（216/500）支持后者作为机制讨论线索，但样本数不同且为计算样本，不能证明生化协同效应的定量大小。

小组数值可核对 [主模型统计](https://github.com/vesperale1112/pyrophosphokinase-prediction/blob/main/results/tables/model_summary.csv)、[构象消融](https://github.com/vesperale1112/pyrophosphokinase-prediction/blob/main/results/ablations/ablation_summary.csv) 与 [柔性对接消融](https://github.com/vesperale1112/pyrophosphokinase-prediction/blob/main/results/ablations/docking_flex_ablation_summary.csv)。

**分析范围与复现。** 实际完成 UniProt 家族参考比对和 RCSB 条目统计；Foldseek 已完成，结果见 `foldseek_hits.csv`。PSI-BLAST 2.17.0+ 已针对41条 Swiss-Prot HPPK 审校序列建库运行：E值及纳入阈值均0.001，最多3轮，第2轮收敛，获得38条唯一命中；31条保守性计算序列均在 PSI-BLAST 命中中。代表性序列：H. influenzae P43777（56.774%一致率、98%覆盖，E=2.14×10⁻⁷⁰）；A. thaliana Q1ENB6（37.984%、82%、E=7.31×10⁻⁶⁰）；酿酒酵母 P53848（31.250%、97%、E=1.25×10⁻⁵⁴）。本次搜索范围为审校家族子库，不能视为全 nr 扫描。命中与 PSSM 分别见 `psiblast_hits.tsv`、`psiblast_pssm.txt`。仓库 HPPK.fasta、UniProt 成熟序列及 1HKA PDB SEQRES 链 A 逐字符一致。保留 `analyze.py`、原始 FASTA/JSON、全长逐位点结果和筛选日志。正式报告引用文献请使用同目录 `references.bib`。课程第 29 页 Mad2 引文与 HPPK 无关，勿引用。
