# 文献、序列和结构数据库补充分析

本目录用于报告背景、讨论及序列辅助证据，不修改主模型、原始构象和对接数据。统稿请从 [05_literature_review.md](../../docs/05_literature_review.md) 和 [正文素材](../../docs/05a_report_text.md) 开始。结果冻结日期为 2026-12-23。

## 文件使用

| 路径 | 内容 |
|---|---|
| `background_and_sequence.md` | 完整文献证据、数据库统计、检索及报告解释 |
| `figure_evidence.csv` | 5 张主图、3 张补充图及 Table 1 与文献证据对照 |
| `residue_function_conservation.csv` | 14 个口袋残基、补充催化位点 Arg82 与 Loop 1/2/3 功能、突变及保守性 |
| `conservation_all_positions.csv`、`analysis_summary.json` | 158 位点的覆盖、一致率、归一化熵保守性和分区平均值 |
| `reference_aligned.fasta`、`homolog_screen.csv` | 参考锚定投影序列、41 个候选同源序列的保留状态 |
| `psiblast_hits.tsv`、`psiblast_pssm.txt` | NCBI PSI-BLAST 2.17.0+ 输出，第 2 轮收敛、38 个命中 |
| `foldseek_hits.csv` | PDB100 的 661 个查询匹配；按 E≤10⁻⁵、参考跨度≥80% 筛出 42 个链/装配体匹配 |
| `pdb_classification.csv` | P26281 X-ray 交叉引用的 56 个条目、分类依据和 RCSB 链接 |
| `references.bib`、`doi_audit.csv` | 35 项参考记录及来源、DOI 核查状态。其中 BioEmu2 的 arXiv DOI 注册待完成，UniProt 条目无独立论文 DOI |
| `source_data/` | 公开序列/注释及所需元数据快照、文献位点证据。Foldseek 原始返回的目标坐标未提交，仅保留重建汇总所需字段 |

## 复现步骤

从仓库根目录执行。Python 3.12 与 PyYAML 均可使用项目现有环境。脚本从 `configs/project_config.yaml` 读取成熟 FASTA 路径和 14 位点、环区编号，并与 `data/raw/pocket_motif.json` 对照。

```bash
python scripts/literature/analyze_conservation.py --output-dir results/preview/literature
```

脚本复现筛选日志、参考投影、158 位点和关键位点表、分区统计、PDB 分类与 Foldseek 汇总。`results/preview/` 已被 `.gitignore` 忽略，可用于独立检查。

安装 NCBI BLAST+（本次使用 2.17.0+），在同一冻结子库运行：

```bash
bash scripts/literature/run_psiblast.sh
```

预计两轮收敛且每轮 38 个命中，BLAST 临时数据库位于临时目录。该搜索采用审校 HPPK 家族子库，不能当作全 nr 搜索。

Foldseek 的实际查询以仓库 `data/raw/1HKA.pdb` 对应公开 1HKA 链 A 为输入，使用 PDB100，mode=3diaa；查询 ID 记于 `source_data/foldseek_ticket.json`。公共服务数据库会更新，冻结的 `foldseek_alignment_snapshot.json` 用于准确复现提交时的结果。若需重新搜索，可使用 [Foldseek 服务](https://search.foldseek.com/search) 上传公开基准 1HKA，选择 PDB100、3Di+AA 模式；新结果应单独保留并注明日期。

## 数据来源与计算口径

- [UniProt P26281 条目 JSON](https://rest.uniprot.org/uniprotkb/P26281.json) 与 [reviewed=true AND EC=2.7.6.3 的 FASTA](https://rest.uniprot.org/uniprotkb/stream?query=%28reviewed%3Atrue%29%20AND%20%28ec%3A2.7.6.3%29&format=fasta)，冻结 41 条候选。仓库 FASTA 等于 UniProt 序列去除起始 Met 后的成熟序列。
- 参考锚定比对采用半全局 DP，匹配 +3、错配 −1、线性 gap −3；目标端延伸免费。投影去掉目标插入列并以 `-` 表示参考位点缺失。保留覆盖率 ≥80%、以参考全长为分母的一致率 ≥25%、相同投影去重的 31 条。全 31 条均为 PSI-BLAST 最终命中；FASTA 额外的首行参考序列用于展示，统计不重复计入。
- 逐位点使用非 gap 的序列作分母，参考一致率为参考氨基酸频数除以覆盖数；熵保守性为 1−H/log(20)。分区平均值不含谱系加权或假设检验，区段存在重叠。
- PDB 集合以冻结 UniProt 交叉引用的 X-ray 条目为分母（56）。逐条从 `https://data.rcsb.org/rest/v1/core/entry/<PDB ID>` 下载元数据，结合标题和 `nonpolymer_bound_components` 分类。`source_data/pdb_entry_snapshot.json` 保留逐条原始分类字段和查询 URL。Apo 类包含明确 Apo 题名及无有机配体记录；`metal_only` 为仅金属/结晶助剂且无明确 Apo 题名的记录。统计有机配体复合物 42、Apo 或无有机配体 12、金属/结晶组分 2。包括野生型、突变体、抑制剂、不同产物及重复研究记录，不能推导晶体构象平衡或训练集真实比例。
- 单点突变功能说明是人工文献与结构核查，不是由保守性计算推出。Y53A、N55A、F123A、D95A、D97A 等条目中未找到已核实的酶活数值，表中仅记录结构证据；定量速率来自原始论文。
- CryptoSite 原始 [Table S1](https://salilab.org/pdf/Cimermancic_JMolBiol_2016.pdf#page=36) 确认收录 1HKA-A/3IP0-A/HHS，基准标记17个残基，项目按 HHS 5 Å 主口袋定义使用14个残基。不要互换。

参考文献核查来自 Crossref、PubMed、期刊、RCSB 与 arXiv 官方页面。`doi_audit.csv` 保存逐条核查来源与状态。报告引用时优先用 BibTeX 键；若后续论文出版状态改变，应更新书目而保留统计日期。
