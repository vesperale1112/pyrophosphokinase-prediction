# HPPK 动态构象预测与隐藏口袋验证

本组用 7 个主模型对同一条 158 aa 的大肠杆菌 HPPK 序列做无配体预测，比较各组能否得到接近 3IP0 的喋呤结合口袋，再用 HHS 对接检验结合姿态。分工与报告安排见 [plan.md](plan.md)，课程任务见 [introduction.pdf](introduction.pdf) 第 28–30、32 页。

**主实验目标为 1850 帧，最多交付 72 个受体。** [配置](configs/project_config.yaml) 中的 7 个主模型各选最多 10 个代表构象，另加 1HKA 和去配体 3IP0 两个晶体对照。BioEmu2 的无模板 Apo 静态预测（`bioemu2_static`，`predict_structure`，25 帧）和 Apo 平衡采样（`bioemu2`，500 帧）分开统计、各自选样和对接。

**另有 2 组独立消融对照**，只用于构象和机制讨论，不进入主表或对接。

- `atmos_1hka_init`（500 帧）从 1HKA 出发，与 AF3 起点的主组 `atmos`（500 帧）比较起点敏感性。两组均加载相同的 16,384 条 MSA，仅 `atmos` 进入对接。
- `bioemu2_holo`（25 帧）在平衡采样时加入 HHS，单独存放，仅作共折叠对照。

**交付进度以文件为准。** 对照各组的[运行记录](data/ensembles/)与本地 PDB 数量判断采样进度。实际可对接的受体以[对接清单](data/selected_for_docking/manifest.csv)为准，清单只有两行时仅可用两个晶体对照。

## 从哪里开始

| 你负责的工作 | 先读 | 交付物 |
| --- | --- | --- |
| 了解课题、出图或统稿 | [项目总览](docs/01_project_overview.md) 和 [分工方案](plan.md) | 组内计划为 5 图 + 1 表，正文控制在 5000 字以内 |
| 在各自服务器跑模型 | [采样与验收规范](docs/02_model_sampling_spec.md) | 本地全量 PDB 和对应的 `run_metadata.json` |
| 整理预测结果发给王玺然 | [预测构象整理与汇总交付指南](docs/02b_ensemble_handoff_guide.md) | 顶层为 `<model_id>/` 的 `.tar.gz` 验收包（含 PDB、`run_metadata.json`、`source_manifest.csv`、`sha256sums.txt`）发给王玺然；Git 只提交 `run_metadata.json` |
| 汇总 7 个主模型 | [阶段 3 指标与脚本](docs/03_ensemble_analysis_spec.md) 和 [配置](configs/project_config.yaml) | [统计表](results/)、对齐的代表构象和 `manifest.csv` |
| 准备 HHS 和对接 | [对接接口](docs/04_docking_interface_spec.md) 和 [受体清单](data/selected_for_docking/manifest.csv) | 按 [模板](results/docking/docking_summary_template.csv) 回填 `results/docking/docking_summary.csv` |

协作大模型先读 [AGENTS.md](AGENTS.md)。运行命令前请切换到仓库根目录。

## 目录和 Git 边界

| 路径 | 用途与版本管理 |
| --- | --- |
| [data/raw/](data/raw/) | 两个原始 PDB、HHS 的 CCD 定义与理想结构、统一 FASTA、清洗结构、晶体配体、口袋定义和参考指标 |
| [configs/project_config.yaml](configs/project_config.yaml) | 统一管理模型 ID、数量、残基、阈值、路径和筛选配额 |
| [scripts/](scripts/) | `00` 重建基准，`01`–`05` 分步分析，`run_pipeline.py` 串联阶段 3，`06_analyze_ablations.py` 生成独立消融对照统计，`utils/` 放通用结构工具（`utils_structure.py`）与格式转换脚本（如 `af3_cif_to_pdb.py`） |
| [data/ensembles/](data/ensembles/) | 通过组内文件传输汇总原始帧。Git 只保留说明、占位和模型运行记录 |
| [data/selected_for_docking/](data/selected_for_docking/) | 保留两个晶体对照、7 个主模型目录、精选受体及来源清单 |
| [results/](results/) | 保留正式汇总表、聚类输出及独立消融对照轻量表（[results/ablations/](results/ablations/README.md)）。试跑、fpocket 工作文件和对接姿态只在本地使用 |
| [docs/](docs/) | 按任务拆分的操作与报告规范 |

各模型的代码、权重和独立运行环境留在算力服务器。新克隆的仓库没有全量构象，可以先重建参考数据、检查对照。复现主表需要收到 7 个主模型的原始帧。

## 快速运行

在 `dev` 或同等 Python 环境中安装 [依赖](requirements.txt)。正式测量外部口袋体积和成药性时，需让 [fpocket](https://github.com/Discngine/fpocket#using-conda) 在 PATH 中可用。

```bash
conda activate dev
python -m pip install -r requirements.txt
conda install -c conda-forge fpocket
```

**基准已随仓库提供。** 仅在需要重建时运行 `python scripts/00_prepare_reference.py`。加 `--download` 会从 RCSB 补齐缺失的原始 PDB、HHS.cif 和 HHS_ideal.sdf。重建会写回 FASTA、清洗结构、对照和参考 JSON。

**组员先试 10 帧。** 以 AlphaFold3 为例，文件放在 `data/ensembles/alphafold3/`，从 `alphafold3_frame_0001.pdb` 开始。确认质检为 `10/10` 且报告无异常，再放量。

```bash
python scripts/01_validate_ensembles.py --models alphafold3
python scripts/run_pipeline.py --models alphafold3 --skip-fpocket --no-export
```

上述命令默认输出到 Git 忽略的 `results/preview/`。质检明细见 `tables/validation_report.csv`。只有试车数据时，请持续使用分模型命令。

**全组汇总。** 确认 7 个主模型的正式输入及运行记录齐备后执行以下命令。默认会重写正式结果和对接清单。任一主模型没有本地 PDB 时，流水线自动进入预览模式。

```bash
python scripts/run_pipeline.py
```

交付前核对 `results/tables/model_summary.csv` 的状态、有效数、入选数，再核对清单中的来源和受体路径。退出码 0 只说明脚本执行完毕。

## 参考值与解释

全组唯一输入为 [HPPK.fasta](data/raw/HPPK.fasta)，从 THR 1 到 TRP 158，不另加起始 Met。参考数据见 [reference_report.json](data/raw/reference_report.json)、[pocket_motif.json](data/raw/pocket_motif.json) 和 [口袋实测表](results/fpocket/pocket_metrics.csv)。

| 1HKA 与 3IP0 的比较 | 实测结果 |
| --- | --- |
| 127 个刚体核心残基 Cα 对齐 | RMSD 0.442 Å |
| 全部 158 个残基分别作全局拟合 | Cα 1.8565 Å，主链 1.8289 Å |
| 14 个口袋残基，核心对齐 | 对称感知重原子 4.643 Å，主链 3.259 Å |
| 同一口袋局部拟合 | 按原子名匹配的重原子 RMSD 3.820 Å |
| Loop 2、Loop 3，核心对齐 | 对称感知重原子 RMSD 分别为 5.515 Å 和 8.264 Å |
| 对接盒子，3IP0 坐标系 | HHS 质心为 [-5.069, 6.965, 8.024] Å，三边各 20 Å |

本项目用“开口命中”指满足预设几何条件的 **Holo 样口袋**。3IP0 中两条环向内包覆 HHS，1HKA 中环更外展。内置埋藏格点体积与 fpocket 匹配口袋体积的对照排序不同，报告中请分别标注。仅凭体积或预测对接得分无法确定实际结合能力。
