# 独立消融对照轻量结果目录 (`results/ablations/`)

本目录存放 2 组**独立消融对照**的轻量统计与配对对比结果，由 [06_analyze_ablations.py](../../scripts/06_analyze_ablations.py) 按与阶段 3 完全一致的指标口径（质检、双参考对称感知 RMSD、内置 HHS 埋藏几何、`fpocket 4.2.4`、严格/宽松开口命中条件、主组 PCA 只读投影与 N=100 子采样）生成。

> **严格边界**：两组对照不在 [project_config.yaml](../../configs/project_config.yaml) 的 7 个主模型列表中，不参与主组 PCA 拟合、不进入 `results/tables/model_summary.csv` 主表，也不进入阶段 4 分子对接（`data/selected_for_docking/`）。本目录仅提交轻量 CSV 与说明，不提交任何原始 PDB 或轨迹文件。

## 对照组说明

1. **`atmos_1hka_init`（500 帧）**：ATMOS 从 Apo 晶体 `1HKA_clean.pdb` 出发，与 AF3 起点的主组 `atmos` 使用完全相同的权重、16,384 条 MSA、种子 `101–105` 与采样计划，用于检验连续轨迹模型的**起始结构敏感性**。
2. **`bioemu2_holo`（25 帧）**：BioEmu2 平衡采样时加入共折叠配体 `HHS`（5 种子 `101–105` × 5 帧），与主组 `bioemu2`（Apo 平衡，500 帧）及 `bioemu2_static`（Apo 静态，25 帧）对比，用于量化**配体诱导契合效应**及共折叠配体姿态准确度。
3. **柔性侧链 Vina 对接消融（`--flex A:55,A:92`，37 受体）**：不修改阶段 4 刚性主表 [docking_summary.csv](../docking/docking_summary.csv)，使用 Meeko `-f A:55,A:92` 仅放开 `ASN 55` 与 `ARG 92` 侧链旋转（零真值泄漏），在 2 个晶体对照及 7 个主模型各自无偏预选的 5 个代表构象（`sel01_cluster_medoid_c1` + `sel04–sel07_best_pocket_rmsd`）上检验 Apo 侧链诱导契合瓶颈。

## 文件清单

| 文件 | 内容与用途 |
| --- | --- |
| [ablation_summary.csv](ablation_summary.csv) | 两组消融对照的汇总指标（含双参考 RMSD、严格/宽松命中率、N=100 bootstrap、`fpocket` 匹配率与运行效率） |
| [ablation_per_frame_metrics.csv](ablation_per_frame_metrics.csv) | 525 帧逐帧完整指标（含内置几何、`fpocket 4.2.4`、来源种子/步号，以及在主组 5-PC 空间上的只读投影 `primary_pc1..5`） |
| [ablation_bootstrap_n100.csv](ablation_bootstrap_n100.csv) | `atmos_1hka_init` 的 100 轮 N=100 无放回子采样明细（`bioemu2_holo` 为 25 帧，不适用） |
| [atmos_init_seed_comparison.csv](atmos_init_seed_comparison.csv) | `atmos`（AF3 起点）与 `atmos_1hka_init`（1HKA 起点）在 5 个配对种子及汇总上的对比（含前 10 帧与后 10 帧中位 Pocket RMSD 漂移） |
| [bioemu2_holo_ligand_metrics.csv](bioemu2_holo_ligand_metrics.csv) | `bioemu2_holo` 25 帧共折叠 `HHS` 配体相对晶体 `HHS_crystal.pdb` 的质心偏移与对称感知重原子 RMSD（允许羧基 `O6A`/`O6B` 互换） |
| [bioemu2_mode_comparison.csv](bioemu2_mode_comparison.csv) | BioEmu2 三种模式（`bioemu2_static`、`bioemu2`、`bioemu2_holo`）并排对比表 |
| [docking_flex_ablation.csv](docking_flex_ablation.csv) | 阶段 4 柔性侧链对接消融（`-f A:55,A:92`，无真值泄漏）逐受体刚性 vs 柔性配对表（37 个受体：2 晶体对照 + 7 模型各自 `sel01` 与 `sel04–sel07`，含 `ASN 55` 自主翻转与 `ARG 92` 侧链 RMSD 变化及互作恢复） |
| [docking_flex_ablation_summary.csv](docking_flex_ablation_summary.csv) | 柔性侧链对接消融的分模型汇总对比表（刚性 vs 柔性 Top-1 命中率、RMSD 变化、`ASN 55` 翻转率与互作恢复） |

## 复现方式

在收到本地 `data/ensembles/atmos_1hka_init/`、`data/ensembles/bioemu2_holo/`（以及共折叠配体原始轨迹 `data/ensembles/_colab_work/bioemu2_controls/bioemu2_holo/`）并完成正式阶段 3 主流程后运行：

```bash
conda activate dev
python scripts/06_analyze_ablations.py
```

在完成正式阶段 4 刚性对接（`python scripts/08_run_docking.py`）后，运行柔性侧链对接消融（不修改主表 `results/docking/docking_summary.csv`）：

```bash
conda activate relax
python scripts/09_flex_docking_ablation.py --panel best_plus_medoid --flex-residues A:55,A:92
```
