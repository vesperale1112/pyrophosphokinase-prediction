# 阶段 4 分子对接结果与可视化素材目录 (`results/docking/`)

本目录存放阶段 4 AutoDock Vina（1.2.7）`HHS` 分子对接的**正式汇总表、逐姿态互作明细、轻量化配体 SDF 以及精选 3D 复合物与 PyMOL 检查脚本**，支持直接基于本 Git 仓库完成全部阶段 5 定量出图与 PyMOL 3D 展示。所有中间产物（`.pdbqt`、原始 Vina 9 姿态输出与日志）保留在本地 `work/` 目录并由 `.gitignore` 忽略。

## 文件清单

| 路径 | 规模 | 内容与用途 |
| --- | :---: | --- |
| [docking_summary.csv](docking_summary.csv) | 72 行 | **阶段 4 刚性对接正式主表**（2 晶体对照 + 7 主模型共 70 受体，严格对齐 `data/selected_for_docking/manifest.csv`） |
| [docking_interaction_details.csv](docking_interaction_details.csv) | 72 行 | 全部 9 姿态打分/RMSD 序列、`TYR53`/`PHE123` π–π 几何、`LEU45`/`TRP89` 封盖距离及逐条氢键明细（供定量作图） |
| [rigid_top1_ligands.sdf](rigid_top1_ligands.sdf) | 72 构象 | 全部 72 个受体的刚性 Top-1 对接 `HHS` 配体（处于 `3IP0` 统一坐标系，可与 `data/selected_for_docking/` 中任意受体直接叠合） |
| [rigid_best_rmsd_ligands.sdf](rigid_best_rmsd_ligands.sdf) | 72 构象 | 全部 72 个受体在 9 个姿态中最小 RMSD 的 `HHS` 配体（可用于展示 `AF3` Mode #2 `0.86 Å`、`BioEmu2-static` Mode #4 `0.68 Å` 等亚埃级次优姿态） |
| [best_poses/](best_poses/) | 9 组复合物 | 刚性对接代表复合物（`.pdb` + `.sdf`，含 2 晶体对照 + 7 主模型各 1 个最佳 Top-1 姿态）及一键脚本 [inspect_best_poses.pml](best_poses/inspect_best_poses.pml) |
| [best_poses_flex/](best_poses_flex/) | 9 组复合物 | 柔性侧链消融（`-f A:55,A:92`，零真值泄漏）诱导契合后代表复合物（含旋转后的 `ASN 55`/`ARG 92` 侧链新坐标 + 对接 `HHS`）及一键脚本 [inspect_flex_ablation.pml](best_poses_flex/inspect_flex_ablation.pml) |

> 柔性侧链消融的完整 37 受体配对定量表与分模型汇总位于 [results/ablations/docking_flex_ablation.csv](../ablations/docking_flex_ablation.csv) 和 [results/ablations/docking_flex_ablation_summary.csv](../ablations/docking_flex_ablation_summary.csv)。

## PyMOL 快速可视化指南

在对应目录中启动 PyMOL（确保相对路径正确加载 `data/raw/3IP0_protein_clean.pdb` 与 `HHS_crystal.pdb`）：

```bash
# 1. 查看刚性对接最佳代表构象（默认开启 3IP0 真值 + 3IP0 重对接 + BioEmu2-static Top-1 命中）
cd results/docking/best_poses
pymol inspect_best_poses.pml

# 2. 查看柔性侧链诱导契合消融（默认开启 3IP0 真值 + AF3 sel05 翻转前 Apo ASN55 + 诱导契合后 0.82 A 复合物）
cd results/docking/best_poses_flex
pymol inspect_flex_ablation.pml
```

在 PyMOL 右侧对象栏中，点击对应 `pose_*` / `flex_*` 与 `hbond_*` 对象即可逐一切换展示各模型与晶体真值的叠合效果。

## 复现方式

```bash
conda activate relax
python scripts/08_run_docking.py
python scripts/09_flex_docking_ablation.py --panel best_plus_medoid --flex-residues A:55,A:92
```
