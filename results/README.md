# 结果文件与使用顺序

正式阶段 3 输出由 `python scripts/run_pipeline.py` 统一生成。预览使用相同子目录结构，默认位于 Git 忽略的 `results/preview/`，每次试跑会重写其中的同名文件。

| 路径 | 内容与用途 |
| --- | --- |
| `tables/validation_report.csv` | 每个输入 PDB 的质检结果，失败原因见 `issues` |
| `tables/rmsd_metrics.csv` | 双参考 RMSD、门控距离、回转半径和核心偏移警告 |
| `tables/per_frame_metrics.csv` | 有效帧与两对照的合并表，可按 `model_id`、`frame_id` 关联其他表 |
| `tables/model_summary.csv` | 模型状态、计数、命中率、等量比较与可用的效率记录 |
| `tables/bootstrap_n100.csv` | 每轮无放回子采样的最优值和命中率，样本量不足的组无明细 |
| `clustering/pca_projection.csv`、`clustering/pca_variance.json` | 坐标投影、拟合来源和解释方差 |
| `clustering/cluster_assignments.csv`、`clustering/cluster_summary.csv` | 逐帧簇标签、簇大小和中心帧 |
| [fpocket/pocket_metrics.csv](fpocket/pocket_metrics.csv) | 初始只含两个晶体对照的实测结果。正式汇总时会更新为两对照和模型有效帧 |
| [docking/](docking/README.md) | 阶段 4 刚性对接正式汇总（`docking_summary.csv`、`docking_interaction_details.csv`）、72 受体轻量化配体 SDF（`rigid_top1_ligands.sdf`、`rigid_best_rmsd_ligands.sdf`）及 9 组刚性/柔性代表复合物与 PyMOL 脚本（`best_poses/`、`best_poses_flex/`） |
| [ablations/](ablations/README.md) | 独立消融对照轻量表：阶段 3 消融（`atmos_1hka_init`、`bioemu2_holo`）及阶段 4 柔性侧链对接消融（`docking_flex_ablation*.csv`），不修改主表 |

对接时按 [manifest.csv](../data/selected_for_docking/manifest.csv) 取受体。中间工作目录 `results/docking/work/`（`.pdbqt`、原始 9 姿态输出与日志）留在本地由 Git 忽略；精选代表复合物与轻量配体 SDF 已随仓库提交，可直接用于阶段 5 作图与 PyMOL 展示。
