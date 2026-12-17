# 全量原始构象输入目录 (`data/ensembles/`)

本目录存放 7 个主模型的原始构象（目标共 1850 帧）和 2 组独立消融对照。`scripts/run_pipeline.py` 按[配置文件](../../configs/project_config.yaml)中的 `models` 分析和筛选主组。

## Git 追踪规则
- **已被 `.gitignore` 忽略**：各输入目录内除占位和运行记录外的文件都留在本地，包括压缩构象、轨迹和日志。
- **纳入 Git 追踪**：各组子目录下的 `run_metadata.json` 记录运行效率和超参。阶段 3 和报告表 1 只汇总主组。

## 主模型目录与文件命名规范
请将各自生成的全原子 PDB 放入对应子目录，并统一按 `<model_id>_frame_0001.pdb` 格式命名：

| 子目录 (`model_id`) | 模型 | 负责人 | 目标数量 | 示例文件名 |
| :--- | :--- | :--- | :---: | :--- |
| `alphafold3/` | AlphaFold3 | 王玺然 | 25 | `alphafold3_frame_0001.pdb` |
| `bioemu2_static/` | BioEmu2 无模板 Apo 静态预测（`predict_structure`） | 王玺然 | 25 | `bioemu2_static_frame_0001.pdb` |
| `bioemu2/` | BioEmu2 Apo 平衡采样 | 王玺然 | 500 | `bioemu2_frame_0001.pdb` |
| `atmos/` | ATMOS（AF3 起点，使用 MSA） | 王玺然 | 500 | `atmos_frame_0001.pdb` |
| `af_cluster/` | AF-Cluster | 甘涵文 | 100 | `af_cluster_frame_0001.pdb` |
| `idpfold2/` | IDPFold2 + CG2ALL | 甘涵文 | 500 | `idpfold2_frame_0001.pdb` |
| `alphaflow/` | AlphaFlow-MD | 成继来 | 200 | `alphaflow_frame_0001.pdb` |

## 独立消融对照

两组均由王玺然完成，单独存放，仅用于构象和机制讨论，不计入主表或对接。

- `atmos_1hka_init/`（500 帧）从 `data/raw/1HKA_clean.pdb` 出发，与 `atmos/` 比较起点敏感性。
- `bioemu2_holo/`（25 帧）在平衡采样时加入 HHS，仅作共折叠对照。

## 主模型交付

> 详细交付验收标准（单蛋白链、链 ID 必须为 `A`、残基编号 `1–158`、全原子含侧链、Smoke Test 检查项等）请见 [docs/02_model_sampling_spec.md](../../docs/02_model_sampling_spec.md)。
>
> **向汇总负责人（王玺然）整理打包与发包操作步骤**（`.tar.gz` 压缩包目录树、`source_manifest.csv`、`sha256sums.txt`、打包命令与 Git 边界）请直接按 [docs/02b_ensemble_handoff_guide.md](../../docs/02b_ensemble_handoff_guide.md) 执行。
