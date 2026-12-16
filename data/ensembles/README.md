# 全量原始构象输入目录 (`data/ensembles/`)

本目录用于本地存放 6 个模型的全量采样构象（目标为 1825 个全原子 PDB），供 `scripts/run_pipeline.py` 统一分析与筛选。

## Git 追踪规则
- **已被 `.gitignore` 忽略**：各输入目录内除占位和运行记录外的文件都留在本地，包括压缩构象、轨迹和日志。
- **纳入 Git 追踪**：每个模型子目录下的 `run_metadata.json`（运行效率日志与超参记录）会提交到仓库，供阶段 3 计算单位时间效率和生成报告表 1。

## 目录与文件命名规范
请将各自生成的全原子 PDB 放入对应子目录，并统一按 `<model_id>_frame_0001.pdb` 格式命名：

| 子目录 (`model_id`) | 模型 | 负责人 | 目标数量 | 示例文件名 |
| :--- | :--- | :--- | :---: | :--- |
| `alphafold3/` | AlphaFold3 | 王玺然 | 25 | `alphafold3_frame_0001.pdb` |
| `bioemu2/` | BioEmu2 | 王玺然 | 500 | `bioemu2_frame_0001.pdb` |
| `atmos/` | ATMOS | 王玺然 | 500 | `atmos_frame_0001.pdb` |
| `af_cluster/` | AF-Cluster | 甘涵文 | 100 | `af_cluster_frame_0001.pdb` |
| `idpfold2/` | IDPFold2 + CG2ALL | 甘涵文 | 500 | `idpfold2_frame_0001.pdb` |
| `alphaflow/` | AlphaFlow-MD | 成继来 | 200 | `alphaflow_frame_0001.pdb` |

> 详细交付验收标准（单蛋白链、链 ID 必须为 `A`、残基编号 `1–158`、全原子含侧链、Smoke Test 检查项等）请见 [docs/02_model_sampling_spec.md](../../docs/02_model_sampling_spec.md)。
>
> **向汇总负责人（王玺然）整理打包与发包操作步骤**（`.tar.gz` 压缩包目录树、`source_manifest.csv`、`sha256sums.txt`、打包命令与 Git 边界）请直接按 [docs/02b_ensemble_handoff_guide.md](../../docs/02b_ensemble_handoff_guide.md) 执行。
