# 阶段 3 → 阶段 4 受体清单

以 [manifest.csv](manifest.csv) 每行的 `docking_id` 作为对接主键。`relative_pdb_path` 相对于本目录，`model_id` 与 `source_frame_id` 一起定位原始帧。请按清单逐行取受体，避免将目录中的临时文件混入批次。

| 目录 | 来源 | 用途 |
| --- | --- | --- |
| `controls/1HKA_apo_control.pdb` | 1HKA 清洗后按核心对齐至 3IP0 | Apo 对照 |
| `controls/3IP0_holo_control.pdb` | 3IP0 去除配体、金属、水和氢 | Holo 重对接对照 |
| `alphafold3/`、`bioemu2_static/`、`bioemu2/`、`atmos/`、`af_cluster/`、`idpfold2/`、`alphaflow/` | 各目录初始为空，由阶段 3 写入 | 每个主模型最多 10 个受体 |

首次交付只有两个晶体对照。全组数据到齐后，默认按 3 个主要簇中心、4 个最小 Pocket RMSD 和 3 个几何候选选取，按来源帧 ID 去重。若符合折叠条件的帧不够，按实际数量交付。7 个主模型加两个晶体对照最多共 72 个受体。

`bioemu2_static`（Apo 静态预测）和 `bioemu2`（Apo 平衡采样）各自选取最多 10 个受体。ATMOS 仅使用 AF3 起点的 `atmos`。独立消融对照 `atmos_1hka_init` 和 `bioemu2_holo` 不进入清单或对接。

所有受体使用 3IP0 坐标系。开始对接后请保留该批清单，重新筛选可能让同一名次对应其他来源帧。回填时同时核对 `docking_id`、`model_id` 和 `source_frame_id`。详见 [筛选规范](../../docs/03_ensemble_analysis_spec.md) 和 [对接接口](../../docs/04_docking_interface_spec.md)。
