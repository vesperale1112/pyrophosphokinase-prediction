# 03. 阶段 3 统一构象系综分析与代表构象筛选

统一入口为 [run_pipeline.py](../scripts/run_pipeline.py)。模型列表、目标帧数、残基与阈值见 [project_config.yaml](../configs/project_config.yaml)，实测参考值见 [reference_report.json](../data/raw/reference_report.json) 和 [pocket_motif.json](../data/raw/pocket_motif.json)。

## 1. 先确定运行范围

从仓库根目录运行。正式输入为 `data/ensembles/<model_id>/<model_id>_frame_0001.pdb` 等单帧文件。每个模型的测时信息在同目录的 `run_metadata.json`。

主流程仅处理配置 `models` 列出的 7 个主模型，目标共 1850 帧。无模板 Apo 静态预测 `bioemu2_static`（`predict_structure`，25 帧）和 Apo 平衡采样 `bioemu2`（500 帧）分别聚类、统计和选样。ATMOS 主组 `atmos` 使用 AF3 起点及 MSA（实载 16,384 条）。

两组独立消融对照 `atmos_1hka_init`（1HKA 起点，500 帧）和 `bioemu2_holo`（采样含 HHS，25 帧）仅供构象和机制讨论。它们不在默认配置的 `--models` 可选范围内，也不参与主组 PCA、汇总或受体导出。

```bash
conda activate dev

# 组员单独验收 10 帧
python scripts/01_validate_ensembles.py --models idpfold2

# 预览 BioEmu2 静态组，不写交付目录
python scripts/run_pipeline.py --models bioemu2_static --skip-fpocket --no-export

# 如果还要检查试跑导出的 PDB，显式指定独立目录
python scripts/run_pipeline.py --models alphafold3 --output-dir results/preview/af3 --selected-dir results/preview/af3/selected

# 汇总负责人收到全部正式输入后运行
python scripts/run_pipeline.py
```

| 参数或输入状态 | 默认行为 |
| --- | --- |
| 无参数，7 个主模型目录各有 PDB | 写入正式 `results/` 子目录，更新 `data/selected_for_docking/` |
| 指定 `--models`、`--ensembles-dir`、`--no-export` 或缺任一主模型的 PDB | 写入 `results/preview/`，默认不导出受体 |
| `--output-dir DIR` | 写入指定结果目录，默认不导出受体。指定目录内同名表会被覆盖 |
| `--selected-dir DIR` | 将受体与清单写到指定目录。`--no-export` 优先，禁止写受体和清单 |
| `--skip-fpocket` | 仅跳过外部计算，单独使用此参数仍可能更新正式结果和清单 |

预览目录供本地复查，每次重跑会替换同名表。单独执行 `01` 时，指定模型或自定义输入默认写 `results/preview/tables/validation_report.csv`。单独执行 `02`–`05` 默认读取正式目录，重跑预览建议用统一入口。若新一批合格候选数少于原清单中某个模型已交付的受体数，步骤 05 会在写入受体前停止。需另存时使用新的输出目录和选样目录。

## 2. 从 PDB 到逐帧指标

### 01 质检

按 [采样规范](02_model_sampling_spec.md) 检查命名、单模型、单蛋白链、序列、连续编号、重原子和链连续性。仅 `is_valid=True` 的帧进入后续步骤。`issues` 标明排除原因，程序退出码不能替代通过数。主组拒收含 HHS 的帧，是否在采样时使用配体仍需核对运行记录。

### 02 双参考 RMSD

每个结构独立比对 1HKA 和 3IP0，列名后缀分别为 `_1hka` 和 `_3ip0`。长度单位为 Å。每条链统一处理成 1266 个标准重原子，排除氢、氘和末端 OXT。

| 字段 | 计算与解释 |
| --- | --- |
| `global_ca_rmsd_*`、`global_bb_rmsd_*` | 分别对 158 个 Cα、全主链 N/CA/C/O 做最小二乘刚体拟合 |
| `core_ca_rmsd_*` | 去除 Loop 1（8–15）、Loop 2（43–52）、Loop 3（81–93）后拟合 127 个 Cα。相对 3IP0 超过 3.5 Å 时 `core_rmsd_warning=True`，仅提醒复查 |
| `pocket_heavy_rmsd_*`、`pocket_bb_rmsd_*` | 保持核心对齐，在 3IP0 中距 HHS 重原子 ≤ 5.0 Å 的 14 个残基上直接求重原子及主链 RMSD。两对照差异为 4.6428 和 3.2590 Å |
| `delta_pocket_rmsd` | 到 1HKA 的口袋重原子 RMSD 减去到 3IP0 的值，正值表示更接近 Holo |
| `pocket_self_heavy_rmsd_*` | 按课件第 14 页思路在口袋内部重新拟合，按相同原子名匹配，不剔除离群点。参考差异为 3.8201 Å |
| `loop2_heavy_rmsd_*`、`loop3_heavy_rmsd_*`、`pocket_ext_heavy_rmsd_*` | 固定核心后分别比较 Loop 2、Loop 3 及两环与主口袋的并集。两环参考差异为 5.5152 和 8.2638 Å |
| `trp89_ca_to_hhs_dist`、`leu45_ca_to_hhs_dist` | 在 3IP0 坐标系中计算相应 Cα 到晶体 HHS 重原子质心的距离 |
| `rg_angstrom` | 所有 Cα 的等权回转半径 |

主口袋残基为 8、42、43、44、45、46、53、55、89、92、95、97、121、123。固定核心后的区域重原子 RMSD 与聚类距离使用同一套对称处理。ASP、GLU、ARG、LEU、VAL 的等价末端原子可互换，TYR、PHE 的 CD 与 CE 两对原子必须同时交换。每个残基取两种对应方式中较小的平方误差。

### 03 统一 PCA 与分模型聚类

所有有效帧先对齐到 3IP0 的核心。取 31 个扩展口袋残基的主链坐标，每帧 31 × 4 × 3 = 372 个数。在全部有效模型帧上拟合最多 5 个主成分，再投影两对照。不同模型对 PCA 的贡献与帧数相关。若模型帧不足两帧或坐标完全相同，只输出两对照定义的轴，`pca_variance.json` 中标记 `fit_source=controls_only`，不能解释为模型采样方向。

各模型内部按共同坐标系中的口袋重原子 RMSD 构建距离矩阵。默认 K-Medoids 交替执行最近中心分配和簇内中心更新，也可用 `hierarchical` 平均连接层次聚类。目标为 5 簇，样本不足或距离相同时可能更少。`cluster_rank` 按簇大小降序，`cluster_fraction` 的分母为模型有效帧数。`medoid_frame_id` 是实际帧。

### 04 HHS 位点几何与 fpocket

- `hhs_min_heavy_dist` 是蛋白与晶体 HHS 间最近重原子距离。`hhs_clash_count` 统计最近距离小于 2.2 Å 的蛋白重原子，`hhs_enclosure_contacts` 统计最近距离在 2.8–5.5 Å 内的蛋白重原子。
- `hhs_cavity_grid_vol` 只考察 HHS 周围 3.5 Å 内、间隔 1 Å 的格点。排除与蛋白冲突的格点，对每个剩余点检查 26 个方向。若 6.5 Å 内存在方向余弦 ≥ 0.88 的蛋白原子，视该方向被遮挡。至少 75% 方向被遮挡的格点计入埋藏体积。`hhs_burial_fraction` 为所有剩余格点的平均遮挡比例。
- 外部计算并行运行 `fpocket -f`。按距 HHS ≤ 4.5 Å 的 alpha 球顶点个数最大选口袋，缺顶点时用口袋原子，重叠数相同取较大体积。记录 `fpocket_matched_id`、`fpocket_hhs_overlap_pts`、`fpocket_volume`、`fpocket_druggability`、`fpocket_score`、`fpocket_n_alpha_spheres`。
- 先检查 `fpocket_status`。匹配为 `matched`，未匹配为 `no_hhs_pocket` 并以 0 标记，跳过或执行失败为 `skipped` 或 `error(...)` 且测量值留空。未匹配的 0 不能当作实测零体积。

初始的 [对照实测表](../results/fpocket/pocket_metrics.csv) 来自 conda-forge 的 fpocket 4.2.4。1HKA 和 3IP0 的内置埋藏体积分别为 76 和 208 Å³，该次 fpocket 匹配口袋体积分别为 579.600 和 554.122 Å³。外部体积在重复运行间有波动。两种体积的统计范围不同，当前对照不支持用“fpocket 体积越大越接近 Holo”设定命中阈值。报告中应使用同批对照，分别展示两列，保留体积选样作为独立探索。

## 3. 汇总、选样与交付

### 05 统计口径

- **严格命中率**为满足三个条件的帧数除以全部有效帧数。三个条件是相对 3IP0 的全局 Cα RMSD ≤ 5.0 Å、核心对齐口袋重原子 RMSD ≤ 2.0 Å、HHS 冲突原子数 ≤ 2。宽松命中仅把口袋阈值放宽到 2.5 Å。无有效帧时比例留空。
- **等量比较**采用每轮无放回抽 100 帧、重复 100 轮的子采样。记录每轮最小口袋 RMSD 与严格命中率，汇总均值与样本标准差。种子为配置的基础种子加模型在列表中的零起始位置，调整列表顺序会改变后续组的抽样。有效帧少于 100 时不适用，包括各 25 帧的 `alphafold3` 和 `bioemu2_static`。恰好 100 帧时每轮样本相同。重复抽样不能消除轨迹自相关，轮次间波动不能直接当作独立实验误差。
- **效率**仅在元数据 `status=completed` 且 `valid_frames` 与本批一致时使用测时。总秒数为正时计算每分钟有效帧及严格命中帧数。对比时保留 GPU、显存、重建步骤和计时范围。

### 每个主模型最多 10 个代表构象

先保留相对 3IP0 全局 Cα RMSD ≤ 5.0 Å 的帧。按以下顺序选择，每次跳过已选的来源帧 ID。

1. 按簇占比取最多 3 个合格中心帧，标记为 `cluster_medoid_c*`。
2. 按口袋重原子 RMSD 从小到大取最多 4 帧，标记为 `best_pocket_rmsd`。
3. 从匹配到正体积的候选中按 fpocket 体积降序取最多 3 帧，标记为 `max_fpocket_vol`。若该模型无正体积匹配，在低冲突帧中按内置埋藏体积降序选取，标记为 `max_cavity_vol`。
4. 空余名额从其余合格帧中按口袋 RMSD 补齐，标记为 `backfill_pocket_rmsd`。合格帧不足时少交。按 ID 去重无法排除不同帧具有相同坐标的情况。

两个 BioEmu2 主组各有 10 个名额。7 个主模型合计最多 70 个代表构象，加 1HKA 和去配体 3IP0 共最多 72 个受体。

[结果目录说明](../results/README.md) 列出各张表。单模型预览的 `model_summary.csv` 仍列出 7 个主模型，`status` 来自运行记录，`found_frames` 和 `valid_frames` 只统计本次输入。`selected_for_docking` 在预览时也会计算。交付以实际写出的 [manifest.csv](../data/selected_for_docking/manifest.csv) 和对应文件为准。对接同学从[接口规范](04_docking_interface_spec.md)接手。
