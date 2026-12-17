# 02. 7 个主模型的构象采样交付规范（供组员及远程算力 AI 助手）

本文件定义阶段 2 各模型构象采样的**统一输入、输出文件契约、Smoke Test 验收标准及 `run_metadata.json` 日志规范**。无论在任何 GPU 服务器上运行模型，最终整理交付到本地 `data/ensembles/<model_id>/` 时均须严格符合本规范。

---

## 一、全组唯一输入序列

所有模型从 [data/raw/HPPK.fasta](../data/raw/HPPK.fasta) 读取 158 aa 成熟序列，首位 T，末位 W。提交任务时直接传该文件或读取其中的序列，避免维护多份副本。主实验为纯蛋白无配体采样，带 HHS 的对照、替代权重或其他起点请另存，不能混入主组。

---

## 二、统一文件命名与结构格式契约

### 1. 存放路径与命名规则
- 本地路径：`data/ensembles/<model_id>/<model_id>_frame_0001.pdb`（4 位零填充递增编号：`0001`, `0002`, ..., `0500`）
- 主流程接受[配置文件](../configs/project_config.yaml)中 `models` 列出的 7 个 ID，依次为 `alphafold3`、`bioemu2_static`、`bioemu2`、`atmos`、`af_cluster`、`idpfold2`、`alphaflow`，目标共 1850 帧。
- **注意**：`data/ensembles/**/*.pdb` 已被 `.gitignore` 忽略，**不要强制 `git add -f`** 大量原始 PDB；仅通过网盘/校内传输汇总到执行阶段 3 脚本的机器本地即可。唯一需要提交到 Git 的是各目录下的 `run_metadata.json`。

### 2. 单个 PDB 文件硬性验收标准
1. **格式**：标准单模型 PDB（若模型原生输出 `.cif`、多模型 `.pdb` 或 `.xtc`/`.dcd` 轨迹，须先拆分为逐帧单模型 `.pdb`）。
2. **链与编号**：单条蛋白链，**链 ID 必须设为 `A`**，残基编号严格连续为 **`1` 至 `158`**（1-based，禁止 0-based 从 `0` 开始），不得有插入码。
3. **序列一致**：由 Cα 解析出的氨基酸序列必须与 `HPPK.fasta` 100% 逐位一致。
4. **标准重原子**：必须包含全部 **1266 个**标准非氢重原子（完整主链和侧链，各原子仅出现一次；显式氢原子与 C 端 `OXT` 有或无均可，分析脚本会自动统一过滤为 1266 重原子）。
5. **几何连续性**：任意相邻残基肽键距离 $d(\mathrm{C}_i, \mathrm{N}_{i+1}) \le 2.0\text{ \AA}$ 且 $d(\mathrm{C}\alpha_i, \mathrm{C}\alpha_{i+1}) \le 4.5\text{ \AA}$，无 `NaN`/`Inf` 坐标。
6. **pLDDT 字段（若模型输出）**：**统一按 `0–100` 标度**保留在 PDB B-factor 列中（若原始输出为 `0–1`，交付前先乘 `100`）。脚本按 Cα 计算均值，整列均为 0 或均为 1 时留空。没有置信度时统一填 `0.00`，避免将普通 B 因子误读为 pLDDT（数值范围本身不能证明字段含义）。

---

## 三、各模型专属执行细则

| `model_id` | 负责人 | 目标数量 | 专属要求与防踩坑提示 |
| :--- | :--- | :---: | :--- |
| `alphafold3` | 王玺然 | **25** | 纯蛋白 Apo，5 个随机种子 × 5 个模型样本。将 `.cif` 转为标准 `.pdb`。本批选定 `alphafold3_frame_0001.pdb` 作为 `atmos` 起点，选择依据见[运行记录](../data/ensembles/alphafold3/run_metadata.json)。 |
| `bioemu2_static` | 王玺然 | **25** | 纯蛋白 Apo，无模板静态预测 `predict_structure`（`mode=structure`，`step_scale=1.5`），复用 ColabFold MSA。与 AF3 相同的 5 个种子各取 5 个样本，单独编号、统计和选取对接受体。 |
| `bioemu2` | 王玺然 | **500** | 纯蛋白 Apo 全原子平衡采样，5 批 × 100 帧，使用 ColabFold MSA。与静态组分开交付，各组独立选取最多 10 个对接受体。 |
| `atmos` | 王玺然 | **500** | 从 AF3 指定帧出发，Protenix Pairformer 使用 MSA（`uses_msa: true`，实载 16,384 条）。5 条独立种子轨迹各跳过输入帧，保留第 1–100 帧，连续编号并记录每条轨迹对应的种子。 |
| `af_cluster` | 甘涵文 | **100** | MSA → DBSCAN 聚类 → 批量跑 AF2/ColabFold。若有效簇数 > 100，按簇大小抽样取 100 个；若不足 100，每簇多取 AF2 models 补齐至 100。**预先过滤**明显解折叠的低 pLDDT 垃圾结构（如均值 pLDDT < 50），并将过滤前/后数量如实写入 `run_metadata.json`。 |
| `idpfold2` | 甘涵文 | **500** | 纯序列无 MSA 采样 500 帧。**硬性要求：必须通过 `CG2ALL` 完成全原子侧链重建后才能交付！** 仅含 Cα 的 PDB 无法计算侧链 Pocket RMSD、fpocket 与分子对接，会被质检脚本直接拒绝。若个别重建帧因肽键断裂等原因未通过质检，直接剔除后连续重排编号，并在 `run_metadata.json` 如实填写 `raw_generated_frames`、`filtered_out_frames` 与 `valid_frames`。在 `notes` 中分别备注 IDPFold2 采样耗时与 CG2ALL 重建耗时，并在 `total_runtime_seconds` 中填写总耗时。 |
| `alphaflow` | 成继来 | **200** | 优先使用 **`AlphaFlow-MD`** 权重采样 200 帧全原子构象。*(可选对比)* 若附带 `AlphaFlow-PDB` 权重采样，请另存 `data/ensembles/alphaflow_pdb/`，勿混入主目录。 |

---

## 四、独立消融对照

以下 2 组已单独完成，保留各自的 `run_metadata.json`。仅用于构象与机制讨论，不传给默认配置的 `--models`，不进入主表或对接。

- `data/ensembles/atmos_1hka_init/`（500 帧）以 `data/raw/1HKA_clean.pdb` 为起点，与主组 `atmos` 保持权重、MSA、种子 101–105 和采样设置一致，用于比较起点敏感性。
- `data/ensembles/bioemu2_holo/`（25 帧）采样时包含 HHS。即使导出的蛋白 PDB 已去除 HHS，仍只作共折叠对照。

---

## 五、主模型交付验收流程

### 第一步：10 构象 Smoke Test（正式放量前必做）
1. 先仅采样 **10 个构象**，转换为全原子 PDB 并按 `<model_id>_frame_0001.pdb`–`0010.pdb` 放入 `data/ensembles/<model_id>/`。
2. 运行质检命令。将下方示例中的 `alphafold3` 替换成自己负责的模型 ID。
   ```bash
   python scripts/01_validate_ensembles.py --models alphafold3
   ```
3. 确认控制台显示 `10/10 valid all-atom structures` 且 `results/preview/tables/validation_report.csv` 中无 `issues` 后，再启动正式全量采样。

### 第二步：正式采样并填写 `run_metadata.json`（提交到 Git）
在对应目录的 `run_metadata.json` 原模板上填写，保留模型标识、负责人、目标数和专属参数。未完成时保持 `pending`，没有实测值的字段保留 `null`。

| 字段 | 填写要求 |
| --- | --- |
| `raw_generated_frames`、`valid_frames`、`filtered_out_frames` | 记录生成、有效和排除数量，说明过滤原因。有效数应与本次统一质检通过数一致 |
| `gpu_model`、`peak_vram_gb` | 记录设备和峰值显存，多卡时在备注说明卡数和统计口径 |
| `total_runtime_seconds`、`avg_seconds_per_frame` | 记录本批总秒数和平均耗时，说明是否含 MSA、预处理及重建。若均值留空，汇总时可按总秒数除以有效帧数计算 |
| `random_seeds`、`model_version_or_weights`、`key_parameters` | 写实际随机种子、版本或权重标识和关键参数，勿提交权重文件 |
| `notes` | 写筛选原因、分段耗时、起点文件名、轨迹和帧编号的对应关系等 |
| `status` | 正式交付完成后改为 `completed` |

### 第三步：整理打包并交付给汇总负责人（王玺然）
全量采样完成并 100% 通过 `01_validate_ensembles.py` 后，请严格按照 **[02b. 预测构象整理与汇总交付指南](02b_ensemble_handoff_guide.md)** 整理目录树、生成 `sha256sums.txt`、打包为顶层 `<model_id>/` 的压缩包发给王玺然；Git **只提交**本模型的 `run_metadata.json`（不提交任何 `.pdb` 或压缩包，试车帧勿重复计数，组员不要用全组汇总命令覆盖发布正式结果）。
