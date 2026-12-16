# 02b. 预测构象整理与汇总交付指南（致各组员及协作 AI Agent）

本指南面向**已完成模型采样、需要把预测构象整理并发给汇总负责人（王玺然）**的组员及其协作 AI Agent（Claude / Gemini / Codex / Cursor 等）。

- **汇总负责人**：王玺然（负责在本地汇总全组 6 个模型的原始构象，统一运行阶段 3 `scripts/run_pipeline.py` 分析、选样与报告出图）。
- **主要交付对象**：`af_cluster`（甘涵文）、`idpfold2`（甘涵文）、`alphaflow`（成继来），以及任何可选对照分支（如 `alphaflow_pdb`）。
- **核心目标**：让王玺然收到压缩包后，只需**一条命令解压到 `data/ensembles/`**，即可直接通过 `01_validate_ensembles.py` 质检并跑通 `run_pipeline.py`，**零手动重命名、零目录二次整理、零元数据返工**。
- **范围边界**：本指南针对阶段 2 → 阶段 3 的**预测构象系综交付**；阶段 4 分子对接回填契约见 [04_docking_interface_spec.md](04_docking_interface_spec.md)。

---

## 一、交付压缩包规范与目录树契约（必须严格遵守）

### 1. 压缩包命名格式
推荐使用 `.tar.gz`（Windows 环境可用 `.zip`），命名格式：

```text
<model_id>_<负责人拼音>_<YYYYMMDD>.tar.gz
```

示例：
- `af_cluster_ganhanwen_20261220.tar.gz`
- `idpfold2_ganhanwen_20261220.tar.gz`
- `alphaflow_chengjilai_20261220.tar.gz`

### 2. 压缩包内部目录树（顶层目录必须就是 `<model_id>/`）

**硬性要求**：压缩包解压后，**顶层只能有一个目录，且目录名必须严格等于规范 `model_id`**（`af_cluster` / `idpfold2` / `alphaflow`）。不要在顶层散放上百个 `.pdb`，也不要再多套一层 `data/ensembles/` 或日期目录。

```text
<model_id>/
├── <model_id>_frame_0001.pdb      # [必须] 4 位零填充，从 0001 起连续递增
├── <model_id>_frame_0002.pdb
├── ...
├── <model_id>_frame_NNNN.pdb      # [必须] NNNN = 本批交付的全部有效帧数（无跳号、无 0000）
├── run_metadata.json              # [必须] 基于仓库原模板填完，status="completed"
├── sha256sums.txt                 # [必须] 包内全部 .pdb 与 run_metadata.json 的 SHA256 校验清单
├── source_manifest.csv            # [推荐] 帧号与原始输出/簇/种子/pLDDT 的溯源对照表
└── validation_report.csv          # [推荐] 发包前 01_validate_ensembles.py 的质检结果副本
```

> **为什么顶层必须是 `<model_id>/`？** 王玺然收到后会在仓库根目录直接执行 `tar -xzf <archive>.tar.gz -C data/ensembles/`，确保文件直接落到 `data/ensembles/<model_id>/` 下。

### 3. 严禁混入 `<model_id>/` 顶层的污染文件（代码级原因）

1. **严禁放入任何非正式 `.pdb` 文件**（包括 Smoke Test 残留、已被过滤的低 pLDDT 构象、IDPFold2 未经 CG2ALL 的 Cα-only 原始帧、多模型合并 PDB、中间转换产物或可选对照帧）。
   - *原因*：`scripts/utils/utils_structure.py` 的 `list_model_pdbs()` 会扫描 `data/ensembles/<model_id>/*.pdb` 下的**每一个** `.pdb` 文件。哪怕多混入 1 个无关 `.pdb`，`01_validate_ensembles.py` 就会报 `invalid_frame_name`，或导致实测有效帧数与 `run_metadata.json` 不一致，从而触发 `05_summarize_and_select.py` 丢弃全部耗时统计。
2. **严禁把可选对照混入主包**：例如 `AlphaFlow-PDB` 对照必须**单独打第二个压缩包**（如 `alphaflow_pdb_chengjilai_20261220.tar.gz`，顶层目录名 `alphaflow_pdb/`，帧名 `alphaflow_pdb_frame_0001.pdb`），并配独立的 `run_metadata.json`。
3. **严禁打包非交付大文件与系统垃圾**：禁止包含模型权重（`.pt`/`.ckpt`/`.pth`/`.safetensors`）、巨型 MSA / 特征缓存（`.a3m`/`.pkl`/`.npz`）、原始二进制轨迹（`.xtc`/`.dcd`）、`.gitkeep`、`.DS_Store`、`__pycache__/`。

---

## 二、发包前硬性校验标准（对照流水线源码）

以下规则与 [01_validate_ensembles.py](../scripts/01_validate_ensembles.py) 和 [05_summarize_and_select.py](../scripts/05_summarize_and_select.py) 逐条对齐，AI Agent 必须在打包前逐项核验：

### 1. 单个 PDB 文件验收清单
- **文件名**：严格匹配正则 `^{model_id}_frame_(?!0000)[0-9]{4}\.pdb$`（4 位零填充，从 `0001` 开始连续编号；若有剔除帧，须在发包前重排为连续编号）。
- **单模型单文件**：每个 `.pdb` 仅含 1 个模型（禁止 `MODEL 1 ... ENDMDL MODEL 2 ...`；原始 `.cif`、多模型 `.pdb` 或 `.xtc`/`.dcd` 轨迹须先拆帧）。
- **单链与纯净蛋白**：单条蛋白链（建议链 ID 统一设为 `A`），无插入码（`ins_code == ""`），不含 `HHS` 等任何配体、离子或水分子。
- **序列与编号**：与 [data/raw/HPPK.fasta](../data/raw/HPPK.fasta) **100% 逐位一致**（**158 aa**，首残基 `THR 1`，末残基 `TRP 158`，**不含起始 `MET`**）；残基编号严格连续为 **`1..158`**（1-based，禁止 0-based `0..157`）。
- **完整 1266 个标准重原子**：必须包含全部 1266 个标准蛋白非氢重原子，无缺失侧链、无重复重原子、无非标准重原子名（显式氢 `H`/`D` 与末端 `OXT` 有无均可，脚本会自动统一剔除）。
  - *常见坑（残基名）*：若重建或优化工具（如 CG2ALL / OpenMM / AMBER / CHARMM）输出了 `HSD`/`HSE`/`HSP`/`HID`/`HIE`/`HIP` 或 `CYX`/`CYM` 等非标准三字母残基名，Biotite 的 `filter_amino_acids` 会直接过滤掉这些残基导致质检失败。请先统一规范为标准 PDB 残基名（`HIS`、`CYS` 等）。
- **骨架连续且坐标有效**：相邻残基肽键 $d(\mathrm{C}_i, \mathrm{N}_{i+1}) \le 2.0\text{ \AA}$ 且 $d(\mathrm{C}\alpha_i, \mathrm{C}\alpha_{i+1}) \le 4.5\text{ \AA}$，无 `NaN`/`Inf` 坐标。
- **B-factor / pLDDT 约定**：
  - 模型原生输出逐残基 pLDDT（如 `af_cluster`）：保留在 B-factor 列（0–100 或 0–1 均可，脚本自动归一化为 0–100）。
  - 模型无置信度输出（如 `idpfold2` 经 CG2ALL 重建后、`alphaflow` 无 pLDDT 时）：将 B-factor 统一置为 **`0.00`**，避免脚本将无关 B-factor 误读为 pLDDT。

### 2. `run_metadata.json` 强约束（直接影响报告表 1 效率指标）
- 请直接基于仓库中对应目录的 `data/ensembles/<model_id>/run_metadata.json` 模板修改，保留所有原始字段名（已完成填写的参考样例见 [data/ensembles/alphafold3/run_metadata.json](../data/ensembles/alphafold3/run_metadata.json)）。
- **关键耦合逻辑**：`05_summarize_and_select.py` 仅在同时满足 **`status == "completed"` 且 `valid_frames == 本批质检通过数`** 时，才会读取耗时并计算 `valid_frames_per_min` 和 `open_hits_per_min`；任一条件不满足，效率列都会变成 `NaN`！
- 必核字段：
  - `status`：正式交付完成后改为 `"completed"`（切勿留 `"pending"`）。
  - `raw_generated_frames` / `valid_frames` / `filtered_out_frames`：如实填整数，且 `valid_frames` **必须严格等于**压缩包内通过质检的 `.pdb` 数量。
  - `gpu_model`、`peak_vram_gb`、`total_runtime_seconds`、`avg_seconds_per_frame`：如实填写实测值；未测得的字段保持 `null`，**严禁估算或编造**。多卡或含预处理/重建耗时时在 `notes` 中写明统计口径。
  - `random_seeds`、`model_version_or_weights`、`key_parameters`、`notes`：填写实际种子、权重/版本、关键超参、过滤规则与分段耗时。

### 3. 推荐附带的 `source_manifest.csv`
参考 `alphafold3` 的溯源做法，建议在 `<model_id>/` 内附带一份 `source_manifest.csv`（非 `.pdb`，不影响流水线读取），记录每一帧的原始来源，方便后续排查异常帧或在报告中追查代表构象来源。推荐列示例如下（按模型增减列即可）：

```csv
frame_id,output_pdb,source_file,seed_or_cluster,model_index,mean_ca_plddt,notes
af_cluster_frame_0001,af_cluster_frame_0001.pdb,EX_001_unrelaxed_rank_001.pdb,cluster_001,model_1,88.42,cluster_size=45
```

---

## 三、各组员模型专属交付速查

| `model_id` | 负责人 | 目标帧数 | 整理与打包必查项 |
| :--- | :--- | :---: | :--- |
| `af_cluster` | 甘涵文 | **100** | 先过滤明显解折叠的低 pLDDT 垃圾结构（如均值 pLDDT < 50），再对保留下来的合格帧**连续编号** `af_cluster_frame_0001.pdb`–`0100.pdb`；B-factor 保留 AF2/ColabFold 的 pLDDT；`run_metadata.json` 如实填写 `dbscan_eps`、`dbscan_min_samples`、`num_clusters_found`、`plddt_cutoff` 及过滤前后数量。 |
| `idpfold2` | 甘涵文 | **500** | **必须先经 `CG2ALL` 完成全原子侧链重建**（全部 1266 标准重原子），严禁提交 Cα-only PDB；检查并修正非标准残基名；B-factor 统一置 `0.00`；若个别重建帧出现肽键断裂（`chain_break_cn`）请剔除并补采或连续重排编号；`notes` 中分列 IDPFold2 采样耗时与 CG2ALL 重建耗时，`total_runtime_seconds` 填总耗时。 |
| `alphaflow` | 成继来 | **200** | 主包 `alphaflow/` **只放 `AlphaFlow-MD` 权重**结果并拆成单模型逐帧 `alphaflow_frame_0001.pdb`–`0200.pdb`；无 pLDDT 时 B-factor 统一置 `0.00`；`key_parameters` 写清 `num_steps` 等参数；如有 `AlphaFlow-PDB` 对照，请单独打包为 `alphaflow_pdb_<owner>_<date>.tar.gz`。 |

> 更完整的采样细节与实验设计要求见 [02_model_sampling_spec.md](02_model_sampling_spec.md)。

---

## 四、AI Agent 标准发包执行步骤（可直接照抄执行）

请先将整理好的单帧 `.pdb`、填写完毕的 `run_metadata.json`（及可选 `source_manifest.csv`）放入本地仓库对应目录 `data/ensembles/<model_id>/`，并确认该目录内**没有旧试车帧或其他多余 `.pdb`**。

### 步骤 1：运行官方质检（必须 100% 通过）

在仓库根目录执行（以 `af_cluster` 为例，按需替换为 `idpfold2` 或 `alphaflow`）：

```bash
conda activate dev
python scripts/01_validate_ensembles.py --models af_cluster
```

**验收通过标准**（缺一不可）：
1. 控制台打印 `[validate] af_cluster  : N/N valid all-atom structures`（`N == 预期交付帧数`，不允许 `98/100` 带病发包）。
2. 检查 `results/preview/tables/validation_report.csv`：所有行 `is_valid` 均为 `True`，`issues` 列全部为空。

### 步骤 2：单模型预览校验元数据耦合（推荐）

```bash
python scripts/run_pipeline.py --models af_cluster --skip-fpocket --no-export
```

该命令只写入 Git 忽略的 `results/preview/`，不会触碰正式结果或 `manifest.csv`。请检查 `results/preview/tables/model_summary.csv` 中对应模型行：
- `status` 为 `completed`；
- `found_frames == valid_frames == N`；
- `total_runtime_seconds` 和 `valid_frames_per_min` 不为 `NaN`（若确有计时）；
- `best_pocket_rmsd_3ip0`、`best_global_ca_rmsd_3ip0` 数值合理（无异常折叠灾难）。

> **若远程 GPU 算力机未克隆本仓库 / 无法安装 `dev` 环境**：
> 请先按第一、二节规则在算力机整理好目录，同步到已克隆本仓库的机器跑完步骤 1–2 后再打包发送；如实在只能从算力机直接发包，请先用轻量脚本核对：单模型、158 aa（`THR 1`–`TRP 158`）、每帧恰好 1266 标准重原子、无 `NaN`、命名连续、JSON 合法，并在交接消息中明确标注“**尚未在本地跑 `01_validate_ensembles.py`**”。

### 步骤 3：核对 JSON、生成校验和并打包

在仓库根目录执行（按需替换 `MODEL` 和 `OWNER`）：

```bash
MODEL=af_cluster
OWNER=ganhanwen
DATE=$(date +%Y%m%d)
ARCHIVE="${MODEL}_${OWNER}_${DATE}.tar.gz"

# 1) 校验 run_metadata.json 语法合法
python -m json.tool "data/ensembles/${MODEL}/run_metadata.json" > /dev/null

# 2) （推荐）把本次质检表副本放入交付包，便于接收方留档核对
cp results/preview/tables/validation_report.csv "data/ensembles/${MODEL}/validation_report.csv"

# 3) 生成 SHA256 校验清单（macOS 若无 sha256sum 可改用 shasum -a 256）
(
  cd "data/ensembles/${MODEL}"
  sha256sum ${MODEL}_frame_*.pdb run_metadata.json > sha256sums.txt
)

# 4) 从 data/ensembles/ 打包，保证解压后顶层目录恰好是 <model_id>/
tar -czf "${ARCHIVE}" -C data/ensembles \
  --exclude='.gitkeep' \
  --exclude='.DS_Store' \
  --exclude='__pycache__' \
  "${MODEL}"

# 5) 发包前自查压缩包结构与 PDB 数量
tar -tzf "${ARCHIVE}" | head -n 15
echo "PDB count in archive:"
tar -tzf "${ARCHIVE}" | grep -c '\.pdb$'
```

若使用 `.zip` 打包（同样确保顶层目录是 `<model_id>/`）：

```bash
(cd data/ensembles && zip -r "../../${MODEL}_${OWNER}_${DATE}.zip" "${MODEL}" -x "*/.gitkeep" "*/.DS_Store")
```

发包自查通过的标志：`tar -tzf`（或 `unzip -l`）输出的前几行形如 `af_cluster/af_cluster_frame_0001.pdb`、`af_cluster/run_metadata.json`、`af_cluster/sha256sums.txt`，且 `.pdb` 计数与 `run_metadata.json` 中的 `valid_frames` 完全一致。

---

## 五、交付通道与 Git 边界（切勿误提交大文件）

1. **大文件通道（发给王玺然）**：将 `<model_id>_<owner>_<YYYYMMDD>.tar.gz`（或 `.zip`）通过网盘 / 微信 / 校内文件传输发给王玺然，并附上一段简短交接摘要（AI Agent 可直接输出给同学复制发送）：
   ```text
   【模型构象交付】
   - model_id: <af_cluster / idpfold2 / alphaflow>
   - 压缩包文件名: <archive_name>
   - 交付帧数: <valid_frames>（原始生成 <raw_generated_frames>，过滤 <filtered_out_frames>）
   - 质检结果: 01_validate_ensembles.py <N>/<N> 通过（或注明待接收方复验）
   - 备注: <是否有额外可选对照包 / 特殊说明>
   ```
2. **Git 同步方式（二选一，避免冲突）**：
   - **方式 A（推荐，组员提 PR / Push 元数据）**：仅提交自己模型的 `data/ensembles/<model_id>/run_metadata.json`。提交前必须执行 `git status`，确认改动列表里**只有**这一份 JSON；**严禁 `git add -f` 任何 `.pdb`、`.tar.gz`、`.zip` 或 `results/preview/`**。
   - **方式 B（随包统一合入）**：若不想操作 Git，只需保证压缩包内的 `run_metadata.json` 已填完，由王玺然解包验收后统一提交到 Git。
3. **禁止操作**：在仅有单模型数据时，**禁止**运行无参数的 `python scripts/run_pipeline.py` 并将单模型预览结果提交覆盖 `results/` 或 `data/selected_for_docking/manifest.csv`。

---

## 六、汇总负责人（王玺然）接收与一键验收命令

收到组员交付包后，在仓库根目录执行以下命令完成验收入库（以 `af_cluster` 为例）：

```bash
MODEL=af_cluster
ARCHIVE=af_cluster_ganhanwen_YYYYMMDD.tar.gz

# 1) 若该目录此前留有旧试车帧，先清理旧 PDB 再解压（保留 .gitkeep）
rm -f "data/ensembles/${MODEL}"/*.pdb
tar -xzf "${ARCHIVE}" -C data/ensembles/

# 2) 校验文件传输无损坏、无截断
(cd "data/ensembles/${MODEL}" && sha256sum -c sha256sums.txt)

# 3) 官方脚本独立复验全部帧
conda activate dev
python scripts/01_validate_ensembles.py --models "${MODEL}"

# 4) 单模型快速核对元数据与指标（写入 results/preview/）
python scripts/run_pipeline.py --models "${MODEL}" --skip-fpocket --no-export

# 5) 确认 git status 仅新增/变更了 data/ensembles/${MODEL}/run_metadata.json
git status -s
```

当六组模型（`alphafold3`、`bioemu2`、`atmos`、`af_cluster`、`idpfold2`、`alphaflow`）全部验收入库且 `run_metadata.json` 均为 `completed` 后，运行全组正式汇总：

```bash
python scripts/run_pipeline.py
```
