# AGENTS.md — 面向大模型的仓库契约与协作指南

本文件专门为协助本团队完成作业的大模型（Claude / Gemini / Codex / Cursor 等）编写。在修改文件、编写模型运行脚本、执行系综分析、执行分子对接或辅助撰写报告前，请严格遵守以下事实与约束。

---

## 1. 仓库边界与硬性禁令

1. **禁止提交模型源码与权重**：本仓库**只包含**原始基准数据、阶段 3 统一分析代码、精选待对接代表构象（含两个晶体对照最多 72 个）、汇总统计表及文档。各模型的推理代码、环境与权重必须在各自算力服务器上独立运行。
2. **禁止提交全量原始构象 PDB**：7 个主模型计划采样 1850 帧，另有 2 组独立消融对照。原始帧仅在本地放入 `data/ensembles/<model_id>/`（已被 `.gitignore` 忽略）。除基准、配置、分析代码、说明和占位文件外，实验产物仅提交以下内容。
   - 每个模型的运行效率日志：`data/ensembles/<model_id>/run_metadata.json`
   - 经阶段 3 筛选并刚体对齐到 `3IP0` 的代表构象：`data/selected_for_docking/<model_id>/*.pdb`（每模型 ≤ 10 个）+ `controls/*.pdb`（2 个）+ `manifest.csv`
   - 阶段 3 / 阶段 4 的轻量汇总结果：`results/tables/*.csv`、`results/clustering/*`、`results/fpocket/pocket_metrics.csv`、`results/docking/docking_summary.csv`
3. **禁止编造或估算实验数据**：所有定量结果必须来自实际运行生成的 CSV/JSON；任何尚未完成的模型保持 `status: "pending"`，不得伪造数字。
4. **严格遵守单一真值配置**：所有残基编号、阈值、模型 ID 与路径统一定义在 `configs/project_config.yaml` 和 `data/raw/pocket_motif.json`，不要在脚本或文档中硬编码冲突参数。

---

## 2. 经校验的项目核心事实（Ground Truth）

| 项目 | 唯一真值（请直接引用，切勿重新猜测） |
| :--- | :--- |
| 目标蛋白 | *E. coli* 6-hydroxymethyl-7,8-dihydropterin pyrophosphokinase (**HPPK**, UniProt `P26281`) |
| 标准输入序列 | 见 `data/raw/HPPK.fasta`（**158 aa**，成熟序列 `THR 1`–`TRP 158`，**不含** UniProt N 端起始 `Met1`！） |
| Apo 参考（阴性对照） | PDB `1HKA`（1.50 Å，链 A，残基 `1–158`，无配体） |
| Holo 参考（阳性对照） | PDB `3IP0`（0.89 Å，链 A，残基 `1–158`，含共结晶配体 `HHS` 与 `MgAMPCPP`） |
| 目标配体 | **`HHS`**（6-carboxypterin，分子式 `C7 H5 N5 O3`，15 个重原子；中性 SMILES `NC1=Nc2ncc(nc2C(=O)N1)C(O)=O`；pH 7.4 去质子化羧酸根 SMILES `NC1=Nc2ncc(nc2C(=O)N1)C([O-])=O`） |
| 刚体核心（127 aa） | `1–158` 去除 Loop 1 (`8–15`)、Loop 2 (`43–52`)、Loop 3 (`81–93`)；`1HKA` vs `3IP0` 核心 Cα RMSD = **0.442 Å** |
| 主口袋基序（14 aa, ≤ 5.0 Å） | `[8, 42, 43, 44, 45, 46, 53, 55, 89, 92, 95, 97, 121, 123]`；`1HKA` vs `3IP0` 核心对齐重原子 RMSD = **4.643 Å** |
| 关键动态机制 | `1HKA`（Apo）中 Loop 2 (`43–52`) 与 Loop 3 (`81–93`) 向溶剂外摆（`TRP89` Cα 距 `HHS` 质心 13.02 Å）；`3IP0`（Holo）中两环向内闭合 5–10 Å（`TRP89` Cα → 6.08 Å），与 `TYR53`/`PHE123` 芳香三明治及 `THR42`/`PRO43`/`ASN55`/`ARG92`/`ASP95` 氢键共同构成完整埋藏口袋 |
| 统一对接盒子（`3IP0` 坐标系） | 中心 `[-5.069, 6.965, 8.024]`，尺寸 `20 × 20 × 20 Å³` |

### 接手时先核对进度

- 按配置的 `models` 核对 7 个主模型的本地帧、`run_metadata.json`、[受体清单](data/selected_for_docking/manifest.csv) 和实际结果表。两组独立对照的运行记录另计。占位目录、模板和配置中的目标数都不能作为已完成证据。清单只有两行时，仅两个晶体对照可用。
- 分模型验证默认输出到 `results/preview/tables/validation_report.csv`。检查通过数和 `issues`。试跑使用 `python scripts/run_pipeline.py --models alphafold3 --no-export`，按需替换模型 ID。预览目录和对接姿态不提交。
- 正式汇总前核对全组输入和运行记录，只有本地收到完整数据的汇总负责人才能复现全组统计。对接按清单的相对路径读文件，并保留当批的来源帧 ID。
- “开口”按几何条件判为 Holo 样。内置埋藏体积和 fpocket 位点体积须分列。检查 `fpocket_status`，不可用内置格点体积替代外部实测值。核心对齐后的对称感知 Loop 2 和 Loop 3 重原子 RMSD 见 [参考报告](data/raw/reference_report.json)。

### 常见错误
- **坑 1（序列多加 M）**：切勿直接从 UniProt 下载 159 aa 含起始 `M` 的序列去跑模型！全组**必须**使用 `data/raw/HPPK.fasta`（158 aa，首残基 `T`），否则残基编号会与 `1HKA`/`3IP0` 错位 1 位，导致质检直接报错。
- **坑 2（`3IP0` 双占据配体与氢原子）**：`3IP0.pdb` 分辨率高达 0.89 Å，蛋白 ATOM 记录含 1423 个显式氢，另有 42 个 HETATM 氢，且喋呤位点同时存在两个交替构象配体 `AHHR`（occ 0.45）和 `BHHS`（occ 0.55）。**不要粗暴过滤 `altloc == 'A'`**（否则会删掉 `HHS` 并选中与 `HHS` 冲突的 `TRP89` A 构象！）。蛋白清洗统一使用 `altloc="occupancy"`（自动选中 `TRP89-B` occ 0.51 和 `ARG92-A` occ 0.50），提取 `HHS` 必须保留 `res_name == "HHS"` 的 `altloc B` 重原子。仓库已生成清洗好的 `data/raw/3IP0_protein_clean.pdb` 和 `data/raw/HHS_crystal.pdb`，下游直接复用即可。
- **坑 3（`IDPFold2` 缺侧链）**：`IDPFold2` 原生仅输出 Cα 坐标，**必须经过 `CG2ALL` 完成全原子侧链重建**（所有 1266 个标准重原子齐全）才能交付，否则 `01_validate_ensembles.py` 会直接拦截。
- **坑 4（PPT 文献误贴）**：课程 `introduction.pdf` 第 29 页 Pyrophosphokinase 页面底部引用的 *X. Luo et al., Mad2 spindle checkpoint protein (2004, Nat. Struct. Mol. Biol.)* 为老师误贴文献，**绝对禁止**在报告或参考文献中引用 Mad2 来描述 HPPK！

---

## 3. 规范模型 ID 与团队分工（全仓库统一标识符）

阶段 3 主表与阶段 4 对接使用下表 7 个主模型。目录、文件前缀和 CSV 中的 `model_id` 保持一致。晶体对照在 CSV 中使用 `control`，对应目录为 `controls/`。

| `model_id` | 显示名 | 负责人 | 范式 | 目标构象数 | 关键约束 |
| :--- | :--- | :--- | :--- | :---: | :--- |
| `alphafold3` | AlphaFold3 | 王玺然 | 静态/共折叠基线 | 25 | 纯蛋白 Apo（5 个种子 × 5 个样本），`alphafold3_frame_0001.pdb` 兼作 `atmos` 起点 |
| `bioemu2_static` | BioEmu2 (Static) | 王玺然 | 无模板静态预测 | 25 | 纯蛋白 Apo，`predict_structure`，使用 MSA，单独选 Top 10 |
| `bioemu2` | BioEmu2 | 王玺然 | 全原子扩散平衡系综 | 500 | 纯蛋白 Apo 平衡采样，单独选 Top 10 |
| `atmos` | ATMOS | 王玺然 | SSM 全原子连续轨迹 | 500 | AF3 起点，5 条独立种子轨迹 × 100 帧，Protenix Pairformer 使用 MSA（实载 16,384 条） |
| `af_cluster` | AF-Cluster | 甘涵文 | MSA 聚类扰动 | 100 | DBSCAN 聚类 + AF2/ColabFold；过滤明显解折叠的低 pLDDT 垃圾结构 |
| `idpfold2` | IDPFold2 | 甘涵文 | 无 MSA 流匹配 + MoE | 500 | 采样后**必须**经 `CG2ALL` 完成全原子侧链重建 |
| `alphaflow` | AlphaFlow | 成继来 | AF2 底座流匹配 | 200 | 优先使用 `AlphaFlow-MD` 权重；可选 `AlphaFlow-PDB` 放独立目录 |

**独立消融对照**由王玺然完成，各自存放在 `data/ensembles/<model_id>/`，仅用于构象与机制讨论。两组均在配置的 `models` 列表之外，不计入 1850 帧的采样目标，不进入主表或阶段 4 对接。

- `atmos_1hka_init`（500 帧）从 `data/raw/1HKA_clean.pdb` 出发，与主组 `atmos` 比较起始结构敏感性。仅 AF3 起点组参与对接。
- `bioemu2_holo`（25 帧）在采样时加入 HHS，单独作为共折叠或诱导契合对照。

---

## 4. 按角色的阅读与执行路由

根据用户指派给你的具体任务，请按对应规范文档执行：

- **任务 A：在远程 GPU 上帮组员跑某个预测模型 / 整理并交付采样结果给王玺然**
  - 必读：`docs/02_model_sampling_spec.md` 与 `docs/02b_ensemble_handoff_guide.md`
  - 必做：使用 `data/raw/HPPK.fasta` → 先跑 10 帧 Smoke Test 并用 `scripts/01_validate_ensembles.py --models <model_id>` 验过 → 正式放量命名为 `<model_id>_frame_0001.pdb`（链 ID 统一为 `A`）→ 如实填写 `data/ensembles/<model_id>/run_metadata.json`（确保 `status="completed"` 且 `valid_frames` 等于通过数）→ 按 `docs/02b_ensemble_handoff_guide.md` 跑通质检与单模型预览，附带 `source_manifest.csv`、`sha256sums.txt` 打包为顶层 `<model_id>/` 的 `.tar.gz` 发给汇总负责人**王玺然**；Git **只提交** `data/ensembles/<model_id>/run_metadata.json`，严禁提交任何 `.pdb` 或压缩包。
- **任务 B：运行或扩展阶段 3 系综分析与代表构象筛选**
  - 必读：`docs/03_ensemble_analysis_spec.md` 与 `configs/project_config.yaml`
  - 入口：`python scripts/run_pipeline.py`（环境：`conda activate dev`，本次验证使用 Biotite 2.0.0）。
- **任务 C：执行阶段 4 `HHS` 分子对接与互作分析**
  - 必读：`docs/04_docking_interface_spec.md` 与 `data/selected_for_docking/manifest.csv`
  - 交付：按清单逐行将对接定量与互作恢复结果写入 `results/docking/docking_summary.csv`。
- **任务 D：阶段 5 可视化出图与阶段 6 书面报告撰写**
  - 必读：`plan.md` 与 `docs/01_project_overview.md`
  - 约束：核心交付为 **5 图 + 1 表** 与 **≤ 5000 字**书面报告（背景—研究方法—结果分析—讨论—参考文献），观点凝练、紧扣真实统计表数据、避免明显 AI 套话。
