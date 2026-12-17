# 04. 阶段 4 分子对接接口规范（供分子对接同学及协作 AI）

本文件定义阶段 3 向阶段 4（小分子 `HHS` 分子对接与互作分析）交付的**标准输入文件、统一盒子参数、对照验证标准及回填结果 CSV 契约**。

---

## 一、输入文件与统一坐标系

### 1. 核对本批受体
以 [manifest.csv](../data/selected_for_docking/manifest.csv) 为准，`relative_pdb_path` 相对于 `data/selected_for_docking/`。初始清单只有两行，可先验收晶体对照。7 个主模型（采样目标共 1850 帧）各选最多 10 个代表构象，另加两个晶体对照，清单最多 72 行。开始对接后保留该批清单，回填前核对来源帧。

- **对照结构（2 个，已就绪）**：
  - `controls/3IP0_holo_control.pdb`：**阳性对照（Redocking）**，去除了 `HHS`/`HHR`/`APC`/`MG`/水分子，保留 `altloc="occupancy"` 清洗重原子（1266 原子，含兼容 `HHS` 的 `TRP 89-B` 和 `ARG 92-A`）。
  - `controls/1HKA_apo_control.pdb`：**阴性对照（Apo Docking）**，已按刚体核心对齐至 `3IP0` 坐标系。
- **预测代表构象（待阶段 3 导出，每个模型最多 10 个）**：
  - 存放于 `alphafold3/`、`bioemu2_static/`、`bioemu2/`、`atmos/`、`af_cluster/`、`idpfold2/`、`alphaflow/` 下，命名格式为 `<model_id>_sel01_<reason>.pdb`。
  - BioEmu2 的无模板 Apo 静态预测组 `bioemu2_static` 与 Apo 平衡采样组 `bioemu2` 分别对接和回填。ATMOS 只对接 AF3 起点的 `atmos`。
  - 阶段 3 先质检，再按刚体核心对齐至 `3IP0`。对已导出的结构统一准备受体并共用同一个对接盒子。

**两组独立消融对照不进入阶段 4。** `atmos_1hka_init` 仅用于比较 ATMOS 起点敏感性。`bioemu2_holo` 采样时已加入 HHS，即使导出时去除配体也不参与盲对接。

### 2. 配体 `HHS`（6-羧基喋呤）参考文件与准备规范
位于 `data/raw/`：
- **`HHS_crystal.pdb`**（15 重原子，提取自 `3IP0` `BHHS A 182`）：用于定义口袋、定位对接盒子和评估姿态。禁止直接把晶体坐标作为初始对接输入。
- **`HHS_ideal.sdf` & `HHS.cif`**：RCSB 官方无偏理想构象与化学定义。
- **官方 SMILES 与质子化建议**：
  - 中性形式（RCSB CCD）：`NC1=Nc2ncc(nc2C(=O)N1)C(O)=O`（`C7 H5 N5 O3`，MW 207.15）
  - 本组 pH 7.4 对接采用的羧酸根形式（记录为统一质子化假设）：`NC1=Nc2ncc(nc2C(=O)N1)C([O-])=O`
- **准备步骤**：由 pH 7.4 羧酸根 SMILES 使用 **RDKit（ETKDG）+ Meeko** 从头生成无偏 3D 构象，完成加氢、Gasteiger 电荷分配与可旋转键设置，导出 `.pdbqt`（供 AutoDock Vina）。
- **受体准备**：对本批清单中的蛋白 PDB 统一使用 **Meeko** 加极性氢并计算电荷转为 `.pdbqt`，**保持坐标不变（禁止重新平移居中）**。

---

## 二、统一对接盒子参数（`3IP0` 坐标系）

摘自 [data/raw/pocket_motif.json](../data/raw/pocket_motif.json)（以 `3IP0` 晶体 `HHS` 15 个重原子质心为中心）：

```yaml
center_x: -5.069
center_y:  6.965
center_z:  8.024
size_x:   20.0
size_y:   20.0
size_z:   20.0
```

> 统一对接工具与参数：**AutoDock Vina**，固定设置 `exhaustiveness = 32`、`num_modes = 9`（仅用 AutoDock Vina，不运行 GNINA）。

---

## 三、对照验证与三项判定指标

### 1. 必过基线验证（先跑两个对照，再做批量对接）
- **阳性对照 (`3IP0_holo_control.pdb`)**：重对接（Redocking）`HHS` 应准确复现 `HHS_crystal.pdb` 结合模式，**配体对称感知重原子 RMSD < 2.0 Å**（理想情况 < 1.0 Å），记录基准结合能 $E_{\text{3IP0}}$。
- **阴性对照 (`1HKA_apo_control.pdb`)**：记录打分、姿态偏差和关键互作，比较缺少环包覆时的表现。即使 Apo 也能复现晶体姿态，仍按实测值报告，讨论对照的区分能力。

### 2. 三项定量与定性判定指标
1. **对接打分**：Top-1 姿态的 Vina Affinity (`kcal/mol`)，同时记录所有 9 个姿态中 Best-RMSD 姿态对应的 Vina Affinity。
2. **配体姿态 RMSD（Ligand Heavy-atom RMSD）**：由于受体已统一对齐至 `3IP0` 坐标系，直接计算对接所得 `HHS` 姿态与 `data/raw/HHS_crystal.pdb` 的**非拟合（in-place）重原子 RMSD**（注意处理羧基 `O6A`/`O6B` 氧原子对称性，推荐 `spyrmsd` 或 RDKit `CalcRMS` 对称匹配）。**< 2.0 Å 判定为成功复现晶体结合模式**。
3. **关键非共价互作恢复**（统一使用 **PyMOL** 检查，对照 `3IP0` 真值互作）：
   - 芳香 π–π 堆积：**`TYR 53`**、**`PHE 123`**
   - 关键氢键/盐桥：**`THR 42`**、**`PRO 43`**（主链 O）、**`ASN 55`**、**`ASP 95`**、**`ARG 92`**（Loop 3 关键门控残基）
   - 疏水封盖接触：**`LEU 45`**（Loop 2）、**`TRP 89`**（Loop 3）

---

## 四、回填结果文件契约（`results/docking/docking_summary.csv`）

每个已对接受体占一行，按实际清单数量回填。将汇总表保存为 **`results/docking/docking_summary.csv`**（模板见 `results/docking/docking_summary_template.csv`）。将各组**最佳对接复合物姿态**留在本地 `results/docking/best_poses/`，另行交给出图同学。若每个主模型保留 1 个 Top-1 姿态，加上两个晶体对照，最多共 9 个 `.pdb`/`.sdf` 文件。该目录由 Git 忽略。

`docking_summary.csv` 约定列名如下：

| 列名 | 类型 | 含义 |
| :--- | :--- | :--- |
| `docking_id` | string | 与 `data/selected_for_docking/manifest.csv` 严格一致的唯一 ID |
| `model_id` | string | `control` / `alphafold3` / `bioemu2_static` / `bioemu2` / `atmos` / `af_cluster` / `idpfold2` / `alphaflow` |
| `source_frame_id` | string | 原始帧名（对应 `per_frame_metrics.csv`） |
| `vina_top1_affinity` | float | AutoDock Vina 第 1 姿态预测打分（kcal/mol，同一协议下越负越有利） |
| `vina_top1_ligand_rmsd` | float | 第 1 姿态相对 `HHS_crystal.pdb` 的重原子 RMSD（Å） |
| `vina_best_rmsd_pose_rank` | int | 9 个姿态中 Ligand RMSD 最小者的排名（1–9） |
| `vina_best_ligand_rmsd` | float | 所有姿态中的最小 Ligand 重原子 RMSD（Å） |
| `vina_best_rmsd_affinity` | float | 最小 RMSD 姿态对应的 Vina Affinity（kcal/mol） |
| `pose_success_lt2A` | bool | `vina_top1_ligand_rmsd < 2.0`（固定用 Top-1，其他姿态单列） |
| `recovered_pi_stack_tyr53_phe123` | int | 恢复的芳香堆积数（0 / 1 / 2） |
| `recovered_hbonds_count` | int | 恢复的 `3IP0` 关键氢键数（对照 THR42/PRO43/ASN55/ARG92/ASP95） |
| `recovered_key_residues` | string | 分号分隔的已恢复关键互作残基列表，如 `THR42;PRO43;TYR53;ASN55;ARG92;ASP95;PHE123` |
| `notes` | string | 异常说明（如配体翻出盒子、位阻等） |
