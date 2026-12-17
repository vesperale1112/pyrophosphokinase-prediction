# HPPK 的 AF-Cluster 复现流程

本目录负责从 [HPPK 成熟序列](../../data/raw/HPPK.fasta) 准备多序列比对、DBSCAN 聚类、候选抽样、ColabFold 单 GPU 预测、团队质检和交接。模型参数、比对、预测和交付包都保存在仓库外。代码不需要个人云盘、预制输入包或私人账号。

## 1　Linux / WSL 准备环境

在空间充足的数据盘上执行。需要 Python 3.11、venv 和 Git。local 安装独立的候选准备与质检环境，固定 [AF_Cluster](https://github.com/HWaymentSteele/AF_Cluster/tree/6b22451c5a9def576f43824bb5573a9c1faf6c55) 和依赖版本。使用同一终端执行后续命令，新终端需重新设置环境变量。

```bash
git clone --single-branch -b workflow/af-cluster-repro https://github.com/vesperale1112/pyrophosphokinase-prediction.git
cd pyrophosphokinase-prediction
export F="$PWD/workflows/af_cluster"
export W="$(dirname "$PWD")/hppk-af-work"
export TMPDIR="$W/tmp" XDG_CACHE_HOME="$W/cache" PIP_CACHE_DIR="$W/cache/pip"
export CUDA_CACHE_PATH="$W/cache/cuda" JAX_COMPILATION_CACHE_DIR="$W/cache/jax"
export XLA_PYTHON_CLIENT_PREALLOCATE=false PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$CUDA_CACHE_PATH" "$JAX_COMPILATION_CACHE_DIR"
bash "$F/setup.sh" local "$W"
"$W/af/bin/python" -m unittest discover -s "$F" -p 'test_*.py'
```

## 2　一次生成试跑和正式候选包

以下三条命令**任选一条**。已有比对时优先复用。只有显式使用 `--search` 才会把仓库中的公开 HPPK 序列提交给 ColabFold 公共 MSA 检索服务。检索库会更新，复核历史批次应保留原始 A3M、聚类目录和当时的输入 ZIP。

```bash
# 从公开序列开始
"$W/af/bin/python" "$F/prepare.py" "$W/plan" --repo "$W/AF_Cluster" --search

# 或从原始 MSA 开始
"$W/af/bin/python" "$F/prepare.py" "$W/plan" --repo "$W/AF_Cluster" --msa "$W/HPPK.a3m"

# 或复用同版本及参数的 HPPK_cluster_metadata.tsv 和各簇 A3M
"$W/af/bin/python" "$F/prepare.py" "$W/plan" --clusters "$W/clusters"
```

固定使用先前扫描选定的 eps 11.0、min_samples 3 和缺口比例阈值 0.25。脚本按同源序列数（簇大小减去查询序列）加权、不放回抽样，先用种子 42 抽取 10 个试跑簇，再排除这批簇，用种子 20261217 预登记 200 个正式候选，分 10 批，每批 20 个。可用簇不足会报错。生成 `plan/pilot.zip`、`plan/production.zip` 和对应的抽样清单。预测和质检必须使用同一个输入 ZIP，程序会核对其 SHA256。

## 3　单 GPU 预测

**Colab** 可直接使用 [colab.ipynb](colab.ipynb)。选择新的单 GPU 运行时，上传 pilot.zip，先把下载文件保存为 `$W/pilot_predictions.zip`。通过第 4 节试跑检查后，在上传单元切换为 production 并上传 production.zip，下载文件保存为 `$W/production_predictions.zip`。关闭运行时前保存文件，临时运行时销毁后不能原地续跑。

**Linux / WSL GPU** 需要兼容 CUDA 12 的 NVIDIA 驱动和 nvidia-smi。使用以下命令替代笔记本。已有权重可在 predict.py 后追加 `--data` 指向 ColabFold 的参数根目录。WSL 如遇 JAX 命令缓冲区兼容问题，可先执行 `export XLA_FLAGS="--xla_gpu_enable_command_buffer="`。

```bash
bash "$F/setup.sh" gpu "$W"
"$W/gpu/bin/python" "$F/predict.py" "$W/plan/pilot.zip" "$W/pilot"
cp "$W/pilot/predictions.zip" "$W/pilot_predictions.zip"
```

## 4　先验收试跑，再运行正式批次

```bash
"$W/qc/bin/python" "$F/finish.py" "$W/plan/pilot.zip" "$W/pilot_predictions.zip" "$W/check-pilot"
```

试跑要求 10/10 通过，仅出质检记录。未通过时检查低置信度、序列、断链和残基编号等问题，保留失败记录。通过后再进行正式预测。使用 Colab 时跳过下面两条本地 GPU 命令。

```bash
"$W/gpu/bin/python" "$F/predict.py" "$W/plan/production.zip" "$W/production"
cp "$W/production/predictions.zip" "$W/production_predictions.zip"
```

使用 ColabFold 1.6.3 的 alphafold2_ptm、model 1、单种子、3 次 recycle、max-msa 128:256、fast 编译，关闭模板和结构松弛。每个簇直接使用本地 A3M。每批结束检查平均 Cα pLDDT ≥ 50 的累计数量，达到 100 后暂停。每批完成时保存校验值、计时与 ZIP，原目录重跑时核对已完成的批次。

## 5　质检、补位、预览与交接

```bash
"$W/qc/bin/python" "$F/finish.py" "$W/plan/production.zip" "$W/production_predictions.zip" "$W/delivery"
"$W/qc/bin/python" "$F/plot.py" "$W/delivery/preview"
(cd "$W/delivery/ensembles/af_cluster" && sha256sum -c sha256sums.txt)
```

- finish.py 检查输入摘要、批次、种子与 PDB 集合。仅对原版无摘要的历史压缩包，可在确认原始候选顺序一致后显式加 `--legacy`。
- 先过滤低置信度，再对所有达到阈值的候选运行 [团队质检](../../scripts/01_validate_ensembles.py)。按候选顺序取前 100 个合格结构，失败帧由下一合格候选补位，不按参考结构相似度挑选。链名统一为 A，B-factor 以 0–100 标度记录 pLDDT。
- 若不足 100 帧，用原预测目录和原输入包重跑 predict.py，将 `--min-batches` 设为已完成批数加一，最多 10 批。重新下载或复制更新后的预测包，使用新的质检输出目录。全部用尽仍不足时停止打包并复核方案。
- [单模型预览](../../scripts/run_pipeline.py) 使用独立输出目录，跳过 fpocket，不导出对接代表。最终 100/100 通过、状态 completed 且压缩包逐文件校验通过后才交接。耗时按 AF2 各批次墙钟时间求和，不含检索、聚类、试跑和质检。显存为 nvidia-smi 每秒采样的整卡峰值。

| delivery 下的文件 | 用途 |
| --- | --- |
| audit.csv、candidate_validation.csv | 按原顺序追溯置信度、候选质检编号、淘汰原因和交付编号 |
| preview/tables/model_summary.csv | 预览计数、双参考 RMSD、命中率和效率 |
| preview/af_cluster.png | 口袋 RMSD 与置信度分布 |
| ensembles/af_cluster/ | 结构文件、七列来源清单、运行元数据、SHA256 清单 |
| af_cluster.tar.gz | 顶层为 af_cluster/ 的组内交付包 |

后续跨模型分析与对接按 [团队交接指南](../../docs/02b_ensemble_handoff_guide.md) 执行。请将所有本地运行产物留在工作目录。
