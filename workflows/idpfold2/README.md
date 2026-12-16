# HPPK 的 IDPFold2 采样与交付

这个目录提供本组 IDPFold2 路线的运行脚本。使用仓库的 [成熟 HPPK 序列](../../data/raw/HPPK.fasta) 和团队 [质检与分析程序](../../scripts)。上游模型、权重、生成的结构与计时日志留在外部工作目录。请从此分支的仓库根目录开始。

```bash
git clone --branch workflow/idpfold2-repro --single-branch https://github.com/vesperale1112/pyrophosphokinase-prediction.git
cd pyrophosphokinase-prediction
export F="$PWD/workflows/idpfold2"
export W="$(dirname "$PWD")/hppk-work"
mkdir -p "$W/tmp" "$W/cache"
export TMPDIR="$W/tmp" XDG_CACHE_HOME="$W/cache" TORCH_HOME="$W/torch" PIP_CACHE_DIR="$W/cache/pip"
export CUDA_CACHE_PATH="$W/cache/cuda" PYTHONDONTWRITEBYTECODE=1
python3.11 -m unittest discover -s "$F" -p 'test_*.py'
```

在 WSL 中请先进入剩余空间足够的数据盘再克隆。开新终端时，从仓库根目录重新设置上面的环境变量。建议 Linux x86-64、Python 3.11、venv、Git 及 C/C++ 编译器。GPU 与 CPU 可以分机运行。GPU 端需要一张可见的 NVIDIA GPU 和 nvidia-smi。CPU 端重建需要 Linux 共享内存目录 /dev/shm。

## 1　准备运行环境

**GPU 端任选一种方式**

- Colab 用户打开 [采样笔记本](colab.ipynb)，选择 GPU，在临时运行时执行前三个代码单元。下载试跑 ZIP，保存为 CPU 端的 `$W/pilot.zip`。通过第 2 步的质检后再开启正式采样，将下载文件保存为 `$W/production.zip`。笔记本不挂载云盘，重置运行时会丢失未转存的文件。使用 Colab 时跳过下面所有本地 GPU 命令。
- Linux / WSL 单 GPU 用户在支持 CUDA 12.8 的环境中运行以下命令。脚本在独立环境内安装 PyTorch 与依赖，并验证上游入口。已有环境可跳过安装，确保使用 setup.sh 指定的 IDPFold2 版本。

```bash
python3.11 -m venv "$W/gpu"
source "$W/gpu/bin/activate"
bash "$F/setup.sh" gpu "$W"
```

**CPU 端**运行以下命令创建独立的 CG2ALL 和质检环境。安装脚本固定 [IDPFold2](https://github.com/Junjie-Zhu/IDPFold2/tree/be66d6ea280e140c87eeac61d6c7d4b33230c310)、[CG2ALL](https://github.com/huhlim/cg2all/tree/a00b8816736c08852944f147e39164d0f5e1834e)、作者版 MDTraj 和 SE3Transformer 的提交。CG2ALL 沿用本项目验证过的 CPU PyTorch、DGL 组合，避免上游旧版依赖覆盖环境。

```bash
bash "$F/setup.sh" cpu "$W"
```

首次运行需要联网获取 [IDPFold2 EMA 权重](https://zenodo.org/records/18239596)、ESM2 和 [CG2ALL 权重](https://huggingface.co/spaces/huhlim/cg2all/tree/main/model)。两个任务权重的文件名与校验值见 [common.py](common.py)。如 Zenodo 返回 403，可在 sample.py 命令后加 `--ckpt "$W/IDPFold2_ema_0.999_260114.pth"`，rebuild.py 同样支持 `--ckpt "$W/CalphaBasedModel.ckpt"`。仅加载来自可信发布者的权重。已有 ESM2 缓存可通过 TORCH_HOME 复用。

## 2　独立试跑 10 帧

本地 GPU 端从 FASTA 写出 HPPK.csv，计算 ESM2 第 33 层表征，再用单独种子生成 10 个 Cα 构象。采样不使用 MSA、配体或参考坐标。

```bash
"$W/gpu/bin/python" "$F/sample.py" "$W/IDPFold2" "$W/pilot" --smoke
cp "$W/pilot/chunks.zip" "$W/pilot.zip"
```

CPU 端将轨迹经 CalphaBasedModel 重建，调用团队 01_validate_ensembles.py 检查全原子结构。

```bash
"$W/cg/bin/python" "$F/rebuild.py" "$W/pilot.zip" "$W/pilot-aa" --smoke
"$W/qc/bin/python" "$F/finish.py" "$W/pilot-aa" "$W/pilot-check" --smoke
```

必须看到 **10/10**。若有失败，查看 `$W/pilot-check/raw_validation.csv` 的 issues，排查序列、缺原子、编号、断链及 Cα 间距。保留失败记录。需要重试时用新目录和 `--smoke-seed` 指定独立种子，禁止将试跑混入正式结果。试跑不生成正式交付包。

## 3　正式采样、重建、质检和打包

本地 GPU 端默认运行 11 批，每批 50 帧。种子从 20261216 递增至 20261226，max_batch_length 为 316，dt 为 0.005。重复执行同一命令会校验并复用已有完整批次。分机运行只需传输 ZIP。若使用默认自动下载的试跑权重，可以追加 `--ckpt "$W/pilot/IDPFold2_ema_0.999_260114.pth"` 复用。

```bash
"$W/gpu/bin/python" "$F/sample.py" "$W/IDPFold2" "$W/production"
cp "$W/production/chunks.zip" "$W/production.zip"
```

CPU 端按以下顺序运行。重建与质检的输出路径必须尚未创建，失败后更换相应目录，避免混入旧帧。

```bash
"$W/cg/bin/python" "$F/rebuild.py" "$W/production.zip" "$W/raw"
"$W/qc/bin/python" "$F/finish.py" "$W/raw" "$W/delivery"
"$W/qc/bin/python" "$F/plot.py" "$W/delivery/preview"
(cd "$W/delivery/ensembles/idpfold2" && sha256sum -c sha256sums.txt)
```

- ZIP 应有按序编号的 chunk_01/HPPK.pdb 等文件及 colab_timings.csv。老版 ZIP 仅含分块，可给 rebuild.py 加 `--timings "$W/colab_timings.csv"`。已重建的旧目录需有 frames/idpfold2 和 sources.csv，可直接给 finish.py 提供 `--timings` 及 `--rebuild-seconds`，只填写原始日志中记录的秒数。
- 重建使用 CPU、batch 1、proc 1。程序按原始模型顺序保留前 500 个质检通过的结构，统一链 A 并连续编号。少于 500 个即中止，可在同一采样目录用 `--chunks 12` 追加一批，再将新 ZIP 送入新的重建与交付目录。
- 复检调用团队 run_pipeline.py 的单模型预览模式，跳过 fpocket，不导出对接代表。只有 500/500 合格、模型状态 completed、计数正确并核对包内每个文件的 SHA256 后才生成正式压缩包。

## 4　结果与复核

| 相对 delivery 的路径 | 内容 |
| --- | --- |
| raw_validation.csv | 原始逐帧质检 |
| preview/tables/model_summary.csv | 模型状态、RMSD、命中率、效率 |
| preview/clustering/cluster_summary.csv | 簇占比与中心帧 |
| preview/idpfold2.png | 口袋 RMSD 与簇占比图 |
| ensembles/idpfold2/ | 500 个 PDB、run_metadata.json、七列 source_manifest.csv 与 sha256sums.txt |
| idpfold2.tar.gz | 仅含上述 idpfold2/ 文件，供组内交接 |

计时为每批推理进程墙钟时间之和加 CPU 重建时间。环境安装、权重下载、ESM2 预计算、文件传输、质检和打包不计入。显存来自 nvidia-smi 每秒采样的整卡峰值。元数据沿用团队模板中的分工字段，filtered_out_frames 包括质检失败帧和合格备用帧。预览表含运行路径，请勿直接公开整个工作目录。

采样数值受硬件及软件版本影响，脚本从实际输出统计结果。团队后续统一对接与跨模型汇总见 [交接指南](../../docs/02b_ensemble_handoff_guide.md)。
