#!/usr/bin/env bash
# Run inside the intended Python environment. External packages stay outside Git.
set -euo pipefail
mode=${1:?use gpu, colab or cpu}
root=${2:?pass an external working directory}
mkdir -p "$root"
root=$(cd "$root" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
export PIP_CACHE_DIR="$root/cache/pip" TMPDIR="$root/tmp"
mkdir -p "$TMPDIR"

checkout() {
    local dest="$root/${1##*/}"
    if [[ ! -d "$dest" ]]; then
        git clone "https://github.com/$1.git" "$dest"
        git -C "$dest" checkout --detach "$2"
    fi
    [[ "$(git -C "$dest" rev-parse HEAD)" == "$2" ]] || {
        echo "Wrong revision at $dest. Use an empty working directory." >&2
        exit 1
    }
}

case "$mode" in
gpu|colab)
    checkout Junjie-Zhu/IDPFold2 be66d6ea280e140c87eeac61d6c7d4b33230c310
    if [[ "$mode" == gpu ]]; then
        python -m pip install torch==2.11.0 --index-url https://download.pytorch.org/whl/cu128
        python -m pip install -r "$here/requirements-gpu.txt"
    else
        # Reuse the Colab CUDA, NumPy and pandas builds.
        python -m pip install einops dm-tree loguru hydra-core==1.3.1 biotite biopandas \
            wget==3.2 cpdb-protein biopython torch-geometric fair-esm==2.0.0
    fi
    python -c 'import torch, esm; assert torch.cuda.is_available(), "Select a GPU runtime"'
    IDP_REPO="$root/IDPFold2" HPPK_SEED=0 python "$here/run_chunk.py" --help
    ;;
cpu)
    checkout huhlim/mdtraj 05907b19350e6c988ca6feea3fff7a363654e2a5
    checkout huhlim/SE3Transformer be1cd1391ff3e6fd199a4dd6687c3508e42f4b06
    checkout huhlim/cg2all a00b8816736c08852944f147e39164d0f5e1834e
    python3.11 -m venv "$root/cg"
    python3.11 -m venv "$root/qc"
    cg="$root/cg/bin/python"
    qc="$root/qc/bin/python"
    "$cg" -m pip install 'setuptools<81' wheel 'Cython>=3' 'versioneer[toml]' \
        numpy==1.26.4 scipy pyparsing packaging netCDF4 astunparse
    "$cg" -m pip install torch==2.2.2+cpu --index-url https://download.pytorch.org/whl/cpu
    "$cg" -m pip install dgl==1.1.3 e3nn==0.5.1 ml-collections==0.1.1 tqdm 'numpy<2'
    # Use the author's MDTraj fork and keep the tested CPU torch/DGL pair.
    "$cg" -m pip install --no-build-isolation --no-deps "$root/mdtraj"
    "$cg" -m pip install --no-deps "$root/SE3Transformer" "$root/cg2all"
    "$root/cg/bin/convert_cg2all" --help
    "$qc" -m pip install -r "$here/../../requirements.txt" \
        biotite==1.6.0 numpy==2.4.6 pandas==3.1.2 scipy==1.17.1 \
        scikit-learn==1.9.1 matplotlib
    "$qc" "$here/../../scripts/run_pipeline.py" --help
    ;;
*) echo "Expected gpu, colab or cpu" >&2; exit 2 ;;
esac
