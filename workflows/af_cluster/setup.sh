#!/usr/bin/env bash
set -euo pipefail
mode=${1:?choose local, gpu or colab}
work=${2:?external work directory}
mkdir -p "$work"
work=$(cd "$work" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR="$work/tmp" PIP_CACHE_DIR="$work/cache/pip"
mkdir -p "$TMPDIR"

case "$mode" in
local)
    rev=6b22451c5a9def576f43824bb5573a9c1faf6c55
    if [[ ! -e "$work/AF_Cluster" ]]; then
        git clone https://github.com/HWaymentSteele/AF_Cluster.git "$work/AF_Cluster"
        git -C "$work/AF_Cluster" checkout --detach "$rev"
    fi
    [[ "$(git -C "$work/AF_Cluster" rev-parse HEAD)" == "$rev" ]] || exit 1
    python3.11 -m venv "$work/af"
    python3.11 -m venv "$work/qc"
    af="$work/af/bin/python"
    qc="$work/qc/bin/python"
    "$af" -m pip install 'colabfold[alphafold]==1.6.3' jax==0.10.2 numpy==2.4.6 \
        pandas==2.3.3 biopython==1.85 scikit-learn==1.9.1 polyleven==0.12.0
    "$qc" -m pip install -r "$here/../../requirements.txt" biotite==1.6.0 \
        numpy==2.4.6 pandas==3.1.2 scikit-learn==1.9.1 scipy==1.17.1 matplotlib
    "$af" "$work/AF_Cluster/scripts/ClusterMSA.py" --help
    "$qc" "$here/../../scripts/run_pipeline.py" --help
    ;;
gpu)
    python3.11 -m venv "$work/gpu"
    gpu="$work/gpu/bin/python"
    "$gpu" -m pip install 'jax[cuda12]==0.10.2' 'colabfold[alphafold]==1.6.3'
    ;;
colab)
    gpu=$(command -v python)
    "$gpu" -m pip install 'colabfold[alphafold-minus-jax] @ git+https://github.com/sokrypton/ColabFold.git@1b5ff19cd16515b6e7d888d0ebeb3f4872ea66d9'
    ;;
*) echo "Select local, gpu or colab" >&2; exit 2 ;;
esac

if [[ "$mode" != local ]]; then
    "$gpu" -c 'import jax; assert jax.default_backend()=="gpu", "GPU unavailable"'
    "$gpu" -m colabfold.batch --help
    "$gpu" -m colabfold.download
fi
