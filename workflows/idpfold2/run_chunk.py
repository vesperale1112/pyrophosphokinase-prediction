"""Run one seeded inference process, or precompute ESM2 before timing."""
import os
import random
import runpy
import sys
from pathlib import Path

import numpy as np
import torch


def main():
    repo = Path(os.environ["IDP_REPO"])
    os.chdir(repo)
    sys.path.insert(0, str(repo))
    if sys.argv[1] == "--embed":
        import pandas as pd
        from src.inference import GenerationDataset

        if not torch.cuda.is_available():
            raise RuntimeError("CUDA is required for this sampling workflow")
        GenerationDataset.get_esm_embedding(pd.read_csv(sys.argv[2]), sys.argv[3])
        return
    seed = int(os.environ["HPPK_SEED"])
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    runpy.run_path(str(repo / "src/inference.py"), run_name="__main__")


if __name__ == "__main__":
    main()
