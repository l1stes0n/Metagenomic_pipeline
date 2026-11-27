#!/usr/bin/env bash
set -euo pipefail
# Snakemake copies this hook into its environment cache: keep it standalone.
# The login node has no GPU, so torch is installed from the CUDA 12.1 wheels.
: "${CONDA_PREFIX:?Snakemake must activate the managed Conda environment}"
python -I - "$CONDA_PREFIX" <<'PY'
import importlib.metadata
import platform
from pathlib import Path
import subprocess
import sys

TORCH_VERSION = "2.5.1"
TORCH_INDEX = "https://download.pytorch.org/whl/cu121"


def main():
    prefix = Path(sys.argv[1]).resolve()
    if Path(sys.prefix).resolve() != prefix:
        raise RuntimeError("Refusing to install outside the active Conda environment")
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise RuntimeError("The managed SemiBin2 environment requires Linux x86_64")
    subprocess.run([
        sys.executable, "-I", "-m", "pip", "--isolated", "install", "--no-input",
        "--force-reinstall", "--index-url", TORCH_INDEX, "torch==" + TORCH_VERSION,
    ], check=True)
    installed = importlib.metadata.version("torch")
    if installed != TORCH_VERSION + "+cu121":
        raise RuntimeError("The installed PyTorch does not match the CUDA 12.1 build: " + installed)


if __name__ == "__main__":
    main()
PY
