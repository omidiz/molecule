"""Where am I running (laptop vs. Kaggle), where do data/outputs live, and seeding."""

import importlib.util
import os
import platform
import random
import sys
from pathlib import Path
from typing import Any

import numpy as np

KAGGLE_INPUT = Path("/kaggle/input")
KAGGLE_WORKING = Path("/kaggle/working")
DATA_DIR_ENV = "MOLCOMPAT_DATA_DIR"
OUTPUT_DIR_ENV = "MOLCOMPAT_OUTPUT_DIR"
CACHE_DIR_ENV = "MOLCOMPAT_CACHE_DIR"


def is_kaggle() -> bool:
    return "KAGGLE_KERNEL_RUN_TYPE" in os.environ or KAGGLE_WORKING.is_dir()


def data_dir() -> Path:
    """Input data: ``$MOLCOMPAT_DATA_DIR``, else ``/kaggle/input`` on Kaggle, else ``./data``."""
    if override := os.environ.get(DATA_DIR_ENV):
        return Path(override)
    return KAGGLE_INPUT if is_kaggle() else Path.cwd() / "data"


def output_dir() -> Path:
    """Results: ``$MOLCOMPAT_OUTPUT_DIR``, else ``/kaggle/working`` on Kaggle, else ``./outputs``.

    Only the path is returned; callers create it. Kaggle keeps files in /kaggle/working.
    """
    if override := os.environ.get(OUTPUT_DIR_ENV):
        return Path(override)
    return KAGGLE_WORKING if is_kaggle() else Path.cwd() / "outputs"


def cache_dir() -> Path:
    """Writable place for downloads: ``$MOLCOMPAT_CACHE_DIR``, else ``/kaggle/working/cache`` on
    Kaggle (``/kaggle/input`` is read-only), else ``./data/raw``."""
    if override := os.environ.get(CACHE_DIR_ENV):
        return Path(override)
    return KAGGLE_WORKING / "cache" if is_kaggle() else Path.cwd() / "data" / "raw"


def set_seed(seed: int) -> np.random.Generator:
    """Seed ``random``, NumPy's legacy global state and torch (if installed).

    Returns a fresh ``np.random.Generator``; prefer passing that around over global state.
    Seeding alone does not make GPU kernels deterministic.
    """
    if not isinstance(seed, int) or seed < 0:
        raise ValueError(f"seed must be a non-negative int, got {seed!r}")
    random.seed(seed)
    np.random.seed(seed)  # noqa: NPY002 - for third-party code that uses the legacy global
    if importlib.util.find_spec("torch") is not None:
        import torch

        torch.manual_seed(seed)  # also seeds all CUDA devices
    return np.random.default_rng(seed)


def describe_environment() -> dict[str, Any]:
    """Snapshot of the runtime, handy at the top of a Kaggle notebook and in logs."""
    info: dict[str, Any] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "on_kaggle": is_kaggle(),
        "data_dir": str(data_dir()),
        "output_dir": str(output_dir()),
        "cache_dir": str(cache_dir()),
        "rdkit": None,
        "torch": None,
        "cuda_available": False,
        "cuda_devices": [],
    }
    if importlib.util.find_spec("rdkit") is not None:
        import rdkit

        info["rdkit"] = rdkit.__version__
    if importlib.util.find_spec("torch") is not None:
        import torch

        info["torch"] = torch.__version__
        info["cuda_available"] = torch.cuda.is_available()
        info["cuda_devices"] = [
            torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())
        ]
    return info
