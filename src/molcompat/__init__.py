"""molcompat: three-layer molecular compatibility scoring + Pareto optimization."""

from importlib.metadata import PackageNotFoundError, version

from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.pareto import non_dominated_mask
from molcompat.scoring import CompatibilityResult, CompatibilityScorer, feature_table
from molcompat.target import Target

try:
    __version__ = version("molcompat")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "0+unknown"

__all__ = [
    "CompatibilityResult",
    "CompatibilityScorer",
    "Layer",
    "LayerResult",
    "Molecule",
    "Target",
    "__version__",
    "feature_table",
    "non_dominated_mask",
]
