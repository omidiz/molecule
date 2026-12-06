"""Combine independent layers into a compatibility score."""

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from molcompat.layers.base import Layer
from molcompat.molecule import Molecule


@dataclass(frozen=True)
class CompatibilityResult:
    """Per-layer scores (keyed by layer name) and their combined ``total``."""

    layer_scores: dict[str, float]
    total: float


class CompatibilityScorer:
    """Runs a set of layers on a molecule pair and combines their scores.

    ``combine`` is a weighted mean and is a PLACEHOLDER for the real compatibility
    formula: subclass and override it (or swap it) once the formula is defined.
    """

    def __init__(self, layers: Sequence[Layer], weights: Mapping[str, float] | None = None):
        if not layers:
            raise ValueError("at least one layer is required")
        names = [layer.name for layer in layers]
        if len(set(names)) != len(names):
            raise ValueError(f"layer names must be unique, got {names}")
        self.layers: tuple[Layer, ...] = tuple(layers)

        if weights is None:
            weights = dict.fromkeys(names, 1.0)
        if set(weights) != set(names):
            raise ValueError(
                f"weights keys {sorted(weights)} must match layer names {sorted(names)}"
            )
        values = list(weights.values())
        if any(not math.isfinite(w) or w < 0 for w in values) or sum(values) <= 0:
            raise ValueError("weights must be finite, non-negative, and not all zero")
        self.weights: dict[str, float] = dict(weights)

    @property
    def layer_names(self) -> tuple[str, ...]:
        return tuple(layer.name for layer in self.layers)

    def combine(self, scores: Mapping[str, float]) -> float:
        """Collapse per-layer scores into one number. Placeholder: weighted mean."""
        total_weight = sum(self.weights.values())
        return sum(self.weights[name] * s for name, s in scores.items()) / total_weight

    def score_pair(self, a: Molecule, b: Molecule) -> CompatibilityResult:
        layer_scores: dict[str, float] = {}
        for layer in self.layers:
            value = float(layer.score(a, b))
            if not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ValueError(
                    f"layer {layer.name!r} returned {value}; expected a float in [0, 1]"
                )
            layer_scores[layer.name] = value
        return CompatibilityResult(layer_scores=layer_scores, total=self.combine(layer_scores))

    def objectives(self, pairs: Iterable[tuple[Molecule, Molecule]]) -> np.ndarray:
        """Per-layer scores as an ``(n_pairs, n_layers)`` array, columns in layer order.

        This is the input for Pareto optimization (see ``molcompat.pareto``).
        """
        rows = [
            [self.score_pair(a, b).layer_scores[name] for name in self.layer_names]
            for a, b in pairs
        ]
        return np.asarray(rows, dtype=float).reshape(len(rows), len(self.layers))
