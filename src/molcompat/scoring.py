"""Combine independent layers into a compatibility score."""

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target

if TYPE_CHECKING:
    from molcompat.formula import CompatibilityFormula


@dataclass(frozen=True)
class CompatibilityResult:
    """Everything the layers returned for one candidate, plus the combined ``total``.

    ``total`` is the combination of the layer scores (or features, with a formula). A veto does
    NOT change it unless the scorer's formula has a ``soft`` or ``hard`` veto gate; either way
    check ``vetoed`` and decide (e.g. drop vetoed candidates before Pareto selection).
    """

    layer_results: Mapping[str, LayerResult]
    total: float

    @property
    def layer_scores(self) -> dict[str, float]:
        return {name: r.score for name, r in self.layer_results.items()}

    @property
    def vetoed(self) -> bool:
        return any(r.veto for r in self.layer_results.values())

    @property
    def veto_reasons(self) -> tuple[str, ...]:
        """Reasons prefixed with the vetoing layer, e.g. ``"chemistry: PAINS:catechol_A(92)"``."""
        return tuple(
            f"{name}: {reason}"
            for name, r in self.layer_results.items()
            for reason in r.veto_reasons
        )

    @property
    def features(self) -> dict[str, float]:
        """All layer features in one flat dict keyed ``"<layer>.<feature>"``."""
        return {
            f"{name}.{key}": value
            for name, r in self.layer_results.items()
            for key, value in r.features.items()
        }


def feature_table(results: Sequence[CompatibilityResult]) -> tuple[list[str], np.ndarray]:
    """Stack flat features into ``(column_names, matrix)`` for fitting formula weights.

    Columns follow the first result's order; every result must have exactly the same features.
    """
    if not results:
        return [], np.empty((0, 0))
    names = list(results[0].features)
    rows = []
    for result in results:
        feats = result.features
        if feats.keys() != set(names):
            raise ValueError("results have different feature sets; use identical layer configs")
        rows.append([feats[n] for n in names])
    return names, np.asarray(rows, dtype=float)


class CompatibilityScorer:
    """Runs a set of layers on a candidate (and optional target) and combines them.

    Without a ``formula`` the total is ``combine``: a weighted mean of the layer scores, a
    PLACEHOLDER kept for backward compatibility. With a ``CompatibilityFormula`` (typically
    fitted, see ``molcompat.formula`` / ``molcompat train``) the total is computed from the
    layers' FEATURES by the formula, including its veto gate. The formula decides which
    layers matter: layers it does not know are ignored, and layers it knows but this scorer
    lacks are simply unavailable (it renormalizes over the rest).
    """

    def __init__(
        self,
        layers: Sequence[Layer],
        weights: Mapping[str, float] | None = None,
        formula: "CompatibilityFormula | None" = None,
    ):
        if not layers:
            raise ValueError("at least one layer is required")
        if formula is not None and weights is not None:
            raise ValueError("pass a formula or weights, not both")
        self.formula = formula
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

    def score(self, molecule: Molecule, target: Target | None = None) -> CompatibilityResult:
        return self.score_many([molecule], target)[0]

    def score_many(
        self, molecules: Iterable[Molecule], target: Target | None = None
    ) -> list[CompatibilityResult]:
        """Score every candidate; each layer sees the whole batch (see ``Layer.score_many``)."""
        batch = list(molecules)
        per_layer: dict[str, list[LayerResult]] = {}
        for layer in self.layers:
            results = layer.score_many(batch, target)
            if len(results) != len(batch):
                raise ValueError(
                    f"layer {layer.name!r} returned {len(results)} results "
                    f"for {len(batch)} molecules"
                )
            for result in results:
                if not isinstance(result, LayerResult):
                    raise TypeError(
                        f"layer {layer.name!r} must return a LayerResult, "
                        f"got {type(result).__name__}"
                    )
            per_layer[layer.name] = list(results)
        out = []
        for i in range(len(batch)):
            layer_results = {name: results[i] for name, results in per_layer.items()}
            if self.formula is not None:
                label = batch[i].name or batch[i].smiles
                draft = CompatibilityResult(layer_results=layer_results, total=0.0)
                try:
                    total = self.formula.score_result(draft)
                except ValueError as exc:
                    raise ValueError(f"cannot score {label!r}: {exc}") from exc
            else:
                total = self.combine({name: r.score for name, r in layer_results.items()})
            out.append(CompatibilityResult(layer_results=layer_results, total=total))
        return out

    def objectives(self, molecules: Iterable[Molecule], target: Target | None = None) -> np.ndarray:
        """Per-layer scores as an ``(n_molecules, n_layers)`` array, columns in layer order.

        This is the input for Pareto optimization (see ``molcompat.pareto``). It does not
        drop vetoed candidates; use ``score_many`` and ``CompatibilityResult.vetoed`` for that.
        """
        rows = [
            [result.layer_results[name].score for name in self.layer_names]
            for result in self.score_many(molecules, target)
        ]
        return np.asarray(rows, dtype=float).reshape(len(rows), len(self.layers))
