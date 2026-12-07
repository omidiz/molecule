"""The feature table a benchmark runs on: one row per labelled molecule, one column per feature.

A table is built once by scoring the molecules with the layers (this is the expensive step; on
Kaggle the physics/biology columns come from the precomputed feature cache) and is then reused by
every method and every fold. Missing values are NaN, never filled here.
"""

import math
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

from molcompat.backends.base import CacheMiss
from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target


@dataclass(frozen=True)
class FeatureTable:
    """Flat ``"<layer>.<feature>"`` features, labels (1 = compatible), scaffold groups, vetoes.

    ``X`` has NaN where a feature is missing; ``n_vetoes`` counts the vetoing layers per row;
    ``notes`` records what building the table dropped or could not do.
    """

    names: tuple[str, ...]
    X: np.ndarray
    y: np.ndarray
    groups: tuple[str, ...]
    n_vetoes: np.ndarray
    smiles: tuple[str, ...] = ()
    notes: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        n = len(self.y)
        X = np.asarray(self.X, dtype=float)
        if X.shape != (n, len(self.names)):
            raise ValueError(f"X must have shape ({n}, {len(self.names)}), got {X.shape}")
        y = np.asarray(self.y, dtype=float)
        if not np.isin(y, (0.0, 1.0)).all():
            raise ValueError("labels must be 0 or 1 (1 = compatible)")
        if len(self.groups) != n or len(self.n_vetoes) != n:
            raise ValueError("groups and n_vetoes must have one entry per row")
        if self.smiles and len(self.smiles) != n:
            raise ValueError("smiles must have one entry per row")
        if len(set(self.names)) != len(self.names):
            raise ValueError("feature names must be unique")
        object.__setattr__(self, "X", X)
        object.__setattr__(self, "y", y)
        object.__setattr__(self, "n_vetoes", np.asarray(self.n_vetoes, dtype=float))
        object.__setattr__(self, "groups", tuple(str(g) for g in self.groups))

    def __len__(self) -> int:
        return len(self.y)

    @property
    def layers(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(name.split(".", 1)[0] for name in self.names))

    def columns(self) -> dict[str, np.ndarray]:
        return {name: self.X[:, j] for j, name in enumerate(self.names)}

    def subset(self, indices: Sequence[int]) -> "FeatureTable":
        idx = np.asarray(indices, dtype=np.int64)
        return FeatureTable(
            self.names,
            self.X[idx],
            self.y[idx],
            tuple(self.groups[i] for i in idx),
            self.n_vetoes[idx],
            tuple(self.smiles[i] for i in idx) if self.smiles else (),
            self.notes,
        )

    def layer_coverage(self) -> dict[str, float]:
        """Share of rows with at least one finite feature, per layer."""
        coverage = {}
        for layer in self.layers:
            cols = [j for j, name in enumerate(self.names) if name.split(".", 1)[0] == layer]
            coverage[layer] = (
                float(np.isfinite(self.X[:, cols]).any(axis=1).mean()) if len(self) else 0.0
            )
        return coverage


def check_coverage(table: FeatureTable, min_coverage: float, layers: Sequence[str] = ()) -> None:
    """Raise if a layer has finite features for fewer than ``min_coverage`` of the rows.

    A layer that is mostly empty (e.g. a Boltz-2 cache computed for a different molecule list)
    would otherwise quietly turn the benchmark into a one-layer benchmark.
    """
    if not 0.0 <= min_coverage <= 1.0:
        raise ValueError("min_coverage must be in [0, 1]")
    coverage = table.layer_coverage()
    wanted = list(layers) or list(coverage)
    missing = [name for name in wanted if name not in coverage]
    thin = {name: c for name, c in coverage.items() if name in wanted and c < min_coverage}
    if missing or thin:
        parts = [f"layer {name!r} has no features" for name in missing]
        parts += [f"layer {name!r} covers {c:.0%} of the rows" for name, c in thin.items()]
        raise ValueError(f"insufficient coverage (need >= {min_coverage:.0%}): {'; '.join(parts)}")


def _reason(exc: Exception) -> str:
    """A short, count-friendly reason: no molecule name, no cache key."""
    if isinstance(exc, CacheMiss):
        return "not in the feature cache"
    text = str(exc)
    if "': " in text:
        text = text.split("': ", 1)[1]
    return text[:80]


def _score_layer(
    layer: Layer, molecules: Sequence[Molecule], target: Target | None
) -> tuple[list[LayerResult | None], Counter]:
    """Score the batch at once (a layer may batch on a GPU); on a ValueError (which includes
    ``BackendError`` and ``CacheMiss``) score one by one, so that a molecule this layer cannot
    score costs that layer one row, not the run. Failures are counted by reason."""
    try:
        return list(layer.score_many(molecules, target)), Counter()
    except ValueError:
        results: list[LayerResult | None] = []
        failures: Counter = Counter()
        for molecule in molecules:
            try:
                results.append(layer.score(molecule, target))
            except ValueError as exc:
                results.append(None)
                failures[_reason(exc)] += 1
        return results, failures


def build_table(
    layers: Sequence[Layer],
    molecules: Sequence[Molecule],
    y: Sequence[float],
    groups: Sequence[str],
    *,
    target: Target | None = None,
    notes: Mapping[str, object] | None = None,
) -> FeatureTable:
    """Run each layer on ``molecules`` and tabulate the flat ``"<layer>.<feature>"`` features.

    A layer that cannot score a molecule (e.g. nothing cached for it) leaves that layer's columns
    NaN for the row; the formula handles a missing layer, so the row stays. Such failures are
    counted per layer in ``notes["layer_failures"]``. A molecule NO layer can score is dropped and
    counted in ``notes["unscorable"]``. Nothing is dropped silently. Errors that are not
    per-input (a missing library or weights, a contract violation) propagate.
    """
    n = len(molecules)
    if not (len(y) == len(groups) == n):
        raise ValueError("molecules, y and groups must have the same length")
    if not layers:
        raise ValueError("at least one layer is required")
    names = [layer.name for layer in layers]
    if len(set(names)) != len(names):
        raise ValueError(f"layer names must be unique, got {names}")

    per_layer: dict[str, list[LayerResult | None]] = {}
    layer_failures: dict[str, dict[str, int]] = {}
    for layer in layers:
        results, failures = _score_layer(layer, molecules, target)
        if len(results) != n:
            raise ValueError(f"layer {layer.name!r} returned {len(results)} results for {n} rows")
        per_layer[layer.name] = results
        if failures:
            layer_failures[layer.name] = dict(failures)

    keep = [i for i in range(n) if any(per_layer[name][i] is not None for name in names)]
    dropped = n - len(keep)
    if not keep:
        raise ValueError(f"no molecule could be scored by any layer: {layer_failures}")

    columns: dict[str, None] = {}
    for name in names:
        for i in keep:
            result = per_layer[name][i]
            if result is not None:
                columns.update(dict.fromkeys(f"{name}.{key}" for key in result.features))
    index = {column: j for j, column in enumerate(columns)}
    X = np.full((len(keep), len(columns)), math.nan)
    vetoes = np.zeros(len(keep))
    for row, i in enumerate(keep):
        for name in names:
            result = per_layer[name][i]
            if result is None:
                continue
            for key, value in result.features.items():
                X[row, index[f"{name}.{key}"]] = value
            vetoes[row] += bool(result.veto)

    all_notes = dict(notes or {})
    if layer_failures:
        all_notes["layer_failures"] = layer_failures
    if dropped:
        all_notes["unscorable"] = {"no layer could score the molecule": dropped}
    return FeatureTable(
        tuple(columns),
        X,
        np.asarray([y[i] for i in keep], dtype=float),
        tuple(groups[i] for i in keep),
        vetoes,
        tuple(molecules[i].smiles for i in keep),
        all_notes,
    )
