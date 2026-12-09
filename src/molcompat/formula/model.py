"""The unified compatibility formula: desirabilities -> per-layer scores -> weighted geometric mean.

For one candidate, with the features each layer produced::

    d_f      = desirability_f(x_f)                         in (0, 1], per feature
    s_layer  = prod_f d_f ** (v_f / sum v)                 weighted geometric mean in a layer
    D        = prod_layer s_layer ** (w_l / sum w)         ... across the layers that are available
    total    = D * gate(n_vetoes)                          soft penalty, hard veto, or none
    P(compatible) = r*total / (1 + r*total)                optional link, r = exp(baseline_log_odds)
    P(compatible) = sigmoid(a + k*log(total))              the same link with a calibrated slope k

"Available" is decided per candidate: a feature that is missing (NaN, or absent from the input)
is skipped and the remaining weights are renormalized; a layer with no usable feature is skipped
the same way. So one formula scores a candidate that has Chemistry + Physics + Biology features,
or only Chemistry, and the result always lies in [0, 1] (``explain`` says which layers took part).
Totals computed from different layer subsets are NOT on one calibrated scale: a geometric mean
over fewer layers is simply a different quantity.

``total`` is an index, not a probability. A fitted formula may carry ``baseline_log_odds`` (the
log of the baseline odds ``r`` of compatibility when every desirability is 1, hence the base rate
when nothing discriminates); ``probability_columns`` then maps the total monotonically to
``r*total / (1 + r*total)``. Without it (``None``, the original model and every formula saved
before it existed) the total itself is read as the probability.

``link_slope`` (default 1, which is exactly the link above) lets a calibration step stretch or
compress that link, ``P = sigmoid(a + k*log(total))`` with ``a = baseline_log_odds``: a monotone
map for ``k > 0``, so it changes probabilities (log loss, Brier, ECE) and never the ranking.

Computation is in log space throughout, so a single hopeless feature gives a tiny score instead
of an underflow, and the fit (see ``molcompat.formula.fit``) can use exact gradients.
"""

import json
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from molcompat.formula.desirability import Desirability, desirability_from_dict
from molcompat.formula.gate import VetoGate

if TYPE_CHECKING:
    from molcompat.scoring import CompatibilityResult

SCHEMA = "molcompat-formula"
SCHEMA_VERSION = 1


def _positive(name: str, value: float) -> float:
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive finite number, got {value!r}")
    return float(value)


@dataclass(frozen=True)
class FeatureTerm:
    """One feature of a layer: its desirability and its weight relative to the layer's others."""

    feature: str
    desirability: Desirability
    weight: float = 1.0

    def __post_init__(self) -> None:
        _positive(f"weight of {self.feature!r}", self.weight)


@dataclass(frozen=True)
class LayerTerm:
    """One layer: its name (the ``<layer>.`` prefix of flat feature keys), weight and features."""

    name: str
    features: tuple[FeatureTerm, ...]
    weight: float = 1.0

    def __post_init__(self) -> None:
        _positive(f"weight of layer {self.name!r}", self.weight)
        object.__setattr__(self, "features", tuple(self.features))
        if not self.features:
            raise ValueError(f"layer {self.name!r} needs at least one feature")
        names = [t.feature for t in self.features]
        if len(set(names)) != len(names):
            raise ValueError(f"layer {self.name!r} lists a feature twice: {names}")

    def key(self, term: FeatureTerm) -> str:
        return f"{self.name}.{term.feature}"


@dataclass(frozen=True)
class TermExplanation:
    key: str
    value: float | None  # None: the feature was missing
    desirability: float | None
    weight: float  # relative weight within its layer, among the terms that took part


@dataclass(frozen=True)
class Explanation:
    """Why one candidate got its score."""

    total: float
    score_before_gate: float
    gate_factor: float
    n_vetoes: int
    layer_scores: dict[str, float | None]  # None: the layer had no usable feature
    layer_weights: dict[str, float]  # effective weights over the layers that took part
    terms: tuple[TermExplanation, ...]

    @property
    def layers_used(self) -> tuple[str, ...]:
        return tuple(name for name, score in self.layer_scores.items() if score is not None)


@dataclass(frozen=True)
class CompatibilityFormula:
    """See the module docstring. Immutable; ``meta`` is free-form JSON (provenance of a fit)."""

    layers: tuple[LayerTerm, ...]
    gate: VetoGate = field(default_factory=VetoGate)
    meta: Mapping[str, Any] = field(default_factory=dict)
    baseline_log_odds: float | None = None
    link_slope: float = 1.0

    def __post_init__(self) -> None:
        if self.baseline_log_odds is not None and not math.isfinite(self.baseline_log_odds):
            raise ValueError(f"baseline_log_odds must be finite, got {self.baseline_log_odds!r}")
        if not (math.isfinite(self.link_slope) and self.link_slope > 0):
            raise ValueError(
                f"link_slope must be a positive finite number, got {self.link_slope!r}"
            )
        if self.link_slope != 1.0 and self.baseline_log_odds is None:
            raise ValueError(
                "a link_slope other than 1 needs baseline_log_odds (the link's offset)"
            )
        object.__setattr__(self, "layers", tuple(self.layers))
        if not self.layers:
            raise ValueError("a formula needs at least one layer")
        names = [layer.name for layer in self.layers]
        if len(set(names)) != len(names):
            raise ValueError(f"layer names must be unique, got {names}")
        object.__setattr__(self, "meta", dict(self.meta))

    # --- structure ---------------------------------------------------------------------------

    @property
    def layer_names(self) -> tuple[str, ...]:
        return tuple(layer.name for layer in self.layers)

    @property
    def feature_keys(self) -> tuple[str, ...]:
        """Flat ``"<layer>.<feature>"`` keys the formula reads, in order."""
        return tuple(layer.key(t) for layer in self.layers for t in layer.features)

    def normalized_weights(self) -> dict[str, dict[str, float]]:
        """Layer weights (sum 1) and, per layer, feature weights (sum 1 within the layer)."""
        total = sum(layer.weight for layer in self.layers)
        out: dict[str, dict[str, float]] = {"layers": {}, "features": {}}
        for layer in self.layers:
            out["layers"][layer.name] = layer.weight / total
            inner = sum(t.weight for t in layer.features)
            for term in layer.features:
                out["features"][layer.key(term)] = term.weight / inner
        return out

    def with_gate(self, mode: str, penalty: float | None = None) -> "CompatibilityFormula":
        """A copy with another veto gate (``penalty`` defaults to the current one)."""
        return replace(self, gate=VetoGate(mode, self.gate.penalty if penalty is None else penalty))  # type: ignore[arg-type]

    # --- scoring -----------------------------------------------------------------------------

    def _logs(self, columns: Mapping[str, Any], n: int) -> tuple[np.ndarray, np.ndarray]:
        """``(layer_logs (n, L), total_logs (n,))``; NaN where a layer / the total is undefined."""
        layer_logs = np.full((n, len(self.layers)), np.nan)
        for j, layer in enumerate(self.layers):
            numerator = np.zeros(n)
            denominator = np.zeros(n)
            for term in layer.features:
                column = columns.get(layer.key(term))
                if column is None:
                    continue
                x = np.asarray(column, dtype=float)
                usable = np.isfinite(x)
                log_d = term.desirability.log(np.where(usable, x, 0.0))
                numerator += np.where(usable, term.weight * log_d, 0.0)
                denominator += np.where(usable, term.weight, 0.0)
            has = denominator > 0
            layer_logs[has, j] = numerator[has] / denominator[has]

        weights = np.array([layer.weight for layer in self.layers])
        available = np.isfinite(layer_logs)
        weight_sum = (available * weights).sum(axis=1)
        weighted = np.where(available, layer_logs, 0.0) @ weights
        total = np.full(n, np.nan)
        ok = weight_sum > 0
        total[ok] = weighted[ok] / weight_sum[ok]
        return layer_logs, total

    @staticmethod
    def _length(columns: Mapping[str, Any]) -> int:
        lengths = {np.asarray(c).shape for c in columns.values()}
        if not lengths:
            raise ValueError("columns is empty: pass at least one feature column")
        if len(lengths) != 1 or len(next(iter(lengths))) != 1:
            raise ValueError(f"columns must be 1-D and equally long, got shapes {sorted(lengths)}")
        return next(iter(lengths))[0]

    def layer_scores(self, columns: Mapping[str, Any]) -> dict[str, np.ndarray]:
        """Per-layer scores s_layer in (0, 1] (NaN where the layer has no usable feature)."""
        layer_logs, _ = self._logs(columns, self._length(columns))
        return {layer.name: np.exp(layer_logs[:, j]) for j, layer in enumerate(self.layers)}

    def score_columns(self, columns: Mapping[str, Any], n_vetoes: Any | None = None) -> np.ndarray:
        """Scores for many candidates at once.

        ``columns`` maps flat feature keys to 1-D arrays (NaN or absent = missing);
        ``n_vetoes`` is the number of vetoing layers per candidate (default 0). Candidates with
        no usable feature at all get NaN.
        """
        n = self._length(columns)
        _, total_log = self._logs(columns, n)
        counts = np.zeros(n) if n_vetoes is None else np.asarray(n_vetoes, dtype=float)
        if counts.shape != (n,):
            raise ValueError(f"n_vetoes must have shape ({n},), got {counts.shape}")
        return np.exp(total_log) * self.gate.factor(counts)

    def probability_columns(
        self, columns: Mapping[str, Any], n_vetoes: Any | None = None
    ) -> np.ndarray:
        """P(compatible) per candidate: the total itself under the identity link, or
        ``r*total / (1 + r*total)`` with the fitted baseline odds ``r`` (a monotone map, so the
        ranking is the total's). NaN where the candidate has no usable feature."""
        total = self.score_columns(columns, n_vetoes)
        if self.baseline_log_odds is None:
            return total
        if self.link_slope != 1.0:
            with np.errstate(divide="ignore"):  # total == 0 gives probability 0
                logit = self.baseline_log_odds + self.link_slope * np.log(total)
            return 1.0 / (1.0 + np.exp(-logit))
        scaled = math.exp(self.baseline_log_odds) * total
        return scaled / (1.0 + scaled)

    def with_link(
        self, baseline_log_odds: float, link_slope: float = 1.0
    ) -> "CompatibilityFormula":
        """The same formula (same totals, same ranking) with another probability link."""
        return replace(self, baseline_log_odds=baseline_log_odds, link_slope=link_slope)

    def feature_effects(self, columns: Mapping[str, Any]) -> dict[str, float]:
        """How much each feature moves the score over these candidates.

        The effect of a feature is the standard deviation, over the candidates that have it, of
        its contribution to ``log(total)`` (its effective weight times the log of its
        desirability). Read it instead of the raw weight: a feature with a large weight but a
        flat desirability (a very wide Gaussian) has an effect near 0, and does nothing except
        take weight away from the others. Features absent from ``columns`` get 0.
        """
        n = self._length(columns)
        layer_logs, _ = self._logs(columns, n)
        available = np.isfinite(layer_logs)
        layer_weights = np.array([layer.weight for layer in self.layers])
        weight_sum = (available * layer_weights).sum(axis=1)
        out: dict[str, float] = {}
        for j, layer in enumerate(self.layers):
            share = np.where(
                available[:, j], layer_weights[j] / np.where(weight_sum > 0, weight_sum, 1.0), 0.0
            )
            usable: dict[str, np.ndarray] = {}
            inner = np.zeros(n)
            for term in layer.features:
                column = columns.get(layer.key(term))
                mask = (
                    np.zeros(n, dtype=bool)
                    if column is None
                    else np.isfinite(np.asarray(column, dtype=float))
                )
                usable[term.feature] = mask
                inner += np.where(mask, term.weight, 0.0)
            for term in layer.features:
                key = layer.key(term)
                mask = usable[term.feature]
                if not mask.any():
                    out[key] = 0.0
                    continue
                x = np.asarray(columns[key], dtype=float)
                log_d = term.desirability.log(np.where(mask, x, 0.0))
                contribution = share * term.weight / np.where(inner > 0, inner, 1.0) * log_d
                out[key] = float(np.std(contribution[mask]))
        return out

    def score_features(
        self, features: Mapping[str, float], vetoed_layers: Iterable[str] = ()
    ) -> float:
        """Score one candidate from flat ``"<layer>.<feature>"`` features.

        Raises ``ValueError`` if none of the formula's features is present and finite.
        """
        columns = {key: np.array([float(value)]) for key, value in features.items()}
        if not columns:
            raise ValueError("no features given")
        score = float(self.score_columns(columns, [len(set(vetoed_layers))])[0])
        if math.isnan(score):
            shown = ", ".join(self.feature_keys[:4]) + (
                ", ..." if len(self.feature_keys) > 4 else ""
            )
            raise ValueError(f"none of the formula's features is available (it reads: {shown})")
        return score

    def score_result(self, result: "CompatibilityResult") -> float:
        """Score a ``CompatibilityResult`` (its flat features and which layers vetoed)."""
        vetoed = [name for name, r in result.layer_results.items() if r.veto]
        return self.score_features(result.features, vetoed)

    def explain(
        self, features: Mapping[str, float], vetoed_layers: Iterable[str] = ()
    ) -> Explanation:
        """Per-feature desirabilities, per-layer scores, effective weights and the gate."""
        n_vetoes = len(set(vetoed_layers))
        columns = {k: np.array([float(v)]) for k, v in features.items()}
        if not columns:
            raise ValueError("no features given")
        layer_logs, total_log = self._logs(columns, 1)
        if math.isnan(total_log[0]):
            raise ValueError("none of the formula's features is available")
        factor = float(self.gate.factor([n_vetoes])[0])

        terms: list[TermExplanation] = []
        layer_scores: dict[str, float | None] = {}
        for j, layer in enumerate(self.layers):
            usable = [
                (t, float(features[layer.key(t)]))
                for t in layer.features
                if layer.key(t) in features and math.isfinite(float(features[layer.key(t)]))
            ]
            inner = sum(t.weight for t, _ in usable)
            used_keys = {layer.key(t) for t, _ in usable}
            for term in layer.features:
                key = layer.key(term)
                if key in used_keys:
                    value = float(features[key])
                    terms.append(
                        TermExplanation(
                            key, value, float(term.desirability(value)), term.weight / inner
                        )
                    )
                else:
                    terms.append(TermExplanation(key, None, None, 0.0))
            log = layer_logs[0, j]
            layer_scores[layer.name] = None if math.isnan(log) else float(math.exp(log))

        used = [layer for layer in self.layers if layer_scores[layer.name] is not None]
        weight_sum = sum(layer.weight for layer in used)
        before = float(math.exp(total_log[0]))
        return Explanation(
            total=before * factor,
            score_before_gate=before,
            gate_factor=factor,
            n_vetoes=n_vetoes,
            layer_scores=layer_scores,
            layer_weights={layer.name: layer.weight / weight_sum for layer in used},
            terms=tuple(terms),
        )

    # --- persistence -------------------------------------------------------------------------

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": SCHEMA,
            "version": SCHEMA_VERSION,
            "layers": [
                {
                    "name": layer.name,
                    "weight": layer.weight,
                    "features": [
                        {
                            "feature": t.feature,
                            "weight": t.weight,
                            "desirability": t.desirability.to_dict(),
                        }
                        for t in layer.features
                    ],
                }
                for layer in self.layers
            ],
            "gate": self.gate.to_dict(),
            **(
                {}
                if self.baseline_log_odds is None
                else {"baseline_log_odds": self.baseline_log_odds}
            ),
            **({} if self.link_slope == 1.0 else {"link_slope": self.link_slope}),
            "meta": dict(self.meta),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "CompatibilityFormula":
        if data.get("schema") != SCHEMA:
            raise ValueError(f"not a {SCHEMA} document (schema={data.get('schema')!r})")
        if data.get("version") != SCHEMA_VERSION:
            raise ValueError(f"unsupported {SCHEMA} version {data.get('version')!r}")
        try:
            layers = tuple(
                LayerTerm(
                    name=layer["name"],
                    weight=layer["weight"],
                    features=tuple(
                        FeatureTerm(
                            feature=t["feature"],
                            weight=t["weight"],
                            desirability=desirability_from_dict(t["desirability"]),
                        )
                        for t in layer["features"]
                    ),
                )
                for layer in data["layers"]
            )
            return cls(
                layers,
                VetoGate.from_dict(data["gate"]),
                data.get("meta", {}),
                data.get("baseline_log_odds"),
                data.get("link_slope", 1.0),
            )
        except KeyError as exc:
            raise ValueError(f"formula document is missing {exc}") from exc

    def save(self, path: str | Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=2, sort_keys=False) + "\n")
        return path

    @classmethod
    def load(cls, path: str | Path) -> "CompatibilityFormula":
        return cls.from_dict(json.loads(Path(path).read_text()))


def formula_from_terms(
    layers: Mapping[str, Sequence[tuple[str, Desirability]]],
    *,
    layer_weights: Mapping[str, float] | None = None,
    gate: VetoGate | None = None,
) -> CompatibilityFormula:
    """Hand-written formula: ``{"chemistry": [("qed", Sigmoid(0.5, 8.0)), ...]}``, equal weights
    unless ``layer_weights`` is given."""
    weights = layer_weights or {}
    return CompatibilityFormula(
        tuple(
            LayerTerm(name, tuple(FeatureTerm(f, d) for f, d in terms), weights.get(name, 1.0))
            for name, terms in layers.items()
        ),
        gate or VetoGate(),
    )
