"""Shared machinery for layers that are assembled from pluggable feature backends.

``PhysicsLayer`` and ``BiologyLayer`` are thin subclasses: they differ in which backends they
accept and in their baseline score. Everything else (batching, caching, merging features, veto
rules) is here. The chemistry layer does not use backends and does not import this module.
"""

import math
from abc import abstractmethod
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import ClassVar

from molcompat.backends.base import BackendError, FeatureBackend, validate_features
from molcompat.backends.cache import FeatureCache
from molcompat.backends.wrappers import CacheBackend, CachingBackend
from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target


@dataclass(frozen=True)
class VetoRule:
    """Veto a candidate when ``feature`` is above ``max`` or below ``min``.

    Rules are evaluated on the (possibly cached) features at scoring time, so changing a
    threshold never requires recomputing anything. Thresholds are the researcher's decision:
    the layers ship with no veto rules.
    """

    feature: str
    max: float | None = None
    min: float | None = None
    reason: str | None = None

    def __post_init__(self) -> None:
        if self.max is None and self.min is None:
            raise ValueError(f"veto rule for {self.feature!r} needs a max and/or a min")
        for bound in (self.max, self.min):
            if bound is not None and not math.isfinite(bound):
                raise ValueError(f"veto bounds must be finite, got {bound!r}")
        if self.max is not None and self.min is not None and self.min > self.max:
            raise ValueError(f"veto rule for {self.feature!r}: min {self.min} > max {self.max}")

    def check(self, features: Mapping[str, float]) -> str | None:
        """The veto reason if ``features`` trip this rule, else ``None``."""
        value = features[self.feature]
        label = self.reason or self.feature
        if self.max is not None and value > self.max:
            return f"{label}: {value:.4g} > {self.max:.4g}"
        if self.min is not None and value < self.min:
            return f"{label}: {value:.4g} < {self.min:.4g}"
        return None


class BackendLayer(Layer):
    """A layer whose features come from one or more ``FeatureBackend`` objects.

    Args:
        backends: the providers to merge. Their feature names must not collide.
        cache: if given, every compute backend is wrapped in a read/write-through
            ``CachingBackend`` on this cache. Backends that already are ``CacheBackend`` /
            ``CachingBackend`` are used as they are. Call ``flush()`` (or leave the cache's
            ``with`` block) to make new results durable.
        veto_rules: see ``VetoRule``; default none.
        score_feature: the feature the baseline score is derived from (default: the first of
            ``default_score_features`` that the backends declare).
        score_fn: full override ``features -> score in [0, 1]`` (receives this layer's
            un-prefixed feature dict); use it to plug a learned formula in.
    """

    default_score_features: ClassVar[tuple[str, ...]] = ()

    def __init__(
        self,
        backends: Sequence[FeatureBackend],
        *,
        cache: FeatureCache | None = None,
        veto_rules: Sequence[VetoRule] = (),
        score_feature: str | None = None,
        score_fn: Callable[[Mapping[str, float]], float] | None = None,
    ):
        if not backends:
            raise ValueError(f"{self.name}: at least one backend is required")
        adopted: list[FeatureBackend] = []
        for backend in backends:
            backend.check_names()
            if backend.layer != self.name:
                raise ValueError(
                    f"backend {backend.name!r} belongs to the {backend.layer!r} layer, "
                    f"not {self.name!r}"
                )
            if cache is not None and not isinstance(backend, CacheBackend | CachingBackend):
                backend = CachingBackend(backend, cache)
            adopted.append(backend)

        names = [b.name for b in adopted]
        if len(set(names)) != len(names):
            raise ValueError(f"{self.name}: backend names must be unique, got {names}")
        declared: list[str] = [f for b in adopted for f in b.feature_names]
        duplicates = sorted({f for f in declared if declared.count(f) > 1})
        if duplicates:
            raise ValueError(f"{self.name}: backends declare the same features: {duplicates}")

        for rule in veto_rules:
            if rule.feature not in declared:
                raise ValueError(f"veto rule refers to unknown feature {rule.feature!r}")

        if score_fn is not None and score_feature is not None:
            raise ValueError("pass score_feature or score_fn, not both")
        if score_feature is None and score_fn is None:
            score_feature = next((f for f in self.default_score_features if f in declared), None)
            if score_feature is None:
                raise ValueError(
                    f"{self.name}: none of the default score features "
                    f"{list(self.default_score_features)} is provided by backends "
                    f"{names}; pass score_feature=... or score_fn=..."
                )
        if score_feature is not None and score_feature not in declared:
            raise ValueError(f"score_feature {score_feature!r} is not a declared feature")

        self.backends: tuple[FeatureBackend, ...] = tuple(adopted)
        self.veto_rules: tuple[VetoRule, ...] = tuple(veto_rules)
        self.score_feature = score_feature
        self.score_fn = score_fn
        self.cache = cache

    @property
    def feature_names(self) -> tuple[str, ...]:
        return tuple(f for b in self.backends for f in b.feature_names)

    @abstractmethod
    def baseline_score(self, feature: str, value: float) -> float:
        """Map the raw ``score_feature`` value to a score in [0, 1] (the layer's baseline)."""

    def flush(self) -> None:
        """Persist results computed through the cache (no-op without one)."""
        if self.cache is not None:
            self.cache.flush()

    def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
        return self.score_many([molecule], target)[0]

    def score_many(
        self, molecules: Sequence[Molecule], target: Target | None = None
    ) -> list[LayerResult]:
        if target is None and any(b.needs_target for b in self.backends):
            needing = [b.name for b in self.backends if b.needs_target]
            raise ValueError(f"the {self.name} layer needs a Target for backends {needing}")
        items = [(m, target) for m in molecules]
        per_backend = [(b, b.compute_many(items)) for b in self.backends]

        results = []
        for i, molecule in enumerate(molecules):
            features: dict[str, float] = {}
            for backend, outcomes in per_backend:
                outcome = outcomes[i]
                if isinstance(outcome, BackendError):
                    label = molecule.name or molecule.smiles
                    raise type(outcome)(f"cannot score {label!r}: {outcome}") from outcome
                features.update(validate_features(backend.name, backend.feature_names, outcome))
            results.append(self._result(features))
        return results

    def _result(self, features: dict[str, float]) -> LayerResult:
        if self.score_fn is not None:
            score = self.score_fn(features)
        else:
            assert self.score_feature is not None
            score = self.baseline_score(self.score_feature, features[self.score_feature])
        reasons = tuple(r for rule in self.veto_rules if (r := rule.check(features)) is not None)
        return LayerResult(score, features, veto=bool(reasons), veto_reasons=reasons)
