"""The contract every scoring layer implements."""

import math
from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import ClassVar

from molcompat.molecule import Molecule
from molcompat.target import Target


@dataclass(frozen=True)
class LayerResult:
    """What a layer returns for one candidate.

    Attributes:
        score: the layer's own score in [0, 1]; higher is more compatible.
        features: named, finite numeric features the score was derived from. They are the
            training signal for learning formula weights later, so keep names stable.
        veto: ``True`` marks a hard exclusion (e.g. a structural alert) independent of ``score``.
        veto_reasons: human-readable reasons; non-empty only when ``veto`` is ``True``.
    """

    score: float
    features: Mapping[str, float] = field(default_factory=dict)
    veto: bool = False
    veto_reasons: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        score = float(self.score)
        if not math.isfinite(score) or not 0.0 <= score <= 1.0:
            raise ValueError(f"score must be a finite float in [0, 1], got {self.score!r}")
        features = {str(k): float(v) for k, v in self.features.items()}
        bad = sorted(k for k, v in features.items() if not math.isfinite(v))
        if bad:
            raise ValueError(f"features must be finite; non-finite: {bad}")
        reasons = tuple(self.veto_reasons)
        if reasons and not self.veto:
            raise ValueError("veto_reasons given but veto is False")
        object.__setattr__(self, "score", score)
        object.__setattr__(self, "features", features)
        object.__setattr__(self, "veto", bool(self.veto))
        object.__setattr__(self, "veto_reasons", reasons)


class Layer(ABC):
    """One layer of the compatibility formula (e.g. physics, chemistry, biology).

    Contract:
      * ``name`` is a unique, stable identifier (it keys results and objective columns).
      * ``score`` takes a candidate ``Molecule`` and an optional ``Target`` and returns a
        ``LayerResult``. A layer that needs a target must say so clearly when it is missing.
      * Feature names are stable across calls for a given layer configuration.
      * ``score_many`` scores a batch; override it when a layer can do that faster than a loop
        (e.g. one GPU call for the whole batch). It must equal ``[score(m) for m in molecules]``.
      * Layers must not import or call each other.
    """

    name: ClassVar[str]

    @abstractmethod
    def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
        """Score ``molecule`` (optionally in the context of ``target``)."""

    def score_many(
        self, molecules: Sequence[Molecule], target: Target | None = None
    ) -> list[LayerResult]:
        """Score a batch of candidates against the same ``target`` (default: a loop)."""
        return [self.score(m, target) for m in molecules]
