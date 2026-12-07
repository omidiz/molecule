"""Desirability functions: map a raw feature value to a desirability in (0, 1].

Two shapes, both evaluated in log space so a very undesirable value gives a large negative
number instead of an underflowed 0 (the formula multiplies desirabilities, i.e. adds their logs):

* ``Sigmoid`` for MONOTONE features (more is better, or less is better): 0.5 at ``midpoint``,
  rising (``slope > 0``) or falling (``slope < 0``) towards 1.
* ``Gaussian`` for GOLDILOCKS / homeostasis features (too little and too much are both bad):
  1 at ``center``, falling off with ``width`` (one standard deviation of the bell).

Parameters are in the feature's own units, so a hand-written desirability is readable; the
fitting code works in standardized units and converts back.
"""

import math
from dataclasses import dataclass
from typing import Any, ClassVar, Literal

import numpy as np


def _require_finite(**values: float) -> None:
    for name, value in values.items():
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite, got {value!r}")


@dataclass(frozen=True)
class Sigmoid:
    """``d(x) = 1 / (1 + exp(-slope * (x - midpoint)))``; ``slope`` sign sets the direction."""

    midpoint: float
    slope: float
    shape: ClassVar[str] = "sigmoid"

    def __post_init__(self) -> None:
        _require_finite(midpoint=self.midpoint, slope=self.slope)
        if self.slope == 0:
            raise ValueError("slope must be non-zero (a flat sigmoid is a constant, not a feature)")

    @property
    def direction(self) -> Literal["up", "down"]:
        return "up" if self.slope > 0 else "down"

    def log(self, x: Any) -> np.ndarray:
        z = self.slope * (np.asarray(x, dtype=float) - self.midpoint)
        return -np.logaddexp(0.0, -z)

    def __call__(self, x: Any) -> np.ndarray:
        return np.exp(self.log(x))

    def to_dict(self) -> dict[str, Any]:
        return {"shape": self.shape, "midpoint": self.midpoint, "slope": self.slope}


@dataclass(frozen=True)
class Gaussian:
    """``d(x) = exp(-0.5 * ((x - center) / width) ** 2)``."""

    center: float
    width: float
    shape: ClassVar[str] = "gaussian"

    def __post_init__(self) -> None:
        _require_finite(center=self.center, width=self.width)
        if self.width <= 0:
            raise ValueError(f"width must be positive, got {self.width!r}")

    def log(self, x: Any) -> np.ndarray:
        return -0.5 * ((np.asarray(x, dtype=float) - self.center) / self.width) ** 2

    def __call__(self, x: Any) -> np.ndarray:
        return np.exp(self.log(x))

    def to_dict(self) -> dict[str, Any]:
        return {"shape": self.shape, "center": self.center, "width": self.width}


Desirability = Sigmoid | Gaussian


def desirability_from_dict(data: dict[str, Any]) -> Desirability:
    """Inverse of ``to_dict``; unknown shapes and stray keys are errors."""
    shape = data.get("shape")
    params = {k: v for k, v in data.items() if k != "shape"}
    try:
        if shape == "sigmoid":
            return Sigmoid(**params)
        if shape == "gaussian":
            return Gaussian(**params)
    except TypeError as exc:
        raise ValueError(f"bad {shape} desirability {data!r}: {exc}") from exc
    raise ValueError(f"unknown desirability shape {shape!r}; use 'sigmoid' or 'gaussian'")
