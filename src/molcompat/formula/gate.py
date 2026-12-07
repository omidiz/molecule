"""The veto gate: how layer vetoes (e.g. PAINS alerts) act on the compatibility total."""

import math
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

GateMode = Literal["off", "soft", "hard"]


@dataclass(frozen=True)
class VetoGate:
    """Multiplies the score by a factor that depends on how many layers vetoed the candidate.

    * ``"off"``: vetoes are only reported (factor 1). The default, and what the layers' own
      ``veto`` flags always do.
    * ``"soft"``: ``factor = exp(-penalty * n_vetoes)``, so strong evidence in the other layers
      can outweigh a flag. ``penalty`` is learned by ``FormulaFitter``.
    * ``"hard"``: any veto sets the score to 0 (``penalty`` is ignored).

    ``n_vetoes`` is the number of LAYERS whose result was vetoed.
    """

    mode: GateMode = "off"
    penalty: float = 0.0

    def __post_init__(self) -> None:
        if self.mode not in ("off", "soft", "hard"):
            raise ValueError(f"gate mode must be 'off', 'soft' or 'hard', got {self.mode!r}")
        if not math.isfinite(self.penalty) or self.penalty < 0:
            raise ValueError(f"penalty must be finite and >= 0, got {self.penalty!r}")

    def factor(self, n_vetoes: Any) -> np.ndarray:
        n = np.asarray(n_vetoes, dtype=float)
        if (n < 0).any():
            raise ValueError("n_vetoes must be >= 0")
        if self.mode == "soft":
            return np.exp(-self.penalty * n)
        if self.mode == "hard":
            return np.where(n > 0, 0.0, 1.0)
        return np.ones_like(n)

    def to_dict(self) -> dict[str, Any]:
        return {"mode": self.mode, "penalty": self.penalty}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "VetoGate":
        return cls(**data)
