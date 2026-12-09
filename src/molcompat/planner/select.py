"""Choosing the bounded subset that gets the expensive evaluation (Boltz-2, Step 6).

Boltz-2 costs minutes per molecule, so only 100-150 of a pool of thousands can be run. The
choice must not look at labels or at the expensive scores (that would leak the answer) and must
leave a sample that is honest about what it is:

* ``top``: the molecules the CHEAP tier ranks best, by NSGA-II selection over the cheap
  objectives (Chemistry, and Physics where cached): whole Pareto fronts first, then the least
  crowded members of the last front (standard NSGA-II: one crowding computation, ties broken by
  pool order). These are the molecules a screening campaign would send to the expensive tier.
* ``controls``: a seeded random sample of everything else that is eligible. They are the only
  unbiased part of the subset (the planner is judged against them, and a cheap-tier score that
  is uninformative shows up as controls scoring like the top).

A subset chosen this way is a biased sample of the pool: benchmark numbers on it are not
estimates for the pool (reports say so); only the controls are a random sample of the rest.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from molcompat.optimization import nsga2_select


@dataclass(frozen=True)
class Selection:
    """Row indices into the pool: ``top`` best first, ``controls`` ascending."""

    top: np.ndarray
    controls: np.ndarray
    n_pool: int
    n_selectable: int  # rows that were eligible and had a finite cheap score

    @property
    def rows(self) -> np.ndarray:
        """Every selected row, ascending (the order the pool has)."""
        return np.sort(np.concatenate([self.top, self.controls]))

    def roles(self) -> np.ndarray:
        """``"top"`` / ``"control"`` / ``""`` for every row of the pool."""
        out = np.full(self.n_pool, "", dtype=object)
        out[self.top] = "top"
        out[self.controls] = "control"
        return out

    def to_dict(self) -> dict:
        return {
            "n_pool": self.n_pool,
            "n_selectable": self.n_selectable,
            "n_top": len(self.top),
            "n_controls": len(self.controls),
        }


def select_subset(
    cheap: ArrayLike,
    n_total: int,
    *,
    control_fraction: float = 0.25,
    eligible: ArrayLike | None = None,
    rng: np.random.Generator,
) -> Selection:
    """``n_total`` rows: the top of the cheap Pareto ranking plus random controls.

    ``cheap`` is ``(n, m)`` objectives to maximize (rows with a NaN are not selectable);
    ``eligible`` screens rows out (for example vetoed molecules). ``control_fraction`` of
    ``n_total`` (at least one when anything is left) are controls drawn without replacement from
    the selectable rows that are not in ``top``. Fewer rows than ``n_total`` are returned only
    when there are fewer selectable rows. Labels never enter.
    """
    if n_total < 2:
        raise ValueError("n_total must be >= 2")
    if not 0.0 <= control_fraction < 1.0:
        raise ValueError("control_fraction must be in [0, 1)")
    matrix = np.asarray(cheap, dtype=float)
    if matrix.ndim != 2:
        raise ValueError("cheap must be a 2-D array (rows x objectives)")
    n = len(matrix)
    mask = np.ones(n, dtype=bool) if eligible is None else np.asarray(eligible, dtype=bool)
    candidates = np.flatnonzero(mask & np.isfinite(matrix).all(axis=1))
    if len(candidates) == 0:
        raise ValueError("no selectable row: every row is screened out or has a non-finite score")
    total = min(n_total, len(candidates))
    n_controls = int(round(total * control_fraction))
    if control_fraction > 0 and total > 1:
        n_controls = max(1, n_controls)
    n_controls = min(n_controls, total - 1)
    n_top = total - n_controls
    top = candidates[nsga2_select(matrix[candidates], n_top)]
    rest = np.setdiff1d(candidates, top)
    controls = np.sort(rng.choice(rest, size=n_controls, replace=False)) if n_controls else rest[:0]
    return Selection(top.astype(np.int64), controls.astype(np.int64), n, len(candidates))
