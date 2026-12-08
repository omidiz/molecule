"""How well a set of evaluated molecules recovers the Pareto front of the whole pool, and how the
cost compares with simple baselines.

These need the full objective matrix of the pool ("truth"), so they apply to replays, where every
expensive score is already known (e.g. precomputed in the feature cache) and the planner only
pays for the ones it asks for. In a live run the true front is unknown and none of this exists.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from molcompat.optimization import hypervolume, non_dominated_sort, pareto_ranking


@dataclass(frozen=True)
class TruthFront:
    """The Pareto front of the pool's true objectives (rows with a NaN objective are not part of
    it: they could not be scored) and its hypervolume for one reference point."""

    objectives: np.ndarray
    front: np.ndarray
    hypervolume: float
    reference: float

    @classmethod
    def of(cls, truth: ArrayLike, reference: float = 0.0) -> "TruthFront":
        objectives = np.asarray(truth, dtype=float)
        if objectives.ndim != 2:
            raise ValueError(f"truth must be 2-D (candidates x objectives), got {objectives.shape}")
        valid = np.flatnonzero(np.isfinite(objectives).all(axis=1))
        if len(valid) == 0:
            raise ValueError("truth has no row with all objectives finite")
        front = valid[non_dominated_sort(objectives[valid], stop_after=1)[0]]
        return cls(objectives, front, hypervolume(objectives[front], reference), reference)

    def metrics(self, evaluated: ArrayLike) -> dict[str, float]:
        """Of the ``evaluated`` rows (indices): ``pareto_recall`` (share of the true front that
        was evaluated), ``pareto_precision`` (share of the front found among the evaluated rows
        that is truly on the front), ``hypervolume_ratio`` (found front / true front) and
        ``front_size`` (of the found front). Unscorable rows are ignored."""
        found = np.asarray(evaluated, dtype=np.int64)
        found = found[np.isfinite(self.objectives[found]).all(axis=1)]
        if len(found) == 0:
            return {
                "pareto_recall": 0.0,
                "pareto_precision": 0.0,
                "hypervolume_ratio": 0.0,
                "front_size": 0,
            }
        front = found[non_dominated_sort(self.objectives[found], stop_after=1)[0]]
        truly = np.isin(front, self.front)
        volume = hypervolume(self.objectives[front], self.reference)
        return {
            "pareto_recall": float(np.isin(self.front, found).mean()),
            "pareto_precision": float(truly.mean()),
            "hypervolume_ratio": float(volume / self.hypervolume) if self.hypervolume > 0 else 1.0,
            "front_size": int(len(front)),
        }


def curve_for_order(
    order: ArrayLike, truth: TruthFront, budgets: Sequence[int]
) -> list[dict[str, float]]:
    """Metrics of evaluating the first ``b`` rows of ``order``, for each budget ``b``."""
    order = np.asarray(order, dtype=np.int64)
    return [{"n_evaluated": int(b), **truth.metrics(order[:b])} for b in budgets]


def random_baseline(
    pool: ArrayLike,
    truth: TruthFront,
    budgets: Sequence[int],
    *,
    seeds: Sequence[int],
) -> list[dict[str, float]]:
    """Evaluating ``b`` pool molecules at random: the mean of each metric over ``seeds`` (and the
    standard deviation of recall), per budget. This is the cost of NOT having a planner."""
    pool = np.asarray(pool, dtype=np.int64)
    runs = [
        curve_for_order(np.random.default_rng(seed).permutation(pool), truth, budgets)
        for seed in seeds
    ]
    out = []
    for i, b in enumerate(budgets):
        row: dict[str, float] = {"n_evaluated": int(b)}
        for key in ("pareto_recall", "pareto_precision", "hypervolume_ratio", "front_size"):
            row[key] = float(np.mean([run[i][key] for run in runs]))
        row["pareto_recall_sd"] = float(np.std([run[i]["pareto_recall"] for run in runs]))
        out.append(row)
    return out


def cheap_baseline(
    cheap: ArrayLike, pool: ArrayLike, truth: TruthFront, budgets: Sequence[int]
) -> list[dict[str, float]]:
    """Screening only: evaluate the pool in the order of the cheap objectives (NSGA-II order),
    with no surrogate for the expensive ones."""
    pool = np.asarray(pool, dtype=np.int64)
    cheap = np.asarray(cheap, dtype=float)
    order = pool[pareto_ranking(cheap[pool]).order()]
    return curve_for_order(order, truth, budgets)


def compute_to_reach(curve: Sequence[dict[str, float]], recall: float) -> int | None:
    """The smallest number of evaluations at which the curve's Pareto recall is at least
    ``recall`` (None if it never is)."""
    for point in sorted(curve, key=lambda p: p["n_evaluated"]):
        if point["pareto_recall"] >= recall:
            return int(point["n_evaluated"])
    return None
