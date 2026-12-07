"""Ranking and calibration metrics in plain NumPy (no scikit-learn needed to evaluate a formula).

Conventions: labels ``y`` are 0/1 with 1 = compatible; scores are "higher = more compatible";
probabilities ``p`` estimate P(y = 1). Ties are handled like scikit-learn (average ranks for the
ROC-AUC, one precision/recall point per distinct score for the average precision), and a metric
that is undefined because one class is missing returns NaN instead of raising, so a fold with no
negatives is visible in the report instead of crashing the run.
"""

import math
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass

import numpy as np


def _arrays(y: Sequence[float], values: Sequence[float]) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(y, dtype=float)
    values = np.asarray(values, dtype=float)
    if y.ndim != 1 or y.shape != values.shape:
        raise ValueError(f"y and scores must be 1-D and equally long: {y.shape} vs {values.shape}")
    if not np.isin(y, (0.0, 1.0)).all():
        raise ValueError("labels must be 0 or 1")
    if not np.isfinite(values).all():
        raise ValueError("scores must be finite")
    return y, values


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """1-based ranks, tied values sharing the mean of their ranks."""
    _, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
    ends = np.cumsum(counts)
    return ((ends - counts + 1 + ends) / 2.0)[inverse]


def roc_auc(y: Sequence[float], score: Sequence[float]) -> float:
    """Area under the ROC curve for class 1 (probability a random 1 outscores a random 0)."""
    y, score = _arrays(y, score)
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return math.nan
    ranks = _average_ranks(score)
    return float((ranks[y == 1].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def average_precision(y: Sequence[float], score: Sequence[float], positive: int = 1) -> float:
    """Area under the precision-recall curve (step-wise, as scikit-learn's average precision).

    ``positive=0`` measures how well the LOW scores find the 0-labelled molecules, i.e. the
    detection of incompatible candidates; its chance level is the share of 0s.
    """
    if positive not in (0, 1):
        raise ValueError("positive must be 0 or 1")
    y, score = _arrays(y, score)
    if positive == 0:
        y, score = 1.0 - y, -score
    n_pos = int(y.sum())
    if n_pos == 0 or n_pos == len(y):
        return math.nan
    order = np.argsort(-score, kind="mergesort")
    y_sorted, s_sorted = y[order], score[order]
    true_pos = np.cumsum(y_sorted)
    false_pos = np.cumsum(1.0 - y_sorted)
    last_of_tie = np.r_[np.flatnonzero(np.diff(s_sorted) != 0), len(y) - 1]
    tp, fp = true_pos[last_of_tie], false_pos[last_of_tie]
    precision = tp / (tp + fp)
    recall = tp / n_pos
    return float(np.sum((recall - np.r_[0.0, recall[:-1]]) * precision))


def _probabilities(y: Sequence[float], p: Sequence[float]) -> tuple[np.ndarray, np.ndarray]:
    y, p = _arrays(y, p)
    if ((p < 0) | (p > 1)).any():
        raise ValueError("probabilities must lie in [0, 1]")
    return y, p


def brier_score(y: Sequence[float], p: Sequence[float]) -> float:
    """Mean squared error of the probabilities (0 = perfect; ``base_rate * (1 - base_rate)``
    for always predicting the base rate)."""
    y, p = _probabilities(y, p)
    return float(np.mean((p - y) ** 2))


def log_loss(y: Sequence[float], p: Sequence[float], eps: float = 1e-12) -> float:
    y, p = _probabilities(y, p)
    p = np.clip(p, eps, 1.0 - eps)
    return float(-np.mean(y * np.log(p) + (1.0 - y) * np.log1p(-p)))


def reliability_table(y: Sequence[float], p: Sequence[float], n_bins: int = 10) -> list[dict]:
    """Equal-count bins of the predicted probability: ``n``, mean prediction, observed rate.

    Equal-count (not equal-width) bins, because with a rare class most predictions crowd into
    one narrow range and equal-width bins would be nearly empty.
    """
    y, p = _probabilities(y, p)
    if n_bins < 1:
        raise ValueError("n_bins must be >= 1")
    order = np.argsort(p, kind="mergesort")
    rows = []
    for chunk in np.array_split(order, min(n_bins, len(y))):
        if len(chunk):
            rows.append(
                {
                    "n": int(len(chunk)),
                    "mean_pred": float(p[chunk].mean()),
                    "frac_pos": float(y[chunk].mean()),
                }
            )
    return rows


def expected_calibration_error(y: Sequence[float], p: Sequence[float], n_bins: int = 10) -> float:
    """Count-weighted mean gap between predicted and observed rate over ``reliability_table``."""
    rows = reliability_table(y, p, n_bins)
    total = sum(r["n"] for r in rows)
    return float(sum(r["n"] * abs(r["mean_pred"] - r["frac_pos"]) for r in rows) / total)


@dataclass(frozen=True)
class PlattScaler:
    """One-dimensional logistic recalibration ``p = sigmoid(a * score + b)``."""

    a: float
    b: float

    @classmethod
    def fit(cls, score: Sequence[float], y: Sequence[float], ridge: float = 1e-6) -> "PlattScaler":
        """Maximum likelihood by Newton's method (deterministic; tiny ridge on the slope)."""
        y, score = _arrays(y, score)
        if y.min() == y.max():
            raise ValueError("recalibration needs both classes")
        mean, std = float(score.mean()), float(score.std())
        if std == 0.0:  # a constant score carries no information: predict the base rate
            rate = float(y.mean())
            return cls(0.0, math.log(rate / (1.0 - rate)))
        z = (score - mean) / std
        design = np.column_stack([z, np.ones_like(z)])
        beta = np.array([0.0, math.log(y.mean() / (1.0 - y.mean()))])
        for _ in range(50):
            p = 1.0 / (1.0 + np.exp(-design @ beta))
            gradient = design.T @ (p - y) + ridge * np.array([beta[0], 0.0])
            hessian = (design * (p * (1 - p))[:, None]).T @ design + ridge * np.diag([1.0, 0.0])
            step = np.linalg.solve(hessian + 1e-12 * np.eye(2), gradient)
            beta -= step
            if np.max(np.abs(step)) < 1e-10:
                break
        slope = beta[0] / std
        return cls(float(slope), float(beta[1] - slope * mean))

    def predict(self, score: Sequence[float]) -> np.ndarray:
        z = self.a * np.asarray(score, dtype=float) + self.b
        return 1.0 / (1.0 + np.exp(-z))


@dataclass(frozen=True)
class Interval:
    """A percentile interval from ``n_valid`` usable resamples (of the ``n_boot`` drawn)."""

    low: float
    high: float
    n_valid: int


def cluster_resamples(groups: Sequence[str], n_boot: int, seed: int = 0) -> Iterator[np.ndarray]:
    """Molecule indices of ``n_boot`` bootstrap resamples that draw whole groups with replacement.

    The draws depend only on the group keys, ``n_boot`` and ``seed``, so every statistic (or every
    method) evaluated on the same ``groups`` and ``seed`` sees the same resamples, which is what
    makes paired comparisons paired.
    """
    members: dict[str, list[int]] = {}
    for index, group in enumerate(groups):
        members.setdefault(str(group), []).append(index)
    blocks = [np.asarray(members[key], dtype=np.int64) for key in sorted(members)]
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        picked = rng.integers(0, len(blocks), size=len(blocks))
        yield np.concatenate([blocks[i] for i in picked])


def percentile_interval(values: Sequence[float], level: float = 0.95) -> Interval:
    """Percentile interval of the finite ``values`` (NaN where there are none)."""
    if not 0.0 < level < 1.0:
        raise ValueError("level must be in (0, 1)")
    finite = np.asarray([v for v in values if math.isfinite(v)], dtype=float)
    if finite.size == 0:
        return Interval(math.nan, math.nan, 0)
    tail = (1.0 - level) / 2.0 * 100.0
    low, high = np.percentile(finite, [tail, 100.0 - tail])
    return Interval(float(low), float(high), int(finite.size))


def cluster_bootstrap(
    statistic: Callable[[np.ndarray], float],
    groups: Sequence[str],
    *,
    n_boot: int = 1000,
    seed: int = 0,
    level: float = 0.95,
) -> Interval:
    """Percentile interval of ``statistic(indices)`` over resamples of whole groups.

    Resampling scaffolds, not molecules, keeps molecules of one scaffold together, which is what
    makes a scaffold-split estimate honest about how few independent chemotypes there are.
    ``statistic`` receives the (repeating) molecule indices of one resample and may return NaN
    when it is undefined for it (e.g. a resample without negatives); those are skipped.
    """
    if not 0.0 < level < 1.0:
        raise ValueError("level must be in (0, 1)")
    values = [statistic(idx) for idx in cluster_resamples(groups, n_boot, seed)]
    return percentile_interval(values, level)
