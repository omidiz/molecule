"""Multi-objective (Pareto) utilities."""

from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike


def maximization_matrix(
    objectives: ArrayLike, maximize: bool | Sequence[bool] = True
) -> np.ndarray:
    """Validate ``objectives`` (``(n_points, n_objectives)``, finite) and return them oriented so
    that every column is to be MAXIMIZED (columns flagged ``maximize=False`` are negated)."""
    points = np.asarray(objectives, dtype=float)
    if points.ndim != 2 or points.shape[1] == 0:
        raise ValueError(f"objectives must be 2-D with >=1 column, got shape {points.shape}")
    if not np.isfinite(points).all():
        raise ValueError("objectives must be finite (no NaN or inf)")
    flags = np.asarray(maximize, dtype=bool)
    if flags.ndim == 0:
        flags = np.full(points.shape[1], bool(flags))
    if flags.shape != (points.shape[1],):
        raise ValueError(f"maximize needs 1 or {points.shape[1]} flags, got {flags.size}")
    return np.where(flags, points, -points)


def non_dominated_mask(objectives: ArrayLike, maximize: bool | Sequence[bool] = True) -> np.ndarray:
    """Boolean mask of the Pareto-optimal (non-dominated) rows.

    Args:
        objectives: ``(n_points, n_objectives)`` array of finite values.
        maximize: one flag for all objectives, or one per objective column
            (``False`` means that column is minimized).

    Row ``i`` is dominated if some row ``j`` is at least as good in every objective
    and strictly better in at least one. Identical rows do not dominate each other,
    so duplicates are all kept. Runs in O(n^2 * n_objectives) time.
    """
    points = maximization_matrix(objectives, maximize)

    mask = np.ones(len(points), dtype=bool)
    for i, point in enumerate(points):
        no_worse = (points >= point).all(axis=1)
        better = (points > point).any(axis=1)
        mask[i] = not (no_worse & better).any()
    return mask
