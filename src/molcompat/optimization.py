"""Multi-objective optimization over the layer scores: Pareto ranking, NSGA-II selection and the
hypervolume indicator.

The usual input is the ``(n_molecules, 3)`` array of Physics / Chemistry / Biology scores
(``CompatibilityScorer.objectives``), every column to be maximized, but any number of objectives
and any ``maximize`` flags work. Objectives must be finite; a molecule with a missing score has to
be handled by the caller (the planner does so by predicting it).

* `non_dominated_sort`: Deb's fast non-dominated sort, vectorized in blocks, O(M N^2) time and
  O(block x N x M) memory. Front 0 is the Pareto front, front 1 is the front once front 0 is
  removed, and so on. Identical points do not dominate each other and share a front.
* `crowding_distance` / `nsga2_select`: NSGA-II survivor selection. Whole fronts are taken in
  order; the last, partly fitting front is filled with its least crowded points (largest
  crowding distance, ties to the lower index, so the result is deterministic).
* `hypervolume`: the volume of objective space dominated by a set of points and bounded by a
  reference point (exact, by slicing; exponential in the number of objectives but cheap for the
  handful used here), plus `hypervolume_contributions` and `hypervolume_improvement`.

The reference point must be WORSE than every point you care about, in every objective: points that
do not beat it in all objectives add nothing. For scores in [0, 1] that are maximized, the default
``reference=0`` makes the hypervolume of the unit-cube corner exactly 1. The hypervolume depends on
the reference, so compare values only between runs that use the same one.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from molcompat.pareto import maximization_matrix

#: Upper bound on the elements of one block of the pairwise dominance comparison.
_BLOCK_ELEMENTS = 8_000_000


# --- non-dominated sorting ----------------------------------------------------------------------


def _no_worse_counts(rows: np.ndarray, points: np.ndarray) -> np.ndarray:
    """For every point, how many of ``rows`` are at least as good in every objective (blocked, and
    one objective at a time, so no ``(block, n, M)`` temporary is built)."""
    counts = np.zeros(len(points), dtype=np.int64)
    step = max(1, _BLOCK_ELEMENTS // max(1, len(points)))
    for start in range(0, len(rows), step):
        block = rows[start : start + step]
        ok = block[:, None, 0] >= points[None, :, 0]
        for j in range(1, points.shape[1]):
            ok &= block[:, None, j] >= points[None, :, j]
        counts += ok.sum(axis=0)
    return counts


def _dominator_counts(points: np.ndarray, labels: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """For every point, how many of the points ``rows`` (indices) dominate it. A row dominates a
    point when it is no worse everywhere and not identical, so identical rows (same ``label``)
    are subtracted from the no-worse count."""
    identical = np.bincount(labels[rows], minlength=labels.max() + 1)[labels]
    return _no_worse_counts(points[rows], points) - identical


def non_dominated_sort(
    objectives: ArrayLike,
    maximize: bool | Sequence[bool] = True,
    *,
    stop_after: int | None = None,
) -> list[np.ndarray]:
    """Split the rows into Pareto fronts; returns one index array per front (ascending indices),
    best front first.

    With ``stop_after=k`` the peeling stops once the fronts found hold at least ``k`` rows (the
    rest are not ranked), which is all NSGA-II selection of ``k`` rows needs and is much cheaper
    on a large pool.
    """
    points = maximization_matrix(objectives, maximize)
    n = len(points)
    if stop_after is not None and stop_after < 1:
        raise ValueError("stop_after must be >= 1")
    if n == 0:
        return []
    _, labels = np.unique(points, axis=0, return_inverse=True)  # identical rows share a label
    labels = labels.reshape(-1)
    dominated_by = _dominator_counts(points, labels, np.arange(n))  # dominators of each row
    ranked = np.zeros(n, dtype=bool)
    fronts: list[np.ndarray] = []
    current = np.flatnonzero(dominated_by == 0)
    n_ranked = 0
    while len(current):
        fronts.append(current)
        ranked[current] = True
        n_ranked += len(current)
        if (stop_after is not None and n_ranked >= stop_after) or n_ranked == n:
            break
        # Rows dominated by this front lose those dominators; a row is on the next front when
        # nothing unranked dominates it. Each (dominator, dominated) pair is compared once.
        dominated_by = dominated_by - _dominator_counts(points, labels, current)
        current = np.flatnonzero((dominated_by == 0) & ~ranked)
    return fronts


def crowding_distance(objectives: ArrayLike) -> np.ndarray:
    """NSGA-II crowding distance of each row, among the given rows (normally one front).

    For each objective the rows are sorted; the two extreme rows get ``inf`` and every other row
    the gap between its neighbours divided by the objective's range, summed over objectives
    (an objective on which all rows tie contributes nothing). Rows with equal values on every
    objective all get the same distance. With two or fewer rows everything is ``inf``.
    """
    points = maximization_matrix(objectives)
    n, m = points.shape
    distance = np.zeros(n)
    if n <= 2:
        return np.full(n, np.inf)
    for j in range(m):
        order = np.argsort(points[:, j], kind="stable")
        values = points[order, j]
        span = values[-1] - values[0]
        distance[order[0]] = distance[order[-1]] = np.inf
        if span > 0:
            distance[order[1:-1]] += (values[2:] - values[:-2]) / span
    return distance


@dataclass(frozen=True)
class ParetoRanking:
    """Fronts, ranks and crowding distances of a set of points.

    ``ranks[i]`` is the front of row ``i`` (0 = Pareto front); ``crowding[i]`` its crowding
    distance among that front. Rows the sort did not reach (``stop_after``) have rank ``-1`` and
    crowding ``nan``.
    """

    ranks: np.ndarray
    crowding: np.ndarray
    fronts: tuple[np.ndarray, ...]

    @property
    def n_ranked(self) -> int:
        return int((self.ranks >= 0).sum())

    @property
    def front(self) -> np.ndarray:
        """Indices of the Pareto front (rank 0)."""
        return self.fronts[0] if self.fronts else np.zeros(0, dtype=np.int64)

    def order(self) -> np.ndarray:
        """Indices of the ranked rows, best first: by rank, then least crowded first, then index.
        This is the NSGA-II preference order."""
        ranked = np.flatnonzero(self.ranks >= 0)
        return ranked[np.lexsort((ranked, -self.crowding[ranked], self.ranks[ranked]))]

    def select(self, k: int) -> np.ndarray:
        """The ``k`` best rows by `order` (all of them when fewer are ranked)."""
        if k < 1:
            raise ValueError("k must be >= 1")
        return self.order()[:k]


def pareto_ranking(
    objectives: ArrayLike,
    maximize: bool | Sequence[bool] = True,
    *,
    stop_after: int | None = None,
) -> ParetoRanking:
    """Non-dominated sort plus crowding distances (see `non_dominated_sort` for ``stop_after``)."""
    points = maximization_matrix(objectives, maximize)
    fronts = non_dominated_sort(points, stop_after=stop_after)
    ranks = np.full(len(points), -1, dtype=np.int64)
    crowding = np.full(len(points), np.nan)
    for rank, members in enumerate(fronts):
        ranks[members] = rank
        crowding[members] = crowding_distance(points[members])
    return ParetoRanking(ranks, crowding, tuple(fronts))


def nsga2_select(
    objectives: ArrayLike, k: int, maximize: bool | Sequence[bool] = True
) -> np.ndarray:
    """NSGA-II selection of ``k`` rows: whole fronts first, then the least crowded rows of the
    last front. Returns indices, best first; fewer than ``k`` only if there are fewer rows."""
    return pareto_ranking(objectives, maximize, stop_after=k).select(k)


def most_balanced(
    objectives: ArrayLike, maximize: bool | Sequence[bool] = True, k: int = 1
) -> np.ndarray:
    """The ``k`` Pareto-front rows closest to the ideal point (the best value of every objective),
    in objectives scaled to [0, 1] by their range over the front. A heuristic way to name the
    best compromise among trade-offs, not an extra objective: it depends on the front's extent."""
    points = maximization_matrix(objectives, maximize)
    front = non_dominated_sort(points, stop_after=1)[0] if len(points) else np.zeros(0, int)
    if len(front) == 0:
        return front
    sub = points[front]
    low, high = sub.min(axis=0), sub.max(axis=0)
    span = np.where(high > low, high - low, 1.0)
    gap = np.linalg.norm((high - sub) / span, axis=1)
    return front[np.lexsort((front, gap))][:k]


# --- hypervolume --------------------------------------------------------------------------------


def _reference(reference: ArrayLike | float, maximize: np.ndarray) -> np.ndarray:
    ref = np.asarray(reference, dtype=float)
    if ref.ndim == 0:
        ref = np.full(len(maximize), float(ref))
    if ref.shape != maximize.shape:
        raise ValueError(f"reference needs 1 or {len(maximize)} values, got {ref.size}")
    if not np.isfinite(ref).all():
        raise ValueError("reference must be finite")
    return np.where(maximize, ref, -ref)


def _flags(maximize: bool | Sequence[bool], m: int) -> np.ndarray:
    flags = np.asarray(maximize, dtype=bool)
    if flags.ndim == 0:
        return np.full(m, bool(flags))
    if flags.shape != (m,):
        raise ValueError(f"maximize needs 1 or {m} flags, got {flags.size}")
    return flags


def _hv_2d(points: np.ndarray, ref: np.ndarray) -> float:
    order = np.argsort(-points[:, 0], kind="stable")
    best_y = ref[1]
    area = 0.0
    for x, y in points[order]:
        if y > best_y:
            area += (x - ref[0]) * (y - best_y)
            best_y = y
    return float(area)


def _hv(points: np.ndarray, ref: np.ndarray) -> float:
    """Hypervolume of ``points`` (all strictly better than ``ref``; maximizing) by slicing."""
    n, m = points.shape
    if n == 0:
        return 0.0
    if m == 1:
        return float(points[:, 0].max() - ref[0])
    if m == 2:
        return _hv_2d(points, ref)
    order = np.argsort(-points[:, -1], kind="stable")
    sorted_points = points[order]
    z = sorted_points[:, -1]
    total = 0.0
    for k in range(n):
        lower = z[k + 1] if k + 1 < n else ref[-1]
        depth = z[k] - lower
        if depth > 0:  # the slab between two z levels is dominated by the rows at or above it
            total += depth * _hv(sorted_points[: k + 1, :-1], ref[:-1])
    return float(total)


def _beating(points: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """The rows that are strictly better than the reference in every objective."""
    return points[(points > ref).all(axis=1)]


def _front_only(points: np.ndarray) -> np.ndarray:
    if len(points) < 2:
        return points
    return points[non_dominated_sort(points, stop_after=1)[0]]


def hypervolume(
    points: ArrayLike,
    reference: ArrayLike | float = 0.0,
    maximize: bool | Sequence[bool] = True,
) -> float:
    """Volume of the region that some point dominates and that lies on the good side of
    ``reference`` (a scalar for every objective, or one value per objective). Dominated points
    and points that do not beat the reference in every objective add nothing; an empty
    ``(0, M)`` array gives 0.

    Cost grows quickly with the number of objectives (about ``n^(M-1)``): meant for the three
    layer scores, not for many-objective problems.
    """
    oriented = maximization_matrix(points, maximize)
    ref = _reference(reference, _flags(maximize, oriented.shape[1]))
    return _hv(_front_only(_beating(oriented, ref)), ref)


def hypervolume_contributions(
    points: ArrayLike,
    reference: ArrayLike | float = 0.0,
    maximize: bool | Sequence[bool] = True,
) -> np.ndarray:
    """Exclusive contribution of each point: the hypervolume lost if that point alone were
    removed. Dominated points, points that do not beat the reference, and every copy of a
    duplicated point contribute 0."""
    oriented = maximization_matrix(points, maximize)
    ref = _reference(reference, _flags(maximize, oriented.shape[1]))
    contributions = np.zeros(len(oriented))
    beating = np.flatnonzero((oriented > ref).all(axis=1))
    if len(beating) == 0:
        return contributions
    front = beating[non_dominated_sort(oriented[beating], stop_after=1)[0]]
    total = _hv(oriented[front], ref)
    for position, index in enumerate(front):
        rest = np.delete(front, position)
        contributions[index] = max(0.0, total - _hv(oriented[rest], ref))
    return contributions


def hypervolume_improvement(
    candidates: ArrayLike,
    front: ArrayLike,
    reference: ArrayLike | float = 0.0,
    maximize: bool | Sequence[bool] = True,
) -> np.ndarray:
    """For each candidate row, the hypervolume gained by adding it (alone) to ``front``: 0 for a
    candidate that a front point dominates or equals, or that does not beat the reference."""
    cand = maximization_matrix(candidates, maximize)
    base = np.asarray(front, dtype=float)
    ref = _reference(reference, _flags(maximize, cand.shape[1]))
    if base.size == 0:
        base_oriented = np.zeros((0, cand.shape[1]))
    else:
        base_oriented = maximization_matrix(base, maximize)
        if base_oriented.shape[1] != cand.shape[1]:
            raise ValueError("candidates and front need the same number of objectives")
    base_front = _front_only(_beating(base_oriented, ref))
    base_volume = _hv(base_front, ref)
    gain = np.zeros(len(cand))
    for i, point in enumerate(cand):
        if not (point > ref).all():
            continue
        if len(base_front) and (base_front >= point).all(axis=1).any():
            continue  # a front point is at least as good everywhere: nothing new is dominated
        gain[i] = max(0.0, _hv(_front_only(np.vstack([base_front, point])), ref) - base_volume)
    return gain
