"""The tiered active-learning loop.

Tier 1 is free: every candidate has its cheap objectives (Chemistry scores from fast RDKit
features) and the cheap feature vector. Tier 2 is expensive: the Physics and Biology scores, which
only an ``oracle`` can produce (conformer energies, MACE, ESM-2, Boltz-2 ...) at a real cost per
molecule. The planner decides which molecules deserve that cost:

1. ``eligible`` (e.g. not vetoed by the Chemistry layer) screens the pool; the rest are never
   evaluated.
2. An initial batch is chosen to cover the cheap-feature space (farthest-point sampling).
3. Each round, a bootstrap-ensemble surrogate (`molcompat.planner.surrogate`) is trained on the
   molecules evaluated so far and predicts the expensive objectives, with an uncertainty, for the
   rest. The next batch is the best of them by the chosen acquisition:

   * ``pareto`` (default): NSGA-II ranking (`molcompat.optimization`) of the OPTIMISTIC vectors
     (cheap scores, predicted mean + ``beta`` x std), together with the true vectors of the
     molecules already evaluated, so a candidate that an evaluated molecule dominates is not
     worth paying for;
   * ``hvi``: greedy hypervolume improvement of the optimistic vectors over the evaluated front;
   * ``uncertainty`` / ``random``: ablations.

   A share ``explore_fraction`` of each batch goes to the candidates the surrogate is least sure
   about, whatever their predicted value.
4. The oracle scores the batch; a row with a non-finite value counts as spent compute, is
   marked failed and is never asked for again.

Everything is recorded per round: how much of the pool was evaluated (compute spent / saved), the
size and hypervolume of the evaluated front, how wrong the surrogate was on the batch it had just
predicted (prospective RMSE and the coverage of its mean +/- 2 std, i.e. its uncertainty checked
against reality), and, when the true objectives of the pool are given (a replay), the Pareto
recall, precision and hypervolume ratio against the true front.
"""

import math
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from molcompat.optimization import (
    hypervolume,
    hypervolume_improvement,
    non_dominated_sort,
    pareto_ranking,
)
from molcompat.planner.metrics import TruthFront
from molcompat.planner.surrogate import BootstrapEnsemble, Preprocessor, make_surrogate
from molcompat.runtime import set_seed

ACQUISITIONS = ("pareto", "hvi", "uncertainty", "random")

#: ``indices (k,) -> expensive objectives (k, E)``; a row with a non-finite value = not scorable.
Oracle = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class PlannerConfig:
    """Settings of one planner run. ``budget`` is the most expensive evaluations (oracle calls,
    failed ones included); everything else has a working default, none of them tuned."""

    budget: int
    n_init: int = 32
    batch_size: int = 16
    acquisition: str = "pareto"
    beta: float = 1.0  # optimism: predicted mean + beta * std
    explore_fraction: float = 0.25
    surrogate: str = "ridge"  # or "trees" (needs scikit-learn)
    n_models: int = 16
    reference: float = 0.0  # hypervolume reference point (scores in [0, 1], maximized)
    hvi_candidates: int = 100  # the "hvi" acquisition scores only this many Pareto-ranked picks
    seed: int = 0

    def __post_init__(self) -> None:
        if self.budget < 1 or self.n_init < 1 or self.batch_size < 1:
            raise ValueError("budget, n_init and batch_size must be >= 1")
        if self.acquisition not in ACQUISITIONS:
            raise ValueError(
                f"unknown acquisition {self.acquisition!r}; choose from {ACQUISITIONS}"
            )
        if not 0 <= self.explore_fraction <= 1:
            raise ValueError("explore_fraction must be in [0, 1]")
        if not (math.isfinite(self.beta) and self.beta >= 0):
            raise ValueError("beta must be finite and >= 0")
        if self.n_models < 2 or self.hvi_candidates < 1:
            raise ValueError("n_models must be >= 2 and hvi_candidates >= 1")
        if self.surrogate not in ("ridge", "trees"):
            raise ValueError(f"unknown surrogate {self.surrogate!r}; choose 'ridge' or 'trees'")


@dataclass
class RoundRecord:
    """The state after one round (round 0 is the initial batch)."""

    round: int
    n_asked: int  # oracle calls so far = compute spent
    n_scored: int
    n_failed: int
    compute_fraction: float  # n_asked / n_candidates
    compute_saved: float  # 1 - compute_fraction
    front_size: int
    hypervolume: float
    pareto_recall: float | None = None  # these three need the true objectives (a replay)
    pareto_precision: float | None = None
    hypervolume_ratio: float | None = None
    surrogate_rmse: list[float] | None = (
        None  # on the batch just evaluated, per expensive objective
    )
    surrogate_coverage: list[float] | None = None  # share of that batch within mean +/- 2 std


@dataclass
class PlannerResult:
    """What a run produced. ``objectives`` holds the cheap columns for every row and the
    expensive ones (NaN elsewhere) only for the molecules the oracle scored."""

    names: tuple[str, ...]
    n_cheap: int
    config: PlannerConfig
    n_rows: int
    n_candidates: int  # eligible rows
    asked: np.ndarray  # oracle-call order (row indices)
    failed: np.ndarray
    objectives: np.ndarray
    front: np.ndarray  # non-dominated scored rows
    history: list[RoundRecord]
    predicted_mean: np.ndarray | None = field(default=None, repr=False)  # (n_rows, E), final model
    predicted_std: np.ndarray | None = field(default=None, repr=False)

    def to_dict(self) -> dict[str, Any]:
        """A compact JSON-able summary (counts, config, history; no per-molecule arrays)."""
        return {
            "objectives": list(self.names),
            "n_cheap_objectives": self.n_cheap,
            "config": asdict(self.config),
            "n_rows": self.n_rows,
            "n_candidates": self.n_candidates,
            "n_screened_out": self.n_rows - self.n_candidates,
            "n_asked": int(len(self.asked)),
            "n_failed": int(len(self.failed)),
            "front_size": int(len(self.front)),
            "history": [asdict(r) for r in self.history],
        }


def farthest_point_sample(X: ArrayLike, k: int, rng: np.random.Generator) -> np.ndarray:
    """``k`` rows of ``X`` spread out in feature space: a random first row, then repeatedly the
    row farthest from all chosen so far (ties to the lower index)."""
    X = np.asarray(X, dtype=float)
    n = len(X)
    k = min(k, n)
    if k <= 0:
        return np.zeros(0, dtype=np.int64)
    chosen = [int(rng.integers(n))]
    nearest = np.linalg.norm(X - X[chosen[0]], axis=1)
    while len(chosen) < k:
        nearest[chosen] = -1.0  # never pick a row twice (also when rows repeat)
        pick = int(np.argmax(nearest))
        chosen.append(pick)
        nearest = np.minimum(nearest, np.linalg.norm(X - X[pick], axis=1))
    return np.asarray(chosen, dtype=np.int64)


def _rank_candidates(optimistic: np.ndarray, archive: np.ndarray, n: int) -> np.ndarray:
    """Positions (in ``optimistic``) of the ``n`` best candidates by NSGA-II order, ranked
    together with the ``archive`` (true vectors of evaluated rows, which are not selectable)."""
    points = np.vstack([archive, optimistic]) if len(archive) else optimistic
    offset = len(archive)
    need = offset + n
    while True:
        ranking = pareto_ranking(points, stop_after=need)
        if (ranking.ranks[offset:] >= 0).sum() >= n or ranking.n_ranked == len(points):
            break
        need *= 2
    order = ranking.order()
    return order[order >= offset][:n] - offset


def _hvi_pick(
    optimistic: np.ndarray, archive: np.ndarray, n: int, reference: float, pool_size: int
) -> np.ndarray:
    pre = _rank_candidates(optimistic, archive, min(max(pool_size, n), len(optimistic)))
    front = archive[non_dominated_sort(archive, stop_after=1)[0]] if len(archive) else archive
    if not len(front):
        front = np.zeros((0, optimistic.shape[1]))
    left = list(pre)
    chosen: list[int] = []
    while left and len(chosen) < n:
        gains = hypervolume_improvement(optimistic[left], front, reference)
        if gains.max() <= 0:
            break  # nothing left improves the front: fill by Pareto order below
        best = int(np.argmax(gains))  # ties: the better Pareto-ranked candidate
        chosen.append(left.pop(best))
        front = np.vstack([front, optimistic[chosen[-1]]])  # believe the optimistic prediction
    chosen.extend(left[: n - len(chosen)])
    return np.asarray(chosen, dtype=np.int64)


def select_batch(
    acquisition: str,
    k: int,
    *,
    cheap: np.ndarray,
    mean: np.ndarray,
    std: np.ndarray,
    archive: np.ndarray,
    scale: np.ndarray,
    rng: np.random.Generator,
    beta: float = 1.0,
    explore_fraction: float = 0.25,
    reference: float = 0.0,
    hvi_candidates: int = 100,
) -> np.ndarray:
    """Positions (among the candidates) of the next ``k`` molecules to evaluate.

    ``cheap`` (n, c), ``mean`` / ``std`` (n, E): the candidates' cheap objectives and the
    surrogate's prediction of the expensive ones; ``archive``: the full objective vectors of the
    molecules evaluated so far; ``scale`` (E,): a typical spread of each expensive objective, to
    add up uncertainties on one scale.
    """
    n = len(cheap)
    k = min(k, n)
    if k <= 0:
        return np.zeros(0, dtype=np.int64)
    if acquisition == "random":
        return np.sort(rng.choice(n, size=k, replace=False))
    uncertainty = (std / scale).sum(axis=1)
    by_uncertainty = np.lexsort((np.arange(n), -uncertainty))
    if acquisition == "uncertainty":
        return by_uncertainty[:k]
    n_explore = min(k - 1, int(round(explore_fraction * k)))
    optimistic = np.hstack([cheap, mean + beta * std])
    if acquisition == "pareto":
        chosen = _rank_candidates(optimistic, archive, k - n_explore)
    else:
        chosen = _hvi_pick(optimistic, archive, k - n_explore, reference, hvi_candidates)
    if n_explore:
        taken = np.zeros(n, dtype=bool)
        taken[chosen] = True
        explore = by_uncertainty[~taken[by_uncertainty]][:n_explore]
        chosen = np.concatenate([chosen, explore])
    return chosen


def _front_of(objectives: np.ndarray) -> np.ndarray:
    return non_dominated_sort(objectives, stop_after=1)[0] if len(objectives) else np.zeros(0, int)


def run_planner(
    features: ArrayLike,
    cheap: ArrayLike,
    oracle: Oracle,
    config: PlannerConfig,
    *,
    eligible: ArrayLike | None = None,
    truth: ArrayLike | None = None,
    objective_names: Sequence[str] | None = None,
    surrogate: BootstrapEnsemble | None = None,
) -> PlannerResult:
    """Run the planner on a pool of ``n`` molecules (see the module docstring).

    Args:
        features: ``(n, d)`` cheap feature vectors (NaN = missing), the surrogate's input.
        cheap: ``(n, c)`` cheap objective scores, maximized. A row with a NaN here is not a
            candidate.
        oracle: scores chosen rows with the expensive objectives (see `Oracle`). It is only
            called with candidates not asked before.
        config: see `PlannerConfig`.
        eligible: optional boolean mask of the rows that passed the cheap screen.
        truth: optional ``(n, c + E)`` full objective matrix of the pool, for the replay metrics
            (recall against the TRUE front of the whole pool, screened-out rows included).
        objective_names: ``c + E`` names (default ``cheap_i`` / ``expensive_j``).
        surrogate: a surrogate to refit each round (default: from ``config``).
    """
    X = np.asarray(features, dtype=float)
    C = np.asarray(cheap, dtype=float)
    if C.ndim == 1:
        C = C[:, None]
    n, n_cheap = len(X), C.shape[1]
    if X.ndim != 2 or len(C) != n:
        raise ValueError("features must be 2-D and have one row per row of cheap")
    ok = np.isfinite(C).all(axis=1)
    if eligible is not None:
        mask = np.asarray(eligible, dtype=bool)
        if mask.shape != (n,):
            raise ValueError(f"eligible needs {n} flags, got shape {mask.shape}")
        ok &= mask
    pool = np.flatnonzero(ok)
    if len(pool) == 0:
        raise ValueError("no candidate: every row is screened out or has a non-finite cheap score")
    truth_front = None
    if truth is not None:
        truth_front = TruthFront.of(truth, config.reference)
        if len(truth_front.objectives) != n:
            raise ValueError("truth needs one row per row of features")

    rng = set_seed(config.seed)
    budget = min(config.budget, len(pool))
    Z = Preprocessor().fit(X[pool]).transform(X[pool])  # standardized, for the initial design

    Y: np.ndarray | None = None
    asked = np.zeros(n, dtype=bool)
    scored = np.zeros(n, dtype=bool)
    failed = np.zeros(n, dtype=bool)
    order: list[int] = []
    history: list[RoundRecord] = []

    def full_objectives(rows: np.ndarray) -> np.ndarray:
        assert Y is not None
        return np.hstack([C[rows], Y[rows]])

    def ask(rows: np.ndarray, predicted: tuple[np.ndarray, np.ndarray] | None) -> RoundRecord:
        nonlocal Y
        values = np.asarray(oracle(rows), dtype=float)
        if values.ndim == 1:
            values = values[:, None]
        if values.ndim != 2 or len(values) != len(rows):
            raise ValueError(f"oracle returned shape {values.shape} for {len(rows)} rows")
        if Y is None:
            Y = np.full((n, values.shape[1]), np.nan)
        elif values.shape[1] != Y.shape[1]:
            raise ValueError("oracle changed its number of objectives between calls")
        good = np.isfinite(values).all(axis=1)
        Y[rows[good]] = values[good]
        asked[rows] = True
        scored[rows[good]] = True
        failed[rows[~good]] = True
        order.extend(int(r) for r in rows)
        rmse = coverage = None
        if predicted is not None and good.any():
            error = values[good] - predicted[0][good]
            rmse = [float(v) for v in np.sqrt((error**2).mean(axis=0))]
            inside = np.abs(error) <= 2 * predicted[1][good]
            coverage = [float(v) for v in inside.mean(axis=0)]
        rows_scored = np.flatnonzero(scored)
        objectives = full_objectives(rows_scored)
        front = _front_of(objectives)
        record = RoundRecord(
            round=len(history),
            n_asked=int(asked.sum()),
            n_scored=int(scored.sum()),
            n_failed=int(failed.sum()),
            compute_fraction=float(asked.sum() / len(pool)),
            compute_saved=float(1 - asked.sum() / len(pool)),
            front_size=int(len(front)),
            hypervolume=float(hypervolume(objectives[front], config.reference))
            if len(front)
            else 0.0,
            surrogate_rmse=rmse,
            surrogate_coverage=coverage,
        )
        if truth_front is not None:
            metrics = truth_front.metrics(rows_scored)
            record.pareto_recall = metrics["pareto_recall"]
            record.pareto_precision = metrics["pareto_precision"]
            record.hypervolume_ratio = metrics["hypervolume_ratio"]
        return record

    first = farthest_point_sample(Z, min(config.n_init, budget), rng)
    history.append(ask(pool[first], None))

    def new_surrogate() -> BootstrapEnsemble:
        return surrogate or make_surrogate(config.surrogate, config.n_models)

    while asked.sum() < budget:
        remaining = pool[~asked[pool]]
        if len(remaining) == 0:
            break
        k = min(config.batch_size, budget - int(asked.sum()))
        train = np.flatnonzero(scored)
        if len(train) < 2:  # nothing to learn from (almost everything failed): explore at random
            picks = rng.choice(len(remaining), size=min(k, len(remaining)), replace=False)
            predicted = None
        else:
            assert Y is not None
            model = new_surrogate().fit(X[train], Y[train], rng)
            mean, std = model.predict(X[remaining])
            scale = np.maximum(Y[train].std(axis=0), 1e-12)
            picks = select_batch(
                config.acquisition,
                k,
                cheap=C[remaining],
                mean=mean,
                std=std,
                archive=full_objectives(train),
                scale=scale,
                rng=rng,
                beta=config.beta,
                explore_fraction=config.explore_fraction,
                reference=config.reference,
                hvi_candidates=config.hvi_candidates,
            )
            predicted = (mean[picks], std[picks])
        history.append(ask(remaining[picks], predicted))

    predicted_mean = predicted_std = None
    train = np.flatnonzero(scored)
    if len(train) >= 2:
        assert Y is not None
        final = new_surrogate().fit(X[train], Y[train], rng)
        predicted_mean, predicted_std = final.predict(X)
    n_expensive = 0 if Y is None else Y.shape[1]
    names = (
        tuple(objective_names)
        if objective_names
        else (
            *(f"cheap_{i}" for i in range(n_cheap)),
            *(f"expensive_{j}" for j in range(n_expensive)),
        )
    )
    if len(names) != n_cheap + n_expensive:
        raise ValueError(f"need {n_cheap + n_expensive} objective names, got {len(names)}")
    objectives = np.hstack([C, Y if Y is not None else np.zeros((n, 0))])
    rows_scored = np.flatnonzero(scored)
    front = rows_scored[_front_of(objectives[rows_scored])] if len(rows_scored) else rows_scored
    return PlannerResult(
        names=names,
        n_cheap=n_cheap,
        config=config,
        n_rows=n,
        n_candidates=len(pool),
        asked=np.asarray(order, dtype=np.int64),
        failed=np.flatnonzero(failed),
        objectives=objectives,
        front=front,
        history=history,
        predicted_mean=predicted_mean,
        predicted_std=predicted_std,
    )
