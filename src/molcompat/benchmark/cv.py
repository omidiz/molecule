"""Nested scaffold cross-validation of several methods on one feature table.

Outer loop: ``scaffold_kfold`` (no Murcko scaffold is in two folds; the rare class is spread
over the folds; a guard re-checks both). Every method is fitted on the training folds only and
tunes its own hyperparameters by an inner scaffold CV inside them. Nothing is tuned on a test
fold.

Reported per method:
  * the ESTIMATE of each metric with a scaffold-cluster bootstrap interval. Ranking metrics
    (``roc_auc``, ``pr_auc``, ``pr_auc_neg``) are the mean over folds of the per-fold metric:
    pooling predictions of different fold models mixes their offsets into the ranking (a
    constant predictor pooled over folds scores far below 0.5), so ranking is never pooled.
    Calibration metrics (``brier``, ``log_loss``, ``ece``) are pooled over all out-of-fold
    predictions, where each molecule counts once;
  * per-fold metrics with mean and standard deviation (the honest spread between splits);
  * paired differences against a reference method, from the same bootstrap resamples (a method
    only "beats" another when the interval excludes 0);
  * a reliability table of the pooled out-of-fold probabilities.

The bootstrap resamples whole scaffold groups WITHIN each test fold and recomputes the estimate,
so intervals reflect how few independent chemotypes there are. ``pr_auc`` finds compatible
molecules, ``pr_auc_neg`` finds incompatible ones (chance = the share of 0s). Calibration
metrics use probabilities: a probability method's own, or for a score method (QED, CNS-MPO4,
symbolic) a Platt recalibration fitted on its TRAINING fold.
"""

import math
import multiprocessing
import os
from collections.abc import Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from molcompat.benchmark.methods import Method
from molcompat.benchmark.metrics import (
    PlattScaler,
    average_precision,
    brier_score,
    cluster_resamples,
    expected_calibration_error,
    log_loss,
    percentile_interval,
    reliability_table,
    roc_auc,
)
from molcompat.benchmark.table import FeatureTable
from molcompat.data.splits import scaffold_kfold

METRICS = ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "log_loss", "ece")
RANKING_METRICS = ("roc_auc", "pr_auc", "pr_auc_neg")
PAIRED_METRICS = ("roc_auc", "pr_auc", "pr_auc_neg", "log_loss")


def metric_values(y: np.ndarray, rank: np.ndarray, prob: np.ndarray) -> dict[str, float]:
    """All benchmark metrics for one set of molecules (NaN where undefined, e.g. one class)."""
    return {
        "roc_auc": roc_auc(y, rank),
        "pr_auc": average_precision(y, rank, positive=1),
        "pr_auc_neg": average_precision(y, rank, positive=0),
        "brier": brier_score(y, prob),
        "log_loss": log_loss(y, prob),
        "ece": expected_calibration_error(y, prob),
    }


def cv_estimate(
    y: np.ndarray, rank: np.ndarray, prob: np.ndarray, test_folds: Sequence[np.ndarray]
) -> dict[str, float]:
    """The benchmark estimate of every metric: ranking metrics averaged over the folds (folds
    where one is undefined are skipped), calibration metrics pooled over all folds."""
    per_fold = [metric_values(y[idx], rank[idx], prob[idx]) for idx in test_folds]
    out = {}
    for metric in RANKING_METRICS:
        values = [d[metric] for d in per_fold if math.isfinite(d[metric])]
        out[metric] = float(np.mean(values)) if values else math.nan
    pooled = np.concatenate([np.asarray(idx, dtype=np.int64) for idx in test_folds])
    calibration = metric_values(y[pooled], rank[pooled], prob[pooled])
    for metric in METRICS:
        if metric not in RANKING_METRICS:
            out[metric] = calibration[metric]
    return out


def _fold_resamples(
    groups: Sequence[str], test_folds: Sequence[np.ndarray], n_boot: int, seed: int
) -> Iterator[list[np.ndarray]]:
    """Per bootstrap draw, the resampled molecule indices of every test fold (whole scaffold
    groups drawn with replacement within the fold). Draws depend only on the groups, the folds
    and the seed, so all methods see the same ones."""
    streams = [
        cluster_resamples([groups[i] for i in idx], n_boot, seed + k)
        for k, idx in enumerate(test_folds)
    ]
    for drawn in zip(*streams, strict=True):
        yield [np.asarray(idx)[positions] for idx, positions in zip(test_folds, drawn, strict=True)]


def assert_no_scaffold_leakage(groups: Sequence[str], test_folds: Sequence[np.ndarray]) -> None:
    """Raise unless the folds partition the rows and no scaffold appears in two folds."""
    seen: dict[str, int] = {}
    covered = np.zeros(len(groups), dtype=int)
    for fold, indices in enumerate(test_folds):
        np.add.at(covered, np.asarray(indices, dtype=np.int64), 1)  # counts repeated indices
        for index in indices:
            owner = seen.setdefault(str(groups[index]), fold)
            if owner != fold:
                raise ValueError(f"scaffold {groups[index]!r} is in folds {owner} and {fold}")
    if not (covered == 1).all():
        raise ValueError("test folds must cover every row exactly once")


# --- one (method, fold) job -----------------------------------------------------------------


def _run_fold(method: Method, train: FeatureTable, test: FeatureTable, seed: int) -> dict[str, Any]:
    """Fit on ``train``, predict ``test``. Top-level (and its arguments picklable) so that it can
    run in a worker process."""
    fitted = method.fit(train, seed)
    train_pred = np.asarray(fitted.predict(train), dtype=float)
    test_pred = np.asarray(fitted.predict(test), dtype=float)
    # A row a method cannot score (e.g. no usable feature) gets the training median prediction;
    # this is counted, never silent.
    fill = float(np.nanmedian(train_pred)) if np.isfinite(train_pred).any() else 0.5
    n_unscored = int((~np.isfinite(test_pred)).sum())
    test_pred = np.where(np.isfinite(test_pred), test_pred, fill)
    train_pred = np.where(np.isfinite(train_pred), train_pred, fill)
    if method.kind == "probability":
        prob = np.clip(test_pred, 0.0, 1.0)
    else:
        prob = PlattScaler.fit(train_pred, train.y).predict(test_pred)
    return {
        "rank": test_pred,
        "prob": prob,
        "info": fitted.info,
        "n_unscored_rows": n_unscored,
    }


# --- results ---------------------------------------------------------------------------------


@dataclass
class MethodResult:
    name: str
    kind: str
    rank: np.ndarray  # out-of-fold score used for ranking metrics
    prob: np.ndarray  # out-of-fold probabilities used for calibration metrics
    fold_metrics: list[dict[str, float]]
    fold_info: list[dict[str, Any]]
    fold_unscored: list[int]
    estimate: dict[str, float] = field(default_factory=dict)
    estimate_ci: dict[str, tuple[float, float]] = field(default_factory=dict)
    reliability: list[dict] = field(default_factory=list)

    def fold_summary(self) -> dict[str, dict[str, float]]:
        out = {}
        for metric in METRICS:
            values = np.asarray([m[metric] for m in self.fold_metrics], dtype=float)
            valid = values[np.isfinite(values)]
            out[metric] = {
                "mean": float(valid.mean()) if valid.size else math.nan,
                "std": float(valid.std(ddof=1)) if valid.size > 1 else math.nan,
                "n_folds": int(valid.size),
            }
        return out


@dataclass
class BenchmarkResult:
    task: str
    n_samples: int
    n_positive: int
    n_negative: int
    n_scaffolds: int
    n_splits: int
    seed: int
    n_boot: int
    reference: str | None
    methods: dict[str, MethodResult]
    paired: dict[str, dict[str, dict[str, float]]]  # other -> metric -> {diff, low, high}
    fold_sizes: list[dict[str, int]]
    notes: dict[str, Any] = field(default_factory=dict)


def _default_jobs(n_jobs: int | None) -> int:
    if n_jobs is None or n_jobs == 0:
        return 1
    if n_jobs < 0:
        return os.cpu_count() or 1
    return n_jobs


def run_cv(
    table: FeatureTable,
    methods: Sequence[Method],
    *,
    task: str = "task",
    n_splits: int = 5,
    seed: int = 0,
    n_boot: int = 1000,
    reference: str | None = None,
    n_jobs: int | None = 1,
    notes: dict[str, Any] | None = None,
) -> BenchmarkResult:
    """Nested scaffold CV of ``methods`` on ``table``.

    ``reference`` (default: ``"formula"`` if present) is the method the others are compared to.
    ``n_jobs`` > 1 runs (method, fold) jobs in worker processes; ``-1`` uses every CPU. The result
    does not depend on ``n_jobs``: every job derives its randomness from ``seed`` and its fold.
    Set ``OMP_NUM_THREADS=1`` in the parent first when using many processes, to avoid
    oversubscribing the CPU with BLAS threads.
    """
    names = [m.name for m in methods]
    if len(set(names)) != len(names) or not names:
        raise ValueError("methods must be a non-empty list with unique names")
    if reference is not None and reference not in names:
        raise ValueError(f"reference {reference!r} is not one of {names}")
    reference = reference or ("formula" if "formula" in names else None)
    if len(np.unique(table.y)) < 2:
        raise ValueError("the table needs both classes")

    folds = scaffold_kfold(table.groups, n_splits, seed=seed, labels=table.y)
    assert_no_scaffold_leakage(table.groups, folds)
    n = len(table)
    splits = []
    for test_index in folds:
        in_test = np.zeros(n, dtype=bool)
        in_test[test_index] = True
        splits.append((table.subset(np.flatnonzero(~in_test)), table.subset(test_index)))

    jobs = [(m, k) for m in methods for k in range(n_splits)]
    outcomes: dict[tuple[str, int], dict[str, Any]] = {}
    workers = min(_default_jobs(n_jobs), len(jobs))
    if workers <= 1:
        for method, k in jobs:
            outcomes[(method.name, k)] = _run_fold(method, *splits[k], seed + k)
    else:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
            futures = {
                (method.name, k): pool.submit(_run_fold, method, *splits[k], seed + k)
                for method, k in jobs
            }
            for key, future in futures.items():
                outcomes[key] = future.result()

    y = table.y
    results: dict[str, MethodResult] = {}
    for method in methods:
        rank = np.zeros(n)
        prob = np.zeros(n)
        fold_metrics, fold_info, fold_unscored = [], [], []
        for k, test_index in enumerate(folds):
            out = outcomes[(method.name, k)]
            rank[test_index] = out["rank"]
            prob[test_index] = out["prob"]
            fold_metrics.append(metric_values(y[test_index], out["rank"], out["prob"]))
            fold_info.append(out["info"])
            fold_unscored.append(out["n_unscored_rows"])
        result = MethodResult(
            method.name, method.kind, rank, prob, fold_metrics, fold_info, fold_unscored
        )
        result.estimate = cv_estimate(y, rank, prob, folds)
        result.reliability = reliability_table(y, prob)
        results[method.name] = result

    # One pass over the bootstrap draws serves every interval and every paired difference: all
    # methods are scored on the same resampled molecules, which is what makes them paired.
    draws = {name: {m: [] for m in METRICS} for name in results}
    for resampled in _fold_resamples(table.groups, folds, n_boot, seed):
        for name, result in results.items():
            values = cv_estimate(y, result.rank, result.prob, resampled)
            for metric in METRICS:
                draws[name][metric].append(values[metric])
    for name, result in results.items():
        for metric in METRICS:
            interval = percentile_interval(draws[name][metric])
            result.estimate_ci[metric] = (interval.low, interval.high)

    paired: dict[str, dict[str, dict[str, float]]] = {}
    if reference is not None:
        ref = results[reference]
        for name, other in results.items():
            if name == reference:
                continue
            paired[name] = {}
            for metric in PAIRED_METRICS:
                a, b = draws[reference][metric], draws[name][metric]
                differences = [x - z for x, z in zip(a, b, strict=True)]
                interval = percentile_interval(differences)
                paired[name][metric] = {
                    "diff": ref.estimate[metric] - other.estimate[metric],
                    "low": interval.low,
                    "high": interval.high,
                }

    return BenchmarkResult(
        task=task,
        n_samples=n,
        n_positive=int(y.sum()),
        n_negative=int(n - y.sum()),
        n_scaffolds=len(set(table.groups)),
        n_splits=n_splits,
        seed=seed,
        n_boot=n_boot,
        reference=reference,
        methods=results,
        paired=paired,
        fold_sizes=[{"train": len(tr), "test": len(te)} for tr, te in splits],
        notes=dict(notes or {}),
    )
