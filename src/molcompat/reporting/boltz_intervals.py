"""Bootstrap intervals for the Boltz-2 signal table of the Step 6 subsets.

``boltz2_signal.csv`` holds point estimates only: the ROC-AUC of each Boltz-2 feature against the
binder label, on all subset rows and on the random controls. This module adds what a reader needs
to weigh them: a 95% percentile interval from a STRATIFIED bootstrap (binders and non-binders are
resampled separately, so every resample keeps the class counts) and, because every feature is
scored on the same resamples, the PAIRED difference between two features (by default the
directional ``affinity_pred_value`` minus ``iptm``).

It is the one place under ``molcompat.reporting`` that computes something: a seeded bootstrap over
the tracked per-molecule ``boltz2_features.csv`` (a hundred rows per target, seconds, no GPU and no
Internet). The point estimates are recomputed from those rows and must equal the tracked
``boltz2_signal.csv``; a mismatch is reported as a problem and the task is left out, so this table
cannot drift from the signal table beside it.

Two limits are part of the method and are repeated in the table notes. The molecules are resampled
one by one, not by scaffold (the Step 4 / 5 intervals resample scaffolds), so analogue series are
treated as independent and the intervals are probably too narrow. And with 4-8 non-binders among
the controls the bootstrap distribution is coarse: a percentile interval there is a rough guide.
"""

import csv
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from molcompat.benchmark.metrics import percentile_interval, roc_auc
from molcompat.reporting.tables import (
    SIGNAL_FILE,
    TASK_LABELS,
    Cell,
    Table,
    ordered_tasks,
    paired_cell,
)

FEATURES_FILE = "boltz2_features.csv"
PREFIX = "biology.boltz2_"
N_BOOT = 2000
SEED = 0
LEVEL = 0.95
#: ``(feature, comparator)`` pairs (short names, without ``PREFIX``) whose paired difference is
#: tabulated: the Boltz-2 affinity value against the structure-confidence score ipTM.
COMPARISONS: tuple[tuple[str, str], ...] = (("affinity_pred_value", "iptm"),)
CONTROL_ROLE = "control"
#: ``boltz2_signal.csv`` stores four decimals.
TOLERANCE = 1e-4
_CHUNK = 250  # resamples compared at once (bounds the (chunk, n_pos, n_neg) comparison array)
_SIGNAL_NEEDS = (
    "feature",
    "direction",
    "n_all",
    "n_pos_all",
    "n_neg_all",
    "directional_roc_auc_all",
    "n_controls",
    "n_pos_controls",
    "n_neg_controls",
    "directional_roc_auc_controls",
)


@dataclass(frozen=True)
class Estimate:
    """A point estimate with its percentile interval."""

    value: float
    low: float
    high: float

    @property
    def entry(self) -> dict[str, float]:
        """The ``{diff, low, high}`` shape that ``tables.paired_cell`` reads."""
        return {"diff": self.value, "low": self.low, "high": self.high}


@dataclass(frozen=True)
class SubsetIntervals:
    """One row set (all subset rows, or the controls): class counts, the directional ROC-AUC of
    each feature and the paired differences between feature pairs, each with its interval."""

    n_pos: int
    n_neg: int
    aucs: dict[str, Estimate]
    differences: dict[tuple[str, str], Estimate]
    #: The four-decimal directional ROC-AUC each feature has in ``boltz2_signal.csv`` (empty when
    #: the intervals were not checked against it).
    tracked: dict[str, float] = field(default_factory=dict)


def _pairwise_auc(pos: np.ndarray, neg: np.ndarray) -> np.ndarray:
    """ROC-AUC of every resample: ``pos`` is (B, P) binder scores, ``neg`` (B, N) non-binder
    scores; the share of (binder, non-binder) pairs ranked correctly, ties counting half."""
    out = np.empty(pos.shape[0])
    pairs = pos.shape[1] * neg.shape[1]
    for start in range(0, pos.shape[0], _CHUNK):
        p = pos[start : start + _CHUNK, :, None]
        n = neg[start : start + _CHUNK, None, :]
        wins = (p > n).sum(axis=(1, 2)) + 0.5 * (p == n).sum(axis=(1, 2))
        out[start : start + _CHUNK] = wins / pairs
    return out


def stratified_bootstrap(
    scores: Mapping[str, np.ndarray],
    y: Sequence[float],
    *,
    n_boot: int = N_BOOT,
    seed: int = SEED,
    salt: int = 0,
) -> dict[str, np.ndarray]:
    """The ROC-AUC of every score on ``n_boot`` stratified resamples (binders and non-binders
    drawn separately, with replacement, at their observed counts). All scores see the SAME
    resamples, which is what makes differences between them paired. ``salt`` gives another row
    set (the controls) its own draws. All NaN when a class is empty."""
    labels = np.asarray(y, dtype=float)
    pos = np.flatnonzero(labels == 1)
    neg = np.flatnonzero(labels == 0)
    if pos.size == 0 or neg.size == 0:
        return {name: np.full(n_boot, math.nan) for name in scores}
    rng = np.random.default_rng([seed, salt])
    pos_draw = rng.integers(0, pos.size, size=(n_boot, pos.size))
    neg_draw = rng.integers(0, neg.size, size=(n_boot, neg.size))
    out = {}
    for name, score in scores.items():
        values = np.asarray(score, dtype=float)
        out[name] = _pairwise_auc(values[pos][pos_draw], values[neg][neg_draw])
    return out


def subset_intervals(
    scores: Mapping[str, np.ndarray],
    y: Sequence[float],
    *,
    comparisons: Sequence[tuple[str, str]] = (),
    n_boot: int = N_BOOT,
    seed: int = SEED,
    salt: int = 0,
) -> SubsetIntervals:
    """Intervals for ``scores`` (already oriented so that higher ranks binders first) against the
    0/1 labels ``y``, and for the paired difference ``a - b`` of each ``(a, b)`` in
    ``comparisons`` whose two scores are present."""
    labels = np.asarray(y, dtype=float)
    draws = stratified_bootstrap(scores, labels, n_boot=n_boot, seed=seed, salt=salt)
    aucs = {}
    for name, score in scores.items():
        interval = percentile_interval(draws[name], LEVEL)
        aucs[name] = Estimate(roc_auc(labels, score), interval.low, interval.high)
    differences = {}
    for a, b in comparisons:
        if a in aucs and b in aucs:
            interval = percentile_interval(draws[a] - draws[b], LEVEL)
            differences[(a, b)] = Estimate(
                aucs[a].value - aucs[b].value, interval.low, interval.high
            )
    return SubsetIntervals(int((labels == 1).sum()), int((labels == 0).sum()), aucs, differences)


def _float(text: str | None) -> float:
    try:
        return float(text) if text not in (None, "") else math.nan
    except ValueError:
        return math.nan


def _read(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def task_intervals(
    directory: Path,
    *,
    comparisons: Sequence[tuple[str, str]] = COMPARISONS,
    n_boot: int = N_BOOT,
    seed: int = SEED,
) -> tuple[dict[str, str], dict[str, SubsetIntervals]]:
    """Intervals for one ``<experiment>/<task>`` directory: ``({feature: direction},
    {"all": ..., "controls": ...})``. Reads ``boltz2_signal.csv`` for the features and their
    direction, ``boltz2_features.csv`` for the per-molecule values, and checks that the class
    counts and the point estimates it recomputes equal the tracked signal file. Raises
    ``ValueError`` saying what is missing or disagrees."""
    signal_path, features_path = directory / SIGNAL_FILE, directory / FEATURES_FILE
    if not signal_path.is_file():
        raise ValueError(f"no {SIGNAL_FILE} beside {FEATURES_FILE}")
    signal_fields, signal_rows = _read(signal_path)
    missing = [c for c in _SIGNAL_NEEDS if c not in signal_fields]
    if missing:
        raise ValueError(f"{SIGNAL_FILE} has no {', '.join(missing)} column")
    feature_fields, rows = _read(features_path)
    features = [row["feature"] for row in signal_rows]
    directions = {row["feature"]: row["direction"] for row in signal_rows}
    absent = [c for c in ("role", "label", *features) if c not in feature_fields]
    if absent:
        raise ValueError(f"{FEATURES_FILE} has no {', '.join(absent)} column")

    values = {f: np.array([_float(r[f]) for r in rows]) for f in features}
    keep = np.all([np.isfinite(v) for v in values.values()], axis=0)
    y = np.array([_float(r["label"]) for r in rows])[keep]
    controls = np.array([r["role"] == CONTROL_ROLE for r in rows])[keep]
    scores = {
        f: (-values[f][keep] if directions[f] == "down" else values[f][keep]) for f in features
    }
    named = [
        (a if a.startswith(PREFIX) else PREFIX + a, b if b.startswith(PREFIX) else PREFIX + b)
        for a, b in comparisons
    ]
    result = {
        "all": subset_intervals(scores, y, comparisons=named, n_boot=n_boot, seed=seed, salt=0),
        "controls": subset_intervals(
            {f: s[controls] for f, s in scores.items()},
            y[controls],
            comparisons=named,
            n_boot=n_boot,
            seed=seed,
            salt=1,
        ),
    }
    first = signal_rows[0]
    for tag, suffix, subset in (
        ("all", "all", result["all"]),
        ("controls", "controls", result["controls"]),
    ):
        counts = (int(first[f"n_pos_{suffix}"]), int(first[f"n_neg_{suffix}"]))
        if (subset.n_pos, subset.n_neg) != counts:
            raise ValueError(
                f"{tag}: {subset.n_pos} / {subset.n_neg} binders / non-binders in "
                f"{FEATURES_FILE} but {counts[0]} / {counts[1]} in {SIGNAL_FILE}"
            )
        for row in signal_rows:
            tracked = _float(row[f"directional_roc_auc_{suffix}"])
            recomputed = subset.aucs[row["feature"]].value
            if abs(tracked - recomputed) > TOLERANCE:
                raise ValueError(
                    f"{tag} {row['feature']}: directional ROC-AUC {recomputed:.4f} recomputed "
                    f"from {FEATURES_FILE} but {tracked:.4f} in {SIGNAL_FILE}"
                )
            subset.tracked[row["feature"]] = tracked
    return directions, result


def _counts(subset: SubsetIntervals) -> Cell:
    return Cell.text(f"{subset.n_pos} / {subset.n_neg}")


def interval_table(
    results: str | Path,
    *,
    comparisons: Sequence[tuple[str, str]] = COMPARISONS,
    n_boot: int = N_BOOT,
    seed: int = SEED,
) -> tuple[Table | None, list[str]]:
    """The Boltz-2 signal table with 95% stratified-bootstrap intervals, from every tracked
    ``<experiment>/<task>/boltz2_features.csv`` (with its ``boltz2_signal.csv``): the directional
    ROC-AUC of each feature on all subset rows and on the controls, and the paired difference of
    each comparison. ``(None, problems)`` when there is no features file; a task whose files are
    missing a column or disagree with each other is a problem, not a silent skip."""
    problems: list[str] = []
    files = [
        path
        for path in sorted(Path(results).glob(f"*/*/{FEATURES_FILE}"))
        if not path.parent.parent.name.startswith(("_", "paper"))
    ]
    order = ordered_tasks([path.parent.name for path in files])
    files.sort(key=lambda path: (order.index(path.parent.name), path.parent.parent.name))
    several = len({path.parent.parent.name for path in files}) > 1
    header = [
        "Task",
        "Boltz-2 feature or comparison",
        "Better when",
        "ROC-AUC, all subset [95% CI]",
        "All subset (binders / non-binders)",
        "ROC-AUC, controls [95% CI]",
        "Controls (binders / non-binders)",
    ]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    rounded: list[str] = []
    twins: list[bool] = []
    for path in files:
        try:
            directions, found = task_intervals(
                path.parent, comparisons=comparisons, n_boot=n_boot, seed=seed
            )
        except (OSError, ValueError, KeyError, csv.Error) as exc:
            problems.append(f"{path}: {exc}")
            continue
        task, experiment = path.parent.name, path.parent.parent.name
        label = TASK_LABELS.get(task, task) + (f" ({experiment})" if several else "")
        everything, controls = found["all"], found["controls"]
        for tag, subset in (("all subset", everything), ("controls", controls)):
            for feature, estimate in subset.aucs.items():
                tracked = subset.tracked.get(feature)
                if tracked is not None and f"{tracked:.3f}" != f"{estimate.value:.3f}":
                    rounded.append(
                        f"{TASK_LABELS.get(task, task)}, {feature.removeprefix(PREFIX)}, {tag}: "
                        f"{estimate.value:.3f} here, {tracked:.3f} in the signal table"
                    )
        pair = (PREFIX + "iptm", PREFIX + "ligand_iptm")
        twins.append(
            all(
                set(pair) <= set(subset.aucs) and subset.aucs[pair[0]] == subset.aucs[pair[1]]
                for subset in (everything, controls)
            )
        )
        first = True
        for feature, direction in directions.items():
            rows.append(
                [
                    Cell.text(label if first else ""),
                    Cell.text(feature.removeprefix(PREFIX)),
                    Cell.text({"up": "higher", "down": "lower"}.get(direction, "n/a")),
                    Cell.number(*_astuple(everything.aucs[feature])),
                    _counts(everything),
                    Cell.number(*_astuple(controls.aucs[feature])),
                    _counts(controls),
                ]
            )
            first = False
        for pair in everything.differences:
            a, b = (name.removeprefix(PREFIX) for name in pair)
            rows.append(
                [
                    Cell.text(""),
                    Cell.text(f"{a} minus {b} (paired)"),
                    Cell.text(""),
                    paired_cell(everything.differences[pair].entry, flip=False),
                    _counts(everything),
                    paired_cell(controls.differences[pair].entry, flip=False),
                    _counts(controls),
                ]
            )
        rules.add(len(rows) - 1)
    if not rows:
        return None, problems
    notes = [
        f"Directional ROC-AUC as in the signal table (affinity_pred_value is "
        f"lower-is-better and is negated, so above 0.5 is signal), with a {LEVEL:.0%} "
        f"percentile interval from a stratified bootstrap: binders and non-binders are "
        f"resampled separately, {n_boot} resamples, seed {seed}. A minus row is the "
        "difference of two features on the same resamples (paired); * marks an interval "
        "that excludes 0.",
        "The point estimates are recomputed from the per-molecule boltz2_features.csv and "
        "equal the signal table's to its four stored decimals. The only comparison tabulated, "
        "the affinity value against ipTM, was fixed before the intervals were computed; no "
        "correction for multiple comparisons is applied to the other rows.",
        "Molecules are resampled one by one, not by scaffold (the Step 4 and 5 intervals "
        "resample scaffolds), so analogue series count as independent and these intervals "
        "are probably too narrow.",
        "The controls hold only a handful of non-binders (counts shown): the bootstrap "
        "distribution is coarse there and its percentile interval is a rough guide, not a "
        "guarantee.",
        "The all-subset rows are a BIASED sample (the top of the cheap Pareto ranking "
        "plus random controls); the controls are the unbiased rows. Boltz-2's affinity head "
        "was trained on public affinity data that include ChEMBL and BindingDB, and the "
        "filtered training record list is unpublished (Passaro et al., 2025), so overlap of "
        "these ChEMBL-derived molecules with its training data cannot be ruled out: a high "
        "ROC-AUC here is not evidence of zero-shot generalization.",
    ]
    if twins and all(twins):
        notes.append("iptm and ligand_iptm have identical intervals: their values coincide here.")
    if rounded:
        notes.append(
            "Shown at three decimals from the unrounded value, whereas the signal table rounds "
            "its stored four-decimal value a second time, so one cell differs in the last digit: "
            + "; ".join(rounded)
            + "."
        )
    return (
        Table(
            "boltz2_intervals",
            "Boltz-2 features against the binder label on the Step 6 subsets, with bootstrap "
            "intervals",
            header,
            rows,
            notes,
            rules,
        ),
        problems,
    )


def _astuple(estimate: Estimate) -> tuple[float, float, float]:
    return estimate.value, estimate.low, estimate.high
