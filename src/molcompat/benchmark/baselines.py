"""Fingerprint baselines on the SAME splits and bootstrap resamples as the tracked benchmarks.

``scripts/run_fingerprint_baselines.py`` calls this. The tracked ``oof_predictions.csv`` of a
Step 4 / Step 5 run lists the benchmark's molecules (standardized SMILES, scaffold key, label) in
the order the benchmark used. This module rebuilds the feature-free table from that file, runs the
fingerprint methods through ``run_cv`` with the benchmark's own ``seed``, ``n_splits`` and
``n_boot``, and puts the tracked ``formula`` predictions (and the tracked ``logreg``) into the same
run as read-only methods. Because ``run_cv`` derives folds from ``(groups, labels, seed)`` and the
bootstrap draws from ``(groups, folds, seed, n_boot)`` alone, the new methods are scored on exactly
the tracked folds and resamples, and ``paired_vs_reference`` is the exact paired difference
``formula - method`` on those resamples.

Nothing is assumed about that alignment; it is checked first (``check_alignment``), and a failure
raises ``AlignmentError`` before anything is paired:

* one row per SMILES; the row, class and scaffold counts equal the tracked ``benchmark.json``;
* the scaffold k-fold rebuilt from the file has the tracked fold sizes, partitions the rows and
  puts no scaffold in two folds;
* every tracked method in the file reproduces its tracked ``estimate`` (the mean-over-folds AUCs
  and the pooled calibration metrics) on those folds, to the precision of the CSV (6 significant
  digits). A different partition changes these by far more;
* after the run, the tracked ``logreg`` (carried in as a second read-only method) reproduces its
  tracked paired interval against the formula, which only holds if the bootstrap resamples are the
  tracked ones too.

The tracked methods are NOT refitted: their out-of-fold predictions are read back as they were
written. Only the fingerprint methods are fitted here, on the training folds only.
"""

import csv
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import numpy as np

from molcompat.benchmark.cv import (
    METRICS,
    PAIRED_METRICS,
    BenchmarkResult,
    assert_no_scaffold_leakage,
    cv_estimate,
    run_cv,
)
from molcompat.benchmark.methods import FINGERPRINT_METHODS, Fitted, Kind, Method, build_methods
from molcompat.benchmark.pipeline import run_info
from molcompat.benchmark.report import write_results
from molcompat.benchmark.table import FeatureTable
from molcompat.data.splits import scaffold_kfold

#: Experiments whose tracked predictions the baselines are paired with (task -> directory).
SOURCE_EXPERIMENTS = ("step4_v3_benchmark", "step5_planner")
OUT_EXPERIMENT = "fingerprint_baselines"
REFERENCE = "formula"
#: Carried in read-only as a second method, to prove the pairing reproduces a tracked interval.
CHECK = "logreg"
#: How closely the CSV (6 significant digits) must reproduce a tracked estimate. The reference
#: is held to a tighter bound than the other methods: ties created by the rounding move a
#: PR-AUC of a score that is nearly constant (CNS-MPO4 on ClinTox) by about 1e-3.
REFERENCE_TOLERANCE = 1e-3
OTHER_TOLERANCE = 5e-3
PAIRED_TOLERANCE = 5e-3
SMOKE_ROWS = 80
SMOKE_FOLDS = 3
SMOKE_BOOT = 30


class AlignmentError(ValueError):
    """The tracked predictions and the rebuilt splits do not describe the same benchmark."""


# --- the tracked run -------------------------------------------------------------------------


@dataclass(frozen=True)
class TrackedRun:
    """One tracked ``<experiment>/<task>`` directory: its ``benchmark.json`` and the rows and
    out-of-fold predictions of its ``oof_predictions.csv``."""

    experiment: str
    task: str
    directory: Path
    benchmark: dict[str, Any]
    smiles: tuple[str, ...]
    groups: tuple[str, ...]
    y: np.ndarray
    rank: dict[str, np.ndarray] = field(default_factory=dict)
    prob: dict[str, np.ndarray] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.smiles)

    def limited(self, n: int) -> "TrackedRun":
        """The first ``n`` rows (smoke runs); no longer comparable with ``benchmark.json``."""
        return TrackedRun(
            self.experiment,
            self.task,
            self.directory,
            self.benchmark,
            self.smiles[:n],
            self.groups[:n],
            self.y[:n],
            {m: v[:n] for m, v in self.rank.items()},
            {m: v[:n] for m, v in self.prob.items()},
        )


def load_tracked(directory: str | Path) -> TrackedRun:
    """Read ``benchmark.json`` and ``oof_predictions.csv`` of one tracked run."""
    directory = Path(directory)
    try:
        benchmark = json.loads((directory / "benchmark.json").read_text())
    except (OSError, ValueError) as exc:
        raise AlignmentError(f"{directory / 'benchmark.json'}: {exc}") from exc
    path = directory / "oof_predictions.csv"
    try:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames or [])
            rows = list(reader)
    except (OSError, csv.Error) as exc:
        raise AlignmentError(f"{path}: {exc}") from exc
    missing = [c for c in ("smiles", "scaffold", "label") if c not in fields]
    if missing:
        raise AlignmentError(f"{path} has no {', '.join(missing)} column")
    smiles = tuple(r["smiles"] for r in rows)
    if len(set(smiles)) != len(smiles):
        raise AlignmentError(f"{path} has repeated SMILES: the baselines need one row per molecule")
    rank, prob = {}, {}
    for name in benchmark.get("methods", {}):
        if f"{name}:score" in fields and f"{name}:prob" in fields:
            rank[name] = np.array([float(r[f"{name}:score"]) for r in rows])
            prob[name] = np.array([float(r[f"{name}:prob"]) for r in rows])
    return TrackedRun(
        directory.parent.name,
        directory.name,
        directory,
        benchmark,
        smiles,
        tuple(r["scaffold"] for r in rows),
        np.array([float(r["label"]) for r in rows]),
        rank,
        prob,
    )


def discover_tracked(
    results: str | Path, experiments: Sequence[str] = SOURCE_EXPERIMENTS
) -> list[Path]:
    """The ``<results>/<experiment>/<task>`` directories that hold both files, tasks of the same
    name taken from the first experiment that has them (so a task is never run twice)."""
    root = Path(results)
    seen: set[str] = set()
    found: list[Path] = []
    for experiment in experiments:
        for path in sorted((root / experiment).glob("*/benchmark.json")):
            if path.parent.name in seen or not (path.parent / "oof_predictions.csv").is_file():
                continue
            seen.add(path.parent.name)
            found.append(path.parent)
    return found


# --- the alignment check ---------------------------------------------------------------------


def tracked_folds(tracked: TrackedRun) -> list[np.ndarray]:
    """The test folds ``run_cv`` builds for this task: ``scaffold_kfold`` of the tracked scaffold
    keys and labels with the tracked ``n_splits`` and ``seed``."""
    b = tracked.benchmark
    return scaffold_kfold(tracked.groups, int(b["n_splits"]), seed=int(b["seed"]), labels=tracked.y)


def check_alignment(tracked: TrackedRun) -> dict[str, Any]:
    """Prove that the rows of ``oof_predictions.csv`` and the folds rebuilt from them are the
    tracked benchmark's, or raise ``AlignmentError`` saying what differs. Returns what was
    checked (fold sizes and the largest estimate difference per method)."""
    b = tracked.benchmark
    n = len(tracked)
    counts = {
        "n_samples": (n, b.get("n_samples")),
        "n_compatible": (int(tracked.y.sum()), b.get("n_compatible")),
        "n_incompatible": (int(n - tracked.y.sum()), b.get("n_incompatible")),
        "n_scaffolds": (len(set(tracked.groups)), b.get("n_scaffolds")),
    }
    wrong = {k: v for k, v in counts.items() if v[1] is not None and v[0] != v[1]}
    if wrong:
        raise AlignmentError(
            f"{tracked.task}: the oof file and benchmark.json disagree (file, json): {wrong}"
        )
    folds = tracked_folds(tracked)
    assert_no_scaffold_leakage(tracked.groups, folds)
    sizes = [len(f) for f in folds]
    expected = [int(f["test"]) for f in b.get("fold_sizes", [])]
    if expected and sizes != expected:
        raise AlignmentError(
            f"{tracked.task}: rebuilt fold sizes {sizes} differ from the tracked {expected}"
        )
    deviations: dict[str, float] = {}
    for name, rank in tracked.rank.items():
        stored = b["methods"][name].get("estimate", {})
        if not stored:
            continue
        got = cv_estimate(tracked.y, rank, tracked.prob[name], folds)
        gap = max(
            (abs(got[m] - stored[m]) for m in METRICS if stored.get(m) is not None), default=0.0
        )
        deviations[name] = float(gap)
        limit = REFERENCE_TOLERANCE if name == REFERENCE else OTHER_TOLERANCE
        if not gap <= limit:
            raise AlignmentError(
                f"{tracked.task}: {name} recomputed on the rebuilt folds differs from its tracked "
                f"estimate by {gap:.4g} (limit {limit:g}): the folds are not the benchmark's"
            )
    if REFERENCE not in deviations:
        raise AlignmentError(f"{tracked.task}: no tracked {REFERENCE!r} predictions to pair with")
    return {
        "fold_sizes": sizes,
        "n_splits": len(folds),
        "seed": int(b["seed"]),
        "n_boot": int(b["n_boot"]),
        "max_abs_estimate_difference": deviations,
        "estimate_tolerance": {"reference": REFERENCE_TOLERANCE, "other": OTHER_TOLERANCE},
    }


def check_pairing(result: BenchmarkResult, tracked: TrackedRun) -> dict[str, Any] | None:
    """The tracked ``logreg`` paired against the formula by THIS run must reproduce the interval
    stored in the tracked ``benchmark.json``: the proof that the bootstrap resamples are the
    tracked ones. None when the tracked file has no such interval."""
    stored = tracked.benchmark.get("paired_vs_reference", {}).get(CHECK)
    if stored is None or CHECK not in result.paired:
        return None
    worst = 0.0
    for metric in PAIRED_METRICS:
        for key in ("diff", "low", "high"):
            gap = abs(result.paired[CHECK][metric][key] - stored[metric][key])
            worst = max(worst, float(gap))
    if not worst <= PAIRED_TOLERANCE:
        raise AlignmentError(
            f"{tracked.task}: the {CHECK} interval against {REFERENCE} differs from the tracked "
            f"one by {worst:.4g} (limit {PAIRED_TOLERANCE:g}): not the same bootstrap resamples"
        )
    return {"method": CHECK, "max_abs_difference": worst, "tolerance": PAIRED_TOLERANCE}


# --- the run ---------------------------------------------------------------------------------


def refuse_source_output(out_dir: str | Path, tracked: TrackedRun) -> None:
    """The baselines only READ the tracked Step 4 / Step 5 outputs: writing into the experiment
    directory they came from (or into the task directory itself) would overwrite them."""
    out = Path(out_dir).resolve()
    source = tracked.directory.resolve()
    if out == source or source.parent in (out, *out.parents) or out in source.parents:
        raise ValueError(
            f"{out_dir} is, or contains, the tracked {tracked.experiment}/{tracked.task} output "
            "that the baselines read: they only read it. Write to results/fingerprint_baselines/"
        )


@dataclass(frozen=True)
class TrackedPredictions(Method):
    """A method whose out-of-fold predictions were computed elsewhere (a tracked benchmark): it
    looks each molecule up by SMILES and refits nothing. ``run_cv`` therefore scores it on the
    same folds and resamples as the methods fitted here."""

    name: str
    values: Mapping[str, float]
    kind: ClassVar[Kind] = "probability"

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        values = self.values

        def predict(table: FeatureTable) -> np.ndarray:
            return np.array([values[s] for s in table.smiles], dtype=float)

        return Fitted(predict, {"source": "tracked oof_predictions.csv, not refitted"})


def _tracked_method(tracked: TrackedRun, name: str) -> TrackedPredictions:
    kind = tracked.benchmark["methods"][name].get("kind")
    if kind != "probability":
        raise AlignmentError(
            f"{tracked.task}: tracked {name!r} is a {kind!r} method; only probability methods "
            "are carried in unchanged (a score method would be recalibrated here)"
        )
    gap = float(np.max(np.abs(tracked.rank[name] - tracked.prob[name])))
    if gap > 1e-5:
        raise AlignmentError(f"{tracked.task}: tracked {name!r} score and prob columns differ")
    return TrackedPredictions(name, dict(zip(tracked.smiles, tracked.rank[name], strict=True)))


def feature_free_table(tracked: TrackedRun) -> FeatureTable:
    """The tracked molecules as a table with no feature columns: the fingerprint methods read
    only ``smiles``, ``y`` and ``groups``."""
    n = len(tracked)
    return FeatureTable(
        (), np.empty((n, 0)), tracked.y, tracked.groups, np.zeros(n), tracked.smiles
    )


@dataclass
class TaskOutcome:
    task: str
    paths: list[Path]
    result: BenchmarkResult
    alignment: dict[str, Any] | None
    pairing: dict[str, Any] | None


def run_task(
    tracked: TrackedRun,
    out_dir: str | Path,
    *,
    methods: Sequence[str] = FINGERPRINT_METHODS,
    n_jobs: int | None = 1,
    smoke: bool = False,
    caveat: str = "",
    description: str = "",
) -> TaskOutcome:
    """Run the fingerprint ``methods`` on one tracked task and write ``benchmark.json``,
    ``report.md``, ``summary.csv``, ``oof_predictions.csv`` and ``run.json`` to ``out_dir``.

    ``smoke`` keeps the first rows, 3 folds and a few bootstrap draws and skips the checks that
    compare with the tracked numbers (a subset cannot reproduce them): a plumbing check only."""
    refuse_source_output(out_dir, tracked)
    b = tracked.benchmark
    n_splits, seed, n_boot = int(b["n_splits"]), int(b["seed"]), int(b["n_boot"])
    alignment = pairing = None
    if smoke:
        tracked = tracked.limited(SMOKE_ROWS)
        n_splits, n_boot = SMOKE_FOLDS, SMOKE_BOOT
    else:
        alignment = check_alignment(tracked)
    carried = [REFERENCE] + ([CHECK] if CHECK in tracked.rank else [])
    method_list: list[Method] = [_tracked_method(tracked, name) for name in carried]
    method_list += build_methods(methods)
    table = feature_free_table(tracked)
    note = (
        f"{', '.join(carried)}: the tracked out-of-fold predictions of {tracked.experiment}, "
        "read back as written (not refitted); "
        f"{', '.join(methods)}: fitted here on the same {n_splits} scaffold folds (seed {seed}) "
        "and scored on the same resamples, so paired_vs_reference is the exact difference "
        f"{REFERENCE} minus the method"
    )
    result = run_cv(
        table,
        method_list,
        task=tracked.task,
        n_splits=n_splits,
        seed=seed,
        n_boot=n_boot,
        reference=REFERENCE,
        n_jobs=n_jobs,
        notes={"fingerprint_baselines": note, **({"SMOKE RUN": "not a result"} if smoke else {})},
    )
    if not smoke:
        pairing = check_pairing(result, tracked)
        if alignment is not None:
            result.notes["alignment"] = (
                f"checked before pairing: {len(tracked)} rows and the folds of "
                f"{tracked.experiment}/{tracked.task} rebuilt from oof_predictions.csv "
                f"(fold sizes {alignment['fold_sizes']}); every tracked method reproduces its "
                f"estimate to {max(alignment['max_abs_estimate_difference'].values()):.1e}; "
                + (
                    f"the tracked {CHECK} interval is reproduced to "
                    f"{pairing['max_abs_difference']:.1e}"
                    if pairing
                    else "no tracked paired interval to compare"
                )
            )
    paths = write_results(result, table, out_dir, caveat=caveat, description=description)
    run_json = Path(out_dir) / "run.json"
    run_json.write_text(
        json.dumps(
            run_info(
                task=tracked.task,
                source=f"{tracked.experiment}/{tracked.task}",
                methods=list(methods),
                tracked_methods=carried,
                n_splits=n_splits,
                seed=seed,
                n_boot=n_boot,
                n_jobs=n_jobs,
                smoke=smoke,
                alignment=alignment,
                pairing_check=pairing,
            ),
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    paths.append(run_json)
    return TaskOutcome(tracked.task, paths, result, alignment, pairing)


def _fmt(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def write_summary(out: str | Path, tasks: Sequence[str]) -> Path:
    """``summary.md``: the headline numbers of the fingerprint methods and their paired
    difference with the tracked formula, for every task written under ``out``."""
    out = Path(out)
    lines = [
        "# Fingerprint baselines: summary",
        "",
        "ECFP4 (Morgan radius 2, 2048 bits) baselines on the same molecules, scaffold folds and "
        "bootstrap resamples as the tracked Step 4 v3 / Step 5 runs. `formula` and `logreg` "
        "below are the tracked out-of-fold predictions, read back unchanged. A paired difference "
        "is `formula` minus the method: positive ROC-AUC means the formula ranks better; * marks "
        "a 95% scaffold-cluster bootstrap interval that excludes 0.",
    ]
    for task in tasks:
        path = out / task / "benchmark.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        lines += ["", f"## {task}", ""]
        lines.append(
            f"{data['n_samples']} molecules, {data['n_incompatible']} incompatible, "
            f"{data['n_splits']} folds, seed {data['seed']}, {data['n_boot']} resamples."
        )
        lines += [
            "",
            "| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | "
            "formula minus method: ROC-AUC |",
            "|---|---|---|---|---|",
        ]
        for name, m in data["methods"].items():
            cells = []
            for metric in ("roc_auc", "pr_auc", "pr_auc_neg"):
                value, (low, high) = m["estimate"][metric], m["estimate_ci"][metric]
                cells.append(f"{_fmt(value)} [{_fmt(low)}, {_fmt(high)}]")
            paired = data.get("paired_vs_reference", {}).get(name, {}).get("roc_auc")
            if paired is None:
                cells.append("reference" if name == data.get("reference") else "")
            else:
                star = " *" if paired["low"] > 0 or paired["high"] < 0 else ""
                cells.append(
                    f"{paired['diff']:+.3f} [{paired['low']:+.3f}, {paired['high']:+.3f}]{star}"
                )
            lines.append(f"| {name} | " + " | ".join(cells) + " |")
    path = out / "summary.md"
    path.write_text("\n".join(lines) + "\n")
    return path
