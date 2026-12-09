"""Turn a ``BenchmarkResult`` into JSON, CSV and a plain-text/markdown report.

Everything written here is small (a few KB to a few hundred KB) so that results can be committed
and read from GitHub. NaN is written as ``null`` in JSON and as an empty cell in CSV.
"""

import csv
import json
import math
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np

from molcompat.benchmark.cv import (
    METRICS,
    PAIRED_METRICS,
    BenchmarkResult,
    MethodResult,
)
from molcompat.benchmark.table import FeatureTable
from molcompat.formula.model import CompatibilityFormula

LABELS = {
    "roc_auc": "ROC-AUC",
    "pr_auc": "PR-AUC (compatible)",
    "pr_auc_neg": "PR-AUC (incompatible)",
    "brier": "Brier",
    "log_loss": "log loss",
    "ece": "ECE",
}


def jsonable(value: Any) -> Any:
    """Recursively convert numpy types / tuples / NaN into plain JSON values."""
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return jsonable(value.tolist())
    if isinstance(value, np.generic):
        return jsonable(value.item())
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    return value


def _method_dict(result: MethodResult) -> dict[str, Any]:
    return {
        "kind": result.kind,
        "estimate": result.estimate,
        "estimate_ci": {m: list(ci) for m, ci in result.estimate_ci.items()},
        "per_fold": result.fold_summary(),
        "fold_metrics": result.fold_metrics,
        "fold_info": result.fold_info,
        "fold_unscored_rows": result.fold_unscored,
        "reliability": result.reliability,
    }


def result_to_dict(result: BenchmarkResult) -> dict[str, Any]:
    return jsonable(
        {
            "task": result.task,
            "n_samples": result.n_samples,
            "n_compatible": result.n_positive,
            "n_incompatible": result.n_negative,
            "n_scaffolds": result.n_scaffolds,
            "n_splits": result.n_splits,
            "seed": result.seed,
            "n_boot": result.n_boot,
            "reference": result.reference,
            "fold_sizes": result.fold_sizes,
            "methods": {name: _method_dict(m) for name, m in result.methods.items()},
            "paired_vs_reference": result.paired,
            "notes": result.notes,
        }
    )


def _num(value: float | None, digits: int = 3) -> str:
    return "n/a" if value is None or not math.isfinite(value) else f"{value:.{digits}f}"


def _with_ci(value: float, ci: tuple[float, float]) -> str:
    return f"{_num(value)} [{_num(ci[0])}, {_num(ci[1])}]"


def _table(header: list[str], rows: list[list[str]]) -> list[str]:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return lines


def format_report(result: BenchmarkResult, *, caveat: str = "", description: str = "") -> str:
    """A markdown report: cross-validated metrics with intervals, fold spread, paired differences,
    calibration of the reference method, and what to be careful about."""
    p = result.n_positive / result.n_samples
    lines = [f"# Benchmark: {result.task}", ""]
    if description:
        lines += [description, ""]
    lines += [
        f"{result.n_samples} molecules in {result.n_scaffolds} Murcko scaffold groups; "
        f"{result.n_positive} compatible (label 1), {result.n_negative} incompatible (label 0). "
        f"{result.n_splits}-fold nested scaffold cross-validation, seed {result.seed}; "
        f"{result.n_boot} scaffold-cluster bootstrap resamples. No scaffold is in two folds, and "
        "hyperparameters are chosen only inside each training fold.",
        "",
        f"Chance levels: ROC-AUC 0.5; PR-AUC (compatible) {p:.3f}; "
        f"PR-AUC (incompatible) {1 - p:.3f}.",
        "",
    ]
    if caveat:
        lines += [f"**Caveat:** {caveat}.", ""]

    lines += ["## Cross-validated metrics, 95% scaffold-cluster bootstrap interval", ""]
    header = ["method"] + [LABELS[m] for m in METRICS]
    rows = [
        [name] + [_with_ci(r.estimate[m], r.estimate_ci[m]) for m in METRICS]
        for name, r in result.methods.items()
    ]
    lines += _table(header, rows)
    lines += [
        "",
        "Ranking metrics (the three AUCs) are the mean over folds; Brier, log loss and ECE are "
        "pooled over all out-of-fold predictions. Score-type methods (QED, CNS-MPO4, symbolic) "
        "are Platt-recalibrated on their training fold for Brier, log loss and ECE; the ranking "
        "metrics use the raw score.",
        "",
        "## Per-fold mean ± standard deviation",
        "",
    ]
    rows = []
    for name, r in result.methods.items():
        summary = r.fold_summary()
        rows.append(
            [name] + [f"{_num(summary[m]['mean'])} ± {_num(summary[m]['std'])}" for m in METRICS]
        )
    lines += _table(header, rows)

    if result.reference is not None and result.paired:
        lines += [
            "",
            f"## Paired differences: {result.reference} minus the method (95% interval)",
            "",
        ]
        lines += [
            "A difference is only supported when its interval excludes 0 (marked *). "
            "For log loss, negative means the reference is better.",
            "",
        ]
        header = ["method"] + [f"Δ {LABELS[m]}" for m in PAIRED_METRICS]
        rows = []
        for name, by_metric in result.paired.items():
            cells = []
            for metric in PAIRED_METRICS:
                d = by_metric[metric]
                excludes_zero = (
                    math.isfinite(d["low"])
                    and math.isfinite(d["high"])
                    and (d["low"] > 0 or d["high"] < 0)
                )
                cells.append(
                    f"{d['diff']:+.3f} [{_num(d['low'])}, {_num(d['high'])}]"
                    + (" *" if excludes_zero else "")
                )
            rows.append([name] + cells)
        lines += _table(header, rows)

    if result.reference is not None:
        ref = result.methods[result.reference]
        lines += ["", f"## Calibration of {result.reference} (pooled out-of-fold)", ""]
        rows = [
            [str(i + 1), str(b["n"]), _num(b["mean_pred"]), _num(b["frac_pos"])]
            for i, b in enumerate(ref.reliability)
        ]
        lines += _table(
            ["bin (equal count, low to high)", "n", "mean predicted", "observed rate"], rows
        )

    unscored = {n: sum(r.fold_unscored) for n, r in result.methods.items() if sum(r.fold_unscored)}
    if unscored:
        lines += [
            "",
            f"Rows a method could not score (filled with its training median): {unscored}",
        ]
    lines += [
        "",
        "## Reading these numbers",
        "",
        "- Compare methods through the paired intervals, not by eye: scaffold-grouped benchmarks "
        "with a few dozen negatives have wide uncertainty, and the per-fold standard deviations "
        "above are the real spread between train/test splits.",
        "- These labels are proxies (see the caveat); a good score here is not evidence that a "
        "candidate is compatible with a target.",
    ]
    for key, value in result.notes.items():
        lines.append(f"- {key}: {value}")
    return "\n".join(lines) + "\n"


def write_results(
    result: BenchmarkResult,
    table: FeatureTable,
    out_dir: str | Path,
    *,
    caveat: str = "",
    description: str = "",
) -> list[Path]:
    """Write ``benchmark.json``, ``report.md``, ``summary.csv`` and ``oof_predictions.csv``."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = []

    path = out / "benchmark.json"
    path.write_text(
        json.dumps(result_to_dict(result), indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    paths.append(path)

    path = out / "report.md"
    path.write_text(format_report(result, caveat=caveat, description=description))
    paths.append(path)

    path = out / "summary.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["method", "kind", "metric", "estimate", "ci_low", "ci_high", "fold_mean", "fold_std"]
        )
        for name, r in result.methods.items():
            summary = r.fold_summary()
            for metric in METRICS:
                low, high = r.estimate_ci[metric]
                row = [name, r.kind, metric, r.estimate[metric], low, high]
                row += [summary[metric]["mean"], summary[metric]["std"]]
                writer.writerow(
                    ["" if isinstance(v, float) and not math.isfinite(v) else v for v in row]
                )
    paths.append(path)

    path = out / "oof_predictions.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        columns = ["smiles", "scaffold", "label"]
        for name in result.methods:
            columns += [f"{name}:score", f"{name}:prob"]
        writer.writerow(columns)
        for i in range(len(table)):
            row = [table.smiles[i] if table.smiles else "", table.groups[i], int(table.y[i])]
            for r in result.methods.values():
                row += [f"{r.rank[i]:.6g}", f"{r.prob[i]:.6g}"]
            writer.writerow(row)
    paths.append(path)
    return paths


def format_formula(formula: CompatibilityFormula, columns: Mapping[str, Any] | None = None) -> str:
    """The fitted formula in words: layer and feature weights, desirability parameters, gate.

    With ``columns`` (the training features) each feature also gets its effect: how much it moves
    the score (see ``CompatibilityFormula.feature_effects``), which the raw weight does not tell.
    """
    from molcompat.formula.desirability import Gaussian, Sigmoid

    weights = formula.normalized_weights()
    effects = None if columns is None else formula.feature_effects(columns)
    lines = ["## Final formula (fitted on all rows; in-sample, not a performance estimate)", ""]
    gate = formula.gate
    lines.append(
        f"Veto gate: {gate.mode}"
        + (f", penalty {gate.penalty:.3f} per vetoing layer" if gate.mode == "soft" else "")
        + ". Total = weighted geometric mean of the layers that have features for a molecule, "
        "times the gate factor."
    )
    if formula.baseline_log_odds is not None:
        odds = math.exp(formula.baseline_log_odds)
        if formula.link_slope == 1.0:
            link = f"r*total / (1 + r*total) with baseline odds r = {odds:.3g}"
        else:
            link = (
                f"sigmoid(a + k*log(total)) with a = {formula.baseline_log_odds:.3g} and the "
                f"calibrated slope k = {formula.link_slope:.3g}"
            )
        lines += [
            "",
            f"Probability of compatible = {link} (a molecule whose total is 1 has probability "
            f"{odds / (1 + odds):.3f}).",
        ]
    else:
        lines += ["", "Probability of compatible = total (identity link: no baseline odds)."]
    lines.append("")
    rows = []
    for layer in formula.layers:
        for term in layer.features:
            key = layer.key(term)
            d = term.desirability
            if isinstance(d, Sigmoid):
                shape = f"sigmoid(midpoint {d.midpoint:.3g}, slope {d.slope:+.3g})"
            elif isinstance(d, Gaussian):
                shape = f"gaussian(center {d.center:.3g}, width {d.width:.3g})"
            else:
                shape = type(d).__name__
            row = [
                key,
                f"{weights['layers'][layer.name]:.2f}",
                f"{weights['features'][key]:.2f}",
            ]
            if effects is not None:
                row.append(f"{effects[key]:.3f}")
            rows.append([*row, shape])
    header = ["feature", "layer weight", "weight in layer"]
    if effects is not None:
        header.append("effect")
    lines += _table([*header, "desirability"], rows)
    if effects is not None:
        lines += [
            "",
            "effect = standard deviation of the feature's contribution to log(total) over the "
            "training rows; near 0 means the feature does not move the score, whatever its weight.",
        ]
    return "\n".join(lines) + "\n"


def format_evaluation(evaluation: dict[str, Any], task: str = "") -> str:
    """A markdown summary of ``pipeline.evaluate`` output."""
    n, k = evaluation["n_samples"], evaluation["n_compatible"]
    lines = [f"# Evaluation{f': {task}' if task else ''}", ""]
    lines.append(
        f"{n} molecules in {evaluation['n_scaffolds']} scaffold groups; {k} compatible, "
        f"{n - k} incompatible. Intervals are 95% scaffold-cluster bootstrap."
    )
    if evaluation["in_sample"]:
        lines += [
            "",
            f"**IN-SAMPLE:** {evaluation['n_in_training_set']} of these molecules were in the "
            "formula's training set, so its numbers are optimistic. Evaluate on molecules the "
            "formula never saw (or use the cross-validated results of `molcompat train`).",
        ]
    if evaluation["formula_unscored_rows"]:
        lines += [
            "",
            f"{evaluation['formula_unscored_rows']} rows had none of the formula's features "
            "and were given the base rate.",
        ]
    lines.append("")
    header = ["method"] + [LABELS[m] for m in METRICS]
    rows = []
    for name, metrics in evaluation["metrics"].items():
        cells = []
        for m in METRICS:
            d = metrics[m]
            cells.append(f"{_num(d['value'])} [{_num(d['low'])}, {_num(d['high'])}]")
        rows.append([name, *cells])
    lines += _table(header, rows)
    lines += [
        "",
        "QED and CNS-MPO4 are recalibrated with Platt scaling fitted on these same rows "
        "(two parameters) for Brier, log loss and ECE.",
    ]
    return "\n".join(lines) + "\n"
