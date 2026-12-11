"""Tables from the tracked benchmark results: the master benchmark table, the ablation tables.

Everything here reads ``benchmark.json`` files (written by ``molcompat train``); it never
recomputes a metric. Output is Markdown and LaTeX (booktabs) from one structure, so the two
cannot disagree."""

import csv
import json
import math
import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

#: ``(key in benchmark.json, label, "max" | "min": which direction is better)``
METRICS = (
    ("roc_auc", "ROC-AUC", "max"),
    ("pr_auc", "PR-AUC (compatible)", "max"),
    ("pr_auc_neg", "PR-AUC (incompatible)", "max"),
    ("brier", "Brier", "min"),
    ("log_loss", "Log loss", "min"),
    ("ece", "ECE", "min"),
)
ABLATION_METRICS = ("roc_auc", "pr_auc_neg", "brier", "log_loss", "ece")
TASK_ORDER = ("clintox-tox", "clintox-approved", "approved-withdrawn", "neuro-drd2", "neuro-5ht2a")
TASK_LABELS = {
    "clintox-tox": "ClinTox (toxicity)",
    "clintox-approved": "ClinTox (FDA approval)",
    "approved-withdrawn": "Approved vs withdrawn",
    "neuro-drd2": "DRD2 binders",
    "neuro-5ht2a": "5-HT2A binders",
}
METHOD_ORDER = (
    "prevalence",
    "qed",
    "cns_mpo4",
    "formula",
    "formula-hard",
    "formula-baseline",
    "formula-no-physics",
    "formula-no-metabolites",
    "logreg",
    "gbm",
    "ecfp4-logreg",
    "tanimoto-nn",
    "symbolic",
)
METHOD_LABELS = {
    "prevalence": "Base rate",
    "qed": "QED",
    "cns_mpo4": "CNS MPO4",
    "formula": "Formula",
    "formula-hard": "Formula, hard veto",
    "formula-baseline": "Formula, baseline link",
    "formula-no-physics": "Formula without Physics",
    "formula-no-metabolites": "Formula without metabolites",
    "logreg": "Logistic regression",
    "gbm": "Gradient boosting",
    "ecfp4-logreg": "ECFP4 + logistic regression",
    "tanimoto-nn": "Nearest-active Tanimoto (ECFP4)",
    "symbolic": "Symbolic regression",
}
ABLATIONS = ("formula-no-physics", "formula-no-metabolites", "formula-baseline", "formula-hard")
VERSION_LABELS = {
    1: "v1: identity link, one setting",
    2: "v2: baseline link, log-loss grid",
    # default v3 run: anchored log-loss selection, no Platt calibration (that is the opt-in
    # ``--calibrate``; the tracked v3 folds record ``calibration: null``)
    3: "v3: identity link, anchored inner-CV grid, no calibration",
}
#: Experiments whose benchmark is on a hand-picked subset: never in the master table.
BIASED_EXPERIMENTS = ("step6_boltz2",)
#: ``scripts/run_fingerprint_baselines.py`` writes here: the two fingerprint methods fitted on the
#: tracked Step 4 / Step 5 splits, with the tracked formula read back as the paired reference.
#: Its runs never represent a task; their fingerprint rows are merged into the tables.
FINGERPRINT_EXPERIMENT = "fingerprint_baselines"
FINGERPRINT_METHODS = ("ecfp4-logreg", "tanimoto-nn")  # == benchmark.methods.FINGERPRINT_METHODS
#: What a fingerprint run must share with the run it is merged next to (else it is stale).
FINGERPRINT_SAME = ("n_samples", "n_compatible", "n_scaffolds", "n_splits", "seed", "n_boot")
FINGERPRINT_TOLERANCE = 1e-3  # the tracked formula's ROC-AUC, as re-read from the oof file
_STEP4 = re.compile(r"^step4(?:_v(\d+))?_benchmark$")


# --- reading the results -------------------------------------------------------------------


@dataclass(frozen=True)
class Run:
    """One task's ``benchmark.json`` from one experiment directory."""

    experiment: str
    task: str
    directory: Path
    data: dict[str, Any]

    @property
    def step4_version(self) -> int | None:
        match = _STEP4.match(self.experiment)
        return None if match is None else int(match.group(1) or 1)

    def estimate(self, method: str, metric: str) -> tuple[float, float, float] | None:
        """``(value, low, high)`` or None when the method or metric is not in this run."""
        entry = self.data.get("methods", {}).get(method)
        if not entry or metric not in entry.get("estimate", {}):
            return None
        low, high = entry.get("estimate_ci", {}).get(metric, (math.nan, math.nan))
        return float(entry["estimate"][metric]), float(low), float(high)

    @property
    def methods(self) -> list[str]:
        known = [m for m in METHOD_ORDER if m in self.data.get("methods", {})]
        return known + sorted(set(self.data.get("methods", {})) - set(known))


def discover(results: str | Path) -> tuple[list[Run], list[str]]:
    """Every ``<results>/<experiment>/<task>/benchmark.json``, and what could not be read."""
    root = Path(results)
    runs: list[Run] = []
    problems: list[str] = []
    for path in sorted(root.glob("*/*/benchmark.json")):
        experiment, task = path.parent.parent.name, path.parent.name
        if experiment.startswith(("_", "paper")):
            continue
        try:
            data = json.loads(path.read_text())
            if not isinstance(data, dict) or "methods" not in data:
                raise ValueError("no 'methods' entry")
        except (OSError, ValueError) as exc:
            problems.append(f"{path}: {exc}")
            continue
        runs.append(Run(experiment, task, path.parent, data))
    return runs, problems


def primary_runs(runs: Iterable[Run]) -> dict[str, Run]:
    """The run that represents each task: the newest Step 4 version for the three Step 4 tasks,
    the Step 5 pool for the neuro tasks. Subset benchmarks (Step 6) never represent a task."""
    chosen: dict[str, Run] = {}
    for run in runs:
        if run.experiment in BIASED_EXPERIMENTS or run.experiment == FINGERPRINT_EXPERIMENT:
            continue
        held = chosen.get(run.task)
        if held is None or _rank(run) > _rank(held):
            chosen[run.task] = run
    return chosen


def _rank(run: Run) -> tuple[int, int, str]:
    if run.step4_version is not None:
        return (2, run.step4_version, run.experiment)
    return (1, 1 if run.experiment == "step5_planner" else 0, run.experiment)


def fingerprint_runs(
    runs: Iterable[Run], chosen: dict[str, Run]
) -> tuple[dict[str, Run], list[str]]:
    """The ``fingerprint_baselines`` run of each task that may be merged next to its chosen run,
    and why the others may not. A fingerprint run is built on the tracked predictions of one
    Step 4 / Step 5 run; if that run was repeated since (other molecules, folds, seed or
    resamples, or a formula that no longer scores what the baselines were paired with), the
    paired differences describe something else, so the run is reported and left out."""
    found: dict[str, Run] = {}
    problems: list[str] = []
    for run in runs:
        if run.experiment != FINGERPRINT_EXPERIMENT:
            continue
        main = chosen.get(run.task)
        path = run.directory / "benchmark.json"
        if main is None:
            problems.append(f"{path}: no Step 4 / Step 5 run of {run.task} to put it next to")
            continue
        differ = [k for k in FINGERPRINT_SAME if run.data.get(k) != main.data.get(k)]
        a, b = run.estimate("formula", "roc_auc"), main.estimate("formula", "roc_auc")
        if run.data.get("reference") != "formula" or a is None or b is None:
            differ.append("the formula reference")
        elif abs(a[0] - b[0]) > FINGERPRINT_TOLERANCE:
            differ.append("the formula's ROC-AUC")
        if differ:
            problems.append(
                f"{path}: not built on the tracked {main.experiment}/{run.task} run "
                f"({', '.join(differ)} differ); left out. Re-run "
                "`python scripts/kaggle_run.py --stage baselines`"
            )
            continue
        found[run.task] = run
    return found, problems


def _sources(run: Run, fingerprint: Run | None) -> dict[str, Run]:
    """``{method: the run that holds its estimates}``: the chosen run's methods, plus the
    fingerprint methods of the task's fingerprint run (its copies of the tracked formula and
    logreg are never used: the chosen run's own, unrounded, estimates stand)."""
    sources = {method: run for method in run.methods}
    if fingerprint is not None:
        for method in fingerprint.methods:
            if method in FINGERPRINT_METHODS and method not in sources:
                sources[method] = fingerprint
    return sources


def _in_order(methods: Iterable[str]) -> list[str]:
    present = set(methods)
    known = [m for m in METHOD_ORDER if m in present]
    return known + sorted(present - set(known))


def ordered_tasks(tasks: Iterable[str]) -> list[str]:
    known = [t for t in TASK_ORDER if t in set(tasks)]
    return known + sorted(set(tasks) - set(known))


# --- cells and tables ----------------------------------------------------------------------

_TEX = {
    "\\": r"\textbackslash{}",
    "&": r"\&",
    "%": r"\%",
    "$": r"\$",
    "#": r"\#",
    "_": r"\_",
    "{": r"\{",
    "}": r"\}",
    "~": r"\textasciitilde{}",
    "^": r"\textasciicircum{}",
    "Δ": r"$\Delta$",
    "≥": r"$\geq$",
}


def tex_escape(text: str) -> str:
    return "".join(_TEX.get(ch, ch) for ch in text)


@dataclass(frozen=True)
class Cell:
    """One table cell: Markdown text and its LaTeX counterpart."""

    md: str
    tex: str

    @classmethod
    def text(cls, text: str) -> "Cell":
        return cls(text, tex_escape(text))

    @classmethod
    def number(
        cls, value: float, low: float | None = None, high: float | None = None, bold: bool = False
    ) -> "Cell":
        if not math.isfinite(value):
            return cls("n/a", "n/a")
        main = f"{value:.3f}"
        md, tex = (f"**{main}**", rf"\textbf{{{main}}}") if bold else (main, main)
        if low is not None and high is not None and math.isfinite(low) and math.isfinite(high):
            md += f" [{low:.3f}, {high:.3f}]"
            tex += rf" {{\scriptsize [{low:.3f}, {high:.3f}]}}"
        return cls(md, tex)


EMPTY = Cell("", "")


@dataclass
class Table:
    """A table in both output formats. ``rules`` are row indexes after which a rule is drawn."""

    name: str
    title: str
    header: list[str]
    rows: list[list[Cell]]
    notes: list[str] = field(default_factory=list)
    rules: set[int] = field(default_factory=set)

    def markdown(self) -> str:
        lines = [f"### {self.title}", ""]
        if self.rows:
            lines.append("| " + " | ".join(self.header) + " |")
            lines.append("|" + "|".join(["---"] * len(self.header)) + "|")
            lines += ["| " + " | ".join(c.md for c in row) + " |" for row in self.rows]
        lines += ["", *[f"- {note}" for note in self.notes]]
        return "\n".join(lines) + "\n"

    def latex(self) -> str:
        n = len(self.header)
        text_columns = sum(1 for i in range(n) if all(not _numeric(r[i]) for r in self.rows))
        align = "l" * text_columns + "r" * (n - text_columns)
        lines = [
            r"\begin{table}[tbp]",
            r"\centering",
            r"\small",
            rf"\caption{{{tex_escape(self.title)}. {tex_escape(' '.join(self.notes))}}}",
            rf"\label{{tab:{self.name}}}",
            rf"\begin{{tabular}}{{{align}}}",
            r"\toprule",
            " & ".join(tex_escape(h) for h in self.header) + r" \\",
            r"\midrule",
        ]
        for i, row in enumerate(self.rows):
            lines.append(" & ".join(c.tex for c in row) + r" \\")
            if i in self.rules and i != len(self.rows) - 1:
                lines.append(r"\midrule")
        lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
        return "\n".join(lines) + "\n"


def _numeric(cell: Cell) -> bool:
    return bool(re.match(r"^(\*\*)?[-+]?\d", cell.md)) or cell.md == "n/a"


# --- the master benchmark table ------------------------------------------------------------


def _best(values: dict[str, float], direction: str) -> set[str]:
    finite = {k: v for k, v in values.items() if math.isfinite(v)}
    if not finite:
        return set()
    target = max(finite.values()) if direction == "max" else min(finite.values())
    return {k for k, v in finite.items() if round(v, 3) == round(target, 3)}


def master_table(chosen: dict[str, Run], fingerprints: dict[str, Run] | None = None) -> Table:
    """Every method on every task: the estimate with its 95% scaffold-cluster bootstrap interval.
    ``fingerprints`` (see ``fingerprint_runs``) adds the two ECFP4 baselines to the tasks that
    have them."""
    header = ["Task", "Method", *[label for _, label, _ in METRICS]]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    merged = False
    for task in ordered_tasks(chosen):
        run = chosen[task]
        sources = _sources(run, (fingerprints or {}).get(task))
        merged = merged or any(src is not run for src in sources.values())
        best = {
            key: _best(
                {m: (src.estimate(m, key) or (math.nan,))[0] for m, src in sources.items()},
                direction,
            )
            for key, _, direction in METRICS
        }
        for i, method in enumerate(_in_order(sources)):
            cells = [Cell.text(TASK_LABELS.get(task, task) if i == 0 else ""), label_cell(method)]
            for key, _, _ in METRICS:
                est = sources[method].estimate(method, key)
                cells.append(
                    Cell.number(*est, bold=method in best[key]) if est else Cell("n/a", "n/a")
                )
            rows.append(cells)
        rules.add(len(rows) - 1)
    return Table(
        "master_benchmark",
        "Benchmark of every method on every task",
        header,
        rows,
        [
            "Ranking metrics (ROC-AUC, both PR-AUCs) are the mean over scaffold folds; Brier, log "
            "loss and ECE are pooled over the out-of-fold predictions. Brackets: 95% "
            "scaffold-cluster bootstrap interval.",
            "Bold marks the best point estimate per task and metric (higher is better for the "
            "AUCs, lower for Brier, log loss and ECE). It is not a significance claim: compare "
            "methods through the paired intervals in the ablation table and in each task's "
            "report.",
            "Labels are proxies (trial toxicity, approval, withdrawal, ChEMBL binder cut-offs), so "
            "a good score is not evidence that a molecule is compatible with a target.",
            *FINGERPRINT_MASTER_NOTES * merged,
        ],
        rules,
    )


FINGERPRINT_MASTER_NOTES = (
    "The two ECFP4 rows (Morgan radius 2, 2048 bits) read only the SMILES and were fitted on the "
    "same molecules, scaffold folds and bootstrap resamples as the other rows "
    "(`results/fingerprint_baselines/`); the nearest-active Tanimoto row scores a molecule by its "
    "highest similarity to the training molecules of the compatible class, and its Brier, log "
    "loss and ECE use a Platt calibration fitted on the training fold.",
)


def label_cell(method: str) -> Cell:
    return Cell.text(METHOD_LABELS.get(method, method))


def tasks_table(chosen: dict[str, Run]) -> Table:
    rows = []
    for task in ordered_tasks(chosen):
        run = chosen[task]
        d = run.data
        version = run.step4_version
        rows.append(
            [
                Cell.text(TASK_LABELS.get(task, task)),
                Cell.text(str(d.get("n_samples", "?"))),
                Cell.text(str(d.get("n_incompatible", "?"))),
                Cell.text(str(d.get("n_scaffolds", "?"))),
                Cell.text(f"{d.get('n_splits', '?')} / seed {d.get('seed', '?')}"),
                Cell.text(run.experiment + (f" (v{version})" if version else "")),
            ]
        )
    return Table(
        "tasks",
        "Tasks and the run each table row comes from",
        ["Task", "Molecules", "Incompatible", "Scaffolds", "Folds", "Source run"],
        rows,
        ["Source runs are directories under results/."],
    )


def master_csv(
    chosen: dict[str, Run], path: Path, fingerprints: dict[str, Run] | None = None
) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["task", "experiment", "method", "metric", "estimate", "ci_low", "ci_high"])
        for task in ordered_tasks(chosen):
            sources = _sources(chosen[task], (fingerprints or {}).get(task))
            for method in _in_order(sources):
                for key, _, _ in METRICS:
                    est = sources[method].estimate(method, key)
                    if est:
                        writer.writerow(
                            [
                                task,
                                sources[method].experiment,
                                method,
                                key,
                                *[f"{v:.6g}" for v in est],
                            ]
                        )
    return path


# --- Boltz-2 signal (Step 6) ----------------------------------------------------------------

SIGNAL_FILE = "boltz2_signal.csv"
SIGNAL_COLUMNS = (
    "feature",
    "direction",
    "directional_roc_auc_all",
    "directional_roc_auc_controls",
    "n_pos_controls",
    "n_neg_controls",
    "roc_auc_all",
    "roc_auc_controls",
)


def _float(text: str | None) -> float:
    try:
        return float(text) if text not in (None, "") else math.nan
    except ValueError:
        return math.nan


def boltz_signal_table(results: str | Path) -> tuple[Table | None, list[str]]:
    """How well each Boltz-2 feature ranks binders on the Step 6 subsets, from every tracked
    ``<experiment>/<task>/boltz2_signal.csv``: the DIRECTIONAL ROC-AUC (a lower-is-better feature
    such as ``affinity_pred_value`` is negated, so above 0.5 always means signal) on all subset
    rows and on the random controls, the controls' class counts, and the plain ROC-AUC of the
    stored value. ``(None, problems)`` when there is no file; a file written before the directional
    columns is a problem (``--refresh-reports`` rewrites it), not a silent skip."""
    problems: list[str] = []
    files = [
        path
        for path in sorted(Path(results).glob(f"*/*/{SIGNAL_FILE}"))
        if not path.parent.parent.name.startswith(("_", "paper"))
    ]
    order = ordered_tasks([path.parent.name for path in files])  # the paper's task order
    files.sort(key=lambda path: (order.index(path.parent.name), path.parent.parent.name))
    header = [
        "Task",
        "Boltz-2 feature",
        "Better when",
        "Directional ROC-AUC, all subset",
        "Directional ROC-AUC, controls",
        "Controls (binders / non-binders)",
        "Plain ROC-AUC, all / controls",
    ]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    several = len({path.parent.parent.name for path in files}) > 1
    for path in files:
        try:
            with path.open(newline="") as handle:
                reader = csv.DictReader(handle)
                body = list(reader)
                missing = [c for c in SIGNAL_COLUMNS if c not in (reader.fieldnames or [])]
        except (OSError, csv.Error) as exc:
            problems.append(f"{path}: {exc}")
            continue
        if missing:
            problems.append(
                f"{path}: no {', '.join(missing)} column (written before the directional "
                "ROC-AUC; `scripts/run_step6_boltz2_kaggle.py --refresh-reports` rewrites it)"
            )
            continue
        task, experiment = path.parent.name, path.parent.parent.name
        label = TASK_LABELS.get(task, task) + (f" ({experiment})" if several else "")
        for row in body:
            plain = [_float(row["roc_auc_all"]), _float(row["roc_auc_controls"])]
            rows.append(
                [
                    Cell.text(label),
                    Cell.text(row["feature"].removeprefix("biology.boltz2_")),
                    Cell.text({"up": "higher", "down": "lower"}.get(row["direction"], "n/a")),
                    Cell.number(_float(row["directional_roc_auc_all"])),
                    Cell.number(_float(row["directional_roc_auc_controls"])),
                    Cell.text(f"{row['n_pos_controls']} / {row['n_neg_controls']}"),
                    Cell.text(" / ".join("n/a" if math.isnan(v) else f"{v:.3f}" for v in plain)),
                ]
            )
        if body:
            rules.add(len(rows) - 1)
    if not rows:
        return None, problems
    return (
        Table(
            "boltz2_signal",
            "Boltz-2 features against the binder label on the Step 6 subsets",
            header,
            rows,
            [
                "Directional ROC-AUC orients each feature so that its expected direction ranks "
                "binders first: affinity_pred_value is lower-is-better and is negated (its plain "
                "ROC-AUC is 1 minus the directional one, so a plain value far below 0.5 is a "
                "strong signal, not a weak one); the other features are used as stored. 0.5 is no "
                "signal.",
                "The subset is the top of the cheap Pareto ranking plus random controls, a BIASED "
                "sample; the controls (random, chosen without labels or Boltz-2 scores) are the "
                "unbiased rows. Each target has only a handful of non-binders among its controls "
                "(counts shown), so the control ROC-AUCs are imprecise: no significance claim.",
                "iptm and ligand_iptm carry identical values in these runs.",
            ],
            rules,
        ),
        problems,
    )


# --- ablations -----------------------------------------------------------------------------


def step4_versions(runs: Iterable[Run]) -> dict[str, dict[int, Run]]:
    """``{task: {version: run}}`` over the Step 4 experiments."""
    out: dict[str, dict[int, Run]] = {}
    for run in runs:
        if run.step4_version is not None:
            out.setdefault(run.task, {})[run.step4_version] = run
    return out


def version_table(runs: Sequence[Run]) -> Table | None:
    """The formula of every Step 4 version side by side (separate runs on the same scaffold
    folds: their intervals are not paired)."""
    versions = step4_versions(runs)
    if not versions:
        return None
    header = [
        "Task",
        "Formula version",
        *[lab for key, lab, _ in METRICS if key in ABLATION_METRICS],
    ]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    for task in ordered_tasks(versions):
        by_version = versions[task]
        best = {
            key: _best(
                {
                    str(v): (r.estimate("formula", key) or (math.nan,))[0]
                    for v, r in by_version.items()
                },
                direction,
            )
            for key, _, direction in METRICS
            if key in ABLATION_METRICS
        }
        for i, (version, run) in enumerate(sorted(by_version.items())):
            cells = [
                Cell.text(TASK_LABELS.get(task, task) if i == 0 else ""),
                Cell.text(VERSION_LABELS.get(version, f"v{version}")),
            ]
            for key in ABLATION_METRICS:
                est = run.estimate("formula", key)
                cells.append(
                    Cell.number(*est, bold=str(version) in best[key]) if est else Cell("n/a", "n/a")
                )
            rows.append(cells)
        rules.add(len(rows) - 1)
    return Table(
        "ablation_versions",
        "The formula across Step 4 versions",
        header,
        rows,
        [
            "Each version is a separate run on the same scaffold folds, so these intervals are not "
            "paired and a difference between versions is supported only when the intervals are "
            "clearly apart.",
            "v1 to v2 changed the probability link and the hyperparameter selection together and "
            "added the metabolite features, so that step does not isolate any one of them; the "
            "feature-group ablations below do.",
        ],
        rules,
    )


def paired_cell(entry: dict[str, float], flip: bool = True) -> Cell:
    """``method - reference`` with its paired interval; ``*`` when the interval excludes 0.
    ``benchmark.json`` stores reference minus method, so the sign is flipped here."""
    sign = -1.0 if flip else 1.0
    diff = sign * entry["diff"] + 0.0  # + 0.0: no "-0.000" for an exact zero
    low, high = sorted((sign * entry["low"] + 0.0, sign * entry["high"] + 0.0))
    if not all(math.isfinite(v) for v in (diff, low, high)):
        return Cell("n/a", "n/a")
    star = " *" if low > 0 or high < 0 else ""
    return Cell(
        f"{diff:+.3f} [{low:+.3f}, {high:+.3f}]{star}",
        rf"{diff:+.3f} {{\scriptsize [{low:+.3f}, {high:+.3f}]}}{star.replace('*', '$^*$')}",
    )


def ablation_table(runs: Sequence[Run]) -> Table | None:
    """Switching one thing off inside the newest Step 4 run, judged by paired differences."""
    versions = step4_versions(runs)
    header = ["Task", "Variant", "ROC-AUC", "Δ ROC-AUC", "Δ PR-AUC (incompatible)", "Δ Log loss"]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    for task in ordered_tasks(versions):
        run = versions[task][max(versions[task])]
        if run.data.get("reference") != "formula":
            continue
        paired = run.data.get("paired_vs_reference", {})
        first = True
        for method in ABLATIONS:
            if method not in paired:
                continue
            est = run.estimate(method, "roc_auc")
            rows.append(
                [
                    Cell.text(TASK_LABELS.get(task, task) if first else ""),
                    label_cell(method),
                    Cell.number(*est) if est else Cell("n/a", "n/a"),
                    *[
                        paired_cell(paired[method][m])
                        for m in ("roc_auc", "pr_auc_neg", "log_loss")
                    ],
                ]
            )
            first = False
        if not first:
            rules.add(len(rows) - 1)
    notes = [
        "Each variant is the formula with one thing changed, fitted on the same folds as the full "
        "formula, so the differences are paired (variant minus full formula, 95% scaffold-cluster "
        "bootstrap interval). * marks an interval that excludes 0.",
        "A negative ROC-AUC difference means the full formula ranks better, i.e. what was removed "
        "helped; for log loss a positive difference means the same.",
    ]
    if not rows:
        notes.insert(
            0,
            "No ablation variant has been run yet: add formula-no-physics and "
            "formula-no-metabolites (and formula-baseline) to the Step 4 --methods.",
        )
        return Table("ablation_groups", "Feature-group and link ablations", header, [], notes)
    return Table("ablation_groups", "Feature-group and link ablations", header, rows, notes, rules)


# --- the formula against the baselines -------------------------------------------------------

#: The methods the formula is compared with in the paired table (in this order).
PAIRED_BASELINES = ("qed", "cns_mpo4", "logreg", "gbm")
#: ``(key in paired_vs_reference, column header)``; every entry is the formula minus the method.
PAIRED_METRICS = (
    ("roc_auc", "Δ ROC-AUC"),
    ("pr_auc", "Δ PR-AUC (compatible)"),
    ("pr_auc_neg", "Δ PR-AUC (incompatible)"),
    ("log_loss", "Δ Log loss"),
)


def baseline_paired_table(
    chosen: dict[str, Run], fingerprints: dict[str, Run] | None = None
) -> Table | None:
    """The formula minus each baseline (QED, CNS MPO4, logistic regression, gradient boosting) on
    every task, with the paired 95% scaffold-cluster bootstrap interval stored in
    ``benchmark.json`` (``paired_vs_reference``; the reference is the formula, so a stored
    difference is already ``formula - method`` and is NOT sign-flipped here, unlike the ablation
    table, which reports ``variant - formula``). ``fingerprints`` (see ``fingerprint_runs``) adds
    the two ECFP4 baselines, whose differences come from the fingerprint run (same folds and
    resamples, the tracked formula read back). ``None`` when no run has such a comparison."""
    header = ["Task", "Baseline", *[label for _, label in PAIRED_METRICS]]
    rows: list[list[Cell]] = []
    rules: set[int] = set()
    merged = False
    for task in ordered_tasks(chosen):
        run = chosen[task]
        if run.data.get("reference") != "formula":
            continue
        paired = dict(run.data.get("paired_vs_reference", {}))
        fingerprint = (fingerprints or {}).get(task)
        if fingerprint is not None:
            extra = fingerprint.data.get("paired_vs_reference", {})
            paired.update({m: extra[m] for m in FINGERPRINT_METHODS if m in extra})
            merged = True
        first = True
        for method in (*PAIRED_BASELINES, *FINGERPRINT_METHODS):
            if method not in paired:
                continue
            cells = []
            for key, _ in PAIRED_METRICS:
                entry = paired[method].get(key)
                complete = isinstance(entry, dict) and all(
                    k in entry for k in ("diff", "low", "high")
                )
                cells.append(paired_cell(entry, flip=False) if complete else Cell("n/a", "n/a"))
            rows.append(
                [
                    Cell.text(TASK_LABELS.get(task, task) if first else ""),
                    label_cell(method),
                    *cells,
                ]
            )
            first = False
        if not first:
            rules.add(len(rows) - 1)
    if not rows:
        return None
    return Table(
        "paired_baselines",
        "The formula against the baselines: paired differences",
        header,
        rows,
        [
            "Each cell is the formula minus the baseline, from the same scaffold-cluster bootstrap "
            "resamples (95% interval, paired). * marks an interval that excludes 0.",
            "Read the sign by metric: for the three AUCs a positive value means the formula "
            "ranks better, for log loss a negative value does. QED and CNS MPO4 are fixed scores; "
            "logistic regression and gradient boosting are fitted on the same feature table as "
            "the formula.",
            "The intervals resample scaffolds of the out-of-fold predictions (the models are not "
            "refitted per resample), so they reflect test-set sampling only, from one 5-fold "
            "partition per task. No correction for multiple comparisons is applied across tasks, "
            "baselines and metrics: a lone * is suggestive, not confirmed.",
            "The labels are proxies (see the master table), so a difference is a difference in "
            "ranking those labels, not in compatibility.",
            *FINGERPRINT_PAIRED_NOTES * merged,
        ],
        rules,
    )


FINGERPRINT_PAIRED_NOTES = (
    "The two ECFP4 rows come from `results/fingerprint_baselines/`: fitted on the SMILES only, "
    "on the same molecules and scaffold folds, and paired with the tracked formula's "
    "out-of-fold predictions (read back, not refitted) over the same bootstrap resamples. "
    "Scaffold-grouped folds keep each Murcko scaffold on one side of a split but not close "
    "analogues with another scaffold, which can favour similarity-based methods.",
)
