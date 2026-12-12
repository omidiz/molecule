"""Build the publication artifacts from the tracked ``results/``.

``build_paper(results, out)`` reads every ``<experiment>/<task>/benchmark.json`` and
``planner.json`` that the Kaggle runs pushed, and writes under ``out`` (default
``results/paper/``):

* ``master_benchmark.{md,tex,csv}``: every method on every task with 95% scaffold-cluster
  bootstrap intervals; ``tasks.{md,tex}`` says which run each row comes from;
* ``ablation_versions.{md,tex}``: the formula across Step 4 versions; ``ablation_groups.{md,tex}``:
  paired ablations (no Physics, no metabolites, baseline link, hard veto);
* ``paired_baselines.{md,tex}``: the formula minus QED, CNS MPO4, logistic regression and gradient
  boosting with the paired intervals stored in each ``benchmark.json``;
* once ``scripts/kaggle_run.py --stage baselines`` has written ``results/fingerprint_baselines/``,
  the master and paired tables also carry the two ECFP4 baselines (``ecfp4-logreg``,
  ``tanimoto-nn``) of every task whose fingerprint run matches the chosen Step 4 / Step 5 run; a
  stale run is reported under "Unreadable inputs" and left out, and without the directory
  everything else is built as before;
* ``boltz2_signal.{md,tex}``: the Boltz-2 features against the binder label on the Step 6 subsets
  (directional and plain ROC-AUC); ``boltz2_intervals.{md,tex}``: the same with stratified
  bootstrap intervals and the paired affinity-minus-ipTM difference (see ``boltz_intervals``);
* ``fig_planner_efficiency_<experiment>.{svg,pdf}``: Pareto recall and hypervolume ratio against
  the fraction of the pool evaluated by the expensive tier;
* ``fig_pareto2d_<experiment>_<task>.{svg,pdf}`` and ``fig_pareto3d_...{svg,pdf,png}``: the Pareto
  front with the top candidates highlighted, and ``top_candidates_<experiment>_<task>.{md,csv}``;
* ``index.md``: what was built from which runs, and the caveats that belong with every figure.

Nothing is re-run and nothing is invented: a table or figure whose input is missing is skipped
and listed in ``index.md`` with the reason. The one computation is the seeded bootstrap of
``boltz2_intervals`` over the tracked per-molecule ``boltz2_features.csv``."""

import csv
import json
from dataclasses import dataclass, field
from pathlib import Path

from molcompat.reporting import boltz_intervals, figures, tables

PLANNER_NOTE = (
    "Replay over precomputed scores of a formula fitted on the pool's own labels (in-sample): it "
    "shows how fast the planner recovers the Pareto front for a given amount of expensive "
    "evaluation, not that the scores predict activity."
)
CAVEATS = {
    "fingerprint_baselines": (
        "ECFP4 baselines (Morgan radius 2, 2048 bits): fitted on the SMILES only, on the same "
        "molecules and 5 scaffold folds as the Step 4 / Step 5 run, and paired with the tracked "
        "formula's out-of-fold predictions (read back, not refitted) over the same bootstrap "
        "resamples. The neuro pool is the 1000-molecule Step 5 sample.",
        "`tanimoto-nn` scores a molecule by its highest ECFP4 Tanimoto similarity to the "
        "training-fold molecules of the compatible class (label 1; the majority class on the "
        "ClinTox and approved-vs-withdrawn tasks, where it is weak by construction); the AUCs use "
        "the raw similarity and its Brier, log loss and ECE use a Platt calibration fitted on "
        "the training fold.",
        "Scaffold-grouped folds keep each Murcko scaffold on one side of a split but not close "
        "analogues with another scaffold, which can favour similarity-based methods.",
    ),
    "step5_planner": (
        "Step 5 pools: one target per task, so the ESM-2 Biology objective is the same for every "
        "molecule and carries no ranking information; Boltz-2 (Step 6) is what varies per "
        "molecule.",
    ),
    "step6_boltz2": (
        "Step 6 subsets: the top of the cheap Pareto ranking plus random controls, so a BIASED "
        "sample, with Boltz-2 run on that subset only. Benchmark numbers on it are not estimates "
        "for the pool and are left out of the master table.",
        "Boltz-2 `affinity_pred_value` is lower-is-better, so its PLAIN ROC-AUC against the "
        "binder label is below 0.5 when it works; `results/step6_boltz2/summary.md` reports the "
        "directional ROC-AUC (1 minus the plain one for that feature) next to it, with the class "
        "counts: the controls hold only a handful of non-binders, so those values are imprecise.",
        "`boltz2_intervals` puts stratified-bootstrap intervals on those values: they resample "
        "molecules, not scaffolds, and the controls hold 4-8 non-binders, so they are rough "
        "guides. Boltz-2's affinity head was trained on public affinity data that include ChEMBL "
        "and BindingDB (unpublished filtered record list; Passaro et al., 2025), so overlap of "
        "these ChEMBL-derived molecules with its training data cannot be ruled out and the "
        "signal is not evidence of zero-shot generalization.",
        "The 3-D Pareto figures start each axis at the 5th percentile of the candidates (every "
        "front member is always inside the box); the caption on each figure counts the dominated "
        "candidates left outside it.",
    ),
}


@dataclass
class PaperReport:
    """What a build wrote, and what it left out (``skipped``: item -> reason)."""

    out: Path
    written: list[Path] = field(default_factory=list)
    skipped: dict[str, str] = field(default_factory=dict)
    problems: list[str] = field(default_factory=list)
    fingerprints: list[str] = field(default_factory=list)  # tasks whose ECFP4 rows were merged

    def to_dict(self) -> dict:
        return {
            "out": str(self.out),
            "written": [str(p) for p in self.written],
            "skipped": self.skipped,
            "problems": self.problems,
            "fingerprints": self.fingerprints,
        }


def _write(report: PaperReport, path: Path, text: str) -> Path:
    path.write_text(text)
    report.written.append(path)
    return path


def _table(report: PaperReport, out: Path, table: tables.Table | None, why: str) -> None:
    if table is None:
        report.skipped[why.split(":")[0]] = why
        return
    _write(report, out / f"{table.name}.md", table.markdown())
    if table.rows:  # an empty table has nothing to typeset
        _write(report, out / f"{table.name}.tex", table.latex())
    else:
        report.skipped[table.name] = "no rows yet: " + table.notes[0]


def build_tables(runs: list[tables.Run], out: Path, report: PaperReport) -> dict[str, tables.Run]:
    chosen = tables.primary_runs(runs)
    if not chosen:
        report.skipped["master_benchmark"] = "no benchmark.json found under results/"
        return chosen
    fingerprints, fingerprint_problems = tables.fingerprint_runs(runs, chosen)
    report.problems.extend(fingerprint_problems)
    if not fingerprints and not fingerprint_problems:
        report.skipped["fingerprint_baselines"] = (
            "no results/fingerprint_baselines/ yet (python scripts/kaggle_run.py --stage baselines)"
        )
    _table(report, out, tables.master_table(chosen, fingerprints), "master_benchmark")
    _table(report, out, tables.tasks_table(chosen), "tasks")
    report.written.append(tables.master_csv(chosen, out / "master_benchmark.csv", fingerprints))
    _table(
        report,
        out,
        tables.version_table(runs),
        "ablation_versions: no Step 4 results (step4_benchmark, step4_v2_benchmark, ...)",
    )
    _table(
        report,
        out,
        tables.ablation_table(runs),
        "ablation_groups: no Step 4 results",
    )
    _table(
        report,
        out,
        tables.baseline_paired_table(chosen, fingerprints),
        "paired_baselines: no benchmark.json with paired differences against the formula",
    )
    report.fingerprints = sorted(fingerprints)
    return chosen


def _planner_dirs(results: Path) -> dict[str, list[Path]]:
    found: dict[str, list[Path]] = {}
    for path in sorted(results.glob("*/*/planner.json")):
        experiment = path.parent.parent.name
        if experiment.startswith(("_", "paper")):
            continue
        found.setdefault(experiment, []).append(path.parent)
    return found


def build_figures(
    results: Path, out: Path, report: PaperReport, top: int, dpi: int
) -> dict[str, list[str]]:
    """Returns ``{experiment: [caveat, ...]}`` for the index."""
    caveats: dict[str, list[str]] = {}
    for experiment, directories in _planner_dirs(results).items():
        runs = []
        for directory in directories:
            try:
                runs.append(figures.load_planner(directory / "planner.json", directory.name))
            except (ValueError, OSError, KeyError) as exc:
                report.problems.append(f"{directory / 'planner.json'}: {exc}")
        if not runs:
            continue
        order = tables.ordered_tasks([run.label for run in runs])
        runs.sort(key=lambda r: order.index(r.label))
        notes = list(CAVEATS.get(experiment, ()))
        for run in runs:
            constant = run.data.get("constant_objectives") or []
            if constant:
                notes.append(f"{run.label}: constant objective(s) {', '.join(constant)}.")
        caveats[experiment] = notes
        written = figures.planner_figure(
            runs,
            out / f"fig_planner_efficiency_{experiment}",
            f"Planner efficiency ({experiment})",
            PLANNER_NOTE,
            dpi,
        )
        report.written.extend(written)
        for directory in directories:
            _pareto(results, out, report, experiment, directory, top, dpi)
    return caveats


def _pareto(
    results: Path,
    out: Path,
    report: PaperReport,
    experiment: str,
    directory: Path,
    top: int,
    dpi: int,
) -> None:
    task = directory.name
    key = f"pareto/{experiment}/{task}"
    objectives = json.loads((directory / "planner.json").read_text()).get("objectives", [])
    cands = figures.load_candidates(directory, objectives)
    if cands is None:
        report.skipped[key] = "no pareto_front.csv / objectives.csv"
        return
    title = f"Pareto front: {task} ({experiment})"
    stem = f"{experiment}_{task}"
    two = figures.pareto_figure_2d(cands, out / f"fig_pareto2d_{stem}", title, top, dpi)
    if two:
        report.written.extend(two)
    else:
        report.skipped[key + "/2d"] = "fewer than two objectives vary"
    three = figures.pareto_figure_3d(cands, out / f"fig_pareto3d_{stem}", title, top, dpi)
    if three:
        report.written.extend(three)
    else:
        varying = [cands.names[j] for j in cands.varying]
        report.skipped[key + "/3d"] = (
            f"needs three varying objectives, found {len(varying)} ({', '.join(varying) or 'none'})"
        )
    _top_table(report, out, stem, cands, top)


def code_span(text: object) -> str:
    """``text`` as a Markdown code span that is safe inside a table cell. A SMILES such as
    ``[C@H]`` or ``[N+]`` is otherwise read as a link reference or emphasis by GitHub and other
    renderers; inside a code span it is shown verbatim. A pipe would end the cell, so it is
    escaped (GitHub unescapes ``\\|`` in a table code span), and a backtick in the text needs a
    longer fence."""
    body = str(text).replace("|", "\\|")
    fence = "`"
    while fence in body:
        fence += "`"
    pad = " " if body.startswith("`") or body.endswith("`") else ""
    return f"{fence}{pad}{body}{pad}{fence}"


def _top_table(
    report: PaperReport, out: Path, stem: str, cands: figures.Candidates, top: int
) -> None:
    best = cands.top(top)
    if not best:
        return
    extra = list(cands.extra)
    header = ["rank", "smiles", "label", *cands.names, *extra]
    rows = [
        [
            rank,
            cands.smiles[i],
            cands.labels[i],
            *[f"{cands.values[i, j]:.3f}" for j in range(len(cands.names))],
            *[cands.extra[k][i] for k in extra],
        ]
        for rank, i in enumerate(best, start=1)
    ]
    path = out / f"top_candidates_{stem}.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    report.written.append(path)
    shown = [
        [code_span(c) if name == "smiles" else c for name, c in zip(header, row, strict=True)]
        for row in rows
    ]
    lines = [
        f"### Top {len(best)} Pareto-front candidates: {stem}",
        "",
        "| " + " | ".join(header) + " |",
        "|" + "|".join(["---"] * len(header)) + "|",
        *["| " + " | ".join(str(c) for c in row) + " |" for row in shown],
        "",
        "- Ranked by the equal-weight mean of the objectives that vary, among front members: a "
        "presentation order, not a validated ranking.",
        "- label 1 = the dataset's compatible class (for the neuro tasks, a binder at the working "
        "pChEMBL cut-off).",
    ]
    _write(report, out / f"top_candidates_{stem}.md", "\n".join(lines) + "\n")


def write_index(
    report: PaperReport, chosen: dict[str, tables.Run], caveats: dict[str, list[str]]
) -> Path:
    lines = [
        "# Publication artifacts",
        "",
        "Built by `scripts/build_paper_artifacts.py` from the tracked `results/`; nothing here is "
        "re-run or invented, and a missing input skips its table or figure (listed below). The one "
        "computation is the seeded bootstrap behind `boltz2_intervals`, over the tracked "
        "per-molecule `boltz2_features.csv`.",
        "",
        "## Sources",
        "",
    ]
    for task in tables.ordered_tasks(chosen):
        run = chosen[task]
        lines.append(f"- {task}: `results/{run.experiment}/{task}/benchmark.json`")
    for task in report.fingerprints:
        lines.append(
            f"- {task} (ECFP4 baselines): "
            f"`results/{tables.FINGERPRINT_EXPERIMENT}/{task}/benchmark.json`"
        )
    lines += ["", "## Caveats that go with the figures", "", f"- {PLANNER_NOTE}"]
    caveats = dict(caveats)
    if report.fingerprints:
        caveats[tables.FINGERPRINT_EXPERIMENT] = list(CAVEATS[tables.FINGERPRINT_EXPERIMENT])
    for notes in (caveats[name] for name in sorted(caveats)):
        lines += [f"- {n}" for n in notes]
    lines += ["", "## Files", ""]
    lines += [f"- `{p.name}`" for p in sorted(report.written) if p.name != "index.md"]
    if report.skipped:
        lines += ["", "## Skipped", ""]
        lines += [f"- {key}: {why}" for key, why in sorted(report.skipped.items())]
    if report.problems:
        lines += ["", "## Unreadable inputs", ""]
        lines += [f"- {p}" for p in report.problems]
    return _write(report, report.out / "index.md", "\n".join(lines) + "\n")


def build_paper(
    results: str | Path,
    out: str | Path | None = None,
    *,
    top: int = 8,
    dpi: int = 300,
    make_figures: bool = True,
) -> PaperReport:
    """Write the tables (and figures) for the tracked results under ``results``."""
    results = Path(results)
    out = Path(out) if out is not None else results / "paper"
    if top < 1:
        raise ValueError("top must be at least 1")
    if not results.is_dir():
        raise FileNotFoundError(f"no results directory at {results}")
    out.mkdir(parents=True, exist_ok=True)
    report = PaperReport(out)
    runs, report.problems = tables.discover(results)
    chosen = build_tables(runs, out, report)
    signal, signal_problems = tables.boltz_signal_table(results)
    report.problems.extend(signal_problems)
    _table(report, out, signal, "boltz2_signal: no Step 6 boltz2_signal.csv found")
    intervals, interval_problems = boltz_intervals.interval_table(results)
    report.problems.extend(interval_problems)
    _table(report, out, intervals, "boltz2_intervals: no Step 6 boltz2_features.csv found")
    caveats: dict[str, list[str]] = {}
    if make_figures:
        caveats = build_figures(results, out, report, top, dpi)
    else:
        report.skipped["figures"] = "switched off (--no-figures)"
    write_index(report, chosen, caveats)
    return report
