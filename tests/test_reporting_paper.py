"""Publication tables and figures (`molcompat.reporting`, `scripts/build_paper_artifacts.py`).

The inputs are hand-made `benchmark.json` / `planner.json` files in the layout the Kaggle runs
write (so every number asserted here is one the test put in), plus one smoke test on the real
tracked `results/` to prove the readers match the real files."""

import csv
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("matplotlib")

from molcompat.reporting import build_paper
from molcompat.reporting import figures as figs
from molcompat.reporting import tables as tbl

ROOT = Path(__file__).resolve().parents[1]
METRICS = ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "log_loss", "ece")


def estimates(auc, loss=0.3, spread=0.05):
    est = {
        "roc_auc": auc,
        "pr_auc": 0.9,
        "pr_auc_neg": 0.1 + auc / 10,
        "brier": 0.07,
        "log_loss": loss,
        "ece": 0.02,
    }
    return est, {k: [v - spread, v + spread] for k, v in est.items()}


def benchmark(task, aucs, *, paired=None, losses=None, n=1000):
    methods = {}
    for name, auc in aucs.items():
        est, ci = estimates(auc, (losses or {}).get(name, 0.3))
        methods[name] = {"estimate": est, "estimate_ci": ci, "kind": "probability"}
    return {
        "task": task,
        "n_samples": n,
        "n_incompatible": n // 10,
        "n_scaffolds": 300,
        "n_splits": 5,
        "seed": 0,
        "methods": methods,
        "reference": "formula",
        "paired_vs_reference": paired or {},
    }


def paired(roc, neg, loss):
    """``benchmark.json`` holds REFERENCE minus method, each as {diff, low, high}."""
    return {
        "roc_auc": dict(zip(("diff", "low", "high"), roc, strict=True)),
        "pr_auc": {"diff": 0.0, "low": -0.1, "high": 0.1},
        "pr_auc_neg": dict(zip(("diff", "low", "high"), neg, strict=True)),
        "log_loss": dict(zip(("diff", "low", "high"), loss, strict=True)),
    }


def put(results, experiment, task, data):
    directory = results / experiment / task
    directory.mkdir(parents=True)
    (directory / "benchmark.json").write_text(json.dumps(data))
    return directory


def curve(base, gain, n_candidates=200, points=(0.1, 0.2, 0.4)):
    return [
        {
            "n_evaluated": int(f * n_candidates),
            "pareto_recall_mean": min(1.0, base + gain * f),
            "pareto_recall_sd": 0.0,
            "pareto_precision_mean": 1.0,
            "hypervolume_ratio_mean": min(1.0, base + 0.2 + gain * f),
        }
        for f in points
    ]


def planner(objectives, constant=()):
    return {
        "n_candidates": 200,
        "objectives": list(objectives),
        "constant_objectives": list(constant),
        "curves": {
            "planner:pareto": curve(0.3, 1.5),
            "planner:random": curve(0.1, 0.8),
            "baseline:cheap_only": curve(0.2, 0.3),
        },
    }


def write_front(directory, names, rows, name="pareto_front.csv", extra=()):
    with (directory / name).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "label", *names, *extra])
        writer.writerows(rows)


@pytest.fixture
def results(tmp_path):
    root = tmp_path / "results"
    # v1 ranks best, v2 regressed, v3 recovered: the version table must show all three
    for experiment, auc in (("step4_benchmark", 0.62), ("step4_v2_benchmark", 0.56)):
        put(
            root, experiment, "clintox-tox", benchmark("clintox-tox", {"formula": auc, "qed": 0.55})
        )
    ablated = paired(
        roc=(0.02, -0.01, 0.05),  # reference minus method: the full formula is better by 0.02
        neg=(-0.03, -0.06, -0.01),
        loss=(0.0, -0.01, 0.01),
    )
    v3 = benchmark(
        "clintox-tox",
        {
            "formula": 0.64,
            "qed": 0.55,
            "logreg": 0.69,
            "formula-no-physics": 0.62,
            "formula-no-metabolites": 0.63,
        },
        paired={"formula-no-physics": ablated, "formula-no-metabolites": ablated},
    )
    put(root, "step4_v3_benchmark", "clintox-tox", v3)
    # a Step 5 pool and a Step 6 subset of the same task: only the pool is in the master table
    pool = put(root, "step5_planner", "neuro-drd2", benchmark("neuro-drd2", {"formula": 0.7}))
    (pool / "planner.json").write_text(
        json.dumps(planner(["chemistry", "physics", "biology"], constant=["biology"]))
    )
    write_front(
        pool,
        ["chemistry", "physics", "biology"],
        [["CCO", 1, 0.9, 0.4, 0.5], ["CCN", 1, 0.6, 0.8, 0.5], ["CCC", 0, 0.5, 0.3, 0.5]],
    )
    subset = put(
        root, "step6_boltz2", "neuro-drd2", benchmark("neuro-drd2", {"formula": 0.95}, n=120)
    )
    (subset / "planner.json").write_text(json.dumps(planner(["chemistry", "physics", "biology"])))
    rows = [
        ["CCO", 1, "top", 0.9, 0.4, 0.2, 3.1, 1],
        ["CCN", 1, "top", 0.6, 0.8, 0.5, 2.5, 1],
        ["CCC", 0, "control", 0.5, 0.3, 0.1, 1.0, 0],
        ["CCCC", 0, "control", 0.4, 0.2, 0.05, 0.5, 0],
        ["CCCl", 1, "control", 0.45, 0.5, 0.9, 2.0, 1],
    ]
    with (subset / "objectives.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["smiles", "label", "role", "chemistry", "physics", "biology", "cns_mpo4", "on_front"]
        )
        writer.writerows(rows)
    write_signal(subset)
    return root


# --- tables --------------------------------------------------------------------------------


SIGNAL_HEADER = [
    "feature",
    "direction",
    "n_all",
    "n_pos_all",
    "n_neg_all",
    "roc_auc_all",
    "directional_roc_auc_all",
    "n_controls",
    "n_pos_controls",
    "n_neg_controls",
    "roc_auc_controls",
    "directional_roc_auc_controls",
]


def write_signal(directory, header=SIGNAL_HEADER, rows=None):
    """A Step 6 ``boltz2_signal.csv``: the affinity value (lower is better: plain 0.145, so
    directional 0.855) and ipTM (higher is better)."""
    rows = rows or [
        ["biology.boltz2_affinity_pred_value", "down", 119, 102, 17, 0.1448, 0.8552, 30, 22, 8]
        + [0.125, 0.875],
        ["biology.boltz2_iptm", "up", 119, 102, 17, 0.4591, 0.4591, 30, 22, 8, 0.5909, 0.5909],
    ]
    with (Path(directory) / "boltz2_signal.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def test_the_master_table_lists_every_method_with_intervals_and_bolds_the_best(results):
    runs, problems = tbl.discover(results)
    assert problems == [] and len(runs) == 5  # v1, v2, v3, the Step 5 pool, the Step 6 subset
    chosen = tbl.primary_runs(runs)
    assert chosen["clintox-tox"].experiment == "step4_v3_benchmark"  # the newest Step 4 version
    assert chosen["neuro-drd2"].experiment == "step5_planner"  # the pool, never the subset
    md = tbl.master_table(chosen).markdown()
    assert "| ClinTox (toxicity) | Base rate" not in md  # no prevalence in this fixture
    assert "| ClinTox (toxicity) | QED | 0.550 [0.500, 0.600]" in md
    assert "| **0.690** [0.640, 0.740] |" in md  # logreg has the best ROC-AUC on this task
    assert "| 0.640 [0.590, 0.690] |" in md  # formula: not bold, it is not the best
    assert "DRD2 binders" in md and "0.950 [0.900, 1.000]" not in md  # the Step 6 subset is absent
    assert "not a significance claim" in md


def test_the_tex_table_is_well_formed_and_escapes_text(results):
    runs, _ = tbl.discover(results)
    table = tbl.master_table(tbl.primary_runs(runs))
    tex = table.latex()
    assert tex.count(r"\begin{tabular}") == tex.count(r"\end{tabular}") == 1
    assert r"\toprule" in tex and r"\bottomrule" in tex and r"\label{tab:master_benchmark}" in tex
    assert r"\textbf{0.690} {\scriptsize [0.640, 0.740]}" in tex
    body = tex.split(r"\midrule", 1)[1]
    for line in body.splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line
    assert "_" not in tex.replace(r"\_", "").replace("master_benchmark", "")  # all escaped
    assert tbl.tex_escape("a_b & 50% #1 $x$") == r"a\_b \& 50\% \#1 \$x\$"
    assert tbl.tex_escape("Δ") == r"$\Delta$"


def test_the_version_table_shows_each_step4_version_and_says_they_are_not_paired(results):
    runs, _ = tbl.discover(results)
    table = tbl.version_table(runs)
    versions = [row[1].md for row in table.rows]
    assert versions == [tbl.VERSION_LABELS[1], tbl.VERSION_LABELS[2], tbl.VERSION_LABELS[3]]
    assert table.rows[0][2].md == "0.620 [0.570, 0.670]"
    assert table.rows[2][2].md.startswith("**0.640**")  # v3 is best here
    assert any("not paired" in note for note in table.notes)
    assert tbl.version_table([]) is None


def test_the_ablation_table_flips_the_paired_sign_and_flags_supported_differences(results):
    runs, _ = tbl.discover(results)
    table = tbl.ablation_table(runs)
    names = [row[1].md for row in table.rows]
    assert names == ["Formula without Physics", "Formula without metabolites"]
    roc, neg, loss = (table.rows[0][i].md for i in (3, 4, 5))
    # stored: reference - method = +0.02 [-0.01, 0.05]; shown: variant - formula
    assert roc == "-0.020 [-0.050, +0.010]"  # interval spans 0: no star
    assert neg == "+0.030 [+0.010, +0.060] *"  # interval excludes 0: starred
    assert loss == "+0.000 [-0.010, +0.010]"  # an exact zero is not shown as -0.000
    assert "variant minus full formula" in " ".join(table.notes)
    assert "$^*$" in table.latex()


def test_an_ablation_table_without_variants_says_what_to_run(tmp_path):
    root = tmp_path / "results"
    put(root, "step4_benchmark", "clintox-tox", benchmark("clintox-tox", {"formula": 0.6}))
    table = tbl.ablation_table(tbl.discover(root)[0])
    assert table.rows == [] and "formula-no-physics" in table.notes[0]
    assert "| Task" not in table.markdown()  # no empty grid


def test_unreadable_benchmarks_are_reported_not_fatal(tmp_path):
    root = tmp_path / "results"
    put(root, "step4_benchmark", "clintox-tox", benchmark("clintox-tox", {"formula": 0.6}))
    bad = root / "step4_v2_benchmark" / "clintox-tox"
    bad.mkdir(parents=True)
    (bad / "benchmark.json").write_text("{not json")
    runs, problems = tbl.discover(root)
    assert len(runs) == 1 and len(problems) == 1 and "step4_v2_benchmark" in problems[0]


def test_missing_methods_or_metrics_become_na_not_errors(tmp_path):
    root = tmp_path / "results"
    data = benchmark("clintox-tox", {"formula": 0.6, "qed": 0.5})
    del data["methods"]["qed"]["estimate"]["ece"]
    put(root, "step4_benchmark", "clintox-tox", data)
    md = tbl.master_table(tbl.primary_runs(tbl.discover(root)[0])).markdown()
    assert "n/a" in md and "| QED |" in md
    assert tbl.Cell.number(math.nan).md == "n/a"


# --- figures -------------------------------------------------------------------------------


def candidates(tmp_path, constant_biology=False):
    names = ["chemistry", "physics", "biology"]
    rows = [
        ["a", 1, 0.9, 0.2, 0.5 if constant_biology else 0.1],
        ["b", 1, 0.6, 0.7, 0.5 if constant_biology else 0.8],
        ["c", 0, 0.5, 0.3, 0.5 if constant_biology else 0.2],  # dominated by b
        ["d", 0, 0.1, 0.1, 0.5 if constant_biology else 0.05],  # dominated
    ]
    write_front(tmp_path, names, rows, name="objectives.csv")
    return figs.load_candidates(tmp_path, names)


def test_candidates_know_their_front_their_varying_objectives_and_their_top(tmp_path):
    c = candidates(tmp_path)
    assert c.smiles == ["a", "b", "c", "d"] and c.all_rows and c.varying == [0, 1, 2]
    assert c.on_front.tolist() == [True, True, False, False]
    assert c.top(1) == [1]  # the equal-weight mean of b is the highest of the front members
    (tmp_path / "flat").mkdir()
    flat = candidates(tmp_path / "flat", constant_biology=True)
    assert flat.varying == [0, 1]  # a constant objective carries no information


def test_a_front_only_file_is_marked_as_such_and_unscorable_rows_stay_off_the_front(tmp_path):
    write_front(tmp_path, ["chemistry", "physics"], [["a", 1, 0.9, ""], ["b", 0, 0.5, 0.5]])
    c = figs.load_candidates(tmp_path, ["chemistry", "physics"])
    assert c.all_rows is False and c.on_front.tolist() == [False, True]
    assert figs.load_candidates(tmp_path / "missing", ["chemistry"]) is None


def test_figures_are_written_as_vector_files_and_are_deterministic(tmp_path):
    c = candidates(tmp_path)
    out = tmp_path / "figs"
    out.mkdir()
    two = figs.pareto_figure_2d(c, out / "p2", "Pareto", top=2, dpi=72)
    three = figs.pareto_figure_3d(c, out / "p3", "Pareto", top=2, dpi=72)
    assert [p.suffix for p in two] == [".svg", ".pdf"]
    assert [p.suffix for p in three] == [".svg", ".pdf", ".png"]
    assert all(p.stat().st_size > 1000 for p in (*two, *three))
    assert two[0].read_text().lstrip().startswith("<?xml")
    first = two[0].read_bytes()
    figs.pareto_figure_2d(c, out / "p2", "Pareto", top=2, dpi=72)
    assert two[0].read_bytes() == first  # no timestamps or random ids: rebuilds are stable


def test_the_3d_view_needs_three_varying_objectives(tmp_path):
    flat = candidates(tmp_path, constant_biology=True)
    assert figs.pareto_figure_3d(flat, tmp_path / "p3", "t", top=2) == []
    assert not list(tmp_path.glob("p3*"))
    assert len(figs.pareto_figure_2d(flat, tmp_path / "p2", "t", top=2, dpi=72)) == 2


def test_the_planner_figure_draws_every_method_and_carries_its_caveat(tmp_path):
    runs = [
        figs.PlannerRun("neuro-drd2", planner(["chemistry", "physics"])),
        figs.PlannerRun("neuro-5ht2a", planner(["chemistry", "physics"])),
    ]
    paths = figs.planner_figure(runs, tmp_path / "eff", "Planner", "in-sample replay", dpi=72)
    svg = paths[0].read_text()
    assert [p.suffix for p in paths] == [".svg", ".pdf"]
    assert svg.count("<svg") == 1 and "viewBox" in svg


def test_a_planner_file_without_curves_is_refused(tmp_path):
    (tmp_path / "planner.json").write_text(json.dumps({"n_candidates": 3}))
    with pytest.raises(ValueError, match="curves"):
        figs.load_planner(tmp_path / "planner.json", "x")


# --- the whole build -----------------------------------------------------------------------


def test_build_writes_tables_figures_top_candidates_and_an_index(results, tmp_path):
    out = tmp_path / "paper"
    report = build_paper(results, out, top=2, dpi=72)
    names = {p.name for p in report.written}
    assert {
        "master_benchmark.md",
        "master_benchmark.tex",
        "master_benchmark.csv",
        "tasks.md",
        "ablation_versions.tex",
        "ablation_groups.md",
        "fig_planner_efficiency_step5_planner.svg",
        "fig_planner_efficiency_step6_boltz2.pdf",
        "fig_pareto2d_step5_planner_neuro-drd2.svg",
        "fig_pareto2d_step6_boltz2_neuro-drd2.pdf",
        "fig_pareto3d_step6_boltz2_neuro-drd2.png",
        "top_candidates_step6_boltz2_neuro-drd2.csv",
        "top_candidates_step6_boltz2_neuro-drd2.md",
        "index.md",
    } <= names
    # Step 5 has a constant Biology objective: no 3-D view, and the index says why
    assert "fig_pareto3d_step5_planner_neuro-drd2.svg" not in names
    assert "needs three varying objectives" in report.skipped["pareto/step5_planner/neuro-drd2/3d"]
    index = (out / "index.md").read_text()
    assert "BIASED" in index and "in-sample" in index and "constant objective(s) biology" in index
    assert "results/step4_v3_benchmark/clintox-tox/benchmark.json" in index
    assert "PLAIN ROC-AUC" in index and "directional ROC-AUC" in index
    assert "5th percentile of the candidates" in index
    rows = list(csv.DictReader((out / "top_candidates_step6_boltz2_neuro-drd2.csv").open()))
    # the front is CCO, CCN, CCCl (CCC and CCCC are dominated); the equal-weight means are
    # 0.50, 0.63 and 0.62, so the best two are CCN then CCCl
    assert [r["smiles"] for r in rows] == ["CCN", "CCCl"]
    assert (
        rows[0]["cns_mpo4"] == "2.5" and rows[0]["role"] == "top" and rows[1]["role"] == "control"
    )
    # the CSV keeps the bare SMILES; the Markdown table shows it as a code span
    md = (out / "top_candidates_step6_boltz2_neuro-drd2.md").read_text()
    assert "| 1 | `CCN` |" in md and "| 2 | `CCCl` |" in md
    long = list(csv.DictReader((out / "master_benchmark.csv").open()))
    assert {r["experiment"] for r in long} == {"step4_v3_benchmark", "step5_planner"}
    assert sum(p.stat().st_size for p in report.written) < 1_500_000  # compact enough to track


def test_build_without_figures_needs_no_plotting_and_a_missing_directory_is_an_error(
    results, tmp_path
):
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    assert not any(p.name.startswith("fig_") for p in report.written)
    assert report.skipped["figures"].startswith("switched off")
    with pytest.raises(FileNotFoundError):
        build_paper(tmp_path / "nowhere")
    with pytest.raises(ValueError, match="top"):
        build_paper(results, tmp_path / "p", top=0)


def test_an_empty_results_directory_builds_an_index_saying_nothing_was_found(tmp_path):
    (tmp_path / "results").mkdir()
    report = build_paper(tmp_path / "results", tmp_path / "paper")
    assert "no benchmark.json found" in report.skipped["master_benchmark"]
    assert (tmp_path / "paper" / "index.md").is_file()


def test_the_v3_label_says_what_the_v3_run_did_and_the_tracked_folds_agree():
    """The label once said "calibrated" although v3 is the anchored selection WITHOUT the opt-in
    Platt calibration. The words are pinned here, and so is the evidence they rest on: every fold
    of every tracked v3 run records ``calibration: null`` and the anchoring decision."""
    label = tbl.VERSION_LABELS[3]
    assert "anchored" in label and "identity link" in label
    assert "no calibration" in label and "calibrated" not in label

    runs = sorted((ROOT / "results" / "step4_v3_benchmark").glob("*/benchmark.json"))
    assert runs, "the tracked v3 results are missing"
    for path in runs:
        folds = json.loads(path.read_text())["methods"]["formula"]["fold_info"]
        assert folds
        assert all(fold["calibration"] is None for fold in folds), path
        assert all("anchored" in fold for fold in folds), path


def test_the_real_tracked_results_build(tmp_path):
    """The readers match the files the Kaggle runs actually wrote (Step 4 v1/v2, Step 5)."""
    results = ROOT / "results"
    assert results.is_dir()
    report = build_paper(results, tmp_path / "paper", dpi=72)
    names = {p.name for p in report.written}
    assert {"master_benchmark.md", "ablation_versions.md", "index.md"} <= names
    master = (tmp_path / "paper" / "master_benchmark.md").read_text()
    for task in tbl.TASK_LABELS.values():
        assert task in master
    assert report.problems == []


# --- the script ------------------------------------------------------------------------------


def load_script():
    spec = importlib.util.spec_from_file_location(
        "build_paper_artifacts", ROOT / "scripts" / "build_paper_artifacts.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["build_paper_artifacts"] = module
    spec.loader.exec_module(module)
    return module


def test_the_script_builds_into_the_requested_directory(results, tmp_path, capsys):
    script = load_script()
    out = tmp_path / "out"
    assert script.main(["--results", str(results), "--out", str(out), "--no-figures"]) == 0
    assert "wrote" in capsys.readouterr().out and (out / "master_benchmark.tex").is_file()
    assert (
        script.main(["--results", str(results), "--out", str(out), "--no-figures", "--json"]) == 0
    )
    assert json.loads(capsys.readouterr().out)["out"] == str(out)


def test_the_script_reports_errors_as_a_message_and_a_nonzero_exit(tmp_path, capsys):
    script = load_script()
    assert script.main(["--results", str(tmp_path / "nowhere")]) == 1
    assert "error:" in capsys.readouterr().err
    assert script.build_parser().parse_args([]).results.endswith("results")


@pytest.mark.parametrize(
    ("smiles", "span"),
    [
        ("CCO", "`CCO`"),
        # stereo / charge atoms that a Markdown renderer would read as a link reference or mention
        ("C[C@H](N)C(=O)[O-]", "`C[C@H](N)C(=O)[O-]`"),
        ("C[N+](C)(C)C", "`C[N+](C)(C)C`"),
        # a pipe would end the table cell
        ("CC |c:1|", "`CC \\|c:1\\|`"),
        # a backtick needs a longer fence, padded when the text starts or ends with one
        ("a`b", "``a`b``"),
        ("`a", "`` `a ``"),
    ],
)
def test_code_span_keeps_a_smiles_verbatim_in_a_markdown_table_cell(smiles, span):
    from molcompat.reporting.paper import code_span

    assert code_span(smiles) == span


# --- the 3-D view is cropped to the candidates, and says how much it left out --------------------


def zoom_candidates(low_front_member=True):
    """60 dominated candidates in a tight cluster in [0.85, 0.90]^3, 3 far outliers (0.10-0.12 on
    the first objective) and a 4-member front; the 4th member is low (0.3) in the first objective
    when ``low_front_member``, otherwise it sits next to the others."""
    from molcompat.pareto import non_dominated_mask

    rng = np.random.default_rng(0)
    cluster = 0.85 + 0.05 * rng.random((60, 3))
    outliers = np.array([[0.1 + 0.01 * i, 0.9, 0.9] for i in range(3)])
    last = [0.3, 1.0, 1.0] if low_front_member else [0.96, 0.98, 0.98]
    front = np.array([[0.99, 0.93, 0.93], [0.93, 0.99, 0.93], [0.93, 0.93, 0.99], last])
    values = np.vstack([cluster, outliers, front])
    on_front = np.zeros(len(values), dtype=bool)
    on_front[-4:] = True
    assert (non_dominated_mask(values) == on_front).all()  # the fixture's front is the real one
    names = ["chemistry", "physics", "biology"]
    smiles = [f"C{i}" for i in range(len(values))]
    return figs.Candidates(smiles, ["1"] * len(values), names, values, on_front, {}, True)


def test_the_zoom_box_never_crops_a_front_member_and_counts_what_it_drops():
    cands = zoom_candidates(low_front_member=True)
    zoom = figs.zoom_box(cands, [0, 1, 2], percentile=5.0)
    assert zoom.n_dominated == 63 and zoom.cropped
    assert zoom.inside[-4:].all()  # the whole front is inside, however low a member is
    lo, hi = zoom.limits[0]
    assert lo < 0.3 and hi > 0.99  # the box reaches down to the low front member (padded)
    assert zoom.inside[60:63].sum() == 0  # the three far outliers are below it: cropped
    assert zoom.n_hidden == int((~zoom.inside[:63]).sum())
    assert f"{zoom.n_hidden} of 63 dominated candidates" in zoom.caption()
    assert "front member is inside the box" in zoom.caption()


def test_the_zoom_box_follows_the_cluster_when_no_front_member_is_low():
    cands = zoom_candidates(low_front_member=False)
    zoom = figs.zoom_box(cands, [0, 1, 2], percentile=5.0)
    lo, hi = zoom.limits[0]
    assert 0.8 < lo < 0.9 and hi > 0.99  # the box is the cluster, not the outliers at 0.1
    assert zoom.inside[60:63].sum() == 0 and zoom.inside[-4:].all()
    assert 3 <= zoom.n_hidden <= 0.2 * zoom.n_dominated  # the outliers plus a thin lower tail


def test_a_zero_percentile_keeps_every_candidate_and_says_so():
    cands = zoom_candidates()
    zoom = figs.zoom_box(cands, [0, 1, 2], percentile=0)
    assert zoom.n_hidden == 0 and not zoom.cropped and zoom.inside.all()
    assert zoom.limits[0][0] < 0.1
    assert zoom.caption() == "Axes span the full range of the candidates."
    with pytest.raises(ValueError, match="percentile"):
        figs.zoom_box(cands, [0, 1, 2], percentile=60)


def test_a_cropped_candidate_is_not_drawn_because_a_3d_axis_does_not_clip():
    from matplotlib.figure import Figure

    cands = zoom_candidates(low_front_member=False)
    zoom = figs.zoom_box(cands, [0, 1, 2], percentile=5.0)
    ax = Figure().add_subplot(projection="3d")
    figs._draw(ax, cands, [0, 1, 2], cands.top(2), drawn=zoom.inside)
    # collections: dominated, front, top-ring; the dominated one holds what the box keeps
    assert len(ax.collections[0].get_offsets()) == zoom.n_dominated - zoom.n_hidden
    ax2 = Figure().add_subplot(projection="3d")
    figs._draw(ax2, cands, [0, 1, 2], cands.top(2))
    assert len(ax2.collections[0].get_offsets()) == 63  # without a mask all are drawn


def test_the_3d_figure_is_written_with_the_crop_and_without_it(tmp_path, monkeypatch):
    cands = zoom_candidates(low_front_member=False)
    seen = {}
    real = figs._draw

    def spy(ax, *args, **kwargs):
        seen["ax"], seen["drawn"] = ax, kwargs.get("drawn")
        return real(ax, *args, **kwargs)

    monkeypatch.setattr(figs, "_draw", spy)
    for percentile, name in ((5.0, "zoomed"), (0.0, "full")):
        written = figs.pareto_figure_3d(
            cands, tmp_path / name, "t", top=2, dpi=60, zoom_percentile=percentile
        )
        assert {p.suffix for p in written} == {".svg", ".pdf", ".png"}
        assert all(p.stat().st_size > 0 for p in written)
        zoom = figs.zoom_box(cands, [0, 1, 2], percentile)
        # the figure draws only what the box keeps, and its axes ARE the box
        assert (seen["drawn"] == zoom.inside).all()
        for got, want in zip(
            (seen["ax"].get_xlim(), seen["ax"].get_ylim(), seen["ax"].get_zlim()),
            zoom.limits,
            strict=True,
        ):
            assert got == pytest.approx(want)
    assert seen["drawn"].all()  # the last (full-range) figure hides nothing


def test_the_figure_font_is_pinned_so_a_machines_matplotlibrc_cannot_change_the_output():
    import matplotlib

    figs._matplotlib()
    assert matplotlib.rcParams["font.family"] == ["DejaVu Sans"]


# --- the Boltz-2 signal table ------------------------------------------------------------------


def test_the_signal_table_shows_the_directional_auc_beside_the_plain_one(results):
    table, problems = tbl.boltz_signal_table(results)
    assert problems == []
    md = table.markdown()
    # the affinity value: lower is better; plain 0.145 / 0.125 are directional 0.855 / 0.875
    assert (
        "| DRD2 binders | affinity_pred_value | lower | 0.855 | 0.875 | 22 / 8 | 0.145 / 0.125 |"
        in md
    )
    assert "| DRD2 binders | iptm | higher | 0.459 | 0.591 | 22 / 8 | 0.459 / 0.591 |" in md
    assert "strong signal, not a weak one" in md and "no significance claim" in md

    # the paper's task order (DRD2 before 5-HT2A), not the alphabetical order of the directories
    other = results / "step6_boltz2" / "neuro-5ht2a"
    other.mkdir()
    write_signal(other)
    tasks = [row[0].md for row in tbl.boltz_signal_table(results)[0].rows]
    assert tasks == ["DRD2 binders"] * 2 + ["5-HT2A binders"] * 2
    tex = table.latex()
    assert r"\label{tab:boltz2_signal}" in tex and "affinity\\_pred\\_value" in tex
    body = tex.split(r"\midrule", 1)[1]
    for line in body.splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line


def test_the_paper_build_writes_the_signal_table(results, tmp_path):
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    names = {p.name for p in report.written}
    assert {"boltz2_signal.md", "boltz2_signal.tex"} <= names
    assert "boltz2_signal" not in report.skipped and report.problems == []


def test_a_signal_file_without_the_directional_columns_is_reported_not_skipped_silently(
    results, tmp_path
):
    legacy = [
        h for h in SIGNAL_HEADER if not h.startswith(("direction", "directional", "n_p", "n_n"))
    ]
    write_signal(
        results / "step6_boltz2" / "neuro-drd2",
        header=legacy,
        rows=[["biology.boltz2_iptm", 119, 0.4591, 30, 0.5909]],
    )
    table, problems = tbl.boltz_signal_table(results)
    assert table is None
    assert len(problems) == 1 and "--refresh-reports" in problems[0]
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    assert "boltz2_signal" in report.skipped and any(
        "--refresh-reports" in p for p in report.problems
    )
    assert "--refresh-reports" in (tmp_path / "paper" / "index.md").read_text()


def test_no_signal_file_means_no_table_and_no_problem(tmp_path):
    (tmp_path / "step6_boltz2" / "neuro-drd2").mkdir(parents=True)
    assert tbl.boltz_signal_table(tmp_path) == (None, [])


# --- the paired baseline table -------------------------------------------------------------------


def paired_all(**by_method):
    """A ``paired_vs_reference`` block with one ``(roc, neg, loss)`` triple per method."""
    return {method: paired(*triple) for method, triple in by_method.items()}


def test_the_baseline_table_keeps_the_stored_sign_because_it_is_formula_minus_baseline(tmp_path):
    root = tmp_path / "results"
    data = benchmark(
        "clintox-tox",
        {"formula": 0.64, "qed": 0.55, "cns_mpo4": 0.5, "logreg": 0.69, "gbm": 0.66},
        paired=paired_all(
            qed=((0.09, 0.02, 0.16), (0.05, 0.01, 0.09), (-0.01, -0.02, 0.0)),
            cns_mpo4=((0.14, -0.02, 0.3), (0.0, -0.1, 0.1), (-0.02, -0.04, -0.01)),
            logreg=((-0.05, -0.09, -0.01), (-0.03, -0.1, 0.04), (0.02, 0.0, 0.04)),
            gbm=((-0.02, -0.08, 0.04), (-0.01, -0.05, 0.03), (0.01, -0.01, 0.03)),
        ),
    )
    put(root, "step4_v3_benchmark", "clintox-tox", data)
    table = tbl.baseline_paired_table(tbl.primary_runs(tbl.discover(root)[0]))
    assert [row[1].md for row in table.rows] == [
        "QED",
        "CNS MPO4",
        "Logistic regression",
        "Gradient boosting",
    ]
    assert [row[0].md for row in table.rows] == ["ClinTox (toxicity)", "", "", ""]
    roc = [row[2].md for row in table.rows]
    # stored as reference (formula) minus method and shown as that, unflipped; a star only when
    # the interval excludes 0
    assert roc[0] == "+0.090 [+0.020, +0.160] *"
    assert roc[1] == "+0.140 [-0.020, +0.300]"
    assert roc[2] == "-0.050 [-0.090, -0.010] *"
    assert roc[3] == "-0.020 [-0.080, +0.040]"
    assert table.rows[0][5].md == "-0.010 [-0.020, +0.000]"  # a zero bound is not starred
    assert table.header[2:] == [label for _, label in tbl.PAIRED_METRICS]
    assert "formula minus the baseline" in " ".join(table.notes)
    assert "multiple comparisons" in " ".join(table.notes)
    tex = table.latex()
    assert r"\label{tab:paired_baselines}" in tex and "$^*$" in tex
    assert tex.count(r"\begin{tabular}") == tex.count(r"\end{tabular}") == 1
    for line in tex.split(r"\midrule", 1)[1].splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line


def test_the_baseline_table_skips_missing_baselines_and_marks_incomplete_cells(tmp_path):
    root = tmp_path / "results"
    one = paired_all(logreg=((-0.05, -0.09, -0.01), (0.0, -0.1, 0.1), (0.02, 0.0, 0.04)))
    del one["logreg"]["pr_auc"]  # a metric the run did not store
    one["logreg"]["log_loss"] = {"diff": 0.02}  # an entry without its interval
    put(
        root,
        "step4_v3_benchmark",
        "clintox-tox",
        benchmark("clintox-tox", {"formula": 0.6, "logreg": 0.65}, paired=one),
    )
    # a task without baselines, and the Step 6 subset (never in the primary runs)
    put(root, "step5_planner", "neuro-drd2", benchmark("neuro-drd2", {"formula": 0.7}))
    table = tbl.baseline_paired_table(tbl.primary_runs(tbl.discover(root)[0]))
    assert len(table.rows) == 1 and table.rows[0][1].md == "Logistic regression"
    assert table.rows[0][3].md == "n/a" and table.rows[0][5].md == "n/a"
    assert "DRD2" not in table.markdown()


def test_no_paired_baselines_means_no_table(tmp_path):
    root = tmp_path / "results"
    put(root, "step4_benchmark", "clintox-tox", benchmark("clintox-tox", {"formula": 0.6}))
    assert tbl.baseline_paired_table(tbl.primary_runs(tbl.discover(root)[0])) is None
    other = benchmark("clintox-tox", {"formula": 0.6, "qed": 0.5})
    other["reference"] = "qed"  # paired against something else: not "formula minus baseline"
    other["paired_vs_reference"] = paired_all(
        logreg=((0.1, 0.0, 0.2), (0.0, -0.1, 0.1), (0.0, -0.1, 0.1))
    )
    root2 = tmp_path / "other"
    put(root2, "step4_benchmark", "clintox-tox", other)
    assert tbl.baseline_paired_table(tbl.primary_runs(tbl.discover(root2)[0])) is None


def test_the_paper_build_writes_the_baseline_table_or_says_why_not(results, tmp_path):
    report = build_paper(results, tmp_path / "none", make_figures=False)
    assert "paired_baselines" in report.skipped  # the fixture has only ablation comparisons
    assert not (tmp_path / "none" / "paired_baselines.md").exists()

    data = json.loads(
        (results / "step4_v3_benchmark" / "clintox-tox" / "benchmark.json").read_text()
    )
    data["paired_vs_reference"].update(
        paired_all(qed=((0.09, 0.02, 0.16), (0.05, 0.01, 0.09), (-0.01, -0.02, 0.0)))
    )
    (results / "step4_v3_benchmark" / "clintox-tox" / "benchmark.json").write_text(json.dumps(data))
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    names = {p.name for p in report.written}
    assert {"paired_baselines.md", "paired_baselines.tex"} <= names
    assert "paired_baselines" not in report.skipped and report.problems == []
    assert "paired_baselines.md" in (tmp_path / "paper" / "index.md").read_text()
