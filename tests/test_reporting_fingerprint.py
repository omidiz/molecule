"""The ECFP4 baselines in the publication tables (`molcompat.reporting`).

Hand-made `benchmark.json` files in the layout the Kaggle runs write, so every number asserted
here is one the test put in. No matplotlib needed: figures are switched off."""

import json

import pytest

from molcompat.benchmark.methods import FINGERPRINT_METHODS
from molcompat.reporting import build_paper
from molcompat.reporting import tables as tbl

METRICS = ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "log_loss", "ece")
FP = ("ecfp4-logreg", "tanimoto-nn")


def method(auc, loss=0.3):
    est = {
        "roc_auc": auc,
        "pr_auc": 0.9,
        "pr_auc_neg": 0.1 + auc / 10,
        "brier": 0.07,
        "log_loss": loss,
        "ece": 0.02,
    }
    return {
        "estimate": est,
        "estimate_ci": {k: [v - 0.05, v + 0.05] for k, v in est.items()},
        "kind": "probability",
    }


def pair(diff):
    entry = {"diff": diff, "low": diff - 0.04, "high": diff + 0.04}
    return {m: dict(entry) for m in ("roc_auc", "pr_auc", "pr_auc_neg", "log_loss")}


def benchmark(task, aucs, paired, *, n=1000, extra=None):
    data = {
        "task": task,
        "n_samples": n,
        "n_compatible": n - n // 10,
        "n_incompatible": n // 10,
        "n_scaffolds": 300,
        "n_splits": 5,
        "seed": 0,
        "n_boot": 1000,
        "methods": {name: method(auc) for name, auc in aucs.items()},
        "reference": "formula",
        "paired_vs_reference": {name: pair(d) for name, d in paired.items()},
    }
    data.update(extra or {})
    return data


def put(results, experiment, task, data):
    directory = results / experiment / task
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "benchmark.json").write_text(json.dumps(data))
    return directory


def main_run(task, formula):
    return benchmark(
        task,
        {"formula": formula, "qed": 0.55, "logreg": 0.69, "gbm": 0.60},
        {"qed": 0.09, "logreg": -0.05, "gbm": 0.04},
    )


def fingerprint_run(task, formula, **extra):
    """What ``run_fingerprint_baselines.py`` writes: the tracked formula and logreg read back (the
    logreg copy deliberately differs, to prove it is never the one shown) and the two baselines."""
    return benchmark(
        task,
        {"formula": formula, "logreg": 0.123, "ecfp4-logreg": 0.71, "tanimoto-nn": 0.52},
        {"logreg": 0.5, "ecfp4-logreg": -0.07, "tanimoto-nn": 0.12},
        extra=extra,
    )


@pytest.fixture
def results(tmp_path):
    root = tmp_path / "results"
    put(root, "step4_v3_benchmark", "clintox-tox", main_run("clintox-tox", 0.64))
    put(root, "step5_planner", "neuro-drd2", main_run("neuro-drd2", 0.70))
    return root


@pytest.fixture
def with_fingerprints(results):
    put(results, "fingerprint_baselines", "clintox-tox", fingerprint_run("clintox-tox", 0.64))
    put(results, "fingerprint_baselines", "neuro-drd2", fingerprint_run("neuro-drd2", 0.70))
    return results


def chosen_and_fingerprints(results):
    runs, problems = tbl.discover(results)
    assert problems == []
    chosen = tbl.primary_runs(runs)
    found, issues = tbl.fingerprint_runs(runs, chosen)
    return runs, chosen, found, issues


# --- the constants ---------------------------------------------------------------------------


def test_the_reporting_constants_match_the_benchmark_registry():
    assert tbl.FINGERPRINT_METHODS == FINGERPRINT_METHODS == FP
    for name in FP:
        assert name in tbl.METHOD_ORDER and name in tbl.METHOD_LABELS
    order = tbl.METHOD_ORDER
    assert order.index("gbm") < order.index("ecfp4-logreg") < order.index("tanimoto-nn")
    assert tbl.FINGERPRINT_EXPERIMENT == "fingerprint_baselines"


def test_a_fingerprint_run_never_stands_for_a_task(with_fingerprints):
    put(with_fingerprints, "fingerprint_baselines", "approved-withdrawn", fingerprint_run("x", 0.6))
    runs, chosen, found, issues = chosen_and_fingerprints(with_fingerprints)
    assert {r.experiment for r in chosen.values()} == {"step4_v3_benchmark", "step5_planner"}
    assert "approved-withdrawn" not in chosen  # no Step 4 / Step 5 run of it
    assert any("approved-withdrawn" in p and "no Step 4 / Step 5 run" in p for p in issues)
    assert set(found) == {"clintox-tox", "neuro-drd2"}
    # and it is never mistaken for a Step 4 version
    assert [
        row[1].md for row in (tbl.version_table(runs).rows if tbl.version_table(runs) else [])
    ] in (
        [],
        [tbl.VERSION_LABELS[3]],
    )


# --- which fingerprint runs may be merged ----------------------------------------------------


def test_matching_fingerprint_runs_are_accepted(with_fingerprints):
    _, _, found, issues = chosen_and_fingerprints(with_fingerprints)
    assert issues == [] and set(found) == {"clintox-tox", "neuro-drd2"}


@pytest.mark.parametrize(
    "change, named",
    [
        ({"n_samples": 999}, "n_samples"),
        ({"n_compatible": 5}, "n_compatible"),
        ({"n_scaffolds": 7}, "n_scaffolds"),
        ({"n_splits": 10}, "n_splits"),
        ({"seed": 1}, "seed"),
        ({"n_boot": 500}, "n_boot"),
        ({"reference": "qed"}, "formula reference"),
    ],
)
def test_a_fingerprint_run_of_other_molecules_folds_or_resamples_is_left_out(
    results, change, named
):
    data = fingerprint_run("clintox-tox", 0.64)
    data.update(change)
    put(results, "fingerprint_baselines", "clintox-tox", data)
    _, _, found, issues = chosen_and_fingerprints(results)
    assert found == {}
    (problem,) = issues
    assert named in problem and "left out" in problem and "--stage baselines" in problem


def test_a_fingerprint_run_paired_with_another_formula_is_left_out(results):
    put(results, "fingerprint_baselines", "clintox-tox", fingerprint_run("clintox-tox", 0.60))
    _, _, found, issues = chosen_and_fingerprints(results)
    assert found == {} and "the formula's ROC-AUC" in issues[0]
    # within the tolerance of the stored (rounded) predictions it is the same formula
    put(results, "fingerprint_baselines", "clintox-tox", fingerprint_run("clintox-tox", 0.6405))
    assert set(chosen_and_fingerprints(results)[2]) == {"clintox-tox"}


def test_a_stale_task_does_not_hide_the_others(results):
    put(results, "fingerprint_baselines", "clintox-tox", fingerprint_run("clintox-tox", 0.2))
    put(results, "fingerprint_baselines", "neuro-drd2", fingerprint_run("neuro-drd2", 0.70))
    _, _, found, issues = chosen_and_fingerprints(results)
    assert set(found) == {"neuro-drd2"} and len(issues) == 1


# --- the master table ------------------------------------------------------------------------


def table_rows(md):
    """``[(task cell, method cell, line)]`` of a Markdown table's body rows."""
    out = []
    for line in md.splitlines():
        cells = [c.strip() for c in line.split("|")[1:-1]]
        if line.startswith("| ") and len(cells) > 2 and cells[0] != "Task":
            out.append((cells[0], cells[1], line))
    return out


def test_the_master_table_gains_the_two_ecfp4_rows_and_bolds_the_best(with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    md = tbl.master_table(chosen, found).markdown()
    rows = table_rows(md)
    assert rows[0][:2] == ("ClinTox (toxicity)", "QED")
    clintox = [m for _, m, _ in rows[:6]]
    assert clintox == [
        "QED",
        "Formula",
        "Logistic regression",
        "Gradient boosting",
        "ECFP4 + logistic regression",
        "Nearest-active Tanimoto (ECFP4)",
    ]
    by_method = {m: line for _, m, line in rows[:6]}
    assert "| **0.710** [0.660, 0.760] |" in by_method["ECFP4 + logistic regression"]  # best
    assert "| 0.690 [0.640, 0.740] |" in by_method["Logistic regression"]  # the main run's value
    assert "| 0.520 [0.470, 0.570] |" in by_method["Nearest-active Tanimoto (ECFP4)"]
    assert "0.123" not in md  # the fingerprint run's copy of the tracked logreg is never shown
    assert "same molecules, scaffold folds and bootstrap resamples" in md
    assert "highest similarity to the training molecules of the compatible class" in md


def test_the_master_table_is_unchanged_without_a_fingerprint_run(results, with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    plain = tbl.master_table(chosen)
    assert plain.markdown() == tbl.master_table(chosen, None).markdown()
    assert plain.markdown() == tbl.master_table(chosen, {}).markdown()
    assert plain.latex() == tbl.master_table(chosen, {}).latex()
    assert "ECFP4" not in plain.markdown() and "Tanimoto" not in plain.markdown()
    assert tbl.master_table(chosen, found).markdown() != plain.markdown()


def test_the_tex_master_table_stays_well_formed_with_the_new_rows(with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    table = tbl.master_table(chosen, found)
    tex = table.latex()
    assert tex.count(r"\begin{tabular}") == tex.count(r"\end{tabular}") == 1
    assert r"\textbf{0.710}" in tex and "ECFP4" in tex and "Nearest-active Tanimoto" in tex
    body = tex.split(r"\midrule", 1)[1]
    for line in body.splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line


def test_a_task_without_a_fingerprint_run_keeps_its_rows(results):
    put(results, "fingerprint_baselines", "clintox-tox", fingerprint_run("clintox-tox", 0.64))
    _, chosen, found, _ = chosen_and_fingerprints(results)
    md = tbl.master_table(chosen, found).markdown()
    drd2 = [line for line in md.splitlines() if "DRD2" in line or line.startswith("|  |")]
    assert md.count("ECFP4 + logistic regression") == 1
    assert drd2  # the Step 5 task is still there, without the two rows


def test_the_master_csv_carries_the_fingerprint_rows_with_their_experiment(
    tmp_path, with_fingerprints
):
    import csv

    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    rows = list(csv.DictReader(tbl.master_csv(chosen, tmp_path / "m.csv", found).open()))
    mine = [r for r in rows if r["method"] in FP]
    assert {r["experiment"] for r in mine} == {"fingerprint_baselines"}
    assert {(r["task"], r["method"]) for r in mine} == {
        (t, m) for t in ("clintox-tox", "neuro-drd2") for m in FP
    }
    assert {r["experiment"] for r in rows if r["method"] == "logreg"} == {
        "step4_v3_benchmark",
        "step5_planner",
    }
    plain = tbl.master_csv(chosen, tmp_path / "plain.csv").read_text()
    assert plain == tbl.master_csv(chosen, tmp_path / "plain2.csv", {}).read_text()
    assert "ecfp4" not in plain


# --- the paired table ------------------------------------------------------------------------


def test_the_paired_table_adds_the_ecfp4_baselines_unflipped(with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    md = tbl.baseline_paired_table(chosen, found).markdown()
    rows = table_rows(md)
    assert [m for _, m, _ in rows[:5]] == [
        "QED",
        "Logistic regression",
        "Gradient boosting",
        "ECFP4 + logistic regression",
        "Nearest-active Tanimoto (ECFP4)",
    ]
    for _, method, line in rows:
        if method == "ECFP4 + logistic regression":  # formula minus method: the baseline wins
            assert "| -0.070 [-0.110, -0.030] * |" in line
        if method == "Nearest-active Tanimoto (ECFP4)":
            assert "| +0.120 [+0.080, +0.160] * |" in line
        if method == "Logistic regression":  # the main run's -0.05, never the copy's +0.5
            assert "| -0.050 [-0.090, -0.010] * |" in line and "+0.500" not in line
    assert sum(m == "Logistic regression" for _, m, _ in rows) == 2  # one per task
    assert "close analogues with another scaffold" in md


def test_the_paired_table_is_unchanged_without_a_fingerprint_run(with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    plain = tbl.baseline_paired_table(chosen)
    assert plain.markdown() == tbl.baseline_paired_table(chosen, {}).markdown()
    assert plain.latex() == tbl.baseline_paired_table(chosen, None).latex()
    assert "ECFP4" not in plain.markdown() and "analogues" not in plain.markdown()
    merged = tbl.baseline_paired_table(chosen, found)
    assert len(merged.rows) == len(plain.rows) + 4  # two tasks x two baselines
    assert len(merged.notes) == len(plain.notes) + 1


def test_the_paired_tex_table_is_well_formed_with_the_new_rows(with_fingerprints):
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    table = tbl.baseline_paired_table(chosen, found)
    tex = table.latex()
    body = tex.split(r"\midrule", 1)[1]
    for line in body.splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line
    assert "ECFP4" in tex


def test_an_incomplete_paired_entry_shows_n_a(with_fingerprints):
    path = with_fingerprints / "fingerprint_baselines" / "clintox-tox" / "benchmark.json"
    data = json.loads(path.read_text())
    del data["paired_vs_reference"]["tanimoto-nn"]["log_loss"]["high"]
    path.write_text(json.dumps(data))
    _, chosen, found, _ = chosen_and_fingerprints(with_fingerprints)
    md = tbl.baseline_paired_table(chosen, found).markdown()
    assert "n/a" in md


# --- building the paper ----------------------------------------------------------------------


def names(report):
    return {p.name for p in report.written}


def test_build_paper_merges_the_baselines_and_documents_them_in_the_index(
    with_fingerprints, tmp_path
):
    out = tmp_path / "paper"
    report = build_paper(with_fingerprints, out, make_figures=False)
    assert report.problems == [] and report.fingerprints == ["clintox-tox", "neuro-drd2"]
    assert "fingerprint_baselines" not in report.skipped
    assert {"master_benchmark.md", "master_benchmark.tex", "paired_baselines.md"} <= names(report)
    assert "ECFP4 + logistic regression" in (out / "master_benchmark.md").read_text()
    assert "ecfp4-logreg" in (out / "master_benchmark.csv").read_text()
    assert "Nearest-active Tanimoto" in (out / "paired_baselines.tex").read_text()
    index = (out / "index.md").read_text()
    assert "`results/fingerprint_baselines/clintox-tox/benchmark.json`" in index
    assert "ECFP4 baselines (Morgan radius 2, 2048 bits)" in index
    assert "majority class on the ClinTox" in index
    assert report.to_dict()["fingerprints"] == ["clintox-tox", "neuro-drd2"]


def test_build_paper_without_the_baselines_says_how_to_get_them(results, tmp_path):
    out = tmp_path / "paper"
    report = build_paper(results, out, make_figures=False)
    assert report.fingerprints == [] and report.problems == []
    assert "kaggle_run.py --stage baselines" in report.skipped["fingerprint_baselines"]
    index = (out / "index.md").read_text()
    assert (
        "## Skipped" in index
        and "fingerprint_baselines: no results/fingerprint_baselines/" in index
    )
    assert "ECFP4" not in (out / "master_benchmark.md").read_text()
    assert "ECFP4" not in index.split("## Skipped")[0]  # no caveat for a run that is not there


def test_adding_the_directory_changes_only_the_master_and_paired_tables(
    with_fingerprints, tmp_path
):
    """Every file of a build without ``fingerprint_baselines/`` exists in the build with it and is
    byte-identical, except the master and paired tables, which gain the ECFP4 rows."""
    without = tmp_path / "without"
    for source in with_fingerprints.iterdir():
        if source.name == "fingerprint_baselines":
            continue
        for task in source.iterdir():
            put(without, source.name, task.name, json.loads((task / "benchmark.json").read_text()))
    a = build_paper(without, tmp_path / "a", make_figures=False)
    b = build_paper(with_fingerprints, tmp_path / "b", make_figures=False)
    assert names(a) == names(b)
    changed = {
        n
        for n in names(a) - {"index.md"}
        if (tmp_path / "a" / n).read_bytes() != (tmp_path / "b" / n).read_bytes()
    }
    assert changed == {
        "master_benchmark.md",
        "master_benchmark.tex",
        "master_benchmark.csv",
        "paired_baselines.md",
        "paired_baselines.tex",
    }
    for n in changed:
        assert (
            "ECFP4" in (tmp_path / "b" / n).read_text()
            or "ecfp4" in (tmp_path / "b" / n).read_text()
        )
        assert "ECFP4" not in (tmp_path / "a" / n).read_text()
        assert "ecfp4" not in (tmp_path / "a" / n).read_text()


def test_a_stale_fingerprint_run_is_reported_not_merged(results, tmp_path):
    put(
        results,
        "fingerprint_baselines",
        "clintox-tox",
        fingerprint_run("clintox-tox", 0.64, seed=4),
    )
    out = tmp_path / "paper"
    report = build_paper(results, out, make_figures=False)
    assert report.fingerprints == [] and len(report.problems) == 1
    assert "seed" in report.problems[0]
    assert "ECFP4" not in (out / "master_benchmark.md").read_text()
    index = (out / "index.md").read_text()
    assert "## Unreadable inputs" in index and "left out" in index


def test_building_twice_gives_identical_files(with_fingerprints, tmp_path):
    build_paper(with_fingerprints, tmp_path / "one", make_figures=False)
    build_paper(with_fingerprints, tmp_path / "two", make_figures=False)
    for path in sorted((tmp_path / "one").iterdir()):
        assert path.read_bytes() == (tmp_path / "two" / path.name).read_bytes(), path.name


def test_the_inputs_are_not_modified_by_a_build(with_fingerprints, tmp_path):
    before = {p: p.read_bytes() for p in with_fingerprints.rglob("*") if p.is_file()}
    build_paper(with_fingerprints, tmp_path / "paper", make_figures=False)
    assert {p: p.read_bytes() for p in with_fingerprints.rglob("*") if p.is_file()} == before
