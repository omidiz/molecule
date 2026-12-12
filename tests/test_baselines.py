"""The fingerprint baselines on tracked splits: alignment checks, exact pairing, no overwriting.

Offline. The "tracked" runs are written by ``run_cv`` + ``write_results`` on 192 synthetic
molecules (``make_tracked``), shaped exactly like the Kaggle outputs. Plumbing, never results."""

import copy
import csv
import dataclasses
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("rdkit")
pytest.importorskip("sklearn")

from molcompat.benchmark import baselines as B  # noqa: E402
from molcompat.benchmark.cv import run_cv  # noqa: E402
from molcompat.benchmark.methods import (  # noqa: E402
    FINGERPRINT_METHODS,
    Fitted,
    Method,
    build_methods,
)
from molcompat.benchmark.table import FeatureTable  # noqa: E402


def snapshot(directory: Path) -> dict[str, str]:
    """A hash of every file under ``directory``: what must not change."""
    return {
        str(p.relative_to(directory)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(directory.rglob("*"))
        if p.is_file()
    }


def edit_json(path: Path, change) -> None:
    data = json.loads(path.read_text())
    change(data)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


@pytest.fixture
def tracked_dir(tmp_path, make_tracked):
    return make_tracked(tmp_path / "results")


@pytest.fixture
def tracked(tracked_dir):
    return B.load_tracked(tracked_dir)


# --- reading a tracked run -------------------------------------------------------------------


def test_load_tracked_reads_the_rows_labels_scaffolds_and_predictions(tracked, ecfp_rows):
    smiles, groups, y = ecfp_rows
    assert tracked.smiles == smiles and tracked.groups == groups
    assert np.array_equal(tracked.y, y)
    assert (tracked.experiment, tracked.task) == ("step4_v3_benchmark", "clintox-tox")
    assert set(tracked.rank) == {"formula", "logreg", "qed"} == set(tracked.prob)
    assert len(tracked) == 192 and tracked.benchmark["n_splits"] == 5
    assert tracked.limited(30).smiles == smiles[:30]
    assert len(tracked.limited(30).rank["formula"]) == 30


def test_load_tracked_refuses_what_it_cannot_pair(tracked_dir):
    oof = tracked_dir / "oof_predictions.csv"
    original = oof.read_text()
    lines = original.splitlines()
    oof.write_text("\n".join([*lines, lines[1]]) + "\n")  # one molecule twice
    with pytest.raises(B.AlignmentError, match="repeated SMILES"):
        B.load_tracked(tracked_dir)
    oof.write_text(original.replace("scaffold", "ring_system", 1))
    with pytest.raises(B.AlignmentError, match="no scaffold column"):
        B.load_tracked(tracked_dir)
    oof.write_text(original)
    assert len(B.load_tracked(tracked_dir)) == 192
    with pytest.raises(B.AlignmentError):
        B.load_tracked(tracked_dir / "nowhere")


def test_discover_tracked_prefers_the_first_experiment_and_needs_both_files(tmp_path, make_tracked):
    root = tmp_path / "results"
    a = make_tracked(root, "step4_v3_benchmark", "clintox-tox")
    make_tracked(root, "step5_planner", "clintox-tox")  # same task: the first experiment wins
    c = make_tracked(root, "step5_planner", "neuro-drd2")
    d = make_tracked(root, "step5_planner", "neuro-5ht2a")
    (d / "oof_predictions.csv").unlink()  # benchmark.json without predictions: skipped
    make_tracked(root, "step4_benchmark", "approved-withdrawn")  # not a source experiment
    assert B.discover_tracked(root) == [a, c]
    assert B.discover_tracked(root, ["step5_planner"]) == [
        root / "step5_planner" / "clintox-tox",
        c,
    ]
    assert B.discover_tracked(tmp_path / "empty") == []


# --- the alignment check ---------------------------------------------------------------------


def test_the_rebuilt_folds_are_the_folds_the_benchmark_used(tracked, ecfp_rows):
    seen: list[set[str]] = []

    class Spy(Method):
        kind = "probability"

        def __init__(self):
            object.__setattr__(self, "name", "spy")

        def fit(self, train, seed):
            fitted_on = set(train.smiles)

            def predict(table):
                if set(table.smiles) != fitted_on:  # run_cv also predicts the training rows
                    seen.append(set(table.smiles))
                return np.full(len(table), 0.5)

            return Fitted(predict)

    run_cv(B.feature_free_table(tracked), [Spy()], n_splits=5, seed=0, n_boot=2, n_jobs=1)
    folds = B.tracked_folds(tracked)
    assert [{tracked.smiles[i] for i in fold} for fold in folds] == seen
    assert [len(f) for f in folds] == [e["test"] for e in tracked.benchmark["fold_sizes"]]
    assert sorted(np.concatenate(folds)) == list(range(len(tracked)))


def test_alignment_passes_on_the_genuine_run_and_reports_what_it_checked(tracked):
    report = B.check_alignment(tracked)
    assert report["fold_sizes"] == [e["test"] for e in tracked.benchmark["fold_sizes"]]
    assert (report["n_splits"], report["seed"], report["n_boot"]) == (5, 0, 40)
    assert set(report["max_abs_estimate_difference"]) == {"formula", "logreg", "qed"}
    assert max(report["max_abs_estimate_difference"].values()) < 1e-5


def with_benchmark(tracked, change):
    benchmark = copy.deepcopy(tracked.benchmark)
    change(benchmark)
    return dataclasses.replace(tracked, benchmark=benchmark)


def tampered(tracked, how):
    n = len(tracked)
    rng = np.random.default_rng(1)
    if how == "labels":  # 10 positives and 10 negatives swap class: the counts stay the same
        y = tracked.y.copy()
        ones, zeros = np.flatnonzero(y == 1)[:10], np.flatnonzero(y == 0)[:10]
        y[ones], y[zeros] = 0.0, 1.0
        return dataclasses.replace(tracked, y=y)
    if how == "scaffolds":  # other groups, same number of them
        return dataclasses.replace(tracked, groups=tuple(np.roll(tracked.groups, 7)))
    if how == "seed":
        return with_benchmark(tracked, lambda b: b.update(seed=1))
    if how == "n_splits":
        return with_benchmark(tracked, lambda b: b.update(n_splits=4))
    if how == "n_samples":
        return with_benchmark(tracked, lambda b: b.update(n_samples=n + 1))
    if how == "n_scaffolds":
        return with_benchmark(tracked, lambda b: b.update(n_scaffolds=3))
    if how == "predictions":  # the formula's predictions of other molecules
        order = rng.permutation(n)
        return dataclasses.replace(
            tracked,
            rank={**tracked.rank, "formula": tracked.rank["formula"][order]},
            prob={**tracked.prob, "formula": tracked.prob["formula"][order]},
        )
    if how == "stored estimate":
        return with_benchmark(
            tracked, lambda b: b["methods"]["logreg"]["estimate"].update(roc_auc=0.99)
        )
    if how == "fold sizes":
        return with_benchmark(
            tracked, lambda b: b.update(fold_sizes=[{"train": 100, "test": 92}] * 2)
        )
    if how == "no formula":
        rank, prob = dict(tracked.rank), dict(tracked.prob)
        del rank["formula"], prob["formula"]
        return dataclasses.replace(tracked, rank=rank, prob=prob)
    raise AssertionError(how)


@pytest.mark.parametrize(
    "how",
    [
        "labels",
        "scaffolds",
        "seed",
        "n_splits",
        "n_samples",
        "n_scaffolds",
        "predictions",
        "stored estimate",
        "fold sizes",
        "no formula",
    ],
)
def test_alignment_stops_when_the_rows_or_folds_are_not_the_benchmarks(tracked, how):
    with pytest.raises(B.AlignmentError):
        B.check_alignment(tampered(tracked, how))


def test_no_scaffold_is_ever_in_two_test_folds(tracked):
    folds = B.tracked_folds(tracked)
    owners: dict[str, int] = {}
    for k, fold in enumerate(folds):
        for scaffold in {tracked.groups[i] for i in fold}:
            assert owners.setdefault(scaffold, k) == k


# --- tracked predictions as a method ---------------------------------------------------------


def test_tracked_predictions_are_looked_up_by_smiles_not_by_position(tracked):
    method = B._tracked_method(tracked, "formula")
    table = B.feature_free_table(tracked)
    order = np.random.default_rng(0).permutation(len(table))
    shuffled = FeatureTable(
        (),
        np.empty((len(order), 0)),
        table.y[order],
        tuple(table.groups[i] for i in order),
        np.zeros(len(order)),
        tuple(table.smiles[i] for i in order),
    )
    got = method.fit(table, 0).predict(shuffled)
    assert np.array_equal(got, tracked.rank["formula"][order])
    assert method.kind == "probability"


def test_only_probability_methods_are_carried_in_unchanged(tracked):
    with pytest.raises(B.AlignmentError, match="score"):
        B._tracked_method(tracked, "qed")  # a score method would be recalibrated here
    odd = dataclasses.replace(
        tracked, prob={**tracked.prob, "formula": tracked.prob["formula"] + 0.1}
    )
    with pytest.raises(B.AlignmentError, match="differ"):
        B._tracked_method(odd, "formula")


def test_the_feature_free_table_keeps_the_rows_labels_and_groups(tracked):
    table = B.feature_free_table(tracked)
    assert table.X.shape == (192, 0) and table.names == ()
    assert table.smiles == tracked.smiles and table.groups == tracked.groups
    assert np.array_equal(table.y, tracked.y)


# --- running a task --------------------------------------------------------------------------


@pytest.fixture
def outcome(tmp_path, tracked_dir, tracked):
    out = tmp_path / "results" / "fingerprint_baselines" / tracked.task
    return B.run_task(tracked, out, n_jobs=1, caveat="a caveat", description="a description"), out


def test_run_task_writes_only_under_its_output_and_never_touches_the_tracked_run(
    tmp_path, tracked_dir, tracked
):
    before = snapshot(tracked_dir.parent.parent)
    out = tmp_path / "results" / "fingerprint_baselines" / tracked.task
    result = B.run_task(tracked, out, n_jobs=1)
    assert snapshot(tracked_dir.parent.parent) == before | {
        f"fingerprint_baselines/{tracked.task}/{p.name}": hashlib.sha256(p.read_bytes()).hexdigest()
        for p in out.iterdir()
    }
    assert {p.name for p in out.iterdir()} == {
        "benchmark.json",
        "report.md",
        "summary.csv",
        "oof_predictions.csv",
        "run.json",
    }
    assert {p.parent for p in result.paths} == {out}


def test_run_task_scores_the_baselines_on_the_tracked_splits_next_to_the_tracked_formula(
    outcome, tracked
):
    result, out = outcome
    data = json.loads((out / "benchmark.json").read_text())
    assert data["reference"] == "formula"
    assert set(data["methods"]) == {"formula", "logreg", *FINGERPRINT_METHODS}
    assert set(data["paired_vs_reference"]) == {"logreg", *FINGERPRINT_METHODS}
    for key in ("n_samples", "n_compatible", "n_incompatible", "n_scaffolds", "n_splits", "seed"):
        assert data[key] == tracked.benchmark[key]
    assert data["fold_sizes"] == tracked.benchmark["fold_sizes"]
    assert data["n_boot"] == tracked.benchmark["n_boot"]
    # the tracked formula is the tracked formula: same estimate, same interval
    for metric in ("roc_auc", "pr_auc", "brier"):
        assert data["methods"]["formula"]["estimate"][metric] == pytest.approx(
            tracked.benchmark["methods"]["formula"]["estimate"][metric], abs=1e-5
        )
    assert "alignment" in data["notes"] and "not refitted" in data["notes"]["fingerprint_baselines"]
    assert result.alignment["n_splits"] == 5
    assert result.pairing["method"] == "logreg" and result.pairing["max_abs_difference"] < 1e-5


def test_run_task_keeps_the_molecule_order_scaffolds_and_labels_of_the_tracked_file(
    outcome, tracked
):
    _, out = outcome
    with (out / "oof_predictions.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert tuple(r["smiles"] for r in rows) == tracked.smiles
    assert tuple(r["scaffold"] for r in rows) == tracked.groups
    assert [float(r["label"]) for r in rows] == list(tracked.y)
    assert {
        "ecfp4-logreg:score",
        "ecfp4-logreg:prob",
        "tanimoto-nn:score",
        "tanimoto-nn:prob",
    } <= set(rows[0])


def test_the_pairing_is_exact_the_same_as_one_run_with_every_method(tmp_path, tracked, outcome):
    """A one-shot ``run_cv`` of the formula, logreg and the fingerprint methods together and the
    two-stage route (tracked formula read back + fingerprint methods fitted later) must agree:
    same folds, same resamples, so the same estimates and paired differences."""
    _, out = outcome
    split = json.loads((out / "benchmark.json").read_text())
    table = B.feature_free_table(tracked)
    one_shot = run_cv(
        table,
        [
            B._tracked_method(tracked, "formula"),
            B._tracked_method(tracked, "logreg"),
            *build_methods(list(FINGERPRINT_METHODS)),
        ],
        task=tracked.task,
        n_splits=5,
        seed=0,
        n_boot=tracked.benchmark["n_boot"],
        reference="formula",
        n_jobs=1,
    )
    for method in FINGERPRINT_METHODS:
        for metric, value in one_shot.methods[method].estimate.items():
            assert split["methods"][method]["estimate"][metric] == pytest.approx(value, abs=1e-6)
        for metric, entry in one_shot.paired[method].items():
            for key in ("diff", "low", "high"):
                assert split["paired_vs_reference"][method][metric][key] == pytest.approx(
                    entry[key], abs=1e-6
                )
    assert B.check_pairing(one_shot, tracked)["max_abs_difference"] < 1e-5


def test_the_pairing_check_catches_other_bootstrap_resamples(tracked_dir, tmp_path, tracked):
    # the stored logreg interval is the proof of the resamples: a different one is refused
    def shift(benchmark):
        benchmark["paired_vs_reference"]["logreg"]["roc_auc"]["low"] += 0.2

    edit_json(tracked_dir / "benchmark.json", shift)
    with pytest.raises(B.AlignmentError, match="not the same bootstrap resamples"):
        B.run_task(B.load_tracked(tracked_dir), tmp_path / "out", n_jobs=1)
    assert not (tmp_path / "out" / "oof_predictions.csv").exists()  # nothing was written


def test_run_task_stops_before_fitting_when_the_alignment_fails(tracked_dir, tmp_path):
    edit_json(tracked_dir / "benchmark.json", lambda b: b.update(seed=3))
    with pytest.raises(B.AlignmentError):
        B.run_task(B.load_tracked(tracked_dir), tmp_path / "out", n_jobs=1)
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize(
    "target", ["task", "experiment", "results", "inside_experiment"], ids=lambda t: t
)
def test_the_baselines_refuse_to_write_over_the_tracked_outputs(tracked_dir, tracked, target):
    out = {
        "task": tracked_dir,
        "experiment": tracked_dir.parent,
        "results": tracked_dir.parent.parent,
        "inside_experiment": tracked_dir.parent / "fingerprints",
    }[target]
    before = snapshot(tracked_dir.parent.parent)
    with pytest.raises(ValueError, match="only read"):
        B.run_task(tracked, out, n_jobs=1)
    assert snapshot(tracked_dir.parent.parent) == before


def test_a_sibling_experiment_directory_is_fine(tmp_path, tracked):
    B.refuse_source_output(tmp_path / "results" / "fingerprint_baselines" / tracked.task, tracked)
    B.refuse_source_output(tmp_path / "elsewhere", tracked)


def test_smoke_runs_a_tiny_subset_without_comparing_it_to_the_tracked_numbers(
    tracked_dir, tmp_path
):
    edit_json(tracked_dir / "benchmark.json", lambda b: b.update(seed=0, n_samples=999))
    out = tmp_path / "smoke"
    result = B.run_task(B.load_tracked(tracked_dir), out, n_jobs=1, smoke=True)
    assert result.alignment is None and result.pairing is None
    data = json.loads((out / "benchmark.json").read_text())
    assert data["n_samples"] == B.SMOKE_ROWS == 80
    assert data["n_splits"] == B.SMOKE_FOLDS and data["n_boot"] == B.SMOKE_BOOT
    assert "SMOKE RUN" in data["notes"]
    assert {"ecfp4-logreg", "tanimoto-nn"} <= set(data["methods"])
    assert json.loads((out / "run.json").read_text())["options"]["smoke"] is True


def test_run_task_runs_one_method_when_asked(tmp_path, tracked):
    out = tmp_path / "one"
    B.run_task(tracked, out, methods=["tanimoto-nn"], n_jobs=1)
    data = json.loads((out / "benchmark.json").read_text())
    assert set(data["methods"]) == {"formula", "logreg", "tanimoto-nn"}


# --- the summary -----------------------------------------------------------------------------


def test_the_summary_lists_each_task_with_the_paired_difference(tmp_path, tracked, outcome):
    result, out = outcome
    path = B.write_summary(out.parent, [tracked.task, "not-run-here"])
    text = path.read_text()
    assert text.startswith("# Fingerprint baselines: summary")
    assert f"## {tracked.task}" in text and "not-run-here" not in text
    for name in ("formula", "logreg", "ecfp4-logreg", "tanimoto-nn"):
        assert f"| {name} |" in text
    assert "| formula | " in text and "reference" in text
    star = [
        m
        for m in FINGERPRINT_METHODS
        if result.result.paired[m]["roc_auc"]["low"] > 0
        or result.result.paired[m]["roc_auc"]["high"] < 0
    ]
    row = {line.split("|")[1].strip(): line for line in text.splitlines() if line.startswith("| ")}
    for method in FINGERPRINT_METHODS:
        assert row[method].rstrip(" |").endswith("*") == (method in star)
