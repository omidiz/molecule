import csv
import json

import numpy as np
import pytest

from molcompat.benchmark.cv import METRICS, run_cv
from molcompat.benchmark.methods import ColumnBaseline, FormulaMethod, PrevalenceMethod
from molcompat.benchmark.report import format_report, jsonable, result_to_dict, write_results


@pytest.fixture
def run(make_table):
    table = make_table(n=300, signal=2.0, n_groups=60)
    methods = [
        PrevalenceMethod(),
        ColumnBaseline("qed", "chemistry.qed"),
        FormulaMethod(l2_grid=(0.1, 0.01), inner_splits=2),
    ]
    return table, run_cv(table, methods, task="toy", n_splits=3, n_boot=30, seed=4)


def test_jsonable_handles_numpy_nan_and_tuples():
    value = {"a": np.float64(1.5), "b": (1, np.int64(2)), "c": float("nan"), "d": np.arange(2)}
    out = jsonable(value)
    assert out == {"a": 1.5, "b": [1, 2], "c": None, "d": [0, 1]}
    json.dumps(out, allow_nan=False)


def test_the_result_serializes_to_strict_json_with_everything_in_it(run):
    _, result = run
    payload = result_to_dict(result)
    json.loads(json.dumps(payload, allow_nan=False))  # no NaN, no numpy types
    assert payload["task"] == "toy" and payload["reference"] == "formula"
    assert payload["n_compatible"] + payload["n_incompatible"] == 300
    formula = payload["methods"]["formula"]
    assert set(formula["estimate"]) == set(METRICS) == set(formula["estimate_ci"])
    assert len(formula["fold_info"]) == 3 and formula["fold_info"][0]["formula"]["layers"]
    assert set(payload["paired_vs_reference"]) == {"prevalence", "qed"}


def test_report_has_the_sections_a_reader_needs(run):
    _, result = run
    text = format_report(result, caveat="labels are a proxy", description="a toy task")
    for needle in (
        "# Benchmark: toy",
        "a toy task",
        "**Caveat:** labels are a proxy.",
        "Chance levels",
        "Cross-validated metrics",
        "Per-fold mean ± standard deviation",
        "Paired differences: formula minus the method",
        "Calibration of formula",
        "ROC-AUC",
        "PR-AUC (incompatible)",
        "| prevalence |",
        "| qed |",
        "Platt",
    ):
        assert needle in text, needle
    assert "nan" not in text.lower().replace("scaffold-cluster", "")  # NaN is shown as n/a


def test_report_marks_only_supported_differences(run):
    _, result = run
    lines = format_report(result).splitlines()
    row = next(line for line in lines if line.startswith("| prevalence |") and "+" in line)
    assert "*" in row  # the formula clearly beats the base rate on this synthetic signal
    assert result.paired["prevalence"]["roc_auc"]["low"] > 0  # and the mark follows the interval


def test_report_without_a_reference_has_no_paired_section(make_table):
    table = make_table(n=120, n_groups=30)
    result = run_cv(table, [ColumnBaseline("qed", "chemistry.qed")], n_splits=3, n_boot=5)
    assert "Paired differences" not in format_report(result)
    assert "Calibration of" not in format_report(result)


def test_write_results_creates_small_readable_files(run, tmp_path):
    table, result = run
    paths = write_results(result, table, tmp_path / "exp", caveat="c", description="d")
    assert [p.name for p in paths] == [
        "benchmark.json",
        "report.md",
        "summary.csv",
        "oof_predictions.csv",
    ]
    assert all(p.stat().st_size < 400_000 for p in paths)
    summary = list(csv.DictReader((tmp_path / "exp" / "summary.csv").open()))
    assert len(summary) == 3 * len(METRICS)
    assert {r["method"] for r in summary} == {"prevalence", "qed", "formula"}
    oof = list(csv.DictReader((tmp_path / "exp" / "oof_predictions.csv").open()))
    assert len(oof) == 300 and "formula:prob" in oof[0] and oof[0]["label"] in ("0", "1")
    assert json.loads((tmp_path / "exp" / "benchmark.json").read_text())["n_splits"] == 3


def test_writing_twice_gives_identical_files(run, tmp_path):
    table, result = run
    first = write_results(result, table, tmp_path / "a")
    second = write_results(result, table, tmp_path / "b")
    for a, b in zip(first, second, strict=True):
        assert a.read_bytes() == b.read_bytes(), a.name
