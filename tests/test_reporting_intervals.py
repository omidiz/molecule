"""Bootstrap intervals for the Boltz-2 signal table (`molcompat.reporting.boltz_intervals`).

The inputs are per-molecule ``boltz2_features.csv`` files made here, with the matching
``boltz2_signal.csv`` computed from them in the layout the Step 6 run writes (four decimals), so
every number asserted is one the test put in. One smoke test reads the real tracked Step 6 files.
Nothing here needs matplotlib."""

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from molcompat.benchmark.metrics import roc_auc
from molcompat.reporting import boltz_intervals as bi
from molcompat.reporting import build_paper

ROOT = Path(__file__).resolve().parents[1]
P = bi.PREFIX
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
DIRECTIONS = {"affinity_pred_value": "down", "iptm": "up", "ligand_iptm": "up"}


def make_rows(
    seed=1,
    n_pos=40,
    n_neg=20,
    n_control_pos=12,
    n_control_neg=8,
    iptm_shift=0.1,
    affinity_shift=1.2,
):
    """Binders have a lower affinity value (lower is better) and a slightly higher ipTM;
    ``ligand_iptm`` repeats ``iptm``."""
    rng = np.random.default_rng(seed)
    rows = []
    for label, count, n_control in ((1, n_pos, n_control_pos), (0, n_neg, n_control_neg)):
        for i in range(count):
            iptm = float(rng.normal(0.6 + iptm_shift * label, 0.15))
            rows.append(
                {
                    "role": "control" if i < n_control else "top",
                    "label": label,
                    "affinity_pred_value": float(rng.normal(-1.0 - affinity_shift * label, 0.8)),
                    "iptm": iptm,
                    "ligand_iptm": iptm,
                }
            )
    return rows


def signal_row(feature, direction, rows):
    """One ``boltz2_signal.csv`` row, computed from the finite ``rows`` the way the run does."""
    sign = -1.0 if direction == "down" else 1.0
    cells = [f"{P}{feature}", direction]
    for subset in (rows, [r for r in rows if r["role"] == "control"]):
        y = [r["label"] for r in subset]
        raw = roc_auc(y, [r[feature] for r in subset])
        directional = roc_auc(y, [sign * r[feature] for r in subset])
        cells += [len(subset), sum(y), len(y) - sum(y), round(raw, 4), round(directional, 4)]
    return cells  # in SIGNAL_HEADER's order


def write_task(root, experiment, task, rows, *, features_cols=None, signal_cols=None, blank=()):
    """Write ``boltz2_features.csv`` and the matching ``boltz2_signal.csv``; ``blank`` rows keep
    their place in the features file with empty values (a failed Boltz-2 complex) and are not
    in the signal counts."""
    directory = Path(root) / experiment / task
    directory.mkdir(parents=True, exist_ok=True)
    columns = features_cols or list(DIRECTIONS)
    with (directory / bi.FEATURES_FILE).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "role", "label", *[f"{P}{c}" for c in columns]])
        for i, row in enumerate(rows):
            values = ["" if i in blank else row[c] for c in columns]
            writer.writerow([f"C{i}", row["role"], row["label"], *values])
    kept = [r for i, r in enumerate(rows) if i not in blank]
    with (directory / bi.SIGNAL_FILE).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(SIGNAL_HEADER)
        for feature in signal_cols or columns:
            writer.writerow(signal_row(feature, DIRECTIONS[feature], kept))
    return directory


# --- the bootstrap ------------------------------------------------------------------


def test_the_pairwise_auc_counts_ties_as_half_and_matches_roc_auc():
    pos = np.array([[2.0, 3.0]])
    neg = np.array([[1.0, 3.0]])
    assert bi._pairwise_auc(pos, neg)[0] == pytest.approx(0.625)  # (1 + 0 + 1 + 0.5) / 4
    assert roc_auc([1, 1, 0, 0], [2.0, 3.0, 1.0, 3.0]) == pytest.approx(0.625)


def test_a_perfect_separator_has_the_interval_one_one_and_identical_scores_differ_by_zero():
    y = [1] * 6 + [0] * 5
    scores = {"a": np.array([5.0] * 6 + [1.0] * 5), "b": np.array([5.0] * 6 + [1.0] * 5)}
    found = bi.subset_intervals(scores, y, comparisons=[("a", "b")], n_boot=200)
    assert (found.n_pos, found.n_neg) == (6, 5)
    assert (found.aucs["a"].value, found.aucs["a"].low, found.aucs["a"].high) == (1.0, 1.0, 1.0)
    assert found.differences[("a", "b")].entry == {"diff": 0.0, "low": 0.0, "high": 0.0}


def test_the_bootstrap_is_seeded_and_every_score_sees_the_same_resamples():
    rows = make_rows()
    y = [r["label"] for r in rows]
    scores = {"iptm": np.array([r["iptm"] for r in rows])}
    one = bi.stratified_bootstrap(scores, y, n_boot=300, seed=3)["iptm"]
    again = bi.stratified_bootstrap(scores, y, n_boot=300, seed=3)["iptm"]
    other_seed = bi.stratified_bootstrap(scores, y, n_boot=300, seed=4)["iptm"]
    other_salt = bi.stratified_bootstrap(scores, y, n_boot=300, seed=3, salt=1)["iptm"]
    assert np.array_equal(one, again)
    assert not np.array_equal(one, other_seed) and not np.array_equal(one, other_salt)
    # a score that is a monotone copy of another ranks every resample the same way
    pair = {"a": scores["iptm"], "b": 10.0 * scores["iptm"] + 1.0}
    draws = bi.stratified_bootstrap(pair, y, n_boot=300, seed=3)
    assert np.array_equal(draws["a"], draws["b"])


def test_the_interval_brackets_the_point_estimate_and_the_class_counts_are_kept():
    rows = make_rows()
    y = [r["label"] for r in rows]
    scores = {"iptm": np.array([r["iptm"] for r in rows])}
    found = bi.subset_intervals(scores, y, n_boot=500)
    estimate = found.aucs["iptm"]
    assert estimate.value == pytest.approx(roc_auc(y, scores["iptm"]))
    assert estimate.low < estimate.value < estimate.high
    assert (found.n_pos, found.n_neg) == (40, 20)
    draws = bi.stratified_bootstrap(scores, y, n_boot=500)["iptm"]
    assert draws.mean() == pytest.approx(estimate.value, abs=0.03)


def test_a_missing_class_gives_nan_not_an_error():
    found = bi.subset_intervals({"a": np.array([1.0, 2.0, 3.0])}, [1, 1, 1], n_boot=50)
    assert math.isnan(found.aucs["a"].low) and math.isnan(found.aucs["a"].high)
    assert (found.n_pos, found.n_neg) == (3, 0)


# --- one task directory ------------------------------------------------------------------


def test_a_lower_is_better_feature_is_negated_before_it_is_scored(tmp_path):
    rows = make_rows()
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", rows)
    directions, found = bi.task_intervals(directory, n_boot=200)
    assert directions["biology.boltz2_affinity_pred_value"] == "down"
    y = [r["label"] for r in rows]
    plain = roc_auc(y, [r["affinity_pred_value"] for r in rows])
    directional = found["all"].aucs[f"{P}affinity_pred_value"].value
    assert plain < 0.5 < directional  # lower values mark the binders here
    assert directional == pytest.approx(1.0 - plain)


def test_the_controls_are_the_rows_with_the_control_role(tmp_path):
    rows = make_rows()
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", rows)
    _, found = bi.task_intervals(directory, n_boot=100)
    assert (found["all"].n_pos, found["all"].n_neg) == (40, 20)
    assert (found["controls"].n_pos, found["controls"].n_neg) == (12, 8)
    control_rows = [r for r in rows if r["role"] == "control"]
    expected = roc_auc([r["label"] for r in control_rows], [r["iptm"] for r in control_rows])
    assert found["controls"].aucs[f"{P}iptm"].value == pytest.approx(expected)


def test_a_row_without_boltz2_values_is_left_out_of_every_count(tmp_path):
    rows = make_rows()
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", rows, blank={3, 45})
    _, found = bi.task_intervals(directory, n_boot=100)
    assert (found["all"].n_pos, found["all"].n_neg) == (39, 19)  # row 3 is a binder, 45 is not
    assert found["controls"].n_pos == 11 and found["controls"].n_neg == 7


def test_the_paired_difference_is_the_difference_of_the_two_estimates(tmp_path):
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", make_rows())
    _, found = bi.task_intervals(directory, n_boot=300)
    pair = (f"{P}affinity_pred_value", f"{P}iptm")
    a, b = (found["all"].aucs[name].value for name in pair)
    difference = found["all"].differences[pair]
    assert difference.value == pytest.approx(a - b)
    assert difference.low < difference.value < difference.high
    assert f"{P}iptm" in {name for pair in found["all"].differences for name in pair}


def test_a_signal_file_that_disagrees_with_the_features_is_an_error(tmp_path):
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", make_rows())
    path = directory / bi.SIGNAL_FILE
    rows = list(csv.reader(path.open()))
    rows[2][6] = "0.5000"  # the iptm directional AUC, all subset
    with path.open("w", newline="") as handle:
        csv.writer(handle).writerows(rows)
    with pytest.raises(ValueError, match="directional ROC-AUC"):
        bi.task_intervals(directory, n_boot=50)

    rows[2][6] = signal_row("iptm", "up", make_rows())[6]  # fixed, now a count that differs
    rows[1][3] = "999"
    with path.open("w", newline="") as handle:
        csv.writer(handle).writerows(rows)
    with pytest.raises(ValueError, match="binders / non-binders"):
        bi.task_intervals(directory, n_boot=50)


def test_missing_files_and_columns_say_what_is_missing(tmp_path):
    directory = write_task(tmp_path, "step6_boltz2", "neuro-drd2", make_rows())
    (directory / bi.SIGNAL_FILE).unlink()
    with pytest.raises(ValueError, match="boltz2_signal.csv"):
        bi.task_intervals(directory)
    other = write_task(
        tmp_path,
        "step6_boltz2",
        "neuro-5ht2a",
        make_rows(),
        features_cols=["iptm"],
        signal_cols=["iptm", "affinity_pred_value"],
    )
    with pytest.raises(ValueError, match="affinity_pred_value"):
        bi.task_intervals(other)  # the signal file lists a feature the features file lacks


# --- the table ------------------------------------------------------------------


def test_the_table_has_a_row_per_feature_and_the_paired_comparison(tmp_path):
    write_task(tmp_path, "step6_boltz2", "neuro-5ht2a", make_rows(seed=2))
    write_task(tmp_path, "step6_boltz2", "neuro-drd2", make_rows(seed=1))
    table, problems = bi.interval_table(tmp_path, n_boot=300)
    assert problems == []
    # the paper's task order (DRD2 before 5-HT2A), one block of 3 features + 1 comparison each
    assert [row[0].md for row in table.rows] == [
        "DRD2 binders", "", "", "",
        "5-HT2A binders", "", "", "",
    ]  # fmt: skip
    assert [row[1].md for row in table.rows[:4]] == [
        "affinity_pred_value",
        "iptm",
        "ligand_iptm",
        "affinity_pred_value minus iptm (paired)",
    ]
    assert [row[2].md for row in table.rows[:3]] == ["lower", "higher", "higher"]
    assert table.rows[0][4].md == "40 / 20" and table.rows[0][6].md == "12 / 8"
    assert table.rules == {3, 7}
    first = table.rows[0][3].md  # "0.xxx [low, high]"
    assert first.count("[") == 1 and first.count(",") == 1
    comparison = table.rows[3][3].md
    assert comparison.startswith(("+", "-")) and "[" in comparison
    notes = " ".join(table.notes)
    assert "stratified bootstrap" in notes and "not by scaffold" in notes
    assert "BIASED" in notes and "training data" in notes and "multiple comparisons" in notes
    assert "seed 0" in notes and "300 resamples" in notes
    assert "identical intervals" in notes  # iptm and ligand_iptm coincide in this fixture


def test_a_star_marks_a_comparison_whose_interval_excludes_zero(tmp_path):
    rows = make_rows(
        n_pos=60, n_neg=40, n_control_pos=20, n_control_neg=20, iptm_shift=0.0, affinity_shift=2.0
    )
    write_task(tmp_path, "step6_boltz2", "neuro-drd2", rows)
    table, _ = bi.interval_table(tmp_path, n_boot=300)
    # binders sit 2.5 sd lower in the affinity value but no different in ipTM
    assert table.rows[3][3].md.endswith("*")
    tex = table.latex()
    assert "$^*$" in tex and r"\label{tab:boltz2_intervals}" in tex
    assert tex.count(r"\begin{tabular}") == tex.count(r"\end{tabular}") == 1
    for line in tex.split(r"\midrule", 1)[1].splitlines():
        if line.endswith(r"\\"):
            assert line.count("&") == len(table.header) - 1, line


def test_a_cell_the_signal_table_rounds_twice_is_flagged_in_a_note(tmp_path):
    """102 binders, 18 non-binders and 1624 of 1836 pairs won: the ROC-AUC is 0.88453, three
    decimals 0.885, while the signal file stores 0.8845, which the signal table shows as 0.884
    (the real Step 6 5-HT2A affinity row)."""
    wins_needed = [12] * 14 + [11] * 4  # non-binder j sits above the binders scored <= s_j
    rows = [{"role": "top", "label": 1, "iptm": float(i + 1)} for i in range(102)]
    rows += [{"role": "top", "label": 0, "iptm": s + 0.5} for s in wins_needed]
    for row in rows:  # the controls: the first two binders and non-binders in each block
        row["ligand_iptm"] = row["affinity_pred_value"] = row["iptm"]
    for i in (0, 1, 2, 102, 103):
        rows[i]["role"] = "control"
    write_task(tmp_path, "step6_boltz2", "neuro-drd2", rows, features_cols=["iptm"])
    stored = next(csv.DictReader((tmp_path / "step6_boltz2/neuro-drd2/boltz2_signal.csv").open()))
    assert stored["directional_roc_auc_all"] == "0.8845" and f"{0.8845:.3f}" == "0.884"
    table, problems = bi.interval_table(tmp_path, n_boot=100)
    assert problems == [] and table.rows[0][3].md.startswith("0.885 [")
    assert "0.885 here, 0.884 in the signal table" in " ".join(table.notes)
    assert "DRD2 binders, iptm, all subset" in " ".join(table.notes)


def test_a_broken_task_is_a_problem_and_the_others_are_still_tabulated(tmp_path):
    write_task(tmp_path, "step6_boltz2", "neuro-drd2", make_rows())
    broken = write_task(tmp_path, "step6_boltz2", "neuro-5ht2a", make_rows(seed=2))
    (broken / bi.SIGNAL_FILE).unlink()
    table, problems = bi.interval_table(tmp_path, n_boot=100)
    assert (
        len(problems) == 1 and "neuro-5ht2a" in problems[0] and "boltz2_signal.csv" in problems[0]
    )
    assert {row[0].md for row in table.rows} == {"DRD2 binders", ""}


def test_no_features_file_means_no_table_and_no_problem(tmp_path):
    (tmp_path / "step6_boltz2" / "neuro-drd2").mkdir(parents=True)
    assert bi.interval_table(tmp_path) == (None, [])


# --- the paper build ------------------------------------------------------------------


def test_the_paper_build_writes_the_interval_table_and_lists_it(tmp_path):
    results = tmp_path / "results"
    write_task(results, "step6_boltz2", "neuro-drd2", make_rows())
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    names = {p.name for p in report.written}
    assert {"boltz2_intervals.md", "boltz2_intervals.tex"} <= names
    assert "boltz2_intervals" not in report.skipped and report.problems == []
    index = (tmp_path / "paper" / "index.md").read_text()
    assert "boltz2_intervals.md" in index and "seeded bootstrap" in index


def test_the_paper_build_reports_a_broken_interval_input_and_skips_without_one(tmp_path):
    results = tmp_path / "results"
    broken = write_task(results, "step6_boltz2", "neuro-drd2", make_rows())
    (broken / bi.SIGNAL_FILE).unlink()
    report = build_paper(results, tmp_path / "paper", make_figures=False)
    assert "boltz2_intervals" in report.skipped
    assert any("boltz2_signal.csv" in p for p in report.problems)
    assert "boltz2_signal.csv" in (tmp_path / "paper" / "index.md").read_text()

    empty = tmp_path / "empty"
    empty.mkdir()
    report = build_paper(empty, tmp_path / "paper2", make_figures=False)
    assert "no Step 6 boltz2_features.csv" in report.skipped["boltz2_intervals"]
    assert report.problems == []


# --- the real tracked files ------------------------------------------------------------------


def test_the_real_step6_intervals_match_the_tracked_signal_table():
    """The point estimates recomputed from the tracked per-molecule files equal the tracked
    boltz2_signal.csv (``task_intervals`` raises otherwise), and the affinity value ranks
    above ipTM on the whole subset of both targets."""
    table, problems = bi.interval_table(ROOT / "results", n_boot=500)
    assert problems == []
    assert [row[0].md for row in table.rows if row[0].md] == ["DRD2 binders", "5-HT2A binders"]
    comparisons = [row for row in table.rows if row[1].md.endswith("(paired)")]
    assert len(comparisons) == 2
    for row in comparisons:
        assert row[3].md.startswith("+") and row[3].md.endswith("*")
    for task in ("neuro-drd2", "neuro-5ht2a"):
        _, found = bi.task_intervals(ROOT / "results" / "step6_boltz2" / task, n_boot=500)
        for subset in found.values():
            for estimate in subset.aucs.values():
                assert estimate.low <= estimate.value <= estimate.high
