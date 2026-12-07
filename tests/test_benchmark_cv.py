from dataclasses import dataclass
from typing import ClassVar

import numpy as np
import pytest

from molcompat.benchmark import cv
from molcompat.benchmark.cv import METRICS, assert_no_scaffold_leakage, run_cv
from molcompat.benchmark.methods import (
    ColumnBaseline,
    Fitted,
    FormulaMethod,
    LogisticMethod,
    Method,
    PrevalenceMethod,
)
from molcompat.data.splits import scaffold_kfold

FAST_FORMULA = FormulaMethod(l2_grid=(0.1, 0.01), inner_splits=2)
QED = ColumnBaseline("qed", "chemistry.qed")


# --- the leakage guard -----------------------------------------------------------------------


def test_guard_accepts_scaffold_folds_and_rejects_leaks_and_gaps():
    groups = list("aabbccdd")
    assert_no_scaffold_leakage(groups, scaffold_kfold(groups, 2, seed=0))
    with pytest.raises(ValueError, match="scaffold 'a' is in folds 0 and 1"):
        assert_no_scaffold_leakage(groups, [np.array([0, 2, 4, 6]), np.array([1, 3, 5, 7])])
    with pytest.raises(ValueError, match="exactly once"):
        assert_no_scaffold_leakage(groups, [np.array([0, 1, 2, 3]), np.array([4, 5, 6])])
    with pytest.raises(ValueError, match="exactly once"):  # a row twice in the same fold
        assert_no_scaffold_leakage(groups, [np.array([0, 1, 2, 3]), np.array([4, 5, 6, 7, 7])])


def test_run_cv_refuses_folds_that_leak_scaffolds(make_table, monkeypatch):
    table = make_table(n=60, n_groups=10)
    leaky = [np.arange(0, 60, 2), np.arange(1, 60, 2)]
    monkeypatch.setattr(cv, "scaffold_kfold", lambda *a, **k: leaky)
    with pytest.raises(ValueError, match="is in folds"):
        run_cv(table, [PrevalenceMethod()], n_splits=2, n_boot=3)


@dataclass(frozen=True)
class Spy(Method):
    """Records which molecules each fold trains on and predicts (in this process)."""

    log: list
    name: str = "spy"
    kind: ClassVar[str] = "probability"

    def fit(self, train, seed):
        entry = {"train": set(train.smiles), "train_groups": set(train.groups), "seed": seed}
        self.log.append(entry)

        def predict(table):
            entry["test"] = set(table.smiles)
            entry["test_groups"] = set(table.groups)
            return np.full(len(table), 0.5)

        return Fitted(predict)


def test_every_fold_trains_and_tests_on_disjoint_molecules_and_scaffolds(make_table):
    table = make_table(n=120, n_groups=24)
    log: list = []
    run_cv(table, [Spy(log)], n_splits=4, seed=3, n_boot=2)
    assert len(log) == 4
    for entry in log:
        assert not (entry["train"] & entry["test"])
        assert not (entry["train_groups"] & entry["test_groups"])
        assert len(entry["train"]) + len(entry["test"]) == len(set(table.smiles))
    assert [e["seed"] for e in log] == [3, 4, 5, 6]
    assert set().union(*(e["test"] for e in log)) == set(table.smiles)  # every molecule is tested


# --- results ---------------------------------------------------------------------------------


@pytest.fixture
def informative(make_table):
    return make_table(n=400, signal=2.0, n_groups=80)


def test_an_informative_feature_beats_the_base_rate_with_intervals_to_show_it(informative):
    result = run_cv(
        informative, [PrevalenceMethod(), QED, FAST_FORMULA], n_splits=4, n_boot=100, seed=1
    )
    assert set(result.methods) == {"prevalence", "qed", "formula"}
    assert result.reference == "formula" and set(result.paired) == {"prevalence", "qed"}
    prevalence, qed, formula = (result.methods[n] for n in ("prevalence", "qed", "formula"))
    assert all(m["roc_auc"] == 0.5 for m in prevalence.fold_metrics)
    assert qed.estimate["roc_auc"] > 0.7 and qed.estimate_ci["roc_auc"][0] > 0.5
    assert formula.estimate["log_loss"] < prevalence.estimate["log_loss"]
    d = result.paired["prevalence"]["roc_auc"]
    assert d["diff"] > 0.2 and d["low"] > 0  # supported: the interval excludes 0
    for metric in METRICS:
        assert metric in formula.estimate and len(formula.estimate_ci[metric]) == 2
    assert formula.fold_summary()["roc_auc"]["n_folds"] == 4
    assert [s["train"] + s["test"] for s in result.fold_sizes] == [400] * 4
    assert (result.n_samples, result.n_positive + result.n_negative) == (400, 400)


def test_paired_differences_of_identical_methods_are_exactly_zero(informative):
    twin = ColumnBaseline("qed2", "chemistry.qed")
    result = run_cv(informative, [QED, twin], n_splits=3, n_boot=40, reference="qed")
    for metric, d in result.paired["qed2"].items():
        assert d == {"diff": 0.0, "low": 0.0, "high": 0.0}, metric


def test_an_uninformative_table_gives_chance_level_not_a_win(make_table):
    table = make_table(n=400, signal=0.0, n_groups=80)
    result = run_cv(table, [PrevalenceMethod(), QED, FAST_FORMULA], n_splits=4, n_boot=50)
    assert abs(result.methods["qed"].estimate["roc_auc"] - 0.5) < 0.1
    assert abs(result.methods["formula"].estimate["roc_auc"] - 0.5) < 0.12
    # nobody is credited with better probabilities than the base rate by a wide margin
    assert result.paired["prevalence"]["log_loss"]["high"] > -0.05


def test_score_methods_are_recalibrated_on_the_training_fold_only(informative):
    from molcompat.benchmark.metrics import expected_calibration_error

    result = run_cv(informative, [QED], n_splits=4, n_boot=5)
    qed = result.methods["qed"]
    assert np.array_equal(qed.rank, informative.X[:, informative.names.index("chemistry.qed")])
    assert not np.array_equal(qed.rank, qed.prob) and 0 <= qed.prob.min() <= qed.prob.max() <= 1
    raw_ece = expected_calibration_error(informative.y, qed.rank)
    assert qed.estimate["ece"] < raw_ece  # Platt scaling fixed the scale of an uncalibrated score


def test_results_do_not_depend_on_the_number_of_workers(informative):
    pytest.importorskip("sklearn")
    methods = [PrevalenceMethod(), QED, LogisticMethod(c_grid=(0.1, 1.0), inner_splits=2)]
    one = run_cv(informative, methods, n_splits=3, n_boot=20, seed=2, n_jobs=1)
    two = run_cv(informative, methods, n_splits=3, n_boot=20, seed=2, n_jobs=2)
    for name in one.methods:
        assert np.array_equal(one.methods[name].prob, two.methods[name].prob), name
        assert one.methods[name].estimate_ci == two.methods[name].estimate_ci


def test_same_seed_same_numbers_different_seed_different_folds(informative):
    a = run_cv(informative, [FAST_FORMULA], n_splits=3, n_boot=10, seed=5)
    b = run_cv(informative, [FAST_FORMULA], n_splits=3, n_boot=10, seed=5)
    c = run_cv(informative, [FAST_FORMULA], n_splits=3, n_boot=10, seed=6)
    assert np.array_equal(a.methods["formula"].prob, b.methods["formula"].prob)
    assert not np.array_equal(a.methods["formula"].prob, c.methods["formula"].prob)


def test_rows_a_method_cannot_score_are_filled_counted_and_never_silent(informative):
    @dataclass(frozen=True)
    class Gappy(Method):
        name: str = "gappy"
        kind: ClassVar[str] = "probability"

        def fit(self, train, seed):
            def predict(table):
                p = np.full(len(table), 0.3)
                p[::10] = np.nan
                return p

            return Fitted(predict)

    result = run_cv(informative, [Gappy()], n_splits=4, n_boot=3)
    gappy = result.methods["gappy"]
    assert sum(gappy.fold_unscored) > 0 and np.isfinite(gappy.prob).all()
    assert gappy.estimate["brier"] == pytest.approx(
        np.mean((0.3 - informative.y) ** 2), rel=1e-9
    )  # NaN rows got the training median, 0.3


def test_n_boot_zero_leaves_intervals_undefined_instead_of_failing(informative):
    result = run_cv(informative, [QED, PrevalenceMethod()], n_splits=3, n_boot=0, reference="qed")
    assert np.isnan(result.methods["qed"].estimate_ci["roc_auc"]).all()
    assert np.isnan(result.paired["prevalence"]["roc_auc"]["low"])
    assert np.isfinite(result.paired["prevalence"]["roc_auc"]["diff"])


def test_no_reference_means_no_paired_section(informative):
    result = run_cv(informative, [QED, PrevalenceMethod()], n_splits=3, n_boot=5)
    assert result.reference is None and result.paired == {}


def test_method_fold_info_is_kept_per_fold(informative):
    result = run_cv(informative, [FAST_FORMULA], n_splits=3, n_boot=3)
    infos = result.methods["formula"].fold_info
    assert len(infos) == 3 and all("l2" in i and "formula" in i for i in infos)


# --- bad requests ----------------------------------------------------------------------------


def test_bad_requests_are_rejected(informative, make_table):
    with pytest.raises(ValueError, match="unique"):
        run_cv(informative, [QED, QED])
    with pytest.raises(ValueError, match="non-empty"):
        run_cv(informative, [])
    with pytest.raises(ValueError, match="reference 'nope'"):
        run_cv(informative, [QED], reference="nope")
    one_class = type(informative)(
        informative.names,
        informative.X,
        np.ones(len(informative)),
        informative.groups,
        informative.n_vetoes,
    )
    with pytest.raises(ValueError, match="both classes"):
        run_cv(one_class, [QED])
    with pytest.raises(ValueError, match="scaffold groups cannot fill"):
        run_cv(make_table(n=40, n_groups=2), [QED], n_splits=5)


# --- the estimator: ranking per fold, calibration pooled --------------------------------------


def test_a_constant_predictor_scores_chance_not_the_pooling_artifact(make_table):
    """Regression: pooling the out-of-fold predictions of a constant predictor ranks molecules by
    their fold's training prevalence, which anti-correlates with the fold's own prevalence and
    gave a pooled ROC-AUC far below 0.5. Ranking metrics are therefore averaged over folds."""
    table = make_table(n=200, signal=0.0, n_groups=40)
    result = run_cv(table, [PrevalenceMethod()], n_splits=5, n_boot=20, seed=0)
    prevalence = result.methods["prevalence"]
    assert len(set(np.round(prevalence.rank, 12))) > 1  # the folds really do disagree ...
    from molcompat.benchmark.metrics import roc_auc

    assert roc_auc(table.y, prevalence.rank) < 0.5  # ... so a pooled AUC would be below chance
    assert prevalence.estimate["roc_auc"] == 0.5  # while the estimate is exactly chance
    low, high = prevalence.estimate_ci["roc_auc"]
    assert low == high == 0.5


def test_estimates_are_fold_means_for_ranking_and_pooled_for_calibration(informative):
    from molcompat.benchmark.metrics import brier_score, log_loss

    result = run_cv(informative, [QED], n_splits=4, n_boot=5)
    qed = result.methods["qed"]
    summary = qed.fold_summary()
    for metric in ("roc_auc", "pr_auc", "pr_auc_neg"):
        assert qed.estimate[metric] == pytest.approx(summary[metric]["mean"])
    assert qed.estimate["brier"] == pytest.approx(brier_score(informative.y, qed.prob))
    assert qed.estimate["log_loss"] == pytest.approx(log_loss(informative.y, qed.prob))


def test_the_bootstrap_resamples_within_folds_so_every_fold_keeps_its_share(informative):
    folds = scaffold_kfold(informative.groups, 4, seed=0, labels=informative.y)
    seen = list(cv._fold_resamples(informative.groups, folds, 5, 0))
    assert len(seen) == 5
    for draw in seen:
        for fold, resampled in zip(folds, draw, strict=True):
            assert set(resampled) <= set(fold)  # never borrows a molecule from another fold
            groups = {informative.groups[i] for i in resampled}
            assert groups <= {informative.groups[i] for i in fold}
    again = list(cv._fold_resamples(informative.groups, folds, 5, 0))
    assert all(
        np.array_equal(a, b)
        for first, second in zip(seen, again, strict=True)
        for a, b in zip(first, second, strict=True)
    )
