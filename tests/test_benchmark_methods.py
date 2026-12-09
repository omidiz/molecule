import numpy as np
import pytest

from molcompat.benchmark.methods import (
    DEFAULT_METHODS,
    ColumnBaseline,
    FormulaMethod,
    GBMMethod,
    LogisticMethod,
    PrevalenceMethod,
    SymbolicMethod,
    build_methods,
    select_by_inner_cv,
)
from molcompat.benchmark.metrics import roc_auc
from molcompat.data.splits import scaffold_kfold
from molcompat.formula import CompatibilityFormula


def split(table, seed=1):
    """A scaffold train/test split of a table."""
    test = scaffold_kfold(table.groups, 4, seed=seed, labels=table.y)[0]
    train = np.setdiff1d(np.arange(len(table)), test)
    return table.subset(train), table.subset(test)


# --- baselines -------------------------------------------------------------------------------


def test_prevalence_predicts_the_training_rate_everywhere(make_table):
    train, test = split(make_table())
    fitted = PrevalenceMethod().fit(train, 0)
    assert np.allclose(fitted.predict(test), train.y.mean())
    assert roc_auc(test.y, fitted.predict(test)) == 0.5


def test_column_baselines_read_their_column_and_fill_gaps_with_the_training_median(make_table):
    table = make_table()
    train, test = split(table)
    qed = ColumnBaseline("qed", "chemistry.qed").fit(train, 0)
    assert np.array_equal(qed.predict(test), test.X[:, test.names.index("chemistry.qed")])
    cns = ColumnBaseline("cns_mpo4", "chemistry.cns_mpo4", scale=4.0).fit(train, 0)
    assert cns.predict(test).max() <= 1.0 + 1e-12
    gappy = test.subset(range(len(test)))
    gappy.X[0, gappy.names.index("chemistry.qed")] = np.nan
    assert qed.predict(gappy)[0] == pytest.approx(qed.info["median_fill"])


def test_a_baseline_without_its_column_says_which_layer_to_add(make_table):
    train, _ = split(make_table())
    with pytest.raises(ValueError, match="needs the feature 'nope.x'.*chemistry layer"):
        ColumnBaseline("x", "nope.x").fit(train, 0)


# --- inner cross-validation ------------------------------------------------------------------


def test_inner_cv_picks_the_candidate_with_the_best_out_of_fold_log_loss(make_table):
    table = make_table()

    def predict_fold(candidate, sub_train, sub_test):
        # candidate 1 is the informed one; the others are confidently wrong or uninformative
        return {0: np.full(len(sub_test), 0.5), 1: 0.2 + 0.6 * sub_test.y, 2: 1 - sub_test.y}[
            candidate
        ].clip(0.01, 0.99)

    best, losses = select_by_inner_cv(table, [0, 1, 2], predict_fold, folds=3, seed=0)
    assert best == 1 and losses[1] < losses[0] < losses[2]


def test_inner_cv_ties_go_to_the_first_candidate(make_table):
    table = make_table()
    best, losses = select_by_inner_cv(
        table, ["a", "b"], lambda c, tr, te: np.full(len(te), 0.5), folds=3, seed=0
    )
    assert best == 0 and losses[0] == losses[1]


def test_inner_cv_falls_back_when_the_training_set_cannot_be_split(make_table):
    table = make_table(n=12, n_groups=2)
    assert select_by_inner_cv(table, [1, 2], lambda c, tr, te: te.y, folds=3, seed=0) == (0, None)
    assert select_by_inner_cv(make_table(), [7], lambda c, tr, te: te.y, folds=3, seed=0) == (
        0,
        None,
    )


def test_inner_cv_never_sees_the_outer_test_rows(make_table):
    train, test = split(make_table())
    seen = set()

    def predict_fold(candidate, sub_train, sub_test):
        seen.update(sub_train.smiles + sub_test.smiles)
        return np.full(len(sub_test), 0.5)

    select_by_inner_cv(train, [0, 1], predict_fold, folds=3, seed=0)
    assert seen and not (seen & set(test.smiles))


# --- the formula -----------------------------------------------------------------------------


FAST = {
    "l2_grid": (0.1, 0.01),
    "weight_penalties": (1.0,),
    "directions": ("strict",),
    "inner_splits": 2,
}


def test_formula_method_learns_the_signal_and_reports_what_it_chose(make_table):
    train, test = split(make_table(n=400, signal=2.0))
    fitted = FormulaMethod(**FAST).fit(train, 0)
    p = fitted.predict(test)
    assert p.shape == (len(test),) and np.nanmin(p) >= 0 and np.nanmax(p) <= 1
    assert roc_auc(test.y, np.nan_to_num(p, nan=0.5)) > 0.7
    assert fitted.info["l2"] in (0.1, 0.01)
    assert fitted.info["weight_penalty"] == 1.0 and fitted.info["directions"] == "strict"
    assert set(fitted.info["inner_log_loss"]) == {
        "l2=0.1,weight_penalty=1,directions=strict",
        "l2=0.01,weight_penalty=1,directions=strict",
    }
    assert fitted.info["fit"]["n_samples"] == len(train)
    assert "chemistry.cns_mpo_clogp" not in fitted.info["formula"]["layers"]  # JSON-able dict
    assert fitted.info["features_without_default_shape"] == []


def test_formula_method_lists_features_it_has_no_default_shape_for(make_table):
    train, _ = split(make_table())
    renamed = type(train)(
        ("chemistry.qed", "chemistry.mystery"),
        train.X[:, [0, 2]],
        train.y,
        train.groups,
        train.n_vetoes,
    )
    fitted = FormulaMethod(**FAST).fit(renamed, 0)
    assert fitted.info["features_without_default_shape"] == ["chemistry.mystery"]


def test_hard_gate_evaluation_zeroes_vetoed_molecules(make_table):
    train, test = split(make_table(pains_rate=0.3))
    plain = FormulaMethod(**FAST).fit(train, 0).predict(test)
    hard = FormulaMethod(name="formula-hard", evaluate_gate="hard", **FAST).fit(train, 0)
    p = hard.predict(test)
    vetoed = test.n_vetoes > 0
    assert vetoed.any() and (p[vetoed] == 0).all()
    assert np.allclose(p[~vetoed], plain[~vetoed], equal_nan=True)


def test_formula_method_needs_scipy_and_says_so(make_table, monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "scipy.optimize", None)
    with pytest.raises(ImportError, match=r"molcompat\[fit\]"):
        FormulaMethod().check_available()


# --- ML references ---------------------------------------------------------------------------


def test_logistic_and_gbm_learn_the_signal_with_missing_and_constant_columns(make_table):
    pytest.importorskip("sklearn")
    table = make_table(n=400, signal=2.0)
    train, test = split(table)
    train.X[:, train.names.index("chemistry.mw")] = 5.0  # constant in training
    train.X[:5, train.names.index("chemistry.clogp")] = np.nan
    for method, key in ((LogisticMethod(), "C"), (GBMMethod(), "max_depth")):
        fitted = method.fit(train, 0)
        p = fitted.predict(test)
        assert np.isfinite(p).all() and 0 <= p.min() and p.max() <= 1
        assert roc_auc(test.y, p) > 0.7
        assert key in fitted.info


def test_logistic_reports_its_largest_coefficients_and_drops_dead_columns(make_table):
    pytest.importorskip("sklearn")
    train, _ = split(make_table(n=400, signal=2.0))
    train.X[:, train.names.index("chemistry.mw")] = 5.0
    info = LogisticMethod().fit(train, 0).info
    assert "chemistry.qed" in info["largest_coefficients"]
    assert "chemistry.mw" not in info["largest_coefficients"]
    assert info["n_features"] == len(train.names) - 1


def test_gbm_is_deterministic_for_a_seed(make_table):
    pytest.importorskip("sklearn")
    train, test = split(make_table())
    a = GBMMethod().fit(train, 3).predict(test)
    b = GBMMethod().fit(train, 3).predict(test)
    assert np.array_equal(a, b)


def test_missing_sklearn_is_reported_with_an_install_hint(monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "sklearn", None)
    for method in (LogisticMethod(), GBMMethod()):
        with pytest.raises(ImportError, match=r"molcompat\[ml\]"):
            method.check_available()
    with pytest.raises(ImportError, match=r"molcompat\[ml\]"):
        build_methods(["logreg"])


# --- symbolic --------------------------------------------------------------------------------


class MeanFake:
    def fit(self, X, y):
        self.w = np.linalg.lstsq(np.column_stack([X, np.ones(len(X))]), y, rcond=None)[0]

    def predict(self, X):
        return np.column_stack([X, np.ones(len(X))]) @ self.w

    equation = "fake"


def test_symbolic_method_uses_the_injected_regressor_and_names_its_variables(make_table):
    train, test = split(make_table(n=400, signal=2.0))
    fitted = SymbolicMethod(factory=MeanFake, max_features=3).fit(train, 0)
    assert fitted.info["equation"] == "fake" and len(fitted.info["variables"]) == 3
    assert set(fitted.info["variables"].values()) <= set(train.names)
    assert roc_auc(test.y, fitted.predict(test)) > 0.7


def test_symbolic_method_without_pysr_fails_early_with_the_hint(monkeypatch):
    from molcompat.formula import symbolic

    monkeypatch.setattr(symbolic, "pysr_available", lambda: False)
    with pytest.raises(ImportError, match=r"molcompat\[symbolic\]"):
        build_methods(["symbolic"])
    SymbolicMethod(factory=MeanFake).check_available()  # an injected regressor needs no PySR


# --- registry --------------------------------------------------------------------------------


def test_build_methods_default_set_and_names():
    pytest.importorskip("sklearn")
    methods = build_methods()
    assert [m.name for m in methods] == list(DEFAULT_METHODS)
    kinds = {m.name: m.kind for m in methods}
    assert kinds["qed"] == kinds["cns_mpo4"] == "score" and kinds["formula"] == "probability"


def test_build_methods_rejects_unknown_and_duplicate_names():
    with pytest.raises(ValueError, match=r"unknown method\(s\) \['magic'\]"):
        build_methods(["qed", "magic"])
    with pytest.raises(ValueError, match="unique"):
        build_methods(["qed", "qed"])


# --- the formula's hyperparameter grid ------------------------------------------------------


def qed_spec():
    from molcompat.formula import FeatureSpec, FormulaSpec

    return FormulaSpec((FeatureSpec("chemistry", "qed", "sigmoid", "up"),), gate="off")


def test_the_default_l2_grid_brackets_the_value_step4_chose_and_has_no_flat_end():
    from molcompat.benchmark.methods import DEFAULT_L2_GRID, LEGACY_L2_GRID

    assert list(DEFAULT_L2_GRID) == sorted(DEFAULT_L2_GRID, reverse=True)  # ties -> regularized
    # Step 4 v1 always chose 0.001 (the old grid's smallest value): the grid must reach below it.
    assert min(DEFAULT_L2_GRID) <= 1e-4 < 1e-3 < max(DEFAULT_L2_GRID)
    # The old expectation (``max(grid) >= 0.1``) was wrong: a strength of 0.01 already flattens
    # every feature, and in the Step 4 v2 run the inner CV picked 0.1 in 3 of 10 clintox folds
    # (fold ROC-AUC 0.53-0.56) on log-loss differences of a few thousandths of a nat. No default
    # candidate is flatter than 0.01; the v2 grid stays available to reproduce that run.
    assert max(DEFAULT_L2_GRID) <= 0.01
    assert LEGACY_L2_GRID == (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)
    n_default = len(FormulaMethod().candidates(qed_spec()))
    assert n_default == len(DEFAULT_L2_GRID) * 2 * 2  # x weight penalties x directions: 20, not 28


def test_candidates_are_ordered_most_regularized_first_and_skip_a_pointless_relaxation(make_table):
    from molcompat.benchmark.methods import FormulaCandidate
    from molcompat.formula import FeatureSpec, FormulaSpec

    method = FormulaMethod(l2_grid=(0.1, 0.01), weight_penalties=(1.0, 0.1))
    candidates = method.candidates(qed_spec())
    assert candidates[0] == FormulaCandidate(0.1, 1.0, "strict")
    assert [(c.l2, c.weight_penalty, c.directions) for c in candidates] == [
        (0.1, 1.0, "strict"),
        (0.1, 1.0, "free"),
        (0.1, 0.1, "strict"),
        (0.1, 0.1, "free"),
        (0.01, 1.0, "strict"),
        (0.01, 1.0, "free"),
        (0.01, 0.1, "strict"),
        (0.01, 0.1, "free"),
    ]
    only_bells = FormulaSpec((FeatureSpec("chemistry", "mw", "gaussian"),), gate="off")
    assert all(c.directions == "strict" for c in method.candidates(only_bells))  # nothing to free
    assert len(method.candidates(only_bells)) == 4
    with pytest.raises(ValueError, match="grid is empty"):
        FormulaMethod(l2_grid=()).candidates(qed_spec())


def test_the_inner_cv_chooses_free_directions_when_the_prior_points_the_wrong_way(make_table):
    train, test = split(make_table(n=600, signal=-2.0, n_groups=150))  # LOWER qed is better
    method = FormulaMethod(
        spec=qed_spec(), l2_grid=(0.01, 0.001), weight_penalties=(1.0,), inner_splits=3
    )
    fitted = method.fit(train, 0)
    assert fitted.info["directions"] == "free"
    assert roc_auc(test.y, fitted.predict(test)) > 0.65
    strict = FormulaMethod(
        spec=qed_spec(),
        l2_grid=(0.01, 0.001),
        weight_penalties=(1.0,),
        directions=("strict",),
        inner_splits=3,
    ).fit(train, 0)
    assert roc_auc(test.y, strict.predict(test)) < 0.55  # held to the wrong sign, it cannot rank


def test_formula_method_predicts_the_formula_probability_and_reports_every_candidate(make_table):
    train, test = split(make_table(n=400, signal=2.0))
    fitted = FormulaMethod(**FAST).fit(train, 0)
    formula = CompatibilityFormula.from_dict(fitted.info["formula"])
    expected = formula.probability_columns(test.columns(), test.n_vetoes)
    assert np.allclose(fitted.predict(test), expected, equal_nan=True)
    # The default is the identity link (Step 4 v1: P = total), not recalibrated. An earlier
    # version of this test expected the baseline link to be the default (Step 4 v2), the link
    # that lost ~0.05 ROC-AUC on the rare-class tasks.
    assert fitted.info["fit"]["baseline_log_odds"] is None and fitted.info["calibration"] is None
    assert formula.baseline_log_odds is None and formula.link_slope == 1.0
    # opt-in recalibration: ``fit`` reports the raw fit, the formula carries sigmoid(a + b*log t)
    cal = FormulaMethod(calibrate=True, **FAST).fit(train, 0)
    calibration = cal.info["calibration"]
    assert calibration is not None and calibration["beta"] > 0
    cal_formula = CompatibilityFormula.from_dict(cal.info["formula"])
    assert cal_formula.baseline_log_odds == pytest.approx(calibration["alpha"])
    assert cal_formula.link_slope == pytest.approx(calibration["beta"])
    baseline = FormulaMethod(baseline=True, calibrate=False, **FAST).fit(train, 0)
    assert baseline.info["fit"]["baseline_log_odds"] is not None
    on_baseline = CompatibilityFormula.from_dict(baseline.info["formula"])
    assert on_baseline.baseline_log_odds == pytest.approx(baseline.info["fit"]["baseline_log_odds"])
    assert on_baseline.link_slope == 1.0


def test_evaluate_judges_a_calibrated_formula_by_its_probability_not_its_index(make_table):
    """Regression: `evaluate` used the formula's total as the probability, so a formula whose link
    is not the identity (baseline odds, or a calibrated slope) was judged on the wrong scale."""
    from molcompat.benchmark.metrics import brier_score
    from molcompat.benchmark.pipeline import evaluate

    train, test = split(make_table(n=500, signal=2.0, n_groups=120))
    method = FormulaMethod(calibrate=True, **FAST).fit(train, 0)
    formula = CompatibilityFormula.from_dict(method.info["formula"])
    assert formula.baseline_log_odds is not None  # calibrated: P is not the total
    result = evaluate(formula, test, n_boot=5, seed=0)
    pooled = FormulaMethod(calibrate=True, **FAST).fit(train, 0).predict(test)
    assert result["metrics"]["formula"]["brier"]["value"] == pytest.approx(
        brier_score(test.y, np.nan_to_num(pooled, nan=float(test.y.mean())))
    )
    # a formula with the identity link IS its total (the original model): judged as before
    identity = CompatibilityFormula.from_dict(FormulaMethod(**FAST).fit(train, 0).info["formula"])
    assert identity.baseline_log_odds is None
    index = np.nan_to_num(
        identity.score_columns(test.columns(), test.n_vetoes), nan=float(test.y.mean())
    )
    assert evaluate(identity, test, n_boot=5, seed=0)["metrics"]["formula"]["brier"][
        "value"
    ] == pytest.approx(brier_score(test.y, index))
