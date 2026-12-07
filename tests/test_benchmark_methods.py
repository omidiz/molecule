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


FAST = {"l2_grid": (0.1, 0.01), "inner_splits": 2}


def test_formula_method_learns_the_signal_and_reports_what_it_chose(make_table):
    train, test = split(make_table(n=400, signal=2.0))
    fitted = FormulaMethod(**FAST).fit(train, 0)
    p = fitted.predict(test)
    assert p.shape == (len(test),) and np.nanmin(p) >= 0 and np.nanmax(p) <= 1
    assert roc_auc(test.y, np.nan_to_num(p, nan=0.5)) > 0.7
    assert fitted.info["l2"] in (0.1, 0.01)
    assert set(fitted.info["l2_inner_log_loss"]) == {"0.1", "0.01"}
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
