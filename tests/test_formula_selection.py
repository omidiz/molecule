"""Choosing the formula's hyperparameters on a rare-class task (the Step 4 v2 regression).

Step 4 v2 chose the settings by the pooled out-of-fold LOG LOSS. With ~7% incompatible molecules
the log loss of every candidate is dominated by the base rate: differences are a few thousandths
of a nat, mostly noise, and the winner is often the flattest formula, which ranks worst. The
selection now ranks candidates by the mean inner-fold ROC-AUC and recalibrates the probability
link separately; everything here uses training rows only."""

import math

import numpy as np
import pytest

from molcompat.benchmark.methods import (
    FormulaMethod,
    InnerSelection,
    fit_platt,
    inner_cv_oof,
    select_by_inner_cv,
    select_candidate,
)
from molcompat.benchmark.metrics import log_loss, roc_auc
from molcompat.formula import CompatibilityFormula
from molcompat.formula.desirability import Sigmoid
from molcompat.formula.model import formula_from_terms


def rare_table(make_table, n=480, seed=3):
    """A rare-class table (about 8% incompatible): low QED makes a negative likelier."""
    table = make_table(n=n, seed=seed, signal=1.0, n_groups=160)
    rng = np.random.default_rng(seed + 1000)  # not the table's own stream (that one drew qed)
    qed = table.X[:, table.names.index("chemistry.qed")]
    p_negative = 0.24 * (1.0 - qed) ** 2  # mean 0.24 / 3 = 0.08
    table.y[:] = (rng.random(len(qed)) >= p_negative).astype(float)
    return table


class FlatOrRanker:
    """Two candidates: ``flat`` (the base rate, AUC 0.5, the best log loss on a rare class) and
    ``ranker`` (orders by QED, but over-confident, so its log loss is worse)."""

    def __call__(self, candidate, sub_train, sub_test):
        if candidate == "flat":
            return np.full(len(sub_test), sub_train.y.mean())
        qed = sub_test.X[:, sub_test.names.index("chemistry.qed")]
        return 1.0 / (1.0 + np.exp(-(4.0 + 9.0 * (qed - 0.5))))  # steep: confident and noisy


def test_log_loss_picks_the_flat_candidate_and_auc_picks_the_ranker(make_table):
    table = rare_table(make_table)
    assert 0.03 < 1 - table.y.mean() < 0.15  # a rare class
    cands = ["flat", "ranker"]
    by_loss = select_candidate(table, cands, FlatOrRanker(), folds=3, seed=0, criterion="log_loss")
    by_auc = select_candidate(table, cands, FlatOrRanker(), folds=3, seed=0, criterion="auc")
    assert isinstance(by_loss, InnerSelection)
    assert cands[by_loss.index] == "flat" and by_loss.criterion == "log_loss"  # the v2 behaviour
    assert cands[by_auc.index] == "ranker" and by_auc.criterion == "auc"
    assert by_auc.aucs[0] == pytest.approx(0.5) and by_auc.aucs[1] > 0.55
    assert by_auc.log_losses[0] < by_auc.log_losses[1]  # the log loss really does prefer flat
    assert by_auc.oof.shape == (2, len(table))


def test_the_legacy_helper_keeps_selecting_by_log_loss(make_table):
    table = rare_table(make_table)
    index, losses = select_by_inner_cv(table, ["flat", "ranker"], FlatOrRanker(), folds=3, seed=0)
    assert index == 0 and losses is not None and losses[0] < losses[1]
    assert select_by_inner_cv(table, ["only"], FlatOrRanker(), folds=3, seed=0) == (0, None)


def test_auc_ties_go_to_the_lower_log_loss_then_to_the_earlier_candidate(make_table):
    table = rare_table(make_table)

    def same_ranking(candidate, sub_train, sub_test):  # one ranking at three confidences
        qed = sub_test.X[:, sub_test.names.index("chemistry.qed")]
        scale = {"sharp": 8.0, "mild": 1.0, "mild_again": 1.0}[candidate]
        return 1.0 / (1.0 + np.exp(-(3.0 + scale * (qed - 0.5))))

    chosen = select_candidate(
        table, ["sharp", "mild", "mild_again"], same_ranking, folds=3, seed=0, criterion="auc"
    )
    assert chosen.aucs[0] == pytest.approx(chosen.aucs[1])
    assert chosen.index == 1  # equal AUC and equal log loss between 1 and 2: the earlier one


def test_a_too_small_training_set_cannot_be_split_and_the_caller_is_told(make_table):
    tiny = make_table(n=6, seed=0, n_groups=1)  # one scaffold group cannot make 3 folds
    assert select_candidate(tiny, ["a", "b"], FlatOrRanker(), folds=3, seed=0) is None
    assert inner_cv_oof(tiny, ["a", "b"], FlatOrRanker(), folds=3, seed=0) is None
    with pytest.raises(ValueError, match="criterion"):
        select_candidate(tiny, ["a"], FlatOrRanker(), folds=3, seed=0, criterion="loss")


def test_without_a_fold_holding_both_classes_auc_falls_back_to_log_loss(make_table):
    table = make_table(n=240, seed=0)
    table.y[:] = 1.0
    table.y[0] = 0.0  # one negative: at most one inner fold can contain both classes
    chosen = select_candidate(
        table, ["flat", "ranker"], FlatOrRanker(), folds=3, seed=0, criterion="auc"
    )
    if all(a is None for a in chosen.aucs):
        assert chosen.criterion == "log_loss"
    else:  # that single fold decided: no fallback needed
        assert chosen.criterion == "auc"


# --- Platt scaling of the probability link -----------------------------------------------------


def test_platt_recovers_a_known_logit_map_and_improves_overconfident_predictions():
    rng = np.random.default_rng(0)
    z = rng.normal(size=4000)
    p_raw = 1.0 / (1.0 + np.exp(-(4.0 * z)))  # over-confident by a factor of 4
    y = (rng.random(4000) < 1.0 / (1.0 + np.exp(-(-1.0 + z)))).astype(float)
    alpha, beta = fit_platt(p_raw, y)
    assert alpha == pytest.approx(-1.0, abs=0.15) and beta == pytest.approx(0.25, abs=0.05)
    logit = np.log(p_raw / (1 - p_raw))
    calibrated = 1.0 / (1.0 + np.exp(-(alpha + beta * logit)))
    assert log_loss(y, calibrated) < log_loss(y, p_raw) - 0.1
    assert roc_auc(y, calibrated) == pytest.approx(roc_auc(y, p_raw))  # monotone: same ranking


@pytest.mark.parametrize(
    "p, y",
    [
        (np.full(50, 0.3), np.tile([0.0, 1.0], 25)),  # constant predictions
        (np.linspace(0.1, 0.9, 50), np.ones(50)),  # one class
        (np.linspace(0.1, 0.9, 3), np.array([0.0, 1.0, 0.0])),  # too few rows
    ],
)
def test_platt_declines_when_it_cannot_help(p, y):
    assert fit_platt(p, y) is None


def test_platt_refuses_to_reverse_an_anti_predictive_ranking():
    rng = np.random.default_rng(1)
    p = rng.uniform(0.05, 0.95, 2000)
    y = (rng.random(2000) < 1 - p).astype(float)  # higher p means LESS likely positive
    assert fit_platt(p, y) is None


def test_platt_ignores_non_finite_predictions():
    rng = np.random.default_rng(2)
    p = rng.uniform(0.05, 0.95, 600)
    y = (rng.random(600) < p).astype(float)
    p[::7] = np.nan
    alpha, beta = fit_platt(p, y)
    assert math.isfinite(alpha) and beta > 0


# --- the link slope of the formula ---------------------------------------------------------------


def toy_formula(**kwargs):
    return formula_from_terms({"chemistry": [("qed", Sigmoid(0.5, 8.0))]}).__class__(
        formula_from_terms({"chemistry": [("qed", Sigmoid(0.5, 8.0))]}).layers, **kwargs
    )


def test_slope_one_is_exactly_the_original_link_and_other_slopes_are_monotone():
    columns = {"chemistry.qed": np.array([0.05, 0.2, 0.5, 0.8, 0.99])}
    base = toy_formula(baseline_log_odds=1.5)
    total = base.score_columns(columns)
    r = math.exp(1.5)
    assert np.array_equal(base.probability_columns(columns), r * total / (1 + r * total))
    steep = base.with_link(0.5, 2.0)
    p = steep.probability_columns(columns)
    assert np.allclose(p, 1 / (1 + np.exp(-(0.5 + 2.0 * np.log(total)))))
    assert np.array_equal(np.argsort(p), np.argsort(total))  # the ranking is the total's
    assert base.with_link(1.5, 1.0).probability_columns(columns) == pytest.approx(
        base.probability_columns(columns)
    )


def test_a_zero_total_has_probability_zero_under_any_slope():
    columns = {"chemistry.qed": np.array([0.0, 1.0])}
    formula = formula_from_terms({"chemistry": [("qed", Sigmoid(0.5, 400.0))]}).with_link(1.0, 0.5)
    p = formula.probability_columns(columns)
    assert p[0] == pytest.approx(0.0, abs=1e-9) and 0 < p[1] < 1


def test_the_link_slope_round_trips_and_old_documents_default_to_one(tmp_path):
    formula = toy_formula(baseline_log_odds=0.7).with_link(0.9, 0.6)
    data = formula.to_dict()
    assert data["link_slope"] == 0.6 and data["baseline_log_odds"] == 0.9
    again = CompatibilityFormula.from_dict(data)
    assert again.link_slope == 0.6 and again.baseline_log_odds == 0.9
    assert "link_slope" not in toy_formula(baseline_log_odds=0.7).to_dict()  # unchanged files
    old = toy_formula(baseline_log_odds=0.7).to_dict()
    assert CompatibilityFormula.from_dict(old).link_slope == 1.0
    path = formula.save(tmp_path / "f.json")
    assert CompatibilityFormula.load(path).link_slope == 0.6


@pytest.mark.parametrize("slope", [0.0, -1.0, math.nan, math.inf])
def test_a_bad_link_slope_is_refused(slope):
    with pytest.raises(ValueError, match="link_slope"):
        toy_formula(baseline_log_odds=0.0, link_slope=slope)


def test_a_slope_needs_a_baseline_offset():
    with pytest.raises(ValueError, match="needs baseline_log_odds"):
        toy_formula(link_slope=2.0)


# --- the fitted method ---------------------------------------------------------------------------

FAST = dict(l2_grid=(0.03, 0.001), weight_penalties=(1.0,), directions=("strict",))


def test_calibration_keeps_the_formula_ranking_and_records_what_it_did(make_table):
    table = rare_table(make_table, n=480)
    cut = int(len(table) * 0.7)
    train, test = table.subset(range(cut)), table.subset(range(cut, len(table)))
    raw = FormulaMethod(**FAST).fit(train, 0)  # calibration is opt-in
    cal = FormulaMethod(calibrate=True, **FAST).fit(train, 0)
    assert raw.info["calibration"] is None and cal.info["calibration"] is not None
    assert cal.info["l2"] == raw.info["l2"]  # calibration never changes the selection
    p_raw, p_cal = raw.predict(test), cal.predict(test)
    assert np.array_equal(np.argsort(p_raw, kind="stable"), np.argsort(p_cal, kind="stable"))
    assert roc_auc(test.y, p_raw) == pytest.approx(roc_auc(test.y, p_cal))
    assert cal.info["calibration"]["beta"] > 0
    assert not np.allclose(p_raw, p_cal)
    assert set(cal.info["inner_auc"]) == set(cal.info["inner_log_loss"])
    # the default link is the identity one (Step 4 v1), where log loss separates flat from
    # informative formulas; an earlier version of this test expected "auc" because it ran under
    # the baseline link, which is no longer the default (see the next tests)
    assert cal.info["selection"] == "log_loss"


def test_the_default_is_the_identity_link_and_the_baseline_link_selects_by_auc(make_table):
    table = rare_table(make_table, n=480)
    default, baseline = FormulaMethod(**FAST), FormulaMethod(baseline=True, **FAST)
    assert default.baseline is False and default.criterion == "log_loss"
    assert baseline.criterion == "auc"  # the free offset makes log loss flat: rank by AUC
    fitted = default.fit(table, 0)
    assert fitted.info["fit"]["baseline_log_odds"] is None  # shapes fitted under P = total
    # no recalibration by default (it made log loss and ECE worse on the identity link) ...
    assert fitted.info["calibration"] is None
    assert "baseline_log_odds" not in fitted.info["formula"]  # to_dict omits an absent link
    # ... but opt-in it maps the total to sigmoid(alpha + beta*log total)
    cal = FormulaMethod(calibrate=True, **FAST).fit(table, 0).info
    assert cal["formula"]["baseline_log_odds"] == pytest.approx(cal["calibration"]["alpha"])
    assert cal["formula"]["link_slope"] == pytest.approx(cal["calibration"]["beta"])
    other = baseline.fit(table, 0)
    assert other.info["selection"] == "auc"
    assert other.info["fit"]["baseline_log_odds"] is not None


def test_selection_can_be_switched_back_to_log_loss_to_reproduce_step4_v2(make_table):
    table = rare_table(make_table, n=480)
    fitted = FormulaMethod(selection="log_loss", baseline=True, calibrate=False, **FAST).fit(
        table, 0
    )
    assert fitted.info["selection"] == "log_loss" and fitted.info["calibration"] is None
    assert FormulaMethod().selection == "auto" and FormulaMethod().calibrate is False
    assert FormulaMethod().anchor is True and FormulaMethod().anchor_z == 2.0


# --- ablations: the same formula without a feature group --------------------------------------


def test_exclude_drops_a_feature_group_from_the_spec_and_the_fit(make_table):
    table = rare_table(make_table, n=300)
    assert any(n.startswith("physics.") for n in table.names)
    full = FormulaMethod(**FAST).fit(table, 0)
    ablated = FormulaMethod(exclude=("physics.",), **FAST).fit(table, 0)
    used = {t["feature"] for layer in full.info["formula"]["layers"] for t in layer["features"]}
    left = {t["feature"] for layer in ablated.info["formula"]["layers"] for t in layer["features"]}
    assert any(f.startswith("rdkit_strain") for f in used)
    assert left and left < used and not any(f.startswith("rdkit_strain") for f in left)
    assert {layer["name"] for layer in ablated.info["formula"]["layers"]} == {"chemistry"}
    with pytest.raises(ValueError, match="leaves no feature"):
        FormulaMethod(exclude=("chemistry.", "physics."), **FAST).fit(table, 0)


def test_the_ablation_methods_are_named_and_exclude_what_their_name_says():
    from molcompat.benchmark.methods import build_methods

    by_name = {
        m.name: m
        for m in build_methods(["formula", "formula-no-physics", "formula-no-metabolites"])
    }
    assert by_name["formula"].exclude == ()
    assert by_name["formula-no-physics"].exclude == ("physics.",)
    assert by_name["formula-no-metabolites"].exclude == ("chemistry.metabolite_",)
    assert by_name["formula-no-physics"].baseline is False  # same link and grid as `formula`


# --- the incumbent anchor: switch away from the Step 4 v1 setting only on clear evidence ------


class Scaled:
    """A fixed ranking (QED) at a chosen sharpness: ``base`` is the incumbent, ``better`` is
    closer to the truth than it, ``noisy`` is a little closer but with a large per-row jitter (a
    gain that a single draw cannot tell from luck), ``worse`` is too sharp."""

    SETTING = {"base": (2.0, 0.0), "better": (4.0, 0.0), "noisy": (2.6, 0.4), "worse": (9.0, 0.0)}

    def __call__(self, candidate, sub_train, sub_test):
        qed = sub_test.X[:, sub_test.names.index("chemistry.qed")]
        slope, jitter = self.SETTING[candidate]
        noise = np.random.default_rng(5).normal(0.0, jitter, len(sub_test))
        return 1.0 / (1.0 + np.exp(-(2.0 + slope * (qed - 0.5) + noise)))


def informative_table(make_table, n=1200):
    """Labels drawn from exactly the 'better' candidate's probabilities: it truly is best."""
    table = make_table(n=n, seed=11, n_groups=400)
    rng = np.random.default_rng(99)
    qed = table.X[:, table.names.index("chemistry.qed")]
    table.y[:] = (rng.random(n) < 1.0 / (1.0 + np.exp(-(2.0 + 4.0 * (qed - 0.5))))).astype(float)
    return table


def test_a_tiny_advantage_does_not_displace_the_incumbent(make_table):
    table = informative_table(make_table)
    cands = ["base", "noisy"]
    free = select_candidate(table, cands, Scaled(), folds=3, seed=0, criterion="log_loss")
    anchored = select_candidate(
        table, cands, Scaled(), folds=3, seed=0, criterion="log_loss", anchor=0
    )
    # the premise: the plain minimum picks 'noisy' (its pooled log loss is lower by luck and a
    # little real gain), but its per-row advantage is within one standard error, so the anchor
    # keeps the incumbent
    assert free.index == 1 and free.log_losses[1] < free.log_losses[0]
    assert anchored.index == 0 and anchored.anchored is True and free.anchored is False


def test_a_clear_advantage_displaces_the_incumbent(make_table):
    table = informative_table(make_table)
    cands = ["base", "better"]
    chosen = select_candidate(
        table, cands, Scaled(), folds=3, seed=0, criterion="log_loss", anchor=0
    )
    assert chosen.index == 1 and chosen.anchored is False
    assert chosen.log_losses[1] < chosen.log_losses[0]
    # the same evidence with an unreachable threshold keeps the incumbent
    strict = select_candidate(
        table, cands, Scaled(), folds=3, seed=0, criterion="log_loss", anchor=0, anchor_z=1e6
    )
    assert strict.index == 0 and strict.anchored is True


def test_the_anchor_is_ignored_when_it_already_wins_or_selection_is_by_auc(make_table):
    table = informative_table(make_table)
    won = select_candidate(
        table, ["better", "worse"], Scaled(), folds=3, seed=0, criterion="log_loss", anchor=0
    )
    assert won.index == 0 and won.anchored is False  # nothing to override
    by_auc = select_candidate(
        table, ["base", "better"], Scaled(), folds=3, seed=0, criterion="auc", anchor=0
    )
    assert by_auc.anchored is False  # AUC selection never anchors
    with pytest.raises(ValueError, match="not a candidate index"):
        select_candidate(
            table, ["base", "better"], Scaled(), folds=3, seed=0, criterion="log_loss", anchor=5
        )


def test_the_method_anchors_on_the_step4_v1_setting_when_the_grid_holds_it(make_table):
    from molcompat.benchmark.methods import ANCHOR, FormulaCandidate

    assert ANCHOR == FormulaCandidate(0.001, 1.0, "strict")
    method = FormulaMethod(**FAST)  # FAST's grid has l2 0.001, penalty 1, strict
    cands = method.candidates(_qed_spec())
    assert method.anchor_index(cands) == cands.index(ANCHOR)
    assert FormulaMethod(anchor=False, **FAST).anchor_index(cands) is None
    assert FormulaMethod(baseline=True, **FAST).anchor_index(cands) is None  # AUC selection
    no_anchor = FormulaMethod(l2_grid=(0.03,), weight_penalties=(1.0,), directions=("strict",))
    assert no_anchor.anchor_index(no_anchor.candidates(_qed_spec())) is None


def _qed_spec():
    from molcompat.formula import FeatureSpec, FormulaSpec

    return FormulaSpec((FeatureSpec("chemistry", "qed", "sigmoid", "up"),), gate="off")


def test_a_fit_records_whether_the_incumbent_was_kept(make_table):
    table = rare_table(make_table, n=480)
    fitted = FormulaMethod(**FAST).fit(table, 0)
    assert isinstance(fitted.info["anchored"], bool)
    off = FormulaMethod(anchor=False, **FAST).fit(table, 0)
    assert off.info["anchored"] is False
