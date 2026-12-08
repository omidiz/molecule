import math

import numpy as np
import pytest

from molcompat.formula import (
    CompatibilityFormula,
    FeatureSpec,
    FeatureTerm,
    FormulaFitter,
    FormulaSpec,
    Gaussian,
    LayerTerm,
    Sigmoid,
    VetoGate,
)

# --- helpers -------------------------------------------------------------------------------


LINKS = ["identity", "baseline"]
TRUE_BASELINE_LOG_ODDS = 2.0  # baseline odds of ~7.4: a total of 1 means p ~ 0.88


def sample(formula: CompatibilityFormula, columns, n_vetoes=None, seed=0):
    """Labels drawn as Bernoulli(P(compatible)): data a perfectly specified model would produce
    (the total itself under the identity link, the odds link when the formula has a baseline)."""
    p = formula.probability_columns(columns, n_vetoes)
    return (np.random.default_rng(seed).random(len(p)) < p).astype(float), p


def true_formula(gate=None, link="identity"):
    return CompatibilityFormula(
        (
            LayerTerm(
                "chem",
                (
                    FeatureTerm("up", Sigmoid(-0.5, 2.5), 2.0),
                    FeatureTerm("mid", Gaussian(0.4, 1.2), 1.0),
                ),
                weight=2.0,
            ),
            LayerTerm("phys", (FeatureTerm("down", Sigmoid(0.8, -3.0)),), weight=1.0),
        ),
        gate or VetoGate(),
        baseline_log_odds=TRUE_BASELINE_LOG_ODDS if link == "baseline" else None,
    )


def features(n, seed=1, noise_columns=0):
    rng = np.random.default_rng(seed)
    cols = {name: rng.normal(size=n) for name in ("chem.up", "chem.mid", "phys.down")}
    for i in range(noise_columns):
        cols[f"junk.n{i}"] = rng.normal(size=n)
    return cols


FULL_SPEC = FormulaSpec(
    (
        FeatureSpec("chem", "up", "sigmoid", "up"),
        FeatureSpec("chem", "mid", "gaussian"),
        FeatureSpec("phys", "down", "sigmoid", "down"),
    ),
    gate="off",
)

# --- exact gradients -----------------------------------------------------------------------


def numeric_gradient(problem, theta, eps=1e-6):
    grad = np.zeros_like(theta)
    for i in range(len(theta)):
        up, down = theta.copy(), theta.copy()
        up[i] += eps
        down[i] -= eps
        grad[i] = (problem.loss_and_grad(up)[0] - problem.loss_and_grad(down)[0]) / (2 * eps)
    return grad


@pytest.mark.parametrize("gate", ["off", "soft"])
@pytest.mark.parametrize("class_weight", [None, "balanced"])
@pytest.mark.parametrize("l2", [0.0, 0.05])
@pytest.mark.parametrize(("baseline", "weight_penalty"), [(False, 1.0), (True, 1.0), (True, 0.1)])
def test_analytic_gradient_matches_finite_differences(
    gate, class_weight, l2, baseline, weight_penalty
):
    """The hand-derived gradient covers every shape, direction, fixed terms, two layers with
    missing values, class weights, the gate and the penalty."""
    rng = np.random.default_rng(3)
    n = 120
    cols = {
        "a.up": rng.normal(size=n),
        "a.down": rng.normal(size=n),
        "a.free": rng.normal(size=n),
        "a.bell": rng.normal(size=n),
        "a.pinned": rng.normal(size=n),
        "b.bell": rng.normal(size=n) * 3 + 1,
        "b.free": rng.normal(size=n),
    }
    for key in ("a.down", "b.bell", "b.free"):  # patchy data, one layer missing for some rows
        cols[key][rng.random(n) < 0.3] = np.nan
    cols["b.bell"][:15] = np.nan
    cols["b.free"][:15] = np.nan
    y = (rng.random(n) < 0.7).astype(float)
    vetoes = (rng.random(n) < 0.2).astype(float) + (rng.random(n) < 0.05)
    spec = FormulaSpec(
        (
            FeatureSpec("a", "up", "sigmoid", "up"),
            FeatureSpec("a", "down", "sigmoid", "down"),
            FeatureSpec("a", "free", "sigmoid", "free"),
            FeatureSpec("a", "bell", "gaussian"),
            FeatureSpec("a", "pinned", "gaussian", fixed=Gaussian(0.2, 1.3)),
            FeatureSpec("b", "bell", "gaussian"),
            FeatureSpec("b", "free", "sigmoid", "free"),
        ),
        gate=gate,
    )
    problem = FormulaFitter(
        spec,
        l2=l2,
        class_weight=class_weight,
        baseline=baseline,
        weight_penalty=weight_penalty,
    ).problem(cols, y, vetoes)
    for trial in range(3):
        theta = problem.initial_theta() + np.random.default_rng(trial).normal(0, 0.4, problem.size)
        _, analytic = problem.loss_and_grad(theta)
        numeric = numeric_gradient(problem, theta)
        assert np.allclose(analytic, numeric, rtol=1e-4, atol=1e-7), np.abs(
            analytic - numeric
        ).max()


# --- recovering a known model --------------------------------------------------------------


@pytest.mark.parametrize("link", LINKS)
def test_recovers_a_known_formula_from_data_it_generated(link):
    truth = true_formula(link=link)
    cols = features(30000)
    y, p_true = sample(truth, cols)
    fitter = FormulaFitter(FULL_SPEC, l2=1e-4, baseline=link == "baseline")
    fitted = fitter.fit(cols, y).formula

    p_fit = fitted.probability_columns(cols)
    assert np.mean(np.abs(p_fit - p_true)) < 0.02  # same probabilities, which is what matters
    by_key = {t.feature: t for layer in fitted.layers for t in layer.features}
    up, mid, down = (
        by_key["up"].desirability,
        by_key["mid"].desirability,
        by_key["down"].desirability,
    )
    assert isinstance(up, Sigmoid) and up.slope > 0 and up.midpoint == pytest.approx(-0.5, abs=0.3)
    assert (
        isinstance(down, Sigmoid)
        and down.slope < 0
        and down.midpoint == pytest.approx(0.8, abs=0.3)
    )
    assert isinstance(mid, Gaussian) and mid.center == pytest.approx(0.4, abs=0.25)
    # log loss close to the best any model can do on these labels (the true model's)
    best = -np.mean(y * np.log(p_true) + (1 - y) * np.log1p(-p_true))
    assert fitter.fit(cols, y).report.log_loss < best + 0.01
    assert (fitted.baseline_log_odds is not None) == (link == "baseline")


def test_beats_the_base_rate_and_reports_a_converged_fit():
    cols = features(2000)
    y, _ = sample(true_formula(), cols)
    result = FormulaFitter(FULL_SPEC).fit(cols, y)
    rate = y.mean()
    base = -(rate * math.log(rate) + (1 - rate) * math.log(1 - rate))
    assert result.report.log_loss < base - 0.03
    assert result.report.converged and result.report.iterations > 0
    assert (result.report.n_samples, result.report.n_positive) == (2000, int(y.sum()))
    assert result.formula.meta["fit"]["l2"] == 0.01


def test_informative_features_and_layers_get_more_weight_than_noise():
    n = 6000
    rng = np.random.default_rng(5)
    signal = rng.normal(size=n)
    y = (rng.random(n) < 1 / (1 + np.exp(-(3 * signal + 1)))).astype(float)
    cols = {
        "good.signal": signal,
        "good.noise": rng.normal(size=n),
        "bad.noise": rng.normal(size=n),
    }
    spec = FormulaSpec(
        (
            FeatureSpec("good", "signal", "sigmoid", "up"),
            FeatureSpec("good", "noise", "gaussian"),
            FeatureSpec("bad", "noise", "gaussian"),
        ),
        gate="off",
    )
    formula = FormulaFitter(spec, l2=0.01).fit(cols, y).formula
    # a noise feature can only hurt, so its desirability is pushed flat; the weights say who matters
    assert formula.normalized_weights()["features"]["good.signal"] > 0.5
    good = next(layer for layer in formula.layers if layer.name == "good")
    d = {t.feature: t.desirability for t in good.features}
    assert d["signal"].slope > 0
    assert d["noise"].width > 2.0  # the useless bell is wide: nearly constant over the data


# --- directions, fixed terms, shrinkage ----------------------------------------------------


def test_direction_constraints_are_enforced_even_against_the_data():
    n = 3000
    rng = np.random.default_rng(2)
    x = rng.normal(size=n)
    y = (rng.random(n) < 1 / (1 + np.exp(-3 * x))).astype(float)  # truly "up"
    cols = {"l.x": x}

    def slope(direction):
        spec = FormulaSpec((FeatureSpec("l", "x", "sigmoid", direction),), gate="off")
        return FormulaFitter(spec).fit(cols, y).formula.layers[0].features[0].desirability.slope

    assert slope("up") > 0
    assert slope("down") < 0  # forced: the fit makes the best of a wrong hypothesis
    assert slope("free") > 0  # and "free" finds the truth
    flipped = 1.0 - y
    spec = FormulaSpec((FeatureSpec("l", "x", "sigmoid", "free"),), gate="off")
    assert (
        FormulaFitter(spec).fit(cols, flipped).formula.layers[0].features[0].desirability.slope < 0
    )


def test_a_fixed_desirability_is_kept_exactly_but_its_weight_is_fitted():
    cols = features(3000)
    y, _ = sample(true_formula(), cols)
    pinned = Gaussian(0.4, 1.2)
    spec = FormulaSpec(
        (
            FeatureSpec("chem", "up", "sigmoid", "up"),
            FeatureSpec("chem", "mid", "gaussian", fixed=pinned),
            FeatureSpec("phys", "down", "sigmoid", "down"),
        ),
        gate="off",
    )
    formula = FormulaFitter(spec).fit(cols, y).formula
    terms = {t.feature: t for layer in formula.layers for t in layer.features}
    assert terms["mid"].desirability == pinned
    assert terms["up"].desirability != pinned and terms["mid"].weight > 0


def test_stronger_penalty_gives_flatter_desirabilities():
    cols = features(1500)
    y, _ = sample(true_formula(), cols)

    def steepest(l2):
        formula = FormulaFitter(FULL_SPEC, l2=l2).fit(cols, y).formula
        terms = [t for layer in formula.layers for t in layer.features]
        return max(abs(t.desirability.slope) for t in terms if isinstance(t.desirability, Sigmoid))

    assert steepest(1.0) < steepest(0.001)


@pytest.mark.parametrize("link", LINKS)
def test_class_weights_move_the_predictions_towards_the_minority_class(link):
    cols = features(4000)
    y, _ = sample(true_formula(link=link), cols)
    baseline = link == "baseline"
    plain = FormulaFitter(FULL_SPEC, baseline=baseline).fit(cols, y).formula
    balanced = FormulaFitter(FULL_SPEC, baseline=baseline, class_weight="balanced").fit(cols, y)
    plain = plain.probability_columns(cols)
    balanced = balanced.formula.probability_columns(cols)
    assert abs(plain.mean() - y.mean()) < 0.03  # probabilities follow the data ...
    assert balanced.mean() < plain.mean() - 0.05  # ... balanced weights deliberately do not


def test_the_fit_is_deterministic():
    cols = features(800)
    y, _ = sample(true_formula(), cols)
    a = FormulaFitter(FULL_SPEC).fit(cols, y).formula
    b = FormulaFitter(FULL_SPEC).fit(cols, y).formula
    assert a == b


# --- missing data, layers and features -----------------------------------------------------


def test_rows_missing_a_whole_layer_still_train_the_others():
    n = 6000
    cols = features(n)
    y, _ = sample(true_formula(), cols)
    with_gaps = {k: v.copy() for k, v in cols.items()}
    with_gaps["phys.down"][: n // 2] = np.nan  # physics only exists for half the rows
    result = FormulaFitter(FULL_SPEC, l2=1e-3).fit(with_gaps, y)
    assert result.formula.layer_names == ("chem", "phys")
    chem_only_rows = result.formula.score_columns({k: v[: n // 2] for k, v in with_gaps.items()})
    assert np.all(np.isfinite(chem_only_rows))
    assert result.report.n_samples == n


def test_a_layer_without_any_data_is_dropped_and_reported():
    cols = features(500)
    cols["phys.down"][:] = np.nan
    y, _ = sample(true_formula(), cols)
    result = FormulaFitter(FULL_SPEC).fit(cols, y)
    assert result.formula.layer_names == ("chem",)
    assert "no finite values" in result.report.dropped_features["phys.down"]


def test_constant_and_absent_features_are_dropped_with_a_reason():
    cols = features(500)
    cols["chem.mid"] = np.full(500, 3.0)
    spec = FormulaSpec((*FULL_SPEC.features, FeatureSpec("chem", "ghost", "gaussian")), gate="off")
    y, _ = sample(true_formula(), cols)
    result = FormulaFitter(spec).fit(cols, y)
    assert result.report.dropped_features == {
        "chem.mid": "constant in the training rows",
        "chem.ghost": "no such column",
    }
    assert result.formula.feature_keys == ("chem.up", "phys.down")


def test_rows_with_nothing_usable_are_excluded_and_counted():
    cols = features(400)
    for key in cols:
        cols[key][:25] = np.nan
    y, _ = sample(true_formula(), features(400))
    result = FormulaFitter(FULL_SPEC).fit(cols, y)
    assert result.report.n_rows_without_features == 25 and result.report.n_samples == 375


def test_nothing_to_fit_is_an_error():
    cols = {
        "chem.up": np.full(50, 1.0),
        "chem.mid": np.full(50, 2.0),
        "phys.down": np.full(50, 3.0),
    }
    with pytest.raises(ValueError, match="no feature could be fitted"):
        FormulaFitter(FULL_SPEC).fit(cols, np.r_[np.ones(25), np.zeros(25)])


# --- the veto gate -------------------------------------------------------------------------


@pytest.mark.parametrize("link", LINKS)
def test_soft_gate_penalty_is_learned_from_vetoed_rows(link):
    n = 30000
    cols = features(n)
    truth = true_formula(VetoGate("soft", 1.2), link=link)
    vetoes = (np.random.default_rng(9).random(n) < 0.15).astype(float)
    y, _ = sample(truth, cols, vetoes)
    spec = FormulaSpec(FULL_SPEC.features, gate="soft")
    result = FormulaFitter(spec, l2=1e-4, baseline=link == "baseline").fit(cols, y, vetoes)
    assert result.formula.gate.mode == "soft"
    assert result.formula.gate.penalty == pytest.approx(1.2, rel=0.2)
    assert result.report.n_vetoed_rows == int(vetoes.sum())


def test_a_gate_that_changes_nothing_is_not_learned_when_flags_are_uninformative():
    n = 20000
    cols = features(n)
    y, _ = sample(true_formula(), cols)  # labels ignore the vetoes entirely
    vetoes = (np.random.default_rng(4).random(n) < 0.2).astype(float)
    spec = FormulaSpec(FULL_SPEC.features, gate="soft")
    assert FormulaFitter(spec, l2=1e-3).fit(cols, y, vetoes).formula.gate.penalty < 0.15


def test_gate_stays_off_without_vetoes_or_when_the_spec_says_so():
    cols = features(500)
    y, _ = sample(true_formula(), cols)
    soft_spec = FormulaSpec(FULL_SPEC.features, gate="soft")
    assert FormulaFitter(soft_spec).fit(cols, y).formula.gate == VetoGate("off")  # no vetoes seen
    vetoes = np.ones(500)
    assert FormulaFitter(FULL_SPEC).fit(cols, y, vetoes).formula.gate == VetoGate("off")


# --- validation ----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "y, vetoes, match",
    [
        (np.full(60, 1.0), None, "both classes"),
        (np.full(60, 0.5), None, "0/1"),
        (np.r_[np.ones(30), np.zeros(29)], None, "shape"),
        (np.r_[np.ones(30), np.zeros(30)], -np.ones(60), "non-negative"),
    ],
)
def test_bad_inputs_are_rejected(y, vetoes, match):
    with pytest.raises(ValueError, match=match):
        FormulaFitter(FULL_SPEC).fit(features(60), y, vetoes)


def test_bad_hyperparameters_are_rejected():
    for kwargs in ({"l2": -1.0}, {"l2": math.nan}, {"max_iter": 0}, {"class_weight": "heavy"}):
        with pytest.raises(ValueError):
            FormulaFitter(FULL_SPEC, **kwargs)


def test_a_missing_scipy_gives_an_install_hint(monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "scipy.optimize", None)
    cols = features(80)
    with pytest.raises(ImportError, match=r"molcompat\[fit\]"):
        FormulaFitter(FULL_SPEC).fit(cols, np.r_[np.ones(40), np.zeros(40)])


# --- the baseline link, weight penalty and free directions ---------------------------------


def rare_class_noise(n=3000, rate=0.08, seed=5):
    """Features that say nothing about a rare negative class."""
    rng = np.random.default_rng(seed)
    cols = {name: rng.normal(size=n) for name in ("chem.up", "chem.mid", "phys.down")}
    return cols, (rng.random(n) > rate).astype(float)


def entropy(y):
    rate = y.mean()
    return -(rate * math.log(rate) + (1 - rate) * math.log(1 - rate))


@pytest.mark.parametrize("l2", [10.0, 1.0, 0.1])
def test_baseline_link_shrinks_to_the_base_rate_not_to_a_constant_one(l2):
    """Regression for the Step 4 underfit: under the identity link the score is capped at 1, so a
    strongly shrunk formula predicted ~0.6 for everyone on a 93%-compatible task and was worse
    than a constant; the baseline odds make 'every feature flat' mean 'the base rate'."""
    cols, y = rare_class_noise()
    result = FormulaFitter(FULL_SPEC, l2=l2).fit(cols, y)
    p = result.formula.probability_columns(cols)
    assert result.report.log_loss <= entropy(y) + 1e-3
    assert abs(p.mean() - y.mean()) < 0.005
    # the baseline is the odds of a molecule whose total is 1, so it is at least the base rate's
    assert result.report.baseline_log_odds >= math.log(y.mean() / (1 - y.mean())) - 1e-6


def test_the_identity_link_stays_available_and_is_the_flawed_one_on_rare_classes():
    cols, y = rare_class_noise()
    result = FormulaFitter(FULL_SPEC, l2=1.0, baseline=False).fit(cols, y)
    assert result.formula.baseline_log_odds is None and result.report.baseline_log_odds is None
    assert result.report.log_loss > entropy(y) + 0.1  # why the baseline is the default


def test_baseline_formula_ranks_like_its_total():
    cols = features(2000)
    y, _ = sample(true_formula(link="baseline"), cols)
    formula = FormulaFitter(FULL_SPEC).fit(cols, y).formula
    total, prob = formula.score_columns(cols), formula.probability_columns(cols)
    assert np.array_equal(np.argsort(total, kind="stable"), np.argsort(prob, kind="stable"))
    assert total.max() <= 1.0 and prob.min() > 0 and prob.max() < 1


def noisy_features(n, seed=7, noise=6):
    """The three signal columns plus `noise` columns the labels do not depend on."""
    cols = features(n, seed=seed)
    rng = np.random.default_rng(seed + 1)
    for i in range(noise):
        cols[f"chem.noise{i}"] = rng.normal(size=n)
    return cols


def noise_spec(noise=6):
    return FormulaSpec(
        (*FULL_SPEC.features, *(FeatureSpec("chem", f"noise{i}") for i in range(noise))),
        gate="off",
    )


def weight_share_of_noise(formula):
    shares = formula.normalized_weights()["features"]
    return sum(v for k, v in shares.items() if "noise" in k)


def test_a_light_weight_penalty_lets_weights_differentiate():
    cols = noisy_features(4000)
    y, _ = sample(true_formula(link="baseline"), cols)
    spec = noise_spec()
    tied = FormulaFitter(spec, l2=0.05, weight_penalty=10.0).fit(cols, y).formula
    free = FormulaFitter(spec, l2=0.05, weight_penalty=0.0).fit(cols, y).formula
    assert weight_share_of_noise(free) < weight_share_of_noise(tied) - 0.02
    # with heavy weight shrinkage the weights are all but equal
    weights = [t.weight for t in tied.layers[0].features]
    assert max(weights) / min(weights) < 1.5


def test_weights_in_the_fit_report_and_a_negative_penalty_is_rejected():
    cols = features(500)
    y, _ = sample(true_formula(), cols)
    assert FormulaFitter(FULL_SPEC, weight_penalty=0.3).fit(cols, y).report.weight_penalty == 0.3
    with pytest.raises(ValueError, match="weight_penalty"):
        FormulaFitter(FULL_SPEC, weight_penalty=-0.1)


def test_free_directions_relax_only_constrained_sigmoids():
    pinned = FeatureSpec("a", "pinned", "sigmoid", "up", fixed=Sigmoid(0.0, 1.0))
    spec = FormulaSpec(
        (
            FeatureSpec("a", "up", "sigmoid", "up"),
            FeatureSpec("a", "down", "sigmoid", "down"),
            FeatureSpec("a", "free", "sigmoid", "free"),
            FeatureSpec("a", "bell", "gaussian"),
            pinned,
        ),
        gate="off",
    )
    relaxed = spec.with_free_directions()
    assert [f.direction for f in relaxed.features] == ["free", "free", "free", "free", "up"]
    assert relaxed.features[3] == spec.features[3] and relaxed.features[4] == pinned
    assert relaxed.with_free_directions() == relaxed and relaxed.gate == "off"


def test_a_free_direction_can_overrule_a_wrong_prior():
    rng = np.random.default_rng(2)
    n = 6000
    x = rng.normal(size=n)
    y = (rng.random(n) < 1 / (1 + np.exp(2.0 * x - 1.0))).astype(float)  # LOWER x is better
    cols = {"chem.qed": x}
    strict = FormulaSpec((FeatureSpec("chem", "qed", "sigmoid", "up"),), gate="off")
    held = FormulaFitter(strict, l2=1e-4).fit(cols, y)
    freed = FormulaFitter(strict.with_free_directions(), l2=1e-4).fit(cols, y)
    assert held.formula.layers[0].features[0].desirability.slope > 0  # forced, so it cannot help
    assert freed.formula.layers[0].features[0].desirability.slope < 0
    assert freed.report.log_loss < held.report.log_loss - 0.05


def test_a_free_sigmoid_on_a_feature_seen_with_one_class_does_not_warn():
    """The starting direction is the sign of a correlation, which is undefined when the rows that
    have the feature all share one label (a layer cached only for some molecules); that used to
    emit numpy divide warnings."""
    import warnings

    rng = np.random.default_rng(0)
    n = 400
    cols = {"chem.a": rng.normal(size=n), "phys.rare": np.full(n, np.nan)}
    y = (rng.random(n) < 0.7).astype(float)
    cols["phys.rare"][y == 1] = rng.normal(size=int(y.sum()))  # present only for positives
    spec = FormulaSpec(
        (
            FeatureSpec("chem", "a", "sigmoid", "free"),
            FeatureSpec("phys", "rare", "sigmoid", "free"),
        ),
        gate="off",
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = FormulaFitter(spec).fit(cols, y)
    assert np.isfinite(result.report.loss)
