import json
import math

import numpy as np
import pytest

from molcompat import CompatibilityResult, LayerResult
from molcompat.formula import (
    CompatibilityFormula,
    FeatureSpec,
    FeatureTerm,
    FormulaSpec,
    Gaussian,
    LayerTerm,
    Sigmoid,
    VetoGate,
    default_spec,
    desirability_from_dict,
    formula_from_terms,
)

# --- desirability functions ----------------------------------------------------------------


def test_sigmoid_is_half_at_the_midpoint_and_monotone_in_its_direction():
    up, down = Sigmoid(2.0, 3.0), Sigmoid(2.0, -3.0)
    assert up(2.0) == pytest.approx(0.5) and down(2.0) == pytest.approx(0.5)
    xs = np.linspace(-3, 7, 50)
    assert np.all(np.diff(up(xs)) > 0) and np.all(np.diff(down(xs)) < 0)
    assert (up.direction, down.direction) == ("up", "down")
    assert up(2.0 + 1.0) == pytest.approx(1 / (1 + math.exp(-3.0)))  # slope is per unit


def test_gaussian_peaks_at_the_center_and_width_is_one_sigma():
    g = Gaussian(5.0, 2.0)
    assert g(5.0) == pytest.approx(1.0)
    assert g(5.0 + 2.0) == pytest.approx(math.exp(-0.5)) == g(5.0 - 2.0)
    assert np.all(g(np.linspace(-10, 20, 99)) <= 1.0)


def test_log_space_does_not_underflow_where_the_plain_value_would():
    assert Sigmoid(0.0, 1.0)(-1e4) == 0.0  # the plain desirability underflows ...
    assert Sigmoid(0.0, 1.0).log(-1e4) == pytest.approx(-1e4)  # ... its log does not
    assert Gaussian(0.0, 1.0).log(1e3) == pytest.approx(-5e5)
    assert Sigmoid(0.0, 1.0).log(1e4) == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize(
    "make",
    [
        lambda: Sigmoid(0.0, 0.0),  # a flat sigmoid is a constant
        lambda: Sigmoid(math.nan, 1.0),
        lambda: Sigmoid(0.0, math.inf),
        lambda: Gaussian(0.0, 0.0),
        lambda: Gaussian(0.0, -1.0),
        lambda: Gaussian(math.inf, 1.0),
    ],
)
def test_invalid_desirabilities_are_rejected(make):
    with pytest.raises(ValueError):
        make()


def test_desirabilities_round_trip_through_dicts():
    for d in (Sigmoid(1.5, -2.0), Gaussian(0.3, 4.0)):
        assert desirability_from_dict(d.to_dict()) == d
    with pytest.raises(ValueError, match="unknown desirability shape"):
        desirability_from_dict({"shape": "triangle"})
    with pytest.raises(ValueError, match="bad sigmoid"):
        desirability_from_dict({"shape": "sigmoid", "midpoint": 0.0, "slope": 1.0, "extra": 1})


# --- the veto gate -------------------------------------------------------------------------


def test_gate_modes():
    n = np.array([0, 1, 2])
    assert np.array_equal(VetoGate().factor(n), [1, 1, 1])  # off by default
    assert VetoGate("soft", 0.5).factor(n) == pytest.approx(np.exp(-0.5 * n))
    assert np.array_equal(VetoGate("hard", 123.0).factor(n), [1, 0, 0])  # penalty is irrelevant


def test_gate_validation_and_round_trip():
    for bad in ({"mode": "medium"}, {"mode": "soft", "penalty": -1.0}, {"penalty": math.nan}):
        with pytest.raises(ValueError):
            VetoGate(**bad)
    with pytest.raises(ValueError, match=">= 0"):
        VetoGate("soft", 1.0).factor([-1])
    gate = VetoGate("soft", 0.7)
    assert VetoGate.from_dict(gate.to_dict()) == gate


# --- the formula ---------------------------------------------------------------------------

QED = Sigmoid(0.5, 8.0)
MW = Gaussian(350.0, 100.0)
STRAIN = Sigmoid(5.0, -0.6)


@pytest.fixture
def formula():
    return CompatibilityFormula(
        (
            LayerTerm("chemistry", (FeatureTerm("qed", QED, 1.0), FeatureTerm("mw", MW, 3.0)), 2.0),
            LayerTerm("physics", (FeatureTerm("strain", STRAIN),), 1.0),
        )
    )


FULL = {"chemistry.qed": 0.7, "chemistry.mw": 300.0, "physics.strain": 2.0}


def expected_log_chemistry(qed=0.7, mw=300.0):
    return (1 * QED.log(qed) + 3 * MW.log(mw)) / 4.0


def test_score_is_the_two_level_weighted_geometric_mean(formula):
    chemistry = math.exp(expected_log_chemistry())
    physics = float(STRAIN(2.0))
    by_hand = math.exp((2.0 * math.log(chemistry) + 1.0 * math.log(physics)) / 3.0)
    assert formula.score_features(FULL) == pytest.approx(by_hand)


def test_only_the_available_layers_take_part_and_weights_renormalize(formula):
    chemistry_only = {k: v for k, v in FULL.items() if k.startswith("chemistry")}
    assert formula.score_features(chemistry_only) == pytest.approx(
        math.exp(expected_log_chemistry())
    )
    assert formula.score_features({"physics.strain": 2.0}) == pytest.approx(float(STRAIN(2.0)))
    layers = formula.explain(chemistry_only).layer_scores
    assert layers["physics"] is None and layers["chemistry"] is not None


def test_a_missing_feature_inside_a_layer_drops_out_and_renormalizes(formula):
    without_mw = {"chemistry.qed": 0.7, "physics.strain": 2.0}
    chemistry = float(QED(0.7))  # the only usable chemistry term now carries the whole layer
    by_hand = math.exp((2.0 * math.log(chemistry) + math.log(float(STRAIN(2.0)))) / 3.0)
    assert formula.score_features(without_mw) == pytest.approx(by_hand)


def test_nan_means_missing_exactly_like_an_absent_key(formula):
    with_nan = {**FULL, "chemistry.mw": math.nan, "physics.strain": math.nan}
    absent = {"chemistry.qed": 0.7}
    assert formula.score_features(with_nan) == pytest.approx(formula.score_features(absent))
    with pytest.raises(ValueError, match="none of the formula's features"):
        formula.score_features({"chemistry.qed": math.nan})
    with pytest.raises(ValueError, match="none of the formula's features"):
        formula.score_features({"unrelated.thing": 1.0})
    with pytest.raises(ValueError, match="no features"):
        formula.score_features({})


def test_arrays_score_row_by_row_and_undefined_rows_are_nan(formula):
    columns = {
        "chemistry.qed": np.array([0.7, 0.2, np.nan, np.nan]),
        "chemistry.mw": np.array([300.0, 500.0, np.nan, np.nan]),
        "physics.strain": np.array([2.0, np.nan, np.nan, 9.0]),
    }
    scores = formula.score_columns(columns)
    rows = [{k: float(v[i]) for k, v in columns.items() if not math.isnan(v[i])} for i in range(4)]
    assert scores[0] == pytest.approx(formula.score_features(rows[0]))
    assert scores[1] == pytest.approx(formula.score_features(rows[1]))
    assert math.isnan(scores[2])  # nothing usable
    assert scores[3] == pytest.approx(formula.score_features(rows[3]))


def test_scores_are_in_the_unit_interval_even_for_absurd_values(formula):
    columns = {
        "chemistry.qed": np.array([1e6, -1e6, 0.5]),
        "chemistry.mw": np.array([1e9, -1e9, 350.0]),
        "physics.strain": np.array([-1e9, 1e9, 0.0]),
    }
    scores = formula.score_columns(columns)
    assert np.all(np.isfinite(scores)) and np.all((scores >= 0) & (scores <= 1))


def test_weights_are_relative_only(formula):
    scaled = CompatibilityFormula(
        tuple(
            LayerTerm(
                layer.name,
                tuple(FeatureTerm(t.feature, t.desirability, 7 * t.weight) for t in layer.features),
                5 * layer.weight,
            )
            for layer in formula.layers
        )
    )
    assert scaled.score_features(FULL) == pytest.approx(formula.score_features(FULL))
    weights = formula.normalized_weights()
    assert weights["layers"] == pytest.approx({"chemistry": 2 / 3, "physics": 1 / 3})
    assert weights["features"]["chemistry.mw"] == pytest.approx(0.75)
    assert weights["features"]["physics.strain"] == pytest.approx(1.0)


def test_a_layer_with_more_weight_pulls_the_score_towards_itself(formula):
    good_chem_bad_phys = {"chemistry.qed": 0.95, "chemistry.mw": 350.0, "physics.strain": 12.0}
    chem_heavy = formula.score_features(good_chem_bad_phys)
    phys_heavy = CompatibilityFormula(
        (
            LayerTerm("chemistry", formula.layers[0].features, 1.0),
            LayerTerm("physics", formula.layers[1].features, 8.0),
        )
    ).score_features(good_chem_bad_phys)
    assert phys_heavy < chem_heavy


def test_one_hopeless_layer_cannot_be_averaged_away(formula):
    great_chem = {"chemistry.qed": 0.99, "chemistry.mw": 350.0}
    ruinous = formula.score_features({**great_chem, "physics.strain": 80.0})
    assert ruinous < 0.05 < formula.score_features(great_chem)  # geometric, not arithmetic


def test_gate_acts_on_the_total_and_counts_vetoing_layers(formula):
    base = formula.score_features(FULL)
    soft = formula.with_gate("soft", 0.5)
    assert soft.score_features(FULL, vetoed_layers=["chemistry"]) == pytest.approx(
        base * math.exp(-0.5)
    )
    assert soft.score_features(FULL, ["chemistry", "physics"]) == pytest.approx(
        base * math.exp(-1.0)
    )
    assert soft.score_features(FULL, ["chemistry", "chemistry"]) == pytest.approx(
        base * math.exp(-0.5)  # the same layer twice is still one vetoing layer
    )
    hard = formula.with_gate("hard")
    assert hard.score_features(FULL, ["chemistry"]) == 0.0
    assert hard.score_features(FULL) == pytest.approx(base)
    assert formula.score_features(FULL, ["chemistry"]) == pytest.approx(base)  # gate off


def test_score_result_reads_features_and_vetoes_from_a_compatibility_result(formula):
    chem = LayerResult(0.7, {"qed": 0.7, "mw": 300.0}, veto=True, veto_reasons=("PAINS:x",))
    phys = LayerResult(0.4, {"strain": 2.0})
    result = CompatibilityResult({"chemistry": chem, "physics": phys}, total=0.0)
    soft = formula.with_gate("soft", 0.3)
    assert soft.score_result(result) == pytest.approx(formula.score_features(FULL) * math.exp(-0.3))
    chem_only = CompatibilityResult({"chemistry": chem}, total=0.0)  # a subset of the layers
    assert 0 < soft.score_result(chem_only) < 1


def test_explain_agrees_with_the_score_and_exposes_the_parts(formula):
    soft = formula.with_gate("soft", 0.4)
    e = soft.explain(FULL, vetoed_layers=["chemistry"])
    assert e.total == pytest.approx(soft.score_features(FULL, ["chemistry"]))
    assert e.total == pytest.approx(e.score_before_gate * e.gate_factor)
    assert e.gate_factor == pytest.approx(math.exp(-0.4)) and e.n_vetoes == 1
    assert e.layers_used == ("chemistry", "physics")
    assert e.layer_weights == pytest.approx({"chemistry": 2 / 3, "physics": 1 / 3})
    by_key = {t.key: t for t in e.terms}
    assert by_key["chemistry.qed"].desirability == pytest.approx(float(QED(0.7)))
    assert by_key["chemistry.mw"].weight == pytest.approx(0.75)

    partial = formula.explain({"chemistry.qed": 0.7, "physics.strain": 2.0})
    mw = {t.key: t for t in partial.terms}["chemistry.mw"]
    assert mw.value is None and mw.desirability is None and mw.weight == 0.0
    assert {t.key: t for t in partial.terms}["chemistry.qed"].weight == pytest.approx(1.0)

    only_chem = formula.explain({"chemistry.qed": 0.7})
    assert only_chem.layers_used == ("chemistry",)
    assert only_chem.layer_weights == pytest.approx({"chemistry": 1.0})


def test_formula_validation():
    term = FeatureTerm("a", QED)
    with pytest.raises(ValueError, match="at least one layer"):
        CompatibilityFormula(())
    with pytest.raises(ValueError, match="unique"):
        CompatibilityFormula((LayerTerm("x", (term,)), LayerTerm("x", (term,))))
    with pytest.raises(ValueError, match="twice"):
        LayerTerm("x", (term, term))
    with pytest.raises(ValueError, match="at least one feature"):
        LayerTerm("x", ())
    for bad in (0.0, -1.0, math.nan, math.inf):
        with pytest.raises(ValueError, match="positive"):
            FeatureTerm("a", QED, bad)
        with pytest.raises(ValueError, match="positive"):
            LayerTerm("x", (term,), bad)
    with pytest.raises(ValueError, match="equally long"):
        CompatibilityFormula((LayerTerm("x", (term,)),)).score_columns(
            {"x.a": np.zeros(3), "x.b": np.zeros(4)}
        )
    with pytest.raises(ValueError, match="n_vetoes"):
        CompatibilityFormula((LayerTerm("x", (term,)),)).score_columns(
            {"x.a": np.zeros(3)}, n_vetoes=[0, 1]
        )


def test_json_round_trip_keeps_scores_exactly(formula, tmp_path):
    formula = CompatibilityFormula(
        formula.layers, VetoGate("soft", 0.42), {"training": {"task": "toy", "n": 10}}
    )
    path = formula.save(tmp_path / "nested" / "formula.json")
    loaded = CompatibilityFormula.load(path)
    assert loaded == formula and loaded.meta["training"]["task"] == "toy"
    assert loaded.score_features(FULL, ["chemistry"]) == formula.score_features(FULL, ["chemistry"])
    assert json.loads(path.read_text())["schema"] == "molcompat-formula"


def test_loading_rejects_foreign_or_broken_documents(formula):
    good = formula.to_dict()
    with pytest.raises(ValueError, match="not a molcompat-formula"):
        CompatibilityFormula.from_dict({"schema": "other"})
    with pytest.raises(ValueError, match="unsupported"):
        CompatibilityFormula.from_dict({**good, "version": 99})
    broken = json.loads(json.dumps(good))
    del broken["layers"][0]["features"][0]["desirability"]
    with pytest.raises(ValueError, match="missing"):
        CompatibilityFormula.from_dict(broken)


def test_formula_from_terms_builds_an_equal_weight_formula():
    f = formula_from_terms({"chemistry": [("qed", QED), ("mw", MW)], "physics": [("s", STRAIN)]})
    assert f.layer_names == ("chemistry", "physics")
    assert f.feature_keys == ("chemistry.qed", "chemistry.mw", "physics.s")
    assert set(f.normalized_weights()["layers"].values()) == {0.5}
    weighted = formula_from_terms({"chemistry": [("qed", QED)]}, layer_weights={"chemistry": 3.0})
    assert weighted.layers[0].weight == 3.0


# --- the spec ------------------------------------------------------------------------------


def test_default_spec_matches_known_features_and_reports_the_rest():
    keys = [
        "chemistry.qed",
        "chemistry.mw",
        "chemistry.n_alerts_pains",
        "physics.rdkit_strain_median_kcal",
        "chemistry.heavy_atoms",
        "biology.boltz2_iptm",
        "chemistry.metabolite_top3_mean_sim",
    ]
    spec, unmatched = default_spec(keys)
    by_key = {f.key: f for f in spec.features}
    assert unmatched == ["chemistry.heavy_atoms"]  # collinear with mw: not modelled by default
    assert (by_key["chemistry.qed"].shape, by_key["chemistry.qed"].direction) == ("sigmoid", "up")
    assert by_key["chemistry.mw"].shape == "gaussian"
    assert by_key["chemistry.n_alerts_pains"].direction == "down"
    assert by_key["physics.rdkit_strain_median_kcal"].direction == "down"
    assert by_key["biology.boltz2_iptm"].direction == "up"
    assert by_key["chemistry.metabolite_top3_mean_sim"].direction == "free"
    assert spec.layers == ("chemistry", "physics", "biology")
    with pytest.raises(ValueError, match="no default shape"):
        default_spec(["chemistry.unheard_of"])


def test_spec_round_trips_and_validates():
    spec = FormulaSpec(
        (
            FeatureSpec("chemistry", "qed", "sigmoid", "up"),
            FeatureSpec("chemistry", "mw", "gaussian", fixed=Gaussian(350.0, 100.0)),
        ),
        gate="off",
    )
    assert FormulaSpec.from_dict(json.loads(json.dumps(spec.to_dict()))) == spec
    assert spec.restrict(["chemistry.qed"]).features == (spec.features[0],)
    with pytest.raises(ValueError, match="twice"):
        FormulaSpec((spec.features[0], spec.features[0]))
    with pytest.raises(ValueError, match="at least one"):
        FormulaSpec(())
    with pytest.raises(ValueError, match="gate"):
        FormulaSpec(spec.features, gate="hard")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="shape"):
        FeatureSpec("a", "b", "triangle")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="direction"):
        FeatureSpec("a", "b", "sigmoid", "sideways")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="fixed desirability"):
        FeatureSpec("a", "b", "sigmoid", fixed=Gaussian(0.0, 1.0))
    with pytest.raises(ValueError, match="unknown feature-spec keys"):
        FeatureSpec.from_dict({"layer": "a", "feature": "b", "colour": "red"})


# --- baseline odds (probability link) ------------------------------------------------------


def test_without_a_baseline_the_probability_is_the_total(formula):
    columns = {"chemistry.qed": np.array([0.2, 0.9]), "physics.strain": np.array([3.0, 1.0])}
    assert formula.baseline_log_odds is None
    assert np.array_equal(formula.probability_columns(columns), formula.score_columns(columns))


def test_baseline_odds_scale_the_total_monotonically(formula):
    based = CompatibilityFormula(formula.layers, formula.gate, baseline_log_odds=math.log(4.0))
    qed = np.linspace(0.05, 0.95, 30)
    columns = {"chemistry.qed": qed, "physics.strain": np.full(30, 2.0)}
    total, p = based.score_columns(columns), based.probability_columns(columns)
    assert np.allclose(p, 4.0 * total / (1.0 + 4.0 * total))  # odds = r * total
    assert np.all(np.diff(p) * np.diff(total) > 0)  # same ranking
    assert p.max() < 0.8 + 1e-12  # a total of 1 means r / (1 + r) = 0.8
    assert np.allclose(based.score_columns(columns), formula.score_columns(columns))  # index kept


def test_baseline_respects_missing_rows_and_the_gate(formula):
    based = CompatibilityFormula(formula.layers, VetoGate("hard"), baseline_log_odds=1.0)
    columns = {"chemistry.qed": np.array([0.7, 0.7, np.nan])}
    p = based.probability_columns(columns, [0, 1, 0])
    assert p[0] > 0 and p[1] == 0.0  # hard veto: odds 0
    assert math.isnan(p[2])  # nothing usable stays NaN


def test_baseline_round_trips_and_old_documents_still_load(formula, tmp_path):
    based = CompatibilityFormula(formula.layers, formula.gate, baseline_log_odds=1.75)
    loaded = CompatibilityFormula.load(based.save(tmp_path / "f.json"))
    assert loaded == based and loaded.baseline_log_odds == 1.75
    old = formula.to_dict()
    assert "baseline_log_odds" not in old  # absent when there is no baseline
    assert CompatibilityFormula.from_dict(old).baseline_log_odds is None
    with pytest.raises(ValueError, match="baseline_log_odds"):
        CompatibilityFormula(formula.layers, baseline_log_odds=math.inf)


def test_with_gate_keeps_the_baseline(formula):
    based = CompatibilityFormula(formula.layers, baseline_log_odds=0.5)
    assert based.with_gate("hard").baseline_log_odds == 0.5


# --- feature effects -----------------------------------------------------------------------


def test_a_flat_desirability_has_no_effect_however_large_its_weight():
    formula = CompatibilityFormula(
        (
            LayerTerm(
                "chem",
                (
                    FeatureTerm("sharp", Gaussian(0.0, 0.5), 1.0),
                    FeatureTerm("flat", Gaussian(0.0, 1e6), 50.0),
                ),
            ),
            LayerTerm("phys", (FeatureTerm("only", Sigmoid(0.0, 2.0)),)),
        )
    )
    x = np.random.default_rng(0).normal(size=500)
    columns = {"chem.sharp": x, "chem.flat": x, "phys.only": x, "other.unused": x}
    effects = formula.feature_effects(columns)
    assert set(effects) == set(formula.feature_keys)
    assert effects["chem.flat"] < 1e-6 < effects["chem.sharp"]
    assert effects["chem.sharp"] > 0 and effects["phys.only"] > 0


def test_effects_use_only_rows_that_have_the_feature_and_absent_features_get_zero(formula):
    qed = np.array([0.1, 0.9, 0.2, 0.8, np.nan, np.nan])
    columns = {"chemistry.qed": qed, "physics.strain": np.array([1.0, 2.0, np.nan, 5.0, 3.0, 4.0])}
    effects = formula.feature_effects(columns)
    assert effects["chemistry.qed"] > 0 and effects["physics.strain"] > 0
    assert effects["chemistry.mw"] == 0.0  # no such column
    assert all(math.isfinite(v) for v in effects.values())
