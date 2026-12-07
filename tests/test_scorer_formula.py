import math

import pytest

from molcompat import CompatibilityScorer, Molecule
from molcompat.formula import FeatureTerm, Gaussian, LayerTerm, Sigmoid, VetoGate
from molcompat.formula.model import CompatibilityFormula

QED = Sigmoid(0.5, 8.0)
STRAIN = Sigmoid(5.0, -0.6)
ETHANOL = Molecule("CCO", name="ethanol")


def formula(gate=None):
    return CompatibilityFormula(
        (
            LayerTerm("chemistry", (FeatureTerm("qed", QED), FeatureTerm("mw", Gaussian(300, 80)))),
            LayerTerm("physics", (FeatureTerm("strain", STRAIN),), weight=0.5),
        ),
        gate or VetoGate(),
    )


@pytest.fixture
def layers(make_layer):
    chemistry = make_layer("chemistry", 0.9, features={"qed": 0.7, "mw": 280.0})
    physics = make_layer("physics", 0.4, features={"strain": 3.0})
    return chemistry, physics


def test_total_comes_from_the_formula_over_the_flat_features(layers):
    scorer = CompatibilityScorer(layers, formula=formula())
    result = scorer.score(ETHANOL)
    assert result.total == pytest.approx(
        formula().score_features(
            {"chemistry.qed": 0.7, "chemistry.mw": 280.0, "physics.strain": 3.0}
        )
    )
    assert result.layer_scores == {"chemistry": 0.9, "physics": 0.4}  # layers still report theirs


def test_a_subset_of_the_formulas_layers_still_scores(layers):
    chemistry_only = CompatibilityScorer([layers[0]], formula=formula())
    result = chemistry_only.score(ETHANOL)
    assert 0 < result.total < 1
    assert result.total == pytest.approx(
        formula().score_features({"chemistry.qed": 0.7, "chemistry.mw": 280.0})
    )


def test_layers_the_formula_does_not_know_are_ignored_not_fatal(make_layer, layers):
    extra = make_layer("biology", 0.1, features={"affinity": 0.2})
    with_extra = CompatibilityScorer([*layers, extra], formula=formula())
    assert with_extra.score(ETHANOL).total == pytest.approx(
        CompatibilityScorer(layers, formula=formula()).score(ETHANOL).total
    )


def test_soft_gate_penalizes_a_vetoed_candidate_and_the_veto_is_still_reported(make_layer):
    flagged = make_layer(
        "chemistry", 0.9, features={"qed": 0.7, "mw": 280.0}, veto_reasons=("PAINS:x",)
    )
    clean = make_layer("chemistry", 0.9, features={"qed": 0.7, "mw": 280.0})
    gated = CompatibilityScorer([flagged], formula=formula(VetoGate("soft", 0.8))).score(ETHANOL)
    ungated = CompatibilityScorer([clean], formula=formula(VetoGate("soft", 0.8))).score(ETHANOL)
    assert gated.vetoed and gated.veto_reasons == ("chemistry: PAINS:x",)
    assert gated.total == pytest.approx(ungated.total * math.exp(-0.8))


def test_hard_gate_zeroes_and_gate_off_leaves_the_total_alone(make_layer):
    flagged = make_layer(
        "chemistry", 0.9, features={"qed": 0.7, "mw": 280.0}, veto_reasons=("PAINS:x",)
    )
    assert (
        CompatibilityScorer([flagged], formula=formula(VetoGate("hard"))).score(ETHANOL).total == 0
    )
    off = CompatibilityScorer([flagged], formula=formula()).score(ETHANOL)
    assert off.vetoed and off.total > 0  # "off": reported, never folded in


def test_batches_equal_one_by_one_and_objectives_still_work(layers):
    scorer = CompatibilityScorer(layers, formula=formula())
    batch = scorer.score_many([ETHANOL, Molecule("CCCO")])
    assert [r.total for r in batch] == [
        scorer.score(ETHANOL).total,
        scorer.score(Molecule("CCCO")).total,
    ]
    assert scorer.objectives([ETHANOL]).shape == (1, 2)


def test_a_formula_that_finds_none_of_its_features_fails_loudly(make_layer):
    stranger = make_layer("chemistry", 0.9, features={"unrelated": 1.0})
    with pytest.raises(ValueError, match="cannot score 'ethanol'.*none of the formula's features"):
        CompatibilityScorer([stranger], formula=formula()).score(ETHANOL)


def test_formula_and_weights_are_mutually_exclusive(layers):
    with pytest.raises(ValueError, match="formula or weights"):
        CompatibilityScorer(layers, weights={"chemistry": 1.0, "physics": 1.0}, formula=formula())


def test_without_a_formula_nothing_changes(layers):
    assert CompatibilityScorer(layers).score(ETHANOL).total == pytest.approx((0.9 + 0.4) / 2)
