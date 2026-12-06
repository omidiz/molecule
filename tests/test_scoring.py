import pytest

from molcompat import CompatibilityScorer, Molecule, non_dominated_mask


def test_score_pair_weighted_mean(make_layer, ethanol, water):
    scorer = CompatibilityScorer(
        [make_layer("physics", 0.2), make_layer("chemistry", 0.8), make_layer("biology", 0.5)],
        weights={"physics": 1.0, "chemistry": 2.0, "biology": 1.0},
    )
    result = scorer.score_pair(ethanol, water)
    assert result.layer_scores == {"physics": 0.2, "chemistry": 0.8, "biology": 0.5}
    assert result.total == pytest.approx((0.2 + 2 * 0.8 + 0.5) / 4)


def test_default_weights_are_equal(make_layer, ethanol, water):
    scorer = CompatibilityScorer([make_layer("physics", 0.0), make_layer("chemistry", 1.0)])
    assert scorer.score_pair(ethanol, water).total == pytest.approx(0.5)


def test_objectives_feed_pareto(make_layer, ethanol, water):
    # Scores are looked up by the first molecule's SMILES: strong, weak, trade-off.
    table = {"C": (0.9, 0.9), "CC": (0.1, 0.1), "CCC": (0.95, 0.2)}
    scorer = CompatibilityScorer(
        [
            make_layer("physics", lambda a, b: table[a.smiles][0]),
            make_layer("chemistry", lambda a, b: table[a.smiles][1]),
        ]
    )
    matrix = scorer.objectives([(Molecule(smiles), water) for smiles in table])
    assert matrix.tolist() == [[0.9, 0.9], [0.1, 0.1], [0.95, 0.2]]
    assert non_dominated_mask(matrix).tolist() == [True, False, True]  # "weak" is dominated

    assert scorer.objectives([]).shape == (0, 2)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"layers": []},
        {"layers": ["dup", "dup"]},
        {"layers": ["a"], "weights": {"b": 1.0}},
        {"layers": ["a"], "weights": {"a": -1.0}},
        {"layers": ["a"], "weights": {"a": 0.0}},
    ],
)
def test_invalid_configuration_rejected(make_layer, kwargs):
    layers = [make_layer(name, 0.5) for name in kwargs["layers"]]
    with pytest.raises(ValueError):
        CompatibilityScorer(layers, weights=kwargs.get("weights"))


@pytest.mark.parametrize("bad", [-0.1, 1.1, float("nan"), float("inf")])
def test_out_of_range_layer_output_rejected(make_layer, ethanol, water, bad):
    scorer = CompatibilityScorer([make_layer("physics", bad)])
    with pytest.raises(ValueError, match="physics"):
        scorer.score_pair(ethanol, water)


def test_molecule_rejects_empty_smiles():
    with pytest.raises(ValueError):
        Molecule("  ")
