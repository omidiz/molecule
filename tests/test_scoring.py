import pytest

from molcompat import CompatibilityScorer, Molecule, feature_table, non_dominated_mask


def test_score_weighted_mean(make_layer, ethanol):
    scorer = CompatibilityScorer(
        [make_layer("physics", 0.2), make_layer("chemistry", 0.8), make_layer("biology", 0.5)],
        weights={"physics": 1.0, "chemistry": 2.0, "biology": 1.0},
    )
    result = scorer.score(ethanol)
    assert result.layer_scores == {"physics": 0.2, "chemistry": 0.8, "biology": 0.5}
    assert result.total == pytest.approx((0.2 + 2 * 0.8 + 0.5) / 4)
    assert not result.vetoed


def test_default_weights_are_equal(make_layer, ethanol):
    scorer = CompatibilityScorer([make_layer("physics", 0.0), make_layer("chemistry", 1.0)])
    assert scorer.score(ethanol).total == pytest.approx(0.5)


def test_target_is_passed_to_layers(make_layer, ethanol, brain):
    seen = []

    def spy(molecule, target):
        seen.append(target)
        return 0.5

    scorer = CompatibilityScorer([make_layer("physics", spy)])
    scorer.score(ethanol)
    scorer.score(ethanol, brain)
    assert seen == [None, brain]


def test_veto_is_reported_but_does_not_change_total(make_layer, ethanol):
    scorer = CompatibilityScorer(
        [make_layer("physics", 1.0), make_layer("chemistry", 0.5, veto_reasons=("PAINS:x(1)",))]
    )
    result = scorer.score(ethanol)
    assert result.vetoed
    assert result.veto_reasons == ("chemistry: PAINS:x(1)",)
    assert result.total == pytest.approx(0.75)


def test_flat_features_and_feature_table(make_layer):
    table = {"C": 1.0, "CC": 3.0}
    scorer = CompatibilityScorer(
        [
            make_layer("physics", 0.5, features={"a": 1.0}),
            make_layer("chemistry", lambda m, t: 0.5, features={"b": 2.0}),
        ]
    )
    results = scorer.score_many([Molecule(s) for s in table])
    assert results[0].features == {"physics.a": 1.0, "chemistry.b": 2.0}
    names, matrix = feature_table(results)
    assert names == ["physics.a", "chemistry.b"]
    assert matrix.shape == (2, 2)
    empty_names, empty_matrix = feature_table([])
    assert empty_names == [] and empty_matrix.shape == (0, 0)


def test_feature_table_rejects_mixed_feature_sets(make_layer, ethanol):
    a = CompatibilityScorer([make_layer("physics", 0.5, features={"a": 1.0})]).score(ethanol)
    b = CompatibilityScorer([make_layer("physics", 0.5, features={"z": 1.0})]).score(ethanol)
    with pytest.raises(ValueError, match="different feature sets"):
        feature_table([a, b])


def test_objectives_feed_pareto(make_layer):
    # Scores are looked up by SMILES: strong, weak, trade-off.
    table = {"C": (0.9, 0.9), "CC": (0.1, 0.1), "CCC": (0.95, 0.2)}
    scorer = CompatibilityScorer(
        [
            make_layer("physics", lambda m, t: table[m.smiles][0]),
            make_layer("chemistry", lambda m, t: table[m.smiles][1]),
        ]
    )
    matrix = scorer.objectives([Molecule(smiles) for smiles in table])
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
def test_out_of_range_layer_score_rejected(make_layer, ethanol, bad):
    scorer = CompatibilityScorer([make_layer("physics", bad)])
    with pytest.raises(ValueError, match="score"):
        scorer.score(ethanol)


def test_layer_must_return_layer_result(ethanol):
    from molcompat import Layer

    class Legacy(Layer):
        name = "legacy"

        def score(self, molecule, target=None):
            return 0.5

    with pytest.raises(TypeError, match="LayerResult"):
        CompatibilityScorer([Legacy()]).score(ethanol)
