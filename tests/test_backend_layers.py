import pytest

from molcompat import CompatibilityScorer, Molecule, feature_table
from molcompat.backends import (
    BackendError,
    CacheBackend,
    CacheMiss,
    CachingBackend,
    FeatureCache,
)
from molcompat.layers import BiologyLayer, PhysicsLayer
from molcompat.layers.backend_layer import VetoRule

ETHANOL, PROPANOL = Molecule("CCO", name="ethanol"), Molecule("CCCO", name="propanol")
RDKIT = "rdkit_strain_median_kcal"


def physics_backend(make_backend, strain=2.0, **kwargs):
    """A fake that provides the real RDKit feature names the physics baseline looks for."""
    return make_backend(
        "rdkit_strain",
        features=(RDKIT, "rdkit_strain_extra"),
        fn=lambda m, t: {RDKIT: strain, "rdkit_strain_extra": 7.0},
        **kwargs,
    )


# ----- VetoRule ------------------------------------------------------------------------------


def test_veto_rule_bounds_and_reasons():
    over = VetoRule("f", max=5.0)
    assert over.check({"f": 5.0}) is None  # the bound itself is allowed
    assert over.check({"f": 5.5}) == "f: 5.5 > 5"
    under = VetoRule("f", min=1.0, reason="too small")
    assert under.check({"f": 0.5}) == "too small: 0.5 < 1"
    assert under.check({"f": 1.0}) is None
    both = VetoRule("f", min=1.0, max=2.0)
    assert both.check({"f": 1.5}) is None and both.check({"f": 2.1}) and both.check({"f": 0.9})


@pytest.mark.parametrize("kwargs", [{}, {"max": float("nan")}, {"min": 3.0, "max": 1.0}])
def test_veto_rule_validation(kwargs):
    with pytest.raises(ValueError):
        VetoRule("f", **kwargs)


# ----- PhysicsLayer ----------------------------------------------------------------------------


def test_physics_layer_merges_features_and_scores_with_a_linear_ramp(make_backend):
    layer = PhysicsLayer([physics_backend(make_backend, strain=5.25)], strain_ramp=(1.0, 9.0))
    result = layer.score(ETHANOL)
    assert result.features == {RDKIT: 5.25, "rdkit_strain_extra": 7.0}
    assert result.score == pytest.approx(1 - (5.25 - 1.0) / 8.0)
    assert not result.veto and result.veto_reasons == ()


@pytest.mark.parametrize(
    "strain, expected", [(-3.0, 1.0), (1.0, 1.0), (5.0, 0.5), (9.0, 0.0), (40.0, 0.0)]
)
def test_physics_ramp_is_clipped(make_backend, strain, expected):
    layer = PhysicsLayer([physics_backend(make_backend, strain=strain)], strain_ramp=(1.0, 9.0))
    assert layer.score(ETHANOL).score == pytest.approx(expected)


def test_physics_default_ramp_exists_only_for_the_rdkit_feature(make_backend):
    layer = PhysicsLayer([physics_backend(make_backend)])
    assert layer.strain_ramp == (0.5, 10.0) and layer.score_feature == RDKIT

    mace = make_backend(
        "mace",
        features=("mace_strain_median_kcal",),
        fn=lambda m, t: {"mace_strain_median_kcal": 3.0},
    )
    with pytest.raises(ValueError, match="none of the default score features"):
        PhysicsLayer([mace])  # nothing to derive a default score from
    with pytest.raises(ValueError, match="no default strain ramp"):
        PhysicsLayer([mace], score_feature="mace_strain_median_kcal")  # needs calibration
    ok = PhysicsLayer([mace], score_feature="mace_strain_median_kcal", strain_ramp=(0.0, 6.0))
    assert ok.score(ETHANOL).score == pytest.approx(0.5)


def test_physics_ramp_validation(make_backend):
    for bad in ((5.0, 5.0), (6.0, 2.0), (0.0, float("inf"))):
        with pytest.raises(ValueError, match="good < bad"):
            PhysicsLayer([physics_backend(make_backend)], strain_ramp=bad)
    with pytest.raises(ValueError, match="unused with score_fn"):
        PhysicsLayer([physics_backend(make_backend)], score_fn=lambda f: 0.5, strain_ramp=(0, 1))


def test_physics_layer_with_two_backends_and_a_score_fn(make_backend):
    mace = make_backend(
        "mace",
        features=("mace_strain_median_kcal",),
        fn=lambda m, t: {"mace_strain_median_kcal": 3.0},
    )
    layer = PhysicsLayer(
        [physics_backend(make_backend), mace],
        score_fn=lambda f: 1 / (1 + f["mace_strain_median_kcal"] + f[RDKIT]),
    )
    result = layer.score(ETHANOL)
    assert set(result.features) == {RDKIT, "rdkit_strain_extra", "mace_strain_median_kcal"}
    assert result.score == pytest.approx(1 / 6)
    assert layer.feature_names == (RDKIT, "rdkit_strain_extra", "mace_strain_median_kcal")


def test_veto_rules_use_the_layers_features(make_backend):
    layer = PhysicsLayer(
        [physics_backend(make_backend, strain=12.0)],
        veto_rules=[
            VetoRule(RDKIT, max=10.0, reason="strained"),
            VetoRule("rdkit_strain_extra", min=8.0),
        ],
    )
    result = layer.score(ETHANOL)
    assert result.veto
    assert result.veto_reasons == ("strained: 12 > 10", "rdkit_strain_extra: 7 < 8")
    assert (
        result.score == 0.0
    )  # score and veto are independent signals: 12 kcal is off the ramp too
    fine = PhysicsLayer(
        [physics_backend(make_backend, strain=3.0)], veto_rules=[VetoRule(RDKIT, max=10.0)]
    )
    assert not fine.score(ETHANOL).veto


def test_veto_rule_for_an_unknown_feature_is_rejected_up_front(make_backend):
    with pytest.raises(ValueError, match="unknown feature 'nope'"):
        PhysicsLayer([physics_backend(make_backend)], veto_rules=[VetoRule("nope", max=1.0)])


# ----- construction checks shared by both layers -----------------------------------------------


def test_backends_must_belong_to_the_layer(make_backend):
    with pytest.raises(ValueError, match="belongs to the 'biology' layer"):
        PhysicsLayer([make_backend(layer="biology")])
    with pytest.raises(ValueError, match="at least one backend"):
        PhysicsLayer([])


def test_backend_names_must_be_unique(make_backend):
    with pytest.raises(ValueError, match="names must be unique"):
        PhysicsLayer([physics_backend(make_backend), physics_backend(make_backend)])


def test_feature_name_collisions_are_rejected(make_backend):
    # The "<name>_" prefix rule makes collisions rare, but a backend named "a" and one named
    # "a_b" can both legally produce "a_b_x".
    outer = make_backend("a", features=("a_b_x",))
    inner = make_backend("a_b", features=("a_b_x",))
    with pytest.raises(ValueError, match="declare the same features: \\['a_b_x'\\]"):
        PhysicsLayer([outer, inner], score_fn=lambda f: 0.5)


def test_features_must_carry_their_backends_prefix(make_backend):
    stray = make_backend("other", features=("unrelated_x",))
    with pytest.raises(ValueError, match="must start with 'other_'"):
        PhysicsLayer([stray], score_fn=lambda f: 0.5)


def test_score_feature_and_score_fn_are_exclusive_and_checked(make_backend):
    backend = physics_backend(make_backend)
    with pytest.raises(ValueError, match="not both"):
        PhysicsLayer([backend], score_feature=RDKIT, score_fn=lambda f: 0.5)
    with pytest.raises(ValueError, match="not a declared feature"):
        PhysicsLayer([backend], score_feature="missing", strain_ramp=(0, 1))


# ----- BiologyLayer ----------------------------------------------------------------------------


def boltz_like(make_backend, probability=0.8):
    return make_backend(
        "boltz2", layer="biology", scope="pair",
        features=("boltz2_affinity_probability_binary", "boltz2_affinity_pred_value"),
        fn=lambda m, t: {"boltz2_affinity_probability_binary": probability,
                         "boltz2_affinity_pred_value": -1.0},
    )  # fmt: skip


def test_biology_layer_scores_with_the_binding_probability(make_backend, protein):
    layer = BiologyLayer([boltz_like(make_backend, 0.8)])
    result = layer.score(ETHANOL, protein)
    assert result.score == 0.8 and result.features["boltz2_affinity_pred_value"] == -1.0


def test_biology_layer_refuses_values_that_are_not_probabilities(make_backend, protein):
    layer = BiologyLayer([boltz_like(make_backend, 1.5)])
    with pytest.raises(ValueError, match="not a probability"):
        layer.score(ETHANOL, protein)
    mapped = BiologyLayer([boltz_like(make_backend, 1.5)], score_fn=lambda f: 1.0)
    assert mapped.score(ETHANOL, protein).score == 1.0


def test_biology_layer_needs_a_target(make_backend):
    layer = BiologyLayer([boltz_like(make_backend)])
    with pytest.raises(ValueError, match="needs a Target.*boltz2"):
        layer.score(ETHANOL)
    with pytest.raises(ValueError, match="needs a Target"):
        layer.score_many([ETHANOL, PROPANOL])


def test_biology_layer_with_only_target_features_needs_a_score_function(make_backend, protein):
    esm = make_backend("esm2", layer="biology", scope="target")
    with pytest.raises(ValueError, match="pass score_feature=... or score_fn"):
        BiologyLayer([esm])
    layer = BiologyLayer([esm], score_fn=lambda f: 0.25)
    result = layer.score(ETHANOL, protein)
    assert result.score == 0.25 and set(result.features) == {"esm2_x", "esm2_y"}


def test_biology_layer_combines_target_and_pair_backends(make_backend, protein):
    esm = make_backend("esm2", layer="biology", scope="target")
    layer = BiologyLayer([esm, boltz_like(make_backend, 0.4)])
    result = layer.score(ETHANOL, protein)
    assert result.score == 0.4
    assert set(result.features) == {
        "esm2_x",
        "esm2_y",
        "boltz2_affinity_probability_binary",
        "boltz2_affinity_pred_value",
    }


# ----- batching and errors -----------------------------------------------------------------------


def test_score_many_sends_one_batch_per_backend(make_backend):
    backend = physics_backend(make_backend)
    layer = PhysicsLayer([backend])
    results = layer.score_many([ETHANOL, PROPANOL, Molecule("CCCCO")])
    assert backend.batches == [3] and len(results) == 3
    assert layer.score_many([]) == []


def test_score_equals_score_many(make_backend):
    layer = PhysicsLayer([physics_backend(make_backend)])
    assert layer.score(ETHANOL) == layer.score_many([ETHANOL])[0]


def test_unscoreable_molecule_raises_with_its_name_and_type_kept(make_backend):
    backend = make_backend(
        "rdkit_strain",
        features=(RDKIT,),
        fn=lambda m, t: (
            (_ for _ in ()).throw(BackendError("nope")) if m.smiles == "CCCO" else {RDKIT: 1.0}
        ),
    )
    layer = PhysicsLayer([backend])
    with pytest.raises(BackendError, match="cannot score 'propanol': nope"):
        layer.score_many([ETHANOL, PROPANOL])
    assert isinstance(BackendError("x"), ValueError)  # matches ChemistryLayer's ValueError contract


def test_layer_validates_what_backends_return(make_backend):
    from molcompat.backends import ContractViolation

    bad = make_backend("rdkit_strain", features=(RDKIT,), fn=lambda m, t: {RDKIT: float("nan")})
    with pytest.raises(ContractViolation):
        PhysicsLayer([bad]).score(ETHANOL)


# ----- caching ---------------------------------------------------------------------------------


def test_cache_argument_computes_once_and_survives_a_restart(make_backend, tmp_path):
    cache = FeatureCache(tmp_path)
    backend = physics_backend(make_backend)
    layer = PhysicsLayer([backend], cache=cache)
    first = layer.score_many([ETHANOL, PROPANOL])
    again = layer.score_many([PROPANOL, ETHANOL])
    assert backend.batches == [2] and again == [first[1], first[0]]
    layer.flush()

    offline = PhysicsLayer(
        [CacheBackend(FeatureCache(tmp_path), "rdkit_strain")]
    )  # no backend object
    assert offline.score_many([ETHANOL, PROPANOL]) == first
    with pytest.raises(CacheMiss, match="cannot score 'butanol'"):
        offline.score(Molecule("CCCCO", name="butanol"))


def test_already_cached_backends_are_not_wrapped_twice(make_backend, tmp_path):
    cache = FeatureCache(tmp_path)
    wrapped = CachingBackend(physics_backend(make_backend), cache)
    layer = PhysicsLayer([wrapped], cache=cache)
    assert layer.backends[0] is wrapped


def test_flush_without_a_cache_is_a_no_op(make_backend):
    PhysicsLayer([physics_backend(make_backend)]).flush()


def test_cached_features_make_scoring_independent_of_the_backend(make_backend, tmp_path, protein):
    cache = FeatureCache(tmp_path)
    live = BiologyLayer([boltz_like(make_backend, 0.7)], cache=cache)
    live_result = live.score(ETHANOL, protein)
    live.flush()
    offline = BiologyLayer([CacheBackend(FeatureCache(tmp_path), "boltz2")])
    assert offline.score(Molecule("OCC"), protein) == live_result  # a different SMILES spelling


# ----- inside the scorer -------------------------------------------------------------------------


def test_scorer_runs_each_layer_once_per_batch_and_builds_a_feature_table(
    make_backend, protein, ethanol
):
    physics_fake = physics_backend(make_backend)
    bio_fake = boltz_like(make_backend, 0.5)
    scorer = CompatibilityScorer([PhysicsLayer([physics_fake]), BiologyLayer([bio_fake])])
    results = scorer.score_many([ethanol, PROPANOL], protein)
    assert physics_fake.batches == [2] and bio_fake.batches == [2]
    names, matrix = feature_table(results)
    assert matrix.shape == (2, 4)
    assert names == [
        f"physics.{RDKIT}", "physics.rdkit_strain_extra",
        "biology.boltz2_affinity_probability_binary", "biology.boltz2_affinity_pred_value",
    ]  # fmt: skip
    assert results[0].layer_scores["biology"] == 0.5 and not results[0].vetoed


def test_scorer_objectives_work_with_backend_layers(make_backend, protein, ethanol):
    scorer = CompatibilityScorer(
        [
            PhysicsLayer([physics_backend(make_backend)]),
            BiologyLayer([boltz_like(make_backend, 0.5)]),
        ]
    )
    objectives = scorer.objectives([ethanol, PROPANOL], protein)
    assert objectives.shape == (2, 2) and (objectives[:, 1] == 0.5).all()


def test_scorer_propagates_a_vetoing_backend_layer(make_backend, ethanol):
    layer = PhysicsLayer(
        [physics_backend(make_backend, strain=20.0)], veto_rules=[VetoRule(RDKIT, max=15.0)]
    )
    result = CompatibilityScorer([layer]).score(ethanol)
    assert result.vetoed and result.veto_reasons == (f"physics: {RDKIT}: 20 > 15",)


def test_scorer_batch_contract_is_checked(ethanol):
    from molcompat import Layer, LayerResult

    class Short(Layer):
        name = "short"

        def score(self, molecule, target=None):
            return LayerResult(0.5)

        def score_many(self, molecules, target=None):
            return []  # wrong length

    with pytest.raises(ValueError, match="returned 0 results for 1 molecules"):
        CompatibilityScorer([Short()]).score_many([ethanol])


def test_veto_rule_is_part_of_the_public_layers_api():
    from molcompat.layers import VetoRule
    from molcompat.layers.backend_layer import VetoRule as defined

    assert VetoRule is defined
