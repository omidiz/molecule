import math

import pytest

from molcompat import Layer, LayerResult, Molecule, Target
from molcompat.layers import BiologyLayer, PhysicsLayer


def test_layer_result_normalises_and_validates():
    r = LayerResult(1, {"a": 2}, veto=True, veto_reasons=["why"])
    assert r.score == 1.0 and r.features == {"a": 2.0} and r.veto_reasons == ("why",)
    assert LayerResult(0.5).veto is False


@pytest.mark.parametrize(
    "kwargs",
    [
        {"score": -0.01},
        {"score": 1.01},
        {"score": math.nan},
        {"score": 0.5, "features": {"a": math.nan}},
        {"score": 0.5, "features": {"a": math.inf}},
        {"score": 0.5, "veto_reasons": ("reason without veto",)},
    ],
)
def test_layer_result_rejects_bad_values(kwargs):
    with pytest.raises(ValueError):
        LayerResult(**kwargs)


def test_molecule_rejects_empty_smiles():
    with pytest.raises(ValueError):
        Molecule("  ")


def test_target_defaults_and_validation():
    t = Target("DRD2", identifier="P14416", tags=["cns", "gpcr"])
    assert t.kind == "protein" and t.is_cns and t.tags == frozenset({"cns", "gpcr"})
    assert not Target("liver", kind="tissue").is_cns
    assert hash(Target("a", metadata={"x": 1})) == hash(Target("a"))  # metadata ignored
    for bad in ({"name": " "}, {"name": "x", "kind": "organelle"}):
        with pytest.raises(ValueError):
            Target(**bad)
    with pytest.raises(TypeError):
        Target("x", tags="cns")


@pytest.mark.parametrize("layer_cls", [PhysicsLayer, BiologyLayer])
def test_unimplemented_layers_fail_loudly(layer_cls, ethanol):
    # Remove this test for a layer once its formula is implemented (and test that instead).
    layer = layer_cls()
    assert isinstance(layer, Layer)
    with pytest.raises(NotImplementedError):
        layer.score(ethanol)
