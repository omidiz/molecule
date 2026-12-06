import pytest

from molcompat import Layer
from molcompat.layers import BiologyLayer, ChemistryLayer, PhysicsLayer


def test_three_layers_follow_the_contract():
    layers = [PhysicsLayer(), ChemistryLayer(), BiologyLayer()]
    assert all(isinstance(layer, Layer) for layer in layers)
    assert [layer.name for layer in layers] == ["physics", "chemistry", "biology"]


@pytest.mark.parametrize("layer_cls", [PhysicsLayer, ChemistryLayer, BiologyLayer])
def test_unimplemented_layers_fail_loudly(layer_cls, ethanol, water):
    # Remove this test for a layer once its formula is implemented (and test that instead).
    with pytest.raises(NotImplementedError):
        layer_cls().score(ethanol, water)
