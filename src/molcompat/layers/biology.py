"""Biology layer (e.g. binding, toxicity, ADME against a target). Formula not implemented yet."""

from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target


class BiologyLayer(Layer):
    name = "biology"

    def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
        raise NotImplementedError("Biology-layer formula has not been implemented yet.")
