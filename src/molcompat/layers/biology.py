"""Biology layer (e.g. binding, toxicity, ADME). Formula not implemented yet."""

from molcompat.layers.base import Layer
from molcompat.molecule import Molecule


class BiologyLayer(Layer):
    name = "biology"

    def score(self, a: Molecule, b: Molecule) -> float:
        raise NotImplementedError("Biology-layer formula has not been implemented yet.")
