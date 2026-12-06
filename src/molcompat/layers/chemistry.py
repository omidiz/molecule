"""Chemistry layer (e.g. reactivity, functional-group compatibility). Not implemented yet."""

from molcompat.layers.base import Layer
from molcompat.molecule import Molecule


class ChemistryLayer(Layer):
    name = "chemistry"

    def score(self, a: Molecule, b: Molecule) -> float:
        raise NotImplementedError("Chemistry-layer formula has not been implemented yet.")
