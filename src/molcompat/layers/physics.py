"""Physics layer (e.g. sterics, electrostatics, solvation). Formula not implemented yet."""

from molcompat.layers.base import Layer
from molcompat.molecule import Molecule


class PhysicsLayer(Layer):
    name = "physics"

    def score(self, a: Molecule, b: Molecule) -> float:
        raise NotImplementedError("Physics-layer formula has not been implemented yet.")
