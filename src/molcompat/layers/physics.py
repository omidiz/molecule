"""Physics layer (e.g. sterics, electrostatics, solvation). Formula not implemented yet."""

from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target


class PhysicsLayer(Layer):
    name = "physics"

    def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
        raise NotImplementedError("Physics-layer formula has not been implemented yet.")
