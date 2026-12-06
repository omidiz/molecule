from collections.abc import Callable

import pytest

from molcompat import Layer, Molecule


@pytest.fixture
def make_layer():
    """Factory for toy layers so tests never depend on real science.

    ``value`` is a fixed score, or a function ``(a, b) -> score`` for molecule-dependent scores.
    """

    def _make(name: str, value: float | Callable[[Molecule, Molecule], float]) -> Layer:
        class ToyLayer(Layer):
            def score(self, a: Molecule, b: Molecule) -> float:
                return value(a, b) if callable(value) else value

        ToyLayer.name = name
        return ToyLayer()

    return _make


@pytest.fixture
def ethanol() -> Molecule:
    return Molecule("CCO", name="ethanol")


@pytest.fixture
def water() -> Molecule:
    return Molecule("O", name="water")
