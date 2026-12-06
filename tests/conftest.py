from collections.abc import Callable, Mapping
from pathlib import Path

import pytest

from molcompat import Layer, LayerResult, Molecule, Target

TEST_DATA = Path(__file__).parent / "data"


@pytest.fixture
def make_layer():
    """Factory for toy layers so tests never depend on real science.

    ``value`` is a fixed score, or a function ``(molecule, target) -> score``.
    """

    def _make(
        name: str,
        value: float | Callable[[Molecule, Target | None], float],
        *,
        features: Mapping[str, float] | None = None,
        veto_reasons: tuple[str, ...] = (),
    ) -> Layer:
        class ToyLayer(Layer):
            def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
                score = value(molecule, target) if callable(value) else value
                return LayerResult(
                    score, features or {}, veto=bool(veto_reasons), veto_reasons=veto_reasons
                )

        ToyLayer.name = name
        return ToyLayer()

    return _make


@pytest.fixture
def fixtures_dir() -> Path:
    """Directory with tiny offline fixtures (real excerpts of the public datasets)."""
    return TEST_DATA


@pytest.fixture
def ethanol() -> Molecule:
    return Molecule("CCO", name="ethanol")


@pytest.fixture
def brain() -> Target:
    return Target("brain", kind="tissue", tags={"cns"})
