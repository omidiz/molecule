from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import pytest

from molcompat import Layer, LayerResult, Molecule, Target
from molcompat.backends import FeatureBackend
from molcompat.backends.base import BackendError, Item, Outcome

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


class FakeBackend(FeatureBackend):
    """A backend with no science that records every call, for plumbing tests.

    Features are ``<name>_x`` / ``<name>_y`` (override with ``features``). By default they depend
    on whatever the scope uses: the SMILES length and/or the target name length. ``fn`` replaces
    that. Raise ``BackendError`` from ``fn`` to simulate a per-input failure; any other exception
    simulates a crash.
    """

    def __init__(
        self,
        name: str = "fake",
        *,
        layer: str = "physics",
        scope: str = "molecule",
        features: Sequence[str] | None = None,
        fn: Callable[[Molecule | None, Target | None], Mapping[str, float]] | None = None,
        config: dict | None = None,
    ):
        self.name = name
        self.layer = layer
        self.scope = scope  # type: ignore[assignment]
        self._features = tuple(features or (f"{name}_x", f"{name}_y"))
        self._fn = fn
        self._config = config or {}
        self.single_calls = 0
        self.batches: list[int] = []  # size of every compute_many call

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self._features

    @property
    def config(self) -> dict:
        return dict(self._config)

    def compute(self, molecule, target):
        self.single_calls += 1
        if self._fn is not None:
            return self._fn(molecule, target)
        size = (len(molecule.smiles) if molecule else 0) + (len(target.name) if target else 0)
        return {name: float(size + i) for i, name in enumerate(self._features)}

    def compute_many(self, items: Sequence[Item]) -> list[Outcome]:
        self.batches.append(len(items))
        return super().compute_many(items)


@pytest.fixture
def make_backend():
    return FakeBackend


@pytest.fixture
def fail_on():
    """``fn`` factory: raise ``BackendError`` for molecules whose SMILES is in ``bad``."""

    def _make(*bad: str):
        def fn(molecule, target):
            if molecule is not None and molecule.smiles in bad:
                raise BackendError(f"cannot use {molecule.smiles!r}: nope")
            return {"fake_x": 1.0, "fake_y": 2.0}

        return fn

    return _make


@pytest.fixture
def protein() -> Target:
    """A made-up 30-residue protein with a pocket (not a real sequence)."""
    return Target(
        "TOY",
        identifier="X00001",
        sequence="MKTAYIAKQRQISFVKSHFSRQLEERLGLI",
        pocket_residues=(4, 5, 9),
    )
