from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import pytest

from molcompat import Layer, LayerResult, Molecule, Target
from molcompat.backends import FeatureBackend
from molcompat.backends.base import BackendError, Item, Outcome

TEST_DATA = Path(__file__).parent / "data"


@pytest.fixture(autouse=True, scope="session")
def _empty_tracked_cache_for_the_session(tmp_path_factory):
    """The runners read the repository's tracked cache (``artifacts/``) first. Tests must not
    depend on what a Kaggle run has committed there, so they see an empty one.

    Session scoped on purpose: a module-scoped fixture (the Step 5 / Step 6 smoke runs) is set up
    BEFORE any function-scoped fixture, so a function-scoped isolation alone left those fixtures
    reading the repository's real ``artifacts/cache``."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv(
            "MOLCOMPAT_ARTIFACTS_DIR", str(tmp_path_factory.mktemp("no-artifacts-session"))
        )
        yield


@pytest.fixture(autouse=True)
def _empty_tracked_cache(tmp_path_factory, monkeypatch):
    """A fresh empty tracked cache per test: what one test exports never reaches another."""
    monkeypatch.setenv("MOLCOMPAT_ARTIFACTS_DIR", str(tmp_path_factory.mktemp("no-artifacts")))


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


@pytest.fixture
def make_table():
    """Factory for synthetic ``FeatureTable``s: the label depends on ``chemistry.qed`` only
    (strength ``signal``; 0 means pure noise); the other columns are noise. Molecules share
    ``n_groups`` scaffold groups. No science: only a controlled signal to test the plumbing."""
    import numpy as np

    from molcompat.benchmark.table import FeatureTable

    def _make(n=240, seed=0, signal=1.5, n_groups=60, with_strain=True, pains_rate=0.1):
        rng = np.random.default_rng(seed)
        qed = rng.random(n)
        logit = 0.5 + signal * 4.0 * (qed - 0.5)
        y = (rng.random(n) < 1.0 / (1.0 + np.exp(-logit))).astype(float)
        pains = (rng.random(n) < pains_rate).astype(float)
        columns = {
            "chemistry.qed": qed,
            "chemistry.cns_mpo4": 4.0 * np.clip(qed + rng.normal(0, 0.2, n), 0, 1),
            "chemistry.mw": rng.normal(350, 80, n),
            "chemistry.clogp": rng.normal(2.5, 1.5, n),
            "chemistry.n_alerts_pains": pains,
        }
        if with_strain:
            strain = rng.gamma(2.0, 2.0, n)
            strain[rng.random(n) < 0.2] = np.nan  # physics is missing for some molecules
            columns["physics.rdkit_strain_median_kcal"] = strain
        return FeatureTable(
            tuple(columns),
            np.column_stack(list(columns.values())),
            y,
            tuple(f"s{k}" for k in rng.integers(0, n_groups, n)),
            pains,
            tuple(f"C{'C' * (i % 7)}O{i}" for i in range(n)),
        )

    return _make


@pytest.fixture(scope="session")
def ecfp_rows():
    """192 distinct real molecules (16 ring systems x 12 acyclic substituents) with their Murcko
    scaffold and a label that depends on the SUBSTITUENT (polar -> mostly 1), so a fingerprint
    model can learn it across scaffolds. RDKit needed. Synthetic, not a dataset: plumbing only."""
    pytest.importorskip("rdkit")
    import numpy as np
    from rdkit import Chem

    from molcompat.chem.scaffold import murcko_scaffold

    cores = [
        "c1ccccc1", "c1ccncc1", "c1cncnc1", "c1ccsc1", "c1ccoc1", "C1CCCCC1", "c1ccc2ccccc2c1",
        "c1ccc2[nH]ccc2c1", "c1ccc2ncccc2c1", "C1CCNCC1", "c1cc[nH]c1", "c1c[nH]cn1", "C1CCOCC1",
        "c1ccc2occc2c1", "C1CCCC1", "c1ccc(cc1)-c1ccccc1",
    ]  # fmt: skip
    groups_r = ["C", "CC", "CCC", "F", "Cl", "CC(C)C", "O", "N", "OC", "C(=O)O", "N#C", "S"]
    polar = {"O", "N", "OC", "C(=O)O", "N#C", "S"}
    rng = np.random.default_rng(0)
    smiles, scaffolds, labels = [], [], []
    for core in cores:
        for r in groups_r:
            raw = r + core
            smiles.append(Chem.MolToSmiles(Chem.MolFromSmiles(raw)))
            scaffolds.append(murcko_scaffold(raw))
            labels.append(float(rng.random() < (0.85 if r in polar else 0.15)))
    return tuple(smiles), tuple(scaffolds), np.array(labels)


@pytest.fixture
def make_tracked(ecfp_rows):
    """Write a tracked benchmark run like the Kaggle ones (``benchmark.json`` + the
    ``oof_predictions.csv``) for the synthetic ``ecfp_rows``: a tracked ``formula`` and ``logreg``
    (stored predictions read back through ``TrackedPredictions``) and a score method ``qed``,
    scaffold 5-fold, seed 0, reference ``formula``. Returns the task directory."""
    import numpy as np

    from molcompat.benchmark.baselines import TrackedPredictions
    from molcompat.benchmark.cv import run_cv
    from molcompat.benchmark.methods import Fitted, Method
    from molcompat.benchmark.report import write_results
    from molcompat.benchmark.table import FeatureTable

    class HeteroatomScore(Method):
        """A score method: the number of N / O / S atoms (a stand-in for QED)."""

        kind = "score"

        def __init__(self):
            object.__setattr__(self, "name", "qed")

        def fit(self, train, seed):
            return Fitted(
                lambda t: np.array([sum(c in "NOS" for c in s) + 0.01 * len(s) for s in t.smiles])
            )

    def make(root, experiment="step4_v3_benchmark", task="clintox-tox", n_boot=40, seed=0):
        smiles, groups, y = ecfp_rows
        n = len(y)
        rng = np.random.default_rng(5)
        formula = np.clip(0.5 + (y - 0.5) * 0.5 + rng.normal(0, 0.2, n), 0.01, 0.99)
        logreg = np.clip(0.5 + (y - 0.5) * 0.3 + rng.normal(0, 0.25, n), 0.01, 0.99)
        table = FeatureTable((), np.empty((n, 0)), y, groups, np.zeros(n), smiles)
        result = run_cv(
            table,
            [
                TrackedPredictions("formula", dict(zip(smiles, formula, strict=True))),
                TrackedPredictions("logreg", dict(zip(smiles, logreg, strict=True))),
                HeteroatomScore(),
            ],
            task=task,
            n_splits=5,
            seed=seed,
            n_boot=n_boot,
            reference="formula",
            n_jobs=1,
        )
        directory = root / experiment / task
        write_results(result, table, directory)
        return directory

    return make
