"""Two standard fingerprint baselines for the benchmark: ECFP4 + logistic regression and the
maximum Tanimoto similarity to the training actives.

Both read the molecules' SMILES from the feature table (``FeatureTable.smiles``), never its
feature columns, so they run on the same rows, folds and bootstrap resamples as every other
method and need no Physics, Chemistry-layer or Biology features. They answer the question a
reviewer always asks of a descriptor-based score: does a plain structural fingerprint do as well?

* ``ecfp4-logreg``: Morgan fingerprints (radius 2, 2048 bits, binary, no chirality) and an
  L2-regularized logistic regression whose ``C`` is chosen ONLY by an inner scaffold CV inside the
  training fold, exactly like the descriptor ``logreg``. A probability method, judged as is.
* ``tanimoto-nn``: the score of a molecule is its highest Tanimoto similarity (on the same bits)
  to the compatible / active molecules of the TRAINING fold. A ranking score with no
  hyperparameter; the benchmark Platt-scales it on the training fold for the calibration metrics,
  like QED and CNS-MPO4 (the ranking metrics use the raw similarity). It is the "similarity to
  known actives" baseline of ligand-based virtual screening, so on a task whose label 1 is the
  COMMON class (ClinTox) it measures similarity to the majority, which is a weak signal by design.

Leakage: the reference set of ``tanimoto-nn`` and every fitted weight come from the training rows
only. A molecule is never its own neighbour: a row that is in the reference set (the training rows
the benchmark scores for the Platt fit) is compared with every OTHER reference molecule, so its
score is a leave-one-out score and the training distribution the calibration sees matches the
test distribution.

RDKit and scikit-learn are imported lazily; ``import molcompat`` stays light.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from functools import cache, lru_cache
from typing import ClassVar

import numpy as np

from molcompat._optional import require_rdkit, require_sklearn
from molcompat.benchmark.methods import Fitted, Kind, Method, select_by_inner_cv
from molcompat.benchmark.table import FeatureTable

RADIUS = 2  # ECFP4: the diameter is 4 bonds, the Morgan radius 2
N_BITS = 2048


@lru_cache(maxsize=1)
def _generator():
    from rdkit.Chem import rdFingerprintGenerator

    return rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)


@cache
def _bits(smiles: str) -> np.ndarray:
    """The binary Morgan fingerprint of one molecule (read-only, cached per process: the
    nested CV asks for the same molecules many times)."""
    from rdkit import Chem

    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit cannot parse the SMILES {smiles!r}")
    bits = np.asarray(_generator().GetFingerprintAsNumPy(molecule), dtype=np.uint8)
    bits.setflags(write=False)
    return bits


def ecfp4(smiles: Sequence[str]) -> np.ndarray:
    """``(n, N_BITS)`` uint8 matrix of binary ECFP4 fingerprints (radius 2, 2048 bits)."""
    require_rdkit()
    if len(smiles) == 0:
        return np.zeros((0, N_BITS), dtype=np.uint8)
    return np.stack([_bits(s) for s in smiles])


def tanimoto_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """``(len(a), len(b))`` Tanimoto similarities of binary fingerprints:
    ``|x and y| / (|x| + |y| - |x and y|)``. Two molecules with no bit set at all have
    similarity 0, not NaN."""
    x, y = a.astype(np.float32), b.astype(np.float32)
    shared = x @ y.T
    union = x.sum(axis=1)[:, None] + y.sum(axis=1)[None, :] - shared
    out = np.zeros(shared.shape, dtype=float)
    np.divide(shared, union, out=out, where=union > 0)
    return out


def _smiles_of(table: FeatureTable) -> list[str]:
    if not table.smiles:
        raise ValueError(
            "a fingerprint method needs the molecules' SMILES (FeatureTable.smiles is empty)"
        )
    return list(table.smiles)


@dataclass(frozen=True)
class Ecfp4LogisticMethod(Method):
    """ECFP4 bits + L2-regularized logistic regression, ``C`` chosen by inner scaffold CV (the
    lowest pooled out-of-fold log loss, ties to the more regularized value). Needs RDKit and
    scikit-learn."""

    name: str = "ecfp4-logreg"
    c_grid: tuple[float, ...] = (0.01, 0.1, 1.0, 10.0)
    inner_splits: int = 3
    kind: ClassVar[Kind] = "probability"

    def check_available(self) -> None:
        require_rdkit()
        require_sklearn()

    @staticmethod
    def _fit_model(c: float, table: FeatureTable):
        from sklearn.linear_model import LogisticRegression

        model = LogisticRegression(C=c, max_iter=5000)
        model.fit(ecfp4(_smiles_of(table)), table.y)
        return lambda t: model.predict_proba(ecfp4(_smiles_of(t)))[:, 1], model

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        self.check_available()

        def predict_fold(c: float, sub_train: FeatureTable, sub_test: FeatureTable) -> np.ndarray:
            return self._fit_model(c, sub_train)[0](sub_test)

        best, losses = select_by_inner_cv(
            train, self.c_grid, predict_fold, folds=self.inner_splits, seed=seed
        )
        predict, _ = self._fit_model(self.c_grid[best], train)
        info = {
            "C": self.c_grid[best],
            "C_inner_log_loss": dict(zip(map(str, self.c_grid), losses, strict=True))
            if losses
            else None,
            "fingerprint": f"ECFP4 (Morgan radius {RADIUS}, {N_BITS} bits, binary)",
            "n_train": len(train),
            "n_bits_set_in_train": int(ecfp4(_smiles_of(train)).any(axis=0).sum()),
        }
        return Fitted(predict, info)


@dataclass(frozen=True)
class TanimotoNNMethod(Method):
    """The highest ECFP4 Tanimoto similarity to the training molecules of class ``positive``
    (1 = compatible / active). A ranking score; a molecule never counts as its own neighbour.
    Needs RDKit."""

    name: str = "tanimoto-nn"
    positive: int = 1
    kind: ClassVar[Kind] = "score"

    def check_available(self) -> None:
        require_rdkit()

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        self.check_available()
        smiles = _smiles_of(train)
        reference = [s for s, label in zip(smiles, train.y, strict=True) if label == self.positive]
        if not reference:
            raise ValueError(f"no training molecule has the label {self.positive}")
        reference_bits = ecfp4(reference)
        position = {s: j for j, s in enumerate(reference)}

        def predict(table: FeatureTable) -> np.ndarray:
            queries = _smiles_of(table)
            similarity = tanimoto_matrix(ecfp4(queries), reference_bits)
            for i, s in enumerate(queries):
                if s in position:  # leave this molecule out of its own neighbourhood
                    similarity[i, position[s]] = -1.0
            best = similarity.max(axis=1)
            return np.where(best >= 0.0, best, np.nan)  # no other reference molecule: unscored

        info = {
            "fingerprint": f"ECFP4 (Morgan radius {RADIUS}, {N_BITS} bits, binary)",
            "n_train": len(train),
            "n_reference": len(reference),
            "reference_label": self.positive,
            "leave_self_out": True,
        }
        return Fitted(predict, info)
