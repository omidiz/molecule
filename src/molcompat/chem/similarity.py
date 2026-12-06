"""Metabolite-likeness: similarity of a molecule to a reference set of endogenous metabolites."""

from collections.abc import Iterable

import numpy as np

from molcompat._optional import RDKIT_HINT
from molcompat.chem.standardize import StandardizeConfig, standardize

try:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
except ImportError as exc:
    raise ImportError(RDKIT_HINT) from exc


class MetaboliteReference:
    """Morgan-fingerprint index over reference metabolites.

    Args:
        smiles: reference metabolites (e.g. ``load_metabolites().smiles``).
        standardize_input: standardize each SMILES first (skip if already standardized).
        radius, n_bits: Morgan fingerprint settings.
        top_k: size of the neighbourhood averaged by ``top_k_mean_sim``.
    """

    def __init__(
        self,
        smiles: Iterable[str],
        *,
        standardize_input: bool = True,
        radius: int = 2,
        n_bits: int = 2048,
        top_k: int = 5,
    ):
        if top_k < 1:
            raise ValueError("top_k must be >= 1")
        self.top_k = top_k
        self._generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
        config = StandardizeConfig()
        canonical: list[str] = []
        fingerprints = []
        self.n_skipped = 0
        for smi in smiles:
            if standardize_input:
                result = standardize(smi, config)
                mol, canon = result.mol, result.smiles
            else:
                mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
                canon = Chem.MolToSmiles(mol) if mol is not None else None
            if mol is None or canon is None:
                self.n_skipped += 1
                continue
            canonical.append(canon)
            fingerprints.append(self._generator.GetFingerprint(mol))
        if not fingerprints:
            raise ValueError("metabolite reference is empty after standardization")
        self._fingerprints = fingerprints
        self._canonical = np.asarray(canonical, dtype=object)

    def __len__(self) -> int:
        return len(self._fingerprints)

    def similarities(self, mol: "Chem.Mol") -> np.ndarray:
        """Tanimoto similarity of ``mol`` to every reference metabolite."""
        fp = self._generator.GetFingerprint(mol)
        return np.asarray(DataStructs.BulkTanimotoSimilarity(fp, self._fingerprints))

    def features(
        self, mol: "Chem.Mol", canonical_smiles: str | None = None, *, exclude_identical=False
    ) -> dict[str, float]:
        """``metabolite_max_sim`` and ``metabolite_top<k>_mean_sim``.

        With ``exclude_identical`` the reference entry equal to the query (same canonical
        SMILES) is ignored. Use it when scoring molecules that are themselves in the reference
        set (e.g. building training features) so they do not trivially score 1.0.
        """
        sims = self.similarities(mol)
        if exclude_identical:
            canonical_smiles = canonical_smiles or Chem.MolToSmiles(mol)
            sims = sims[self._canonical != canonical_smiles]
        if sims.size == 0:
            return {"metabolite_max_sim": 0.0, f"metabolite_top{self.top_k}_mean_sim": 0.0}
        top = np.sort(sims)[::-1][: self.top_k]
        return {
            "metabolite_max_sim": float(top[0]),
            f"metabolite_top{self.top_k}_mean_sim": float(top.mean()),
        }
