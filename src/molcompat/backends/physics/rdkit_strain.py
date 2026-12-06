"""RDKit ETKDG/MMFF conformer-strain baseline: runs anywhere (CPU, no weights, no GPU)."""

import importlib.util
from collections.abc import Mapping
from typing import Any

import numpy as np

from molcompat.backends.base import Availability, BackendError, FeatureBackend
from molcompat.backends.physics.conformers import ConformerConfig, generate_ensemble
from molcompat.molecule import Molecule
from molcompat.target import Target


def prepare_molecule(molecule: Molecule | None):
    """Standardized RDKit molecule for ``molecule`` or ``BackendError`` (shared by 3D backends).

    The atoms are in the order of the canonical SMILES, i.e. of the cache key. ETKDG draws random
    numbers in atom order, so without this two spellings of one molecule (one cache entry) would
    give geometries that differ at the 1e-6 level and the entry would depend on which came first.
    """
    from molcompat._optional import require_rdkit

    require_rdkit()
    from rdkit import Chem

    from molcompat.chem.standardize import standardize

    if molecule is None:
        raise BackendError("a molecule is required")
    result = standardize(molecule.smiles)
    if not result.ok:
        label = molecule.name or molecule.smiles
        raise BackendError(f"cannot use {label!r}: {result.reason}")
    canonical = Chem.MolFromSmiles(result.smiles)
    if canonical is None:  # not expected: the standardizer produced this SMILES itself
        raise BackendError(f"cannot use {molecule.name or molecule.smiles!r}: SMILES round trip")
    return canonical


class RDKitStrainBackend(FeatureBackend):
    """Ligand-only conformer energetics from an ETKDGv3 + MMFF94 ensemble.

    ``strain`` here means the MMFF energy of a conformer above the lowest conformer found for
    the SAME molecule. It is not the strain of a bound pose (that needs a pose from docking or
    a co-folding model); it measures how much the molecule pays for leaving its preferred
    shape, summarized over the distinct low-energy minima the search finds. Rigid molecules have
    one minimum and zero strain; flexible ones have many near-degenerate minima.

    Features (all finite; ``rdkit_strain_`` prefix):

    * ``n_conformers``: distinct converged minima kept; ``converged_fraction``: share of the
      embedded conformers that converged.
    * ``median_kcal`` / ``max_kcal``: median / maximum energy above the lowest minimum.
    * ``rgyr_angstrom``, ``npr1``, ``npr2``, ``pbf_angstrom``: radius of gyration and shape
      descriptors (normalized principal moment ratios, plane-of-best-fit distance) of the
      lowest-energy conformer.
    * ``n_unspecified_stereo``: stereo elements the input left open (see
      ``ConformerConfig.unspecified_stereo``); >0 means the numbers describe one arbitrary,
      deterministically chosen stereoisomer.
    """

    name = "rdkit_strain"
    layer = "physics"
    scope = "molecule"
    feature_names = (
        "rdkit_strain_n_conformers",
        "rdkit_strain_converged_fraction",
        "rdkit_strain_median_kcal",
        "rdkit_strain_max_kcal",
        "rdkit_strain_rgyr_angstrom",
        "rdkit_strain_npr1",
        "rdkit_strain_npr2",
        "rdkit_strain_pbf_angstrom",
        "rdkit_strain_n_unspecified_stereo",
    )

    def __init__(self, conformers: ConformerConfig | None = None, **overrides: Any):
        """``conformers`` or keyword overrides of its fields, e.g. ``n_confs=50, seed=1``."""
        from molcompat._optional import require_rdkit

        require_rdkit()
        if conformers is not None and overrides:
            raise ValueError("pass a ConformerConfig or keyword overrides, not both")
        self.conformers = conformers or ConformerConfig(**overrides)

    @property
    def config(self) -> dict[str, Any]:
        return self.conformers.as_config()

    @property
    def versions(self) -> dict[str, str]:
        import rdkit

        return {"rdkit": rdkit.__version__}

    @classmethod
    def availability(cls) -> Availability:
        if importlib.util.find_spec("rdkit") is None:
            return Availability(False, "RDKit is not installed (pip install 'molcompat[chem]')")
        return Availability(True, "CPU")

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        from rdkit.Chem import rdMolDescriptors

        ensemble = generate_ensemble(prepare_molecule(molecule), self.conformers)
        best = ensemble.conf_ids[0]
        strain = ensemble.strain
        return {
            "rdkit_strain_n_conformers": float(ensemble.n_conformers),
            "rdkit_strain_converged_fraction": ensemble.converged_fraction,
            "rdkit_strain_median_kcal": float(np.median(strain)),
            "rdkit_strain_max_kcal": float(strain.max()),
            "rdkit_strain_rgyr_angstrom": rdMolDescriptors.CalcRadiusOfGyration(
                ensemble.mol, confId=best
            ),
            "rdkit_strain_npr1": rdMolDescriptors.CalcNPR1(ensemble.mol, confId=best),
            "rdkit_strain_npr2": rdMolDescriptors.CalcNPR2(ensemble.mol, confId=best),
            "rdkit_strain_pbf_angstrom": rdMolDescriptors.CalcPBF(ensemble.mol, confId=best),
            "rdkit_strain_n_unspecified_stereo": float(ensemble.n_unspecified_stereo),
        }
