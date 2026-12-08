"""Chemistry layer: physicochemical / CNS descriptors, structural alerts, metabolite-likeness.

Requires RDKit (``pip install 'molcompat[chem]'``); the dependency is imported when the layer
is constructed, so ``import molcompat`` works without it.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

from molcompat._optional import require_rdkit
from molcompat.layers.base import Layer, LayerResult
from molcompat.molecule import Molecule
from molcompat.target import Target

if TYPE_CHECKING:
    from molcompat.chem.similarity import MetaboliteReference
    from molcompat.chem.standardize import StandardizeConfig

CNS_MPO4_MAX = 4.0  # four RDKit-computable terms, each in [0, 1] (see molcompat.chem.cns)


class ChemistryLayer(Layer):
    """Scores a candidate from its structure alone (``target`` only selects the baseline).

    Features (all finite floats, stable names): physicochemical descriptors (``mw``, ``clogp``,
    ``tpsa``, ``hbd``, ``hba``, ``rotatable_bonds``, ``heavy_atoms``, ``formal_charge``,
    ``rings``, ``aromatic_rings``, ``fsp3``, ``stereocenters``, ``lipinski_violations``),
    ``qed``, CNS MPO terms (``cns_mpo_clogp/mw/tpsa/hbd`` and their sum ``cns_mpo4``, 0-4),
    alert counts (``n_alerts_pains/brenk/nih``) and, when a ``metabolite_reference`` is
    given, ``metabolite_max_sim`` and ``metabolite_top<k>_mean_sim``.

    ``score`` is a transparent BASELINE, not the final formula: QED, or for a CNS target
    (``Target.is_cns``) the mean of QED and ``cns_mpo4 / 4``. Learn better weights from the
    features later.

    Veto: any alert in ``veto_catalogs`` (default PAINS only).

    Args:
        metabolite_reference: enables the metabolite-likeness features.
        veto_catalogs: subset of ``("PAINS", "BRENK", "NIH")`` that vetoes.
        standardize_config: overrides the default candidate cleaning (salt stripping,
            neutralization, size/carbon filters). Candidates are always standardized.
        exclude_identical_metabolites: ignore the reference entry identical to the candidate
            (use when scoring molecules that are part of the reference, to avoid leakage).
    """

    name = "chemistry"

    def __init__(
        self,
        *,
        metabolite_reference: "MetaboliteReference | None" = None,
        veto_catalogs: Sequence[str] = ("PAINS",),
        standardize_config: "StandardizeConfig | None" = None,
        exclude_identical_metabolites: bool = False,
    ):
        require_rdkit()
        from molcompat.chem.alerts import AlertScreen
        from molcompat.chem.standardize import StandardizeConfig

        self._metabolites = metabolite_reference
        self._exclude_identical = exclude_identical_metabolites
        self._alerts = AlertScreen(veto_catalogs)
        self._config = standardize_config or StandardizeConfig()

    @property
    def metabolite_reference(self) -> "MetaboliteReference | None":
        return self._metabolites

    @property
    def exclude_identical_metabolites(self) -> bool:
        return self._exclude_identical

    def _prepare(self, molecule: Molecule):
        from molcompat.chem.standardize import standardize

        result = standardize(molecule.smiles, self._config)
        if not result.ok:
            label = molecule.name or molecule.smiles
            raise ValueError(f"cannot score {label!r}: {result.reason}")
        return result.mol, result.smiles

    def score(self, molecule: Molecule, target: Target | None = None) -> LayerResult:
        from molcompat.chem.alerts import CATALOGS
        from molcompat.chem.descriptors import physchem_features

        mol, canonical = self._prepare(molecule)
        features = physchem_features(mol)

        report = self._alerts.screen(mol)
        for catalog in CATALOGS:
            features[f"n_alerts_{catalog.lower()}"] = float(report.counts[catalog])

        if self._metabolites is not None:
            features.update(
                self._metabolites.features(
                    mol, canonical, exclude_identical=self._exclude_identical
                )
            )

        score = features["qed"]
        if target is not None and target.is_cns:
            score = 0.5 * score + 0.5 * features["cns_mpo4"] / CNS_MPO4_MAX

        reasons = self._alerts.veto_reasons(report)
        return LayerResult(score, features, veto=bool(reasons), veto_reasons=reasons)
