"""Cache keys: the identity of a molecule / target / pair for stored features."""

from molcompat._optional import require_rdkit
from molcompat.backends.base import BackendError, FeatureBackend
from molcompat.molecule import Molecule
from molcompat.target import Target

#: Bump if the molecule key definition changes (recorded in cache manifests).
KEY_VERSION = 1


def molecule_key(molecule: Molecule) -> str:
    """Canonical SMILES of the standardized parent (salts stripped, neutralized, no stereo loss).

    This is exactly the ``smiles`` that ``molcompat.data`` writes, so a prepared dataset's
    SMILES are already keys. Requires RDKit. Raises ``BackendError`` for structures the
    standardizer rejects (invalid SMILES, no carbon, too small/large, ...).
    """
    require_rdkit()
    from molcompat.chem.standardize import standardize

    result = standardize(molecule.smiles)
    if not result.ok:
        label = molecule.name or molecule.smiles
        raise BackendError(f"cannot use {label!r}: {result.reason}")
    return result.smiles


def item_key(
    backend: FeatureBackend, molecule: Molecule | None, target: Target | None
) -> tuple[str, str]:
    """``(molecule_key, target_key)`` for ``backend``; the unused part is ``""``.

    Raises ``BackendError`` if a part the backend's scope needs is missing or unusable.
    """
    backend.require_item(molecule, target)
    mol_part = molecule_key(molecule) if backend.needs_molecule and molecule else ""
    target_part = target.key if backend.needs_target and target else ""
    return mol_part, target_part
