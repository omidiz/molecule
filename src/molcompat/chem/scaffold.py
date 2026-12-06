"""Bemis-Murcko scaffolds."""

from molcompat._optional import RDKIT_HINT

try:
    from rdkit import Chem, rdBase
    from rdkit.Chem.Scaffolds import MurckoScaffold
except ImportError as exc:
    raise ImportError(RDKIT_HINT) from exc


def murcko_scaffold(smiles: str, *, chirality: bool = False) -> str:
    """Murcko scaffold SMILES; acyclic molecules have the empty scaffold ``""``."""
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot parse SMILES: {smiles!r}")
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=chirality)
