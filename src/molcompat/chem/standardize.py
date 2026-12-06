"""Deterministic molecule standardization (salts, charges, canonical SMILES)."""

from dataclasses import dataclass

from molcompat._optional import RDKIT_HINT

try:
    from rdkit import Chem, rdBase
    from rdkit.Chem.MolStandardize import rdMolStandardize
except ImportError as exc:
    raise ImportError(RDKIT_HINT) from exc

# Reasons a molecule can be rejected (also the keys of the preprocessing report).
EMPTY = "empty"
INVALID = "invalid_smiles"
FAILED = "standardization_failed"
DUMMY_ATOMS = "dummy_atoms"
NO_CARBON = "no_carbon"
TOO_SMALL = "too_small"
TOO_LARGE = "too_large"


@dataclass(frozen=True)
class StandardizeConfig:
    """What `standardize` does. Defaults suit drug-like, organic molecules."""

    keep_largest_fragment: bool = True  # strip salts / counter-ions / solvents
    neutralize: bool = True  # e.g. carboxylates -> acids (quaternary N+ is kept)
    allow_dummy_atoms: bool = False  # `*` R-group / polymer atoms
    require_carbon: bool = True  # drop inorganics
    min_heavy_atoms: int = 3
    max_heavy_atoms: int = 150


@dataclass(frozen=True)
class StandardizeResult:
    """``smiles``/``mol`` are set iff ``reason`` is None."""

    smiles: str | None = None
    mol: "Chem.Mol | None" = None
    reason: str | None = None

    @property
    def ok(self) -> bool:
        return self.reason is None


_FRAGMENTS = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_UNCHARGER = rdMolStandardize.Uncharger()


def standardize(smiles: str, config: StandardizeConfig | None = None) -> StandardizeResult:
    """Parse and standardize one SMILES; never raises, reports why on rejection."""
    config = config or StandardizeConfig()
    if not isinstance(smiles, str) or not smiles.strip():
        return StandardizeResult(reason=EMPTY)
    try:
        with rdBase.BlockLogs():  # real-world files contain unparsable rows; don't spam stderr
            mol = Chem.MolFromSmiles(smiles.strip())
            if mol is None:
                return StandardizeResult(reason=INVALID)
            mol = rdMolStandardize.Cleanup(mol)
            if config.keep_largest_fragment:
                mol = _FRAGMENTS.choose(mol)
            if config.neutralize:
                mol = _UNCHARGER.uncharge(mol)
            if not config.allow_dummy_atoms and any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
                return StandardizeResult(reason=DUMMY_ATOMS)
            if config.require_carbon and not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
                return StandardizeResult(reason=NO_CARBON)
            heavy = mol.GetNumHeavyAtoms()
            if heavy < config.min_heavy_atoms:
                return StandardizeResult(reason=TOO_SMALL)
            if heavy > config.max_heavy_atoms:
                return StandardizeResult(reason=TOO_LARGE)
            return StandardizeResult(smiles=Chem.MolToSmiles(mol), mol=mol)
    except Exception:  # RDKit raises assorted exception types on pathological input
        return StandardizeResult(reason=FAILED)
