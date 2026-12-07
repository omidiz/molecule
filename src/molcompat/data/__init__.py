"""Reproducible dataset loaders, preprocessing and scaffold splits (needs RDKit)."""

from molcompat._optional import require_rdkit

require_rdkit()

from molcompat.data.datasets import (  # noqa: E402
    LOADERS,
    load_approved_drugs,
    load_clintox,
    load_dataset,
    load_metabolites,
)
from molcompat.data.records import MoleculeDataset, MoleculeRecord, PreprocessReport  # noqa: E402
from molcompat.data.splits import (  # noqa: E402
    Split,
    scaffold_kfold,
    scaffold_split,
    scaffolds_of,
)

__all__ = [
    "LOADERS",
    "MoleculeDataset",
    "MoleculeRecord",
    "PreprocessReport",
    "Split",
    "load_approved_drugs",
    "load_clintox",
    "load_dataset",
    "load_metabolites",
    "scaffold_kfold",
    "scaffold_split",
    "scaffolds_of",
]
