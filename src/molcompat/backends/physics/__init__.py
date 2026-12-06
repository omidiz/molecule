"""Physics backends: 3D energetics from RDKit (anywhere) and MACE (GPU).

Importing this package does not import torch, ASE or MACE; they are loaded when a MACE model
is first needed.
"""

from molcompat.backends.physics.conformers import ConformerConfig, Ensemble, generate_ensemble
from molcompat.backends.physics.mace import MaceBackend
from molcompat.backends.physics.rdkit_strain import RDKitStrainBackend

__all__ = ["ConformerConfig", "Ensemble", "MaceBackend", "RDKitStrainBackend", "generate_ensemble"]
