"""MACE backend: machine-learned (MACE-OFF23) energies of RDKit conformers; GPU on Kaggle.

Pipeline: the same ETKDGv3/MMFF ensemble as ``RDKitStrainBackend`` (identical ``ConformerConfig``
gives identical conformers), then a MACE energy for every kept conformer, optionally after a
short MACE relaxation. Strain is measured on the MACE energy surface instead of MMFF.

Licence note: the MACE-OFF23 weights are released under the Academic Software License (ASL),
which does not permit commercial use. Check it before using the features commercially.
"""

import importlib.metadata
import importlib.util
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from molcompat.backends.base import (
    Availability,
    BackendError,
    BackendUnavailable,
    FeatureBackend,
    Preparation,
)
from molcompat.backends.physics.conformers import ConformerConfig, generate_ensemble
from molcompat.backends.physics.rdkit_strain import prepare_molecule
from molcompat.molecule import Molecule
from molcompat.target import Target

#: 1 eV in kcal/mol (96.485332 kJ/mol per eV / 4.184 kJ per kcal).
EV_TO_KCAL_PER_MOL = 23.060548

#: Elements MACE-OFF23 was trained on (neutral organic molecules).
MACE_OFF_ELEMENTS = frozenset({"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"})
MACE_OFF_MODELS = ("small", "medium", "large")

#: ``(element symbols, positions in Å) -> total energy in eV``.
EnergyFunction = Callable[[Sequence[str], np.ndarray], float]


class MaceBackend(FeatureBackend):
    """MACE energies on an RDKit conformer ensemble.

    Features (``mace_`` prefix; energies are *relative*, absolute MACE energies are not
    comparable across molecules):

    * ``n_conformers``: distinct conformers evaluated.
    * ``strain_median_kcal`` / ``strain_max_kcal``: median / maximum MACE energy above the
      lowest-MACE-energy conformer.
    * ``mmff_gap_kcal``: how much higher MACE rates the MMFF-lowest conformer than its own best
      one (0 when MMFF and MACE agree on the best conformer).

    Args:
        model: ``"small"``, ``"medium"`` or ``"large"`` (MACE-OFF23; downloaded on first use,
            so Kaggle Internet must be on) or ignored when ``model_path`` is given.
        model_path: a local ``.model`` file, e.g. from an attached Kaggle Dataset (works offline).
            Elements are then not pre-checked: the model decides.
        device: ``"cuda"``/``"cpu"``; default CUDA when available. Not part of the fingerprint.
        dtype: ``"float64"`` (default, as MACE recommends for geometry work) or ``"float32"``.
        conformers: the conformer search settings (shared with ``RDKitStrainBackend``).
        relax_steps: MACE/LBFGS steps before each energy; 0 (default) = single point at the MMFF
            geometry. Relaxed conformers are not de-duplicated again.
        fmax: force tolerance in eV/Å for the relaxation.
        energy_fn: inject an energy function instead of loading MACE (tests, other potentials).
    """

    name = "mace"
    layer = "physics"
    scope = "molecule"
    feature_names = (
        "mace_n_conformers",
        "mace_strain_median_kcal",
        "mace_strain_max_kcal",
        "mace_mmff_gap_kcal",
    )

    def __init__(
        self,
        model: str = "medium",
        *,
        model_path: str | Path | None = None,
        device: str | None = None,
        dtype: str = "float64",
        conformers: ConformerConfig | None = None,
        relax_steps: int = 0,
        fmax: float = 0.05,
        energy_fn: EnergyFunction | None = None,
    ):
        from molcompat._optional import require_rdkit

        require_rdkit()
        if model_path is None and model not in MACE_OFF_MODELS:
            raise ValueError(f"model must be one of {MACE_OFF_MODELS} or use model_path")
        if dtype not in ("float32", "float64"):
            raise ValueError("dtype must be 'float32' or 'float64'")
        if relax_steps < 0 or fmax <= 0:
            raise ValueError("relax_steps must be >= 0 and fmax > 0")
        if energy_fn is not None and relax_steps:
            raise ValueError("relax_steps needs the built-in MACE evaluator (no energy_fn)")
        if energy_fn is None:
            _require_mace()
        self.model = model
        self.model_path = Path(model_path) if model_path is not None else None
        self.device = device
        self.dtype = dtype
        self.conformers = conformers or ConformerConfig()
        self.relax_steps = relax_steps
        self.fmax = fmax
        self._energy_fn = energy_fn

    @property
    def config(self) -> dict[str, Any]:
        return {
            "model": self.model_path.name if self.model_path else self.model,
            "dtype": self.dtype,
            "relax_steps": self.relax_steps,
            "fmax": self.fmax,
            "conformers": self.conformers.as_config(),
        }

    @property
    def versions(self) -> dict[str, str]:
        import rdkit

        out = {"rdkit": rdkit.__version__}
        for dist in ("mace-torch", "torch", "ase"):
            try:
                out[dist] = importlib.metadata.version(dist)
            except importlib.metadata.PackageNotFoundError:
                pass
        return out

    @classmethod
    def availability(cls) -> Availability:
        missing = [
            m for m in ("rdkit", "torch", "mace", "ase") if importlib.util.find_spec(m) is None
        ]
        if missing:
            return Availability(False, f"missing {', '.join(missing)} (pip install mace-torch)")
        return Availability(True, "needs weights: Internet for MACE-OFF23 or model_path=")

    def _evaluator(self) -> EnergyFunction:
        if self._energy_fn is None:
            self._energy_fn = self._load_mace()
        return self._energy_fn

    def prepare(self) -> Preparation:
        """Download MACE-OFF23 once, through MACE's own loader on the CPU (no GPU is touched, and
        nothing is kept: workers load their own copy from MACE's local cache)."""
        if self._energy_fn is not None:
            return Preparation(True, "an energy function was injected")
        if self.model_path is not None:
            if not self.model_path.is_file():
                raise BackendUnavailable(f"MACE weights file {self.model_path} does not exist")
            return Preparation(True, f"local weights {self.model_path}")
        self._load_mace(device="cpu")
        return Preparation(True, f"MACE-OFF23 {self.model} is downloaded and loads")

    def _load_mace(self, device: str | None = None) -> EnergyFunction:
        _require_mace()
        import torch
        from mace.calculators import mace_off

        device = device or self.device or ("cuda" if torch.cuda.is_available() else "cpu")
        spec = str(self.model_path) if self.model_path else self.model
        try:
            calculator = mace_off(model=spec, device=device, default_dtype=self.dtype)
        except Exception as exc:  # download failures, missing/corrupt weight file
            raise BackendUnavailable(
                f"could not load MACE model {spec!r}: {exc}. Without Internet pass model_path= "
                f"to a weights file (e.g. from an attached Kaggle Dataset)."
            ) from exc
        return ase_energy_function(calculator, relax_steps=self.relax_steps, fmax=self.fmax)

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        mol = prepare_molecule(molecule)
        if self.model_path is None:
            _check_mace_off_domain(mol)
        ensemble = generate_ensemble(mol, self.conformers)

        energy_fn = self._evaluator()
        symbols = ensemble.symbols
        try:
            energies = np.array(
                [energy_fn(symbols, ensemble.positions(cid)) for cid in ensemble.conf_ids]
            )
        except KeyError as exc:  # the model's species table does not know an element
            raise BackendError(f"the MACE model does not cover element {exc}") from exc
        energies = (energies - energies.min()) * EV_TO_KCAL_PER_MOL
        # conf_ids are in ascending MMFF energy, so index 0 is MMFF's favourite
        return {
            "mace_n_conformers": float(ensemble.n_conformers),
            "mace_strain_median_kcal": float(np.median(energies)),
            "mace_strain_max_kcal": float(energies.max()),
            "mace_mmff_gap_kcal": float(energies[0]),
        }


def ase_energy_function(
    calculator: Any, *, relax_steps: int = 0, fmax: float = 0.05
) -> EnergyFunction:
    """Wrap any ASE calculator as an ``EnergyFunction`` (energy in eV, optional LBFGS relaxation).

    This is the whole ASE-facing part of the backend; MACE only supplies the calculator.
    """
    from ase import Atoms
    from ase.optimize import LBFGS

    def energy(symbols: Sequence[str], positions: np.ndarray) -> float:
        atoms = Atoms(symbols=list(symbols), positions=np.array(positions, dtype=float))
        atoms.calc = calculator
        if relax_steps:
            LBFGS(atoms, logfile=None).run(fmax=fmax, steps=relax_steps)
        return float(atoms.get_potential_energy())

    return energy


def _require_mace() -> None:
    missing = [m for m in ("torch", "mace", "ase") if importlib.util.find_spec(m) is None]
    if missing:
        raise BackendUnavailable(
            f"the MACE backend needs {', '.join(missing)}: `pip install mace-torch` "
            f"(torch is preinstalled on Kaggle GPU images)"
        )


def _check_mace_off_domain(mol) -> None:
    """MACE-OFF23 covers neutral molecules of ten elements; anything else is out of domain."""
    elements = {atom.GetSymbol() for atom in mol.GetAtoms()}
    unsupported = sorted(elements - MACE_OFF_ELEMENTS)
    if unsupported:
        raise BackendError(f"MACE-OFF23 does not cover element(s) {unsupported}")
    if sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) != 0:
        raise BackendError("MACE-OFF23 was trained on neutral molecules; net charge is not 0")
