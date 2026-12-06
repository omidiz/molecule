"""3D conformer ensembles with RDKit (ETKDGv3 embedding, MMFF minimization, RMSD pruning).

Shared by every physics backend that needs geometries (the RDKit baseline and the MACE backend),
so both see the same, reproducible conformers for the same ``ConformerConfig``.

Requires RDKit (imported when ``generate_ensemble`` runs).
"""

import time
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from molcompat.backends.base import BackendError

if TYPE_CHECKING:
    from rdkit import Chem

#: Above this many unspecified stereo elements a stereoisomer is not picked automatically.
MAX_UNSPECIFIED_STEREO = 6
#: How many candidate stereoisomers (in sorted order) are tried before giving up on embedding.
MAX_STEREO_CANDIDATES = 8
#: Embedding attempts allowed when probing whether a stereoisomer is geometrically possible. A
#: deterministic work bound (not wall-clock): an impossible isomer, e.g. the wrong configuration at
#: a cage bridgehead, otherwise makes ETKDG grind for minutes (quinine took 7 minutes).
PROBE_ITERATIONS = 50

#: Bump whenever the conformers (hence the features) this module produces change for the same
#: ``ConformerConfig``; it is part of the cache fingerprint, so older cache entries are not reused.
CONFORMER_ALGORITHM = 1

UnspecifiedStereo = Literal["pin", "error"]

_MIRROR = np.array([-1.0, 1.0, 1.0])


@dataclass(frozen=True)
class ConformerConfig:
    """Settings of the conformer search. All but ``n_threads`` / ``timeout_s`` change the numbers.

    The defaults are working values for a baseline, not tuned or validated choices.

    Attributes:
        n_confs: conformers requested from ETKDGv3.
        seed: RDKit random seed (same seed + same RDKit version = same conformers).
        prune_rms: heavy-atom RMSD (Å) below which two conformers count as the same; used both
            when embedding and again after minimization, when minima collapse onto each other.
        max_iters: MMFF minimization iterations per conformer (unconverged ones are dropped).
        mmff_variant: ``"MMFF94"`` or ``"MMFF94s"``.
        unspecified_stereo: how to treat stereocenters / double bonds the SMILES leaves open.
            ``"pin"`` (default) deterministically picks ONE stereoisomer so the ensemble does not
            mix diastereomers (which would show up as bogus conformer "strain"); ``"error"``
            rejects such molecules. Either way the count is reported as a feature.
        timeout_s: wall-clock budget for one embedding call; exceeding it is a ``BackendError``
            (partial results are never used). Machine-dependent, so not part of the fingerprint:
            raise it and use ``--retry-failed`` for very large molecules.
        n_threads: RDKit threads (speed only; not part of the fingerprint).
    """

    n_confs: int = 30
    seed: int = 42
    prune_rms: float = 0.5
    max_iters: int = 2000
    mmff_variant: Literal["MMFF94", "MMFF94s"] = "MMFF94"
    unspecified_stereo: UnspecifiedStereo = "pin"
    timeout_s: int = 120
    n_threads: int = 1

    def __post_init__(self) -> None:
        if self.n_confs < 1 or self.max_iters < 1 or self.timeout_s < 1 or self.n_threads < 0:
            raise ValueError("n_confs, max_iters, timeout_s must be >= 1 and n_threads >= 0")
        if self.prune_rms < 0:
            raise ValueError("prune_rms must be >= 0")
        if self.mmff_variant not in ("MMFF94", "MMFF94s"):
            raise ValueError(f"mmff_variant must be MMFF94 or MMFF94s, got {self.mmff_variant!r}")
        if self.unspecified_stereo not in ("pin", "error"):
            raise ValueError("unspecified_stereo must be 'pin' or 'error'")

    def as_config(self) -> dict[str, Any]:
        """The fingerprint-relevant settings (not ``n_threads`` / ``timeout_s``)."""
        return {
            "algorithm": CONFORMER_ALGORITHM,
            "n_confs": self.n_confs,
            "seed": self.seed,
            "prune_rms": self.prune_rms,
            "max_iters": self.max_iters,
            "mmff_variant": self.mmff_variant,
            "unspecified_stereo": self.unspecified_stereo,
        }


@dataclass
class Ensemble:
    """Unique, converged, MMFF-minimized conformers of one molecule, lowest energy first.

    ``mol`` carries explicit hydrogens and all embedded conformers; use ``conf_ids`` (ascending
    energy, aligned with ``energies``) to pick the kept ones.
    """

    mol: "Chem.Mol"
    conf_ids: list[int]
    energies: np.ndarray  # MMFF energies in kcal/mol
    n_requested: int
    n_embedded: int
    n_converged: int
    n_unspecified_stereo: int

    @property
    def n_conformers(self) -> int:
        return len(self.conf_ids)

    @property
    def strain(self) -> np.ndarray:
        """Energy of each kept conformer above the lowest one (kcal/mol, first entry 0)."""
        return self.energies - self.energies[0]

    @property
    def converged_fraction(self) -> float:
        return self.n_converged / self.n_embedded if self.n_embedded else 0.0

    def positions(self, conf_id: int) -> np.ndarray:
        """Cartesian coordinates (Å) of one conformer, shape ``(n_atoms, 3)``."""
        return np.asarray(self.mol.GetConformer(conf_id).GetPositions(), dtype=float)

    @property
    def symbols(self) -> list[str]:
        return [atom.GetSymbol() for atom in self.mol.GetAtoms()]


def count_unspecified_stereo(mol: "Chem.Mol") -> int:
    """Number of stereocenters / stereo double bonds the structure leaves unspecified."""
    from rdkit import Chem

    return sum(
        1 for s in Chem.FindPotentialStereo(mol) if s.specified == Chem.StereoSpecified.Unspecified
    )


def _stereoisomers(mol: "Chem.Mol") -> list["Chem.Mol"]:
    """All stereoisomers of ``mol`` (specified elements kept), sorted by canonical SMILES.

    Sorting makes the choice independent of the RDKit enumeration order, which differs between
    versions and APIs.
    """
    from rdkit import Chem

    try:
        from rdkit.Chem import rdEnumerateStereoisomers as enumerate_mod

        options = enumerate_mod.StereoEnumerationOptions(
            onlyUnassigned=True, unique=True, maxIsomers=0, tryEmbedding=False
        )
        isomers = list(enumerate_mod.StereoisomerEnumerator(mol, options))
    except (ImportError, AttributeError):  # older RDKit: the pre-2025 module
        from rdkit.Chem.EnumerateStereoisomers import (
            EnumerateStereoisomers,
            StereoEnumerationOptions,
        )

        options = StereoEnumerationOptions(
            onlyUnassigned=True, unique=True, maxIsomers=0, tryEmbedding=False
        )
        isomers = list(EnumerateStereoisomers(mol, options=options))
    return sorted(isomers, key=Chem.MolToSmiles)


def _embed_params(cfg: ConformerConfig, *, random_coords: bool = False) -> Any:
    from rdkit.Chem import AllChem

    params = AllChem.ETKDGv3()
    params.randomSeed = cfg.seed
    params.pruneRmsThresh = cfg.prune_rms
    params.numThreads = cfg.n_threads
    params.timeout = cfg.timeout_s
    params.useRandomCoords = random_coords
    return params


def _can_embed(mol_h: "Chem.Mol", cfg: ConformerConfig) -> bool:
    """Cheap, deterministic feasibility check: one conformer within ``PROBE_ITERATIONS`` tries."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    for random_coords in (False, True):
        params = _embed_params(cfg, random_coords=random_coords)
        params.maxIterations = PROBE_ITERATIONS
        params.numThreads = 1
        if len(AllChem.EmbedMultipleConfs(Chem.Mol(mol_h), 1, params)):  # copy: leave mol_h clean
            return True
    return False


def _embed(mol_h: "Chem.Mol", cfg: ConformerConfig) -> list[int]:
    from rdkit.Chem import AllChem

    for random_coords in (False, True):  # RDKit's recommended fallback for awkward macrocycles
        started = time.monotonic()
        conf_ids = list(
            AllChem.EmbedMultipleConfs(
                mol_h, cfg.n_confs, _embed_params(cfg, random_coords=random_coords)
            )
        )
        if time.monotonic() - started >= cfg.timeout_s:
            raise BackendError(f"conformer embedding exceeded the {cfg.timeout_s}s budget")
        if conf_ids:
            return conf_ids
    return []


def _aligned_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """RMSD of two ``(n, 3)`` coordinate sets after the best PROPER rotation (Kabsch).

    Reflections are not allowed, so a shape and its mirror image only match if the shape is
    itself mirror-symmetric. Atoms are matched by index (no symmetry permutations), like RDKit's
    ``GetConformerRMS``.
    """
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, s, vt = np.linalg.svd(a.T @ b)
    sign = 1.0 if np.linalg.det(u @ vt) >= 0 else -1.0
    squared = (a**2).sum() + (b**2).sum() - 2.0 * (s[0] + s[1] + sign * s[2])
    return float(np.sqrt(max(squared, 0.0) / len(a)))


def _reflection_is_same_molecule(mol: "Chem.Mol") -> bool:
    """True if the mirror image of every conformer is a conformer of the same molecule.

    That holds when there is no atom or axis stereo element, specified or not (a pinned
    stereoisomer would otherwise make it chiral). Double-bond E/Z is unchanged by reflection.
    Only then are mirror-image conformers one physical state; for a chiral molecule the mirror
    image is its enantiomer, a different compound, and must not be merged.
    """
    from rdkit import Chem

    return all(
        element.type == Chem.StereoType.Bond_Double for element in Chem.FindPotentialStereo(mol)
    )


def generate_ensemble(mol: "Chem.Mol", config: ConformerConfig | None = None) -> Ensemble:
    """Embed, MMFF-minimize and de-duplicate conformers of a standardized molecule.

    ``mol`` has no explicit hydrogens (as ``molcompat.chem.standardize`` returns it). Raises
    ``BackendError`` if MMFF has no parameters for it, if it cannot be embedded, or per the
    ``unspecified_stereo`` policy.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    cfg = config or ConformerConfig()
    n_unspecified = count_unspecified_stereo(mol)

    if n_unspecified and cfg.unspecified_stereo == "error":
        raise BackendError(f"{n_unspecified} unspecified stereo element(s); stereo is required")
    if n_unspecified > MAX_UNSPECIFIED_STEREO:
        raise BackendError(
            f"{n_unspecified} unspecified stereo elements (> {MAX_UNSPECIFIED_STEREO}): "
            "specify the stereochemistry"
        )
    candidates = _stereoisomers(mol)[:MAX_STEREO_CANDIDATES] if n_unspecified else [mol]

    mol_h = None
    for candidate in candidates:
        mol_h = Chem.AddHs(candidate)
        if AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant=cfg.mmff_variant) is None:
            raise BackendError(f"{cfg.mmff_variant} has no parameters for this molecule")
        # Several candidates: take the first stereoisomer that can exist in 3D (sorted order keeps
        # the choice reproducible). A single candidate goes straight to the full embedding.
        if len(candidates) == 1 or _can_embed(mol_h, cfg):
            break
    else:
        raise BackendError("none of the possible stereoisomers could be embedded in 3D")
    assert mol_h is not None
    conf_ids = _embed(mol_h, cfg)
    if not conf_ids:
        raise BackendError("could not generate a 3D conformer (ETKDGv3 embedding failed)")

    results = AllChem.MMFFOptimizeMoleculeConfs(
        mol_h, numThreads=cfg.n_threads, maxIters=cfg.max_iters, mmffVariant=cfg.mmff_variant
    )
    converged = [
        (cid, energy) for cid, (flag, energy) in zip(conf_ids, results, strict=True) if flag == 0
    ]
    if not converged:
        raise BackendError(f"no conformer converged within {cfg.max_iters} MMFF iterations")
    converged.sort(key=lambda item: item[1])

    # After minimization different starting points often reach the same minimum: keep one each
    # (lowest energy first, so the representative of a basin is its best member). For a molecule
    # that is its own mirror image, a conformer and its reflection are one state, but no rotation
    # superposes them, so the reflection is compared as well.
    heavy_atoms = [atom.GetIdx() for atom in mol_h.GetAtoms() if atom.GetAtomicNum() > 1]
    mirrored = _reflection_is_same_molecule(mol)
    kept: list[tuple[int, float]] = []
    kept_xyz: list[np.ndarray] = []
    for cid, energy in converged:
        xyz = np.asarray(mol_h.GetConformer(cid).GetPositions(), dtype=float)[heavy_atoms]
        if any(
            _aligned_rmsd(xyz, other) < cfg.prune_rms
            or (mirrored and _aligned_rmsd(xyz * _MIRROR, other) < cfg.prune_rms)
            for other in kept_xyz
        ):
            continue
        kept.append((cid, energy))
        kept_xyz.append(xyz)

    return Ensemble(
        mol=mol_h,
        conf_ids=[cid for cid, _ in kept],
        energies=np.array([energy for _, energy in kept], dtype=float),
        n_requested=cfg.n_confs,
        n_embedded=len(conf_ids),
        n_converged=len(converged),
        n_unspecified_stereo=n_unspecified,
    )
