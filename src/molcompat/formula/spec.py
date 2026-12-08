"""What to fit: which features enter the formula, with which desirability shape.

A ``FormulaSpec`` fixes the STRUCTURE (features, shape, direction); ``FormulaFitter`` learns every
number (centres, widths, slopes, feature weights, layer weights, gate penalty).

The built-in table ``DEFAULT_SHAPES`` is a set of MODELLING HYPOTHESES, not validated science:

* ``sigmoid`` + ``up``/``down`` only where the direction is part of the feature's definition
  (QED and CNS MPO are "higher = more drug-like" by construction, alert counts and conformer
  strain "lower = better", Boltz-2 ``affinity_probability_binary`` / confidence scores "higher =
  more likely"; Boltz-2 ``affinity_pred_value`` is a log10 IC50-like value, lower = tighter).
* ``gaussian`` for physicochemical descriptors where a Goldilocks window is the usual
  expectation; it can still become effectively monotone if the data say so (centre outside
  the observed range).
* ``sigmoid`` + ``free`` where the sign is not obvious (ESM-2 summaries, metabolite similarity):
  the fit learns it.

Review them for your question; edit a spec as JSON (``FormulaSpec.to_dict`` / ``from_dict``) or in
Python. Features that no entry matches are reported, never silently modelled.
"""

import fnmatch
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, Literal

from molcompat.formula.desirability import Desirability, desirability_from_dict

Shape = Literal["sigmoid", "gaussian"]
Direction = Literal["up", "down", "free"]
GateFit = Literal["off", "soft"]


@dataclass(frozen=True)
class FeatureSpec:
    """One feature of the formula.

    ``direction`` applies to sigmoids: ``"up"`` / ``"down"`` constrain the sign of the slope,
    ``"free"`` lets the fit choose it. ``fixed`` pins a hand-written desirability (it is not
    fitted; the feature's weight still is).
    """

    layer: str
    feature: str
    shape: Shape = "gaussian"
    direction: Direction = "free"
    fixed: Desirability | None = None

    def __post_init__(self) -> None:
        if self.shape not in ("sigmoid", "gaussian"):
            raise ValueError(f"shape must be 'sigmoid' or 'gaussian', got {self.shape!r}")
        if self.direction not in ("up", "down", "free"):
            raise ValueError(f"direction must be 'up', 'down' or 'free', got {self.direction!r}")
        if self.fixed is not None and self.fixed.shape != self.shape:
            raise ValueError(f"fixed desirability is a {self.fixed.shape}, spec says {self.shape}")

    @property
    def key(self) -> str:
        return f"{self.layer}.{self.feature}"

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "layer": self.layer,
            "feature": self.feature,
            "shape": self.shape,
            "direction": self.direction,
        }
        if self.fixed is not None:
            out["fixed"] = self.fixed.to_dict()
        return out

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "FeatureSpec":
        extra = set(data) - {"layer", "feature", "shape", "direction", "fixed"}
        if extra:
            raise ValueError(f"unknown feature-spec keys {sorted(extra)}")
        fixed = data.get("fixed")
        return cls(
            layer=data["layer"],
            feature=data["feature"],
            shape=data.get("shape", "gaussian"),
            direction=data.get("direction", "free"),
            fixed=None if fixed is None else desirability_from_dict(fixed),
        )


@dataclass(frozen=True)
class FormulaSpec:
    """Features to model plus how to treat the veto gate while fitting (``"soft"``: learn the
    penalty; ``"off"``: no gate)."""

    features: tuple[FeatureSpec, ...]
    gate: GateFit = "soft"

    def __post_init__(self) -> None:
        object.__setattr__(self, "features", tuple(self.features))
        if not self.features:
            raise ValueError("a spec needs at least one feature")
        keys = [f.key for f in self.features]
        if len(set(keys)) != len(keys):
            raise ValueError(
                f"a feature is listed twice: {sorted({k for k in keys if keys.count(k) > 1})}"
            )
        if self.gate not in ("off", "soft"):
            raise ValueError("gate must be 'off' or 'soft' (a hard gate has nothing to fit)")

    @property
    def layers(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(f.layer for f in self.features))

    def with_free_directions(self) -> "FormulaSpec":
        """A copy in which every fitted sigmoid may take either sign (``direction="free"``).

        ``up``/``down`` encode a prior ("lower strain is better"); this variant lets the data
        overrule it, so a benchmark can ask whether the prior helped. Gaussians (no direction)
        and hand-fixed desirabilities are unchanged.
        """
        return FormulaSpec(
            tuple(
                f
                if f.fixed is not None or f.shape != "sigmoid" or f.direction == "free"
                else replace(f, direction="free")
                for f in self.features
            ),
            self.gate,
        )

    def restrict(self, keys: Iterable[str]) -> "FormulaSpec":
        """The spec limited to the given flat feature keys."""
        wanted = set(keys)
        return FormulaSpec(tuple(f for f in self.features if f.key in wanted), self.gate)

    def to_dict(self) -> dict[str, Any]:
        return {"gate": self.gate, "features": [f.to_dict() for f in self.features]}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "FormulaSpec":
        return cls(
            tuple(FeatureSpec.from_dict(f) for f in data["features"]), data.get("gate", "soft")
        )


# key pattern (fnmatch on "<layer>.<feature>") -> (shape, direction). First match wins.
DEFAULT_SHAPES: tuple[tuple[str, Shape, Direction], ...] = (
    # --- chemistry: definitional directions, then Goldilocks descriptors ---
    ("chemistry.qed", "sigmoid", "up"),
    ("chemistry.cns_mpo4", "sigmoid", "up"),
    ("chemistry.lipinski_violations", "sigmoid", "down"),
    ("chemistry.n_alerts_*", "sigmoid", "down"),
    ("chemistry.mw", "gaussian", "free"),
    ("chemistry.clogp", "gaussian", "free"),
    ("chemistry.tpsa", "gaussian", "free"),
    ("chemistry.hbd", "gaussian", "free"),
    ("chemistry.hba", "gaussian", "free"),
    ("chemistry.rotatable_bonds", "gaussian", "free"),
    ("chemistry.fsp3", "gaussian", "free"),
    ("chemistry.aromatic_rings", "gaussian", "free"),
    ("chemistry.rings", "gaussian", "free"),
    ("chemistry.stereocenters", "gaussian", "free"),
    ("chemistry.formal_charge", "gaussian", "free"),
    ("chemistry.metabolite_*", "sigmoid", "free"),
    # --- physics: strain is "lower = better" by definition ---
    ("physics.rdkit_strain_median_kcal", "sigmoid", "down"),
    ("physics.rdkit_strain_max_kcal", "sigmoid", "down"),
    ("physics.rdkit_strain_n_conformers", "gaussian", "free"),
    ("physics.rdkit_strain_rgyr_angstrom", "gaussian", "free"),
    ("physics.rdkit_strain_npr1", "gaussian", "free"),
    ("physics.rdkit_strain_npr2", "gaussian", "free"),
    ("physics.rdkit_strain_pbf_angstrom", "gaussian", "free"),
    ("physics.mace_strain_median_kcal", "sigmoid", "down"),
    ("physics.mace_strain_max_kcal", "sigmoid", "down"),
    ("physics.mace_mmff_gap_kcal", "sigmoid", "down"),
    # --- biology ---
    ("biology.boltz2_affinity_probability_binary", "sigmoid", "up"),
    ("biology.boltz2_affinity_pred_value", "sigmoid", "down"),
    ("biology.boltz2_confidence_score", "sigmoid", "up"),
    ("biology.boltz2_iptm", "sigmoid", "up"),
    ("biology.boltz2_ligand_iptm", "sigmoid", "up"),
    ("biology.boltz2_complex_iplddt", "sigmoid", "up"),
    ("biology.esm2_pocket_*_mean", "sigmoid", "free"),
    ("biology.esm2_wt_logprob_mean", "sigmoid", "free"),
    ("biology.esm2_entropy_mean", "sigmoid", "free"),
)


def default_spec(
    feature_keys: Sequence[str], gate: GateFit = "soft"
) -> tuple[FormulaSpec, list[str]]:
    """Spec for the given flat feature keys using ``DEFAULT_SHAPES``.

    Returns ``(spec, unmatched)``: keys with no entry are left out and listed, so nothing is
    modelled by accident (add them with an explicit ``FeatureSpec``).
    """
    features: list[FeatureSpec] = []
    unmatched: list[str] = []
    for key in feature_keys:
        for pattern, shape, direction in DEFAULT_SHAPES:
            if fnmatch.fnmatchcase(key, pattern):
                layer, feature = key.split(".", 1)
                features.append(FeatureSpec(layer, feature, shape, direction))
                break
        else:
            unmatched.append(key)
    if not features:
        raise ValueError(f"no default shape matches any of {list(feature_keys)[:5]}")
    return FormulaSpec(tuple(features), gate), unmatched
