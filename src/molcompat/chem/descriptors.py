"""Physicochemical, CNS and drug-likeness descriptors for a standardized RDKit molecule."""

from molcompat._optional import RDKIT_HINT
from molcompat.chem.cns import cns_mpo_terms

try:
    from rdkit import Chem
    from rdkit.Chem import QED, Crippen, Descriptors, rdMolDescriptors
except ImportError as exc:
    raise ImportError(RDKIT_HINT) from exc


def physchem_features(mol: "Chem.Mol") -> dict[str, float]:
    """Stable, finite descriptor dict. ``clogp`` is RDKit's Crippen logP (not BioByte ClogP)."""
    mw = Descriptors.MolWt(mol)
    clogp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    heavy = mol.GetNumHeavyAtoms()
    stereo = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)

    features = {
        "mw": mw,
        "clogp": clogp,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "heavy_atoms": heavy,
        "formal_charge": Chem.GetFormalCharge(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "stereocenters": len(stereo),
        # Lipinski rule of five: number of violated criteria.
        "lipinski_violations": (mw > 500) + (clogp > 5) + (hbd > 5) + (hba > 10),
        "qed": QED.qed(mol),
    }

    # CNS MPO baseline restricted to the four RDKit-computable terms (see chem.cns): 0-4.
    terms = cns_mpo_terms(clogp=clogp, mw=mw, tpsa=tpsa, hbd=hbd)
    features.update({f"cns_mpo_{name}": value for name, value in terms.items()})
    features["cns_mpo4"] = sum(terms.values())
    return {name: float(value) for name, value in features.items()}
