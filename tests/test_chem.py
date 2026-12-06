import pytest
from rdkit import Chem

from molcompat.chem import standardize as std
from molcompat.chem.alerts import AlertScreen
from molcompat.chem.descriptors import physchem_features
from molcompat.chem.scaffold import murcko_scaffold
from molcompat.chem.similarity import MetaboliteReference
from molcompat.chem.standardize import StandardizeConfig, standardize

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
DIAZEPAM = "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21"
GLUCOSE = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"
CHOLESTEROL = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"
RHODANINE_ENE = "S=C1SC(=Cc2ccccc2)C(=O)N1"  # PAINS ene_rhod_A


# --- standardize ---------------------------------------------------------------------------


def test_standardize_strips_salts_and_neutralizes():
    assert standardize("CC(=O)Oc1ccccc1C(=O)[O-].[Na+]").smiles == ASPIRIN
    assert standardize("CCC[NH3+].[Cl-]").smiles == "CCCN"
    assert standardize("[O-][N+](=O)c1ccccc1").smiles == "O=[N+]([O-])c1ccccc1"  # nitro stays
    assert standardize("C[N+](C)(C)C").smiles == "C[N+](C)(C)C"  # quaternary N stays


@pytest.mark.parametrize(
    "smiles, reason",
    [
        ("", std.EMPTY),
        ("   ", std.EMPTY),
        (None, std.EMPTY),
        ("not_a_smiles", std.INVALID),
        ("C1CC", std.INVALID),
        ("*C(=O)O", std.DUMMY_ATOMS),
        ("[Na+].[Cl-]", std.NO_CARBON),
        ("C", std.TOO_SMALL),
        ("C" * 151, std.TOO_LARGE),
    ],
)
def test_standardize_rejects_with_reason(smiles, reason):
    result = standardize(smiles)
    assert not result.ok and result.smiles is None and result.mol is None
    assert result.reason == reason


def test_standardize_config_options():
    assert standardize("*C(=O)O", StandardizeConfig(allow_dummy_atoms=True)).ok
    assert standardize("C", StandardizeConfig(min_heavy_atoms=1)).ok
    keep = standardize("CCO.CCN", StandardizeConfig(keep_largest_fragment=False))
    assert "." in keep.smiles


def test_standardize_is_idempotent_and_order_independent():
    for smi in [ASPIRIN, DIAZEPAM, GLUCOSE, CHOLESTEROL, "OC(=O)C.[Na+]", "c1ccccc1O"]:
        once = standardize(smi).smiles
        assert standardize(once).smiles == once
    assert standardize("OCC").smiles == standardize("C(O)C").smiles == "CCO"


# --- scaffold ------------------------------------------------------------------------------


def test_murcko_scaffold():
    assert murcko_scaffold(ASPIRIN) == "c1ccccc1"
    assert murcko_scaffold("CCO") == ""  # acyclic
    assert murcko_scaffold("C[C@H](N)c1ccccc1") == murcko_scaffold("C[C@@H](N)c1ccccc1")
    with pytest.raises(ValueError):
        murcko_scaffold("not_a_smiles")


# --- descriptors ---------------------------------------------------------------------------


def features(smiles):
    return physchem_features(Chem.MolFromSmiles(smiles))


def test_physchem_matches_known_values():
    a = features(ASPIRIN)
    assert a["mw"] == pytest.approx(180.16, abs=0.01)
    assert a["tpsa"] == pytest.approx(63.6, abs=0.1)
    assert (a["hbd"], a["hba"], a["heavy_atoms"], a["stereocenters"]) == (1, 3, 13, 0)
    assert a["fsp3"] == pytest.approx(1 / 9)
    assert a["qed"] == pytest.approx(0.55, abs=0.01)
    assert a["lipinski_violations"] == 0

    chol = features(CHOLESTEROL)
    assert chol["fsp3"] == pytest.approx(25 / 27)
    assert chol["stereocenters"] == 8
    assert chol["lipinski_violations"] == 1  # Crippen logP > 5
    assert features("c1ccccc1")["fsp3"] == 0.0


def test_cns_mpo4_separates_cns_drug_from_polar_sugar():
    diazepam, glucose = features(DIAZEPAM), features(GLUCOSE)
    assert diazepam["cns_mpo4"] > 3.5
    assert diazepam["cns_mpo4"] - glucose["cns_mpo4"] > 1.0
    # glucose is small and hydrophilic, so it loses points only on HBD (5) and TPSA (110)
    assert diazepam["cns_mpo_hbd"] == 1.0 and glucose["cns_mpo_hbd"] == 0.0
    assert glucose["cns_mpo_tpsa"] < 0.5 < diazepam["cns_mpo_tpsa"]
    parts = ("clogp", "mw", "tpsa", "hbd")
    assert diazepam["cns_mpo4"] == pytest.approx(sum(diazepam[f"cns_mpo_{p}"] for p in parts))


def test_feature_names_are_stable_and_finite():
    assert set(features(ASPIRIN)) == set(features(GLUCOSE))
    assert all(v == v and abs(v) < 1e9 for v in features(CHOLESTEROL).values())


# --- alerts --------------------------------------------------------------------------------


def test_alert_counts_and_veto_reasons():
    screen = AlertScreen()
    clean = screen.screen(Chem.MolFromSmiles(DIAZEPAM))
    assert clean.counts == {"PAINS": 0, "BRENK": 0, "NIH": 0}
    assert screen.veto_reasons(clean) == ()

    bad = screen.screen(Chem.MolFromSmiles(RHODANINE_ENE))
    assert bad.counts["PAINS"] == 1 and bad.counts["NIH"] >= 1
    assert screen.veto_reasons(bad) == ("PAINS:ene_rhod_A(235)",)


def test_veto_catalogs_are_configurable():
    aspirin = Chem.MolFromSmiles(ASPIRIN)  # Brenk flags the phenol ester, PAINS does not
    assert AlertScreen().veto_reasons(AlertScreen().screen(aspirin)) == ()
    strict = AlertScreen(veto_catalogs=("PAINS", "BRENK"))
    assert strict.veto_reasons(strict.screen(aspirin)) == ("BRENK:phenol_ester",)
    with pytest.raises(ValueError, match="unknown catalogs"):
        AlertScreen(veto_catalogs=("TOXIC",))


# --- metabolite reference ------------------------------------------------------------------

METABOLITES = ["NCC(=O)O", "CC(N)C(=O)O", GLUCOSE, "CC(=O)O"]  # glycine, alanine, glucose, acetate


def test_metabolite_similarity_and_leakage_control():
    ref = MetaboliteReference(METABOLITES)
    alanine = Chem.MolFromSmiles("CC(N)C(=O)O")
    assert len(ref) == 4
    assert ref.features(alanine)["metabolite_max_sim"] == 1.0
    leak_free = ref.features(alanine, exclude_identical=True)
    assert 0.0 < leak_free["metabolite_max_sim"] < 1.0
    drug = ref.features(Chem.MolFromSmiles(DIAZEPAM))
    assert drug["metabolite_max_sim"] < leak_free["metabolite_max_sim"]
    assert drug["metabolite_top5_mean_sim"] <= drug["metabolite_max_sim"]


def test_metabolite_reference_skips_bad_rows_and_rejects_empty():
    ref = MetaboliteReference(["not_a_smiles", "NCC(=O)O", "*C(=O)O", "[Na+].[Cl-]"])
    assert len(ref) == 1 and ref.n_skipped == 3
    with pytest.raises(ValueError, match="empty"):
        MetaboliteReference(["not_a_smiles"])
    with pytest.raises(ValueError):
        MetaboliteReference(METABOLITES, top_k=0)
