import sys

import pytest

from molcompat import CompatibilityScorer, Layer, LayerResult, Molecule, Target, feature_table
from molcompat.chem.similarity import MetaboliteReference
from molcompat.layers import ChemistryLayer

ASPIRIN = Molecule("CC(=O)Oc1ccccc1C(=O)O", "aspirin")
DIAZEPAM = Molecule("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "diazepam")
RHODANINE = Molecule("S=C1SC(=Cc2ccccc2)C(=O)N1", "benzylidene-rhodanine")
BASE_FEATURES = {
    "mw", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds", "heavy_atoms", "formal_charge",
    "rings", "aromatic_rings", "fsp3", "stereocenters", "lipinski_violations", "qed",
    "cns_mpo_clogp", "cns_mpo_mw", "cns_mpo_tpsa", "cns_mpo_hbd", "cns_mpo4",
    "n_alerts_pains", "n_alerts_brenk", "n_alerts_nih",
}  # fmt: skip


def test_returns_structured_result_with_stable_features():
    layer = ChemistryLayer()
    assert isinstance(layer, Layer) and layer.name == "chemistry"
    result = layer.score(ASPIRIN)
    assert isinstance(result, LayerResult)
    assert set(result.features) == BASE_FEATURES
    assert result.score == pytest.approx(result.features["qed"])  # no CNS target: QED baseline
    assert not result.veto and result.veto_reasons == ()


def test_cns_target_switches_to_cns_mpo_baseline(brain):
    layer = ChemistryLayer()
    plain = layer.score(DIAZEPAM).score
    cns = layer.score(DIAZEPAM, brain)
    f = cns.features
    assert cns.score == pytest.approx(0.5 * f["qed"] + 0.5 * f["cns_mpo4"] / 4)
    assert cns.score != pytest.approx(plain)
    # a non-CNS target (any protein/tissue without the tag) keeps the plain baseline
    assert layer.score(DIAZEPAM, Target("liver", kind="tissue")).score == pytest.approx(plain)


def test_pains_alert_vetoes_but_still_scores():
    result = ChemistryLayer().score(RHODANINE)
    assert result.veto and result.veto_reasons == ("PAINS:ene_rhod_A(235)",)
    assert 0.0 <= result.score <= 1.0 and result.features["n_alerts_pains"] == 1.0
    assert not ChemistryLayer(veto_catalogs=()).score(RHODANINE).veto
    assert ChemistryLayer(veto_catalogs=("BRENK",)).score(ASPIRIN).veto


def test_candidates_are_standardized():
    salt = Molecule("CC(=O)Oc1ccccc1C(=O)[O-].[Na+]")
    assert ChemistryLayer().score(salt).features == ChemistryLayer().score(ASPIRIN).features


@pytest.mark.parametrize("smiles", ["not_a_smiles", "*C(=O)O", "[Na+].[Cl-]", "C"])
def test_unscorable_candidates_raise_with_reason(smiles):
    with pytest.raises(ValueError, match="cannot score"):
        ChemistryLayer().score(Molecule(smiles, "bad"))


def test_metabolite_features_only_with_reference():
    alanine = Molecule("CC(N)C(=O)O", "alanine")
    ref = MetaboliteReference(["NCC(=O)O", "CC(N)C(=O)O", "CC(=O)O"])
    assert "metabolite_max_sim" not in ChemistryLayer().score(alanine).features

    with_ref = ChemistryLayer(metabolite_reference=ref).score(alanine).features
    assert with_ref["metabolite_max_sim"] == 1.0 and "metabolite_top5_mean_sim" in with_ref

    no_leak = ChemistryLayer(metabolite_reference=ref, exclude_identical_metabolites=True)
    assert no_leak.score(alanine).features["metabolite_max_sim"] < 1.0


def test_plugs_into_scorer_and_feature_table(make_layer, brain):
    scorer = CompatibilityScorer([ChemistryLayer(), make_layer("physics", 0.5, features={"p": 1})])
    results = scorer.score_many([ASPIRIN, DIAZEPAM, RHODANINE], brain)
    assert [r.vetoed for r in results] == [False, False, True]
    assert results[2].veto_reasons == ("chemistry: PAINS:ene_rhod_A(235)",)
    names, matrix = feature_table(results)
    assert matrix.shape == (3, len(BASE_FEATURES) + 1)
    assert "chemistry.cns_mpo4" in names and "physics.p" in names


def test_clear_error_when_rdkit_missing(monkeypatch):
    monkeypatch.setitem(sys.modules, "rdkit", None)  # makes `import rdkit` raise ImportError
    with pytest.raises(ImportError, match=r"molcompat\[chem\]"):
        ChemistryLayer()
