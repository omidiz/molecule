import math

import pytest

from molcompat import Molecule
from molcompat.backends import BackendError
from molcompat.backends.physics import ConformerConfig, RDKitStrainBackend

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


@pytest.fixture(scope="module")
def backend():
    return RDKitStrainBackend()


def test_features_match_the_declared_names_and_are_finite(backend):
    features = backend.compute(Molecule(ASPIRIN), None)
    assert list(features) == list(backend.feature_names)
    assert all(math.isfinite(v) for v in features.values())
    assert all(name.startswith("rdkit_strain_") for name in features)
    backend.check_names()


def test_rigid_molecule_has_no_strain_and_a_flexible_one_does(backend):
    rigid = backend.compute(Molecule("c1ccccc1"), None)
    flexible = backend.compute(Molecule("CCCCCCCC"), None)
    assert rigid["rdkit_strain_n_conformers"] == 1
    assert rigid["rdkit_strain_median_kcal"] == rigid["rdkit_strain_max_kcal"] == 0
    assert flexible["rdkit_strain_n_conformers"] > 5
    assert 0 < flexible["rdkit_strain_median_kcal"] <= flexible["rdkit_strain_max_kcal"]


def test_shape_features_have_physical_values(backend):
    benzene = backend.compute(Molecule("c1ccccc1"), None)
    assert benzene["rdkit_strain_npr1"] == pytest.approx(0.5, abs=1e-3)  # symmetric top
    assert benzene["rdkit_strain_npr2"] == pytest.approx(0.5, abs=1e-3)
    assert benzene["rdkit_strain_pbf_angstrom"] == pytest.approx(0, abs=1e-3)  # planar
    assert benzene["rdkit_strain_rgyr_angstrom"] == pytest.approx(1.5, abs=0.1)
    rod = backend.compute(Molecule("C#CC#C"), None)  # linear: one moment of inertia ~ 0
    assert rod["rdkit_strain_npr1"] == pytest.approx(0, abs=1e-6)
    assert rod["rdkit_strain_npr2"] == pytest.approx(1, abs=1e-6)


def test_deterministic_for_a_fixed_config(backend):
    again = RDKitStrainBackend()
    assert backend.compute(Molecule(ASPIRIN), None) == again.compute(Molecule(ASPIRIN), None)


@pytest.mark.parametrize(
    "spellings",
    [
        ("CC(=O)O", "OC(C)=O", "C(C)(=O)O"),
        ("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1OC(C)=O", "c1ccc(C(=O)O)c(OC(C)=O)c1"),
        ("CCCCCCOC", "COCCCCCC", "C(OC)CCCCC"),
        ("C[C@H](N)C(=O)O", "OC(=O)[C@@H](N)C", "N[C@@H](C)C(=O)O"),
    ],
)
def test_features_depend_on_the_cache_key_not_on_how_the_smiles_was_written(spellings):
    """Regression: ETKDG consumes random numbers in atom order, so the same seed gave ~1e-6
    different geometry for differently written SMILES of one molecule, and the cache (keyed by
    canonical SMILES) silently kept whichever spelling arrived first."""
    from molcompat.backends.keys import molecule_key

    backend = RDKitStrainBackend(n_confs=5)
    assert len({molecule_key(Molecule(smiles)) for smiles in spellings}) == 1  # same key
    results = [dict(backend.compute(Molecule(smiles), None)) for smiles in spellings]
    assert all(r == results[0] for r in results[1:])  # exactly equal, not approximately


def test_salt_and_charge_forms_give_the_parent_features(backend):
    parent = backend.compute(Molecule("CC(=O)[O-]"), None)  # acetate -> acetic acid
    assert parent == backend.compute(Molecule("CC(=O)O"), None)
    salt = backend.compute(Molecule("CC(=O)[O-].[Na+]"), None)
    assert salt == parent


def test_unspecified_stereo_is_reported(backend):
    assert (
        backend.compute(Molecule("CC(N)C(O)C(C)Cl"), None)["rdkit_strain_n_unspecified_stereo"] == 3
    )
    assert (
        backend.compute(Molecule("C[C@H](N)C(=O)O"), None)["rdkit_strain_n_unspecified_stereo"] == 0
    )


def test_strict_stereo_policy_rejects_open_stereo():
    strict = RDKitStrainBackend(unspecified_stereo="error")
    with pytest.raises(BackendError, match="unspecified stereo"):
        strict.compute(Molecule("CC(N)C(O)C(C)Cl"), None)


@pytest.mark.parametrize(
    "smiles, reason",
    [
        ("not_a_smiles", "invalid_smiles"),
        ("[Na+].[Cl-]", "no_carbon"),
        ("OB(O)c1ccccc1", "no parameters"),
    ],
)
def test_unusable_inputs_are_backend_errors_with_a_reason(backend, smiles, reason):
    with pytest.raises(BackendError, match=reason):
        backend.compute(Molecule(smiles, name="thing"), None)


def test_error_message_names_the_molecule(backend):
    with pytest.raises(BackendError, match="'my_name'"):
        backend.compute(Molecule("not_a_smiles", name="my_name"), None)


def test_missing_molecule_is_an_error(backend):
    with pytest.raises(BackendError):
        backend.compute(None, None)


def test_fingerprint_tracks_conformer_settings_but_not_threads():
    base = RDKitStrainBackend()
    assert base.fingerprint == RDKitStrainBackend(n_threads=4).fingerprint
    assert base.fingerprint == RDKitStrainBackend(ConformerConfig()).fingerprint
    for change in ({"n_confs": 10}, {"seed": 7}, {"prune_rms": 0.2}, {"mmff_variant": "MMFF94s"}):
        assert base.fingerprint != RDKitStrainBackend(**change).fingerprint


def test_config_object_and_overrides_are_exclusive():
    with pytest.raises(ValueError, match="not both"):
        RDKitStrainBackend(ConformerConfig(), n_confs=5)
    with pytest.raises(TypeError):
        RDKitStrainBackend(n_conformers=5)  # misspelled option must not be ignored


def test_metadata():
    backend = RDKitStrainBackend()
    assert (backend.name, backend.layer, backend.scope) == ("rdkit_strain", "physics", "molecule")
    assert backend.availability().ok
    assert "rdkit" in backend.versions
    assert not backend.needs_target


def test_requires_rdkit_with_install_hint(monkeypatch):
    import builtins

    real_import = builtins.__import__

    def no_rdkit(name, *args, **kwargs):
        if name == "rdkit" or name.startswith("rdkit."):
            raise ImportError("no rdkit")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_rdkit)
    with pytest.raises(ImportError, match=r"molcompat\[chem\]"):
        RDKitStrainBackend()
