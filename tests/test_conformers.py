import numpy as np
import pytest
from rdkit import Chem

from molcompat.backends import BackendError
from molcompat.backends.physics import ConformerConfig, generate_ensemble
from molcompat.backends.physics import conformers as conformers_module
from molcompat.chem.standardize import standardize

# Three unspecified stereocenters: ETKDG would otherwise mix 8 diastereomers into one ensemble.
AMBIGUOUS = "CC(N)C(O)C(C)Cl"


def mol(smiles: str):
    return standardize(smiles).mol


def stereoisomers_in(ensemble) -> set[str]:
    """Canonical stereo SMILES read back from the 3D geometry of every kept conformer."""
    found = set()
    for conf_id in ensemble.conf_ids:
        copy = Chem.Mol(ensemble.mol)
        copy.RemoveAllConformers()
        copy.AddConformer(Chem.Conformer(ensemble.mol.GetConformer(conf_id)), assignId=True)
        Chem.AssignStereochemistryFrom3D(copy)
        found.add(Chem.MolToSmiles(Chem.RemoveHs(copy)))
    return found


def test_energies_are_sorted_and_strain_starts_at_zero():
    ensemble = generate_ensemble(mol("CCCCCC"))
    assert ensemble.n_conformers > 1
    assert np.all(np.diff(ensemble.energies) >= 0)
    assert ensemble.strain[0] == 0 and np.all(ensemble.strain >= 0)
    assert len(ensemble.energies) == len(ensemble.conf_ids) == ensemble.n_conformers
    assert ensemble.positions(ensemble.conf_ids[0]).shape == (ensemble.mol.GetNumAtoms(), 3)
    assert ensemble.symbols[:6] == ["C"] * 6 and set(ensemble.symbols[6:]) == {"H"}


def test_rigid_molecule_has_a_single_minimum():
    ensemble = generate_ensemble(mol("c1ccccc1"))
    assert ensemble.n_conformers == 1 and ensemble.strain.max() == 0


def test_kept_conformers_are_distinct_after_minimization():
    cfg = ConformerConfig(n_confs=30, prune_rms=0.5)
    ensemble = generate_ensemble(mol("CCCCCCCC"), cfg)
    heavy = Chem.RemoveHs(ensemble.mol)
    from rdkit.Chem import AllChem

    ids = ensemble.conf_ids
    rms = [
        AllChem.GetConformerRMS(heavy, ids[i], ids[j], prealigned=False)
        for i in range(len(ids))
        for j in range(i)
    ]
    assert rms and min(rms) >= cfg.prune_rms
    loose = generate_ensemble(mol("CCCCCCCC"), ConformerConfig(n_confs=30, prune_rms=0.0))
    assert loose.n_conformers > ensemble.n_conformers  # pruning does remove near-duplicates


def test_same_seed_same_ensemble_and_seed_matters():
    a = generate_ensemble(mol("CCCCCCCC"), ConformerConfig(seed=1))
    b = generate_ensemble(mol("CCCCCCCC"), ConformerConfig(seed=1))
    c = generate_ensemble(mol("CCCCCCCC"), ConformerConfig(seed=2))
    assert np.array_equal(a.energies, b.energies)
    assert np.array_equal(a.positions(a.conf_ids[0]), b.positions(b.conf_ids[0]))
    assert not np.array_equal(a.positions(a.conf_ids[0]), c.positions(c.conf_ids[0]))


def test_fixed_config_values_are_validated():
    for bad in (
        {"n_confs": 0},
        {"max_iters": 0},
        {"prune_rms": -1},
        {"mmff_variant": "UFF"},
        {"unspecified_stereo": "mix"},
        {"n_threads": -1},
    ):
        with pytest.raises(ValueError):
            ConformerConfig(**bad)


def test_config_excludes_threads_but_tracks_everything_else():
    base = ConformerConfig().as_config()
    assert base == ConformerConfig(n_threads=4).as_config()  # speed only
    for change in (
        {"n_confs": 5},
        {"seed": 1},
        {"prune_rms": 0.1},
        {"max_iters": 10},
        {"mmff_variant": "MMFF94s"},
        {"unspecified_stereo": "error"},
    ):
        assert ConformerConfig(**change).as_config() != base


def test_unspecified_stereo_is_pinned_to_one_stereoisomer():
    ensemble = generate_ensemble(mol(AMBIGUOUS))
    assert ensemble.n_unspecified_stereo == 3
    # the regression this guards: an unpinned embedding mixes diastereomers, which would show up
    # as fake conformer "strain" (the energy gap between stereoisomers)
    assert len(stereoisomers_in(ensemble)) == 1

    from rdkit.Chem import AllChem

    unpinned = Chem.AddHs(mol(AMBIGUOUS))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.pruneRmsThresh = 0.5
    AllChem.EmbedMultipleConfs(unpinned, 30, params)
    wrapper = type("E", (), {})()
    wrapper.mol, wrapper.conf_ids = unpinned, [c.GetId() for c in unpinned.GetConformers()]
    assert len(stereoisomers_in(wrapper)) > 1  # confirms the premise: plain ETKDG does mix them


def test_pinned_stereoisomer_is_deterministic_and_independent_of_enumeration_order(monkeypatch):
    expected = "C[C@@H](N)[C@@H](O)[C@@H](C)Cl"  # first of the sorted canonical SMILES
    assert stereoisomers_in(generate_ensemble(mol(AMBIGUOUS))) == {expected}
    isomers = conformers_module._stereoisomers(mol(AMBIGUOUS))
    smiles = [Chem.MolToSmiles(m) for m in isomers]
    assert smiles == sorted(smiles) and len(smiles) == 8

    # older RDKit lacks StereoisomerEnumerator: the fallback API must give the same answer
    from rdkit.Chem import rdEnumerateStereoisomers

    monkeypatch.delattr(rdEnumerateStereoisomers, "StereoisomerEnumerator")
    with pytest.warns(DeprecationWarning):
        fallback = [Chem.MolToSmiles(m) for m in conformers_module._stereoisomers(mol(AMBIGUOUS))]
    assert fallback == smiles


def test_specified_stereo_is_left_alone():
    ensemble = generate_ensemble(mol("C[C@H](N)C(=O)O"))
    assert ensemble.n_unspecified_stereo == 0
    assert stereoisomers_in(ensemble) == {"C[C@H](N)C(=O)O"}


def test_unspecified_double_bond_is_pinned_too():
    ensemble = generate_ensemble(mol("CC=CCC"))
    assert ensemble.n_unspecified_stereo == 1
    assert len(stereoisomers_in(ensemble)) == 1


def test_error_policy_rejects_unspecified_stereo():
    with pytest.raises(BackendError, match="3 unspecified stereo"):
        generate_ensemble(mol(AMBIGUOUS), ConformerConfig(unspecified_stereo="error"))
    generate_ensemble(mol("C[C@H](N)C(=O)O"), ConformerConfig(unspecified_stereo="error"))  # fine


def test_too_many_unspecified_elements_are_refused():
    smiles = "CC(Cl)C(Cl)C(Cl)C(Cl)C(Cl)C(Cl)C(Cl)C"  # 7 unspecified centers
    with pytest.raises(BackendError, match="> 6"):
        generate_ensemble(mol(smiles))


def test_molecule_without_mmff_parameters_is_a_backend_error():
    with pytest.raises(BackendError, match="no parameters"):
        generate_ensemble(mol("OB(O)c1ccccc1"))  # boron is not covered by MMFF94


def test_unconverged_minimizations_are_dropped(monkeypatch):
    from rdkit.Chem import AllChem

    real = AllChem.MMFFOptimizeMoleculeConfs

    def never_converges(*args, **kwargs):
        return [(1, energy) for _, energy in real(*args, **kwargs)]  # flag 1 = not converged

    monkeypatch.setattr(AllChem, "MMFFOptimizeMoleculeConfs", never_converges)
    with pytest.raises(BackendError, match="no conformer converged"):
        generate_ensemble(mol("CCCC"))


def test_partial_convergence_is_reported(monkeypatch):
    from rdkit.Chem import AllChem

    real = AllChem.MMFFOptimizeMoleculeConfs

    def half(*args, **kwargs):
        return [((i % 2), energy) for i, (_, energy) in enumerate(real(*args, **kwargs))]

    monkeypatch.setattr(AllChem, "MMFFOptimizeMoleculeConfs", half)
    ensemble = generate_ensemble(mol("CCCCCCCC"))
    assert 0 < ensemble.converged_fraction < 1
    assert ensemble.n_converged < ensemble.n_embedded


def test_geometrically_impossible_stereoisomer_is_skipped_quickly():
    """Regression: quinine's bridgehead N has two configurations and only one can exist in the
    cage. The sorted-first one made ETKDG grind for ~7 minutes (and yielded a single conformer)."""
    import time

    quinine = "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12"
    started = time.monotonic()
    ensemble = generate_ensemble(mol(quinine))
    assert time.monotonic() - started < 30  # was minutes; typically ~2 s
    assert ensemble.n_unspecified_stereo == 1
    assert ensemble.n_conformers > 3  # the feasible isomer, not the 1-conformer junk
    assert len(stereoisomers_in(ensemble)) == 1  # (3D read-back does not label the amine N)


def test_the_probe_tells_possible_from_impossible_stereoisomers():
    quinine = mol("C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccc(OC)cc12")
    impossible, possible = conformers_module._stereoisomers(quinine)
    cfg = ConformerConfig()
    assert not conformers_module._can_embed(Chem.AddHs(impossible), cfg)
    assert conformers_module._can_embed(Chem.AddHs(possible), cfg)


def test_no_embeddable_stereoisomer_is_a_backend_error(monkeypatch):
    monkeypatch.setattr(conformers_module, "_can_embed", lambda mol_h, cfg: False)
    with pytest.raises(BackendError, match="none of the possible stereoisomers"):
        generate_ensemble(mol(AMBIGUOUS))


def test_embedding_that_runs_out_of_time_is_an_error_not_partial_results(monkeypatch):
    import time

    from rdkit.Chem import AllChem

    real = AllChem.EmbedMultipleConfs

    def slow(*args, **kwargs):
        time.sleep(1.1)
        return real(*args, **kwargs)

    monkeypatch.setattr(AllChem, "EmbedMultipleConfs", slow)
    with pytest.raises(BackendError, match="exceeded the 1s budget"):
        generate_ensemble(mol("CCCC"), ConformerConfig(timeout_s=1))


def test_timeout_is_not_part_of_the_fingerprint_but_is_validated():
    assert ConformerConfig(timeout_s=5).as_config() == ConformerConfig().as_config()
    with pytest.raises(ValueError):
        ConformerConfig(timeout_s=0)


# --- mirror-image conformers -----------------------------------------------------------------


def heavy_xyz(ensemble, conf_id):
    heavy = [a.GetIdx() for a in ensemble.mol.GetAtoms() if a.GetAtomicNum() > 1]
    return ensemble.positions(conf_id)[heavy]


def mirror_twins(ensemble, threshold=0.5) -> int:
    """Kept conformers that have a mirror image (as a rigid body) elsewhere in the ensemble."""
    mirror = np.array([-1.0, 1.0, 1.0])
    xyz = [heavy_xyz(ensemble, cid) for cid in ensemble.conf_ids]
    return sum(
        any(
            conformers_module._aligned_rmsd(xyz[i], xyz[j] * mirror) < threshold
            for j in range(len(xyz))
            if j != i
        )
        for i in range(len(xyz))
    )


def test_aligned_rmsd_agrees_with_rdkit_and_is_invariant_to_rigid_motion():
    from rdkit.Chem import AllChem

    ensemble = generate_ensemble(mol("CCCCCCOC"), ConformerConfig(prune_rms=0.0))
    heavy = Chem.RemoveHs(ensemble.mol)
    ids = ensemble.conf_ids[:6]
    for a in ids:
        for b in ids:
            expected = AllChem.GetConformerRMS(heavy, a, b, prealigned=False)
            got = conformers_module._aligned_rmsd(heavy_xyz(ensemble, a), heavy_xyz(ensemble, b))
            assert got == pytest.approx(expected, abs=1e-6)

    xyz = heavy_xyz(ensemble, ids[0])
    angle = 0.7
    rotation = np.array(
        [[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]]
    )
    moved = xyz @ rotation.T + np.array([3.0, -2.0, 5.0])
    assert conformers_module._aligned_rmsd(xyz, moved) == pytest.approx(0, abs=1e-6)


def test_a_proper_rotation_cannot_undo_a_reflection():
    """The guard behind mirror matching: a chiral shape is NOT its own mirror image."""
    xyz = np.array([[0, 0, 0], [1.5, 0, 0], [2, 1.4, 0], [2.2, 1.8, 1.3], [3.5, 1.0, 1.9]], float)
    assert conformers_module._aligned_rmsd(xyz, xyz * np.array([-1.0, 1, 1])) > 0.3


def test_mirror_image_conformers_of_an_achiral_molecule_are_one_state():
    """Regression: aspirin used to report 2 conformers, one minimum and its reflection, because
    a rotation can never superpose a conformer onto its mirror image."""
    aspirin = generate_ensemble(mol("CC(=O)Oc1ccccc1C(=O)O"))
    assert aspirin.n_conformers == 1
    ether = generate_ensemble(mol("CCCCCCOC"))
    assert mirror_twins(ether) == 0 and ether.n_conformers > 5


def test_the_reflection_predicate_is_what_controls_mirror_merging(monkeypatch):
    """With the predicate off the old behaviour (and the mirror twins) comes back, so the tests
    above are not passing by accident."""
    monkeypatch.setattr(conformers_module, "_reflection_is_same_molecule", lambda mol: False)
    assert generate_ensemble(mol("CC(=O)Oc1ccccc1C(=O)O")).n_conformers == 2
    assert mirror_twins(generate_ensemble(mol("CCCCCCOC"))) > 0


@pytest.mark.parametrize(
    "smiles, expected",
    [
        ("CCCCCC", True),
        ("CC(=O)Oc1ccccc1C(=O)O", True),
        ("CC=CCC", True),  # E/Z is unchanged by reflection
        ("C[C@H](N)C(=O)O", False),
        ("CC(N)C(=O)O", False),  # unspecified centre: it will be pinned to one configuration
        ("C[C@H](O)C[C@@H](C)O", False),
    ],
)
def test_mirror_matching_is_enabled_only_for_molecules_without_atom_stereo(smiles, expected):
    assert conformers_module._reflection_is_same_molecule(mol(smiles)) is expected


def test_algorithm_version_is_part_of_the_fingerprint_config():
    assert ConformerConfig().as_config()["algorithm"] == conformers_module.CONFORMER_ALGORITHM
