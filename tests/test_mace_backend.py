import importlib.util

import numpy as np
import pytest

from molcompat import Molecule
from molcompat.backends import BackendError, BackendUnavailable
from molcompat.backends.physics import ConformerConfig, generate_ensemble
from molcompat.backends.physics.mace import (
    EV_TO_KCAL_PER_MOL,
    MaceBackend,
    ase_energy_function,
)
from molcompat.chem.standardize import standardize

HEXANE = Molecule("CCCCCC")


def descending_energies():
    """Energy function that rates later calls lower: conformer i (in MMFF order) gets -i eV."""
    calls = []

    def energy(symbols, positions):
        calls.append(len(symbols))
        return -float(len(calls) - 1)

    return energy, calls


def test_strain_is_measured_on_the_injected_energy_surface():
    energy, calls = descending_energies()
    backend = MaceBackend(energy_fn=energy)
    features = backend.compute(HEXANE, None)
    n = int(features["mace_n_conformers"])
    ensemble = generate_ensemble(standardize("CCCCCC").mol, ConformerConfig())
    assert n == ensemble.n_conformers > 5 and len(calls) == n
    assert calls[0] == ensemble.mol.GetNumAtoms()  # hydrogens are included

    # energies are 0, -1, ..., -(n-1) eV in MMFF order, so the MACE minimum is the LAST conformer
    strains = np.arange(n - 1, -1, -1) * EV_TO_KCAL_PER_MOL
    assert features["mace_strain_max_kcal"] == pytest.approx(strains.max())
    assert features["mace_strain_median_kcal"] == pytest.approx(np.median(strains))
    # the MMFF-best conformer (first) is (n-1) eV above MACE's best: MMFF and MACE disagree
    assert features["mace_mmff_gap_kcal"] == pytest.approx((n - 1) * EV_TO_KCAL_PER_MOL)


def recorded_geometries(smiles: str) -> list[np.ndarray]:
    """Every geometry the energy function is asked about for ``smiles``, in call order."""
    geometries: list[np.ndarray] = []

    def energy(symbols, positions):
        geometries.append(np.array(positions))
        return 0.0

    MaceBackend(energy_fn=energy).compute(Molecule(smiles), None)
    return geometries


def test_geometry_does_not_depend_on_how_the_smiles_was_written():
    """MACE shares prepare_molecule with the RDKit baseline: one key, one set of geometries."""
    first, *others = (recorded_geometries(s) for s in ("CCCCCCOC", "COCCCCCC", "C(OC)CCCCC"))
    assert len(first) > 5
    for other in others:
        assert len(other) == len(first)
        assert all(np.array_equal(a, b) for a, b in zip(first, other, strict=True))


def test_agreement_with_mmff_gives_a_zero_gap():
    counter = iter(range(1000))
    backend = MaceBackend(
        energy_fn=lambda symbols, positions: float(next(counter))
    )  # rises with MMFF order
    features = backend.compute(HEXANE, None)
    assert features["mace_mmff_gap_kcal"] == 0
    n = features["mace_n_conformers"]
    assert features["mace_strain_max_kcal"] == pytest.approx((n - 1) * EV_TO_KCAL_PER_MOL)


def test_flat_surface_has_no_strain():
    features = MaceBackend(energy_fn=lambda s, p: -123.4).compute(HEXANE, None)
    assert features["mace_strain_median_kcal"] == features["mace_strain_max_kcal"] == 0
    assert features["mace_mmff_gap_kcal"] == 0


def test_only_relative_energies_matter():
    base = lambda s, p: float(np.sum(p**2)) * 0.01  # noqa: E731  (any geometry-dependent function)
    shifted = lambda s, p: base(s, p) - 5000.0  # noqa: E731
    a = MaceBackend(energy_fn=base).compute(HEXANE, None)
    b = MaceBackend(energy_fn=shifted).compute(HEXANE, None)
    assert a == pytest.approx(b)


def test_unit_conversion_constant():
    assert EV_TO_KCAL_PER_MOL == pytest.approx(23.0605, abs=1e-3)  # 96.4853 kJ/mol per eV / 4.184


@pytest.mark.parametrize(
    "smiles, match",
    [
        ("C[Si](C)(C)C", "does not cover element"),
        ("C[N+](C)(C)C", "net charge"),
        ("OB(O)c1ccccc1", "does not cover element"),  # boron: caught before MMFF is consulted
    ],
)
def test_domain_guards_for_the_builtin_mace_off_models(smiles, match):
    backend = MaceBackend(energy_fn=lambda s, p: 0.0)
    with pytest.raises(BackendError, match=match):
        backend.compute(Molecule(smiles), None)


def test_conformer_generation_failures_surface_as_backend_errors(tmp_path):
    backend = MaceBackend(model_path=tmp_path / "custom.model", energy_fn=lambda s, p: 0.0)
    with pytest.raises(BackendError, match="no parameters"):  # MMFF cannot type boron
        backend.compute(Molecule("OB(O)c1ccccc1"), None)


def test_zwitterion_with_zero_net_charge_is_in_domain():
    MaceBackend(energy_fn=lambda s, p: 0.0).compute(Molecule("C[NH2+]CC(=O)[O-]"), None)


def test_custom_weights_skip_the_element_precheck(tmp_path):
    backend = MaceBackend(model_path=tmp_path / "custom.model", energy_fn=lambda s, p: 0.0)
    backend.compute(Molecule("C[Si](C)(C)C"), None)  # the model, not us, decides


def test_model_rejecting_an_element_becomes_a_backend_error(tmp_path):
    def unknown_element(symbols, positions):
        raise KeyError(14)

    backend = MaceBackend(model_path=tmp_path / "custom.model", energy_fn=unknown_element)
    with pytest.raises(BackendError, match="does not cover element 14"):
        backend.compute(Molecule("C[Si](C)(C)C"), None)


def test_other_errors_from_the_model_are_not_swallowed():
    def crash(symbols, positions):
        raise RuntimeError("CUDA out of memory")

    with pytest.raises(RuntimeError, match="out of memory"):
        MaceBackend(energy_fn=crash).compute(HEXANE, None)


def test_constructor_validation(tmp_path):
    with pytest.raises(ValueError, match="model must be"):
        MaceBackend("huge", energy_fn=lambda s, p: 0.0)
    with pytest.raises(ValueError, match="dtype"):
        MaceBackend(dtype="float16", energy_fn=lambda s, p: 0.0)
    with pytest.raises(ValueError, match="relax_steps"):
        MaceBackend(relax_steps=-1, energy_fn=lambda s, p: 0.0)
    with pytest.raises(ValueError, match="built-in MACE evaluator"):
        MaceBackend(relax_steps=5, energy_fn=lambda s, p: 0.0)
    MaceBackend(model="large", energy_fn=lambda s, p: 0.0)


def test_fingerprint_tracks_numbers_but_not_device():
    def make(**kw):
        return MaceBackend(energy_fn=lambda s, p: 0.0, **kw)

    base = make()
    assert base.fingerprint == make(device="cuda").fingerprint
    assert base.fingerprint == make(conformers=ConformerConfig(n_threads=8)).fingerprint
    for change in (
        {"model": "small"},
        {"dtype": "float32"},
        {"conformers": ConformerConfig(n_confs=5)},
        {"fmax": 0.01},
    ):
        assert base.fingerprint != make(**change).fingerprint
    assert base.config["model"] == "medium"
    custom = make(model_path="/kaggle/input/weights/MACE-OFF23_small.model")
    assert custom.config["model"] == "MACE-OFF23_small.model"  # file name, not the machine's path


def test_metadata():
    backend = MaceBackend(energy_fn=lambda s, p: 0.0)
    assert (backend.name, backend.layer, backend.scope) == ("mace", "physics", "molecule")
    assert all(f.startswith("mace_") for f in backend.feature_names)
    backend.check_names()


def test_missing_dependencies_give_an_install_hint(monkeypatch):
    real = importlib.util.find_spec
    monkeypatch.setattr(
        importlib.util,
        "find_spec",
        lambda name, *a: None if name in ("mace", "ase", "torch") else real(name, *a),
    )
    with pytest.raises(BackendUnavailable, match="pip install mace-torch"):
        MaceBackend()
    availability = MaceBackend.availability()
    assert not availability.ok and "mace" in availability.detail


# ----- the ASE-facing half, with a real ASE calculator that needs no weights --------------------


@pytest.fixture
def lennard_jones():
    from ase.calculators.lj import LennardJones

    return LennardJones(epsilon=0.01, sigma=2.0, rc=6.0)


SYMBOLS = ["C", "C", "O", "H"]
POSITIONS = np.array([[0, 0, 0], [1.5, 0, 0], [2.4, 1.0, 0], [-0.9, 0.5, 0.3]], dtype=float)


def test_ase_energy_function_single_point(lennard_jones):
    energy = ase_energy_function(lennard_jones)
    first = energy(SYMBOLS, POSITIONS)
    assert isinstance(first, float) and first == energy(SYMBOLS, POSITIONS)
    shifted = POSITIONS + np.array([10.0, -3.0, 4.0])
    assert energy(SYMBOLS, shifted) == pytest.approx(first)  # translation invariant


def test_ase_energy_function_relaxation_lowers_energy_and_keeps_inputs(lennard_jones):
    single = ase_energy_function(lennard_jones)
    relaxed = ase_energy_function(lennard_jones, relax_steps=100, fmax=0.01)
    before = POSITIONS.copy()
    assert relaxed(SYMBOLS, POSITIONS) < single(SYMBOLS, POSITIONS)
    assert np.array_equal(POSITIONS, before)  # the caller's array is not relaxed in place


def test_ase_glue_inside_the_backend(lennard_jones):
    features = MaceBackend(energy_fn=ase_energy_function(lennard_jones)).compute(HEXANE, None)
    assert features["mace_strain_max_kcal"] >= features["mace_strain_median_kcal"] >= 0


# --- prepare(): download the weights once, before parallel workers start -----------------------


@pytest.fixture
def fake_mace(monkeypatch):
    """A stand-in for ``torch`` and ``mace.calculators.mace_off`` that records how it is called."""
    import sys
    import types

    from molcompat.backends.physics import mace as mace_module

    calls = []

    def mace_off(**kwargs):
        calls.append(kwargs)
        if kwargs.get("model") == "broken":
            raise OSError("connection reset")
        return object()

    torch = types.ModuleType("torch")
    torch.cuda = types.SimpleNamespace(is_available=lambda: True)
    package = types.ModuleType("mace")
    calculators = types.ModuleType("mace.calculators")
    calculators.mace_off = mace_off
    package.calculators = calculators
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setitem(sys.modules, "mace", package)
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)
    monkeypatch.setattr(mace_module, "_require_mace", lambda: None)
    return calls


def test_prepare_downloads_through_the_cpu_loader_and_keeps_nothing(fake_mace):
    backend = MaceBackend(model="medium", device="cuda")
    prepared = backend.prepare()
    assert prepared.ready and "medium" in prepared.detail
    assert fake_mace == [{"model": "medium", "device": "cpu", "default_dtype": "float64"}]
    assert backend._energy_fn is None  # the model was not kept: workers load their own copy


def test_prepare_does_nothing_for_an_injected_energy_function_or_a_local_file(fake_mace, tmp_path):
    assert MaceBackend(energy_fn=lambda s, p: 0.0).prepare().ready
    weights = tmp_path / "MACE-OFF23_medium.model"
    weights.write_bytes(b"x")  # never loaded: only its presence is checked
    assert MaceBackend(model_path=weights).prepare().ready
    assert fake_mace == []
    with pytest.raises(BackendUnavailable, match="does not exist"):
        MaceBackend(model_path=tmp_path / "missing.model").prepare()


def test_prepare_reports_a_failed_download_with_the_offline_remedy(fake_mace):
    backend = MaceBackend(model="medium")
    backend.model = "broken"  # the fake raises for this name; real names are validated at init
    with pytest.raises(BackendUnavailable, match=r"model_path="):
        backend.prepare()
