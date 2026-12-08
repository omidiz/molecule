import math

import pytest

from molcompat import Molecule, Target
from molcompat.backends import BackendError, ContractViolation, validate_features
from molcompat.backends.base import Availability

NAMES = ("fake_x", "fake_y")


def test_validate_features_accepts_and_converts():
    out = validate_features("fake", NAMES, {"fake_y": 2, "fake_x": 1.5})
    assert out == {"fake_x": 1.5, "fake_y": 2.0}
    assert list(out) == list(NAMES)  # declared order, not input order
    assert all(isinstance(v, float) for v in out.values())


@pytest.mark.parametrize(
    "features, match",
    [
        ({"fake_x": 1.0}, "missing"),
        ({"fake_x": 1.0, "fake_y": 2.0, "fake_z": 3.0}, "unexpected"),
        ({"fake_x": 1.0, "fake_y": math.nan}, "not finite"),
        ({"fake_x": 1.0, "fake_y": math.inf}, "not finite"),
        ({"fake_x": 1.0, "fake_y": "abc"}, "not numeric"),
        ({"fake_x": 1.0, "fake_y": None}, "not numeric"),
    ],
)
def test_validate_features_flags_contract_violations(features, match):
    # a ContractViolation (a bug), deliberately NOT a BackendError (a bad input that gets cached)
    with pytest.raises(ContractViolation, match=match):
        validate_features("fake", NAMES, features)
    assert not issubclass(ContractViolation, BackendError)


def test_fingerprint_tracks_name_and_config_not_key_order(make_backend):
    a = make_backend(config={"n": 1, "seed": 2})
    assert a.fingerprint == make_backend(config={"seed": 2, "n": 1}).fingerprint
    assert a.fingerprint != make_backend(config={"n": 2, "seed": 2}).fingerprint
    assert a.fingerprint != make_backend("other", config={"n": 1, "seed": 2}).fingerprint
    assert a.provider_id == f"fake@{a.fingerprint}"
    assert len(a.fingerprint) == 12


def test_scope_flags(make_backend):
    assert (
        make_backend(scope="molecule").needs_molecule,
        make_backend(scope="molecule").needs_target,
    ) == (True, False)
    assert (
        make_backend(scope="target").needs_molecule,
        make_backend(scope="target").needs_target,
    ) == (False, True)
    assert (make_backend(scope="pair").needs_molecule, make_backend(scope="pair").needs_target) == (
        True,
        True,
    )


def test_require_item(make_backend):
    mol, target = Molecule("CCO"), Target("t")
    make_backend(scope="molecule").require_item(mol, None)
    make_backend(scope="target").require_item(None, target)
    make_backend(scope="pair").require_item(mol, target)
    with pytest.raises(BackendError, match="molecule is required"):
        make_backend(scope="molecule").require_item(None, target)
    with pytest.raises(BackendError, match="Target is required"):
        make_backend(scope="pair").require_item(mol, None)


def test_check_names_enforces_prefix_and_uniqueness(make_backend):
    make_backend().check_names()
    with pytest.raises(ValueError, match="must start with 'fake_'"):
        make_backend(features=("fake_x", "other_y")).check_names()
    with pytest.raises(ValueError, match="unique"):
        make_backend(features=("fake_x", "fake_x")).check_names()
    empty = make_backend()
    empty._features = ()
    with pytest.raises(ValueError, match="non-empty"):
        empty.check_names()


def test_compute_many_default_isolates_backend_errors_but_not_crashes(make_backend, fail_on):
    backend = make_backend(fn=fail_on("BAD"))
    out = backend.compute_many(
        [(Molecule("CCO"), None), (Molecule("BAD"), None), (Molecule("CC"), None)]
    )
    assert isinstance(out[1], BackendError) and "BAD" in str(out[1])
    assert out[0] == out[2] == {"fake_x": 1.0, "fake_y": 2.0}

    def crash(molecule, target):
        raise MemoryError("out of memory")

    with pytest.raises(MemoryError):  # not a property of the input: must propagate
        make_backend(fn=crash).compute_many([(Molecule("CCO"), None)])


def test_availability_default():
    from molcompat.backends import FeatureBackend

    assert FeatureBackend.availability() == Availability(True, "")


def test_a_backend_without_downloads_is_ready_to_run_in_parallel(make_backend):
    from molcompat.backends import Preparation

    assert make_backend(name="plain").prepare() == Preparation(True, "nothing to download")
    assert Preparation(False, "why").ready is False
