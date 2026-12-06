import pytest

from molcompat.backends import FeatureBackend
from molcompat.backends.biology.boltz2 import Boltz2Backend
from molcompat.backends.biology.esm2 import Esm2Backend
from molcompat.backends.physics.mace import MaceBackend
from molcompat.backends.physics.rdkit_strain import RDKitStrainBackend
from molcompat.backends.registry import BACKENDS, create_backend, list_backends, parse_spec


def test_every_backend_is_registered_under_its_own_name():
    assert set(BACKENDS) == {"rdkit_strain", "mace", "esm2", "boltz2"}
    for name, cls in BACKENDS.items():
        assert cls.name == name and issubclass(cls, FeatureBackend)
    assert BACKENDS["mace"] is MaceBackend and BACKENDS["esm2"] is Esm2Backend
    assert BACKENDS["boltz2"] is Boltz2Backend and BACKENDS["rdkit_strain"] is RDKitStrainBackend


def test_listing_reports_layer_scope_and_availability():
    listing = {item.name: item for item in list_backends()}
    assert (listing["rdkit_strain"].layer, listing["rdkit_strain"].scope) == ("physics", "molecule")
    assert (listing["mace"].layer, listing["mace"].scope) == ("physics", "molecule")
    assert (listing["esm2"].layer, listing["esm2"].scope) == ("biology", "target")
    assert (listing["boltz2"].layer, listing["boltz2"].scope) == ("biology", "pair")
    assert listing["rdkit_strain"].availability.ok  # RDKit is a dev dependency
    assert [i.name for i in list_backends()] == sorted(BACKENDS)


@pytest.mark.parametrize(
    "spec, expected",
    [
        ("rdkit_strain", ("rdkit_strain", {})),
        ("mace:model=small", ("mace", {"model": "small"})),
        ("mace: model=medium , dtype=float32", ("mace", {"model": "medium", "dtype": "float32"})),
        (
            "x:n=3,f=0.5,b=true,none=null,s=hello",
            ("x", {"n": 3, "f": 0.5, "b": True, "none": None, "s": "hello"}),
        ),
        ("boltz2:command=/opt/env/bin/boltz", ("boltz2", {"command": "/opt/env/bin/boltz"})),
        ("x:", ("x", {})),
    ],
)
def test_parse_spec(spec, expected):
    assert parse_spec(spec) == expected


@pytest.mark.parametrize("spec", ["mace:model", "mace:=small", "mace:model=small,oops"])
def test_parse_spec_rejects_malformed_options(spec):
    with pytest.raises(ValueError, match="key=value"):
        parse_spec(spec)


def test_create_backend():
    backend = create_backend("rdkit_strain:n_confs=7,seed=3")
    assert isinstance(backend, RDKitStrainBackend)
    assert backend.conformers.n_confs == 7 and backend.conformers.seed == 3
    with pytest.raises(ValueError, match="unknown backend 'nope'; available: boltz2, esm2, mace"):
        create_backend("nope")
    with pytest.raises(ValueError, match="bad options for backend 'rdkit_strain'"):
        create_backend("rdkit_strain:n_conformers=7")  # misspelled: never silently ignored


def test_backend_packages_export_their_backends_without_importing_heavy_libraries():
    import subprocess
    import sys

    code = (
        "import sys\n"
        "from molcompat.backends.biology import Boltz2Backend, Esm2Backend\n"
        "from molcompat.backends.physics import MaceBackend, RDKitStrainBackend\n"
        "from molcompat.backends.registry import BACKENDS\n"
        "assert BACKENDS['esm2'] is Esm2Backend and BACKENDS['boltz2'] is Boltz2Backend\n"
        "assert BACKENDS['mace'] is MaceBackend\n"
        "assert BACKENDS['rdkit_strain'] is RDKitStrainBackend\n"
        "assert 'torch' not in sys.modules and 'transformers' not in sys.modules\n"
    )
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
