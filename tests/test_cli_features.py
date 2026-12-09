import csv
import json

import pytest

from molcompat import Molecule
from molcompat.backends import CacheBackend, FeatureCache
from molcompat.backends.physics import RDKitStrainBackend
from molcompat.cli import main
from molcompat.layers import PhysicsLayer

ROWS = [
    {"smiles": "CCCCCC", "name": "hexane"},
    {"smiles": "CC(=O)Oc1ccccc1C(=O)O", "name": "aspirin"},
    {"smiles": "CC(=O)[O-].[Na+]", "name": "sodium acetate"},
    {"smiles": "CC(=O)O", "name": "acetic acid"},  # same parent as sodium acetate
    {"smiles": "not_a_smiles", "name": "broken"},
    {"smiles": "", "name": "blank"},
]


@pytest.fixture
def molecules_csv(tmp_path):
    path = tmp_path / "molecules.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["smiles", "name"])
        writer.writeheader()
        writer.writerows(ROWS)
    return path


def run(capsys, *argv):
    code = main(list(argv))
    out = capsys.readouterr()
    return code, out.out, out.err


def test_list_shows_every_backend_and_availability(capsys):
    code, out, _ = run(capsys, "features", "list")
    assert code == 0
    for name in ("rdkit_strain", "mace", "esm2", "boltz2"):
        assert name in out
    line = next(line for line in out.splitlines() if line.startswith("rdkit_strain"))
    assert "physics" in line and "molecule" in line and "yes" in line


def test_precompute_then_inspect_then_score_offline(capsys, tmp_path, molecules_csv):
    cache_dir = tmp_path / "features"
    code, out, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=5",
        "--molecules",
        str(molecules_csv),
        "--cache-dir",
        str(cache_dir),
        "--batch-size",
        "2",
    )
    assert code == 0, err
    report = json.loads(out)
    (backend_report,) = report["backends"]
    assert report["blank_smiles_rows"] == 1
    assert backend_report["n_invalid_molecules"] == 1  # "not_a_smiles"
    assert backend_report["n_requested"] == 3  # hexane, aspirin, acetic acid (salt merged)
    assert backend_report["n_computed"] == 3 and backend_report["n_failed"] == 0
    assert "[rdkit_strain] 2/3" in err and "[rdkit_strain] 3/3" in err  # progress goes to stderr

    # a second run recomputes nothing
    code, out, _ = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=5",
        "--molecules",
        str(molecules_csv),
        "--cache-dir",
        str(cache_dir),
    )
    again = json.loads(out)["backends"][0]
    assert (again["n_cached"], again["n_computed"]) == (3, 0)

    code, out, _ = run(capsys, "features", "inspect", "--cache-dir", str(cache_dir))
    assert code == 0
    (provider,) = json.loads(out)["providers"]
    assert provider["provider"].startswith("rdkit_strain@") and provider["ok"] == 3
    assert provider["config"]["n_confs"] == 5 and "rdkit" in provider["versions"]
    assert provider["features"][0] == "rdkit_strain_n_conformers"

    # the point of it all: a layer reading the cache gives what live computation gives
    live = RDKitStrainBackend(n_confs=5)
    layer = PhysicsLayer([CacheBackend(FeatureCache(cache_dir), "rdkit_strain")])
    for smiles in ("CCCCCC", "CC(=O)Oc1ccccc1C(=O)O", "OC(C)=O"):
        assert layer.score(Molecule(smiles)).features == dict(live.compute(Molecule(smiles), None))


def test_limit_report_file_and_parquet(capsys, tmp_path, molecules_csv):
    report_path = tmp_path / "report.json"
    code, out, _ = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=3",
        "--molecules",
        str(molecules_csv),
        "--cache-dir",
        str(tmp_path / "pq"),
        "--limit",
        "2",
        "--format",
        "parquet",
        "--report",
        str(report_path),
    )
    assert code == 0
    assert json.loads(report_path.read_text()) == json.loads(out)
    assert json.loads(out)["backends"][0]["n_requested"] == 2
    assert list((tmp_path / "pq").rglob("*.parquet"))


def test_report_file_may_live_in_a_directory_that_does_not_exist_yet(
    capsys, tmp_path, molecules_csv
):
    """Regression: `--report logs/run/report.json` failed with ENOENT after the whole
    precompute had finished, because only the file was opened, not its directory created."""
    report_path = tmp_path / "new" / "nested" / "report.json"
    code, out, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=3",
        "--molecules",
        str(molecules_csv),
        "--limit",
        "1",
        "--cache-dir",
        str(tmp_path / "c"),
        "--report",
        str(report_path),
    )
    assert code == 0, err
    assert json.loads(report_path.read_text()) == json.loads(out)


def test_read_dir_reuses_an_attached_cache(capsys, tmp_path, molecules_csv):
    first = tmp_path / "attached" / "features"
    args = [
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=3",
        "--molecules",
        str(molecules_csv),
    ]
    assert run(capsys, *args, "--cache-dir", str(first))[0] == 0
    code, out, _ = run(
        capsys,
        *args,
        "--cache-dir",
        str(tmp_path / "work"),
        "--read-dir",
        str(tmp_path / "attached"),
    )
    done = json.loads(out)["backends"][0]
    assert code == 0 and done["n_cached"] == 3 and done["n_computed"] == 0


class FakeTargetBackend(RDKitStrainBackend):
    """Registered for the CLI test: a target-scope backend that needs no model."""

    name = "esm2"
    layer = "biology"
    scope = "target"
    feature_names = ("esm2_a",)

    def __init__(self):
        pass

    @property
    def config(self):
        return {}

    @property
    def versions(self):
        return {}

    def compute(self, molecule, target):
        return {"esm2_a": float(len(target.sequence))}


def test_precompute_with_targets_from_json(capsys, tmp_path, monkeypatch):
    from molcompat.backends import registry

    monkeypatch.setitem(registry.BACKENDS, "esm2", FakeTargetBackend)
    targets = tmp_path / "targets.json"
    targets.write_text(
        json.dumps([{"name": "A", "sequence": "MKT"}, {"name": "B", "sequence": "MKTAYI"}])
    )
    code, out, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "esm2",
        "--targets",
        str(targets),
        "--cache-dir",
        str(tmp_path / "c"),
    )
    assert code == 0, err
    assert json.loads(out)["backends"][0]["n_computed"] == 2
    cache = FeatureCache(tmp_path / "c")
    info = cache.resolve("esm2")
    assert sorted(r.features["esm2_a"] for _, r in cache.items(info)) == [3.0, 6.0]


def test_precompute_shows_what_a_backend_logs_and_leaves_logging_as_it_found_it(
    capsys, tmp_path, monkeypatch, molecules_csv
):
    """A worker's log file is the only place a backend (Boltz-2: MSA reuse, batch recovery) can
    explain itself, and INFO is below Python's default threshold: the command lifts it, only for
    the package and only while it runs."""
    import logging

    from molcompat.backends import registry

    class Chatty(RDKitStrainBackend):
        def compute(self, molecule, target):
            logging.getLogger("molcompat.backends.chatty").info("INFO from a backend")
            logging.getLogger("elsewhere").info("INFO from another library")
            return super().compute(molecule, target)

    monkeypatch.setitem(registry.BACKENDS, "rdkit_strain", Chatty)
    package = logging.getLogger("molcompat")
    before = (package.level, list(package.handlers))
    code, _, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain:n_confs=3",
        "--molecules",
        str(molecules_csv),
        "--cache-dir",
        str(tmp_path / "c"),
    )
    assert code == 0, err
    assert "INFO molcompat.backends.chatty: INFO from a backend" in err
    assert "from another library" not in err  # only the package's own messages
    assert (package.level, list(package.handlers)) == before


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--backend", "nope"], "unknown backend 'nope'"),
        (["--backend", "rdkit_strain:bogus=1"], "bad options for backend"),
        (["--backend", "rdkit_strain"], "needs molecules"),  # no --molecules
        (["--backend", "esm2", "--targets", "{targets}"], "needs a Target|no target|sequence"),
    ],
)
def test_clear_errors_exit_with_code_1(capsys, tmp_path, extra, message):
    extra = [a.replace("{targets}", str(tmp_path / "missing.json")) for a in extra]
    code, out, err = run(
        capsys, "features", "precompute", "--cache-dir", str(tmp_path / "c"), *extra
    )
    assert code == 1 and out == ""
    assert err.startswith("error:")
    if "missing.json" not in " ".join(extra):
        assert message.split("|")[0] in err


def test_csv_without_the_smiles_column(capsys, tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("structure,name\nCCO,ethanol\n")
    code, _, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain",
        "--molecules",
        str(path),
        "--cache-dir",
        str(tmp_path / "c"),
    )
    assert code == 1 and "no 'smiles' column" in err
    code, _, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "rdkit_strain",
        "--molecules",
        str(path),
        "--smiles-column",
        "structure",
        "--cache-dir",
        str(tmp_path / "c"),
    )
    assert code == 0


def test_target_dependent_backend_reports_a_missing_targets_file(capsys, tmp_path, monkeypatch):
    from molcompat.backends import registry

    monkeypatch.setitem(registry.BACKENDS, "esm2", FakeTargetBackend)
    code, _, err = run(
        capsys,
        "features",
        "precompute",
        "--backend",
        "esm2",
        "--targets",
        str(tmp_path / "nope.json"),
        "--cache-dir",
        str(tmp_path / "c"),
    )
    assert code == 1 and "nope.json" in err
