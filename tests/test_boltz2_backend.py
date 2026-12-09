import json
import subprocess
from pathlib import Path

import pytest

from molcompat import Molecule, Target
from molcompat.backends import BackendError, BackendUnavailable
from molcompat.backends.biology import boltz2
from molcompat.backends.biology.boltz2 import (
    Boltz2Backend,
    build_input_yaml,
    pair_id,
    parse_prediction,
)

SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLI"
ETHANOL, ASPIRIN = Molecule("CCO", name="ethanol"), Molecule("CC(=O)Oc1ccccc1C(=O)O")

AFFINITY = {"affinity_pred_value": -1.25, "affinity_probability_binary": 0.8}
CONFIDENCE = {
    "confidence_score": 0.9, "ptm": 0.8, "iptm": 0.7, "ligand_iptm": 0.6, "protein_iptm": 0.5,
    "complex_plddt": 0.85, "complex_iplddt": 0.75, "complex_pde": 0.3, "complex_ipde": 0.4,
}  # fmt: skip


class FakeBoltz:
    """Writes outputs where boltz 2.0.3 does: <out>/boltz_results_<inputs dir>/predictions/<id>/."""

    def __init__(self, *, skip=(), affinity=None, confidence=None):
        self.skip = set(skip)
        self.affinity = affinity or AFFINITY
        self.confidence = confidence or CONFIDENCE
        self.calls: list[tuple[Path, list[str]]] = []

    def __call__(self, inputs: Path, out_dir: Path) -> None:
        yamls = sorted(p.name for p in inputs.iterdir())
        self.calls.append((inputs, yamls))
        assert all(name.endswith(".yaml") for name in yamls)  # boltz rejects anything else
        for name in yamls:
            record = name.removesuffix(".yaml")
            if record in self.skip:
                continue
            folder = out_dir / f"boltz_results_{inputs.name}" / "predictions" / record
            folder.mkdir(parents=True)
            (folder / f"affinity_{record}.json").write_text(json.dumps(self.affinity))
            (folder / f"confidence_{record}_model_0.json").write_text(json.dumps(self.confidence))


@pytest.fixture
def target():
    return Target("TOY", identifier="X00001", sequence=SEQ)


# ----- input file and output parsing ---------------------------------------------------------


def test_input_yaml_has_one_protein_one_ligand_and_an_affinity_request():
    text = build_input_yaml(SEQ, "CCO", "empty")
    assert text == (
        "version: 1\n"
        "sequences:\n"
        "  - protein:\n"
        "      id: A\n"
        f'      sequence: "{SEQ}"\n'
        "      msa: empty\n"
        "  - ligand:\n"
        "      id: B\n"
        '      smiles: "CCO"\n'
        "properties:\n"
        "  - affinity:\n"
        "      binder: B\n"
    )


def test_input_yaml_msa_variants_and_quoting():
    assert "msa:" not in build_input_yaml(SEQ, "CCO", None)  # auto: boltz wants --use_msa_server
    assert 'msa: "/data/msa/P1.a3m"' in build_input_yaml(SEQ, "CCO", "/data/msa/P1.a3m")
    tricky = r"C/C=C\C[C@H](N)O"  # backslash and brackets must survive YAML parsing
    assert json.loads(f'"{tricky.replace(chr(92), chr(92) * 2)}"') == tricky
    assert f"smiles: {json.dumps(tricky)}" in build_input_yaml(SEQ, tricky, "empty")


def test_yaml_parses_with_pyyaml_like_boltz_does():
    import yaml  # a dev dependency: boltz reads these files with PyYAML

    data = yaml.safe_load(build_input_yaml(SEQ, r"C/C=C\C", "empty"))
    assert data["sequences"][1]["ligand"]["smiles"] == r"C/C=C\C"
    assert data["properties"][0]["affinity"]["binder"] == "B"


def test_pair_id_is_a_safe_stable_hash():
    first = pair_id("CCO", "protein:X#abc")
    assert first == pair_id("CCO", "protein:X#abc")
    assert first != pair_id("CCN", "protein:X#abc") != pair_id("CCO", "protein:Y#abc")
    assert first.startswith("pair_") and first.replace("_", "").isalnum() and len(first) == 21


def write_prediction(root: Path, record: str, affinity=None, confidence=None, model="model_0"):
    folder = root / record
    folder.mkdir(parents=True)
    if affinity is not None:
        (folder / f"affinity_{record}.json").write_text(json.dumps(affinity))
    if confidence is not None:
        (folder / f"confidence_{record}_{model}.json").write_text(json.dumps(confidence))


def test_parse_prediction_reads_the_documented_keys(tmp_path):
    write_prediction(tmp_path, "r1", AFFINITY, CONFIDENCE)
    assert parse_prediction(tmp_path, "r1") == {
        "boltz2_affinity_pred_value": -1.25,
        "boltz2_affinity_probability_binary": 0.8,
        "boltz2_confidence_score": 0.9,
        "boltz2_iptm": 0.7,
        "boltz2_ligand_iptm": 0.6,
        "boltz2_complex_iplddt": 0.75,
    }


def test_parse_prediction_tolerates_ensemble_extras(tmp_path):
    extras = {**AFFINITY, "affinity_pred_value1": 1.0, "affinity_probability_binary1": 0.1}
    write_prediction(tmp_path, "r1", extras, CONFIDENCE)
    assert parse_prediction(tmp_path, "r1")["boltz2_affinity_pred_value"] == -1.25


@pytest.mark.parametrize(
    "affinity, confidence, match",
    [
        (None, CONFIDENCE, "affinity_r1.json"),
        (AFFINITY, None, "confidence_r1_model_0.json"),
        ({"affinity_pred_value": 1.0}, CONFIDENCE, "affinity_probability_binary"),
        (AFFINITY, {k: v for k, v in CONFIDENCE.items() if k != "iptm"}, "'iptm'"),
        ({**AFFINITY, "affinity_pred_value": float("nan")}, CONFIDENCE, "not a finite"),
        ({**AFFINITY, "affinity_pred_value": "high"}, CONFIDENCE, "not a finite"),
        ({**AFFINITY, "affinity_pred_value": True}, CONFIDENCE, "not a finite"),
    ],
)
def test_parse_prediction_failures_are_backend_errors(tmp_path, affinity, confidence, match):
    write_prediction(tmp_path, "r1", affinity, confidence)
    with pytest.raises(BackendError, match=match):
        parse_prediction(tmp_path, "r1")


def test_parse_prediction_rejects_garbage_files(tmp_path):
    write_prediction(tmp_path, "r1", AFFINITY, CONFIDENCE)
    (tmp_path / "r1" / "affinity_r1.json").write_text("{not json")
    with pytest.raises(BackendError, match="unreadable"):
        parse_prediction(tmp_path, "r1")
    (tmp_path / "r1" / "affinity_r1.json").write_text("[1, 2]")
    with pytest.raises(BackendError, match="unexpected"):
        parse_prediction(tmp_path, "r1")


# ----- the backend -------------------------------------------------------------------------


def test_a_batch_is_one_boltz_run_with_one_input_per_unique_pair(target):
    runner = FakeBoltz()
    backend = Boltz2Backend(runner=runner)
    items = [
        (ETHANOL, target),
        (ASPIRIN, target),
        (Molecule("OCC"), target),
    ]  # last = ethanol again
    out = backend.compute_many(items)
    assert len(runner.calls) == 1 and len(runner.calls[0][1]) == 2  # model is loaded once
    assert out[0] == out[2] and all(not isinstance(o, BackendError) for o in out)
    assert list(out[0]) == list(backend.feature_names)
    assert out[0]["boltz2_affinity_probability_binary"] == 0.8


def test_input_file_content_comes_from_the_standardized_molecule_and_the_sequence(target):
    seen = {}

    def runner(inputs, out_dir):
        for path in inputs.iterdir():
            seen[path.name] = path.read_text()

    Boltz2Backend(runner=runner).compute_many([(Molecule("CC(=O)[O-].[Na+]"), target)])
    ((name, text),) = seen.items()
    assert name == pair_id("CC(=O)O", target.key) + ".yaml"  # salt stripped before hashing
    assert 'smiles: "CC(=O)O"' in text and f'sequence: "{SEQ}"' in text and "msa: empty" in text


def test_one_failed_pair_does_not_poison_the_batch(target):
    from molcompat.backends.keys import molecule_key

    skipped = pair_id(molecule_key(ASPIRIN), target.key)
    out = Boltz2Backend(runner=FakeBoltz(skip={skipped})).compute_many(
        [(ETHANOL, target), (ASPIRIN, target)]
    )
    assert not isinstance(out[0], BackendError)
    assert isinstance(out[1], BackendError) and "affinity_" in str(out[1])


def test_inputs_that_cannot_run_are_errors_without_calling_boltz(target):
    runner = FakeBoltz()
    backend = Boltz2Backend(runner=runner)
    out = backend.compute_many(
        [
            (Molecule("not_a_smiles"), target),  # invalid structure
            (ETHANOL, Target("no_seq")),  # no sequence
            (ETHANOL, Target("brain", kind="tissue")),  # not a protein
            (ETHANOL, None),  # no target
            (None, target),  # no molecule
        ]
    )
    assert all(isinstance(o, BackendError) for o in out) and runner.calls == []
    assert "invalid_smiles" in str(out[0]) and "sequence" in str(out[1])


def test_outputs_are_parsed_before_the_temporary_directory_disappears(target):
    seen = []

    def runner(inputs, out_dir):
        seen.append(inputs.parent)
        FakeBoltz()(inputs, out_dir)

    Boltz2Backend(runner=runner).compute(ETHANOL, target)
    assert seen and not seen[0].exists()  # cleaned up afterwards


def test_workdir_keeps_inputs_and_outputs_for_debugging(target, tmp_path):
    Boltz2Backend(runner=FakeBoltz(), workdir=tmp_path / "debug").compute(ETHANOL, target)
    assert list((tmp_path / "debug" / "inputs").glob("*.yaml"))
    assert list((tmp_path / "debug" / "out").rglob("affinity_*.json"))


def test_compute_is_the_single_item_case(target):
    runner = FakeBoltz()
    assert Boltz2Backend(runner=runner).compute(ETHANOL, target)["boltz2_iptm"] == 0.7
    with pytest.raises(BackendError):
        Boltz2Backend(runner=runner).compute(Molecule("not_a_smiles"), target)


# ----- MSA handling ------------------------------------------------------------------------


def run_and_read_yaml(backend, target) -> str:
    texts = []

    def capture(inputs, out_dir):
        texts.extend(p.read_text() for p in inputs.iterdir())

    backend._runner = capture
    backend.compute_many([(ETHANOL, target)])
    return texts[0]


def test_msa_modes(target, tmp_path):
    assert "msa: empty" in run_and_read_yaml(
        Boltz2Backend(), target
    )  # default: nothing is sent out
    assert "msa:" not in run_and_read_yaml(Boltz2Backend(use_msa_server=True), target)
    (tmp_path / "X00001.a3m").write_text(">q\n" + SEQ + "\n")
    text = run_and_read_yaml(Boltz2Backend(msa_dir=tmp_path), target)
    assert f'msa: "{(tmp_path / "X00001.a3m").resolve()}"' in text


def test_missing_msa_file_and_unsafe_names_are_backend_errors(target, tmp_path):
    out = Boltz2Backend(msa_dir=tmp_path, runner=FakeBoltz()).compute_many([(ETHANOL, target)])
    assert isinstance(out[0], BackendError) and "no MSA file" in str(out[0])
    sneaky = Target("../../etc/passwd", sequence=SEQ)
    out = Boltz2Backend(msa_dir=tmp_path, runner=FakeBoltz()).compute_many([(ETHANOL, sneaky)])
    assert isinstance(out[0], BackendError) and "cannot be used as an MSA file name" in str(out[0])


# ----- the real subprocess runner ------------------------------------------------------------


@pytest.fixture
def captured_run(monkeypatch):
    seen = {}

    def fake_run(cmd, check):
        seen["cmd"], seen["check"] = cmd, check
        return subprocess.CompletedProcess(cmd, seen.get("returncode", 0))

    monkeypatch.setattr(boltz2.subprocess, "run", fake_run)
    return seen


def test_subprocess_command_line(captured_run, tmp_path):
    backend = Boltz2Backend(
        command="/opt/boltz_env/bin/boltz",
        accelerator="cpu",
        devices=2,
        diffusion_samples=3,
        seed=7,
        weights_cache=tmp_path / "w",
        use_msa_server=True,
        extra_args=["--recycling_steps", "5"],
    )
    backend._subprocess_runner(tmp_path / "inputs", tmp_path / "out")
    cmd = captured_run["cmd"]
    assert cmd[:3] == ["/opt/boltz_env/bin/boltz", "predict", str(tmp_path / "inputs")]
    flags = dict(zip(cmd[3::2], cmd[4::2], strict=False))
    assert flags["--out_dir"] == str(tmp_path / "out")
    assert (flags["--accelerator"], flags["--devices"]) == ("cpu", "2")
    assert (flags["--diffusion_samples"], flags["--seed"]) == ("3", "7")
    assert flags["--cache"] == str(tmp_path / "w")
    assert "--use_msa_server" in cmd and cmd[-2:] == ["--recycling_steps", "5"]
    assert captured_run["check"] is False  # we report the exit code ourselves


def test_default_command_line_is_minimal(captured_run, tmp_path):
    Boltz2Backend()._subprocess_runner(tmp_path / "i", tmp_path / "o")
    cmd = captured_run["cmd"]
    assert "--use_msa_server" not in cmd and "--cache" not in cmd
    assert cmd[:2] == ["boltz", "predict"]


def test_command_with_arguments_is_split():
    assert Boltz2Backend(command="python -m boltz").command == ("python", "-m", "boltz")
    assert Boltz2Backend(command=["/a b/boltz"]).command == ("/a b/boltz",)


def test_failed_boltz_run_is_a_runtime_error_not_a_cached_failure(captured_run, tmp_path):
    captured_run["returncode"] = 1
    with pytest.raises(RuntimeError, match="exited with code 1"):
        Boltz2Backend()._subprocess_runner(tmp_path, tmp_path)
    assert not issubclass(RuntimeError, BackendError)


def test_missing_executable_explains_the_separate_venv(monkeypatch, tmp_path):
    def missing(cmd, check):
        raise FileNotFoundError(cmd[0])

    monkeypatch.setattr(boltz2.subprocess, "run", missing)
    with pytest.raises(BackendUnavailable, match="own virtualenv"):
        Boltz2Backend(command="/nope/boltz")._subprocess_runner(tmp_path, tmp_path)


def test_availability_depends_on_the_executable(monkeypatch):
    monkeypatch.setattr(boltz2.shutil, "which", lambda name: None)
    assert not Boltz2Backend.availability().ok
    monkeypatch.setattr(boltz2.shutil, "which", lambda name: "/usr/bin/boltz")
    assert Boltz2Backend.availability().ok


def test_metadata_fingerprint_and_validation():
    backend = Boltz2Backend()
    assert (backend.name, backend.layer, backend.scope) == ("boltz2", "biology", "pair")
    assert backend.needs_molecule and backend.needs_target
    backend.check_names()
    base = backend.fingerprint
    assert base == Boltz2Backend(command="/other/boltz", accelerator="cpu", devices=4).fingerprint
    assert base == Boltz2Backend(weights_cache="/x", workdir="/y").fingerprint
    for change in (
        {"diffusion_samples": 3},
        {"seed": 1},
        {"use_msa_server": True},
        {"msa_dir": "/msa"},
        {"extra_args": ["--recycling_steps", "9"]},
    ):
        assert base != Boltz2Backend(**change).fingerprint
    for bad in ({"accelerator": "tpu"}, {"devices": 0}, {"diffusion_samples": 0}, {"command": ""}):
        with pytest.raises(ValueError):
            Boltz2Backend(**bad)


# --- prepare(): Boltz downloads its weights itself, so parallel workers need them supplied -----


def test_prepare_is_not_ready_when_the_first_predict_would_download(monkeypatch, tmp_path):
    import subprocess

    def forbidden(*args, **kwargs):
        raise AssertionError("prepare must not run boltz")

    monkeypatch.setattr(subprocess, "run", forbidden)
    for cache in (None, tmp_path / "missing", tmp_path):  # absent, missing, empty directory
        prepared = Boltz2Backend(weights_cache=cache).prepare()
        assert prepared.ready is False and "weights_cache=" in prepared.detail


def test_prepare_is_ready_with_supplied_weights_or_an_injected_runner(tmp_path):
    (tmp_path / "boltz2_conf.ckpt").write_bytes(b"x")
    assert Boltz2Backend(weights_cache=tmp_path).prepare().ready
    assert Boltz2Backend(runner=lambda inputs, out: None).prepare().ready


# ----- availability follows the spec's command, not PATH --------------------------------------


def test_availability_for_checks_the_configured_executable(tmp_path, monkeypatch):
    monkeypatch.setattr(boltz2.shutil, "which", lambda name: None)  # nothing on PATH
    assert not Boltz2Backend.availability().ok
    assert not Boltz2Backend.availability_for({}).ok  # no command=: same as availability()
    exe = tmp_path / "venv" / "bin" / "boltz"
    exe.parent.mkdir(parents=True)
    assert "cannot find" in Boltz2Backend.availability_for({"command": str(exe)}).detail
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o644)  # present but not executable
    assert not Boltz2Backend.availability_for({"command": str(exe)}).ok
    exe.chmod(0o755)
    ok = Boltz2Backend.availability_for({"command": f"{exe} --some-flag"})
    assert ok.ok  # an isolated venv's boltz is usable though it is not on PATH
    assert Boltz2Backend.availability_for({"command": [str(exe)]}).ok
    assert not Boltz2Backend.availability_for({"command": ""}).ok


def test_availability_for_resolves_a_bare_command_on_path(monkeypatch):
    monkeypatch.setattr(boltz2.shutil, "which", lambda name: "/usr/bin/x" if name == "x" else None)
    assert Boltz2Backend.availability_for({"command": "x predict"}).ok
    assert not Boltz2Backend.availability_for({"command": "y"}).ok
