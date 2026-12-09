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
    min_compute_capability,  # the real probes: the autouse fixture below stubs the module's names
    pair_id,
    parse_prediction,
    supported_flags,
)
from molcompat.backends.keys import molecule_key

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


# ----- GPU generation: --no_kernels ----------------------------------------------------------

HELP_WITH_KERNELS = """
 Usage: boltz predict [OPTIONS] DATA
 --out_dir  PATH  The path where to save the predictions.
 --use_msa_server  Whether to use the MMSeqs2 server for MSA generation.
 --no_kernels      Whether to disable the kernels. Default False
"""
HELP_WITHOUT_KERNELS = HELP_WITH_KERNELS.replace("--no_kernels", "--other_option")


def completed(stdout="", returncode=0):
    return subprocess.CompletedProcess([], returncode, stdout=stdout, stderr="")


def test_supported_flags_reads_the_help_of_this_boltz():
    seen = {}

    def fake_run(cmd, **kwargs):
        seen["cmd"] = cmd
        return completed(HELP_WITH_KERNELS)

    flags = supported_flags(("/venv/bin/boltz",), run=fake_run)
    assert seen["cmd"] == ["/venv/bin/boltz", "predict", "--help"]
    assert {"--out_dir", "--use_msa_server", "--no_kernels"} <= flags


def test_supported_flags_is_none_when_the_help_cannot_be_read():
    def missing(cmd, **kwargs):
        raise FileNotFoundError(cmd[0])

    assert supported_flags(("boltz",), run=missing) is None
    assert supported_flags(("boltz",), run=lambda cmd, **kw: completed("x", 2)) is None


def smi(*capabilities):
    text = "\n".join(f"{i}, {cap}" for i, cap in enumerate(capabilities))
    return lambda cmd, **kwargs: completed(text)


def test_min_compute_capability_of_a_dual_t4_and_a_mixed_box():
    assert min_compute_capability({}, run=smi("7.5", "7.5")) == (7, 5)
    assert min_compute_capability({}, run=smi("8.0", "7.5")) == (7, 5)
    assert min_compute_capability({}, run=smi("9.0")) == (9, 0)


def test_min_compute_capability_honours_cuda_visible_devices():
    run = smi("7.5", "8.0")
    assert min_compute_capability({"CUDA_VISIBLE_DEVICES": "1"}, run=run) == (8, 0)
    assert min_compute_capability({"CUDA_VISIBLE_DEVICES": "0,1"}, run=run) == (7, 5)
    assert min_compute_capability({"CUDA_VISIBLE_DEVICES": "-1"}, run=run) is None


def test_min_compute_capability_is_none_without_a_readable_gpu():
    def missing(cmd, **kwargs):
        raise FileNotFoundError("nvidia-smi")

    assert min_compute_capability({}, run=missing) is None
    assert min_compute_capability({}, run=lambda cmd, **kw: completed("", 9)) is None
    assert min_compute_capability({}, run=lambda cmd, **kw: completed("N/A")) is None


@pytest.fixture(autouse=True)
def no_hardware_probes(monkeypatch):
    """The command-line tests must not depend on the machine running them: with ``no_kernels``
    on auto the backend asks ``boltz predict --help`` and ``nvidia-smi``; here neither answers."""
    monkeypatch.setattr(boltz2, "supported_flags", lambda command: None)
    monkeypatch.setattr(boltz2, "min_compute_capability", lambda *a, **k: None)


@pytest.fixture
def hardware(monkeypatch, no_hardware_probes):
    """Pretend ``boltz predict --help`` and the GPU generation; returns the call counters."""
    state = {"flags": None, "capability": None, "help_calls": 0}

    def flags(command):
        state["help_calls"] += 1
        return state["flags"]

    monkeypatch.setattr(boltz2, "supported_flags", flags)
    monkeypatch.setattr(boltz2, "min_compute_capability", lambda *a, **k: state["capability"])
    return state


def command_line(captured_run, tmp_path, **options):
    Boltz2Backend(**options)._subprocess_runner(tmp_path / "i", tmp_path / "o")
    return captured_run["cmd"]


def test_t4_gets_no_kernels_when_this_boltz_knows_the_flag(captured_run, hardware, tmp_path):
    hardware.update(flags=frozenset({"--no_kernels"}), capability=(7, 5))
    assert "--no_kernels" in command_line(captured_run, tmp_path)


def test_ampere_and_newer_keep_the_kernels(captured_run, hardware, tmp_path):
    hardware.update(flags=frozenset({"--no_kernels"}), capability=(8, 0))
    assert "--no_kernels" not in command_line(captured_run, tmp_path)
    hardware.update(capability=(9, 0))
    assert "--no_kernels" not in command_line(captured_run, tmp_path)


def test_auto_never_guesses(captured_run, hardware, tmp_path):
    """Unknown GPU, unreadable help, a boltz without the flag, or the CPU: nothing is added."""
    hardware.update(flags=frozenset({"--no_kernels"}), capability=None)
    assert "--no_kernels" not in command_line(captured_run, tmp_path)
    hardware.update(flags=None, capability=(7, 5))
    assert "--no_kernels" not in command_line(captured_run, tmp_path)
    hardware.update(flags=frozenset({"--out_dir"}), capability=(7, 5))
    assert "--no_kernels" not in command_line(captured_run, tmp_path)
    hardware.update(flags=frozenset({"--no_kernels"}), capability=(7, 5))
    assert "--no_kernels" not in command_line(captured_run, tmp_path, accelerator="cpu")


def test_no_kernels_can_be_forced_or_forbidden(captured_run, hardware, tmp_path, caplog):
    hardware.update(flags=frozenset({"--no_kernels"}), capability=(9, 0))
    assert "--no_kernels" in command_line(captured_run, tmp_path, no_kernels=True)
    hardware.update(capability=(7, 5))
    assert "--no_kernels" not in command_line(captured_run, tmp_path, no_kernels=False)
    hardware.update(flags=frozenset({"--out_dir"}))  # a boltz that would reject the flag
    with caplog.at_level("WARNING"):
        assert "--no_kernels" not in command_line(captured_run, tmp_path, no_kernels=True)
    assert "does not list --no_kernels" in caplog.text
    hardware.update(flags=None)  # help unreadable: an explicit request is honoured
    assert "--no_kernels" in command_line(captured_run, tmp_path, no_kernels=True)


def test_no_kernels_is_not_added_twice_and_asked_once(captured_run, hardware, tmp_path):
    hardware.update(flags=frozenset({"--no_kernels"}), capability=(7, 5))
    cmd = command_line(captured_run, tmp_path, extra_args=["--no_kernels"])
    assert cmd.count("--no_kernels") == 1  # already requested by hand: not duplicated
    assert hardware["help_calls"] == 0
    backend = Boltz2Backend()
    backend._subprocess_runner(tmp_path / "i", tmp_path / "o")
    backend._subprocess_runner(tmp_path / "i", tmp_path / "o")
    assert hardware["help_calls"] == 1  # the help is read once per backend, not once per batch


def test_no_kernels_does_not_change_the_cache_fingerprint():
    assert Boltz2Backend(no_kernels=True).fingerprint == Boltz2Backend().fingerprint


# ----- one MSA per target --------------------------------------------------------------------

MSA_TEXT = "key,sequence\n101," + SEQ + "\n"
LIGANDS = [Molecule("CCO"), Molecule("CCN"), Molecule("CCC")]


class FakeBoltzMsa(FakeBoltz):
    """As FakeBoltz, and, like boltz with --use_msa_server, writes the MSA it fetched for every
    yaml that has no ``msa:`` line: <out>/boltz_results_<inputs>/msa/<record>_0.csv."""

    def __init__(self, *, write_msa=True, **kwargs):
        super().__init__(**kwargs)
        self.write_msa = write_msa
        self.yamls: list[dict[str, str]] = []  # per call: yaml name -> text

    def __call__(self, inputs, out_dir):
        super().__call__(inputs, out_dir)
        texts = {p.name: p.read_text() for p in inputs.iterdir()}
        self.yamls.append(texts)
        if not self.write_msa:
            return
        folder = out_dir / f"boltz_results_{inputs.name}" / "msa"
        for name, text in texts.items():
            if "msa:" not in text:
                folder.mkdir(parents=True, exist_ok=True)
                (folder / f"{name.removesuffix('.yaml')}_0.csv").write_text(MSA_TEXT)


def msa_lines(texts):
    return [line.strip() for text in texts.values() for line in text.splitlines() if "msa:" in line]


def test_server_msa_is_fetched_once_per_target_and_reused(target):
    fake = FakeBoltzMsa()
    backend = Boltz2Backend(use_msa_server=True, runner=fake)
    out = backend.compute_many([(m, target) for m in LIGANDS])
    assert all(isinstance(o, dict) for o in out)  # every ligand has its features
    first, second = fake.yamls
    assert len(first) == 1 and msa_lines(first) == []  # ONE seed pair asks the server
    assert len(second) == 2 and len(msa_lines(second)) == 2  # the rest reuse its MSA
    paths = {line.removeprefix("msa: ").strip('"') for line in msa_lines(second)}
    assert len(paths) == 1
    (path,) = paths
    assert path.endswith(".csv") and Path(path).read_text() == MSA_TEXT


def test_later_batches_reuse_the_collected_msa_without_a_second_wave(target):
    fake = FakeBoltzMsa()
    backend = Boltz2Backend(use_msa_server=True, runner=fake)
    backend.compute_many([(LIGANDS[0], target)])
    assert len(fake.yamls) == 1  # a lone pair is just the seed
    backend.compute_many([(m, target) for m in LIGANDS[1:]])
    assert len(fake.yamls) == 2  # one run for the whole next batch...
    assert len(msa_lines(fake.yamls[1])) == 2  # ...all with the collected MSA


def test_each_target_gets_its_own_seed():
    other = Target("OTHER", identifier="X00002", sequence=SEQ[::-1])
    t1 = Target("TOY", identifier="X00001", sequence=SEQ)
    fake = FakeBoltzMsa()
    items = [(m, t) for t in (t1, other) for m in LIGANDS[:2]]
    out = Boltz2Backend(use_msa_server=True, runner=fake).compute_many(items)
    assert all(isinstance(o, dict) for o in out)
    first, second = fake.yamls
    assert len(first) == 2 and msa_lines(first) == []  # one seed per target
    assert len(second) == 2
    assert len({line for line in msa_lines(second)}) == 2  # each reuses ITS target's MSA


def test_without_the_server_there_is_one_wave_and_no_collection(target):
    fake = FakeBoltzMsa()
    Boltz2Backend(runner=fake).compute_many([(m, target) for m in LIGANDS])
    assert len(fake.yamls) == 1 and msa_lines(fake.yamls[0]) == ["msa: empty"] * 3


def test_missing_msa_output_falls_back_to_the_server_for_the_rest_and_warns(target, caplog):
    fake = FakeBoltzMsa(write_msa=False)  # boltz laid its output out differently than assumed
    backend = Boltz2Backend(use_msa_server=True, runner=fake)
    with caplog.at_level("WARNING"):
        out = backend.compute_many([(m, target) for m in LIGANDS])
    assert all(isinstance(o, dict) for o in out)  # correct results, only slower
    assert [len(y) for y in fake.yamls] == [1, 2]
    assert msa_lines(fake.yamls[1]) == []  # the second wave asks the server itself
    assert "no MSA could be collected for 2 pair" in caplog.text


def test_msa_dir_with_the_server_saves_the_collected_msa_for_later_runs(target, tmp_path):
    fake = FakeBoltzMsa()
    msa_dir = tmp_path / "msas"
    Boltz2Backend(use_msa_server=True, msa_dir=msa_dir, runner=fake).compute_many(
        [(m, target) for m in LIGANDS]
    )
    assert (msa_dir / "X00001.csv").read_text() == MSA_TEXT
    assert [p.name for p in msa_dir.iterdir()] == ["X00001.csv"]  # no .part leftovers
    again = FakeBoltzMsa()  # a new process, even with the server off: the file is found
    Boltz2Backend(msa_dir=msa_dir, runner=again).compute_many([(m, target) for m in LIGANDS])
    assert len(again.yamls) == 1 and len(msa_lines(again.yamls[0])) == 3
    assert all("X00001.csv" in line for line in msa_lines(again.yamls[0]))


def test_msa_dir_accepts_csv_as_well_as_a3m(target, tmp_path):
    (tmp_path / "X00001.csv").write_text(MSA_TEXT)
    text = run_and_read_yaml(Boltz2Backend(msa_dir=tmp_path), target)
    assert f'msa: "{(tmp_path / "X00001.csv").resolve()}"' in text
    (tmp_path / "X00001.a3m").write_text(">q\n" + SEQ + "\n")  # .a3m is preferred when both exist
    assert "X00001.a3m" in run_and_read_yaml(Boltz2Backend(msa_dir=tmp_path), target)


def test_unsafe_target_names_are_never_written_into_msa_dir(tmp_path):
    sneaky = Target("../../etc/passwd", sequence=SEQ)
    out = Boltz2Backend(use_msa_server=True, msa_dir=tmp_path, runner=FakeBoltzMsa()).compute_many(
        [(ETHANOL, sneaky)]
    )
    assert isinstance(out[0], BackendError) and not list(tmp_path.iterdir())


def test_the_private_msa_store_goes_away_with_the_backend(target):
    import gc

    backend = Boltz2Backend(use_msa_server=True, runner=FakeBoltzMsa())
    backend.compute_many([(m, target) for m in LIGANDS])
    store = backend._store
    assert store is not None and store.is_dir() and any(store.iterdir())
    del backend
    gc.collect()
    assert not store.exists()


def test_workdir_keeps_both_waves_for_debugging(target, tmp_path):
    fake = FakeBoltzMsa()
    Boltz2Backend(use_msa_server=True, workdir=tmp_path / "w", runner=fake).compute_many(
        [(m, target) for m in LIGANDS]
    )
    assert (tmp_path / "w" / "inputs").is_dir()
    assert (tmp_path / "w" / "second_wave" / "inputs").is_dir()
    assert (tmp_path / "w" / "msa").is_dir()  # the collected MSA lives next to them


def test_a_failed_seed_does_not_block_the_other_pairs(target):
    """The seed's prediction is missing (a BackendError for that pair) but its MSA exists."""
    seed_id = pair_id(molecule_key(LIGANDS[0]), target.key)
    fake = FakeBoltzMsa(skip=[seed_id])
    out = Boltz2Backend(use_msa_server=True, runner=fake).compute_many(
        [(m, target) for m in LIGANDS]
    )
    assert isinstance(out[0], BackendError)
    assert isinstance(out[1], dict) and isinstance(out[2], dict)
    assert len(msa_lines(fake.yamls[1])) == 2  # the others still got the seed's MSA


def test_server_flag_only_on_runs_that_need_it(monkeypatch, target, tmp_path):
    """Through the real command line: --use_msa_server for the seed run, not for the second."""
    commands = []

    def fake_run(cmd, **kwargs):
        commands.append(list(cmd))
        inputs, out_dir = Path(cmd[2]), Path(cmd[cmd.index("--out_dir") + 1])
        FakeBoltzMsa()(inputs, out_dir)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(boltz2.subprocess, "run", fake_run)
    out = Boltz2Backend(use_msa_server=True).compute_many([(m, target) for m in LIGANDS])
    assert all(isinstance(o, dict) for o in out)
    assert len(commands) == 2
    assert "--use_msa_server" in commands[0] and "--use_msa_server" not in commands[1]


# ----- MSA discovery: any layout under the seed run's output, validated, and always logged ------


class FakeBoltzMsaAt(FakeBoltz):
    """As ``FakeBoltzMsa`` but the server's MSA lands wherever ``place(out_dir, inputs, record)``
    puts it, to try layouts other than the one boltz 2.0.x is believed to use."""

    def __init__(self, place, **kwargs):
        super().__init__(**kwargs)
        self.place = place
        self.yamls: list[dict[str, str]] = []

    def __call__(self, inputs, out_dir):
        super().__call__(inputs, out_dir)
        texts = {p.name: p.read_text() for p in inputs.iterdir()}
        self.yamls.append(texts)
        for name, text in texts.items():
            if "msa:" not in text:
                self.place(out_dir, inputs, name.removesuffix(".yaml"))


def collected_run(place, target, **options):
    """Run the three ligands through a server-mode backend whose fake boltz puts its MSA with
    ``place``; returns (the fake, the backend, the outcomes)."""
    fake = FakeBoltzMsaAt(place)
    backend = Boltz2Backend(use_msa_server=True, runner=fake, **options)
    return fake, backend, backend.compute_many([(m, target) for m in LIGANDS])


def at(*parts, text=MSA_TEXT):
    def place(out_dir, inputs, record):
        path = out_dir.joinpath(*(p.format(record=record, inputs=inputs.name) for p in parts))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    return place


@pytest.mark.parametrize(
    "layout",
    [
        ("boltz_results_{inputs}", "msa", "{record}_0.csv"),  # the documented one
        ("boltz_results_{inputs}", "msa", "deeper", "still", "{record}_0.csv"),
        ("boltz_results_{inputs}", "{record}_0.csv"),  # not in an ``msa`` folder
        ("elsewhere", "{record}.a3m"),  # outside boltz_results_<inputs> altogether
        ("boltz_results_{inputs}", "msa", "{record}", "0.csv"),  # a folder named after the record
    ],
)
def test_the_msa_is_found_wherever_boltz_put_it_below_the_run_output(layout, target):
    text = ">q\n" + SEQ + "\n" if layout[-1].endswith(".a3m") else MSA_TEXT
    fake, _, out = collected_run(at(*layout, text=text), target)
    assert all(isinstance(o, dict) for o in out)
    assert [len(y) for y in fake.yamls] == [1, 2]
    second = fake.yamls[1]
    assert len(msa_lines(second)) == 2  # both reuse it: no server call for them
    (path,) = {line.removeprefix("msa: ").strip('"') for line in msa_lines(second)}
    assert Path(path).read_text() == text


def test_the_most_specific_file_wins_and_other_records_msas_are_never_taken(target):
    def place(out_dir, inputs, record):
        results = out_dir / f"boltz_results_{inputs.name}"
        (results / "msa").mkdir(parents=True)
        (results / "msa" / f"{record}_0.csv").write_text(MSA_TEXT)
        (results / f"{record}_elsewhere.csv").write_text("key,sequence\n7,WRONG\n")
        (results / "msa" / "pair_0123456789abcdef_0.csv").write_text("key,sequence\n8,OTHER\n")

    fake, backend, _ = collected_run(place, target)  # the private MSA store lives with it
    (path,) = {line.removeprefix("msa: ").strip('"') for line in msa_lines(fake.yamls[1])}
    assert Path(path).read_text() == MSA_TEXT
    assert backend is not None


@pytest.mark.parametrize(
    "text",
    [
        "",  # empty
        "key,sequence\n",  # header only: no sequences
        "id,seq\n1,AAA\n",  # not the columns boltz reads
        "#443\t1\n>101\nAAA\n",  # raw ColabFold a3m header boltz would choke on
        "just some log text\nmore text\n",
    ],
)
def test_a_file_that_is_not_an_msa_is_never_handed_to_boltz(text, target, caplog):
    with caplog.at_level("WARNING"):
        fake, _, out = collected_run(
            at("boltz_results_{inputs}", "msa", "{record}_0.csv", text=text), target
        )
    assert all(isinstance(o, dict) for o in out)  # still correct, just slower
    assert msa_lines(fake.yamls[1]) == []  # the rest ask the server themselves
    assert "MSA reuse FAILED" in caplog.text


@pytest.mark.parametrize(
    ("name", "text", "expected"),
    [
        ("a.csv", "key,sequence\n101,AAA\n", True),
        ("a.csv", "sequence,key\nAAA,101\n", True),  # column order does not matter to boltz
        ("a.csv", "\n\nkey,sequence\n\n101,AAA\n", True),  # blank lines are skipped
        ("a.csv", "key,sequence\n", False),
        ("a.csv", "key,sequence,extra\n1,A,B\n", False),
        ("a.a3m", ">101\nAAA\n", True),
        ("a.a3m", ">101\n>102\nAAA\n", False),
        ("a.a3m", "AAA\n>x\n", False),
        ("a.a3m", ">only a header\n", False),
    ],
)
def test_looks_like_msa_reads_only_the_start_of_the_file(tmp_path, name, text, expected):
    path = tmp_path / name
    path.write_text(text)
    assert boltz2.looks_like_msa(path) is expected
    assert boltz2.looks_like_msa(tmp_path / "missing.csv") is False


def test_a_successful_collection_is_logged_with_its_source(target, caplog):
    with caplog.at_level("INFO", logger=boltz2.log.name):
        collected_run(at("boltz_results_{inputs}", "msa", "{record}_0.csv"), target)
    text = caplog.text
    assert "collected the MSA of target 'TOY'" in text
    assert "MSA reuse OK for target 'TOY'" in text and "collected earlier by this process" in text
    assert "MSA reuse FAILED" not in text


def test_a_failed_collection_names_the_directory_and_what_is_in_it(target, caplog):
    def place(out_dir, inputs, record):  # a layout nothing matches: no record id in any name
        path = out_dir / "boltz_results_inputs" / "mystery" / "alignment.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(MSA_TEXT)

    with caplog.at_level("WARNING", logger=boltz2.log.name):
        collected_run(place, target)
    warning = next(r.getMessage() for r in caplog.records if "MSA reuse FAILED" in r.getMessage())
    assert "mystery/alignment.csv" in warning  # what the output holds, so the layout can be fixed
    assert "--boltz-msa-dir" in warning and "X00001.a3m" in warning
    assert "no MSA could be collected for 2 pair" in caplog.text  # and the fallback is announced


def test_a_collection_that_keeps_failing_is_reported_once_per_target_not_per_pair(target, caplog):
    fake = FakeBoltzMsa(write_msa=False)
    backend = Boltz2Backend(use_msa_server=True, runner=fake)
    with caplog.at_level("WARNING", logger=boltz2.log.name):
        backend.compute_many([(m, target) for m in LIGANDS])
        backend.compute_many([(Molecule("CCCC"), target), (Molecule("CCCCC"), target)])
    assert sum("MSA reuse FAILED" in r.getMessage() for r in caplog.records) == 1


def test_msa_dir_reuse_is_logged_once_per_target(target, tmp_path, caplog):
    (tmp_path / "X00001.csv").write_text(MSA_TEXT)
    backend = Boltz2Backend(use_msa_server=True, msa_dir=tmp_path, runner=FakeBoltzMsa())
    with caplog.at_level("INFO", logger=boltz2.log.name):
        backend.compute_many([(m, target) for m in LIGANDS])
        backend.compute_many([(m, target) for m in LIGANDS])
    lines = [r.getMessage() for r in caplog.records if "MSA reuse OK" in r.getMessage()]
    assert len(lines) == 1 and "found in msa_dir" in lines[0]


def test_a_second_process_reads_the_msa_the_first_one_collected(target, tmp_path):
    """One process per GPU: the seed process collects into the shared ``msa_dir``; a process
    started afterwards (a new backend, as in a new worker) asks the server for nothing."""
    seed = FakeBoltzMsa()
    Boltz2Backend(use_msa_server=True, msa_dir=tmp_path, runner=seed).compute_many(
        [(LIGANDS[0], target)]
    )
    assert [len(y) for y in seed.yamls] == [1] and msa_lines(seed.yamls[0]) == []
    worker = FakeBoltzMsa()
    out = Boltz2Backend(use_msa_server=True, msa_dir=tmp_path, runner=worker).compute_many(
        [(m, target) for m in LIGANDS[1:]]
    )
    assert all(isinstance(o, dict) for o in out)
    assert [len(y) for y in worker.yamls] == [2]  # ONE run, every pair already has its MSA
    assert len(msa_lines(worker.yamls[0])) == 2


# ----- a failed batch: pair by pair, only then -------------------------------------------------


class FlakyBoltz(FakeBoltz):
    """Fails (``BoltzRunFailed``) when a run holds more than ``max_pairs`` pairs or any ``poison``
    record. Before failing it writes the predictions of the ``partial`` records, as a run that
    crashed half way would have."""

    def __init__(self, *, max_pairs=10**6, poison=(), partial=(), **kwargs):
        super().__init__(**kwargs)
        self.max_pairs, self.poison, self.partial = max_pairs, set(poison), set(partial)

    def __call__(self, inputs, out_dir):
        records = [p.name.removesuffix(".yaml") for p in sorted(inputs.iterdir())]
        if len(records) > self.max_pairs or self.poison & set(records):
            self.calls.append((inputs, [f"{r}.yaml" for r in records]))
            for record in records:
                if record in self.partial:
                    root = out_dir / f"boltz_results_{inputs.name}" / "predictions"
                    write_prediction(root, record, AFFINITY, CONFIDENCE)
            raise boltz2.BoltzRunFailed(1)
        super().__call__(inputs, out_dir)


def record(molecule, target):
    return pair_id(molecule_key(molecule), target.key)


def sizes(fake):
    return [len(names) for _, names in fake.calls]


def test_a_failed_batch_is_re_run_pair_by_pair_and_every_pair_gets_its_features(target, caplog):
    fake = FlakyBoltz(max_pairs=1)
    items = [(m, target) for m in LIGANDS]
    with caplog.at_level("WARNING", logger=boltz2.log.name):
        out = Boltz2Backend(runner=fake).compute_many(items)
    assert all(isinstance(o, dict) for o in out)
    assert sizes(fake) == [3, 1, 1, 1]  # the batch once, then each pair alone
    assert (
        "failed on a batch of 3 pairs" in caplog.text
        and "0 pair(s) read from the failed run" in caplog.text
    )


def test_what_a_crashed_run_already_wrote_is_kept_and_not_re_run(target):
    done = record(LIGANDS[0], target)
    fake = FlakyBoltz(max_pairs=1, partial={done})
    out = Boltz2Backend(runner=fake).compute_many([(m, target) for m in LIGANDS])
    assert all(isinstance(o, dict) for o in out)
    assert sizes(fake) == [3, 1, 1]  # only the two pairs without a prediction ran again
    assert all(done + ".yaml" not in names for _, names in fake.calls[1:])


def test_a_pair_that_fails_alone_is_its_own_cached_failure_when_the_others_ran(target):
    bad = record(LIGANDS[1], target)
    fake = FlakyBoltz(poison={bad})
    out = Boltz2Backend(runner=fake).compute_many([(m, target) for m in LIGANDS])
    assert isinstance(out[0], dict) and isinstance(out[2], dict)
    assert isinstance(out[1], BackendError)  # cached by precompute as that pair's failure
    assert "for this pair alone" in str(out[1]) and "exited with code 1" in str(out[1])
    assert sizes(fake) == [3, 1, 1, 1]


def test_when_nothing_runs_the_environment_is_at_fault_and_nothing_is_cached(target):
    fake = FlakyBoltz(max_pairs=0)  # every run fails: no weights, a broken install...
    items = [(m, target) for m in [*LIGANDS, Molecule("CCCC"), Molecule("CCCCC")]]
    with pytest.raises(boltz2.BoltzRunFailed, match="exited with code 1"):
        Boltz2Backend(runner=fake).compute_many(items)
    assert sizes(fake) == [5] + [1] * boltz2.FALLBACK_GIVE_UP  # gave up, did not try all five
    assert not issubclass(boltz2.BoltzRunFailed, BackendError)


def test_a_lone_pair_that_fails_has_no_fallback_and_raises(target):
    fake = FlakyBoltz(max_pairs=0)
    with pytest.raises(boltz2.BoltzRunFailed):
        Boltz2Backend(runner=fake).compute_many([(ETHANOL, target)])
    assert sizes(fake) == [1]


def test_a_batch_that_ran_is_never_re_run_even_when_a_pair_has_no_output(target):
    """Boltz skips an input it cannot process and still exits 0: that is a cached per-pair failure,
    not a reason to start the pair-by-pair fallback (which is for failed runs only)."""
    skipped = record(LIGANDS[1], target)
    fake = FakeBoltz(skip={skipped})
    out = Boltz2Backend(runner=fake).compute_many([(m, target) for m in LIGANDS])
    assert len(fake.calls) == 1
    assert isinstance(out[1], BackendError) and isinstance(out[0], dict)


def test_a_missing_executable_is_not_retried_pair_by_pair(target):
    calls = []

    def runner(inputs, out_dir):
        calls.append(inputs)
        raise BackendUnavailable("no boltz here")

    with pytest.raises(BackendUnavailable):
        Boltz2Backend(runner=runner).compute_many([(m, target) for m in LIGANDS])
    assert len(calls) == 1


def test_a_failed_first_wave_keeps_the_msas_it_wrote_and_the_retries_use_them():
    """Two targets, so the first run holds both seeds. It writes both MSAs and crashes before any
    prediction: the pair-by-pair retry hands each seed the MSA that exists by now instead of
    asking the server a second time, and the later pairs reuse it as usual."""
    t1 = Target("TOY", identifier="X00001", sequence=SEQ)
    t2 = Target("OTHER", identifier="X00002", sequence=SEQ[::-1])

    class CrashAfterMsa(FakeBoltzMsa):
        crashed = False

        def __call__(self, inputs, out_dir):
            names = sorted(p.name for p in inputs.iterdir())
            if len(names) > 1 and not self.crashed:
                self.crashed = True
                self.yamls.append({n: (inputs / n).read_text() for n in names})
                folder = out_dir / f"boltz_results_{inputs.name}" / "msa"
                folder.mkdir(parents=True)
                for name in names:
                    (folder / f"{name.removesuffix('.yaml')}_0.csv").write_text(MSA_TEXT)
                raise boltz2.BoltzRunFailed(1)
            super().__call__(inputs, out_dir)

    fake = CrashAfterMsa()
    items = [(LIGANDS[0], t1), (LIGANDS[0], t2), (LIGANDS[1], t1), (LIGANDS[1], t2)]
    out = Boltz2Backend(use_msa_server=True, runner=fake).compute_many(items)
    assert all(isinstance(o, dict) for o in out)
    crashed, *after = fake.yamls
    assert len(crashed) == 2 and msa_lines(crashed) == []  # both seeds asked the server
    assert [len(y) for y in after] == [1, 1, 2]  # each seed alone, then the later pairs together
    assert all(len(msa_lines(y)) == len(y) for y in after)  # nothing asked the server again


def test_the_pair_by_pair_fallback_gives_up_after_a_few_failures_not_after_all_of_them(target):
    """The cost of finding out that the environment is broken is bounded by FALLBACK_GIVE_UP."""
    assert boltz2.FALLBACK_GIVE_UP == 3
    fake = FlakyBoltz(max_pairs=0)
    items = [(Molecule("C" * n), target) for n in range(1, 21)]
    with pytest.raises(boltz2.BoltzRunFailed):
        Boltz2Backend(runner=fake).compute_many(items)
    assert len(fake.calls) == 1 + boltz2.FALLBACK_GIVE_UP


# ----- needs_seed: when ONE pair must run before parallel workers start --------------------------


def test_seed_first_when_the_server_supplies_the_msa_or_the_weights_are_not_there(tmp_path):
    assert Boltz2Backend(use_msa_server=True, runner=FakeBoltz()).needs_seed()  # one MSA fetch
    assert Boltz2Backend().needs_seed()  # the first predict would download the weights
    weights = tmp_path / "weights"
    weights.mkdir()
    (weights / "boltz2_aff.ckpt").write_text("x")
    assert not Boltz2Backend(weights_cache=weights).needs_seed()  # supplied: nothing to fetch
    assert Boltz2Backend(weights_cache=weights, use_msa_server=True).needs_seed()  # MSA still
    assert not Boltz2Backend(runner=FakeBoltz()).needs_seed()  # injected runner, no server
    assert not Boltz2Backend(weights_cache=tmp_path / "missing", runner=FakeBoltz()).needs_seed()


def test_needs_seed_has_no_side_effects(tmp_path):
    backend = Boltz2Backend(use_msa_server=True, msa_dir=tmp_path / "not-yet")
    backend.needs_seed()
    backend.prepare()
    assert not (tmp_path / "not-yet").exists()  # a dry run may ask; nothing is created
