"""Boltz-2 protein-ligand affinity + co-folding confidence, driven through the ``boltz`` CLI.

Why a subprocess and not ``import boltz``: Boltz pins ``numpy<2``, ``scipy==1.13.1``,
``pytorch-lightning==2.5.0`` and more (checked against boltz 2.0.3). Installing it into a Kaggle
notebook would downgrade the preinstalled scientific stack. Install it in its own virtualenv and
point ``command`` at that environment's ``boltz`` executable::

    python -m venv /kaggle/working/boltz_env
    /kaggle/working/boltz_env/bin/pip install boltz
    molcompat features precompute --backend boltz2:command=/kaggle/working/boltz_env/bin/boltz ...

One ``boltz predict`` process handles a whole batch of pairs (``compute_many``), so the model is
loaded once per batch rather than once per pair.

Inputs/outputs follow the boltz 2.0.3 source: a directory of ``.yaml`` files (one protein chain
``A`` + one ligand chain ``B`` with an ``affinity`` property), results in
``<out>/boltz_results_<inputs dir>/predictions/<id>/{affinity,confidence}_*.json``.

Privacy: MSAs are NOT computed by default (``msa: empty``, single-sequence mode, which Boltz
itself warns is suboptimal). ``use_msa_server=True`` sends the target sequence to the public
ColabFold server; ``msa_dir`` supplies precomputed ``<identifier or name>.a3m`` files instead.
"""

import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import tempfile
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

from molcompat.backends.base import (
    Availability,
    BackendError,
    BackendUnavailable,
    FeatureBackend,
    Item,
    Outcome,
    Preparation,
)
from molcompat.backends.keys import molecule_key
from molcompat.molecule import Molecule
from molcompat.target import Target

PROTEIN_CHAIN = "A"
LIGAND_CHAIN = "B"
INPUTS_DIR = "inputs"  # no dot: boltz names its results folder after ``Path(data).stem``

#: Output keys we require, by file. ``affinity_pred_value`` is Boltz's raw regression output
#: (per the Boltz docs a log10(IC50 in uM)-like value, lower = tighter); we do not convert it.
AFFINITY_KEYS = {
    "boltz2_affinity_pred_value": "affinity_pred_value",
    "boltz2_affinity_probability_binary": "affinity_probability_binary",
}
CONFIDENCE_KEYS = {
    "boltz2_confidence_score": "confidence_score",
    "boltz2_iptm": "iptm",
    "boltz2_ligand_iptm": "ligand_iptm",
    "boltz2_complex_iplddt": "complex_iplddt",
}

#: ``(inputs_dir, out_dir) -> None``: run Boltz on every yaml in ``inputs_dir``.
BoltzRunner = Callable[[Path, Path], None]


def pair_id(molecule_smiles: str, target_key: str) -> str:
    """Filesystem-safe id of a pair (hash of the canonical SMILES and target key)."""
    digest = hashlib.sha1(f"{molecule_smiles}|{target_key}".encode()).hexdigest()
    return f"pair_{digest[:16]}"


def build_input_yaml(sequence: str, smiles: str, msa: str | None) -> str:
    """Boltz-2 input for one protein + one ligand with an affinity request.

    ``msa`` is a path to an ``.a3m`` file, ``"empty"`` for single-sequence mode, or ``None`` to
    leave it unset (Boltz then needs ``--use_msa_server``). Strings are JSON-quoted, which is
    valid YAML, so SMILES backslashes and brackets are safe.
    """
    lines = [
        "version: 1",
        "sequences:",
        "  - protein:",
        f"      id: {PROTEIN_CHAIN}",
        f"      sequence: {json.dumps(sequence)}",
    ]
    if msa is not None:
        lines.append(f"      msa: {json.dumps(msa) if msa != 'empty' else 'empty'}")
    lines += [
        "  - ligand:",
        f"      id: {LIGAND_CHAIN}",
        f"      smiles: {json.dumps(smiles)}",
        "properties:",
        "  - affinity:",
        f"      binder: {LIGAND_CHAIN}",
        "",
    ]
    return "\n".join(lines)


def parse_prediction(predictions: Path, record_id: str) -> dict[str, float]:
    """Features of one finished prediction, or ``BackendError`` if Boltz produced none."""
    folder = predictions / record_id
    affinity = _load_json(folder / f"affinity_{record_id}.json")
    confidence = _load_json(folder / f"confidence_{record_id}_model_0.json")  # best-ranked model
    out: dict[str, float] = {}
    for name, key in {**AFFINITY_KEYS, **CONFIDENCE_KEYS}.items():
        source = affinity if key in AFFINITY_KEYS.values() else confidence
        if key not in source:
            raise BackendError(f"boltz output lacks {key!r}")
        value = source[key]
        if (
            isinstance(value, bool)
            or not isinstance(value, int | float)
            or not math.isfinite(value)
        ):
            raise BackendError(f"boltz output {key!r} is not a finite number: {value!r}")
        out[name] = float(value)
    return out


def _load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise BackendError(f"boltz produced no {path.name} for this pair (see the Boltz log)")
    try:
        data = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        raise BackendError(f"unreadable boltz output {path.name}: {exc}") from exc
    if not isinstance(data, dict):
        raise BackendError(f"unexpected boltz output format in {path.name}")
    return data


class Boltz2Backend(FeatureBackend):
    """Boltz-2 affinity features for each ``(molecule, target)`` pair (needs ``Target.sequence``).

    Features (``boltz2_`` prefix): ``affinity_pred_value`` (raw Boltz regression value, lower =
    tighter binding), ``affinity_probability_binary`` (probability the ligand is a binder rather
    than a decoy, in [0, 1]), and co-folding confidence ``confidence_score``, ``iptm``,
    ``ligand_iptm``, ``complex_iplddt``.

    Args:
        command: the ``boltz`` executable (path or command string); default ``"boltz"`` on PATH.
        accelerator / devices: passed through (``"gpu"``/``"cpu"``).
        diffusion_samples: structure samples per pair (the best-ranked is used).
        seed: passed to ``--seed``.
        use_msa_server / msa_dir: see the module docstring (default: no MSA, nothing leaves).
        weights_cache: ``--cache`` directory with the Boltz weights (offline Kaggle: attach them).
        extra_args: more ``boltz predict`` arguments, appended verbatim.
        workdir: keep inputs/outputs here (debugging) instead of a temporary directory.
        runner: inject a ``BoltzRunner`` instead of spawning ``boltz`` (tests).
    """

    name = "boltz2"
    layer = "biology"
    scope = "pair"
    feature_names = (*AFFINITY_KEYS, *CONFIDENCE_KEYS)

    def __init__(
        self,
        *,
        command: str | Sequence[str] = "boltz",
        accelerator: str = "gpu",
        devices: int = 1,
        diffusion_samples: int = 1,
        seed: int = 0,
        use_msa_server: bool = False,
        msa_dir: str | Path | None = None,
        weights_cache: str | Path | None = None,
        extra_args: Sequence[str] = (),
        workdir: str | Path | None = None,
        runner: BoltzRunner | None = None,
    ):
        if accelerator not in ("gpu", "cpu"):
            raise ValueError("accelerator must be 'gpu' or 'cpu'")
        if devices < 1 or diffusion_samples < 1:
            raise ValueError("devices and diffusion_samples must be >= 1")
        self.command = tuple(shlex.split(command) if isinstance(command, str) else command)
        if not self.command:
            raise ValueError("command must not be empty")
        self.accelerator = accelerator
        self.devices = devices
        self.diffusion_samples = diffusion_samples
        self.seed = seed
        self.use_msa_server = use_msa_server
        self.msa_dir = Path(msa_dir) if msa_dir is not None else None
        self.weights_cache = Path(weights_cache) if weights_cache is not None else None
        self.extra_args = tuple(extra_args)
        self.workdir = Path(workdir) if workdir is not None else None
        self._runner = runner

    @property
    def config(self) -> dict[str, Any]:
        msa = "server" if self.use_msa_server else "files" if self.msa_dir else "empty"
        return {
            "diffusion_samples": self.diffusion_samples,
            "seed": self.seed,
            "msa": msa,
            "extra_args": list(self.extra_args),
        }

    @classmethod
    def availability(cls) -> Availability:
        if shutil.which("boltz") is None:
            return Availability(
                False, "`boltz` is not on PATH; install it in its own venv and pass command="
            )
        return Availability(True, "needs weights: Internet or weights_cache=")

    @classmethod
    def availability_for(cls, options: Mapping[str, Any]) -> Availability:
        """With ``command=`` (an isolated venv's ``boltz``) the question is whether THAT
        executable runs, not whether ``boltz`` is on PATH of the notebook."""
        command = options.get("command")
        if command is None:
            return cls.availability()
        parts = shlex.split(command) if isinstance(command, str) else [str(p) for p in command]
        if not parts:
            return Availability(False, "command= is empty")
        exe = parts[0]
        if os.sep in exe or (os.altsep and os.altsep in exe):
            found = Path(exe).is_file() and os.access(exe, os.X_OK)
        else:
            found = shutil.which(exe) is not None
        if not found:
            return Availability(False, f"cannot find an executable {exe!r} (command=)")
        return Availability(True, "uses command=; needs weights: Internet or weights_cache=")

    def prepare(self) -> Preparation:
        """Boltz downloads its weights itself, inside ``boltz predict``, and offers no separate
        download step to call. Weights supplied through ``weights_cache`` are used as they are;
        otherwise the first batch downloads them, so ``ready`` is False: start ONE worker, not
        several (which would all download into the same directory at once)."""
        if self._runner is not None:
            return Preparation(True, "a runner was injected")
        cache = self.weights_cache
        if cache is not None and cache.is_dir() and any(cache.iterdir()):
            return Preparation(True, f"weights in {cache}")
        return Preparation(
            False,
            "weights are downloaded by the first `boltz predict`; pass weights_cache= (attach "
            "the weights as a Kaggle Dataset) to start parallel workers",
        )

    # ----- one batch -------------------------------------------------------------------------

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        (outcome,) = self.compute_many([(molecule, target)])
        if isinstance(outcome, BackendError):
            raise outcome
        return outcome

    def compute_many(self, items: Sequence[Item]) -> list[Outcome]:
        outcomes: list[Outcome | None] = [None] * len(items)
        jobs: dict[str, str] = {}  # record id -> yaml text (identical pairs run once)
        record_of: dict[int, str] = {}
        for i, (molecule, target) in enumerate(items):
            try:
                self.require_item(molecule, target)
                assert molecule is not None and target is not None
                if target.kind != "protein" or target.sequence is None:
                    raise BackendError(f"target {target.name!r} needs a protein sequence")
                smiles = molecule_key(molecule)
                record_id = pair_id(smiles, target.key)
                jobs.setdefault(
                    record_id, build_input_yaml(target.sequence, smiles, self._msa_for(target))
                )
                record_of[i] = record_id
            except BackendError as exc:
                outcomes[i] = exc

        results: dict[str, Outcome] = {}
        if jobs:
            results = self._run(jobs)
        for i, record_id in record_of.items():
            outcomes[i] = results[record_id]
        assert all(o is not None for o in outcomes)
        return outcomes  # type: ignore[return-value]

    def _msa_for(self, target: Target) -> str | None:
        if self.msa_dir is not None:
            name = target.identifier or target.name
            if Path(name).name != name:  # no path separators or traversal from data
                raise BackendError(f"target name {name!r} cannot be used as an MSA file name")
            candidate = self.msa_dir / f"{name}.a3m"
            if candidate.is_file():
                return str(candidate.resolve())
            raise BackendError(f"no MSA file {candidate} for target {target.name!r}")
        return None if self.use_msa_server else "empty"

    def _run(self, jobs: Mapping[str, str]) -> dict[str, Outcome]:
        runner = self._runner or self._subprocess_runner
        if self.workdir is not None:
            self.workdir.mkdir(parents=True, exist_ok=True)
            return self._run_in(Path(self.workdir), jobs, runner)
        with tempfile.TemporaryDirectory(prefix="molcompat-boltz-") as tmp:
            return self._run_in(Path(tmp), jobs, runner)

    def _run_in(
        self, base: Path, jobs: Mapping[str, str], runner: BoltzRunner
    ) -> dict[str, Outcome]:
        inputs = base / INPUTS_DIR
        out_dir = base / "out"
        inputs.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        for record_id, text in jobs.items():
            (inputs / f"{record_id}.yaml").write_text(text)
        runner(inputs, out_dir)
        predictions = out_dir / f"boltz_results_{INPUTS_DIR}" / "predictions"
        results: dict[str, Outcome] = {}
        for record_id in jobs:
            try:
                results[record_id] = parse_prediction(predictions, record_id)
            except BackendError as exc:
                results[record_id] = exc
        return results

    def _subprocess_runner(self, inputs: Path, out_dir: Path) -> None:
        cmd = [
            *self.command,
            "predict",
            str(inputs),
            "--out_dir",
            str(out_dir),
            "--accelerator",
            self.accelerator,
            "--devices",
            str(self.devices),
            "--diffusion_samples",
            str(self.diffusion_samples),
            "--seed",
            str(self.seed),
        ]
        if self.weights_cache is not None:
            cmd += ["--cache", str(self.weights_cache)]
        if self.use_msa_server:
            cmd.append("--use_msa_server")
        cmd += self.extra_args
        try:
            completed = subprocess.run(cmd, check=False)  # inherit stdout/stderr: long GPU job
        except FileNotFoundError as exc:
            raise BackendUnavailable(
                f"cannot run {self.command[0]!r}: install boltz in its own virtualenv "
                f"(`pip install boltz`) and pass command=/path/to/boltz"
            ) from exc
        if completed.returncode != 0:
            raise RuntimeError(f"`boltz predict` exited with code {completed.returncode}")
