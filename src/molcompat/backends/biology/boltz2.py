"""Boltz-2 protein-ligand affinity + co-folding confidence, driven through the ``boltz`` CLI.

Why a subprocess and not ``import boltz``: Boltz pins ``numpy<2``, ``scipy==1.13.1``,
``pytorch-lightning==2.5.0`` and more (checked against boltz 2.0.3). Installing it into a Kaggle
notebook would downgrade the preinstalled scientific stack. Install it in its own virtualenv and
point ``command`` at that environment's ``boltz`` executable::

    python -m venv /kaggle/working/boltz_env
    /kaggle/working/boltz_env/bin/pip install boltz
    molcompat features precompute --backend boltz2:command=/kaggle/working/boltz_env/bin/boltz ...

One ``boltz predict`` process handles a whole batch of pairs (``compute_many``), so the model is
loaded once per batch rather than once per pair. Only when that process FAILS (non-zero exit) of
a batch of several pairs does the backend go pair by pair: it first reads whatever the crashed run
had already finished, then re-runs only the pairs without a prediction, each alone. A pair that
fails alone while others of its batch ran is cached as that pair's failure; if nothing at all runs
(``FALLBACK_GIVE_UP`` pairs fail alone and none succeeded) the environment is at fault, the
failure is not cached and the error propagates (``BoltzRunFailed``).

Inputs/outputs follow the boltz 2.0.3 source: a directory of ``.yaml`` files (one protein chain
``A`` + one ligand chain ``B`` with an ``affinity`` property), results in
``<out>/boltz_results_<inputs dir>/predictions/<id>/{affinity,confidence}_*.json``.

Privacy: MSAs are NOT computed by default (``msa: empty``, single-sequence mode, which Boltz
itself warns is suboptimal). ``use_msa_server=True`` sends the target sequence to the public
ColabFold server; ``msa_dir`` supplies precomputed ``<identifier or name>.a3m`` / ``.csv`` files
instead.

One MSA per target: boltz asks the MSA server once per input yaml, so 120 ligands of one target
would mean 120 identical server calls. With ``use_msa_server=True`` the backend therefore sends
ONE seed pair per target to the server, collects the MSA boltz wrote for it, and gives every other
pair of that target ``msa: <that file>`` (a second ``boltz predict`` for the remaining pairs).
With ``msa_dir`` as well, the collected MSA is saved there (``<name>.csv``) and later runs find it
without any server call; several processes (one per GPU) can share one ``msa_dir``: after the
first process collected the MSA, every other one reads it instead of asking the server. The MSA is
searched recursively under the seed run's whole output directory (``find_msa_files``: ``.a3m`` /
``.csv`` files named after the record or inside a folder named after it, accepted only when their
first lines have the format boltz reads). Every outcome is logged: ``collected`` (the MSA and where
it came from), ``reusing`` (an MSA file for a target, once per target), or a WARNING when nothing
could be collected (boltz laid its output out differently than assumed; the warning lists what
the output directory holds). Then the remaining pairs fall back to the server, as before.

GPUs: boltz's cuequivariance kernels need an Ampere or newer GPU (compute capability >= 8.0). On
a T4 (7.5) the backend adds ``--no_kernels`` by itself, but only when ``boltz predict --help``
lists that flag (see ``no_kernels``); it does not change the numbers' definition, so it is not part
of the cache fingerprint.
"""

import hashlib
import json
import logging
import math
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import weakref
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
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

log = logging.getLogger(__name__)

PROTEIN_CHAIN = "A"
LIGAND_CHAIN = "B"
INPUTS_DIR = "inputs"  # no dot: boltz names its results folder after ``Path(data).stem``
SECOND_WAVE_DIR = "second_wave"  # the pairs that reuse a harvested MSA (inside the work dir)
MSA_SUFFIXES = (".a3m", ".csv")  # what a yaml ``msa:`` accepts (the server writes .csv)
#: A failed batch is retried pair by pair; stop after this many pairs failed alone with no pair of
#: the batch having run at all (then the environment, not the pairs, is broken: do not burn time).
FALLBACK_GIVE_UP = 3
LISTING_LIMIT = 12  # files named in the "no MSA found" warning

#: The flag that turns the cuequivariance kernels off, and the first GPU generation that has them.
NO_KERNELS_FLAG = "--no_kernels"
KERNELS_MIN_CAPABILITY = (8, 0)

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


def supported_flags(
    command: Sequence[str], *, run: Callable[..., Any] | None = None
) -> frozenset[str] | None:
    """Every ``--flag`` that ``<command> predict --help`` mentions, or ``None`` if it cannot be
    read (the executable is missing, or the help exits non-zero). Used so that an option is only
    passed to a boltz version that knows it. Slow-ish (imports boltz): call it once per run."""
    try:
        out = (run or subprocess.run)(
            [*command, "predict", "--help"],
            capture_output=True,
            text=True,
            timeout=300,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    # typer/rich wraps option names in boxes and ANSI codes; the bare flag text survives
    return frozenset(re.findall(r"--[A-Za-z][A-Za-z0-9_-]*", f"{out.stdout}\n{out.stderr}"))


def min_compute_capability(
    environ: Mapping[str, str] | None = None, *, run: Callable[..., Any] | None = None
) -> tuple[int, int] | None:
    """The lowest CUDA compute capability among the GPUs this process may use (``nvidia-smi``;
    ``CUDA_VISIBLE_DEVICES`` indices are honoured), e.g. ``(7, 5)`` for a T4. ``None`` when it
    cannot be told (no GPU, no ``nvidia-smi``)."""
    env = os.environ if environ is None else environ
    try:
        out = (run or subprocess.run)(
            ["nvidia-smi", "--query-gpu=index,compute_cap", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    capabilities: dict[int, tuple[int, int]] = {}
    for line in out.stdout.splitlines():
        parts = [part.strip() for part in line.split(",")]
        match = re.fullmatch(r"(\d+)\.(\d+)", parts[-1]) if len(parts) == 2 else None
        if match and parts[0].isdigit():
            capabilities[int(parts[0])] = (int(match[1]), int(match[2]))
    visible = env.get("CUDA_VISIBLE_DEVICES")
    if visible is not None:
        wanted = [v.strip() for v in visible.split(",") if v.strip() not in ("", "-1")]
        if all(v.isdigit() for v in wanted):
            capabilities = {i: c for i, c in capabilities.items() if str(i) in wanted}
    return min(capabilities.values()) if capabilities else None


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


class BoltzRunFailed(RuntimeError):
    """``boltz predict`` exited non-zero. Not a property of an input, so never cached by itself
    (see the module docstring for when a single pair's failure is recorded)."""

    def __init__(self, returncode: int):
        super().__init__(f"`boltz predict` exited with code {returncode}")
        self.returncode = returncode


def looks_like_msa(path: Path) -> bool:
    """Whether ``path`` has the start of an MSA that boltz accepts as a yaml ``msa:``: a ``.csv``
    whose header is exactly ``key,sequence`` followed by a row, or an ``.a3m`` that opens with a
    ``>`` header followed by a sequence line. Only the first two non-empty lines are read; an
    empty, truncated or foreign file is rejected, so a bad file is never handed to boltz as the
    MSA of every other pair of a target."""
    lines: list[str] = []
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                if raw.strip():
                    lines.append(raw.strip())
                if len(lines) == 2:
                    break
    except OSError:
        return False
    if len(lines) < 2:
        return False
    if path.suffix == ".csv":
        return {col.strip() for col in lines[0].split(",")} == {"key", "sequence"}
    return lines[0].startswith(">") and not lines[1].startswith(">")


def find_msa_files(root: Path, record_id: str) -> list[Path]:
    """The MSA files boltz wrote for the pair ``record_id`` (the yaml's file name) anywhere below
    ``root``, the run's output directory, best first. A file counts when it is ``.a3m`` / ``.csv``,
    ``looks_like_msa``, and either its name starts with the record id (boltz 2.0.x writes
    ``msa/<record id>_<entity>.csv``) or it sits in a folder whose name contains the id. Ranked:
    named after the record inside a folder called ``msa``, named after the record anywhere, in a
    folder named after the record; then the shallowest, then by name. Finds nothing, not an error,
    when boltz laid its output out some other way."""
    if not root.is_dir():
        return []
    ranked: list[tuple[tuple[int, int, str], Path]] = []
    for path in root.rglob("*"):
        if path.suffix not in MSA_SUFFIXES or not path.is_file():
            continue
        parts = path.relative_to(root).parts
        named = path.name.startswith(record_id)
        in_folder = any(record_id in part for part in parts[:-1])
        if not (named or in_folder) or not looks_like_msa(path):
            continue
        tier = 0 if named and path.parent.name == "msa" else 1 if named else 2
        ranked.append(((tier, len(parts), path.name), path))
    return [path for _, path in sorted(ranked)]


def _listing(root: Path, limit: int = LISTING_LIMIT) -> str:
    """A short sample of the files below ``root`` (for the 'no MSA found' warning)."""
    if not root.is_dir():
        return f"{root} does not exist"
    files = sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file())
    if not files:
        return f"{root} holds no files"
    shown = ", ".join(files[:limit])
    return f"{shown}{f' ... (+{len(files) - limit} more)' if len(files) > limit else ''}"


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


@dataclass
class _Pair:
    """One ligand-target pair of a batch; ``msa`` is the yaml ``msa:`` value (``None``: server)."""

    target: Target
    smiles: str
    msa: str | None


def target_file_stem(target: Target) -> str:
    """A filesystem-safe file name for a target (its key, hashed) in the private MSA store."""
    return "msa_" + hashlib.sha1(target.key.encode()).hexdigest()[:16]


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
            With the server, ONE MSA is fetched per target and reused for all its pairs.
        no_kernels: ``None`` (auto) passes ``--no_kernels`` on GPUs older than Ampere (compute
            capability < 8.0, e.g. a T4) when this boltz lists the flag; ``True`` always passes it
            (when listed); ``False`` never does. Performance only: not in the cache fingerprint.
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
        no_kernels: bool | None = None,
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
        self.no_kernels = no_kernels
        self.weights_cache = Path(weights_cache) if weights_cache is not None else None
        self.extra_args = tuple(extra_args)
        self.workdir = Path(workdir) if workdir is not None else None
        self._runner = runner
        self._harvested: dict[str, str] = {}  # target key -> path of its collected MSA
        self._announced: set[str] = set()  # target keys whose MSA reuse was logged already
        self._miss_warned: set[str] = set()  # target keys whose failed collection was logged
        self._store: Path | None = None  # where collected MSAs live without ``msa_dir``
        self._kernel_flag: bool | None = None  # resolved once: pass --no_kernels?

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

    def _weights_supplied(self) -> bool:
        cache = self.weights_cache
        return cache is not None and cache.is_dir() and any(cache.iterdir())

    def prepare(self) -> Preparation:
        """Boltz downloads its weights itself, inside ``boltz predict``, and offers no separate
        download step to call. Weights supplied through ``weights_cache`` are used as they are;
        otherwise the first ``boltz predict`` downloads them, so ``ready`` is False: they cannot
        be fetched here, and several workers started together would all download into the same
        directory at once. ``needs_seed`` is how the plan avoids that without giving up the
        second GPU: one seed pair runs first."""
        if self._runner is not None:
            return Preparation(True, "a runner was injected")
        if self._weights_supplied():
            return Preparation(True, f"weights in {self.weights_cache}")
        return Preparation(
            False,
            "weights are downloaded by the first `boltz predict` (a one-pair seed run does that "
            "before the GPU workers start); pass weights_cache= to skip the download",
        )

    def needs_seed(self) -> bool:
        """One pair runs alone first when the first ``boltz predict`` would download the weights
        (parallel workers would race on them) or ask the MSA server (parallel workers would each
        fetch the same MSA): the seed does both once, the workers then reuse what it left."""
        if self.use_msa_server:
            return True
        return self._runner is None and not self._weights_supplied()

    # ----- one batch -------------------------------------------------------------------------

    def compute(self, molecule: Molecule | None, target: Target | None) -> Mapping[str, float]:
        (outcome,) = self.compute_many([(molecule, target)])
        if isinstance(outcome, BackendError):
            raise outcome
        return outcome

    def compute_many(self, items: Sequence[Item]) -> list[Outcome]:
        outcomes: list[Outcome | None] = [None] * len(items)
        pairs: dict[str, _Pair] = {}  # record id -> pair (identical pairs run once)
        record_of: dict[int, str] = {}
        for i, (molecule, target) in enumerate(items):
            try:
                self.require_item(molecule, target)
                assert molecule is not None and target is not None
                if target.kind != "protein" or target.sequence is None:
                    raise BackendError(f"target {target.name!r} needs a protein sequence")
                smiles = molecule_key(molecule)
                record_id = pair_id(smiles, target.key)
                if record_id not in pairs:
                    pairs[record_id] = _Pair(target, smiles, self._msa_for(target))
                record_of[i] = record_id
            except BackendError as exc:
                outcomes[i] = exc

        results: dict[str, Outcome] = {}
        if pairs:
            results = self._run(pairs)
        for i, record_id in record_of.items():
            outcomes[i] = results[record_id]
        assert all(o is not None for o in outcomes)
        return outcomes  # type: ignore[return-value]

    def _msa_for(self, target: Target) -> str | None:
        """The ``msa:`` value for this target: a file path, ``"empty"``, or ``None`` when only the
        MSA server can supply it (the pair then needs ``--use_msa_server``)."""
        if self.msa_dir is not None:
            name = self._msa_name(target)
            for suffix in MSA_SUFFIXES:
                candidate = self.msa_dir / f"{name}{suffix}"
                if candidate.is_file():
                    self._announce_reuse(target, candidate, "found in msa_dir")
                    return str(candidate.resolve())
            if not self.use_msa_server:
                raise BackendError(
                    f"no MSA file {self.msa_dir / (name + '.a3m')} for {target.name!r}"
                )
        if not self.use_msa_server:
            return "empty"
        kept = self._harvested.get(target.key)
        if kept is not None and Path(kept).is_file():
            self._announce_reuse(target, Path(kept), "collected earlier by this process")
            return kept
        return None

    def _announce_reuse(self, target: Target, path: Path, origin: str) -> None:
        """Say, once per target, that its pairs use an existing MSA and ask no server."""
        if target.key in self._announced:
            return
        self._announced.add(target.key)
        log.info(
            "boltz2: MSA reuse OK for target %r: %s (%s); its pairs ask no MSA server",
            target.name,
            path,
            origin,
        )

    @staticmethod
    def _msa_name(target: Target) -> str:
        name = target.identifier or target.name
        if Path(name).name != name:  # no path separators or traversal from data
            raise BackendError(f"target name {name!r} cannot be used as an MSA file name")
        return name

    # ----- waves -----------------------------------------------------------------------------

    def _run(self, pairs: Mapping[str, _Pair]) -> dict[str, Outcome]:
        if self.workdir is not None:
            self.workdir.mkdir(parents=True, exist_ok=True)
            return self._waves(Path(self.workdir), pairs)
        with tempfile.TemporaryDirectory(prefix="molcompat-boltz-") as tmp:
            return self._waves(Path(tmp), pairs)

    def _waves(self, base: Path, pairs: Mapping[str, _Pair]) -> dict[str, Outcome]:
        """At most two ``boltz predict`` runs. The first has every pair that already has its MSA
        plus ONE seed pair per target that still needs the server; the seeds' MSAs are collected,
        and the remaining pairs of those targets run second with ``msa: <collected file>``."""
        first: dict[str, _Pair] = {}
        later: dict[str, _Pair] = {}
        seeded: set[str] = set()
        for record_id, pair in pairs.items():
            if pair.msa is None and pair.target.key in seeded:
                later[record_id] = pair
            else:
                if pair.msa is None:
                    seeded.add(pair.target.key)
                first[record_id] = pair
        results = self._run_in(base, first)
        if later:
            fallback = 0
            for pair in later.values():
                pair.msa = self._msa_for(pair.target)  # the collected file, if there is one
                fallback += pair.msa is None
            if fallback:
                log.warning(
                    "boltz2: no MSA could be collected for %d pair(s); they ask the MSA server "
                    "one by one (boltz laid its MSA output out differently than assumed?)",
                    fallback,
                )
            results.update(self._run_in(base / SECOND_WAVE_DIR, later))
        return results

    def _run_in(self, base: Path, pairs: Mapping[str, _Pair]) -> dict[str, Outcome]:
        """ONE ``boltz predict`` over every pair of ``pairs`` (the model is loaded once). If that
        run fails and held several pairs, ``_recover`` goes pair by pair; a lone pair that fails
        has nothing to fall back to and raises ``BoltzRunFailed``."""
        inputs = base / INPUTS_DIR
        out_dir = base / "out"
        inputs.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        for record_id, pair in pairs.items():
            assert pair.target.sequence is not None
            text = build_input_yaml(pair.target.sequence, pair.smiles, pair.msa)
            (inputs / f"{record_id}.yaml").write_text(text)
        try:
            if self._runner is not None:
                self._runner(inputs, out_dir)
            else:
                needs_server = any(pair.msa is None for pair in pairs.values())
                self._subprocess_runner(inputs, out_dir, use_msa_server=needs_server)
        except BoltzRunFailed as exc:
            if len(pairs) < 2:
                raise
            log.warning(
                "boltz2: `boltz predict` failed on a batch of %d pairs (%s); reading what it "
                "finished and re-running the others one pair at a time",
                len(pairs),
                exc,
            )
            return self._recover(base, pairs)
        return self._collect(out_dir, pairs)

    def _collect(self, out_dir: Path, pairs: Mapping[str, _Pair]) -> dict[str, Outcome]:
        """Every pair's outcome from a finished run, and the MSAs of the pairs that asked the
        server (kept for the target's other pairs)."""
        predictions = out_dir / f"boltz_results_{INPUTS_DIR}" / "predictions"
        results: dict[str, Outcome] = {}
        for record_id, pair in pairs.items():
            try:
                results[record_id] = parse_prediction(predictions, record_id)
            except BackendError as exc:
                results[record_id] = exc
            if pair.msa is None:
                self._harvest(out_dir, record_id, pair.target)
        return results

    def _recover(self, base: Path, pairs: Mapping[str, _Pair]) -> dict[str, Outcome]:
        """After a failed batch: keep every prediction the crashed run did write, and run each
        pair without one alone (``base/retry/<id>``). A pair that fails alone while the
        environment demonstrably works (some pair of this batch finished, in the batch or alone)
        is that pair's cached failure; if nothing finished and ``FALLBACK_GIVE_UP`` pairs failed
        alone, or every pair did, the run is broken, not the pairs: ``BoltzRunFailed``."""
        salvaged = self._collect(base / "out", pairs)
        results: dict[str, Outcome] = {
            k: v for k, v in salvaged.items() if not isinstance(v, BackendError)
        }
        todo = {record_id: pairs[record_id] for record_id in pairs if record_id not in results}
        if results:
            log.info(
                "boltz2: %d of %d pairs had finished before the batch failed",
                len(results),
                len(pairs),
            )
        worked = bool(results)  # something ran, so a pair that fails alone is that pair's problem
        failed_alone = 0
        for record_id, pair in todo.items():
            if pair.msa is None:  # the seed's MSA may exist by now
                pair.msa = self._msa_for(pair.target)
            try:
                results.update(self._run_in(base / "retry" / record_id, {record_id: pair}))
            except BoltzRunFailed as exc:
                failed_alone += 1
                results[record_id] = BackendError(
                    f"{exc} for this pair alone (the rest of its batch was run separately)"
                )
                if not worked and failed_alone >= min(FALLBACK_GIVE_UP, len(todo)):
                    raise BoltzRunFailed(exc.returncode) from exc
            else:
                worked = True
        log.warning(
            "boltz2: batch recovery done: %d pair(s) read from the failed run, %d re-run alone, "
            "%d failed alone",
            len(pairs) - len(todo),
            len(todo) - failed_alone,
            failed_alone,
        )
        return results

    # ----- the collected MSA -----------------------------------------------------------------

    def _msa_store(self) -> Path:
        """Where collected MSAs go: ``msa_dir`` if given, else a directory that lives (and is
        removed) with this backend."""
        if self.msa_dir is not None:
            self.msa_dir.mkdir(parents=True, exist_ok=True)
            return self.msa_dir
        if self._store is None:
            base = Path(self.workdir) / "msa" if self.workdir is not None else None
            if base is not None:
                base.mkdir(parents=True, exist_ok=True)
                self._store = base
            else:
                self._store = Path(tempfile.mkdtemp(prefix="molcompat-msa-"))
                weakref.finalize(self, shutil.rmtree, str(self._store), True)
        return self._store

    def _harvest(self, out_dir: Path, record_id: str, target: Target) -> None:
        """Keep the MSA boltz wrote for this (server) pair so the target's other pairs, and other
        processes sharing ``msa_dir``, can use it. The run's whole output directory is searched
        (``find_msa_files``); boltz 2.0.x writes ``msa/<record id>_<entity>.csv``, which was never
        seen from a real run here. A miss only costs speed, never correctness, and says so."""
        if target.key in self._harvested:
            return
        found = find_msa_files(out_dir, record_id)
        if not found:
            if target.key in self._miss_warned:  # once per target: every pair of every batch
                return  # of a target that never yields an MSA would repeat the same long message
            self._miss_warned.add(target.key)
            log.warning(
                "boltz2: MSA reuse FAILED for target %r: no .a3m/.csv MSA for %s under %s (it "
                "holds: %s). Every other pair of this target will ask the MSA server itself "
                "(slow). Put the MSA at <msa_dir>/%s.a3m (--boltz-msa-dir) to avoid that.",
                target.name,
                record_id,
                out_dir,
                _listing(out_dir),
                target.identifier or target.name,
            )
            return
        try:
            stem = self._msa_name(target) if self.msa_dir is not None else target_file_stem(target)
        except BackendError:
            return
        source = found[0]
        destination = self._msa_store() / f"{stem}{source.suffix}"
        partial = destination.with_name(f".{destination.name}.{os.getpid()}.part")
        shutil.copyfile(source, partial)
        os.replace(partial, destination)  # atomic: workers may share ``msa_dir``
        self._harvested[target.key] = str(destination.resolve())
        log.info(
            "boltz2: collected the MSA of target %r from %s (%d bytes) into %s; its other pairs "
            "reuse it and ask no MSA server",
            target.name,
            source.relative_to(out_dir),
            destination.stat().st_size,
            destination,
        )

    def _pass_no_kernels(self) -> bool:
        """Whether ``--no_kernels`` goes on the command line (decided once per backend)."""
        if self._kernel_flag is None:
            self._kernel_flag = self._decide_no_kernels()
        return self._kernel_flag

    def _decide_no_kernels(self) -> bool:
        if self.no_kernels is False or NO_KERNELS_FLAG in self.extra_args:
            return False
        if self.no_kernels is None and self.accelerator != "gpu":
            return False  # nothing to ask: auto only ever helps on an old GPU
        flags = supported_flags(self.command)
        if flags is not None and NO_KERNELS_FLAG not in flags:
            if self.no_kernels:
                log.warning("boltz2: this boltz does not list %s; not passing it", NO_KERNELS_FLAG)
            return False
        if self.no_kernels:
            return True
        if flags is None:  # auto must know that the flag exists
            return False
        capability = min_compute_capability()
        old_gpu = capability is not None and capability < KERNELS_MIN_CAPABILITY
        if old_gpu:
            log.info("boltz2: GPU capability %s.%s < 8.0, adding %s", *capability, NO_KERNELS_FLAG)
        return old_gpu

    def _subprocess_runner(
        self, inputs: Path, out_dir: Path, *, use_msa_server: bool | None = None
    ) -> None:
        server = self.use_msa_server if use_msa_server is None else use_msa_server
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
        if server:
            cmd.append("--use_msa_server")
        if self._pass_no_kernels():
            cmd.append(NO_KERNELS_FLAG)
        cmd += self.extra_args
        try:
            completed = subprocess.run(cmd, check=False)  # inherit stdout/stderr: long GPU job
        except FileNotFoundError as exc:
            raise BackendUnavailable(
                f"cannot run {self.command[0]!r}: install boltz in its own virtualenv "
                f"(`pip install boltz`) and pass command=/path/to/boltz"
            ) from exc
        if completed.returncode != 0:
            raise BoltzRunFailed(completed.returncode)
