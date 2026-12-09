"""Plan and run feature precompute in parallel: every core, every GPU, one cache per worker.

This is what the Kaggle scripts (``scripts/run_step*_kaggle.py``) are built on; it lives in the
package so the scripts stay thin and the logic is unit-tested.

* ``plan_precompute`` turns a list of backend specs into worker commands: CPU backends get one
  worker per core, GPU backends one per GPU (``CUDA_VISIBLE_DEVICES`` pinned), each on its own
  shard of the molecules and its own cache directory (cache shards are append-only, so workers
  never share a writer). A worker also READS every other shard directory, so a re-run skips work
  anything already holds.
* ``discover_attached_shards`` finds feature caches attached to the notebook as Kaggle Datasets
  or as another notebook's output (``/kaggle/input/{datasets,notebooks}/<user>/<slug>/.../
  <backend>/shards/shard_*``), so cached MACE / RDKit features are never recomputed; they are
  read-only inputs.
* ``warm_backends`` fetches model weights ONCE in the calling process before GPU workers start,
  but only for backends that still have molecules to compute. Two workers that both find the
  weights missing download the same file at once and corrupt or race on it; a backend that
  cannot be pre-downloaded (Boltz-2) is planned as a single worker instead.
"""

import os
import subprocess
import sys
import tempfile
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any

from molcompat.backends.base import BackendUnavailable
from molcompat.runtime import ATTACHED_ENV, attached_roots  # noqa: F401 (ATTACHED_ENV re-exported)

CPU_BACKENDS = frozenset({"rdkit_strain"})
BLAS_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
#: how far below an attached input to look for ``<backend>/shards/shard_*``: Step 5's biology
#: caches sit at ``<mount>/cache/step5/biology/<task>/<backend>/shards/shard_*`` (5 folders down)
SHARD_DEPTH = 7


# --- hardware --------------------------------------------------------------------------------


def detect_gpus(environ: Mapping[str, str] | None = None) -> int:
    """GPUs this process may use: ``CUDA_VISIBLE_DEVICES`` if set, else torch, else nvidia-smi."""
    env = os.environ if environ is None else environ
    visible = env.get("CUDA_VISIBLE_DEVICES")
    if visible is not None:
        return len([v for v in visible.split(",") if v.strip() not in ("", "-1")])
    try:
        import torch

        return int(torch.cuda.device_count())
    except ImportError:
        pass
    try:
        out = subprocess.run(
            ["nvidia-smi", "-L"], capture_output=True, text=True, timeout=30, check=False
        )
    except (OSError, subprocess.TimeoutExpired):
        return 0
    return sum(1 for line in out.stdout.splitlines() if line.startswith("GPU "))


def shard(items: list, k: int) -> list[list]:
    """Round-robin ``items`` into ``k`` shards (deterministic; shard j gets items j, j+k, ...)."""
    if k < 1:
        raise ValueError("k must be >= 1")
    return [items[j::k] for j in range(k)]


# --- attached caches -------------------------------------------------------------------------


def _is_shard(path: Path) -> bool:
    try:
        return path.is_dir() and any(path.iterdir())
    except OSError:
        return False


def discover_attached_shards(
    roots: Sequence[str | Path] | None = None, environ: Mapping[str, str] | None = None
) -> list[Path]:
    """Feature-cache shard directories already present on this machine, read-only.

    Looks for ``<backend>/shards/shard_*`` below every attached input (``molcompat.runtime.
    attached_roots``: ``/kaggle/input/<dataset>/``, a Dataset at ``/kaggle/input/datasets/<user>/
    <slug>/``, another notebook's output at ``/kaggle/input/notebooks/<user>/<slug>/``, and the
    paths in ``$MOLCOMPAT_ATTACHED_CACHES``), so ``.../cache/step4/...`` is found wherever the cache
    sits in it, and below any ``roots`` given. Empty shards are ignored. The result is sorted and
    has no duplicates; nothing is written.
    """
    bases: list[Path] = [Path(r) for r in roots or ()]
    bases += attached_roots(environ)
    found: set[Path] = set()
    for base in bases:
        for depth in range(SHARD_DEPTH):
            pattern = "/".join(["*"] * depth + ["shards", "shard_*"])
            found.update(p for p in base.glob(pattern) if _is_shard(p))
    return sorted(found)


# --- the plan --------------------------------------------------------------------------------


@dataclass
class Worker:
    label: str
    cmd: list[str]
    env: dict[str, str]
    log: str


@dataclass
class Plan:
    n_cpu: int
    n_gpu: int
    physics: list[str] = field(default_factory=list)  # specs the benchmark will read
    biology: list[str] = field(default_factory=list)
    phases: list[list[Worker]] = field(default_factory=list)  # phases run one after another
    skipped: dict[str, str] = field(default_factory=dict)  # spec -> why it will not run
    shard_dirs: list[str] = field(default_factory=list)  # every shard to read, own and others'
    attached: list[str] = field(default_factory=list)  # read-only shards from attached datasets
    serial: list[str] = field(default_factory=list)  # GPU specs run by ONE worker (weights unsafe)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def without_backends(self, names: Collection[str]) -> "Plan":
        """The plan without the workers of the backends ``names`` (nothing is left for them to
        compute, so starting them would only import torch / RDKit to find that out). The specs,
        shards to read and everything else stay, so the layers still read what the caches hold."""
        drop = set(names)
        kept = [[w for w in phase if w.label.split("/")[0] not in drop] for phase in self.phases]
        return replace(self, phases=[phase for phase in kept if phase])


def _write_molecules(path: Path, smiles: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("smiles\n" + "".join(f"{s}\n" for s in smiles))
    return path


def _configured_availability(name: str, options: Mapping[str, Any]):
    """The registered backend's answer for this spec's options, or None when it has none: the
    class is unknown here, the spec sets no options, or it does not override ``availability_for``
    (so the listing's verdict stands)."""
    from molcompat.backends.base import FeatureBackend
    from molcompat.backends.registry import BACKENDS

    cls = BACKENDS.get(name)
    if cls is None or not options:
        return None
    if cls.availability_for.__func__ is FeatureBackend.availability_for.__func__:
        return None
    return cls.availability_for(options)


def unusable_reason(
    spec: str, listing: Mapping[str, Any], n_gpu: int, targets_file: str | None
) -> str | None:
    """Why ``spec`` cannot run here, or None when it can."""
    from molcompat.backends.registry import parse_spec

    name, options = parse_spec(spec)
    info = listing.get(name)
    if info is None:
        return f"unknown backend {name!r}"
    if not info.availability.ok:
        # a spec may point at its own executable (Boltz-2 in an isolated venv, ``command=``)
        configured = _configured_availability(name, options)
        if configured is None or not configured.ok:
            return f"not usable here: {(configured or info.availability).detail}"
    if name not in CPU_BACKENDS and n_gpu < 1:
        return "needs a GPU and none is visible"
    if info.scope in ("target", "pair") and not targets_file:
        return "needs --targets-file"
    return None


def plan_precompute(
    smiles: list[str],
    specs: list[str],
    *,
    n_cpu: int,
    n_gpu: int,
    cache_root: Path,
    listing: Mapping[str, Any],
    targets_file: str | None = None,
    batch_size: int = 64,
    write: bool = True,
    attached: Sequence[str | Path] = (),
    serial: Collection[str] = (),
) -> Plan:
    """Worker commands that fill the cache for ``specs``, sharded over cores / GPUs.

    ``listing`` maps backend name -> object with ``.scope`` and ``.availability.ok/.detail``
    (``molcompat.backends.registry.list_backends``). ``attached`` are read-only shard directories
    of other caches (see ``discover_attached_shards``): workers read them, never write. ``serial``
    names GPU specs that get ONE worker however many GPUs there are (weights that cannot be
    pre-fetched). Nothing is run here; with ``write=False`` nothing is written either (dry run).
    """
    from molcompat.backends.registry import parse_spec

    attached_dirs = [str(Path(p)) for p in attached]
    plan = Plan(n_cpu, n_gpu, attached=attached_dirs)
    cpu_phase: list[Worker] = []
    gpu_phase: list[Worker] = []
    for spec in specs:
        name, _ = parse_spec(spec)
        reason = unusable_reason(spec, listing, n_gpu, targets_file)
        if reason is not None:
            plan.skipped[spec] = reason
            continue
        info = listing[name]
        on_cpu = name in CPU_BACKENDS
        (plan.biology if info.layer == "biology" else plan.physics).append(spec)

        base = cache_root / name
        target_scope = info.scope == "target"  # target features do not depend on the molecules
        one_worker = spec in serial and not on_cpu  # CPU backends have no weights to race on
        if one_worker:
            plan.serial.append(spec)
        workers = 1 if target_scope or one_worker else (n_cpu if on_cpu else n_gpu)
        parts = shard(smiles, workers) if not target_scope else [[]]
        existing = sorted(p for p in (base / "shards").glob("shard_*") if p.is_dir())
        # another dataset's shards of THIS backend (<backend>/shards/shard_*), read-only
        borrowed = [d for d in attached_dirs if Path(d).parent.parent.name == name]
        for j, part in enumerate(parts):
            if not target_scope and not part:
                continue
            own = base / "shards" / f"shard_{j:03d}"
            plan.shard_dirs.append(str(own))
            molecules = base / "molecules" / f"shard_{j:03d}.csv"
            if write and part:
                _write_molecules(molecules, part)
            others = [str(p) for p in existing if p != own] + borrowed
            cmd = [sys.executable, "-m", "molcompat", "features", "precompute", "--backend", spec]
            cmd += ["--cache-dir", str(own), "--batch-size", str(batch_size)]
            if part:
                cmd += ["--molecules", str(molecules)]
            if info.scope in ("target", "pair"):
                cmd += ["--targets", str(targets_file)]
            for other in others:
                cmd += ["--read-dir", other]
            cmd += ["--report", str(base / "reports" / f"shard_{j:03d}.json")]
            env = {name_: "1" for name_ in BLAS_ENV}
            if not on_cpu:
                env["CUDA_VISIBLE_DEVICES"] = str(j)
                threads = str(max(1, n_cpu // max(1, workers)))
                env.update({name_: threads for name_ in BLAS_ENV})
            worker = Worker(
                f"{name}/{'cpu' if on_cpu else 'gpu'}{j}",
                cmd,
                env,
                str(base / "logs" / f"shard_{j:03d}.log"),
            )
            (cpu_phase if on_cpu else gpu_phase).append(worker)
    plan.phases = [phase for phase in (cpu_phase, gpu_phase) if phase]
    plan.shard_dirs = sorted(
        set(plan.shard_dirs) | {str(p) for p in _existing_shards(cache_root)} | set(attached_dirs)
    )
    return plan


def _existing_shards(cache_root: Path) -> list[Path]:
    return sorted(p for p in cache_root.glob("*/shards/shard_*") if p.is_dir())


def run_phase(workers: list[Worker]) -> None:
    """Run the workers of one phase concurrently; raise with the log tail if any fails."""
    running = []
    for worker in workers:
        Path(worker.log).parent.mkdir(parents=True, exist_ok=True)
        handle = open(worker.log, "w")
        proc = subprocess.Popen(
            worker.cmd, env={**os.environ, **worker.env}, stdout=handle, stderr=subprocess.STDOUT
        )
        running.append((worker, proc, handle))
        print(f"[start] {worker.label} (pid {proc.pid})", flush=True)
    failures = []
    for worker, proc, handle in running:
        code = proc.wait()
        handle.close()
        print(f"[done]  {worker.label} exit {code}", flush=True)
        if code != 0:
            tail = Path(worker.log).read_text().splitlines()[-15:]
            failures.append(
                f"{worker.label} exited {code}; last log lines:\n  " + "\n  ".join(tail)
            )
    if failures:
        raise RuntimeError("precompute failed:\n" + "\n".join(failures))


# --- pre-warming weights -----------------------------------------------------------------------


@dataclass(frozen=True)
class WarmResult:
    """``status``: ``cached`` (nothing left to compute, so no weights needed), ``ready`` (weights
    fetched), ``unready`` (cannot pre-fetch: plan one worker), ``failed`` (weights unavailable:
    skip the backend) or ``pending`` (a dry run: ``pending`` items would need them)."""

    status: str
    detail: str
    pending: int = 0


def warm_backends(
    specs: Sequence[str],
    *,
    listing: Mapping[str, Any],
    n_gpu: int,
    smiles: Sequence[str],
    read_roots: Sequence[str | Path] = (),
    targets_file: str | None = None,
    prepare: bool = True,
    create: Callable[[str], Any] | None = None,
) -> dict[str, WarmResult]:
    """Fetch model weights once, here, for the GPU backends that still have work to do.

    ``read_roots`` are the cache shard directories to count against (own, shared and attached),
    so a backend whose molecules are all cached downloads nothing. CPU backends and specs that
    cannot run here are left out (``plan_precompute`` reports those). With ``prepare=False`` (a
    dry run) nothing is downloaded: the result says what would be. Backends are built with
    ``create`` (default ``molcompat.backends.registry.create_backend``).
    """
    from molcompat.backends import FeatureCache
    from molcompat.backends.precompute import count_pending
    from molcompat.backends.registry import create_backend, parse_spec
    from molcompat.molecule import Molecule
    from molcompat.target import load_targets

    build = create or create_backend
    targets = load_targets(targets_file) if targets_file else []
    molecules = [Molecule(s) for s in smiles]
    results: dict[str, WarmResult] = {}
    for spec in specs:
        name, _ = parse_spec(spec)
        if name in CPU_BACKENDS or unusable_reason(spec, listing, n_gpu, targets_file):
            continue
        try:
            backend = build(spec)
            with tempfile.TemporaryDirectory(prefix="molcompat-warm-") as scratch:
                cache = FeatureCache(scratch, read_roots=[str(r) for r in read_roots])
                pending = count_pending(backend, cache, molecules, targets)
            if pending == 0:
                results[spec] = WarmResult("cached", "everything is already in the cache")
            elif not prepare:
                results[spec] = WarmResult(
                    "pending",
                    f"{pending} item(s) to compute; weights would be fetched first",
                    pending,
                )
            else:
                prepared = backend.prepare()
                status = "ready" if prepared.ready else "unready"
                results[spec] = WarmResult(status, prepared.detail, pending)
        except BackendUnavailable as exc:
            results[spec] = WarmResult("failed", str(exc))
    return results


def cache_report(
    specs: Sequence[str],
    *,
    listing: Mapping[str, Any],
    n_gpu: int,
    smiles: Sequence[str],
    read_roots: Sequence[str | Path] = (),
    targets_file: str | None = None,
    create: Callable[[str], Any] | None = None,
) -> dict[str, dict[str, int]]:
    """How much of each backend's work the caches in ``read_roots`` already hold: ``items`` (the
    unique molecules / targets / pairs it would compute) and ``pending`` (those not cached; the
    rest are reused, never recomputed). Specs that cannot run here are left out (the plan reports
    them). Nothing is computed or downloaded."""
    from molcompat.backends import FeatureCache
    from molcompat.backends.precompute import count_pending
    from molcompat.backends.registry import create_backend
    from molcompat.molecule import Molecule
    from molcompat.target import load_targets

    build = create or create_backend
    targets = load_targets(targets_file) if targets_file else []
    molecules = [Molecule(s) for s in smiles]
    report: dict[str, dict[str, int]] = {}
    for spec in specs:
        if unusable_reason(spec, listing, n_gpu, targets_file):
            continue
        backend = build(spec)
        with tempfile.TemporaryDirectory(prefix="molcompat-cache-") as scratch:
            empty = FeatureCache(scratch)
            held = FeatureCache(Path(scratch) / "held", read_roots=[str(r) for r in read_roots])
            items = count_pending(backend, empty, molecules, targets)
            pending = count_pending(backend, held, molecules, targets)
        report[spec] = {"items": items, "pending": pending}
    return report


def plan_with_warmup(
    smiles: list[str],
    specs: list[str],
    *,
    n_cpu: int,
    n_gpu: int,
    cache_root: Path,
    listing: Mapping[str, Any],
    targets_file: str | None = None,
    batch_size: int = 64,
    dry_run: bool = False,
    extra_attached: Sequence[str | Path] = (),
    warm: bool = True,
) -> tuple[Plan, dict[str, WarmResult]]:
    """The whole preparation of a precompute run: attached caches, weights, then the plan.

    1. Finds read-only caches attached to the notebook (``discover_attached_shards``) plus
       ``extra_attached``.
    2. Pre-fetches weights once for GPU backends that still have molecules to compute (a dry run
       only reports what it would do); a backend whose weights cannot be fetched is skipped, and
       one that cannot be pre-fetched is planned as a single worker.
    3. Plans the workers, reading every existing and attached shard so nothing cached is redone.
    """
    attached = discover_attached_shards(extra_attached)
    warmed: dict[str, WarmResult] = {}
    if warm:
        warmed = warm_backends(
            specs,
            listing=listing,
            n_gpu=n_gpu,
            smiles=smiles,
            read_roots=[*_existing_shards(cache_root), *attached],
            targets_file=targets_file,
            prepare=not dry_run,
        )
    failed = {spec: r.detail for spec, r in warmed.items() if r.status == "failed"}
    plan = plan_precompute(
        smiles,
        [spec for spec in specs if spec not in failed],
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        cache_root=cache_root,
        listing=listing,
        targets_file=targets_file,
        batch_size=batch_size,
        write=not dry_run,
        attached=attached,
        serial={spec for spec, r in warmed.items() if r.status == "unready"},
    )
    for spec, detail in failed.items():
        plan.skipped[spec] = f"weights unavailable: {detail}"
    return plan, warmed


def git_commit(repo: Path) -> str | None:
    """The checkout's HEAD commit, or None outside a git checkout."""
    try:
        done = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True
        )
    except OSError:
        return None
    return done.stdout.strip() if done.returncode == 0 else None
