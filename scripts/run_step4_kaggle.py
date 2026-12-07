#!/usr/bin/env python
"""Run the full Step 4 benchmark on Kaggle at maximum CPU / GPU parallelism.

    pip install -e ".[chem,fit,ml,parquet]"        # plus mace-torch on a GPU notebook
    python scripts/run_step4_kaggle.py              # all three tasks, every core, every GPU
    python scripts/kaggle_push_results.py           # send results/ back to GitHub

What it does, in order:

1. Loads the benchmark tasks (ClinTox x2, ChEMBL approved-vs-withdrawn) and takes the union of
   their molecules.
2. PRECOMPUTES Physics features into the feature cache, in parallel worker processes:
     * CPU backends (``rdkit_strain``): one worker per CPU core (``os.cpu_count()``), each on its
       own shard of the molecules and its own cache directory (cache shards are append-only,
       so workers never share a writer);
     * GPU backends (``mace``, ESM-2, Boltz-2): one worker per GPU (``CUDA_VISIBLE_DEVICES``
       pinned to it), the molecules split across the GPUs (a dual T4 runs two). Without a GPU
       they are skipped and the run says so.
   Re-running resumes: a worker skips everything any shard directory already holds.
3. Runs ``molcompat train`` for every task with cross-validation folds spread over every core,
   reading the physics/biology features from the cache only (nothing is recomputed).
4. Writes compact results (JSON, CSV, markdown) to ``results/step4_benchmark/``. Large caches go
   to the cache directory, outside ``results/``.

``--dry-run`` prints the plan and runs nothing. ``--smoke`` shrinks everything to a few molecules
as a quick end-to-end check. Heavy runs belong on Kaggle, not on a laptop.

NOT verified: the MACE / ESM-2 / Boltz-2 GPU paths (the plan for them is unit-tested; the models
were never run in development). The CPU path is exercised end to end on tiny fixtures.
"""

import argparse
import json
import os
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO / "results" / "step4_benchmark"
ALL_TASKS = ("clintox-tox", "clintox-approved", "approved-withdrawn")
CPU_BACKENDS = frozenset({"rdkit_strain"})
BLAS_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")


# --- hardware --------------------------------------------------------------------------------


def detect_gpus(environ: dict[str, str] | None = None) -> int:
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
    shard_dirs: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _write_molecules(path: Path, smiles: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("smiles\n" + "".join(f"{s}\n" for s in smiles))
    return path


def plan_precompute(
    smiles: list[str],
    specs: list[str],
    *,
    n_cpu: int,
    n_gpu: int,
    cache_root: Path,
    listing: dict[str, Any],
    targets_file: str | None = None,
    batch_size: int = 64,
    write: bool = True,
) -> Plan:
    """Worker commands that fill the cache for ``specs``, sharded over cores / GPUs.

    ``listing`` maps backend name -> object with ``.scope`` and ``.availability.ok/.detail``
    (``molcompat.backends.registry.list_backends``). Nothing is run here; with ``write=False``
    nothing is written either (dry run).
    """
    from molcompat.backends.registry import parse_spec

    plan = Plan(n_cpu, n_gpu)
    cpu_phase: list[Worker] = []
    gpu_phase: list[Worker] = []
    for spec in specs:
        name, _ = parse_spec(spec)
        info = listing.get(name)
        if info is None:
            plan.skipped[spec] = f"unknown backend {name!r}"
            continue
        if not info.availability.ok:
            plan.skipped[spec] = f"not usable here: {info.availability.detail}"
            continue
        on_cpu = name in CPU_BACKENDS
        if not on_cpu and n_gpu < 1:
            plan.skipped[spec] = "needs a GPU and none is visible"
            continue
        if info.scope in ("target", "pair") and not targets_file:
            plan.skipped[spec] = "needs --targets-file"
            continue
        (plan.biology if info.layer == "biology" else plan.physics).append(spec)

        base = cache_root / name
        target_scope = info.scope == "target"  # target features do not depend on the molecules
        workers = 1 if target_scope else (n_cpu if on_cpu else n_gpu)
        parts = shard(smiles, workers) if not target_scope else [[]]
        existing = sorted(p for p in (base / "shards").glob("shard_*") if p.is_dir())
        for j, part in enumerate(parts):
            if not target_scope and not part:
                continue
            own = base / "shards" / f"shard_{j:03d}"
            plan.shard_dirs.append(str(own))
            molecules = base / "molecules" / f"shard_{j:03d}.csv"
            if write and part:
                _write_molecules(molecules, part)
            others = [str(p) for p in existing if p != own]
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
    plan.shard_dirs = sorted(set(plan.shard_dirs) | {str(p) for p in _existing_shards(cache_root)})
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


# --- results ---------------------------------------------------------------------------------


def _fmt(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def write_summary(out: Path, tasks: list[str]) -> Path:
    """One markdown file with the headline numbers of every task (details in each folder)."""
    lines = ["# Step 4 benchmark: summary", ""]
    lines.append(
        "Cross-validated estimates (ranking metrics: mean over scaffold folds; Brier, log loss "
        "and ECE pooled), with 95% scaffold-cluster bootstrap intervals. See each task's "
        "`report.md` for fold spread, paired differences and calibration."
    )
    for task in tasks:
        path = out / task / "benchmark.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        lines += ["", f"## {task}", ""]
        lines.append(
            f"{data['n_samples']} molecules, {data['n_incompatible']} incompatible, "
            f"{data['n_splits']} folds, seed {data['seed']}."
        )
        lines += [
            "",
            "| method | ROC-AUC | PR-AUC (compatible) | PR-AUC (incompatible) | Brier | ECE |",
        ]
        lines.append("|---|---|---|---|---|---|")
        for name, m in data["methods"].items():
            cells = []
            for metric in ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "ece"):
                value, (low, high) = m["estimate"][metric], m["estimate_ci"][metric]
                cells.append(f"{_fmt(value)} [{_fmt(low)}, {_fmt(high)}]")
            lines.append(f"| {name} | " + " | ".join(cells) + " |")
    path = out / "summary.md"
    path.write_text("\n".join(lines) + "\n")
    return path


def git_commit() -> str | None:
    try:
        done = subprocess.run(
            ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
        )
    except OSError:
        return None
    return done.stdout.strip() if done.returncode == 0 else None


# --- main ------------------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", default=str(DEFAULT_OUT), help="results directory (tracked in git)")
    p.add_argument("--tasks", nargs="+", choices=ALL_TASKS, default=list(ALL_TASKS))
    p.add_argument("--clintox-path", help="raw ClinTox file (default: find or download)")
    p.add_argument("--approved-path", help="ChEMBL approved snapshot (default: find or download)")
    p.add_argument("--physics", action="append", help="physics backends (default: rdkit_strain)")
    p.add_argument("--mace", default="mace:model=medium", help="MACE spec used when a GPU exists")
    p.add_argument("--no-mace", action="store_true", help="never add MACE")
    p.add_argument("--biology", action="append", default=[], help="biology backend spec")
    p.add_argument("--targets-file", help="JSON targets, for biology backends")
    p.add_argument("--target-name", help="which target of --targets-file")
    p.add_argument("--metabolites", nargs="?", const="auto", help="add metabolite-likeness")
    p.add_argument("--methods", default="prevalence,qed,cns_mpo4,formula,logreg,gbm")
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="GPUs to use (default: detect)")
    p.add_argument("--cache-root", help="feature cache directory (default: <cache dir>/step4)")
    p.add_argument("--batch-size", type=int, default=64, help="precompute batch size per worker")
    p.add_argument("--min-coverage", type=float, default=0.9)
    p.add_argument("--smoke", action="store_true", help="tiny end-to-end check (few molecules)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()
    n_cpu = args.jobs or os.cpu_count() or 1
    n_gpu = args.gpus if args.gpus is not None else detect_gpus()
    # Parallelism is across processes, so keep each one's BLAS single-threaded; children inherit.
    for name in BLAS_ENV:
        os.environ.setdefault(name, "1")

    from molcompat.backends.registry import list_backends
    from molcompat.benchmark.pipeline import LayerOptions, TaskOptions, train
    from molcompat.runtime import cache_dir, describe_environment

    paths = {
        "clintox-tox": args.clintox_path,
        "clintox-approved": args.clintox_path,
        "approved-withdrawn": args.approved_path,
    }
    limit = 60 if args.smoke else None
    n_boot = min(args.n_boot, 30) if args.smoke else args.n_boot
    folds = min(args.folds, 3) if args.smoke else args.folds

    task_options = {t: TaskOptions(task=t, path=paths[t], limit=limit) for t in args.tasks}
    smiles: list[str] = []
    seen: set[str] = set()
    for options in task_options.values():
        for molecule in options.load().molecules:
            if molecule.smiles not in seen:
                seen.add(molecule.smiles)
                smiles.append(molecule.smiles)
    smiles.sort()  # a stable order, so shard j holds the same molecules on every run

    specs = list(args.physics or ["rdkit_strain"])
    if n_gpu >= 1 and not args.no_mace and not any(s.startswith("mace") for s in specs):
        specs.append(args.mace)
    specs += args.biology
    cache_root = Path(args.cache_root) if args.cache_root else cache_dir() / "step4"
    listing = {item.name: item for item in list_backends()}
    plan = plan_precompute(
        smiles,
        specs,
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        cache_root=cache_root,
        listing=listing,
        targets_file=args.targets_file,
        batch_size=args.batch_size,
        write=not args.dry_run,
    )
    summary = {
        "tasks": args.tasks,
        "n_molecules": len(smiles),
        "cpu_workers": n_cpu,
        "gpus": n_gpu,
        "plan": plan.to_dict(),
    }
    print(json.dumps(summary, indent=2))
    if args.dry_run:
        return 0

    timings: dict[str, float] = {}
    for i, phase in enumerate(plan.phases):
        t0 = time.time()
        run_phase(phase)
        timings[f"precompute_phase_{i}"] = round(time.time() - t0, 1)

    out = Path(args.out)
    layer_options = LayerOptions(
        physics=plan.physics,
        biology=plan.biology,
        cache_dir=str(cache_root / "merged"),
        read_dirs=plan.shard_dirs,
        cache_only=True,
        target_file=args.targets_file,
        target_name=args.target_name,
        metabolites=args.metabolites,
    )
    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    for task in args.tasks:
        t0 = time.time()
        train(
            task_options[task],
            layer_options,
            out / task,
            methods=methods,
            n_splits=folds,
            seed=args.seed,
            n_boot=n_boot,
            n_jobs=n_cpu,
            min_coverage=args.min_coverage,
        )
        timings[f"train_{task}"] = round(time.time() - t0, 1)
        print(f"[done]  {task}", flush=True)

    write_summary(out, args.tasks)
    timings["total"] = round(time.time() - started, 1)
    (out / "environment.json").write_text(
        json.dumps(
            {
                "git_commit": git_commit(),
                "environment": describe_environment(),
                "cpu_workers": n_cpu,
                "gpus": n_gpu,
                "skipped": plan.skipped,
                "timings_seconds": timings,
                "arguments": {k: v for k, v in vars(args).items()},
            },
            indent=2,
            sort_keys=True,
            default=str,
        )
        + "\n"
    )
    print(f"results in {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
