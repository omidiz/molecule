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
import sys
import time
from dataclasses import asdict
from pathlib import Path

from molcompat.artifacts import add_workspace_arguments, setup_runner
from molcompat.parallel import (  # noqa: F401  (re-exported: the tests and notebooks use them)
    BLAS_ENV,
    CPU_BACKENDS,
    Plan,
    Worker,
    detect_gpus,
    discover_attached_shards,
    git_commit,
    plan_precompute,
    plan_with_warmup,
    run_phase,
    shard,
    warm_backends,
)

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO / "results" / "step4_benchmark"
ALL_TASKS = ("clintox-tox", "clintox-approved", "approved-withdrawn")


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


#: A smoke run only checks the plumbing, so the formula searches a tiny grid instead of the
#: full one (``FormulaMethod`` defaults) that the real run uses.
SMOKE_FORMULA_GRID = {"l2_grid": (0.1, 0.01), "weight_penalties": (1.0,), "directions": ("strict",)}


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
    p.add_argument(
        "--metabolites",
        nargs="?",
        const="auto",
        default="auto",
        help="Human-GEM metabolite-likeness features: a file, or 'auto' to download it "
        "(default: auto; identical metabolites are excluded to avoid leakage)",
    )
    p.add_argument(
        "--no-metabolites", action="store_true", help="leave the metabolite features out"
    )
    p.add_argument(
        "--methods",
        default=(
            "prevalence,qed,cns_mpo4,formula,formula-no-physics,formula-no-metabolites,"
            "formula-baseline,logreg,gbm"
        ),
        help="the formula ablations (no Physics, no metabolites, the v2 baseline link) are "
        "compared with `formula` by paired differences; results/paper/ tabulates them",
    )
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="GPUs to use (default: detect)")
    p.add_argument("--cache-root", help="feature cache directory (default: <cache dir>/step4)")
    p.add_argument("--batch-size", type=int, default=64, help="precompute batch size per worker")
    p.add_argument(
        "--attached-cache",
        action="append",
        default=[],
        metavar="DIR",
        help="extra directory holding <backend>/shards/shard_* to read (repeatable); caches "
        "attached under /kaggle/input are found automatically",
    )
    p.add_argument(
        "--no-warm",
        action="store_true",
        help="do not pre-fetch model weights in this process before starting the GPU workers",
    )
    p.add_argument("--min-coverage", type=float, default=0.9)
    add_workspace_arguments(p)
    p.add_argument("--smoke", action="store_true", help="tiny end-to-end check (few molecules)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()
    workspace = setup_runner(args)  # live logs; tracked snapshots into the cache dir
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
    plan, warmed = plan_with_warmup(
        smiles,
        specs,
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        cache_root=cache_root,
        listing=listing,
        targets_file=args.targets_file,
        batch_size=args.batch_size,
        dry_run=args.dry_run,
        extra_attached=[*workspace.attached, *args.attached_cache],
        warm=not args.no_warm,
    )
    summary = {
        "tasks": args.tasks,
        "n_molecules": len(smiles),
        "cpu_workers": n_cpu,
        "gpus": n_gpu,
        "workspace": workspace.to_dict(),
        "warm": {spec: asdict(result) for spec, result in warmed.items()},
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
        metabolites=None if args.no_metabolites else args.metabolites,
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
            formula_options=SMOKE_FORMULA_GRID if args.smoke else None,
        )
        timings[f"train_{task}"] = round(time.time() - t0, 1)
        print(f"[done]  {task}", flush=True)

    write_summary(out, args.tasks)
    timings["total"] = round(time.time() - started, 1)
    (out / "environment.json").write_text(
        json.dumps(
            {
                "git_commit": git_commit(REPO),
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
