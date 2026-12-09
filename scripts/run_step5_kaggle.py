#!/usr/bin/env python
"""Run Step 5 on Kaggle: the neuroscience 3-layer benchmark and the tiered planner replay, at
maximum CPU / GPU parallelism.

    pip install -e ".[chem,fit,ml,parquet]"        # plus mace-torch on a GPU notebook
    python scripts/run_step5_kaggle.py              # DRD2 and 5-HT2A, every core, every GPU
    python scripts/kaggle_push_results.py           # send results/ back to GitHub

What it does, in order, for each target-bound task (``neuro-drd2``, ``neuro-5ht2a``):

1. Loads the ChEMBL binding data and the UniProt sequence / binding-site residues of the target
   (downloaded once; or attach the snapshots as a Kaggle Dataset). ``--max-molecules`` takes a
   seeded random subset to bound the cost of expensive backends.
2. PRECOMPUTES the expensive features into the feature cache in parallel worker processes, as in
   Step 4: Physics (``rdkit_strain`` on every core; MACE on every GPU) for the union of the
   molecules, then Biology for the target (``esm2``; ``boltz2`` with ``--boltz2``). Feature
   caches attached under /kaggle/input (for example the Step 4 cache) are found automatically
   and read first, so nothing already computed is computed again; weights are fetched once
   before the GPU workers start.
3. Runs ``molcompat train`` (nested scaffold-CV benchmark against QED / CNS-MPO4 / ML, and the
   final formula) reading the cached features only, with the target's sequence and pocket
   attached to the Biology layer.
4. Takes the per-layer scores of that formula (Chemistry = cheap; Physics, Biology = expensive)
   as the objectives and REPLAYS the tiered planner over the pool: screen with Chemistry, train
   an uncertainty-aware surrogate for the expensive scores, evaluate the most promising / most
   uncertain molecules in batches. It records Pareto recall and hypervolume against the compute
   spent, next to random sampling and cheap-only screening, spreading the (acquisition x seed)
   runs over every core.
5. Writes compact results (JSON, CSV, SVG, markdown) to ``results/step5_planner/``.

``--dry-run`` prints the plan and runs nothing. ``--smoke`` shrinks everything to a few dozen
molecules as a quick end-to-end check. Heavy runs belong on Kaggle, not on a laptop.

Limits (also stated in every report): the planner is replayed against precomputed scores, it is
not wired to call MACE / Boltz-2 live; with ONE target the ESM-2 features are identical for every
molecule, so the Biology objective only varies when Boltz-2 is run (the report says when an
objective is constant); the MACE / ESM-2 / Boltz-2 GPU paths were never run in development.
"""

import argparse
import json
import os
import sys
import tempfile
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from molcompat.artifacts import add_workspace_arguments, setup_runner
from molcompat.parallel import (
    BLAS_ENV,
    cache_report,
    detect_gpus,
    git_commit,
    plan_with_warmup,
    run_phase,
)

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO / "results" / "step5_planner"
ALL_TARGETS = ("drd2", "5ht2a")

#: A smoke run only checks the plumbing, so the formula searches a tiny grid.
SMOKE_FORMULA_GRID = {"l2_grid": (0.1, 0.01), "weight_penalties": (1.0,), "directions": ("strict",)}


def parse_pairs(items: list[str], option: str) -> dict[str, str]:
    """``["drd2=/path/a.json", "5ht2a=/path/b.json"]`` -> ``{"drd2": ..., "5ht2a": ...}``."""
    pairs: dict[str, str] = {}
    for item in items:
        key, sep, value = item.partition("=")
        if not sep or not key or not value:
            raise SystemExit(
                f"{option} expects KEY=PATH (KEY is a target such as drd2), got {item!r}"
            )
        if key not in ALL_TARGETS:
            raise SystemExit(f"{option}: unknown target {key!r}; choose from {list(ALL_TARGETS)}")
        pairs[key] = value
    return pairs


def build_parser() -> argparse.ArgumentParser:
    from molcompat.planner import ACQUISITIONS, ReplayConfig

    defaults = ReplayConfig()
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", default=str(DEFAULT_OUT), help="results directory (tracked in git)")
    p.add_argument("--targets", nargs="+", choices=ALL_TARGETS, default=list(ALL_TARGETS))
    p.add_argument(
        "--activities-path",
        action="append",
        default=[],
        metavar="KEY=PATH",
        help="ChEMBL activities snapshot of a target, e.g. drd2=/kaggle/input/x/act.json "
        "(default: find by name or download; repeatable)",
    )
    p.add_argument(
        "--uniprot-path",
        action="append",
        default=[],
        metavar="KEY=PATH",
        help="UniProt snapshot of a target (default: find by name or download; repeatable)",
    )
    p.add_argument("--active-pchembl", type=float, help="binder if median pChEMBL >= this (6.0)")
    p.add_argument(
        "--inactive-pchembl", type=float, help="non-binder if below this (default: same)"
    )
    p.add_argument(
        "--max-molecules",
        type=int,
        help="seeded random subset of this many molecules per task (bounds Boltz-2 / MACE cost)",
    )
    p.add_argument("--physics", action="append", help="physics backends (default: rdkit_strain)")
    p.add_argument("--mace", default="mace:model=medium", help="MACE spec used when a GPU exists")
    p.add_argument("--no-mace", action="store_true", help="never add MACE")
    p.add_argument(
        "--biology",
        action="append",
        help="biology backends (default: esm2; skipped with a note when it cannot run)",
    )
    p.add_argument("--no-biology", action="store_true", help="no Biology layer")
    p.add_argument(
        "--boltz2",
        action="store_true",
        help="also run Boltz-2: the only per-molecule Biology signal for a single target, and "
        "very slow (use with --max-molecules)",
    )
    p.add_argument(
        "--metabolites",
        nargs="?",
        const="auto",
        default="auto",
        help="Human-GEM metabolite-likeness features: a file, or 'auto' to download it",
    )
    p.add_argument(
        "--no-metabolites", action="store_true", help="leave the metabolite features out"
    )
    p.add_argument("--methods", default="prevalence,qed,cns_mpo4,formula,logreg,gbm")
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--n-boot", type=int, default=1000)
    # planner replay
    p.add_argument(
        "--acquisitions", nargs="+", choices=ACQUISITIONS, default=list(defaults.acquisitions)
    )
    p.add_argument("--seeds", nargs="+", type=int, default=list(defaults.seeds))
    p.add_argument("--fractions", nargs="+", type=float, default=list(defaults.fractions))
    p.add_argument("--surrogate", choices=("ridge", "trees"), default=defaults.surrogate)
    p.add_argument("--n-init", type=int, default=defaults.n_init)
    p.add_argument("--batch-size", type=int, default=defaults.batch_size, dest="plan_batch")
    p.add_argument("--n-models", type=int, default=defaults.n_models)
    p.add_argument("--beta", type=float, default=defaults.beta)
    p.add_argument("--explore-fraction", type=float, default=defaults.explore_fraction)
    p.add_argument("--baseline-seeds", type=int, default=defaults.baseline_seeds)
    p.add_argument(
        "--screen",
        choices=("veto", "none"),
        default="veto",
        help="cheap screen: 'veto' never evaluates molecules the Chemistry layer vetoes "
        "(counted against recall), 'none' keeps the whole pool",
    )
    # infrastructure
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="GPUs to use (default: detect)")
    p.add_argument("--cache-root", help="feature cache directory (default: <cache dir>/step5)")
    p.add_argument("--precompute-batch", type=int, default=64, help="precompute batch per worker")
    p.add_argument(
        "--attached-cache",
        action="append",
        default=[],
        metavar="DIR",
        help="extra directory holding <backend>/shards/shard_* to read (repeatable); caches "
        "attached under /kaggle/input (e.g. molcompat-step4-cache) are found automatically",
    )
    p.add_argument("--no-warm", action="store_true", help="do not pre-fetch model weights first")
    p.add_argument("--min-coverage", type=float, default=0.9)
    add_workspace_arguments(p)
    p.add_argument("--smoke", action="store_true", help="tiny end-to-end check (few molecules)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return p


def replay_config(args: argparse.Namespace):
    """The planner replay settings from the command line (smaller under ``--smoke``)."""
    from molcompat.planner import ReplayConfig

    smoke = args.smoke
    return ReplayConfig(
        acquisitions=tuple(args.acquisitions),
        seeds=tuple(args.seeds[:2] if smoke else args.seeds),
        fractions=tuple(args.fractions),
        surrogate="ridge" if smoke else args.surrogate,
        n_init=min(args.n_init, 12) if smoke else args.n_init,
        batch_size=min(args.plan_batch, 6) if smoke else args.plan_batch,
        n_models=min(args.n_models, 6) if smoke else args.n_models,
        beta=args.beta,
        explore_fraction=args.explore_fraction,
        hvi_candidates=20 if smoke else 100,
        baseline_seeds=min(args.baseline_seeds, 5) if smoke else args.baseline_seeds,
    )


def biology_specs(args: argparse.Namespace) -> list[str]:
    if args.no_biology:
        return []
    specs = list(args.biology) if args.biology is not None else ["esm2"]
    if args.boltz2 and not any(s.split(":")[0] == "boltz2" for s in specs):
        specs.append("boltz2")
    return specs


def _fmt(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def write_summary(out: Path, tasks: list[str]) -> Path:
    """One markdown file with the headline numbers of every task (details in each folder)."""
    lines = [
        "# Step 5: neuroscience benchmark and tiered planner",
        "",
        "Benchmark: cross-validated estimates (ranking metrics: mean over scaffold folds), with "
        "95% scaffold-cluster bootstrap intervals. Planner: a REPLAY against precomputed scores "
        "(see each task's `planner_report.md` for what it can and cannot claim).",
    ]
    for task in tasks:
        bench = out / task / "benchmark.json"
        planner = out / task / "planner.json"
        if not bench.exists():
            continue
        data = json.loads(bench.read_text())
        lines += ["", f"## {task}", ""]
        lines.append(
            f"{data['n_samples']} molecules ({data['n_incompatible']} non-binders), "
            f"{data['n_splits']} folds, seed {data['seed']}. Target: "
            f"{data['notes'].get('target', {}).get('name', 'n/a')}."
        )
        lines += ["", "| method | ROC-AUC | PR-AUC (compatible) | Brier |", "|---|---|---|---|"]
        for name, m in data["methods"].items():
            cells = []
            for metric in ("roc_auc", "pr_auc", "brier"):
                value, (low, high) = m["estimate"][metric], m["estimate_ci"][metric]
                cells.append(f"{_fmt(value)} [{_fmt(low)}, {_fmt(high)}]")
            lines.append(f"| {name} | " + " | ".join(cells) + " |")
        if planner.exists():
            result = json.loads(planner.read_text())
            fraction = max(result["fraction_targets"], key=float)
            lines += [
                "",
                f"Planner replay ({result['n_candidates']} candidates, true front "
                f"{result['true_front_size']}): Pareto recall at {float(fraction):.0%} of the pool "
                "evaluated (mean over seeds).",
                "",
                "| method | recall | hypervolume ratio |",
                "|---|---|---|",
            ]
            for method, entry in result["methods"].items():
                point = entry["at_fraction"][fraction]
                lines.append(
                    f"| {method} | {point['pareto_recall_mean']:.2f} | "
                    f"{point['hypervolume_ratio_mean']:.3f} |"
                )
            if result["constant_objectives"]:
                lines += [
                    "",
                    f"Constant objective(s): {', '.join(result['constant_objectives'])} "
                    "(no ranking information).",
                ]
    path = out / "summary.md"
    path.write_text("\n".join(lines) + "\n")
    return path


def front_rows(table, objectives: np.ndarray, names: list[str], result: dict) -> list[dict]:
    """The true Pareto front of the pool as CSV rows. The last column flags the members that one
    planner run (the Pareto acquisition, seed 0 if it ran) had found when its budget ran out."""
    from molcompat.planner import TruthFront

    front = TruthFront.of(objectives, result["reference"]).front
    runs = result["runs"]
    run = next((r for r in runs if r["acquisition"] == "pareto"), runs[0])
    found = set(run["found_front"])
    key = f"found_by_planner_{run['acquisition']}_seed{run['seed']}"
    return [
        {
            "smiles": table.smiles[i],
            "label": int(table.y[i]),
            **{name: round(float(objectives[i, j]), 6) for j, name in enumerate(names)},
            key: int(i in found),
        }
        for i in front
    ]


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()
    workspace = setup_runner(args)  # live logs; tracked snapshots into the cache dir
    n_cpu = args.jobs or os.cpu_count() or 1
    n_gpu = args.gpus if args.gpus is not None else detect_gpus()
    for name in BLAS_ENV:  # parallelism is across processes: keep each one's BLAS single-threaded
        os.environ.setdefault(name, "1")
    activities = parse_pairs(args.activities_path, "--activities-path")
    uniprots = parse_pairs(args.uniprot_path, "--uniprot-path")
    if "formula" not in args.methods.split(","):
        raise SystemExit("--methods must include 'formula': the planner's objectives come from it")

    from molcompat.backends.registry import list_backends
    from molcompat.benchmark.pipeline import LayerOptions, TaskOptions, train
    from molcompat.planner import planner_objectives, run_replay, write_replay
    from molcompat.runtime import cache_dir, describe_environment
    from molcompat.target import save_targets

    out = Path(args.out)
    config = replay_config(args)
    tasks = [f"neuro-{key}" for key in args.targets]
    folds = min(args.folds, 3) if args.smoke else args.folds
    n_boot = min(args.n_boot, 30) if args.smoke else args.n_boot
    sample = min(args.max_molecules or 80, 80) if args.smoke else args.max_molecules
    options = {
        f"neuro-{key}": TaskOptions(
            task=f"neuro-{key}",
            path=activities.get(key),
            target_path=uniprots.get(key),
            active_pchembl=args.active_pchembl,
            inactive_pchembl=args.inactive_pchembl,
            sample=sample,
            sample_seed=args.seed,
        )
        for key in args.targets
    }
    data = {task: opts.load() for task, opts in options.items()}
    union = sorted({m.smiles for d in data.values() for m in d.molecules})

    cache_root = Path(args.cache_root) if args.cache_root else cache_dir() / "step5"
    listing = {item.name: item for item in list_backends()}
    physics = list(args.physics or ["rdkit_strain"])
    if n_gpu >= 1 and not args.no_mace and not any(s.startswith("mace") for s in physics):
        physics.append(args.mace)
    biology = biology_specs(args)

    common = dict(
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        listing=listing,
        batch_size=args.precompute_batch,
        dry_run=args.dry_run,
        extra_attached=[*workspace.attached, *args.attached_cache],
        warm=not args.no_warm,
    )
    # Physics once, for the molecules of every task. Biology per task, each in its OWN cache root:
    # a target / pair backend's worker files (molecules/shard_*.csv, shards) are named by shard
    # number only, so two targets must not share a root.
    plans: dict[str, tuple] = {
        "physics": plan_with_warmup(union, physics, cache_root=cache_root, **common)
    }
    targets_files: dict[str, str] = {}
    scratch = tempfile.TemporaryDirectory(prefix="molcompat-step5-")  # a dry run writes no cache
    targets_root = Path(scratch.name) if args.dry_run else cache_root
    for task, d in data.items():
        if not biology:
            break
        assert d.target is not None
        targets_files[task] = str(
            save_targets([d.target], targets_root / "targets" / f"{task}.json")
        )
        plans[task] = plan_with_warmup(
            sorted({m.smiles for m in d.molecules}),
            biology,
            cache_root=cache_root / "biology" / task,
            targets_file=targets_files[task],
            **common,
        )

    attached = plans["physics"][0].attached
    held = [*attached, *sorted(p for p in cache_root.glob("*/shards/shard_*") if p.is_dir())]
    cache_use = {
        "physics": cache_report(
            physics, listing=listing, n_gpu=n_gpu, smiles=union, read_roots=held
        )
    }
    for task, d in data.items():
        if task in plans:
            cache_use[task] = cache_report(
                biology,
                listing=listing,
                n_gpu=n_gpu,
                smiles=sorted({m.smiles for m in d.molecules}),
                read_roots=[*attached, *plans[task][0].shard_dirs],
                targets_file=targets_files[task],
            )
    summary = {
        "tasks": tasks,
        "pool": {task: len(d.molecules) for task, d in data.items()},
        "union_molecules": len(union),
        "budget": {
            task: max(1, int(np.ceil(max(config.fractions) * len(d.molecules))))
            for task, d in data.items()
        },
        "cpu_workers": n_cpu,
        "gpus": n_gpu,
        "workspace": workspace.to_dict(),
        "attached_shards": attached,
        "cache_use": cache_use,
        "warm": {
            name: {spec: asdict(r) for spec, r in warmed.items()}
            for name, (_, warmed) in plans.items()
        },
        "plans": {name: plan.to_dict() for name, (plan, _) in plans.items()},
        "planner": asdict(config),
    }
    print(json.dumps(summary, indent=2))
    if args.dry_run:
        scratch.cleanup()
        return 0
    scratch.cleanup()
    out.mkdir(parents=True, exist_ok=True)

    timings: dict[str, float] = {}
    for name, (plan, _) in plans.items():
        for i, phase in enumerate(plan.phases):
            t0 = time.time()
            run_phase(phase)
            timings[f"precompute_{name}_{i}"] = round(time.time() - t0, 1)

    read_dirs = sorted({d for plan, _ in plans.values() for d in plan.shard_dirs})
    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    constant: dict[str, list[str]] = {}
    planner_skipped: dict[str, str] = {}
    for task in tasks:
        t0 = time.time()
        plan_physics = plans["physics"][0]
        plan_bio = plans[task][0] if task in plans else None
        layer_options = LayerOptions(
            physics=plan_physics.physics,
            biology=plan_bio.biology if plan_bio else [],
            cache_dir=str(cache_root / "merged"),
            read_dirs=read_dirs,
            cache_only=True,
            metabolites=None if args.no_metabolites else args.metabolites,
        )
        outcome = train(
            options[task],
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
        print(f"[done]  train {task}", flush=True)

        t0 = time.time()
        table, formula = outcome.table, outcome.final_formula
        assert formula is not None
        try:
            names, n_cheap, objectives = planner_objectives(formula.layer_scores(table.columns()))
        except ValueError as exc:  # e.g. no physics / biology feature in the cache at all
            planner_skipped[task] = str(exc)
            print(f"[skip]  planner {task}: {exc}", flush=True)
            continue
        chemistry = [i for i, name in enumerate(table.names) if name.startswith("chemistry.")]
        eligible = (table.n_vetoes == 0) if args.screen == "veto" else None
        result = run_replay(
            table.X[:, chemistry],
            names,
            objectives,
            n_cheap,
            eligible=eligible,
            config=config,
            n_jobs=n_cpu,
        )
        result["screen"] = args.screen
        result["rows_without_layer_features"] = {
            name: int(np.isnan(objectives[:, j]).sum()) for j, name in enumerate(names)
        }
        constant[task] = result["constant_objectives"]
        write_replay(
            out / task,
            task,
            result,
            description=data[task].description,
            front=front_rows(table, objectives, names, result),
        )
        timings[f"planner_{task}"] = round(time.time() - t0, 1)
        print(f"[done]  planner {task}", flush=True)

    write_summary(out, tasks)
    timings["total"] = round(time.time() - started, 1)
    (out / "environment.json").write_text(
        json.dumps(
            {
                "git_commit": git_commit(REPO),
                "environment": describe_environment(),
                "cpu_workers": n_cpu,
                "gpus": n_gpu,
                "attached_shards": attached,
                "cache_use": cache_use,
                "skipped": {name: plan.skipped for name, (plan, _) in plans.items()},
                "constant_objectives": constant,
                "planner_skipped": planner_skipped,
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
