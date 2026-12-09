#!/usr/bin/env python
"""Run Step 6 on Kaggle: Boltz-2 on a bounded subset, so Biology varies per molecule and the
planner sees a true 3-objective (Physics x Chemistry x Biology) Pareto front.

    python scripts/run_step6_boltz2_kaggle.py --dry-run     # the plan, nothing run
    python scripts/kaggle_run.py --stage step6              # the whole thing, with export + push

With ONE target the ESM-2 features are the same for every molecule, so Step 5's Biology objective
is constant and its "3-objective" planning is really 2-objective. Boltz-2 scores each
(molecule, target) pair, which is the only per-molecule Biology signal here, but it costs minutes
per molecule on a GPU. This step therefore runs it on a BOUNDED subset (``--n-molecules``,
default 120) of each target-bound task (``neuro-drd2``, ``neuro-5ht2a``):

1. Loads the whole pool and scores it with the CHEAP tier (Chemistry, and Physics from the cache:
   the tracked ``artifacts/`` cache and any attached dataset are read first, so nothing computed
   before is computed again). The cheap tier uses the formula fitted in Step 5
   (``results/step5_planner/<task>/formula.json``, or ``--formula``).
2. Picks the subset WITHOUT looking at labels or at Boltz-2: the top of the cheap Pareto ranking
   (NSGA-II selection) plus seeded random CONTROLS (``--control-fraction``, default 25%).
3. Runs Boltz-2 on the subset only, in an ISOLATED virtualenv: ``--boltz-cmd`` points at a
   ``boltz`` executable in its own environment, or ``--boltz-venv DIR`` / ``--auto-venv`` create
   one (default ``/tmp/boltz_venv``) so that boltz's ``numpy<2`` pin never touches the notebook's
   numpy>=2 / mace-torch stack. Only the scalar affinity / confidence features are kept (they go
   to the feature cache, which ``kaggle_run.py`` exports to ``artifacts/``); MSAs, structures and
   logs stay in a temporary directory.
4. Fits the formula on the subset with all three layers, reports each Boltz-2 feature's ranking
   power on the subset and on the controls alone, and REPLAYS the planner over the subset with
   three objectives (``planner.json``, ``pareto_front.csv`` ...).
5. Writes compact results (JSON, CSV, SVG, markdown) to ``results/step6_boltz2/``.

Limits (also stated in every report): the subset is a BIASED sample (top cheap candidates plus
controls), so benchmark numbers on it are not estimates for the pool; only the controls are a
random sample of the remainder. The formula is fitted on the subset's own labels, so the planner
replay is in-sample. Boltz-2 affinity values are the raw model output (lower = tighter binding
per the Boltz docs), never converted. The Boltz-2 GPU path was never run in development; it is
tested here only through a fake ``boltz`` executable.
"""

import argparse
import csv
import importlib.util
import json
import os
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from molcompat.artifacts import add_workspace_arguments, setup_runner
from molcompat.parallel import (
    BLAS_ENV,
    detect_gpus,
    git_commit,
    plan_with_warmup,
    run_phase,
    unusable_reason,
)

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
DEFAULT_OUT = REPO / "results" / "step6_boltz2"
STEP5_RESULTS = REPO / "results" / "step5_planner"
ALL_TARGETS = ("drd2", "5ht2a")
CHEAP_LAYERS = ("chemistry", "physics")

#: A smoke run only checks the plumbing, so the formula searches a tiny grid.
SMOKE_FORMULA_GRID = {"l2_grid": (0.1, 0.01), "weight_penalties": (1.0,), "directions": ("strict",)}


def step5():
    """The Step 5 runner module (shared option parsing and report helpers)."""
    name = "run_step5_kaggle"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def build_parser() -> argparse.ArgumentParser:
    from molcompat.planner import ACQUISITIONS

    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", default=str(DEFAULT_OUT), help="results directory (tracked in git)")
    p.add_argument("--targets", nargs="+", choices=ALL_TARGETS, default=list(ALL_TARGETS))
    p.add_argument("--activities-path", action="append", default=[], metavar="KEY=PATH")
    p.add_argument("--uniprot-path", action="append", default=[], metavar="KEY=PATH")
    p.add_argument("--active-pchembl", type=float, help="binder if median pChEMBL >= this (6.0)")
    p.add_argument("--inactive-pchembl", type=float, help="non-binder if below this")
    # the subset
    p.add_argument(
        "--n-molecules",
        type=int,
        default=120,
        help="molecules per target that get Boltz-2: top cheap candidates + controls (100-150)",
    )
    p.add_argument(
        "--control-fraction",
        type=float,
        default=0.25,
        help="share of the subset drawn at random from the rest, as unbiased controls",
    )
    p.add_argument(
        "--formula",
        default="auto",
        help="formula that ranks the cheap tier: a JSON file, or 'auto' for "
        "results/step5_planner/<task>/formula.json (run Step 5 first)",
    )
    p.add_argument("--screen", choices=("veto", "none"), default="veto")
    p.add_argument("--seed", type=int, default=0)
    # Boltz-2
    p.add_argument("--boltz-cmd", help="the `boltz` executable of an isolated venv (used as is)")
    p.add_argument("--boltz-venv", metavar="DIR", help="create / reuse an isolated venv here")
    p.add_argument(
        "--auto-venv", action="store_true", help="create the isolated venv at /tmp/boltz_venv"
    )
    p.add_argument(
        "--boltz-cache", metavar="DIR", help="Boltz weights directory (attached dataset)"
    )
    p.add_argument("--diffusion-samples", type=int, default=1)
    p.add_argument("--boltz-accelerator", choices=("gpu", "cpu"), default="gpu")
    p.add_argument("--esm2", action="store_true", help="also add ESM-2 (constant for one target)")
    # physics and the benchmark on the subset
    p.add_argument("--physics", action="append", help="physics backends (default: rdkit_strain)")
    p.add_argument("--mace", default="mace:model=medium", help="MACE spec used when a GPU exists")
    p.add_argument("--no-mace", action="store_true", help="never add MACE")
    p.add_argument(
        "--metabolites", nargs="?", const="auto", default="auto", help="Human-GEM features"
    )
    p.add_argument("--no-metabolites", action="store_true")
    p.add_argument("--methods", default="prevalence,qed,cns_mpo4,formula,logreg")
    p.add_argument("--folds", type=int, default=3)
    p.add_argument("--n-boot", type=int, default=500)
    # planner replay (over the subset: small, untuned working defaults)
    p.add_argument(
        "--acquisitions", nargs="+", choices=ACQUISITIONS, default=["pareto", "hvi", "random"]
    )
    p.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2])
    p.add_argument("--fractions", nargs="+", type=float, default=[0.2, 0.4, 0.6])
    p.add_argument("--surrogate", choices=("ridge", "trees"), default="ridge")
    p.add_argument("--n-init", type=int, default=24)
    p.add_argument("--batch-size", type=int, default=8, dest="plan_batch")
    p.add_argument("--n-models", type=int, default=8)
    p.add_argument("--beta", type=float, default=1.0)
    p.add_argument("--explore-fraction", type=float, default=0.2)
    p.add_argument("--baseline-seeds", type=int, default=20)
    # infrastructure
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="GPUs to use (default: detect)")
    p.add_argument("--cache-root", help="feature cache directory (default: <cache dir>/step6)")
    p.add_argument("--precompute-batch", type=int, default=16, help="Boltz-2 pairs per batch")
    p.add_argument("--attached-cache", action="append", default=[], metavar="DIR")
    p.add_argument("--no-warm", action="store_true", help="do not pre-fetch weights first")
    p.add_argument("--min-coverage", type=float, default=0.9)
    add_workspace_arguments(p)
    p.add_argument("--smoke", action="store_true", help="tiny end-to-end check (few molecules)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return p


def validate(args: argparse.Namespace) -> None:
    if args.n_molecules < 4:
        raise SystemExit("--n-molecules must be at least 4")
    if not 0.0 <= args.control_fraction < 1.0:
        raise SystemExit("--control-fraction must be in [0, 1)")
    if args.diffusion_samples < 1:
        raise SystemExit("--diffusion-samples must be >= 1")
    if "formula" not in args.methods.split(","):
        raise SystemExit("--methods must include 'formula': the objectives come from it")


def boltz_spec(command: str, args: argparse.Namespace) -> str:
    """The backend spec for Boltz-2. Specs are comma separated, so values may not contain one."""
    options = {
        "command": command,
        "accelerator": args.boltz_accelerator,
        "diffusion_samples": args.diffusion_samples,
        "seed": args.seed,
    }
    if args.boltz_cache:
        options["weights_cache"] = args.boltz_cache
    for key, value in options.items():
        if "," in str(value):
            raise SystemExit(f"the Boltz-2 {key} option may not contain a comma: {value!r}")
    return "boltz2:" + ",".join(f"{k}={v}" for k, v in options.items())


def resolve_boltz(args: argparse.Namespace) -> tuple[str | None, str | None]:
    """``(command, problem)``: the boltz command, or why there is none. A dry run never creates
    the venv; it names where it would go."""
    from molcompat.backends.biology import boltz_env as env

    if args.dry_run:
        if args.boltz_cmd:
            return args.boltz_cmd, None
        venv = args.boltz_venv or (env.DEFAULT_VENV if args.auto_venv else None)
        if venv is not None:
            return str(env.venv_executable(venv)), None
    try:
        command = env.resolve_boltz_command(
            args.boltz_cmd,
            venv=args.boltz_venv,
            auto_venv=args.auto_venv,
            emit=lambda m: print(m, flush=True),
        )
    except env.BoltzEnvError as exc:
        return None, str(exc)
    return command, None


def formula_path(args: argparse.Namespace, task: str) -> Path:
    if args.formula != "auto":
        return Path(args.formula)
    return STEP5_RESULTS / task / "formula.json"


def locate_formula(args: argparse.Namespace, task: str) -> Path:
    path = formula_path(args, task)
    if not path.is_file():
        raise SystemExit(
            f"no formula for the cheap tier at {path}: run Step 5 first "
            "(`kaggle_run.py --stage step5`) or pass --formula FILE"
        )
    return path


def cheap_matrix(formula, table) -> tuple[list[str], np.ndarray]:
    """The cheap-tier objectives of every row: Chemistry always, Physics when the formula has it
    and some row has features for it."""
    scores = formula.layer_scores(table.columns())
    if "chemistry" not in scores:
        raise SystemExit(f"the formula has no chemistry layer (it has {sorted(scores)})")
    names = ["chemistry"]
    if "physics" in scores and np.isfinite(scores["physics"]).any():
        names.append("physics")
    return names, np.column_stack([np.asarray(scores[n], dtype=float) for n in names])


def write_selection(path: Path, table, selection, cheap_names, cheap) -> Path:
    roles = selection.roles()
    rank = {int(i): r for r, i in enumerate(selection.top)}
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "role", "cheap_rank", *cheap_names, "label"])
        for i in selection.rows:
            writer.writerow(
                [
                    table.smiles[i],
                    roles[i],
                    rank.get(int(i), ""),
                    *[round(float(v), 6) for v in cheap[i]],
                    int(table.y[i]),
                ]
            )
    return path


def boltz_signal(table, roles: np.ndarray) -> list[dict]:
    """Ranking power of every Boltz-2 feature on the subset: ROC-AUC against the label on all
    rows and on the random controls alone (the controls are the unbiased part). 0.5 is no signal;
    for ``affinity_pred_value`` LOWER means tighter binding, so a value below 0.5 is the
    expected direction there."""
    from molcompat.benchmark.metrics import roc_auc

    rows = []
    controls = roles == "control"
    for j, name in enumerate(table.names):
        if not name.startswith("biology.boltz2_"):
            continue
        column = table.X[:, j]
        entry = {"feature": name}
        for label, mask in (("all", np.ones(len(column), dtype=bool)), ("controls", controls)):
            ok = mask & np.isfinite(column)
            has_both = len(np.unique(table.y[ok])) == 2
            entry[f"n_{label}"] = int(ok.sum())
            entry[f"roc_auc_{label}"] = (
                round(roc_auc(table.y[ok], column[ok]), 4) if has_both else None
            )
        rows.append(entry)
    return rows


def write_rows(path: Path, rows: list[dict]) -> Path | None:
    if not rows:
        return None
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def fmt(value) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def write_summary(out: Path, tasks: list[str], info: dict) -> Path:
    lines = [
        "# Step 6: Boltz-2 on a bounded subset (true per-molecule Biology)",
        "",
        "Each task's subset is the top of the CHEAP Pareto ranking plus random controls (chosen "
        "without labels or Boltz-2 scores). It is a BIASED sample: benchmark numbers below are "
        "not estimates for the pool, and the formula is fitted on the subset's own labels, so "
        "the planner replay is in-sample. Boltz-2 affinity values are raw model output (lower = "
        "tighter binding).",
    ]
    for task in tasks:
        entry = info.get(task)
        if not entry:
            continue
        sel = entry["selection"]
        lines += [
            "",
            f"## {task}",
            "",
            f"Pool {sel['n_pool']} molecules ({sel['n_selectable']} selectable); subset "
            f"{sel['n_top']} top + {sel['n_controls']} controls; cheap objectives "
            f"{', '.join(entry['cheap_objectives'])}.",
        ]
        if entry.get("boltz_signal"):
            lines += [
                "",
                "| Boltz-2 feature | ROC-AUC (all subset) | ROC-AUC (controls only) |",
                "|---|---|---|",
            ]
            for row in entry["boltz_signal"]:
                lines.append(
                    f"| {row['feature']} | {fmt(row['roc_auc_all'])} (n={row['n_all']}) | "
                    f"{fmt(row['roc_auc_controls'])} (n={row['n_controls']}) |"
                )
        if entry.get("skipped"):
            lines += ["", f"**Skipped.** {entry['skipped']}"]
        planner = out / task / "planner.json"
        if planner.exists():
            result = json.loads(planner.read_text())
            fraction = max(result["fraction_targets"], key=float)
            lines += [
                "",
                f"Planner replay over the subset ({result['n_candidates']} candidates, true "
                f"front {result['true_front_size']}, objectives "
                f"{', '.join(result['objectives'])}): recall at {float(fraction):.0%} evaluated.",
                "",
                "| method | recall | hypervolume ratio |",
                "|---|---|---|",
            ]
            for method, m in result["methods"].items():
                point = m["at_fraction"][fraction]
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


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()
    workspace = setup_runner(args)
    validate(args)
    n_cpu = args.jobs or os.cpu_count() or 1
    n_gpu = args.gpus if args.gpus is not None else detect_gpus()
    for name in BLAS_ENV:
        os.environ.setdefault(name, "1")
    run5 = step5()
    activities = run5.parse_pairs(args.activities_path, "--activities-path")
    uniprots = run5.parse_pairs(args.uniprot_path, "--uniprot-path")

    from molcompat.backends.registry import list_backends
    from molcompat.benchmark.pipeline import (
        LayerOptions,
        TaskOptions,
        build_layers,
        make_table,
        train,
    )
    from molcompat.formula import CompatibilityFormula
    from molcompat.planner import planner_objectives, run_replay, select_subset, write_replay
    from molcompat.runtime import cache_dir, describe_environment
    from molcompat.target import save_targets

    out = Path(args.out)
    tasks = [f"neuro-{key}" for key in args.targets]
    n_total = min(args.n_molecules, 24) if args.smoke else args.n_molecules
    folds = min(args.folds, 3) if args.smoke else args.folds
    n_boot = min(args.n_boot, 20) if args.smoke else args.n_boot
    pool_sample = 90 if args.smoke else None
    config = run5.replay_config(args)

    command, problem = resolve_boltz(args)
    biology = [boltz_spec(command, args)] if command else []
    if args.esm2:
        biology.append("esm2")
    cache_root = Path(args.cache_root) if args.cache_root else cache_dir() / "step6"
    listing = {item.name: item for item in list_backends()}
    physics = list(args.physics or ["rdkit_strain"])
    if n_gpu >= 1 and not args.no_mace and not any(s.startswith("mace") for s in physics):
        physics.append(args.mace)
    common = dict(
        n_cpu=n_cpu,
        n_gpu=n_gpu,
        listing=listing,
        batch_size=args.precompute_batch,
        dry_run=args.dry_run,
        extra_attached=[*workspace.attached, *args.attached_cache],
        warm=not args.no_warm,
    )
    metabolites = None if args.no_metabolites else args.metabolites
    options = {
        task: TaskOptions(
            task=task,
            path=activities.get(task.removeprefix("neuro-")),
            target_path=uniprots.get(task.removeprefix("neuro-")),
            active_pchembl=args.active_pchembl,
            inactive_pchembl=args.inactive_pchembl,
            sample=pool_sample,
            sample_seed=args.seed,
        )
        for task in tasks
    }
    pools = {task: opts.load() for task, opts in options.items()}

    # ---- the cheap tier on the whole pool ----------------------------------------------------
    union = sorted({m.smiles for pool in pools.values() for m in pool.molecules})
    cheap_plan, cheap_warm = plan_with_warmup(union, physics, cache_root=cache_root, **common)
    summary = {
        "tasks": tasks,
        "pool": {task: len(pool.molecules) for task, pool in pools.items()},
        "n_molecules_per_target": n_total,
        "control_fraction": args.control_fraction,
        "cpu_workers": n_cpu,
        "gpus": n_gpu,
        "workspace": workspace.to_dict(),
        "boltz": {
            "unusable": unusable_reason(biology[0], listing, n_gpu, "targets.json")
            if command
            else problem,
            "command": command,
            "problem": problem,
            "spec": biology[0] if command else None,
            "isolated_venv": bool(args.boltz_venv or args.auto_venv) and not args.boltz_cmd,
        },
        "formula": {
            task: {
                "path": str(formula_path(args, task)),
                "exists": formula_path(args, task).is_file(),
            }
            for task in tasks
        },
        "cheap_plan": cheap_plan.to_dict(),
        "warm": {spec: asdict(r) for spec, r in cheap_warm.items()},
        "planner": asdict(config),
    }
    if args.dry_run:
        print(json.dumps(summary, indent=2))
        return 0
    if problem:
        raise SystemExit(problem)
    print(json.dumps(summary, indent=2), flush=True)

    out.mkdir(parents=True, exist_ok=True)
    timings: dict[str, float] = {}
    for i, phase in enumerate(cheap_plan.phases):
        t0 = time.time()
        run_phase(phase)
        timings[f"cheap_precompute_{i}"] = round(time.time() - t0, 1)

    cheap_layers = LayerOptions(
        physics=cheap_plan.physics,
        cache_dir=str(cache_root / "merged"),
        read_dirs=cheap_plan.shard_dirs,
        cache_only=True,
        metabolites=metabolites,
    )
    info: dict[str, dict] = {}
    failed: list[str] = []
    for task, pool in pools.items():
        t0 = time.time()
        formula = CompatibilityFormula.load(locate_formula(args, task))
        table = make_table(pool, build_layers(cheap_layers), None, args.min_coverage)
        cheap_names, cheap = cheap_matrix(formula, table)
        eligible = (table.n_vetoes == 0) if args.screen == "veto" else None
        rng = np.random.default_rng([args.seed, len(task)])
        selection = select_subset(
            cheap, n_total, control_fraction=args.control_fraction, eligible=eligible, rng=rng
        )
        chosen = tuple(table.smiles[i] for i in selection.rows)
        task_out = out / task
        task_out.mkdir(parents=True, exist_ok=True)
        write_selection(task_out / "selection.csv", table, selection, cheap_names, cheap)
        info[task] = {
            "selection": selection.to_dict(),
            "cheap_objectives": cheap_names,
            "formula": str(locate_formula(args, task)),
            "label_balance": {
                "subset_positive": int(table.y[selection.rows].sum()),
                "subset_negative": int((1 - table.y[selection.rows]).sum()),
            },
        }
        print(
            f"[select] {task}: {len(selection.top)} top + {len(selection.controls)} controls "
            f"of {selection.n_selectable} selectable ({', '.join(cheap_names)})",
            flush=True,
        )

        # ---- the expensive tier, on the subset only ----------------------------------------
        targets_file = save_targets([pool.target], cache_root / "targets" / f"{task}.json")
        plan_bio, warm_bio = plan_with_warmup(
            list(chosen),
            biology,
            cache_root=cache_root / "biology" / task,
            targets_file=str(targets_file),
            **common,
        )
        info[task]["biology_plan"] = plan_bio.to_dict()
        info[task]["biology_warm"] = {spec: asdict(r) for spec, r in warm_bio.items()}
        for i, phase in enumerate(plan_bio.phases):
            t1 = time.time()
            run_phase(phase)
            timings[f"boltz_{task}_{i}"] = round(time.time() - t1, 1)
        if not plan_bio.biology:
            info[task]["skipped"] = f"no Biology backend could run: {plan_bio.skipped}"
            print(f"[skip]  {task}: {info[task]['skipped']}", flush=True)
            failed.append(task)
            continue

        layer_options = LayerOptions(
            physics=cheap_plan.physics,
            biology=plan_bio.biology,
            cache_dir=str(cache_root / "merged"),
            read_dirs=sorted({*cheap_plan.shard_dirs, *plan_bio.shard_dirs}),
            cache_only=True,
            metabolites=metabolites,
        )
        subset_options = TaskOptions(**{**vars(options[task]), "sample": None, "molecules": chosen})
        outcome = train(
            subset_options,
            layer_options,
            task_out,
            methods=[m.strip() for m in args.methods.split(",") if m.strip()],
            n_splits=folds,
            seed=args.seed,
            n_boot=n_boot,
            n_jobs=n_cpu,
            min_coverage=args.min_coverage,
            formula_options=SMOKE_FORMULA_GRID if args.smoke else None,
        )
        sub = outcome.table
        sub_roles = selection.roles()[selection.rows]  # pool order == subset order
        by_smiles = dict(zip((table.smiles[i] for i in selection.rows), sub_roles, strict=True))
        roles = np.array([by_smiles.get(s, "") for s in sub.smiles], dtype=object)
        signal = boltz_signal(sub, roles)
        write_rows(task_out / "boltz2_signal.csv", signal)
        info[task]["boltz_signal"] = signal
        write_boltz_features(task_out / "boltz2_features.csv", sub, roles)
        print(f"[done]  train {task}", flush=True)

        final = outcome.final_formula
        try:
            names, n_cheap, objectives = planner_objectives(final.layer_scores(sub.columns()))
        except ValueError as exc:
            info[task]["planner_skipped"] = str(exc)
            print(f"[skip]  planner {task}: {exc}", flush=True)
            continue
        chemistry = [i for i, n in enumerate(sub.names) if n.startswith("chemistry.")]
        eligible_sub = (sub.n_vetoes == 0) if args.screen == "veto" else None
        result = run_replay(
            sub.X[:, chemistry],
            names,
            objectives,
            n_cheap,
            eligible=eligible_sub,
            config=config,
            n_jobs=n_cpu,
        )
        result["screen"] = args.screen
        result["objectives"] = names
        result["rows_without_layer_features"] = {
            name: int(np.isnan(objectives[:, j]).sum()) for j, name in enumerate(names)
        }
        write_objectives(task_out / "objectives.csv", sub, roles, names, objectives)
        front = run5.front_rows(sub, objectives, names, result)
        role_of = dict(zip(sub.smiles, roles, strict=True))
        for row in front:
            row["role"] = role_of.get(row["smiles"], "")
        write_replay(
            task_out,
            task,
            result,
            description=pool.description + " (Step 6 subset: top cheap candidates + controls)",
            front=front,
        )
        info[task]["objectives"] = names
        info[task]["constant_objectives"] = result["constant_objectives"]
        timings[f"task_{task}"] = round(time.time() - t0, 1)
        print(f"[done]  planner {task}", flush=True)

    write_summary(out, tasks, info)
    timings["total"] = round(time.time() - started, 1)
    (out / "environment.json").write_text(
        json.dumps(
            {
                "git_commit": git_commit(REPO),
                "environment": describe_environment(),
                "cpu_workers": n_cpu,
                "gpus": n_gpu,
                "tasks": info,
                "boltz": summary["boltz"],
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
    if failed:
        print(
            f"[FAIL] no Boltz-2 results for {', '.join(failed)}: Step 6 needs a working `boltz` "
            "(--boltz-cmd / --boltz-venv / --auto-venv)",
            flush=True,
        )
        return 1
    return 0


def write_objectives(path: Path, table, roles: np.ndarray, names: list[str], objectives) -> Path:
    """Every subset molecule with its objective values and whether it is on the (finite-rows)
    Pareto front: the data behind the paper's front plots (compact: <= ~150 rows)."""
    from molcompat.pareto import non_dominated_mask

    finite = np.isfinite(objectives).all(axis=1)
    on_front = np.zeros(len(finite), dtype=bool)
    if finite.any():
        on_front[np.flatnonzero(finite)] = non_dominated_mask(objectives[finite])
    cns = table.names.index("chemistry.cns_mpo4") if "chemistry.cns_mpo4" in table.names else None
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "smiles",
                "label",
                "role",
                *names,
                *(["cns_mpo4"] if cns is not None else []),
                "on_front",
            ]
        )
        for i in range(len(table.y)):
            values = ["" if not np.isfinite(v) else round(float(v), 6) for v in objectives[i]]
            extra = []
            if cns is not None:
                extra = [
                    "" if not np.isfinite(table.X[i, cns]) else round(float(table.X[i, cns]), 4)
                ]
            writer.writerow(
                [table.smiles[i], int(table.y[i]), roles[i], *values, *extra, int(on_front[i])]
            )
    return path


def write_boltz_features(path: Path, table, roles: np.ndarray) -> Path | None:
    """The scalar Boltz-2 features of every subset molecule (compact: <= ~150 rows)."""
    columns = [j for j, n in enumerate(table.names) if n.startswith("biology.boltz2_")]
    if not columns:
        return None
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "role", "label", *[table.names[j] for j in columns]])
        for i in range(len(table.y)):
            values = [
                "" if not np.isfinite(table.X[i, j]) else round(float(table.X[i, j]), 6)
                for j in columns
            ]
            writer.writerow([table.smiles[i], roles[i], int(table.y[i]), *values])
    return path


if __name__ == "__main__":
    sys.exit(main())
