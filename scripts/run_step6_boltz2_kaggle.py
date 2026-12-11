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

1. Loads the pool (``--max-molecules N`` takes the same seeded random subset as Step 5, so
   ``--max-molecules 1000`` is exactly the pool whose Physics Step 5 already cached) and RANKS it
   with the CHEAP tier: Chemistry (direct RDKit) plus Physics read from the caches (the tracked
   ``artifacts/`` cache and any attached Dataset / notebook output) when they cover at least
   ``--cheap-physics-coverage`` (90%) of the pool. NOTHING is computed for the pool: no MACE, no
   ``rdkit_strain``, no Boltz-2 (Step 5 spent hours on exactly that). The cheap tier uses the
   formula fitted in Step 5 (``results/step5_planner/<task>/formula.json``, or ``--formula``).
2. Picks the subset WITHOUT looking at labels or at Boltz-2: the top of the cheap Pareto ranking
   (NSGA-II selection) plus seeded random CONTROLS (``--control-fraction``, default 25%).
   Physics (``rdkit_strain``, MACE) is then computed for the SUBSET only, reusing every cached row.
3. Runs Boltz-2 on the subset only, in an ISOLATED virtualenv: ``--boltz-cmd`` points at a
   ``boltz`` executable in its own environment, or ``--boltz-venv DIR`` / ``--auto-venv`` create
   one (default ``/tmp/boltz_venv``) so that boltz's ``numpy<2`` pin never touches the notebook's
   numpy>=2 / mace-torch stack. On Kaggle's Python 3.13 (boltz needs 3.10-3.12) the venv is a
   Python 3.12 one built with ``uv`` (installed on demand). ``--boltz-msa-server`` fetches ONE MSA
   per target and reuses it for every ligand; ``--boltz-kernels auto`` adds ``--no_kernels`` on a
   T4 (no Ampere kernels). Only the scalar affinity / confidence features are kept (they go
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
import tempfile
import time
from collections.abc import Sequence
from dataclasses import asdict
from datetime import UTC, datetime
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
    unusable_reason,
)

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
DEFAULT_OUT = REPO / "results" / "step6_boltz2"
STEP5_RESULTS = REPO / "results" / "step5_planner"
ALL_TARGETS = ("drd2", "5ht2a")
CHEAP_LAYERS = ("chemistry", "physics")
#: A dry run ranks the pool (to name the subset and its exact cost) only up to this many molecules:
#: ranking costs about 10-30 ms a molecule. Above it the plan gives the upper bound instead.
DRY_RUN_RANK_LIMIT = 2500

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
    p.add_argument(
        "--refresh-reports",
        action="store_true",
        help="rewrite boltz2_signal.csv, the signal in environment.json and summary.md in --out "
        "from the tracked boltz2_features.csv of each task, then exit: no Boltz-2, no GPU, no "
        "cache, nothing else is recomputed",
    )
    p.add_argument("--targets", nargs="+", choices=ALL_TARGETS, default=list(ALL_TARGETS))
    p.add_argument("--activities-path", action="append", default=[], metavar="KEY=PATH")
    p.add_argument("--uniprot-path", action="append", default=[], metavar="KEY=PATH")
    p.add_argument("--active-pchembl", type=float, help="binder if median pChEMBL >= this (6.0)")
    p.add_argument("--inactive-pchembl", type=float, help="non-binder if below this")
    p.add_argument(
        "--max-molecules",
        type=int,
        help="seeded random subset of this many molecules per task (the same sampling as Step 5: "
        "--max-molecules 1000 with the same --seed is the pool Step 5 cached, so nothing is "
        "recomputed for it)",
    )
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
    p.add_argument(
        "--cheap-physics-coverage",
        type=float,
        default=0.9,
        help="Physics joins the cheap ranking only when the caches hold it for at least this "
        "share of the pool (it is never computed for the pool); otherwise the pool is ranked "
        "by Chemistry alone",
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
    p.add_argument(
        "--boltz-msa-server",
        action="store_true",
        help="ask the public ColabFold MSA server for the target sequences (they leave the "
        "machine; they are public UniProt sequences). ONE call per target: its MSA is reused for "
        "every ligand. Default: single-sequence mode (`msa: empty`), which Boltz warns is "
        "suboptimal",
    )
    p.add_argument(
        "--boltz-msa-dir",
        metavar="DIR",
        help="precomputed MSAs, <UniProt id>.a3m / .csv per target; with --boltz-msa-server the "
        "fetched MSA is saved here, so a later run needs no server call",
    )
    p.add_argument(
        "--boltz-kernels",
        choices=("auto", "on", "off"),
        default="auto",
        help="boltz's cuequivariance kernels need an Ampere+ GPU: auto passes --no_kernels on "
        "older GPUs (a T4) when this boltz lists the flag; off always passes it; on never does",
    )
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
    if args.max_molecules is not None and args.max_molecules < args.n_molecules:
        raise SystemExit(
            f"--max-molecules ({args.max_molecules}) must be at least --n-molecules "
            f"({args.n_molecules}): the subset is chosen from that pool"
        )
    if not 0.0 <= args.cheap_physics_coverage <= 1.0:
        raise SystemExit("--cheap-physics-coverage must be in [0, 1]")


def shared_msa_dir(args: argparse.Namespace, cache_root: Path) -> str | None:
    """Where the target MSAs live. ``--boltz-msa-dir`` if given; with ``--boltz-msa-server`` and no
    directory, ``<cache root>/msa``: the seed process collects each target's MSA there and the
    per-GPU worker processes, which share no memory, read it from there instead of asking the
    server again. None in single-sequence mode (nothing to share)."""
    if args.boltz_msa_dir:
        return args.boltz_msa_dir
    return str(cache_root / "msa") if args.boltz_msa_server else None


def boltz_spec(command: str, args: argparse.Namespace, msa_dir: str | None = None) -> str:
    """The backend spec for Boltz-2. Specs are comma separated, so values may not contain one.
    ``msa_dir`` (``shared_msa_dir``) is the directory the processes share; it is only added in
    server mode (the cache fingerprint says "server" either way) or when ``--boltz-msa-dir``
    asks."""
    options = {
        "command": command,
        "accelerator": args.boltz_accelerator,
        "diffusion_samples": args.diffusion_samples,
        "seed": args.seed,
    }
    if args.boltz_cache:
        options["weights_cache"] = args.boltz_cache
    if args.boltz_msa_server:
        options["use_msa_server"] = "true"
    if args.boltz_msa_dir or (args.boltz_msa_server and msa_dir):
        options["msa_dir"] = args.boltz_msa_dir or msa_dir
    if args.boltz_kernels != "auto":
        options["no_kernels"] = "true" if args.boltz_kernels == "off" else "false"
    for key, value in options.items():
        if "," in str(value):
            raise SystemExit(f"the Boltz-2 {key} option may not contain a comma: {value!r}")
    return "boltz2:" + ",".join(f"{k}={v}" for k, v in options.items())


def boltz_msa_mode(args: argparse.Namespace) -> str:
    """Where the MSAs come from: the public server, files, or nowhere (single-sequence mode)."""
    if args.boltz_msa_server:
        return "server"
    return "files" if args.boltz_msa_dir else "empty"


def msa_state(msa_dir: str | None, target, mode: str) -> dict:
    """Whether the target's shared MSA file exists (the file the backend reads: ``<UniProt id or
    name>.a3m`` / ``.csv`` in ``msa_dir``). Only meaningful in server / files mode."""
    from molcompat.backends.biology.boltz2 import MSA_SUFFIXES

    state: dict = {"mode": mode, "dir": msa_dir, "file": None, "bytes": None}
    if msa_dir is not None:
        stem = target.identifier or target.name
        for suffix in MSA_SUFFIXES:
            path = Path(msa_dir) / f"{stem}{suffix}"
            if path.is_file():
                state.update(file=str(path), bytes=path.stat().st_size)
                break
    return state


def msa_line(task: str, state: dict, *, seed_log: str | None = None) -> str | None:
    """The one-line verdict printed in the notebook (None when no MSA is involved)."""
    if state["mode"] == "empty":
        return None
    if state["file"] is not None:
        return (
            f"[msa]   {task}: shared MSA ready, {state['bytes']} bytes at {state['file']}; "
            "the GPU workers reuse it and ask the MSA server for nothing"
        )
    where = f" (see {seed_log})" if seed_log else ""
    return (
        f"[msa]   {task}: NO shared MSA in {state['dir']} after the seed run{where}. Each GPU "
        "worker will fetch its own and every pair may ask the MSA server (slow). Put "
        "<UniProt id>.a3m there (--boltz-msa-dir) and re-run to avoid it"
    )


def describe_plan(plan, warm) -> dict:
    """A plan in a few lines for the dry run: which workers run in which phase, on which GPU and
    how many molecules each (a seed phase, if there is one, comes before the GPU shards)."""
    return {
        "seeded": plan.seeded,
        "phases": [
            [
                {
                    "worker": w.label,
                    "gpu": w.env.get("CUDA_VISIBLE_DEVICES"),
                    "molecules": w.n_molecules,
                }
                for w in phase
            ]
            for phase in plan.phases
        ],
        "skipped": plan.skipped,
        "warm": {spec: asdict(r) for spec, r in warm.items()},
    }


def announce_msa(task: str, state: dict, seed_log: str | None = None) -> None:
    line = msa_line(task, state, seed_log=seed_log)
    if line is not None:
        print(line, flush=True)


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


def physics_coverage(formula, table) -> float | None:
    """Share of the rows whose Physics layer has a score under ``formula`` (None: no such layer)."""
    scores = formula.layer_scores(table.columns())
    if "physics" not in scores:
        return None
    return float(np.isfinite(scores["physics"]).mean())


def cheap_matrix(
    formula, table, *, min_physics_coverage: float = 0.9
) -> tuple[list[str], np.ndarray]:
    """The cheap-tier objectives of every row: Chemistry always, Physics when the formula has it
    AND the caches hold it for at least ``min_physics_coverage`` of the rows. Physics is only ever
    READ for the pool (computing it costs hours), so a thinly cached layer would make the ranking
    depend on what happened to be cached: below the threshold the pool is ranked by Chemistry
    alone. Rows whose Physics is missing are then not selectable (their objective is NaN)."""
    scores = formula.layer_scores(table.columns())
    if "chemistry" not in scores:
        raise SystemExit(f"the formula has no chemistry layer (it has {sorted(scores)})")
    names = ["chemistry"]
    coverage = physics_coverage(formula, table)
    if coverage is not None and coverage > 0 and coverage >= min_physics_coverage:
        names.append("physics")
    return names, np.column_stack([np.asarray(scores[n], dtype=float) for n in names])


def cached_physics(specs: list[str], shard_dirs: list[str]) -> list[str]:
    """The Physics specs that some cache already holds a provider for. The ranking only READS
    features, and reading a backend nobody ever cached for is an error, so the others are left
    out (the subset's own physics run computes them)."""
    from molcompat.backends import FeatureCache
    from molcompat.backends.registry import parse_spec

    with tempfile.TemporaryDirectory(prefix="molcompat-providers-") as scratch:
        held = {p.name for p in FeatureCache(scratch, read_roots=shard_dirs).providers()}
    return [spec for spec in specs if parse_spec(spec)[0] in held]


def rank_table(pool, layers, min_coverage: float):
    """The pool's cheap-tier feature table. Unlike a benchmark table it tolerates a Physics layer
    that the caches hold only in part (or not at all): only Chemistry has to cover the pool."""
    from molcompat.benchmark.table import build_table, check_coverage

    table = build_table(
        layers,
        pool.molecules,
        pool.y,
        pool.groups,
        target=pool.target,
        notes=dict(pool.notes),
    )
    check_coverage(table, min_coverage, ["chemistry"])
    return table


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


def feature_direction(name: str) -> str:
    """``"up"`` when a HIGHER value of the feature means more compatible, ``"down"`` when a LOWER
    one does: the direction the default formula gives it (``DEFAULT_SHAPES``, the one place this
    is written down; for Boltz-2 only ``affinity_pred_value`` is ``"down"``: a lower value = a
    tighter predicted binder). A feature the table does not name counts as ``"up"``."""
    import fnmatch

    from molcompat.formula.spec import DEFAULT_SHAPES

    for pattern, _shape, direction in DEFAULT_SHAPES:
        if fnmatch.fnmatchcase(name, pattern):
            return "down" if direction == "down" else "up"
    return "up"


#: Columns of ``boltz2_signal.csv``, in this order. ``roc_auc_*`` is the PLAIN ROC-AUC of the stored
#: value against the label (1 = compatible / binder), so a feature where lower is better reads
#: BELOW 0.5 when it works; ``directional_roc_auc_*`` is the same after orienting the feature
#: (negating a ``"down"`` one), so 0.5 is always no signal and above 0.5 always a working signal.
SIGNAL_FIELDS = (
    "feature",
    "direction",
    "n_all",
    "n_pos_all",
    "n_neg_all",
    "roc_auc_all",
    "directional_roc_auc_all",
    "n_controls",
    "n_pos_controls",
    "n_neg_controls",
    "roc_auc_controls",
    "directional_roc_auc_controls",
)


def signal_rows(
    names: Sequence[str], X: np.ndarray, y: np.ndarray, roles: np.ndarray
) -> list[dict]:
    """Ranking power of every Boltz-2 feature on the subset: ROC-AUC against the label on all
    rows and on the random controls alone (the controls are the unbiased part), as the plain value
    and oriented by the feature's direction (see ``SIGNAL_FIELDS``), with the class counts behind
    each (a handful of non-binders makes an AUC imprecise)."""
    from molcompat.benchmark.metrics import roc_auc

    rows = []
    controls = roles == "control"
    for j, name in enumerate(names):
        if not name.startswith("biology.boltz2_"):
            continue
        column = X[:, j]
        sign = -1.0 if feature_direction(name) == "down" else 1.0
        entry: dict = {"feature": name, "direction": feature_direction(name)}
        for label, mask in (("all", np.ones(len(column), dtype=bool)), ("controls", controls)):
            ok = mask & np.isfinite(column)
            has_both = len(np.unique(y[ok])) == 2
            entry[f"n_{label}"] = int(ok.sum())
            entry[f"n_pos_{label}"] = int((y[ok] == 1).sum())
            entry[f"n_neg_{label}"] = int((y[ok] == 0).sum())
            entry[f"roc_auc_{label}"] = round(roc_auc(y[ok], column[ok]), 4) if has_both else None
            entry[f"directional_roc_auc_{label}"] = (
                round(roc_auc(y[ok], sign * column[ok]), 4) if has_both else None
            )
        rows.append({field: entry[field] for field in SIGNAL_FIELDS})
    return rows


def boltz_signal(table, roles: np.ndarray) -> list[dict]:
    """``signal_rows`` of a ``FeatureTable`` (the subset's table) and its per-row roles."""
    return signal_rows(table.names, table.X, table.y, roles)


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


def _better_when(row: dict) -> str:
    return {"up": "higher", "down": "lower"}.get(row.get("direction"), "n/a")


def _counts(row: dict, group: str) -> str:
    """``(n=30: 22 pos, 8 neg)``; just ``(n=30)`` for a row written before the class counts."""
    n = row[f"n_{group}"]
    pos, neg = row.get(f"n_pos_{group}"), row.get(f"n_neg_{group}")
    return f"(n={n})" if pos is None or neg is None else f"(n={n}: {pos} pos, {neg} neg)"


SIGNAL_NOTE = (
    "Directional ROC-AUC orients each feature so that its expected direction ranks the compatible "
    "class first (label 1, a binder): `affinity_pred_value` is negated (a lower value = a tighter "
    "predicted binder), every other feature is used as stored. 0.5 = no signal, 1 = perfect. The "
    "plain ROC-AUC is that of the stored value, so for a lower-is-better feature it is 1 minus the "
    "directional one: a plain 0.145 on `affinity_pred_value` is a directional 0.855, a strong "
    "signal and not a weak one. The controls are random molecules chosen without labels, the "
    "unbiased part of the subset; their ROC-AUCs rest on the few negatives counted above and are "
    "imprecise."
)


def _percent(value) -> str:
    return "n/a" if value is None else f"{value:.0%}"


def _why_not_ranked(n_pool: int, missing_formula: list[str]) -> str:
    if missing_formula:
        return f"no formula for {', '.join(missing_formula)} yet (run Step 5 or pass --formula)"
    return f"a pool of {n_pool} molecules exceeds the {DRY_RUN_RANK_LIMIT} a dry run ranks"


#: What ``environment.json`` records about the run that produced a task (kept per task, so that
#: targets run in different sessions, at different commits or with different settings, stay apart).
RUN_FIELDS = ("git_commit", "cpu_workers", "gpus", "boltz", "timings_seconds", "arguments")


def read_previous(out: Path, emit=print) -> dict:
    """The tasks an earlier run left in ``out``: ``{"tasks": {task: info}, "task_runs": {task:
    record}}``, from its ``environment.json``. Only well-formed entries are kept and a damaged or
    unreadable file counts as empty (said out loud), so reading it can never cost a run its end.
    A file written before ``task_runs`` existed gives every task its top-level run fields."""
    empty: dict = {"tasks": {}, "task_runs": {}}
    path = out / "environment.json"
    if not path.is_file():
        return empty
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        emit(f"[merge] ignoring {path}: unreadable ({type(exc).__name__}: {exc})")
        return empty
    raw = data.get("tasks") if isinstance(data, dict) else None
    if not isinstance(raw, dict):
        emit(f"[merge] ignoring {path}: it records no tasks")
        return empty
    tasks = {
        name: entry
        for name, entry in raw.items()
        if isinstance(entry, dict) and isinstance(entry.get("selection"), dict)
    }
    for name in sorted(set(raw) - set(tasks)):
        emit(f"[merge] dropping {name} from {path}: no selection recorded")
    legacy = {key: data[key] for key in RUN_FIELDS if key in data}
    recorded = data.get("task_runs") if isinstance(data.get("task_runs"), dict) else {}
    return {"tasks": tasks, "task_runs": {name: recorded.get(name, legacy) for name in tasks}}


def merge_results(
    previous: dict, info: dict, record: dict, emit=print
) -> tuple[list[str], dict, dict]:
    """``(task order, tasks, task_runs)`` after this run: the tasks it ran (``info``, with
    ``record`` as their run) replace their earlier entries; every other task of ``previous`` is
    kept as it was. A re-run that was SKIPPED (no Boltz-2 results) never replaces a task that had
    completed: its result files are still the earlier run's, so its entry (and run) stay, with the
    failed attempt noted. The order is the targets' own (DRD2, 5-HT2A), anything else after."""
    fresh = dict(info)
    for name, entry in info.items():
        earlier = previous["tasks"].get(name)
        if "skipped" in entry and earlier is not None and "skipped" not in earlier:
            emit(f"[merge] {name}: this run was skipped; keeping the completed earlier result")
            previous = {
                "tasks": {
                    **previous["tasks"],
                    name: {**earlier, "last_rerun_failed": entry["skipped"]},
                },
                "task_runs": previous["task_runs"],
            }
            del fresh[name]
    tasks = {**{k: v for k, v in previous["tasks"].items() if k not in fresh}, **fresh}
    runs = {k: v for k, v in previous["task_runs"].items() if k not in fresh}
    runs.update({name: record for name in fresh})
    canonical = [f"neuro-{key}" for key in ALL_TARGETS]
    order = [n for n in canonical if n in tasks] + sorted(n for n in tasks if n not in canonical)
    return order, tasks, runs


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
                "| Boltz-2 feature | better when | directional ROC-AUC, all subset | "
                "directional ROC-AUC, controls only | plain ROC-AUC, all / controls |",
                "|---|---|---|---|---|",
            ]
            for row in entry["boltz_signal"]:
                lines.append(
                    f"| {row['feature']} | {_better_when(row)} | "
                    f"{fmt(row.get('directional_roc_auc_all'))} {_counts(row, 'all')} | "
                    f"{fmt(row.get('directional_roc_auc_controls'))} {_counts(row, 'controls')} | "
                    f"{fmt(row['roc_auc_all'])} / {fmt(row['roc_auc_controls'])} |"
                )
            lines += ["", SIGNAL_NOTE]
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


def read_boltz_features(path: Path) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    """``(feature names, X, y, roles)`` from a task's ``boltz2_features.csv`` (an empty cell is a
    missing value)."""
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle))
    header, body = rows[0], rows[1:]
    names = header[3:]
    X = np.array([[float(v) if v != "" else np.nan for v in r[3:]] for r in body], dtype=float)
    X = X.reshape(len(body), len(names))
    y = np.array([float(r[2]) for r in body], dtype=float)
    roles = np.array([r[1] for r in body], dtype=object)
    return names, X, y, roles


def refresh_reports(out: Path, emit=print) -> list[str]:
    """Rebuild the signal tables of the tasks in ``out`` from their tracked
    ``boltz2_features.csv`` (``boltz2_signal.csv``, the ``boltz_signal`` of ``environment.json``,
    ``summary.md``), for results written before the signal carried its direction and class counts.
    Nothing else in ``environment.json`` changes; the planner section of ``summary.md`` is
    re-read from each task's ``planner.json``. Returns the refreshed tasks."""
    previous = read_previous(out, emit)
    path = out / "environment.json"
    if not previous["tasks"]:
        raise SystemExit(f"nothing to refresh: {path} records no Step 6 task")
    data = json.loads(path.read_text())
    refreshed = []
    for task in previous["tasks"]:
        features = out / task / "boltz2_features.csv"
        if not features.is_file():
            emit(f"[refresh] {task}: no boltz2_features.csv, left as it was")
            continue
        names, X, y, roles = read_boltz_features(features)
        rows = signal_rows(names, X, y, roles)
        for new, old in zip(rows, previous["tasks"][task].get("boltz_signal", []), strict=False):
            gap = abs((new["roc_auc_all"] or 0) - (old.get("roc_auc_all") or 0))
            if new["feature"] != old.get("feature") or gap > 5e-4:
                emit(f"[refresh] {task}: {new['feature']} no longer matches the recorded value")
        write_rows(out / task / "boltz2_signal.csv", rows)
        data["tasks"][task]["boltz_signal"] = rows
        previous["tasks"][task]["boltz_signal"] = rows
        refreshed.append(task)
    order, merged, _ = merge_results(previous, {}, {})
    path.write_text(json.dumps(data, indent=2, sort_keys=True, default=str) + "\n")
    write_summary(out, order, merged)
    emit(f"[refresh] {', '.join(refreshed) or 'nothing'}: signal tables and summary.md rewritten")
    return refreshed


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.refresh_reports:
        refresh_reports(Path(args.out))
        return 0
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

    from molcompat.backends.registry import list_backends, parse_spec
    from molcompat.benchmark.pipeline import LayerOptions, TaskOptions, build_layers, train
    from molcompat.formula import CompatibilityFormula
    from molcompat.planner import planner_objectives, run_replay, select_subset, write_replay
    from molcompat.runtime import cache_dir, describe_environment
    from molcompat.target import save_targets

    out = Path(args.out)
    tasks = [f"neuro-{key}" for key in args.targets]
    n_total = min(args.n_molecules, 24) if args.smoke else args.n_molecules
    folds = min(args.folds, 3) if args.smoke else args.folds
    n_boot = min(args.n_boot, 20) if args.smoke else args.n_boot
    # the same seeded sampling as Step 5 (``--max-molecules N``): the pool whose Physics is cached
    pool_sample = min(args.max_molecules or 90, 90) if args.smoke else args.max_molecules
    config = run5.replay_config(args)

    command, problem = resolve_boltz(args)
    cache_root = Path(args.cache_root) if args.cache_root else cache_dir() / "step6"
    msa_dir = shared_msa_dir(args, cache_root)
    biology = [boltz_spec(command, args, msa_dir)] if command else []
    if args.esm2:
        biology.append("esm2")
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
    scratch = tempfile.TemporaryDirectory(prefix="molcompat-step6-")  # a dry run writes here

    # ---- the cheap tier: RANK the pool, computing nothing for it ------------------------------
    # Chemistry is direct RDKit. Physics is only READ from the caches (tracked, attached, own):
    # MACE / rdkit_strain / Boltz-2 are expensive and see the selected subset, never the pool.
    rank_plan, _ = plan_with_warmup([], physics, cache_root=cache_root, **{**common, "warm": False})
    n_pool = sum(len(pool.molecules) for pool in pools.values())
    missing_formula = [t for t in tasks if not formula_path(args, t).is_file()]
    rankable = not args.dry_run or (n_pool <= DRY_RUN_RANK_LIMIT and not missing_formula)
    rank_physics = cached_physics(rank_plan.physics, rank_plan.shard_dirs)
    rank_layers = LayerOptions(
        physics=rank_physics,
        cache_dir=str(Path(scratch.name) / "merged" if args.dry_run else cache_root / "merged"),
        read_dirs=rank_plan.shard_dirs,
        cache_only=True,
        metabolites=metabolites,
    )
    ranked: dict[str, dict] = {}
    for task, pool in pools.items() if rankable else ():
        t0 = time.time()
        formula = CompatibilityFormula.load(locate_formula(args, task))
        table = rank_table(pool, build_layers(rank_layers), args.min_coverage)
        cheap_names, cheap = cheap_matrix(
            formula, table, min_physics_coverage=args.cheap_physics_coverage
        )
        eligible = (table.n_vetoes == 0) if args.screen == "veto" else None
        rng = np.random.default_rng([args.seed, len(task)])
        selection = select_subset(
            cheap, n_total, control_fraction=args.control_fraction, eligible=eligible, rng=rng
        )
        ranked[task] = {
            "table": table,
            "cheap_names": cheap_names,
            "cheap": cheap,
            "selection": selection,
            "chosen": tuple(table.smiles[i] for i in selection.rows),
            "physics_coverage": physics_coverage(formula, table),
            "seconds": round(time.time() - t0, 1),
        }
        print(
            f"[rank]  {task}: {len(table)} molecules ranked by {', '.join(cheap_names)} "
            f"(physics cached for {_percent(ranked[task]['physics_coverage'])}) in "
            f"{ranked[task]['seconds']} s; nothing computed for the pool",
            file=sys.stderr,  # a dry run prints its plan as JSON on stdout
            flush=True,
        )
    chosen_union = sorted({s for r in ranked.values() for s in r["chosen"]})

    # ---- the expensive tier is planned for the SUBSET only -------------------------------------
    physics_plan = physics_warm = pending = None
    if rankable:
        physics_plan, physics_warm = plan_with_warmup(
            chosen_union, physics, cache_root=cache_root, **common
        )
        try:  # informational: how much of the subset's Physics the caches already hold
            pending = cache_report(
                physics_plan.physics,
                listing=listing,
                n_gpu=n_gpu,
                smiles=chosen_union,
                read_roots=physics_plan.shard_dirs,
            )
        except Exception as exc:
            pending = {"error": f"{type(exc).__name__}: {exc}"}
        else:
            # a backend with nothing left to compute gets no worker (no GPU process just to find
            # out that the cache holds everything, as for the pool Step 5 already computed)
            idle = {parse_spec(spec)[0] for spec, r in pending.items() if r["pending"] == 0}
            physics_plan = physics_plan.without_backends(idle)
    biology_plans: dict[str, dict] = {}
    if args.dry_run and rankable and command:
        # the Boltz-2 workers of every task, as the real run would start them: a dry run that only
        # showed Physics could not tell whether the second GPU is used
        for task, rank in ranked.items():
            targets_file = save_targets(
                [pools[task].target], Path(scratch.name) / "targets" / f"{task}.json"
            )
            bio_plan, bio_warm = plan_with_warmup(
                list(rank["chosen"]),
                biology,
                cache_root=cache_root / "biology" / task,
                targets_file=str(targets_file),
                **common,
            )
            biology_plans[task] = describe_plan(bio_plan, bio_warm)
    summary = {
        "tasks": tasks,
        "pool": {task: len(pool.molecules) for task, pool in pools.items()},
        "max_molecules": pool_sample,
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
            "msa": boltz_msa_mode(args),
            "msa_dir": msa_dir,
            "kernels": args.boltz_kernels,
        },
        "formula": {
            task: {
                "path": str(formula_path(args, task)),
                "exists": formula_path(args, task).is_file(),
            }
            for task in tasks
        },
        "ranking": {
            "computes_for_the_pool": "nothing",
            "physics_read_from_cache": rank_physics,
            "min_physics_coverage": args.cheap_physics_coverage,
            "tasks": {
                task: {
                    "objectives": r["cheap_names"],
                    "physics_coverage": r["physics_coverage"],
                    "selection": r["selection"].to_dict(),
                }
                for task, r in ranked.items()
            }
            if rankable
            else (
                f"not computed in a dry run: {_why_not_ranked(n_pool, missing_formula)}; "
                f"the expensive tier is bounded by {n_total * len(tasks)} molecules "
                f"({n_total} per target), never the pool of {n_pool}"
            ),
        },
        **({"biology_plan": biology_plans} if args.dry_run else {}),
        "expensive_plan": {
            "molecules": len(chosen_union),
            "physics": physics_plan.to_dict(),
            "pending": pending,
            "warm": {spec: asdict(r) for spec, r in physics_warm.items()},
        }
        if rankable
        else None,
        "planner": asdict(config),
    }
    if args.dry_run:
        print(json.dumps(summary, indent=2))
        scratch.cleanup()
        return 0
    if problem:
        raise SystemExit(problem)
    print(json.dumps(summary, indent=2), flush=True)

    out.mkdir(parents=True, exist_ok=True)
    previous = read_previous(out)  # targets an earlier run (another session) left in this directory
    if previous["tasks"]:
        kept = sorted(set(previous["tasks"]) - set(tasks))
        print(
            f"[merge] {out} holds {', '.join(sorted(previous['tasks']))} from an earlier run; "
            f"this run writes {', '.join(tasks)} and keeps "
            f"{', '.join(kept) if kept else 'nothing else (it replaces its own tasks)'}",
            flush=True,
        )
    timings: dict[str, float] = {}
    for i, phase in enumerate(physics_plan.phases):
        t0 = time.time()
        run_phase(phase)
        timings[f"subset_physics_{i}"] = round(time.time() - t0, 1)

    info: dict[str, dict] = {}
    failed: list[str] = []
    for task, pool in pools.items():
        t0 = time.time()
        rank = ranked[task]
        table, selection = rank["table"], rank["selection"]
        cheap_names, cheap, chosen = rank["cheap_names"], rank["cheap"], rank["chosen"]
        task_out = out / task
        task_out.mkdir(parents=True, exist_ok=True)
        write_selection(task_out / "selection.csv", table, selection, cheap_names, cheap)
        info[task] = {
            "selection": selection.to_dict(),
            "cheap_objectives": cheap_names,
            "physics_coverage_of_pool": rank["physics_coverage"],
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
        msa_mode = boltz_msa_mode(args)
        announced = False
        for i, phase in enumerate(plan_bio.phases):
            t1 = time.time()
            run_phase(phase)
            timings[f"boltz_{task}_{i}"] = round(time.time() - t1, 1)
            if any(worker.label.endswith("/seed") for worker in phase):
                seed_log = next(w.log for w in phase if w.label.endswith("/seed"))
                announce_msa(task, msa_state(msa_dir, pool.target, msa_mode), seed_log)
                announced = True
        msa = msa_state(msa_dir, pool.target, msa_mode) if plan_bio.biology else None
        if msa is not None:
            info[task]["boltz_msa"] = msa
            if not announced and plan_bio.phases:  # one GPU, no seed phase: say it at the end
                announce_msa(task, msa)
        if not plan_bio.biology:
            info[task]["skipped"] = f"no Biology backend could run: {plan_bio.skipped}"
            print(f"[skip]  {task}: {info[task]['skipped']}", flush=True)
            failed.append(task)
            continue

        layer_options = LayerOptions(
            physics=physics_plan.physics,
            biology=plan_bio.biology,
            cache_dir=str(cache_root / "merged"),
            read_dirs=sorted({*physics_plan.shard_dirs, *plan_bio.shard_dirs}),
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

    timings["total"] = round(time.time() - started, 1)
    record = {
        "git_commit": git_commit(REPO),
        "finished_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cpu_workers": n_cpu,
        "gpus": n_gpu,
        "boltz": summary["boltz"],
        "timings_seconds": timings,
        "arguments": {k: v for k, v in vars(args).items()},
    }
    order, merged, runs = merge_results(previous, info, record)
    write_summary(out, order, merged)
    (out / "environment.json").write_text(
        json.dumps(
            {
                # the latest run, as before ...
                "git_commit": record["git_commit"],
                "environment": describe_environment(),
                "cpu_workers": n_cpu,
                "gpus": n_gpu,
                "boltz": record["boltz"],
                "timings_seconds": timings,
                "arguments": record["arguments"],
                # ... and every target in this directory, each with the run that produced it
                "tasks_this_run": list(info),
                "tasks": merged,
                "task_runs": runs,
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
