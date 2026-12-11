#!/usr/bin/env python
"""CPU-only fingerprint baselines (ECFP4 + logistic regression, nearest-active Tanimoto) on the
tracked Step 4 v3 / Step 5 splits, paired with the tracked formula.

    python scripts/run_fingerprint_baselines.py --dry-run    # the plan and the alignment check
    python scripts/run_fingerprint_baselines.py              # all five tasks, every core
    python scripts/kaggle_run.py --stage baselines           # the same, plus push (Kaggle)

What it does, per task of ``results/step4_v3_benchmark/`` (clintox-tox, clintox-approved,
approved-withdrawn) and ``results/step5_planner/`` (neuro-drd2, neuro-5ht2a):

1. Reads the tracked ``oof_predictions.csv`` (the benchmark's molecules, scaffolds and labels, in
   its order) and ``benchmark.json`` (seed, folds, resamples). No dataset is downloaded.
2. CHECKS that the rows and the scaffold folds rebuilt from them are the benchmark's (fold sizes,
   every tracked method's estimate reproduced on those folds) and stops with an error if not.
3. Fits ``ecfp4-logreg`` and ``tanimoto-nn`` by nested scaffold CV on those folds (training folds
   only; ``C`` by an inner CV) and scores them on the same bootstrap resamples as the tracked
   formula, so ``paired_vs_reference`` is the exact paired difference formula minus method. The
   tracked ``logreg`` is carried in unchanged and must reproduce its tracked paired interval.
4. Writes ``results/fingerprint_baselines/<task>/`` (``benchmark.json``, ``report.md``,
   ``summary.csv``, ``oof_predictions.csv``, ``run.json``), ``summary.md`` and
   ``environment.json``. The tracked Step 4 / Step 5 outputs are only read, never changed.

The only heavy part is the nested CV (expected to take minutes on Kaggle's CPUs; not
measured); no GPU is used.
``--smoke`` runs the first rows of each task with 3 folds and a few resamples into
``results/_smoke/`` (plumbing only: its numbers are not results).
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS = REPO / "results"
DEFAULT_OUT = DEFAULT_RESULTS / "fingerprint_baselines"
SMOKE_OUT = DEFAULT_RESULTS / "_smoke" / "baselines"


def build_parser() -> argparse.ArgumentParser:
    from molcompat.artifacts import add_workspace_arguments
    from molcompat.benchmark.baselines import SOURCE_EXPERIMENTS
    from molcompat.benchmark.methods import FINGERPRINT_METHODS

    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument(
        "--results",
        default=str(DEFAULT_RESULTS),
        help="the tracked results directory to read the Step 4 / Step 5 predictions from",
    )
    p.add_argument(
        "--out",
        help=f"where to write (default: {DEFAULT_OUT.relative_to(REPO)}, tracked in git; "
        f"with --smoke {SMOKE_OUT.relative_to(REPO)})",
    )
    p.add_argument(
        "--sources",
        nargs="+",
        default=list(SOURCE_EXPERIMENTS),
        help="experiments holding the tracked predictions, in order of preference",
    )
    p.add_argument("--tasks", nargs="+", help="only these tasks (default: every tracked task)")
    p.add_argument(
        "--methods",
        default=",".join(FINGERPRINT_METHODS),
        help="comma-separated fingerprint methods (default: both)",
    )
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="accepted for kaggle_run.py; no GPU is used")
    add_workspace_arguments(p)  # --artifacts / --no-repo-cache: accepted, unused (no cache)
    p.add_argument("--smoke", action="store_true", help="tiny end-to-end check (few molecules)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and run nothing")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()
    from molcompat.artifacts import live_logs
    from molcompat.benchmark import baselines as B
    from molcompat.benchmark.tasks import TASKS
    from molcompat.parallel import BLAS_ENV, git_commit
    from molcompat.runtime import describe_environment

    live_logs()
    for name in BLAS_ENV:  # parallelism is across processes: keep each one's BLAS single-threaded
        os.environ.setdefault(name, "1")
    n_jobs = args.jobs or os.cpu_count() or 1
    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    out = Path(args.out) if args.out else (SMOKE_OUT if args.smoke else DEFAULT_OUT)

    directories = B.discover_tracked(args.results, args.sources)
    if args.tasks:
        unknown = sorted(set(args.tasks) - {d.name for d in directories})
        if unknown:
            print(
                f"no tracked predictions for {unknown} under {args.results} "
                f"({', '.join(args.sources)})",
                file=sys.stderr,
            )
            return 2
        directories = [d for d in directories if d.name in set(args.tasks)]
    if not directories:
        print(f"no tracked oof_predictions.csv under {args.results}", file=sys.stderr)
        return 2

    try:
        for directory in directories:  # the output root gets summary.md / environment.json too
            for target in (out, out / directory.name):
                B.refuse_source_output(target, B.load_tracked(directory))
    except ValueError as exc:
        print(f"refusing to write: {exc}", file=sys.stderr)
        return 2

    plan = {"out": str(out), "methods": methods, "cpu_workers": n_jobs, "smoke": args.smoke}
    plan["tasks"] = []
    failures: list[str] = []
    for directory in directories:
        tracked = B.load_tracked(directory)
        entry = {
            "task": tracked.task,
            "source": f"{tracked.experiment}/{tracked.task}",
            "n_molecules": len(tracked),
            "n_compatible": int(tracked.y.sum()),
            "n_splits": tracked.benchmark["n_splits"],
            "seed": tracked.benchmark["seed"],
            "n_boot": tracked.benchmark["n_boot"],
            "tracked_methods": sorted(tracked.rank),
        }
        if not args.smoke:
            try:
                entry["alignment"] = B.check_alignment(tracked)
            except B.AlignmentError as exc:
                entry["alignment"] = f"FAILED: {exc}"
                failures.append(str(exc))
        plan["tasks"].append(entry)
    print(json.dumps(plan, indent=2), flush=True)
    if failures:
        print("alignment failed: nothing was run", file=sys.stderr)
        return 1
    if args.dry_run:
        return 0

    timings: dict[str, float] = {}
    written: list[str] = []
    for directory in directories:
        t0 = time.time()
        tracked = B.load_tracked(directory)
        spec = TASKS.get(tracked.task)
        outcome = B.run_task(
            tracked,
            out / tracked.task,
            methods=methods,
            n_jobs=n_jobs,
            smoke=args.smoke,
            caveat=spec.caveat if spec else "",
            description=spec.description if spec else "",
        )
        written += [str(p) for p in outcome.paths]
        timings[tracked.task] = round(time.time() - t0, 1)
        print(f"[done]  {tracked.task}", flush=True)

    B.write_summary(out, [d.name for d in directories])
    timings["total"] = round(time.time() - started, 1)
    (out / "environment.json").write_text(
        json.dumps(
            {
                "git_commit": git_commit(REPO),
                "environment": describe_environment(),
                "cpu_workers": n_jobs,
                "sources": {d.name: d.parent.name for d in directories},
                "smoke": args.smoke,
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
