#!/usr/bin/env python
"""The one entry point of a Kaggle notebook: set up, run a stage, export the compact cache, push.

    git clone https://github.com/<owner>/molecule && cd molecule
    python scripts/kaggle_run.py --stage all --install        # the whole notebook

``--stage step4|step5|step6|all`` runs, in order, for every stage:

1. SETUP CHECKS (before any heavy work, so a missing secret fails in seconds, not after hours):
   Python version, the git branch and remote, ``GITHUB_TOKEN`` (when pushing), the imports the
   stage needs, GPUs, free disk. ``--install`` pip-installs the missing extras
   (``.[chem,fit,ml,parquet]``) first.
2. The stage's runner (``run_step4_kaggle.py`` / ``run_step5_kaggle.py`` /
   ``run_step6_boltz2_kaggle.py``) with live logs. Each runner reads the repository's tracked
   cache (``artifacts/``) and every dataset attached under ``/kaggle/input`` first, so a rerun
   recomputes nothing the repository already holds.
3. EXPORT of what the run added: compact feature rows and dataset snapshots into ``artifacts/``
   (an immutable ``shard_<stage>`` of new rows only; weights, logs and raw Boltz-2 output never
   leave the working cache). It also MIGRATES what is attached to the notebook: feature shards
   and dataset snapshots found under ``/kaggle/input/datasets/<user>/<slug>/`` and
   ``/kaggle/input/notebooks/<user>/<slug>/`` (``cache/step4``, ``cache/step5``, ``cache/*.json``)
   that the tracked cache lacks become ``shard_attached`` (``--no-export-attached`` to skip), so
   one run retires the attachments for good. ``--stage migrate`` does only that, without a
   benchmark; a dry run lists what would move.
4. PUSH of ``results/`` and ``artifacts/`` to the current branch (``kaggle_push_results.py``;
   files above 25 MB are skipped with a warning).

Steps 3 and 4 also run when the stage FAILS, so the part of an expensive run that did finish is
not lost. Results are pushed after every stage, so a notebook that dies in step 6 has already
sent steps 4 and 5 home. ``--dry-run`` runs the checks and each runner's dry run and exports /
pushes nothing; ``--smoke`` is each runner's tiny end-to-end check.

Exit status: 0 success; 1 a stage failed; 2 a setup check failed (nothing was run); 3 everything
ran but the push failed (the results are still in the working directory).

Per-stage options: ``--step4-args "--folds 3 --no-mace"`` (shell-style quoting) and likewise
``--step5-args`` / ``--step6-args``. ``--jobs``, ``--gpus``, ``--smoke`` and ``--dry-run`` go to
every stage.

``--stage baselines`` (``--baselines-args``) is the CPU-only fingerprint baselines
(``run_fingerprint_baselines.py``): ECFP4 + logistic regression and nearest-active Tanimoto on the
tracked Step 4 v3 / Step 5 splits, paired with the tracked formula, into
``results/fingerprint_baselines/``. It reads the tracked ``oof_predictions.csv`` files, needs no GPU
or dataset download, and is not part of ``--stage all`` (run it after the stages it reads).
"""

import argparse
import importlib.util
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
if importlib.util.find_spec("molcompat") is None and (REPO / "src").is_dir():
    sys.path.insert(0, str(REPO / "src"))  # run from a plain checkout, without `pip install -e`

STAGES = ("step4", "step5", "step6")
#: Runnable with ``--stage <name>`` but NOT part of ``--stage all``. ``baselines`` is the CPU-only
#: fingerprint baselines: it reads the tracked Step 4 / Step 5 predictions, so it runs after them
#: (``all`` would regenerate those first) and needs no GPU, dataset download or feature cache.
EXTRA_STAGES = ("baselines",)
#: ``--stage migrate`` runs no benchmark: it only moves the caches attached under /kaggle/input
#: (Datasets, other notebooks' outputs) and this notebook's own into ``artifacts/`` and pushes.
MIGRATE = "migrate"
RUNNER_MODULES = {
    "step4": "run_step4_kaggle",
    "step5": "run_step5_kaggle",
    "step6": "run_step6_boltz2_kaggle",
    "baselines": "run_fingerprint_baselines",
}
#: Imports a stage cannot run without (module name -> pip package).
STAGE_IMPORTS = {
    MIGRATE: {"numpy": "numpy"},
    "step4": {"numpy": "numpy", "scipy": "scipy", "sklearn": "scikit-learn", "rdkit": "rdkit"},
    "step5": {"numpy": "numpy", "scipy": "scipy", "sklearn": "scikit-learn", "rdkit": "rdkit"},
    "step6": {"numpy": "numpy", "scipy": "scipy", "sklearn": "scikit-learn", "rdkit": "rdkit"},
    "baselines": {"numpy": "numpy", "sklearn": "scikit-learn", "rdkit": "rdkit"},
}
INSTALL_EXTRAS = ".[chem,fit,ml,parquet]"
SMOKE_OUT = REPO / "results" / "_smoke"
MIN_PYTHON = (3, 11)
MIN_FREE_GB = 2.0
EXIT_OK, EXIT_STAGE, EXIT_SETUP, EXIT_PUSH = 0, 1, 2, 3


@dataclass
class Check:
    name: str
    ok: bool
    detail: str
    fatal: bool = True  # a failed non-fatal check is only a warning

    def line(self) -> str:
        mark = "ok  " if self.ok else ("FAIL" if self.fatal else "warn")
        return f"[{mark}] {self.name}: {self.detail}"


@dataclass
class StageOutcome:
    stage: str
    returncode: int | None = None
    error: str | None = None
    seconds: float = 0.0
    export: dict = field(default_factory=dict)
    paper: dict = field(default_factory=dict)
    push: dict | None = None
    push_error: str | None = None

    @property
    def ok(self) -> bool:
        return self.returncode == 0 and self.error is None


def say(message: str = "") -> None:
    print(message, flush=True)


def load_sibling(name: str):
    """Import ``scripts/<name>.py`` (another entry point) as a module."""
    if name in sys.modules:
        return sys.modules[name]
    path = SCRIPTS / f"{name}.py"
    if not path.is_file():
        raise FileNotFoundError(f"{path} does not exist")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# --- setup checks ----------------------------------------------------------------------------


def missing_imports(stages: Sequence[str], find_spec=importlib.util.find_spec) -> dict[str, str]:
    """``{module: pip package}`` for what the stages need and this interpreter cannot import."""
    need: dict[str, str] = {}
    for stage in stages:
        need.update(STAGE_IMPORTS[stage])
    return {module: pkg for module, pkg in need.items() if find_spec(module) is None}


def install_extras(repo: Path = REPO, run=subprocess.run) -> None:
    """``pip install -e ".[chem,fit,ml,parquet]"`` into the running interpreter."""
    say(f"installing {INSTALL_EXTRAS} ...")
    done = run(
        [sys.executable, "-m", "pip", "install", "-q", "-e", INSTALL_EXTRAS],
        cwd=repo,
        capture_output=True,
        text=True,
    )
    if done.returncode != 0:
        tail = "\n".join((done.stderr or done.stdout or "").strip().splitlines()[-15:])
        raise RuntimeError(f"pip install failed (exit {done.returncode}):\n{tail}")


def git_output(repo: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
    return done.stdout.strip() if done.returncode == 0 else ""


def run_checks(
    stages: Sequence[str],
    *,
    push: bool,
    repo: Path = REPO,
    environ: Mapping[str, str] | None = None,
    find_spec=importlib.util.find_spec,
    free_gb: Callable[[Path], float] | None = None,
    gpus: Callable[[], int] | None = None,
    token: Callable[[Mapping[str, str]], str | None] | None = None,
) -> list[Check]:
    """Everything that can be known about the run before it starts."""
    env = os.environ if environ is None else environ
    checks = [
        Check(
            "python",
            sys.version_info >= MIN_PYTHON,
            f"{sys.version.split()[0]} (needs >= {MIN_PYTHON[0]}.{MIN_PYTHON[1]})",
        )
    ]
    missing = missing_imports(stages, find_spec)
    checks.append(
        Check(
            "dependencies",
            not missing,
            "all importable"
            if not missing
            else f"missing {', '.join(sorted(missing.values()))}; add --install "
            f'or run: pip install -e "{INSTALL_EXTRAS}"',
        )
    )
    if push:
        branch = git_output(repo, "symbolic-ref", "--quiet", "--short", "HEAD")
        checks.append(
            Check(
                "git branch",
                bool(branch),
                branch or "HEAD is detached: check out the branch to push results to",
            )
        )
        url = git_output(repo, "remote", "get-url", "origin")
        https = url.startswith("https://")
        checks.append(
            Check(
                "git remote",
                https,
                "origin is https"
                if https
                else f"origin is {url or 'missing'!r}: Kaggle needs https",
            )
        )
        if token is None:
            token = load_sibling("kaggle_push_results").get_token
        have = bool(token(env))
        checks.append(
            Check(
                "GITHUB_TOKEN",
                have,
                "available (never printed)"
                if have
                else "not set: add it under Add-ons > Secrets and attach it to the notebook, "
                "or export GITHUB_TOKEN (or pass --no-push)",
            )
        )
    try:
        n_gpu = (gpus or _detect_gpus)()
    except Exception as exc:  # detection must never stop a run
        n_gpu, note = 0, f" (detection failed: {type(exc).__name__})"
    else:
        note = ""
    checks.append(
        Check(
            "gpus",
            True,
            f"{n_gpu}{note}" + ("" if n_gpu else ": GPU backends (mace, esm2, boltz2) are skipped"),
            fatal=False,
        )
    )
    free = (free_gb or _free_gb)(repo)
    checks.append(
        Check("disk", free >= MIN_FREE_GB, f"{free:.1f} GB free", fatal=False),
    )
    return checks


def _detect_gpus() -> int:
    from molcompat.parallel import detect_gpus

    return detect_gpus()


def _free_gb(path: Path) -> float:
    return shutil.disk_usage(path).free / 1e9


# --- one stage -------------------------------------------------------------------------------


def stage_argv(stage: str, args: argparse.Namespace) -> list[str]:
    """The runner's command line: the shared flags first, then the user's ``--<stage>-args``."""
    argv: list[str] = []
    if args.smoke:
        argv.append("--smoke")
    if args.dry_run:
        argv.append("--dry-run")
    if args.jobs is not None:
        argv += ["--jobs", str(args.jobs)]
    if args.gpus is not None:
        argv += ["--gpus", str(args.gpus)]
    if args.no_repo_cache:
        argv.append("--no-repo-cache")
    argv += ["--artifacts", str(args.artifacts)]
    extra = shlex.split(getattr(args, f"{stage}_args", "") or "")
    if args.smoke and "--out" not in extra:  # tiny-run numbers never land in the real results
        argv += ["--out", str(SMOKE_OUT / stage)]
    return argv + extra


def default_runner(stage: str) -> Callable[[list[str]], int]:
    if stage == MIGRATE:
        return lambda argv: 0  # nothing to run: the export step below does the work
    module = load_sibling(RUNNER_MODULES[stage])
    return module.main


def export_stage(
    stage: str,
    artifacts: Path,
    *,
    max_file_bytes: int,
    attached: bool = True,
    dry_run: bool = False,
    emit=say,
) -> dict:
    """Export what the stage added to the working caches into the tracked ``artifacts/``, and
    migrate what is attached under ``/kaggle/input`` (Datasets and other notebooks' outputs): the
    compact feature shards the tracked cache lacks (step label ``attached``) and the dataset
    snapshots (``clintox.csv.gz``, ``chembl_*``, ``human_gem_*``, ``uniprot_*.json``). One run
    therefore moves the earlier caches into git for good; later runs find nothing new. Files above
    ``max_file_bytes`` are skipped. ``dry_run`` writes nothing and reports what would move."""
    from molcompat import artifacts as A
    from molcompat.data.fetch import search_dirs
    from molcompat.runtime import cache_dir

    working = A.working_cache_dirs(cache_dir(), exclude=[artifacts])
    cache = A.export_cache(
        working, artifacts, step=stage, max_file_bytes=max_file_bytes, dry_run=dry_run, emit=emit
    )
    shards = A.attached_cache_dirs(artifacts, exclude=[cache_dir()]) if attached else []
    migrated = A.export_cache(
        shards,
        artifacts,
        step=A.ATTACHED_STEP,
        max_file_bytes=max_file_bytes,
        dry_run=dry_run,
        emit=emit,
    )
    snaps = A.export_snapshots(
        [d for d in search_dirs() if d.resolve() != A.tracked_snapshot_dir(artifacts).resolve()],
        artifacts,
        max_file_bytes=max_file_bytes,
        dry_run=dry_run,
        emit=emit,
    )
    return {
        "feature_rows": cache.n_new + migrated.n_new,
        "feature_files": [str(p) for p in (*cache.written, *migrated.written)],
        "attached_shards": [str(p) for p in shards],
        "attached_feature_rows": migrated.n_new,
        "snapshots_copied": [p.name for p in snaps.copied],
        "snapshots_skipped": dict(snaps.skipped),
    }


def preview_migration(args: argparse.Namespace, emit=say) -> dict:
    """What a real run would move into ``artifacts/`` (dry run: nothing is written)."""
    if args.no_export:
        return {}
    emit("\n=== cache migration (dry run) " + "=" * 30)
    try:
        found = export_stage(
            "preview",
            Path(args.artifacts),
            max_file_bytes=int(args.max_file_mb * 1024 * 1024),
            attached=not args.no_export_attached,
            dry_run=True,
            emit=emit,
        )
    except Exception as exc:  # a preview problem must never stop the dry run
        emit(f"[warn] could not preview the cache migration: {type(exc).__name__}: {exc}")
        return {"error": str(exc)}
    shards = found["attached_shards"]
    emit(
        f"attached feature caches: {len(shards)} shard dir(s), "
        f"{found['attached_feature_rows']} row(s) not tracked yet; "
        f"dataset snapshots to copy: {', '.join(found['snapshots_copied']) or 'none'}"
    )
    return found


def write_run_record(repo: Path, outcome: StageOutcome, args: argparse.Namespace) -> Path | None:
    """A tiny provenance file in ``results/kaggle_runs/``: what ran, from which commit."""
    from molcompat.parallel import git_commit
    from molcompat.runtime import describe_environment

    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    path = repo / "results" / "kaggle_runs" / f"{stamp}_{outcome.stage}.json"
    record = {
        "stage": outcome.stage,
        "returncode": outcome.returncode,
        "error": outcome.error,
        "seconds": round(outcome.seconds, 1),
        "git_commit": git_commit(repo),
        "smoke": args.smoke,
        "export": outcome.export,
        "environment": describe_environment(),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2, sort_keys=True, default=str) + "\n")
    return path


def push_all(repo: Path, artifacts: Path, args: argparse.Namespace, message: str | None) -> dict:
    push = load_sibling("kaggle_push_results")
    try:
        rel = artifacts.resolve().relative_to(repo.resolve()).as_posix()
    except ValueError:
        rel = None  # an artifacts directory outside the checkout cannot be committed
    return push.push_results(
        repo,
        "results",
        artifacts=rel,
        message=message,
        max_file_bytes=int(args.max_file_mb * 1024 * 1024),
        max_total_bytes=int(args.max_total_mb * 1024 * 1024),
        author=(args.author_name, args.author_email) if args.author_name else None,
        log=say,
    )


def build_paper_artifacts(repo: Path) -> dict:
    """Rebuild ``results/paper/`` from the tracked results (offline, seconds). A problem here is
    reported and never costs a stage its results."""
    results = repo / "results"
    if not any(results.glob("*/*/benchmark.json")):
        return {"skipped": "no benchmark results yet"}
    try:
        from molcompat.reporting import build_paper
    except ImportError as exc:
        return {"error": str(exc)}
    try:
        try:
            report = build_paper(results)
        except ImportError:  # no matplotlib: the tables are still worth having
            report = build_paper(results, make_figures=False)
            say("[warn] matplotlib is missing: paper tables only (`pip install matplotlib`)")
    except Exception as exc:
        say(f"[warn] could not build results/paper: {exc}")
        return {"error": f"{type(exc).__name__}: {exc}"}
    say(f"paper artifacts: {len(report.written)} file(s) in {report.out}")
    return {"files": len(report.written), "skipped": report.skipped}


def run_stage(
    stage: str,
    args: argparse.Namespace,
    *,
    repo: Path,
    runner: Callable[[list[str]], int] | None = None,
) -> StageOutcome:
    outcome = StageOutcome(stage)
    started = time.time()
    say(f"\n=== {stage} {'(dry run) ' if args.dry_run else ''}" + "=" * 40)
    try:
        outcome.returncode = int((runner or default_runner(stage))(stage_argv(stage, args)) or 0)
    except SystemExit as exc:  # argparse errors and explicit exits of a runner
        code = exc.code
        outcome.returncode = code if isinstance(code, int) else 1
        outcome.error = None if code in (0, None) else f"runner exited: {code}"
    except Exception as exc:
        outcome.returncode = 1
        outcome.error = f"{type(exc).__name__}: {exc}"
        say(f"[FAIL] {stage}: {outcome.error}")
    outcome.seconds = time.time() - started
    if args.dry_run:
        return outcome
    artifacts = Path(args.artifacts)
    if not args.no_export:
        try:
            outcome.export = export_stage(
                stage,
                artifacts,
                max_file_bytes=int(args.max_file_mb * 1024 * 1024),
                attached=not args.no_export_attached,
            )
        except Exception as exc:  # an export problem must not lose the results
            outcome.export = {"error": f"{type(exc).__name__}: {exc}"}
            say(f"[FAIL] cache export: {exc}")
    if outcome.ok and not args.smoke and not args.no_paper and stage != MIGRATE:
        outcome.paper = build_paper_artifacts(repo)
    try:
        write_run_record(repo, outcome, args)
    except Exception as exc:
        say(f"[warn] could not write the run record: {exc}")
    if not args.no_push:
        try:
            outcome.push = push_all(repo, artifacts, args, None)
        except Exception as exc:  # PushError and unexpected git failures alike
            outcome.push_error = str(exc)
            say(f"[FAIL] push: {exc}")
    return outcome


# --- the whole run ----------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    from molcompat.artifacts import add_workspace_arguments

    p = argparse.ArgumentParser(
        description="Set up, run Kaggle stages, export the compact cache and push results.",
        epilog="Exit status: 0 ok, 1 a stage failed, 2 a setup check failed, 3 the push failed.",
    )
    p.add_argument(
        "--stage",
        required=True,
        choices=[*STAGES, *EXTRA_STAGES, MIGRATE, "all"],
        help="a benchmark stage, 'all' of step4/step5/step6, 'baselines' (CPU-only fingerprint "
        "baselines on the tracked step4/step5 predictions; not part of 'all') or 'migrate' (no "
        "benchmark: only move the attached and local caches into artifacts/ and push)",
    )
    p.add_argument("--smoke", action="store_true", help="each runner's tiny end-to-end check")
    p.add_argument("--dry-run", action="store_true", help="checks + runner dry runs; push nothing")
    p.add_argument("--jobs", type=int, help="worker processes (default: os.cpu_count())")
    p.add_argument("--gpus", type=int, help="GPUs to use (default: detect)")
    for stage in (*STAGES, *EXTRA_STAGES):
        p.add_argument(
            f"--{stage}-args",
            default="",
            metavar="'ARGS'",
            help=f"extra options for the {stage} runner, shell-quoted",
        )
    add_workspace_arguments(p)
    p.add_argument("--install", action="store_true", help='pip install -e ".[chem,fit,ml,parquet]"')
    p.add_argument("--no-export", action="store_true", help="do not export the compact cache")
    p.add_argument(
        "--no-export-attached",
        action="store_true",
        help="export only this run's own cache, not the caches attached under /kaggle/input",
    )
    p.add_argument("--no-push", action="store_true", help="do not commit or push anything")
    p.add_argument("--no-paper", action="store_true", help="do not rebuild results/paper/")
    p.add_argument("--keep-going", action="store_true", help="with --stage all: run later stages")
    p.add_argument("--max-file-mb", type=float, default=25.0, help="skip bigger exported files")
    p.add_argument("--max-total-mb", type=float, default=100.0)
    p.add_argument("--author-name", help="commit author when git has no identity")
    p.add_argument("--author-email")
    p.add_argument("--repo", default=str(REPO), help="the checkout to commit in (default: this)")
    return p


def main(
    argv: list[str] | None = None,
    *,
    runners: Mapping[str, Callable[[list[str]], int]] | None = None,
    environ: Mapping[str, str] | None = None,
    checks: Callable[..., list[Check]] | None = None,
) -> int:
    """``runners`` and ``checks`` are injection points for the tests."""
    from molcompat.artifacts import live_logs

    live_logs()
    args = build_parser().parse_args(argv)
    stages = list(STAGES) if args.stage == "all" else [args.stage]  # "migrate": just the export
    repo = Path(args.repo).resolve()
    if args.smoke and not args.dry_run and not (args.no_push and args.no_export):
        say("smoke run: nothing is exported or pushed (its numbers are not results)")
        args.no_push = args.no_export = True
    push = not (args.no_push or args.dry_run)
    if bool(args.author_email) != bool(args.author_name):
        raise SystemExit("--author-name and --author-email go together")

    if args.install and missing_imports(stages):
        install_extras(repo)
    results = (checks or run_checks)(stages, push=push, repo=repo, environ=environ)
    for check in results:
        say(check.line())
    if any(not c.ok and c.fatal for c in results):
        say("setup failed: nothing was run")
        return EXIT_SETUP

    if args.dry_run:
        preview_migration(args)
    outcomes: list[StageOutcome] = []
    for stage in stages:
        outcome = run_stage(stage, args, repo=repo, runner=(runners or {}).get(stage))
        outcomes.append(outcome)
        if not outcome.ok and not args.keep_going:
            if stage != stages[-1]:
                say(f"stopping after {stage}: use --keep-going to run the later stages anyway")
            break

    say("\n=== summary " + "=" * 40)
    for o in outcomes:
        state = "ok" if o.ok else "FAILED"
        pushed = ""
        if o.push_error:
            pushed = ", push FAILED"
        elif o.push and o.push.get("pushed"):
            pushed = f", pushed {o.push.get('commit', '')}"
        rows = o.export.get("feature_rows")
        say(
            f"{o.stage}: {state} in {o.seconds:.0f} s"
            + (f", {rows} cache rows" if rows else "")
            + pushed
        )
    if any(not o.ok for o in outcomes):
        return EXIT_STAGE
    if any(o.push_error for o in outcomes):
        return EXIT_PUSH
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
