"""Command-line entry point: ``molcompat ...`` or ``python -m molcompat ...``."""

import argparse
import csv
import json
import logging
import sys
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path

from molcompat import __version__
from molcompat.runtime import describe_environment, output_dir

# Kept in sync with molcompat.data.LOADERS (a test enforces it); listed here so that
# `molcompat --help` works without RDKit installed.
DATASET_NAMES = ("clintox", "approved_drugs", "metabolites", "neuro_5ht2a", "neuro_drd2")
# Kept in sync with molcompat.benchmark.tasks.TASKS (a test enforces it), for the same reason.
TASK_NAMES = (
    "approved-withdrawn",
    "clintox-approved",
    "clintox-tox",
    "neuro-5ht2a",
    "neuro-drd2",
)


def _prepare(args: argparse.Namespace) -> int:
    """Load + standardize a dataset, add scaffolds and a scaffold split, write CSV + report."""
    from molcompat.data import load_dataset, scaffold_split, scaffolds_of

    dataset = load_dataset(args.name, args.path)
    split = scaffold_split(dataset.smiles, seed=args.seed, balanced=not args.unbalanced)
    out = Path(args.out) if args.out else output_dir() / "processed"
    csv_path = dataset.to_csv(
        out / f"{dataset.name}.csv",
        extra={
            "scaffold": scaffolds_of(dataset.smiles),
            "split": split.assignment(len(dataset)),
        },
    )
    report = {
        **dataset.report.to_dict(),
        "provenance": dataset.provenance,
        "split": {
            "seed": args.seed,
            "balanced": not args.unbalanced,
            "sizes": {
                "train": len(split.train),
                "valid": len(split.valid),
                "test": len(split.test),
            },
        },
        "csv": str(csv_path),
    }
    (out / f"{dataset.name}.report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0


def _open_cache(args: argparse.Namespace):
    from molcompat.backends import FeatureCache

    fmt = getattr(args, "format", "jsonl")
    if args.cache_dir:
        return FeatureCache(args.cache_dir, read_roots=args.read_dir, fmt=fmt)
    return FeatureCache.default(extra_read_roots=args.read_dir, fmt=fmt)


def _features_list(args: argparse.Namespace) -> int:
    from molcompat.backends.registry import list_backends

    print(f"{'backend':<14}{'layer':<10}{'scope':<10}{'available':<11}detail")
    for item in list_backends():
        ok = "yes" if item.availability.ok else "NO"
        print(f"{item.name:<14}{item.layer:<10}{item.scope:<10}{ok:<11}{item.availability.detail}")
    return 0


def _features_inspect(args: argparse.Namespace) -> int:
    cache = _open_cache(args)
    providers = cache.providers()
    summary = [
        {
            "provider": p.provider_id,
            "layer": p.layer,
            "scope": p.scope,
            **cache.count(p),
            "features": list(p.feature_names),
            "config": p.config,
            "versions": p.versions,
        }
        for p in providers
    ]
    print(json.dumps({"root": str(cache.root), "providers": summary}, indent=2))
    return 0


def _read_molecules(args: argparse.Namespace):
    from molcompat.molecule import Molecule

    molecules, blank = [], 0
    with open(args.molecules, newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or args.smiles_column not in reader.fieldnames:
            raise ValueError(
                f"{args.molecules}: no {args.smiles_column!r} column (columns: {reader.fieldnames})"
            )
        for row in reader:
            if args.limit is not None and len(molecules) >= args.limit:
                break
            smiles = (row[args.smiles_column] or "").strip()
            if not smiles:
                blank += 1
                continue
            name = (row.get(args.name_column) or None) if args.name_column else None
            molecules.append(Molecule(smiles, name=name))
    return molecules, blank


@contextmanager
def _package_logs() -> Iterator[None]:
    """Send the package's INFO messages to stderr for the duration of a command. A precompute
    worker's log file is the only place a backend can say what it did (Boltz-2: MSA reuse, batch
    recovery); without a handler Python prints WARNING and above only. Removed afterwards, so a
    caller that runs commands in-process (tests, notebooks) keeps its own logging."""
    logger = logging.getLogger("molcompat")
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(logging.Formatter("%(levelname)s %(name)s: %(message)s"))
    previous = logger.level
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    try:
        yield
    finally:
        logger.removeHandler(handler)
        logger.setLevel(previous)


def _features_precompute(args: argparse.Namespace) -> int:
    with _package_logs():
        return _precompute_backends(args)


def _precompute_backends(args: argparse.Namespace) -> int:
    from molcompat.backends.precompute import precompute
    from molcompat.backends.registry import create_backend
    from molcompat.target import load_targets

    backends = [create_backend(spec) for spec in args.backend]  # fail before any work starts
    molecules, blank = _read_molecules(args) if args.molecules else ([], 0)
    targets = load_targets(args.targets) if args.targets else []
    cache = _open_cache(args)

    reports = []
    for backend in backends:

        def progress(done: int, total: int, name: str = backend.name) -> None:
            print(f"[{name}] {done}/{total}", file=sys.stderr, flush=True)

        report = precompute(
            backend,
            cache,
            molecules,
            targets,
            batch_size=args.batch_size,
            retry_failed=args.retry_failed,
            progress=progress,
        )
        reports.append(report.to_dict())
    summary = {"cache": str(cache.root), "blank_smiles_rows": blank, "backends": reports}
    text = json.dumps(summary, indent=2)
    if args.report:
        report_path = Path(args.report)
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(text + "\n")
    print(text)
    return 0


def _task_options(args: argparse.Namespace):
    from molcompat.benchmark.pipeline import TaskOptions

    return TaskOptions(
        task=args.task,
        path=args.path,
        csv=args.csv,
        label=args.label,
        smiles_column=args.smiles_column,
        invert=args.invert,
        limit=args.limit,
        target_path=args.uniprot_path,
        active_pchembl=args.active_pchembl,
        inactive_pchembl=args.inactive_pchembl,
    )


def _layer_options(args: argparse.Namespace):
    from molcompat.benchmark.pipeline import LayerOptions

    return LayerOptions(
        physics=args.physics,
        biology=args.biology,
        cache_dir=args.cache_dir,
        read_dirs=args.read_dir,
        cache_only=args.cache_only,
        target_file=args.target_file,
        target_name=args.target_name,
        metabolites=args.metabolites,
    )


def _experiment_dir(args: argparse.Namespace, kind: str) -> Path:
    if args.out:
        return Path(args.out)
    if not (args.task or args.csv):
        raise ValueError("give a built-in --task or your own --csv")
    return output_dir() / kind / (args.task or f"csv-{Path(args.csv).stem}")


def _floats(text: str) -> tuple[float, ...]:
    try:
        return tuple(float(part) for part in text.split(",") if part.strip())
    except ValueError as exc:
        raise ValueError(f"expected a comma list of numbers, got {text!r}") from exc


def _formula_options(args: argparse.Namespace) -> dict[str, object]:
    """The ``FormulaMethod`` settings given on the command line (the rest keep their defaults)."""
    options: dict[str, object] = {}
    if args.l2_grid:
        options["l2_grid"] = tuple(sorted(_floats(args.l2_grid), reverse=True))
    if args.weight_penalties:
        options["weight_penalties"] = tuple(sorted(_floats(args.weight_penalties), reverse=True))
    if args.directions:
        options["directions"] = (
            ("strict", "free") if args.directions == "both" else (args.directions,)
        )
    if args.baseline_link:
        options["baseline"] = True
    if args.selection:
        options["selection"] = args.selection
    if args.calibrate:
        options["calibrate"] = True
    if args.no_anchor:
        options["anchor"] = False
    return options


def _train(args: argparse.Namespace) -> int:
    from molcompat.benchmark.pipeline import train
    from molcompat.formula import FormulaSpec

    spec = None
    if args.spec:
        spec = FormulaSpec.from_dict(json.loads(Path(args.spec).read_text()))
    out = _experiment_dir(args, "train")
    outcome = train(
        _task_options(args),
        _layer_options(args),
        out,
        methods=[m.strip() for m in args.methods.split(",") if m.strip()],
        spec=spec,
        n_splits=args.folds,
        seed=args.seed,
        n_boot=args.n_boot,
        n_jobs=args.jobs,
        min_coverage=args.min_coverage,
        formula_options=_formula_options(args),
    )
    print((out / "report.md").read_text())
    print("wrote:", *(str(p) for p in outcome.paths), sep="\n  ", file=sys.stderr)
    return 0


def _evaluate(args: argparse.Namespace) -> int:
    from molcompat.benchmark.pipeline import build_layers as assemble
    from molcompat.benchmark.pipeline import evaluate, make_table
    from molcompat.benchmark.report import format_evaluation
    from molcompat.formula import CompatibilityFormula

    formula = CompatibilityFormula.load(args.formula)
    task = _task_options(args).load()
    layer_options = _layer_options(args)
    layers = assemble(layer_options)
    table = make_table(task, layers, layer_options.target(), args.min_coverage)
    evaluation = evaluate(formula, table, n_boot=args.n_boot, seed=args.seed)
    out = _experiment_dir(args, "evaluate")
    out.mkdir(parents=True, exist_ok=True)
    (out / "evaluation.json").write_text(json.dumps(evaluation, indent=2, sort_keys=True) + "\n")
    text = format_evaluation(evaluation, task.name)
    (out / "evaluation.md").write_text(text)
    print(text)
    return 0


def _add_task_options(p: argparse.ArgumentParser) -> None:
    p.add_argument("--task", choices=TASK_NAMES, help="a built-in benchmark task")
    p.add_argument("--path", help="local raw file of the built-in task (offline / Kaggle Dataset)")
    p.add_argument("--csv", help="your own CSV with a SMILES column and a 0/1 label column")
    p.add_argument("--label", help="label column of --csv (1 = compatible)")
    p.add_argument("--smiles-column", default="smiles")
    p.add_argument("--invert", action="store_true", help="the --csv label marks the BAD outcome")
    p.add_argument("--limit", type=int, help="only the first N molecules (smoke runs)")
    p.add_argument(
        "--uniprot-path", help="UniProt snapshot of a neuro-* task (default: find/fetch)"
    )
    p.add_argument(
        "--active-pchembl",
        type=float,
        help="neuro-* tasks: binder if the median pChEMBL is at least this (default: 6.0)",
    )
    p.add_argument(
        "--inactive-pchembl",
        type=float,
        help="neuro-* tasks: non-binder if below this; in between = unlabelled "
        "(default: the same as --active-pchembl, no grey zone)",
    )


def _add_layer_options(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--physics",
        action="append",
        default=[],
        metavar="SPEC",
        help="physics backend, e.g. rdkit_strain or mace:model=small (repeatable)",
    )
    p.add_argument(
        "--biology",
        action="append",
        default=[],
        metavar="SPEC",
        help="biology backend, e.g. esm2 or boltz2 (repeatable; needs --target-file)",
    )
    p.add_argument("--cache-dir", help="feature cache to read/write (default: the cache dir)")
    p.add_argument("--read-dir", action="append", default=[], help="extra read-only cache root")
    p.add_argument(
        "--cache-only",
        action="store_true",
        help="compute nothing: read physics/biology features from the cache only",
    )
    p.add_argument("--target-file", help="JSON file of targets (for biology backends)")
    p.add_argument("--target-name", help="which target of --target-file (default: the only one)")
    p.add_argument(
        "--metabolites",
        nargs="?",
        const="auto",
        help="add metabolite-likeness features (optional Human-GEM file; default: download)",
    )
    p.add_argument(
        "--min-coverage",
        type=float,
        default=0.9,
        help="fail if a layer has features for fewer than this share of molecules (default: 0.9)",
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="molcompat", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("env", help="print Python/GPU/Kaggle/data-dir info as JSON")

    data = commands.add_parser("data", help="dataset pipeline").add_subparsers(
        dest="data_command", required=True
    )
    prep = data.add_parser("prepare", help="load, standardize and scaffold-split a dataset")
    prep.add_argument("name", choices=DATASET_NAMES)
    prep.add_argument("--path", help="local raw file (default: find or download it)")
    prep.add_argument("--out", help="output directory (default: <output dir>/processed)")
    prep.add_argument("--seed", type=int, default=0, help="split seed (default: 0)")
    prep.add_argument(
        "--unbalanced", action="store_true", help="deterministic size-ordered scaffold split"
    )

    feats = commands.add_parser("features", help="Physics/Biology feature backends and cache")
    fcmd = feats.add_subparsers(dest="features_command", required=True)
    fcmd.add_parser("list", help="registered backends and whether they can run here")

    def add_cache_options(p: argparse.ArgumentParser) -> None:
        p.add_argument(
            "--cache-dir", help="feature cache directory (default: <cache dir>/features)"
        )
        p.add_argument(
            "--read-dir",
            action="append",
            default=[],
            help="extra read-only cache root, e.g. an attached Kaggle Dataset (repeatable)",
        )

    inspect = fcmd.add_parser("inspect", help="providers, record counts and configs in a cache")
    add_cache_options(inspect)

    pre = fcmd.add_parser("precompute", help="compute backend features into the cache")
    pre.add_argument(
        "--backend",
        action="append",
        required=True,
        metavar="SPEC",
        help="backend name with options, e.g. rdkit_strain or mace:model=medium (repeatable)",
    )
    pre.add_argument("--molecules", help="CSV with a SMILES column (e.g. from `data prepare`)")
    pre.add_argument("--smiles-column", default="smiles")
    pre.add_argument("--name-column", default="name", help="optional label column")
    pre.add_argument("--limit", type=int, help="only the first N molecules (smoke runs)")
    pre.add_argument(
        "--targets", help="JSON list of targets (name, sequence, pocket_residues, ...)"
    )
    pre.add_argument("--batch-size", type=int, default=64)
    pre.add_argument("--format", choices=("jsonl", "parquet"), default="jsonl")
    pre.add_argument("--retry-failed", action="store_true", help="recompute cached failures")
    pre.add_argument("--report", help="also write the JSON report to this file")
    add_cache_options(pre)

    train = commands.add_parser(
        "train",
        help="nested scaffold-CV benchmark of the formula vs QED/CNS-MPO/ML, then fit and save it",
    )
    _add_task_options(train)
    _add_layer_options(train)
    train.add_argument(
        "--methods",
        default="prevalence,qed,cns_mpo4,formula,logreg,gbm",
        help="comma list of: prevalence, qed, cns_mpo4, formula, formula-hard, formula-baseline, "
        "formula-no-physics, formula-no-metabolites, logreg, gbm, symbolic (symbolic needs PySR)",
    )
    train.add_argument("--spec", help="JSON FormulaSpec (default: default shapes per feature)")
    train.add_argument(
        "--l2-grid",
        help="formula shape-penalty strengths the inner CV chooses from, comma list "
        "(default: 0.01,0.003,0.001,0.0003,0.0001; Step 4 v2 used 0.1,0.03,... via "
        "LEGACY_L2_GRID)",
    )
    train.add_argument(
        "--weight-penalties",
        help="how strongly formula weights are pulled to equal, as a multiple of l2, comma list "
        "(default: 1.0,0.1)",
    )
    train.add_argument(
        "--directions",
        choices=("strict", "free", "both"),
        help="strict keeps the up/down priors of the default shapes, free lets every sigmoid "
        "learn its sign, both lets the inner CV choose (default: both)",
    )
    train.add_argument(
        "--baseline-link",
        action="store_true",
        help="fit baseline odds (P = r*total / (1 + r*total)), the Step 4 v2 link; the default "
        "is the original model whose score is the probability",
    )
    train.add_argument(
        "--selection",
        choices=("auto", "auc", "log_loss"),
        help="what the inner CV ranks formula candidates by: auto = log loss for the identity "
        "link, ROC-AUC for the baseline link (default: auto)",
    )
    train.add_argument(
        "--calibrate",
        action="store_true",
        help="recalibrate the formula's probabilities by a monotone Platt map fitted on the inner "
        "CV (off by default: it did not help the identity link on synthetic tables)",
    )
    train.add_argument(
        "--no-anchor",
        action="store_true",
        help="pick the lowest inner-CV log loss outright instead of keeping the Step 4 v1 setting "
        "unless another candidate clearly beats it",
    )
    train.add_argument("--folds", type=int, default=5, help="outer scaffold folds (default: 5)")
    train.add_argument("--seed", type=int, default=0)
    train.add_argument(
        "--n-boot", type=int, default=1000, help="bootstrap resamples (default: 1000)"
    )
    train.add_argument("--jobs", type=int, default=1, help="worker processes; -1 = all CPUs")
    train.add_argument("--out", help="output directory (default: <output dir>/train/<task>)")

    evaluate = commands.add_parser(
        "evaluate", help="score a task with a saved formula and compare with QED / CNS-MPO4"
    )
    _add_task_options(evaluate)
    _add_layer_options(evaluate)
    evaluate.add_argument("--formula", required=True, help="formula.json written by `train`")
    evaluate.add_argument("--seed", type=int, default=0)
    evaluate.add_argument("--n-boot", type=int, default=1000)
    evaluate.add_argument("--out", help="output directory (default: <output dir>/evaluate/<task>)")

    args = parser.parse_args(argv)
    if args.command == "env":
        print(json.dumps({"molcompat": __version__, **describe_environment()}, indent=2))
        return 0
    handlers = {
        "data": lambda: _prepare(args),
        "train": lambda: _train(args),
        "evaluate": lambda: _evaluate(args),
        "features": lambda: {
            "list": _features_list,
            "inspect": _features_inspect,
            "precompute": _features_precompute,
        }[args.features_command](args),
    }
    try:
        return handlers[args.command]()
    except (ImportError, RuntimeError, ValueError, KeyError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
