"""Command-line entry point: ``molcompat ...`` or ``python -m molcompat ...``."""

import argparse
import csv
import json
import sys
from collections.abc import Sequence
from pathlib import Path

from molcompat import __version__
from molcompat.runtime import describe_environment, output_dir

# Kept in sync with molcompat.data.LOADERS (a test enforces it); listed here so that
# `molcompat --help` works without RDKit installed.
DATASET_NAMES = ("clintox", "approved_drugs", "metabolites")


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


def _features_precompute(args: argparse.Namespace) -> int:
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
        Path(args.report).write_text(text + "\n")
    print(text)
    return 0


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

    args = parser.parse_args(argv)
    if args.command == "env":
        print(json.dumps({"molcompat": __version__, **describe_environment()}, indent=2))
        return 0
    handlers = {
        "data": lambda: _prepare(args),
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
