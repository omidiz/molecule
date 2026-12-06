"""Command-line entry point: ``molcompat ...`` or ``python -m molcompat ...``."""

import argparse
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

    args = parser.parse_args(argv)
    if args.command == "env":
        print(json.dumps({"molcompat": __version__, **describe_environment()}, indent=2))
        return 0
    try:
        return _prepare(args)
    except (ImportError, RuntimeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
