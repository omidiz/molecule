"""Command-line entry point: ``molcompat ...`` or ``python -m molcompat ...``."""

import argparse
import json
from collections.abc import Sequence

from molcompat import __version__
from molcompat.runtime import describe_environment


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="molcompat", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("env", help="print Python/GPU/Kaggle/data-dir info as JSON")

    args = parser.parse_args(argv)
    if args.command == "env":
        print(json.dumps({"molcompat": __version__, **describe_environment()}, indent=2))
    return 0
