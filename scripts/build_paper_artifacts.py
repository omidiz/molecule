#!/usr/bin/env python
"""Build the publication tables and figures from the tracked ``results/``.

    python scripts/build_paper_artifacts.py                 # results/ -> results/paper/
    python scripts/build_paper_artifacts.py --no-figures    # tables only (no matplotlib needed)

Reads every ``results/<experiment>/<task>/benchmark.json`` and ``planner.json`` the Kaggle runs
pushed and writes Markdown and LaTeX tables, SVG / PDF figures (a high-DPI PNG for the 3-D
view) and ``index.md`` under ``results/paper/`` (see ``molcompat.reporting.paper``). It is fast
and offline: nothing is recomputed, so it also runs locally after ``git pull``. A table or
figure whose input is missing is skipped and listed in ``index.md``. Commit the result with
``scripts/kaggle_push_results.py`` (its allowlist covers md, tex, csv, svg, pdf, png).
"""

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--results", default=str(REPO / "results"), help="tracked results directory")
    p.add_argument("--out", help="output directory (default: <results>/paper)")
    p.add_argument("--top", type=int, default=8, help="top candidates highlighted per front")
    p.add_argument("--dpi", type=int, default=300, help="resolution of the raster outputs (PNG)")
    p.add_argument("--no-figures", action="store_true", help="tables only")
    p.add_argument("--json", action="store_true", help="print the report as JSON")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    from molcompat.reporting import build_paper

    try:
        report = build_paper(
            args.results,
            args.out,
            top=args.top,
            dpi=args.dpi,
            make_figures=not args.no_figures,
        )
    except (FileNotFoundError, ValueError, ImportError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(report.to_dict(), indent=2))
    else:
        print(f"wrote {len(report.written)} file(s) to {report.out}")
        for key, why in sorted(report.skipped.items()):
            print(f"  skipped {key}: {why}")
        for problem in report.problems:
            print(f"  unreadable: {problem}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
