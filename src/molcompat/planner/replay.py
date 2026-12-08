"""Benchmark the planner against the full truth of a pool, and write its results.

A REPLAY is a planner run in which every expensive score of the pool is already known (e.g. read
from the feature cache), so the "oracle" is a lookup and the planner is charged one evaluation
per row it asks for. That is the only setting in which the true Pareto front exists, so the
planner's Pareto recall and hypervolume ratio can be measured against the compute it saved, next
to two baselines at the same budgets: evaluating rows at random, and screening by the cheap
objectives alone.

The objectives are the per-layer scores of a fitted `CompatibilityFormula`
(``formula.layer_scores``), Chemistry being the cheap one. A replay says how well the planner
recovers the Pareto front of THOSE scores; it says nothing about whether the scores predict
activity (that is the benchmark's job), and a formula fitted on the pool's own labels is
in-sample there.
"""

import csv
import json
import math
import xml.sax.saxutils
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from molcompat.planner.loop import PlannerConfig, run_planner
from molcompat.planner.metrics import (
    TruthFront,
    cheap_baseline,
    compute_to_reach,
    random_baseline,
)

OBJECTIVE_ORDER = ("chemistry", "physics", "biology")
CHEAP_LAYERS = ("chemistry",)


def planner_objectives(
    layer_scores: Mapping[str, ArrayLike],
    *,
    cheap_layers: Sequence[str] = CHEAP_LAYERS,
    order: Sequence[str] = OBJECTIVE_ORDER,
) -> tuple[list[str], int, np.ndarray]:
    """``(names, n_cheap, matrix)`` from ``formula.layer_scores``: the cheap layers first, then
    the other layers (in ``order``, unknown layers last). NaN means the layer had no usable
    feature for that row."""
    missing = [name for name in cheap_layers if name not in layer_scores]
    if missing:
        raise ValueError(f"the formula has no {missing} layer; it has {sorted(layer_scores)}")
    expensive = [name for name in layer_scores if name not in cheap_layers]
    if not expensive:
        raise ValueError("need at least one non-cheap layer (physics / biology) to plan for")
    rank = {name: i for i, name in enumerate(order)}
    expensive.sort(key=lambda name: (rank.get(name, len(rank)), name))
    names = [*cheap_layers, *expensive]
    matrix = np.column_stack([np.asarray(layer_scores[name], dtype=float) for name in names])
    return names, len(cheap_layers), matrix


def constant_objectives(names: Sequence[str], matrix: ArrayLike) -> list[str]:
    """Objectives whose finite values are all equal: they carry no ranking information (for
    example the Biology layer of a single target when only ESM-2 target features exist)."""
    values = np.asarray(matrix, dtype=float)
    out = []
    for name, column in zip(names, values.T, strict=True):
        finite = column[np.isfinite(column)]
        if len(finite) and np.ptp(finite) == 0:
            out.append(name)
    return out


@dataclass(frozen=True)
class ReplayConfig:
    """What a replay runs. Budgets are fractions of the candidate pool; the largest one is the
    planner's budget. Every number is a working default, none of them tuned."""

    acquisitions: tuple[str, ...] = ("pareto", "hvi", "uncertainty", "random")
    seeds: tuple[int, ...] = (0, 1, 2)
    fractions: tuple[float, ...] = (0.05, 0.1, 0.2)
    surrogate: str = "trees"
    n_init: int = 64
    batch_size: int = 32
    n_models: int = 16
    beta: float = 1.0
    explore_fraction: float = 0.25
    hvi_candidates: int = 100
    baseline_seeds: int = 20
    recall_targets: tuple[float, ...] = (0.5, 0.8, 0.9)
    reference: float = 0.0

    def __post_init__(self) -> None:
        if not self.fractions or not all(0 < f <= 1 for f in self.fractions):
            raise ValueError("fractions must be in (0, 1]")
        if not self.acquisitions or not self.seeds or self.baseline_seeds < 1:
            raise ValueError("need at least one acquisition, one seed and one baseline seed")

    def planner_config(self, n_candidates: int, acquisition: str, seed: int) -> PlannerConfig:
        return PlannerConfig(
            budget=max(1, math.ceil(max(self.fractions) * n_candidates)),
            n_init=self.n_init,
            batch_size=self.batch_size,
            acquisition=acquisition,
            beta=self.beta,
            explore_fraction=self.explore_fraction,
            surrogate=self.surrogate,
            n_models=self.n_models,
            reference=self.reference,
            hvi_candidates=self.hvi_candidates,
            seed=seed,
        )


def _job(args: tuple) -> dict[str, Any]:
    features, cheap, truth, eligible, config, names = args
    n_cheap = cheap.shape[1]
    result = run_planner(
        features,
        cheap,
        lambda rows: truth[rows, n_cheap:],
        config,
        eligible=eligible,
        truth=truth,
        objective_names=names,
    )
    return {
        "acquisition": config.acquisition,
        "seed": config.seed,
        "history": [asdict(r) for r in result.history],
        "front": result.front.tolist(),
        "n_failed": int(len(result.failed)),
    }


def _at_target(history: Sequence[Mapping[str, Any]], n_target: int) -> Mapping[str, Any]:
    """The first round that has spent at least ``n_target`` evaluations (else the last)."""
    for record in history:
        if record["n_asked"] >= n_target:
            return record
    return history[-1]


def _mean_curve(runs: Sequence[Mapping[str, Any]], schedule: Sequence[int]) -> list[dict]:
    """Per budget of ``schedule``, the mean (and spread) over ``runs`` of each metric."""
    curve = []
    for n_asked in schedule:
        picked = [_at_target(run["history"], n_asked) for run in runs]
        recall = [p["pareto_recall"] for p in picked]
        curve.append(
            {
                "n_evaluated": int(n_asked),
                "pareto_recall_mean": float(np.mean(recall)),
                "pareto_recall_sd": float(np.std(recall)),
                "pareto_precision_mean": float(np.mean([p["pareto_precision"] for p in picked])),
                "hypervolume_ratio_mean": float(np.mean([p["hypervolume_ratio"] for p in picked])),
            }
        )
    return curve


def _baseline_curve(points: Sequence[Mapping[str, float]]) -> list[dict]:
    """A baseline's points under the same keys as `_mean_curve`."""
    return [
        {
            "n_evaluated": int(p["n_evaluated"]),
            "pareto_recall_mean": p["pareto_recall"],
            "pareto_recall_sd": p.get("pareto_recall_sd", 0.0),
            "pareto_precision_mean": p["pareto_precision"],
            "hypervolume_ratio_mean": p["hypervolume_ratio"],
        }
        for p in points
    ]


def _first_at(curve: Sequence[Mapping[str, Any]], n_target: int) -> Mapping[str, Any]:
    return next((p for p in curve if p["n_evaluated"] >= n_target), curve[-1])


def _reach(curve: Sequence[Mapping[str, Any]], n_candidates: int, recalls: Sequence[float]) -> dict:
    """For each recall, the evaluations the MEAN recall curve first needs, and the compute that
    leaves unspent."""
    out = {}
    for recall in recalls:
        n = compute_to_reach(
            [
                {"n_evaluated": p["n_evaluated"], "pareto_recall": p["pareto_recall_mean"]}
                for p in curve
            ],
            recall,
        )
        out[f"{recall:g}"] = {
            "n_evaluated": n,
            "compute_saved": None if n is None else float(1 - n / n_candidates),
        }
    return out


def run_replay(
    features: ArrayLike,
    names: Sequence[str],
    objectives: ArrayLike,
    n_cheap: int,
    *,
    eligible: ArrayLike | None = None,
    config: ReplayConfig | None = None,
    n_jobs: int = 1,
) -> dict[str, Any]:
    """Replay the planner over ``objectives`` (``(n, n_cheap + E)``, NaN = unscorable) for every
    acquisition and seed of ``config`` (spread over ``n_jobs`` processes), plus the baselines.

    Returns a JSON-able dict: the pool and its true front, then for every method (each planner
    acquisition, ``baseline:random`` sampling, ``baseline:cheap_only`` screening) the mean
    Pareto recall / precision / hypervolume ratio over the seeds at every budget (``curves``),
    at the requested fractions of the pool (``at_fraction``), and the compute the mean curve
    needs to reach given recalls (``compute_to_reach``). The planner's entries also carry the
    surrogate's measured error and uncertainty coverage.
    """
    config = config or ReplayConfig()
    X = np.asarray(features, dtype=float)
    truth = np.asarray(objectives, dtype=float)
    n = len(truth)
    mask = np.ones(n, dtype=bool) if eligible is None else np.asarray(eligible, dtype=bool)
    cheap = truth[:, :n_cheap]
    candidates = np.flatnonzero(mask & np.isfinite(cheap).all(axis=1))
    if len(candidates) == 0:
        raise ValueError("no candidate: every row is screened out or has a non-finite cheap score")
    reference = TruthFront.of(truth, config.reference)
    jobs = [
        (X, cheap, truth, mask, config.planner_config(len(candidates), a, seed), list(names))
        for a in config.acquisitions
        for seed in config.seeds
    ]
    if n_jobs > 1 and len(jobs) > 1:
        import multiprocessing

        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=min(n_jobs, len(jobs)), mp_context=context) as pool:
            runs = list(pool.map(_job, jobs))
    else:
        runs = [_job(job) for job in jobs]

    schedule = sorted({r["n_asked"] for run in runs for r in run["history"]})
    targets = {f"{f:g}": max(1, math.ceil(f * len(candidates))) for f in config.fractions}
    curves: dict[str, list[dict]] = {}
    for acquisition in config.acquisitions:
        mine = [run for run in runs if run["acquisition"] == acquisition]
        curves[f"planner:{acquisition}"] = _mean_curve(mine, schedule)
    curves["baseline:random"] = _baseline_curve(
        random_baseline(candidates, reference, schedule, seeds=range(config.baseline_seeds))
    )
    curves["baseline:cheap_only"] = _baseline_curve(
        cheap_baseline(cheap, candidates, reference, schedule)
    )

    methods: dict[str, Any] = {}
    for method, curve in curves.items():
        methods[method] = {
            "at_fraction": {f: _first_at(curve, t) for f, t in targets.items()},
            "compute_to_reach": _reach(curve, len(candidates), config.recall_targets),
        }
    for acquisition in config.acquisitions:
        mine = [run for run in runs if run["acquisition"] == acquisition]
        rounds = [r for run in mine for r in run["history"] if r["surrogate_coverage"]]
        methods[f"planner:{acquisition}"]["surrogate"] = (
            {
                "rmse_mean": np.mean([r["surrogate_rmse"] for r in rounds], axis=0).tolist(),
                "coverage_2sd_mean": np.mean(
                    [r["surrogate_coverage"] for r in rounds], axis=0
                ).tolist(),
            }
            if rounds
            else None
        )
        methods[f"planner:{acquisition}"]["n_failed_mean"] = float(
            np.mean([run["n_failed"] for run in mine])
        )

    return {
        "objectives": list(names),
        "n_cheap_objectives": n_cheap,
        "n_rows": n,
        "n_candidates": int(len(candidates)),
        "n_screened_out": int((~mask).sum()),
        "true_front_size": int(len(reference.front)),
        "screened_out_front_members": int((~mask[reference.front]).sum()),
        "true_hypervolume": reference.hypervolume,
        "reference": config.reference,
        "constant_objectives": constant_objectives(names, truth),
        "config": asdict(config),
        "budget": int(schedule[-1]),
        "fraction_targets": targets,
        "schedule": schedule,
        "methods": methods,
        "curves": curves,
        "runs": [
            {
                "acquisition": run["acquisition"],
                "seed": run["seed"],
                "n_failed": run["n_failed"],
                "found_front": run["front"],
                "final": run["history"][-1],
            }
            for run in runs
        ],
    }


# --- results ------------------------------------------------------------------------------------

#: Okabe-Ito colours (readable with common colour-vision deficiencies) per method.
_COLOURS = {
    "planner:pareto": "#0072B2",
    "planner:hvi": "#009E73",
    "planner:uncertainty": "#E69F00",
    "planner:random": "#CC79A7",
    "baseline:random": "#7f7f7f",
    "baseline:cheap_only": "#D55E00",
}


def curve_rows(result: Mapping[str, Any]) -> list[dict[str, Any]]:
    """One row per method and budget: the data behind the plot, for ``planner_curves.csv``."""
    n_candidates = result["n_candidates"]
    return [
        {
            "method": method,
            "n_evaluated": p["n_evaluated"],
            "compute_fraction": p["n_evaluated"] / n_candidates,
            "compute_saved": 1 - p["n_evaluated"] / n_candidates,
            "pareto_recall_mean": p["pareto_recall_mean"],
            "pareto_recall_sd": p["pareto_recall_sd"],
            "pareto_precision_mean": p["pareto_precision_mean"],
            "hypervolume_ratio_mean": p["hypervolume_ratio_mean"],
        }
        for method, curve in result["curves"].items()
        for p in curve
    ]


def write_curves_csv(path: str | Path, result: Mapping[str, Any]) -> Path:
    path = Path(path)
    rows = curve_rows(result)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_curve_svg(path: str | Path, result: Mapping[str, Any], title: str) -> Path:
    """Pareto recall against the share of the pool evaluated, one line per method (a plain SVG
    written by hand: no plotting library is needed)."""
    width, height, left, right, top, bottom = 720, 440, 64, 200, 40, 56
    inner_w, inner_h = width - left - right, height - top - bottom
    n_candidates = result["n_candidates"]
    x_max = max(p["n_evaluated"] for curve in result["curves"].values() for p in curve)
    x_max = x_max / n_candidates

    def x(fraction: float) -> float:
        return left + inner_w * fraction / x_max

    def y(recall: float) -> float:
        return top + inner_h * (1 - recall)

    esc = xml.sax.saxutils.escape
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="sans-serif" font-size="12">',
        f"<title>{esc(title)}</title>",
        f"<desc>Pareto recall (share of the true Pareto front evaluated) against the share of "
        f"the pool evaluated. Mean over seeds; true front of {result['true_front_size']} "
        f"molecules among {n_candidates} candidates.</desc>",
        f'<rect width="{width}" height="{height}" fill="white"/>',
        f'<text x="{left}" y="22" font-size="14" font-weight="bold">{esc(title)}</text>',
    ]
    for tick in (0.0, 0.25, 0.5, 0.75, 1.0):
        parts.append(
            f'<line x1="{left}" x2="{left + inner_w}" y1="{y(tick):.1f}" y2="{y(tick):.1f}" '
            'stroke="#dddddd"/>'
        )
        parts.append(
            f'<text x="{left - 8}" y="{y(tick) + 4:.1f}" text-anchor="end">{tick:.2f}</text>'
        )
    for i in range(6):
        fraction = x_max * i / 5
        parts.append(
            f'<text x="{x(fraction):.1f}" y="{top + inner_h + 18}" text-anchor="middle">'
            f"{fraction:.0%}</text>"
        )
    parts.append(
        f'<text x="{left + inner_w / 2:.0f}" y="{height - 12}" text-anchor="middle">'
        "share of the pool evaluated (compute spent)</text>"
    )
    parts.append(
        f'<text x="16" y="{top + inner_h / 2:.0f}" text-anchor="middle" '
        f'transform="rotate(-90 16 {top + inner_h / 2:.0f})">Pareto recall</text>'
    )
    legend_y = top + 6
    for method, curve in result["curves"].items():
        colour = _COLOURS.get(method, "#000000")
        dash = ' stroke-dasharray="6 4"' if method.startswith("baseline:") else ""
        points = " ".join(
            f"{x(p['n_evaluated'] / n_candidates):.1f},{y(p['pareto_recall_mean']):.1f}"
            for p in curve
        )
        parts.append(
            f'<polyline fill="none" stroke="{colour}" stroke-width="2"{dash} points="{points}"/>'
        )
        lx = left + inner_w + 14
        parts.append(
            f'<line x1="{lx}" x2="{lx + 24}" y1="{legend_y}" y2="{legend_y}" stroke="{colour}" '
            f'stroke-width="2"{dash}/>'
        )
        parts.append(f'<text x="{lx + 30}" y="{legend_y + 4}">{esc(method)}</text>')
        legend_y += 20
    parts.append("</svg>")
    path = Path(path)
    path.write_text("\n".join(parts) + "\n")
    return path


def _pm(mean: float, sd: float) -> str:
    return f"{mean:.2f} ± {sd:.2f}"


def format_replay_report(name: str, result: Mapping[str, Any], description: str = "") -> str:
    """The markdown report of one replay (see the module docstring for what it can claim)."""
    cfg = result["config"]
    methods = result["methods"]
    fractions = list(result["fraction_targets"])
    lines = [f"# Planner replay: {name}", ""]
    if description:
        lines += [description, ""]
    lines += [
        f"Objectives (all maximized): {', '.join(result['objectives'])}; the first "
        f"{result['n_cheap_objectives']} known for every molecule (cheap), the others only when "
        "evaluated.",
        "",
        f"- pool: {result['n_rows']} molecules, {result['n_candidates']} candidates after the "
        f"cheap screen ({result['n_screened_out']} screened out)",
        f"- true Pareto front of the whole pool: {result['true_front_size']} molecules "
        f"({result['screened_out_front_members']} of them removed by the screen, so no method "
        f"can recall them); hypervolume {result['true_hypervolume']:.4f} (reference "
        f"{result['reference']:g})",
        f"- planner: surrogate {cfg['surrogate']!r}, {cfg['n_init']} initial + batches of "
        f"{cfg['batch_size']}, budget up to {max(cfg['fractions']):.0%} of the candidates "
        f"({result['budget']} evaluations), seeds {list(cfg['seeds'])}; random baseline "
        f"averaged over {cfg['baseline_seeds']} seeds",
    ]
    if result["constant_objectives"]:
        lines += [
            "",
            f"**Warning: {', '.join(result['constant_objectives'])} is constant over the pool.** "
            "It carries no ranking information, so the replay is effectively over fewer "
            "objectives (for a single target the ESM-2 features are the same for every molecule; "
            "a per-molecule Biology signal needs Boltz-2).",
        ]
    first = next(iter(methods.values()))["at_fraction"]
    header = "| method | " + " | ".join(
        f"{float(f):.0%} of the pool ({first[f]['n_evaluated']} evaluated)" for f in fractions
    )
    lines += ["", "## Pareto recall (share of the true front evaluated), mean ± sd over seeds", ""]
    lines += [header + " |", "|---|" + "---|" * len(fractions)]
    for method, entry in methods.items():
        cells = [
            _pm(
                entry["at_fraction"][f]["pareto_recall_mean"],
                entry["at_fraction"][f]["pareto_recall_sd"],
            )
            for f in fractions
        ]
        lines.append(f"| {method} | " + " | ".join(cells) + " |")
    lines += ["", "## Hypervolume ratio (found front / true front)", ""]
    lines += [header + " |", "|---|" + "---|" * len(fractions)]
    for method, entry in methods.items():
        cells = [f"{entry['at_fraction'][f]['hypervolume_ratio_mean']:.3f}" for f in fractions]
        lines.append(f"| {method} | " + " | ".join(cells) + " |")
    targets = list(next(iter(methods.values()))["compute_to_reach"])
    lines += [
        "",
        "## Compute saved at a given Pareto recall",
        "",
        "Share of the candidate pool NOT evaluated when the mean recall curve first reaches the "
        "recall (granularity: one batch).",
        "",
        "| method | " + " | ".join(f"recall >= {t}" for t in targets) + " |",
        "|---|" + "---|" * len(targets),
    ]
    for method, entry in methods.items():
        cells = []
        for t in targets:
            reach = entry["compute_to_reach"][t]
            cells.append(
                "not reached"
                if reach["n_evaluated"] is None
                else f"{reach['compute_saved']:.0%} ({reach['n_evaluated']} evaluated)"
            )
        lines.append(f"| {method} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "## Surrogate check",
        "",
        "Error on each batch the surrogate had predicted just before it was evaluated, and how "
        "often the truth fell inside predicted mean ± 2 std (nominal ~95%). Objectives in the "
        "order of the expensive columns.",
        "",
        "| acquisition | RMSE | coverage of mean ± 2 std |",
        "|---|---|---|",
    ]
    for method, entry in methods.items():
        diagnostics = entry.get("surrogate")
        if diagnostics:
            lines.append(
                f"| {method.removeprefix('planner:')} | "
                + ", ".join(f"{v:.3f}" for v in diagnostics["rmse_mean"])
                + " | "
                + ", ".join(f"{v:.0%}" for v in diagnostics["coverage_2sd_mean"])
                + " |"
            )
    lines += [
        "",
        "## Reading these numbers",
        "",
        "- This is a REPLAY: every expensive score was precomputed and the planner was charged "
        "one evaluation per molecule it asked for. It shows how much of the Pareto front of "
        "THESE scores is recovered for a given share of the compute; it does not show that the "
        "scores predict activity.",
        "- The objectives are the layer scores of a formula fitted on this pool's own labels "
        "(in-sample); the Chemistry score is the cheap one.",
        "- Recall is against the true front of the WHOLE pool, so molecules removed by the cheap "
        "screen count as missed. Hypervolume ratios depend on the reference point.",
        f"- {len(cfg['seeds'])} planner seeds: the sd is a rough indication of seed-to-seed "
        "variation, not a confidence interval. Planner settings are working defaults, untuned.",
    ]
    return "\n".join(lines) + "\n"


def write_replay(
    out_dir: str | Path,
    name: str,
    result: Mapping[str, Any],
    *,
    description: str = "",
    front: Sequence[Mapping[str, Any]] = (),
) -> list[Path]:
    """Write ``planner.json``, ``planner_curves.csv``, ``planner_curve.svg``,
    ``planner_report.md`` (and ``pareto_front.csv`` when ``front`` rows are given)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    path = out / "planner.json"
    path.write_text(json.dumps(result, indent=1, sort_keys=True, allow_nan=False) + "\n")
    paths.append(path)
    paths.append(write_curves_csv(out / "planner_curves.csv", result))
    paths.append(write_curve_svg(out / "planner_curve.svg", result, f"Planner replay: {name}"))
    path = out / "planner_report.md"
    path.write_text(format_replay_report(name, result, description))
    paths.append(path)
    if front:
        path = out / "pareto_front.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(front[0]))
            writer.writeheader()
            writer.writerows(front)
        paths.append(path)
    return paths
