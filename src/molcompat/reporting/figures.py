"""Figures from the tracked planner replays and Pareto fronts.

Static, vector-first (SVG and PDF, plus a high-DPI PNG for the 3-D view): one axis per panel, no
dual axes, a fixed categorical order (the same method keeps the same color in every figure),
dashes as a second encoding so the figures survive grayscale printing and color-vision
deficiency. Output is deterministic (fixed hash salt, no timestamps) so a rebuild only changes
the files whose data changed."""

import csv
import json
import math
import textwrap
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from molcompat.pareto import non_dominated_mask

#: Categorical slots in fixed order (a validated palette: adjacent pairs clear the
#: color-vision-deficiency and normal-vision separation floors).
SLOTS = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
INK, MUTED, GRID, NEUTRAL = "#191919", "#666666", "#e3e3e3", "#9a9a9a"
PLANNER_METHODS = (
    "planner:pareto",
    "planner:hvi",
    "planner:uncertainty",
    "planner:random",
    "baseline:random",
    "baseline:cheap_only",
)
METHOD_NAMES = {
    "planner:pareto": "Planner: Pareto",
    "planner:hvi": "Planner: hypervolume improvement",
    "planner:uncertainty": "Planner: uncertainty",
    "planner:random": "Planner: random acquisition",
    "baseline:random": "Baseline: random sampling",
    "baseline:cheap_only": "Baseline: cheap tier only",
}
OBJECTIVE_NAMES = {"chemistry": "Chemistry", "physics": "Physics", "biology": "Biology"}


def _matplotlib():
    try:
        import matplotlib
        from matplotlib.figure import Figure
    except ImportError as exc:  # pragma: no cover - matplotlib is in the dev and paper extras
        raise ImportError(
            "figures need matplotlib: `pip install 'molcompat[paper]'` (or matplotlib)"
        ) from exc
    matplotlib.rcParams.update(
        {
            "svg.hashsalt": "molcompat",
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            # pinned: DejaVu Sans ships with matplotlib, whereas a machine's matplotlibrc may name
            # another font (and the glyph outlines go into the svg / pdf), so a rebuild elsewhere
            # would otherwise change every figure
            "font.family": ["DejaVu Sans"],
            "font.size": 9,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "axes.titlesize": 9,
            "axes.titleweight": "bold",
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "text.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    return Figure


def save(fig, base: Path, dpi: int = 300, png: bool = False) -> list[Path]:
    """Write ``base``.svg and ``base``.pdf (vector) and optionally ``base``.png at ``dpi``."""
    paths = []
    for suffix, meta in (
        (".svg", {"Date": None}),
        (".pdf", {"CreationDate": None, "Producer": "molcompat"}),
        *([(".png", {"Software": None})] if png else []),
    ):
        path = base.with_suffix(suffix)
        fig.savefig(path, dpi=dpi, format=suffix[1:], metadata=meta, facecolor="white")
        paths.append(path)
    return paths


# --- planner efficiency ---------------------------------------------------------------------


@dataclass(frozen=True)
class PlannerRun:
    """One task's ``planner.json``."""

    label: str
    data: dict[str, Any]

    def curve(self, method: str) -> list[dict[str, float]]:
        return self.data["curves"].get(method, [])


def load_planner(path: Path, label: str) -> PlannerRun:
    data = json.loads(path.read_text())
    for key in ("curves", "n_candidates", "objectives"):
        if key not in data:
            raise ValueError(f"{path} has no {key!r} (not a planner replay?)")
    return PlannerRun(label, data)


def planner_figure(
    runs: Sequence[PlannerRun], base: Path, title: str, note: str, dpi: int = 300
) -> list[Path]:
    """Pareto recall (top row) and hypervolume ratio (bottom row) against the fraction of the
    pool sent to the expensive tier, one column per task. Lines are the mean over seeds."""
    Figure = _matplotlib()
    n = len(runs)
    fig = Figure(figsize=(3.6 * n + 0.6, 6.2), layout="constrained")
    axes = fig.subplots(2, n, squeeze=False, sharey="row")
    present = [m for m in PLANNER_METHODS if any(r.curve(m) for r in runs)]
    for col, run in enumerate(runs):
        total = run.data["n_candidates"]
        for row, (key, ylabel) in enumerate(
            (
                ("pareto_recall_mean", "Pareto recall"),
                ("hypervolume_ratio_mean", "Hypervolume ratio"),
            )
        ):
            ax = axes[row][col]
            ax.set_ylim(-0.02, 1.04)
            ax.grid(color=GRID, linewidth=0.6)
            ax.set_axisbelow(True)
            for method in present:
                points = run.curve(method)
                if not points:
                    continue
                x = [p["n_evaluated"] / total for p in points]
                y = [p[key] for p in points]
                slot = PLANNER_METHODS.index(method)
                # identical curves (two acquisitions that pick the same molecules) stay visible:
                # earlier slots are drawn wider and underneath
                ax.plot(
                    x,
                    y,
                    color=SLOTS[slot],
                    linewidth=3.2 - 0.45 * slot,
                    zorder=3 + slot,
                    linestyle="--" if method.startswith("baseline") else "-",
                    label=METHOD_NAMES[method],
                )
            if row == 0:
                ax.set_title(run.label)
            if row == 1:
                ax.set_xlabel("Fraction of the pool evaluated by the expensive tier")
            if col == 0:
                ax.set_ylabel(ylabel)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False)
    fig.get_layout_engine().set(rect=(0.0, 0.0, 1.0, 0.915))  # room for the title and the note
    fig.text(0.5, 0.995, title, fontsize=10, fontweight="bold", ha="center", va="top")
    fig.text(0.5, 0.962, textwrap.fill(note, 125), fontsize=7, color=MUTED, ha="center", va="top")
    return save(fig, base, dpi)


# --- Pareto fronts --------------------------------------------------------------------------


@dataclass(frozen=True)
class Candidates:
    """Molecules with their objective values. ``on_front`` is the non-dominated set of the rows
    that have every objective; ``all_rows`` is False when only the front itself was tracked."""

    smiles: list[str]
    labels: list[str]
    names: list[str]
    values: np.ndarray  # (n, k), NaN = unscorable
    on_front: np.ndarray
    extra: dict[str, list[str]]
    all_rows: bool

    @property
    def varying(self) -> list[int]:
        """Objectives that carry ranking information (not constant over the finite rows)."""
        out = []
        for j in range(self.values.shape[1]):
            col = self.values[np.isfinite(self.values[:, j]), j]
            if len(col) and float(col.max() - col.min()) > 1e-9:
                out.append(j)
        return out

    def top(self, n: int) -> list[int]:
        """The ``n`` front members with the best equal-weight mean of the varying objectives
        (a presentation order, not a validated ranking)."""
        use = self.varying or list(range(self.values.shape[1]))
        score = np.nanmean(self.values[:, use], axis=1)
        order = [i for i in np.argsort(-score, kind="stable") if self.on_front[i]]
        return [int(i) for i in order[:n]]


#: The 3-D view starts each axis at this percentile of the candidates (the upper end stays at the
#: maximum): a handful of low-scoring candidates would otherwise stretch the box until the front
#: and ~95% of the pool sit in one corner. 0 keeps the full range.
ZOOM_PERCENTILE = 5.0


@dataclass(frozen=True)
class Zoom:
    """A cropped plotting box: ``limits`` per axis (padded), and how many of the DOMINATED
    candidates lie outside it (those are not drawn; front members never are cropped)."""

    limits: list[tuple[float, float]]
    inside: np.ndarray  # per row: drawn (True) or cropped (False); front rows are always True
    n_hidden: int
    n_dominated: int
    percentile: float

    @property
    def cropped(self) -> bool:
        return self.n_hidden > 0

    def caption(self) -> str:
        """One line for the figure: what was cropped and how much."""
        if self.percentile <= 0 or not self.n_dominated:
            return "Axes span the full range of the candidates."
        share = self.n_hidden / self.n_dominated
        return (
            f"Axes start at the {self.percentile:g}th percentile of each objective (every Pareto "
            f"front member is inside the box): {self.n_hidden} of {self.n_dominated} dominated "
            f"candidates ({share:.0%}) lie outside it and are not drawn."
        )


def zoom_box(
    cands: Candidates,
    axes: Sequence[int],
    percentile: float = ZOOM_PERCENTILE,
    pad: float = 0.04,
) -> Zoom:
    """The plotting box for ``axes``: from the ``percentile`` of the finite candidates (or the
    lowest front member, whichever is lower) up to their maximum, padded by ``pad`` of its span.
    Dominated candidates outside the box are counted in the result and left out of ``inside``."""
    if not 0 <= percentile < 50:
        raise ValueError(f"percentile must be in [0, 50), got {percentile}")
    pts = cands.values[:, list(axes)]
    ok = np.isfinite(pts).all(axis=1)
    front = ok & cands.on_front
    limits, floor = [], []
    for k in range(pts.shape[1]):
        column = pts[ok, k]
        low = float(np.percentile(column, percentile)) if percentile > 0 else float(column.min())
        if front.any():
            low = min(low, float(pts[front, k].min()))
        high = float(column.max())
        margin = pad * (high - low) if high > low else 0.05
        limits.append((low - margin, high + margin))
        floor.append(low)
    inside = ok & (pts >= np.array(floor) - 1e-12).all(axis=1)
    inside |= front
    dominated = ok & ~cands.on_front
    return Zoom(
        limits, inside, int((dominated & ~inside).sum()), int(dominated.sum()), float(percentile)
    )


def load_candidates(directory: Path, objectives: Sequence[str]) -> Candidates | None:
    """``objectives.csv`` (every candidate) if present, else ``pareto_front.csv`` (the front)."""
    path = directory / "objectives.csv"
    all_rows = path.is_file()
    if not all_rows:
        path = directory / "pareto_front.csv"
        if not path.is_file():
            return None
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    names = [o for o in objectives if rows and o in rows[0]]
    if not rows or not names:
        return None

    def number(text: str) -> float:
        try:
            return float(text)
        except ValueError:
            return math.nan

    values = np.array([[number(r[n]) for n in names] for r in rows], dtype=float)
    finite = np.isfinite(values).all(axis=1)
    on_front = np.zeros(len(rows), dtype=bool)
    if finite.any():
        on_front[np.flatnonzero(finite)] = non_dominated_mask(values[finite])
    extra = {key: [r.get(key, "") for r in rows] for key in ("role", "cns_mpo4") if key in rows[0]}
    return Candidates(
        [r["smiles"] for r in rows],
        [r.get("label", "") for r in rows],
        names,
        values,
        on_front,
        extra,
        all_rows,
    )


def pareto_figure_2d(cands: Candidates, base: Path, title: str, top: int, dpi: int = 300):
    """Every pair of varying objectives; the front and the ``top`` candidates are highlighted."""
    Figure = _matplotlib()
    varying = cands.varying
    pairs = [(a, b) for i, a in enumerate(varying) for b in varying[i + 1 :]]
    if not pairs:
        return []
    fig = Figure(figsize=(max(5.2, 3.9 * len(pairs) + 0.4), 5.0), layout="constrained")
    axes = fig.subplots(1, len(pairs), squeeze=False)[0]
    best = cands.top(top)
    for ax, (a, b) in zip(axes, pairs, strict=True):
        _draw(ax, cands, (a, b), best)
        ax.set_xlabel(OBJECTIVE_NAMES.get(cands.names[a], cands.names[a]) + " score")
        ax.set_ylabel(OBJECTIVE_NAMES.get(cands.names[b], cands.names[b]) + " score")
        ax.grid(color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    handles, labels = axes[0].get_legend_handles_labels()
    ncol = 1 if len(pairs) == 1 else 3
    fig.legend(handles, labels, loc="outside lower center", ncol=ncol, frameon=False)
    fig.suptitle(title, fontsize=10, fontweight="bold")
    return save(fig, base, dpi)


def _draw(
    ax,
    cands: Candidates,
    axes: Sequence[int],
    best: Sequence[int],
    drawn: np.ndarray | None = None,
) -> None:
    """``drawn``: rows to show (default all); a 3-D axis does not clip, so rows outside a cropped
    box have to be left out here."""
    pts = cands.values[:, list(axes)]
    ok = np.isfinite(pts).all(axis=1)
    if drawn is not None:
        ok &= drawn
    rest = ok & ~cands.on_front
    front = ok & cands.on_front
    three = len(axes) == 3
    kw = {"depthshade": False} if three else {}

    def plot(mask, **style):
        ax.scatter(*[pts[mask, k] for k in range(len(axes))], **style, **kw)

    if rest.any():
        plot(rest, s=14, color=NEUTRAL, alpha=0.55, linewidths=0, label="Dominated candidates")
    plot(
        front,
        s=34,
        color=SLOTS[0],
        edgecolors="white",
        linewidths=0.8,
        label="Pareto front" + ("" if cands.all_rows else " (tracked members only)"),
    )
    if best:
        top = np.zeros(len(pts), dtype=bool)
        top[list(best)] = True
        top &= ok
        plot(
            top,
            s=84,
            facecolors="none",
            edgecolors=SLOTS[1],
            linewidths=1.6,
            label=f"Top {len(best)} front members (equal-weight mean)",
        )
        if not three:
            for rank, i in enumerate(best, start=1):
                if ok[i]:
                    ax.annotate(
                        str(rank),
                        pts[i],
                        textcoords="offset points",
                        xytext=(7, 5) if rank % 2 else (-10, -9),
                        fontsize=7,
                        color=INK,
                    )


def pareto_figure_3d(
    cands: Candidates,
    base: Path,
    title: str,
    top: int,
    dpi: int = 300,
    zoom_percentile: float = ZOOM_PERCENTILE,
):
    """The three-objective view; only drawn when all three objectives vary. The box is cropped to
    ``zoom_box`` (a few low-scoring candidates would otherwise compress the front into a corner)
    and the figure says how many dominated candidates that leaves out; ``zoom_percentile=0``
    shows the full range."""
    Figure = _matplotlib()
    if len(cands.varying) < 3 or cands.values.shape[1] < 3:
        return []
    fig = Figure(figsize=(6.2, 5.9), layout="constrained")
    ax = fig.add_subplot(projection="3d")
    axes = cands.varying[:3]
    zoom = zoom_box(cands, axes, zoom_percentile)
    _draw(ax, cands, axes, cands.top(top), drawn=zoom.inside)
    for setter, j in zip((ax.set_xlabel, ax.set_ylabel, ax.set_zlabel), axes, strict=True):
        setter(OBJECTIVE_NAMES.get(cands.names[j], cands.names[j]) + " score")
    ax.set_xlim(*zoom.limits[0])
    ax.set_ylim(*zoom.limits[1])
    ax.set_zlim(*zoom.limits[2])
    ax.view_init(elev=22, azim=-58)
    fig.suptitle(title, fontsize=10, fontweight="bold")
    # a strip under the plot holds the legend and, below it, the crop caption: constrained layout
    # is told to leave it free, and both are placed in it by hand
    fig.get_layout_engine().set(rect=(0, 0.15, 1, 0.85))
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.055),
        ncol=2,
        frameon=False,
    )
    fig.text(
        0.5,
        0.012,
        "\n".join(textwrap.wrap(zoom.caption(), 100)),
        ha="center",
        va="bottom",
        fontsize=7,
        color=MUTED,
    )
    return save(fig, base, dpi, png=True)
