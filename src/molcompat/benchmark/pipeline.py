"""The train / evaluate workflow behind ``molcompat train``, ``molcompat evaluate`` and the Kaggle
scripts: assemble layers, build the feature table, run the nested scaffold CV, fit the final
formula, write the results. Kept out of the CLI so that scripts and tests call the same code.
"""

import hashlib
import json
import platform
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from molcompat import __version__
from molcompat.benchmark.cv import BenchmarkResult, metric_values, run_cv
from molcompat.benchmark.methods import (
    DEFAULT_METHODS,
    ColumnBaseline,
    FormulaMethod,
    build_methods,
)
from molcompat.benchmark.metrics import PlattScaler, cluster_resamples, percentile_interval
from molcompat.benchmark.report import format_formula, jsonable, write_results
from molcompat.benchmark.table import FeatureTable, build_table, check_coverage
from molcompat.benchmark.tasks import TaskData, load_csv_task, load_task, target_summary
from molcompat.formula.model import CompatibilityFormula
from molcompat.formula.spec import FormulaSpec
from molcompat.layers.base import Layer
from molcompat.target import Target, load_targets

#: Dataset provenance entries reported next to the results (when the dataset has them).
LABEL_SOURCE_KEYS = (
    "chembl_db_version",
    "target_chembl_id",
    "active_pchembl",
    "inactive_pchembl",
    "n_grey_zone",
)


@dataclass
class TaskOptions:
    """Which labelled molecules to use: a built-in task or your own CSV."""

    task: str | None = None
    path: str | None = None  # local raw file for a built-in task
    csv: str | None = None
    label: str | None = None
    smiles_column: str = "smiles"
    invert: bool = False
    limit: int | None = None  # keep only the first N molecules (smoke runs)
    sample: int | None = None  # keep a seeded random subset of N molecules (after ``limit``)
    sample_seed: int = 0
    molecules: tuple[str, ...] | None = None  # keep exactly these SMILES (after ``sample``)
    # Target-bound tasks (neuro-*): the UniProt record file and the pChEMBL label thresholds.
    target_path: str | None = None
    active_pchembl: float | None = None
    inactive_pchembl: float | None = None

    def _task_extras(self) -> dict[str, Any]:
        extras: dict[str, Any] = {}
        if self.target_path is not None:
            extras["target_path"] = self.target_path
        if self.active_pchembl is not None:
            extras["active_pchembl"] = self.active_pchembl
        if self.inactive_pchembl is not None:
            extras["inactive_pchembl"] = self.inactive_pchembl
        return extras

    def load(self) -> TaskData:
        if (self.task is None) == (self.csv is None):
            raise ValueError("give exactly one of a built-in task or a csv")
        if self.csv is not None:
            if not self.label:
                raise ValueError("a csv task needs the label column (label=...)")
            data = load_csv_task(
                self.csv, label=self.label, smiles_column=self.smiles_column, invert=self.invert
            )
        else:
            assert self.task is not None
            data = load_task(self.task, self.path, **self._task_extras())
        if self.limit is not None:
            if self.limit < 1:
                raise ValueError("limit must be >= 1")
            data = _keep(
                data, np.arange(min(self.limit, len(data.molecules))), {"limit": self.limit}
            )
        if self.sample is not None:
            data = self._sampled(data)
        if self.molecules is not None:
            data = self._restricted(data)
        return data

    def _restricted(self, data: TaskData) -> TaskData:
        """Only the molecules named in ``molecules`` (pool order kept); every name must exist."""
        assert self.molecules is not None
        wanted = set(self.molecules)
        present = {m.smiles for m in data.molecules}
        if absent := wanted - present:
            example = sorted(absent)[0]
            raise ValueError(
                f"{len(absent)} requested molecule(s) are not in the task, e.g. {example!r}"
            )
        keep = np.array([i for i, m in enumerate(data.molecules) if m.smiles in wanted])
        if len(set(data.y[keep])) < 2:
            raise ValueError("the requested molecules contain only one class")
        return _keep(data, keep, {"restricted_to": len(keep)})

    def _sampled(self, data: TaskData) -> TaskData:
        """A seeded random subset of ``sample`` molecules, in the original order (bounds the cost
        of expensive backends); both classes must survive."""
        assert self.sample is not None
        if self.sample < 2:
            raise ValueError("sample must be >= 2")
        n = len(data.molecules)
        if self.sample >= n:
            return data
        rng = np.random.default_rng(self.sample_seed)
        keep = np.sort(rng.choice(n, size=self.sample, replace=False))
        if len(set(data.y[keep])) < 2:
            raise ValueError(f"a random sample of {self.sample} molecules has only one class")
        return _keep(data, keep, {"sample": self.sample, "sample_seed": self.sample_seed})


def _keep(data: TaskData, rows: np.ndarray, note: Mapping[str, Any]) -> TaskData:
    """The rows ``rows`` of ``data`` (kept in that order), with ``note`` added to the notes."""
    return TaskData(
        data.name,
        tuple(data.molecules[i] for i in rows),
        data.y[rows],
        tuple(data.groups[i] for i in rows),
        {**data.notes, **note},
        data.caveat,
        data.description,
        data.target,
    )


@dataclass
class LayerOptions:
    """How the layers are assembled. Chemistry is always on; physics/biology are the backend
    specs given (see ``molcompat features list``). With ``cache_only`` nothing is computed:
    backends read the feature cache that ``molcompat features precompute`` filled (e.g. on a
    Kaggle GPU), and a molecule missing from it simply has no features for that layer."""

    physics: list[str] = field(default_factory=list)
    biology: list[str] = field(default_factory=list)
    cache_dir: str | None = None
    read_dirs: list[str] = field(default_factory=list)
    cache_only: bool = False
    target_file: str | None = None
    target_name: str | None = None
    metabolites: str | None = None  # a file, or "auto" to fetch Human-GEM (None: no such features)

    def target(self) -> Target | None:
        if self.target_file is None:
            if self.target_name:
                raise ValueError("a target name needs a target file")
            return None
        targets = load_targets(self.target_file)
        if self.target_name is None:
            if len(targets) != 1:
                raise ValueError(
                    f"{self.target_file} has {len(targets)} targets; pick one with target_name"
                )
            return targets[0]
        by_name = {t.name: t for t in targets}
        if self.target_name not in by_name:
            raise ValueError(f"no target {self.target_name!r}; choose from {sorted(by_name)}")
        return by_name[self.target_name]


def build_layers(options: LayerOptions) -> list[Layer]:
    from molcompat.backends import FeatureCache
    from molcompat.backends.registry import create_backend, parse_spec
    from molcompat.backends.wrappers import CacheBackend
    from molcompat.layers import BiologyLayer, ChemistryLayer, PhysicsLayer

    reference = None
    if options.metabolites:
        from molcompat.chem.similarity import MetaboliteReference
        from molcompat.data import load_metabolites

        path = None if options.metabolites == "auto" else options.metabolites
        reference = MetaboliteReference(load_metabolites(path).smiles, standardize_input=False)
    layers: list[Layer] = [
        ChemistryLayer(metabolite_reference=reference, exclude_identical_metabolites=True)
    ]
    if not (options.physics or options.biology):
        return layers

    if options.cache_dir:
        cache = FeatureCache(options.cache_dir, read_roots=options.read_dirs)
    else:
        cache = FeatureCache.default(extra_read_roots=options.read_dirs)
    for layer_cls, specs in ((PhysicsLayer, options.physics), (BiologyLayer, options.biology)):
        if not specs:
            continue
        if options.cache_only:
            backends = [CacheBackend(cache, parse_spec(spec)[0]) for spec in specs]
            layers.append(_baseline_free(layer_cls, backends))
        else:
            backends = [create_backend(spec) for spec in specs]
            layers.append(_baseline_free(layer_cls, backends, cache=cache))
    return layers


def _baseline_free(layer_cls, backends, **kwargs) -> Layer:
    """A backend layer whose baseline score is irrelevant here (the benchmark reads features):
    it gets a constant ``score_fn`` so that it never needs a calibrated strain ramp."""
    return layer_cls(backends, score_fn=lambda features: 0.5, **kwargs)


# --- molecule identity for in-sample detection --------------------------------------------------


def molecule_hash(smiles: str) -> str:
    return hashlib.sha256(smiles.encode()).hexdigest()[:12]


# --- pipeline ----------------------------------------------------------------------------------


def make_table(
    task: TaskData, layers: Sequence[Layer], target: Target | None, min_coverage: float
) -> FeatureTable:
    """The feature table of ``task``. ``target`` (e.g. from a target file) overrides the task's
    own protein; without either, only target-free layers can score."""
    notes = dict(task.notes)
    if target is None:
        target = task.target
    elif task.target is not None and target != task.target:
        notes["target"] = target_summary(target)
        notes["target_overrides_task"] = task.target.key
    if target is not None:
        notes.setdefault("target", target_summary(target))
    table = build_table(layers, task.molecules, task.y, task.groups, target=target, notes=notes)
    for layer in layers:  # flush results computed through a cache, so they are not lost
        flush = getattr(layer, "flush", None)
        if callable(flush):
            flush()
    check_coverage(table, min_coverage, [layer.name for layer in layers])
    return table


@dataclass
class TrainOutcome:
    table: FeatureTable
    result: BenchmarkResult
    final_formula: CompatibilityFormula | None
    paths: list[Path]


def run_info(**options: Any) -> dict[str, Any]:
    """What is needed to reproduce a run: versions and every option."""
    return jsonable(
        {
            "molcompat": __version__,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "options": options,
        }
    )


def train(
    task_options: TaskOptions,
    layer_options: LayerOptions,
    out_dir: str | Path,
    *,
    methods: Sequence[str] = DEFAULT_METHODS,
    spec: FormulaSpec | None = None,
    n_splits: int = 5,
    seed: int = 0,
    n_boot: int = 1000,
    n_jobs: int | None = 1,
    min_coverage: float = 0.9,
    formula_options: Mapping[str, Any] | None = None,
) -> TrainOutcome:
    """Benchmark ``methods`` under nested scaffold CV, then fit the final formula on all rows.

    ``formula_options`` are ``FormulaMethod`` settings (``l2_grid``, ``weight_penalties``,
    ``directions``, ``baseline``, ``inner_splits``) for every formula method.

    The final formula is for USE, not for performance claims: its fit saw every row, so only the
    cross-validated numbers in the report are estimates of out-of-sample performance.
    """
    task = task_options.load()
    method_list = build_methods(methods, formula_options)
    if spec is not None:
        method_list = [
            replace(m, spec=spec) if isinstance(m, FormulaMethod) else m for m in method_list
        ]
    layers = build_layers(layer_options)
    table = make_table(task, layers, layer_options.target(), min_coverage)
    result = run_cv(
        table,
        method_list,
        task=task.name,
        n_splits=n_splits,
        seed=seed,
        n_boot=n_boot,
        n_jobs=n_jobs,
        notes={**_table_notes(table), **_metabolite_notes(layers, layer_options)},
    )

    final: CompatibilityFormula | None = None
    if any(isinstance(m, FormulaMethod) for m in method_list):
        template = next(m for m in method_list if isinstance(m, FormulaMethod))
        fitted = replace(template, evaluate_gate="fitted").fit(table, seed)
        final = CompatibilityFormula.from_dict(fitted.info["formula"])
        final = _with_provenance(final, task, table, seed)

    paths = write_results(result, table, out_dir, caveat=task.caveat, description=task.description)
    out = Path(out_dir)
    if final is not None:
        paths.append(final.save(out / "formula.json"))
        report = out / "report.md"
        report.write_text(report.read_text() + "\n" + format_formula(final, table.columns()))
    run_json = out / "run.json"
    run_json.write_text(
        json.dumps(
            run_info(
                task=vars(task_options),
                layers=vars(layer_options),
                methods=list(methods),
                n_splits=n_splits,
                seed=seed,
                n_boot=n_boot,
                n_jobs=n_jobs,
                min_coverage=min_coverage,
                spec=None if spec is None else spec.to_dict(),
                columns=list(table.names),
            ),
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    paths.append(run_json)
    return TrainOutcome(table, result, final, paths)


def _metabolite_notes(layers: Sequence[Layer], options: LayerOptions) -> dict[str, Any]:
    """Provenance of the metabolite-likeness reference, if the chemistry layer has one."""
    for layer in layers:
        reference = getattr(layer, "metabolite_reference", None)
        if reference is not None:
            return {
                "metabolite_reference": {
                    "source": options.metabolites,
                    "n_reference": len(reference),
                    "n_skipped": reference.n_skipped,
                    "exclude_identical": bool(layer.exclude_identical_metabolites),
                }
            }
    return {}


def _table_notes(table: FeatureTable) -> dict[str, Any]:
    notes: dict[str, Any] = {
        "layers": {k: f"{v:.0%} of rows have features" for k, v in table.layer_coverage().items()}
    }
    for key in ("layer_failures", "unscorable", "target", "target_overrides_task"):
        if key in table.notes:
            notes[key] = table.notes[key]
    provenance = table.notes.get("provenance") or {}
    label_source = {k: provenance[k] for k in LABEL_SOURCE_KEYS if k in provenance}
    if label_source:  # e.g. the ChEMBL release and the pChEMBL cut-offs of a neuro-* task
        notes["label_source"] = label_source
    return notes


def _with_provenance(
    formula: CompatibilityFormula, task: TaskData, table: FeatureTable, seed: int
) -> CompatibilityFormula:
    meta = {
        **formula.meta,
        "trained_on": {
            "task": task.name,
            "n": len(table),
            "seed": seed,
            "molecule_hashes": sorted(molecule_hash(s) for s in table.smiles),
        },
        "note": "fitted on every row of its task: its own scores there are in-sample",
    }
    return replace(formula, meta=meta)


# --- evaluate ----------------------------------------------------------------------------------


def evaluate(
    formula: CompatibilityFormula,
    table: FeatureTable,
    *,
    n_boot: int = 1000,
    seed: int = 0,
) -> dict[str, Any]:
    """Score ``table`` with a saved formula and compare it with QED / CNS-MPO4 on the same rows.

    ``in_sample`` is true when any of the molecules was in the formula's training set (the
    metrics are then optimistic for the formula). The baselines have no training; their
    calibration uses a Platt scaler fitted on these same rows (2 parameters, in-sample).
    """
    trained = set(formula.meta.get("trained_on", {}).get("molecule_hashes", []))
    overlap = sum(molecule_hash(s) in trained for s in table.smiles) if table.smiles else 0
    p = formula.probability_columns(table.columns(), table.n_vetoes)
    unscored = int((~np.isfinite(p)).sum())
    p = np.where(np.isfinite(p), p, float(table.y.mean()))
    methods: dict[str, tuple[np.ndarray, np.ndarray]] = {"formula": (p, np.clip(p, 0, 1))}
    for name, column, scale in (
        ("qed", "chemistry.qed", 1.0),
        ("cns_mpo4", "chemistry.cns_mpo4", 4),
    ):
        if column in table.names:
            fitted = ColumnBaseline(name, column, float(scale)).fit(table, 0)
            raw = fitted.predict(table)
            methods[name] = (raw, PlattScaler.fit(raw, table.y).predict(raw))

    draws: dict[str, dict[str, list[float]]] = {
        n: {m: [] for m in ("roc_auc", "pr_auc", "pr_auc_neg", "brier", "log_loss", "ece")}
        for n in methods
    }
    for idx in cluster_resamples(table.groups, n_boot, seed):
        for name, (rank, prob) in methods.items():
            for metric, value in metric_values(table.y[idx], rank[idx], prob[idx]).items():
                draws[name][metric].append(value)
    out: dict[str, Any] = {}
    for name, (rank, prob) in methods.items():
        values = metric_values(table.y, rank, prob)
        intervals = {m: percentile_interval(draws[name][m]) for m in values}
        out[name] = {
            m: {"value": values[m], "low": intervals[m].low, "high": intervals[m].high}
            for m in values
        }
    return jsonable(
        {
            "n_samples": len(table),
            "n_compatible": int(table.y.sum()),
            "n_scaffolds": len(set(table.groups)),
            "formula_unscored_rows": unscored,
            "in_sample": overlap > 0,
            "n_in_training_set": overlap,
            "trained_on": {
                k: v
                for k, v in formula.meta.get("trained_on", {}).items()
                if k != "molecule_hashes"
            },
            "metrics": out,
        }
    )
