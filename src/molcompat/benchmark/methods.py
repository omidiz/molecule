"""The methods a benchmark compares, all behind one ``fit(train) -> Fitted`` interface.

``kind`` says what ``predict`` returns: ``"probability"`` (an estimate of P(compatible), judged
as is, calibration included) or ``"score"`` (only the ranking is meaningful, e.g. QED; the
benchmark recalibrates it with Platt scaling fitted on the training fold, for calibration
metrics only).

Hyperparameters are chosen ONLY by an inner scaffold k-fold inside the training fold (lowest
pooled out-of-fold log loss; ties go to the earlier, more regularized candidate), never on the
test fold. Methods are small frozen dataclasses so they can be sent to worker processes.
"""

from abc import ABC, abstractmethod
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, ClassVar, Literal

import numpy as np

from molcompat._optional import require_sklearn
from molcompat.benchmark.metrics import log_loss
from molcompat.benchmark.table import FeatureTable
from molcompat.data.splits import scaffold_kfold
from molcompat.formula.fit import FormulaFitter
from molcompat.formula.spec import FormulaSpec, default_spec
from molcompat.formula.symbolic import RegressorFactory, SymbolicSearch

Kind = Literal["score", "probability"]


@dataclass
class Fitted:
    """A fitted method: ``predict(table)`` (one value per row) plus what was learned."""

    predict: Callable[[FeatureTable], np.ndarray]
    info: dict[str, Any] = field(default_factory=dict)


class Method(ABC):
    name: str
    kind: ClassVar[Kind]

    def check_available(self) -> None:
        """Raise ImportError early if an optional dependency is missing."""
        return None

    @abstractmethod
    def fit(self, train: FeatureTable, seed: int) -> Fitted: ...


# --- hyperparameter selection --------------------------------------------------------------


def select_by_inner_cv(
    train: FeatureTable,
    candidates: Sequence[Any],
    predict_fold: Callable[[Any, FeatureTable, FeatureTable], np.ndarray],
    *,
    folds: int,
    seed: int,
) -> tuple[int, list[float] | None]:
    """Index of the candidate with the lowest pooled out-of-fold log loss on ``train``, and the
    per-candidate losses. ``(0, None)`` when the training set is too small to split by scaffold
    (the first candidate is used and the caller records that)."""
    if len(candidates) == 1:
        return 0, None
    try:
        parts = scaffold_kfold(train.groups, folds, seed=seed, labels=train.y)
    except ValueError:
        return 0, None
    prevalence = float(train.y.mean())
    oof = np.full((len(candidates), len(train)), prevalence)
    for test_index in parts:
        in_fold = np.zeros(len(train), dtype=bool)
        in_fold[test_index] = True
        sub_train = train.subset(np.flatnonzero(~in_fold))
        if len(np.unique(sub_train.y)) < 2:
            continue  # nothing to learn from: this fold stays at the prevalence
        sub_test = train.subset(test_index)
        for k, candidate in enumerate(candidates):
            p = np.asarray(predict_fold(candidate, sub_train, sub_test), dtype=float)
            oof[k, test_index] = np.where(np.isfinite(p), p, float(sub_train.y.mean()))
    losses = [log_loss(train.y, np.clip(row, 0.0, 1.0)) for row in oof]
    return int(np.argmin(losses)), losses


# --- baselines -----------------------------------------------------------------------------


@dataclass(frozen=True)
class PrevalenceMethod(Method):
    """The base rate of the training fold for every molecule: the floor for the probability
    metrics (and an AUC of exactly 0.5)."""

    name: str = "prevalence"
    kind: ClassVar[Kind] = "probability"

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        rate = float(train.y.mean())
        return Fitted(lambda table: np.full(len(table), rate), {"rate": rate})


@dataclass(frozen=True)
class ColumnBaseline(Method):
    """An existing score column used as is (QED, CNS-MPO4): no parameters are learned."""

    name: str
    column: str
    scale: float = 1.0
    kind: ClassVar[Kind] = "score"

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        if self.column not in train.names:
            raise ValueError(
                f"baseline {self.name!r} needs the feature {self.column!r}; "
                "include the chemistry layer"
            )
        j = train.names.index(self.column)
        finite = train.X[np.isfinite(train.X[:, j]), j]
        if finite.size == 0:
            raise ValueError(f"feature {self.column!r} has no values in the training rows")
        fill = float(np.median(finite))

        def predict(table: FeatureTable) -> np.ndarray:
            col = table.X[:, table.names.index(self.column)]
            return np.where(np.isfinite(col), col, fill) / self.scale

        return Fitted(predict, {"column": self.column, "median_fill": fill})


# --- the formula ---------------------------------------------------------------------------


#: Penalty strengths tried for the formula, strongest first (ties in the inner CV go to the
#: earlier, more regularized entry). The penalty is a SUM over every shape parameter and weight
#: against a MEAN log loss, so the useful range sits well below 1: on a rare-class task the
#: signal is a few hundredths of a nat, and a strength of 0.01 already flattens every feature.
DEFAULT_L2_GRID = (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)


@dataclass(frozen=True)
class FormulaCandidate:
    """One hyperparameter setting of the formula fit (see ``FormulaMethod``)."""

    l2: float
    weight_penalty: float
    directions: Literal["strict", "free"]

    def label(self) -> str:
        return f"l2={self.l2:g},weight_penalty={self.weight_penalty:g},directions={self.directions}"


@dataclass(frozen=True)
class FormulaMethod(Method):
    """The unified formula, fitted by ``FormulaFitter``; the settings are chosen by inner
    scaffold CV, never on the test fold.

    The searched grid is ``l2_grid`` x ``weight_penalties`` x ``directions``:

    * ``l2``: strength of the shape penalty (see ``DEFAULT_L2_GRID``).
    * ``weight_penalty``: how strongly feature/layer weights are pulled towards equal, as a
      multiple of ``l2`` (``1.0`` = shrunk like the shapes; ``0.1`` lets a few informative
      features dominate many uninformative ones).
    * ``directions``: ``"strict"`` keeps the spec's ``up``/``down`` priors, ``"free"`` lets every
      sigmoid learn its own sign. ``"free"`` is skipped when the spec has nothing to relax.

    ``spec=None`` uses the default shapes for whatever features the table has (features without
    a default shape are left out and listed in the fit info). ``baseline`` fits the baseline odds
    (``FormulaFitter``); predictions are the formula's own probability. ``evaluate_gate="hard"``
    replaces the fitted gate by a hard veto at prediction time (an ablation; the hard gate is not
    fitted).
    """

    name: str = "formula"
    spec: FormulaSpec | None = None
    gate: Literal["off", "soft"] = "soft"
    l2_grid: tuple[float, ...] = DEFAULT_L2_GRID
    weight_penalties: tuple[float, ...] = (1.0, 0.1)
    directions: tuple[Literal["strict", "free"], ...] = ("strict", "free")
    baseline: bool = True
    inner_splits: int = 3
    class_weight: Literal["balanced"] | None = None
    evaluate_gate: Literal["fitted", "hard"] = "fitted"
    kind: ClassVar[Kind] = "probability"

    def check_available(self) -> None:
        try:
            import scipy.optimize  # noqa: F401
        except ImportError as exc:
            raise ImportError("fitting the formula needs `pip install 'molcompat[fit]'`") from exc

    def _spec_for(self, train: FeatureTable) -> tuple[FormulaSpec, list[str]]:
        if self.spec is not None:
            return self.spec, []
        return default_spec(train.names, self.gate)

    def candidates(self, spec: FormulaSpec) -> list[FormulaCandidate]:
        """The grid, most regularized first, without settings that would repeat another one."""
        relaxed = spec.with_free_directions()
        out: list[FormulaCandidate] = []
        for l2 in self.l2_grid:
            for weight_penalty in self.weight_penalties:
                for directions in self.directions:
                    if directions == "free" and relaxed == spec:
                        continue
                    out.append(FormulaCandidate(l2, weight_penalty, directions))
        if not out:
            raise ValueError("the formula grid is empty")
        return out

    def _fit_one(self, spec: FormulaSpec, candidate: FormulaCandidate, table: FeatureTable):
        fitted_spec = spec.with_free_directions() if candidate.directions == "free" else spec
        fitter = FormulaFitter(
            fitted_spec,
            l2=candidate.l2,
            weight_penalty=candidate.weight_penalty,
            baseline=self.baseline,
            class_weight=self.class_weight,
        )
        return fitter.fit(table.columns(), table.y, table.n_vetoes)

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        spec, unmatched = self._spec_for(train)
        candidates = self.candidates(spec)

        def predict_fold(
            candidate: FormulaCandidate, sub_train: FeatureTable, sub_test: FeatureTable
        ) -> np.ndarray:
            formula = self._fit_one(spec, candidate, sub_train).formula
            return formula.probability_columns(sub_test.columns(), sub_test.n_vetoes)

        best, losses = select_by_inner_cv(
            train, candidates, predict_fold, folds=self.inner_splits, seed=seed
        )
        chosen = candidates[best]
        result = self._fit_one(spec, chosen, train)
        formula = result.formula
        if self.evaluate_gate == "hard":
            formula = formula.with_gate("hard")
        info = {
            "l2": chosen.l2,
            "weight_penalty": chosen.weight_penalty,
            "directions": chosen.directions,
            "inner_log_loss": {c.label(): v for c, v in zip(candidates, losses, strict=True)}
            if losses
            else None,
            "fit": result.report.to_dict(),
            "features_without_default_shape": unmatched,
            "formula": formula.to_dict(),
        }
        return Fitted(
            lambda table: formula.probability_columns(table.columns(), table.n_vetoes), info
        )


# --- machine-learning references -----------------------------------------------------------


@dataclass
class _Imputer:
    """Median imputation and standardization from the training rows; all-missing and constant
    columns are dropped."""

    keep: np.ndarray
    median: np.ndarray
    mean: np.ndarray
    std: np.ndarray

    @classmethod
    def fit(cls, X: np.ndarray) -> "_Imputer":
        finite = np.isfinite(X)
        with np.errstate(all="ignore"):
            masked = np.where(finite, X, np.nan)
            median = np.nanmedian(masked, axis=0)
        filled = np.where(finite, X, median)
        std = np.nanstd(filled, axis=0)
        keep = finite.any(axis=0) & (std > 0)
        if not keep.any():
            raise ValueError("no varying feature in the training rows")
        return cls(keep, median[keep], filled[:, keep].mean(axis=0), std[keep])

    def transform(self, X: np.ndarray) -> np.ndarray:
        X = X[:, self.keep]
        return (np.where(np.isfinite(X), X, self.median) - self.mean) / self.std


@dataclass(frozen=True)
class LogisticMethod(Method):
    """L2-regularized logistic regression on all features (the interpretable ML reference);
    ``C`` chosen by inner scaffold CV. Needs scikit-learn."""

    name: str = "logreg"
    c_grid: tuple[float, ...] = (0.01, 0.1, 1.0, 10.0)
    inner_splits: int = 3
    kind: ClassVar[Kind] = "probability"

    def check_available(self) -> None:
        require_sklearn()

    @staticmethod
    def _fit_model(c: float, table: FeatureTable):
        from sklearn.linear_model import LogisticRegression

        prep = _Imputer.fit(table.X)
        model = LogisticRegression(C=c, max_iter=5000)
        model.fit(prep.transform(table.X), table.y)
        return lambda t: model.predict_proba(prep.transform(t.X))[:, 1], model, prep

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        self.check_available()

        def predict_fold(c: float, sub_train: FeatureTable, sub_test: FeatureTable) -> np.ndarray:
            return self._fit_model(c, sub_train)[0](sub_test)

        best, losses = select_by_inner_cv(
            train, self.c_grid, predict_fold, folds=self.inner_splits, seed=seed
        )
        predict, model, prep = self._fit_model(self.c_grid[best], train)
        names = [n for n, k in zip(train.names, prep.keep, strict=True) if k]
        coefs = {n: float(c) for n, c in zip(names, model.coef_[0], strict=True)}
        info = {
            "C": self.c_grid[best],
            "C_inner_log_loss": dict(zip(map(str, self.c_grid), losses, strict=True))
            if losses
            else None,
            "n_features": len(names),
            "largest_coefficients": dict(sorted(coefs.items(), key=lambda kv: -abs(kv[1]))[:10]),
        }
        return Fitted(predict, info)


@dataclass(frozen=True)
class GBMMethod(Method):
    """Histogram gradient boosting (the black-box ML reference; handles NaN natively); the small
    grid is chosen by inner scaffold CV. Needs scikit-learn."""

    name: str = "gbm"
    grid: tuple[tuple[int, int], ...] = ((2, 50), (2, 150), (3, 150))  # (max_depth, max_iter)
    learning_rate: float = 0.05
    min_samples_leaf: int = 10
    inner_splits: int = 3
    kind: ClassVar[Kind] = "probability"

    def check_available(self) -> None:
        require_sklearn()

    def _fit_model(self, params: tuple[int, int], table: FeatureTable, seed: int):
        from sklearn.ensemble import HistGradientBoostingClassifier

        depth, iterations = params
        model = HistGradientBoostingClassifier(
            max_depth=depth,
            max_iter=iterations,
            learning_rate=self.learning_rate,
            min_samples_leaf=self.min_samples_leaf,
            l2_regularization=1.0,
            early_stopping=False,
            random_state=seed,
        )
        model.fit(table.X, table.y)
        return lambda t: model.predict_proba(t.X)[:, 1]

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        self.check_available()

        def predict_fold(params, sub_train: FeatureTable, sub_test: FeatureTable) -> np.ndarray:
            return self._fit_model(params, sub_train, seed)(sub_test)

        best, losses = select_by_inner_cv(
            train, self.grid, predict_fold, folds=self.inner_splits, seed=seed
        )
        predict = self._fit_model(self.grid[best], train, seed)
        info = {
            "max_depth": self.grid[best][0],
            "max_iter": self.grid[best][1],
            "grid_inner_log_loss": dict(zip(map(str, self.grid), losses, strict=True))
            if losses
            else None,
        }
        return Fitted(predict, info)


# --- symbolic regression -------------------------------------------------------------------


@dataclass(frozen=True)
class SymbolicMethod(Method):
    """Equation discovery with PySR (or any injected regressor); a ranking score, calibrated by
    the benchmark. Optional: see ``molcompat.formula.symbolic``."""

    name: str = "symbolic"
    factory: RegressorFactory | None = None
    max_features: int = 8
    kind: ClassVar[Kind] = "score"

    def check_available(self) -> None:
        from molcompat.formula.symbolic import INSTALL_HINT, pysr_available

        if self.factory is None and not pysr_available():
            raise ImportError(INSTALL_HINT)

    def fit(self, train: FeatureTable, seed: int) -> Fitted:
        self.check_available()
        from molcompat.formula.symbolic import default_regressor_factory

        factory = self.factory or default_regressor_factory(seed)
        model = SymbolicSearch(factory, max_features=self.max_features, seed=seed).fit(
            train.columns(), train.y
        )
        info = {
            "equation": model.equation,
            "variables": {f"x{i}": name for i, name in enumerate(model.features)},
        }
        return Fitted(lambda table: model.predict(table.columns()), info)


# --- registry ------------------------------------------------------------------------------

DEFAULT_METHODS = ("prevalence", "qed", "cns_mpo4", "formula", "logreg", "gbm")


def build_methods(
    names: Sequence[str] = DEFAULT_METHODS, formula: Mapping[str, Any] | None = None
) -> list[Method]:
    """Methods by name: ``prevalence``, ``qed``, ``cns_mpo4``, ``formula``, ``formula-hard``,
    ``logreg``, ``gbm``, ``symbolic``. Missing optional dependencies fail here, early.

    ``formula`` holds ``FormulaMethod`` settings (grid, ``baseline``, ...) used by both formula
    variants."""
    options = dict(formula or {})
    factories: dict[str, Callable[[], Method]] = {
        "prevalence": PrevalenceMethod,
        "qed": lambda: ColumnBaseline("qed", "chemistry.qed"),
        "cns_mpo4": lambda: ColumnBaseline("cns_mpo4", "chemistry.cns_mpo4", scale=4.0),
        "formula": lambda: FormulaMethod(**options),
        "formula-hard": lambda: FormulaMethod(name="formula-hard", evaluate_gate="hard", **options),
        "logreg": LogisticMethod,
        "gbm": GBMMethod,
        "symbolic": SymbolicMethod,
    }
    unknown = [n for n in names if n not in factories]
    if unknown:
        raise ValueError(f"unknown method(s) {unknown}; choose from {sorted(factories)}")
    if len(set(names)) != len(names):
        raise ValueError("method names must be unique")
    methods = [factories[n]() for n in names]
    for method in methods:
        method.check_available()
    return methods


__all__ = [
    "DEFAULT_METHODS",
    "DEFAULT_L2_GRID",
    "ColumnBaseline",
    "Fitted",
    "FormulaCandidate",
    "FormulaMethod",
    "GBMMethod",
    "LogisticMethod",
    "Method",
    "PrevalenceMethod",
    "SymbolicMethod",
    "build_methods",
    "select_by_inner_cv",
]
