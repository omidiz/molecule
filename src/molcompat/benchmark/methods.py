"""The methods a benchmark compares, all behind one ``fit(train) -> Fitted`` interface.

``kind`` says what ``predict`` returns: ``"probability"`` (an estimate of P(compatible), judged
as is, calibration included) or ``"score"`` (only the ranking is meaningful, e.g. QED; the
benchmark recalibrates it with Platt scaling fitted on the training fold, for calibration
metrics only).

Hyperparameters are chosen ONLY by an inner scaffold k-fold inside the training fold, never on
the test fold: the machine-learning references by the lowest pooled out-of-fold log loss, the
formula likewise under its default identity link (with the Step 4 v1 setting as the incumbent
that a candidate must clearly beat) or by the mean inner-fold ROC-AUC under the baseline link;
its probability scale can be recalibrated on the same inner predictions (``calibrate``, off by
default; see ``FormulaMethod``).
Ties go to the earlier, more regularized candidate. Methods are small frozen dataclasses so
they can be sent to worker processes.
"""

import math
from abc import ABC, abstractmethod
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, ClassVar, Literal

import numpy as np

from molcompat._optional import require_sklearn
from molcompat.benchmark.metrics import log_loss, roc_auc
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


@dataclass(frozen=True)
class InnerSelection:
    """What an inner scaffold CV learned about a list of candidates (``train`` rows only).

    ``oof[k, i]`` is candidate ``k``'s out-of-fold probability for training row ``i`` (a fold
    that cannot be fitted, or a row the candidate cannot score, holds that fold's prevalence).
    ``aucs[k]`` is the MEAN over the inner folds that hold both classes of the ROC-AUC of that
    candidate (None when no inner fold does). ``criterion`` is what actually decided.
    """

    index: int
    log_losses: list[float]
    aucs: list[float | None]
    oof: np.ndarray
    criterion: str
    anchored: bool = False  # the incumbent was kept because nothing beat it clearly


def inner_cv_oof(
    train: FeatureTable,
    candidates: Sequence[Any],
    predict_fold: Callable[[Any, FeatureTable, FeatureTable], np.ndarray],
    *,
    folds: int,
    seed: int,
) -> tuple[list[np.ndarray], np.ndarray] | None:
    """The inner scaffold folds of ``train`` (as index arrays) and every candidate's out-of-fold
    probabilities, or None when ``train`` is too small to split by scaffold."""
    try:
        parts = scaffold_kfold(train.groups, folds, seed=seed, labels=train.y)
    except ValueError:
        return None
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
    return parts, oof


def select_candidate(
    train: FeatureTable,
    candidates: Sequence[Any],
    predict_fold: Callable[[Any, FeatureTable, FeatureTable], np.ndarray],
    *,
    folds: int,
    seed: int,
    criterion: Literal["log_loss", "auc"] = "log_loss",
    anchor: int | None = None,
    anchor_z: float = 1.0,
) -> InnerSelection | None:
    """Pick a candidate by inner scaffold CV on ``train`` alone (never on a test fold).

    ``criterion="log_loss"``: the lowest pooled out-of-fold log loss. ``"auc"``: the highest mean
    inner-fold ROC-AUC, the way the benchmark itself scores ranking (a tie, to 1e-9, goes to the
    lower log loss and then to the earlier, more regularized candidate; with no inner fold that
    holds both classes it falls back to log loss). None when ``train`` cannot be split.

    Why two: on a rare-class task the log loss of a candidate is dominated by the base rate, so
    its differences are a few thousandths of a nat and mostly noise, and the lowest one tends to
    be the flattest, over-regularized formula (it ranks worst). The AUC is what the benchmark
    reports; the probability scale is then calibrated separately (``fit_platt``).

    ``anchor`` (log-loss selection only) is the index of an INCUMBENT candidate, the setting that
    is used when the data say nothing: the winner replaces it only if its mean per-row advantage
    in out-of-fold log loss exceeds ``anchor_z`` standard errors of that advantage (z = 1 is the
    usual one-standard-error rule, with the incumbent as the reference). Picking the minimum of
    ~20 noisy numbers always picks a candidate whose advantage is partly luck; anchoring keeps the
    selection from paying for that luck when the evidence is weak. The standard error treats rows
    as independent, which scaffold groups make slightly optimistic, so the rule is a damper, not
    a test.
    """
    if criterion not in ("log_loss", "auc"):
        raise ValueError(f"criterion must be 'log_loss' or 'auc', got {criterion!r}")
    inner = inner_cv_oof(train, candidates, predict_fold, folds=folds, seed=seed)
    if inner is None:
        return None
    parts, oof = inner
    losses = [log_loss(train.y, np.clip(row, 0.0, 1.0)) for row in oof]
    aucs: list[float | None] = []
    for row in oof:
        per_fold = [
            roc_auc(train.y[idx], row[idx]) for idx in parts if len(np.unique(train.y[idx])) == 2
        ]
        aucs.append(float(np.mean(per_fold)) if per_fold else None)
    used = criterion
    if criterion == "auc" and all(a is None for a in aucs):
        used = "log_loss"
    anchored = False
    if used == "log_loss":
        best = int(np.argmin(losses))
        if anchor is not None and best != anchor:
            if not 0 <= anchor < len(candidates):
                raise ValueError(f"anchor {anchor} is not a candidate index")
            gain = _row_losses(train.y, oof[anchor]) - _row_losses(train.y, oof[best])
            se = float(gain.std(ddof=1) / np.sqrt(len(gain))) if len(gain) > 1 else math.inf
            if not gain.mean() > anchor_z * se:
                best, anchored = anchor, True
    else:
        best_auc = max(a for a in aucs if a is not None)
        tied = [k for k, a in enumerate(aucs) if a is not None and a >= best_auc - 1e-9]
        best = min(tied, key=lambda k: (round(losses[k], 9), k))
    return InnerSelection(best, losses, aucs, oof, used, anchored)


def _row_losses(y: np.ndarray, p: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    p = np.clip(p, eps, 1.0 - eps)
    return -(y * np.log(p) + (1.0 - y) * np.log(1.0 - p))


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
    chosen = select_candidate(
        train, candidates, predict_fold, folds=folds, seed=seed, criterion="log_loss"
    )
    if chosen is None:
        return 0, None
    return chosen.index, chosen.log_losses


# --- calibrating the probability scale -----------------------------------------------------


def _logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(p, 1e-6, 1.0 - 1e-6)
    return np.log(p / (1.0 - p))


def fit_calibration(
    x: np.ndarray, y: np.ndarray, *, slope_prior: float = 1e-3
) -> tuple[float, float] | None:
    """``(alpha, beta)`` of ``P(y = 1) = sigmoid(alpha + beta * x)`` fitted to out-of-fold values
    ``x`` (already on a logit-like scale) of the labels ``y``: Platt scaling.

    A 2-parameter logistic regression by Newton's method with a vanishing pull of ``beta``
    towards 1 (``slope_prior``) so that near-separable data stays finite. Returns None when it
    cannot be fitted or the slope is not positive: a non-positive ``beta`` says ``x`` carries no
    ranking information out of fold, and a monotone map must not reverse the ranking, so the
    caller keeps the original probabilities.
    """
    values = np.asarray(x, dtype=float)
    labels = np.asarray(y, dtype=float)
    ok = np.isfinite(values)
    values, labels = values[ok], labels[ok]
    if len(values) < 4 or len(np.unique(labels)) < 2 or np.ptp(values) == 0:
        return None
    design = np.column_stack([np.ones_like(values), values])
    theta = np.array([_logit(np.array([labels.mean()]))[0], 0.0])  # start flat at the base rate
    prior = np.diag([0.0, slope_prior])
    for _ in range(100):
        q = 1.0 / (1.0 + np.exp(-np.clip(design @ theta, -35, 35)))
        grad = design.T @ (q - labels) / len(values) + prior @ (theta - np.array([0.0, 1.0]))
        hess = (design.T * (q * (1 - q))) @ design / len(values) + prior + 1e-9 * np.eye(2)
        step = np.linalg.solve(hess, grad)
        theta = theta - step
        if np.max(np.abs(step)) < 1e-9:
            break
    alpha, beta = float(theta[0]), float(theta[1])
    if not (np.isfinite(alpha) and np.isfinite(beta)) or beta <= 0:
        return None
    return alpha, beta


def fit_platt(
    probability: np.ndarray, y: np.ndarray, *, slope_prior: float = 1e-3
) -> tuple[float, float] | None:
    """Platt scaling of probabilities: ``logit(p') = alpha + beta * logit(p)`` (see
    ``fit_calibration``)."""
    p = np.asarray(probability, dtype=float)
    return fit_calibration(np.where(np.isfinite(p), _logit(p), np.nan), y, slope_prior=slope_prior)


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
#: against a MEAN log loss, so the useful range sits well below 1. Step 4 v1 chose 0.001, the
#: smallest value of its grid, in all 15 folds; the grid brackets it on both sides. Nothing as flat
#: as the v2 grid's 0.03 and 0.1 (``LEGACY_L2_GRID``), which only ever won on noise.
DEFAULT_L2_GRID = (0.01, 0.003, 0.001, 0.0003, 0.0001)
#: The Step 4 v2 grid, kept to reproduce its results (``--l2-grid``).
LEGACY_L2_GRID = (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)


@dataclass(frozen=True)
class FormulaCandidate:
    """One hyperparameter setting of the formula fit (see ``FormulaMethod``)."""

    l2: float
    weight_penalty: float
    directions: Literal["strict", "free"]

    def label(self) -> str:
        return f"l2={self.l2:g},weight_penalty={self.weight_penalty:g},directions={self.directions}"


#: The Step 4 v1 setting (identity link, l2 = 1e-3, one weight penalty, strict directions): the
#: incumbent of the log-loss selection (``FormulaMethod.anchor``).
ANCHOR = FormulaCandidate(0.001, 1.0, "strict")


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

    ``baseline`` chooses the link the shapes are FITTED under. The default (False) is the original
    model whose total is the probability (identity link); ``True`` adds fitted baseline odds
    (``P = r*total / (1 + r*total)``). Step 4 v2 switched to the baseline link and lost 0.05-0.06
    ROC-AUC on every rare-class task. With the offset free the data term no longer pins the scale
    of the total, so flat formulas fit as well as informative ones (their probabilities are the
    same base rate), and with so few negatives the extra freedom is mostly noise. On synthetic
    rare-class tables the identity link ranked at least as well as the baseline link at every
    penalty strength tried (``tests/test_formula_selection.py``, ``docs`` in the Step 4 notes).

    ``selection`` is how the inner CV ranks the candidates: ``"log_loss"`` (pooled out-of-fold
    log loss), ``"auc"`` (mean inner-fold ROC-AUC), or ``"auto"`` (default): log loss under the
    identity link, where the total must itself be the probability and so log loss separates flat
    from informative formulas, and AUC under the baseline link, where the free offset makes every
    weakly informative formula score the base-rate log loss within a few thousandths of a nat and
    the minimum is the flattest, worst-ranking one. ``calibrate`` (opt-in) then recalibrates the
    probability by Platt scaling on the chosen candidate's inner out-of-fold predictions
    (``fit_calibration``): a monotone map, so it cannot change the ranking, only log loss /
    Brier / ECE. Both steps use training rows only. It is OFF by default: under the identity
    link the fit already pins the scale of the total (P = total is trained on log loss), and on
    the synthetic rare-class and strong-signal tables the extra two parameters, estimated from
    inner-fold models that saw only two thirds of the rows, made log loss and ECE worse in every
    regime tried (up to +0.03 nats). It remains the way to put a baseline-link fit on a
    calibrated scale.

    ``anchor`` (default) makes the Step 4 v1 setting (``ANCHOR``: l2 = 1e-3, weight penalty 1,
    strict directions) the incumbent of the log-loss selection: another candidate wins only when
    its out-of-fold advantage exceeds ``anchor_z`` standard errors (``select_candidate``; 2 by
    default). On the synthetic rare-class tables every un-anchored inner-CV selection lost
    0.01-0.02 ROC-AUC against that fixed setting, which is the price of choosing among ~20 noisy
    candidates; anchoring removes it when the data do not clearly prefer another candidate.
    Ignored when the grid does not contain the anchor or selection is by AUC.

    ``exclude`` lists feature-key prefixes (``"physics."``, ``"chemistry.metabolite_"``) left out
    of the fit: the layer / feature-group ablations of ``build_methods``.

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
    baseline: bool = False
    inner_splits: int = 3
    class_weight: Literal["balanced"] | None = None
    evaluate_gate: Literal["fitted", "hard"] = "fitted"
    selection: Literal["auto", "auc", "log_loss"] = "auto"
    calibrate: bool = False
    exclude: tuple[str, ...] = ()
    anchor: bool = True
    anchor_z: float = 2.0
    kind: ClassVar[Kind] = "probability"

    def check_available(self) -> None:
        try:
            import scipy.optimize  # noqa: F401
        except ImportError as exc:
            raise ImportError("fitting the formula needs `pip install 'molcompat[fit]'`") from exc

    def _spec_for(self, train: FeatureTable) -> tuple[FormulaSpec, list[str]]:
        """The spec, without the features whose key starts with any ``exclude`` prefix (an
        ablation: the same CV with a layer or feature group switched off)."""
        if self.spec is not None:
            spec, unmatched = self.spec, []
        else:
            spec, unmatched = default_spec(train.names, self.gate)
        if self.exclude:
            kept = tuple(
                f
                for f in spec.features
                if not any(f"{f.layer}.{f.feature}".startswith(p) for p in self.exclude)
            )
            if not kept:
                raise ValueError(f"excluding {list(self.exclude)} leaves no feature to fit")
            spec = FormulaSpec(kept, spec.gate)
        return spec, unmatched

    @property
    def criterion(self) -> Literal["auc", "log_loss"]:
        """What the inner CV ranks candidates by (``selection`` with ``"auto"`` resolved)."""
        if self.selection == "auto":
            return "auc" if self.baseline else "log_loss"
        return self.selection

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

    def anchor_index(self, candidates: Sequence[FormulaCandidate]) -> int | None:
        if not self.anchor or self.criterion != "log_loss":
            return None
        return candidates.index(ANCHOR) if ANCHOR in candidates else None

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

        inner = (
            None
            if len(candidates) == 1
            else select_candidate(
                train,
                candidates,
                predict_fold,
                folds=self.inner_splits,
                seed=seed,
                criterion=self.criterion,
                anchor=self.anchor_index(candidates),
                anchor_z=self.anchor_z,
            )
        )
        chosen = candidates[inner.index if inner else 0]
        result = self._fit_one(spec, chosen, train)
        formula = result.formula
        calibration: dict[str, Any] | None = None
        if self.calibrate and inner is not None:
            oof = inner.oof[inner.index]
            if formula.baseline_log_odds is not None:
                # logit P = a + k*log(total): a Platt map on it is the same link with the offset
                # alpha + beta*a and the slope beta*k (``a`` is the final fit's).
                platt = fit_platt(oof, train.y)
                if platt is not None:
                    alpha, beta = platt
                    formula = formula.with_link(
                        alpha + beta * formula.baseline_log_odds, beta * formula.link_slope
                    )
            else:
                # identity link, P = total: calibrate on log(total) into the baseline-odds form
                # sigmoid(alpha + beta*log total), whatever link the shapes were trained under.
                platt = fit_calibration(np.log(np.clip(oof, 1e-9, 1.0)), train.y)
                if platt is not None:
                    formula = formula.with_link(*platt)
            if platt is not None:
                calibration = {"alpha": platt[0], "beta": platt[1], "n_rows": len(train)}
        if self.evaluate_gate == "hard":
            formula = formula.with_gate("hard")
        labels = [c.label() for c in candidates]
        info = {
            "l2": chosen.l2,
            "weight_penalty": chosen.weight_penalty,
            "directions": chosen.directions,
            "selection": inner.criterion if inner else "single candidate / too few rows to split",
            "anchored": bool(inner and inner.anchored),
            "inner_log_loss": dict(zip(labels, inner.log_losses, strict=True)) if inner else None,
            "inner_auc": dict(zip(labels, inner.aucs, strict=True)) if inner else None,
            "calibration": calibration,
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
#: Structural-fingerprint baselines (SMILES only; ``molcompat.benchmark.fingerprint``). Not in
#: ``DEFAULT_METHODS``: ``scripts/run_fingerprint_baselines.py`` runs them against the tracked
#: Step 4 / Step 5 predictions, and ``--methods`` can add them to a ``molcompat train`` run.
FINGERPRINT_METHODS = ("ecfp4-logreg", "tanimoto-nn")


def _fingerprint_method(class_name: str) -> Method:
    from molcompat.benchmark import fingerprint  # lazy: that module imports this one

    return getattr(fingerprint, class_name)()


def build_methods(
    names: Sequence[str] = DEFAULT_METHODS, formula: Mapping[str, Any] | None = None
) -> list[Method]:
    """Methods by name: ``prevalence``, ``qed``, ``cns_mpo4``, ``formula``, ``formula-hard``,
    ``formula-baseline`` (the Step 4 v2 link: fitted baseline odds), ``formula-no-physics`` and
    ``formula-no-metabolites`` (ablations: the same formula without that feature group),
    ``logreg``, ``gbm``, ``ecfp4-logreg`` and ``tanimoto-nn`` (ECFP4 fingerprint baselines),
    ``symbolic``. Missing optional dependencies fail here, early.

    ``formula`` holds ``FormulaMethod`` settings (grid, ``baseline``, ...) used by every formula
    variant (``formula-baseline`` always sets ``baseline=True``)."""
    options = dict(formula or {})
    factories: dict[str, Callable[[], Method]] = {
        "prevalence": PrevalenceMethod,
        "qed": lambda: ColumnBaseline("qed", "chemistry.qed"),
        "cns_mpo4": lambda: ColumnBaseline("cns_mpo4", "chemistry.cns_mpo4", scale=4.0),
        "formula": lambda: FormulaMethod(**options),
        "formula-hard": lambda: FormulaMethod(name="formula-hard", evaluate_gate="hard", **options),
        "formula-baseline": lambda: FormulaMethod(
            name="formula-baseline", **{**options, "baseline": True}
        ),
        "formula-no-physics": lambda: FormulaMethod(
            name="formula-no-physics", **{**options, "exclude": ("physics.",)}
        ),
        "formula-no-metabolites": lambda: FormulaMethod(
            name="formula-no-metabolites", **{**options, "exclude": ("chemistry.metabolite_",)}
        ),
        "logreg": LogisticMethod,
        "gbm": GBMMethod,
        "ecfp4-logreg": lambda: _fingerprint_method("Ecfp4LogisticMethod"),
        "tanimoto-nn": lambda: _fingerprint_method("TanimotoNNMethod"),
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
    "ANCHOR",
    "DEFAULT_L2_GRID",
    "DEFAULT_METHODS",
    "FINGERPRINT_METHODS",
    "LEGACY_L2_GRID",
    "ColumnBaseline",
    "Fitted",
    "FormulaCandidate",
    "FormulaMethod",
    "GBMMethod",
    "InnerSelection",
    "LogisticMethod",
    "Method",
    "PrevalenceMethod",
    "SymbolicMethod",
    "build_methods",
    "fit_calibration",
    "fit_platt",
    "inner_cv_oof",
    "select_by_inner_cv",
    "select_candidate",
]
