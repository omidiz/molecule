"""Fit a ``CompatibilityFormula`` to labelled data: desirability parameters, weights, gate.

Model (see ``molcompat.formula.model``): ``total = D * exp(-gamma * n_vetoes)`` with ``D`` the
weighted geometric mean of per-feature desirabilities, grouped by layer. The total is read as the
probability that a candidate is compatible (label 1) and fitted by minimizing the log loss::

    loss = mean_n w_n * BCE(y_n, total_n)  +  l2 * penalty

with exact analytic gradients and SciPy's L-BFGS-B. Everything is learned in STANDARDIZED feature
units (robust centre and scale from the training rows) and converted back to the feature's own
units, so the returned formula is readable and scores raw features.

The penalty shrinks the model towards "feature does nothing": it punishes steep sigmoid slopes
and narrow Gaussians (sharp desirabilities), uneven weights (the prior is equal weights), a
large gate penalty and, very lightly, far-off centres. ``l2`` is a hyper-parameter; the benchmark
chooses it by an inner scaffold cross-validation, never on the test fold.

Missing values (NaN) are skipped per row exactly as at scoring time, so layers that exist only
for some rows (e.g. Physics features that are cached for part of a dataset) are handled; a
feature that is constant in the training rows is dropped and reported. The objective is not
convex (one deterministic, data-driven initialization is used), so the optimum is local.

Needs SciPy (``pip install 'molcompat[fit]'``), imported when a fit runs.
"""

import math
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from molcompat.formula.desirability import Desirability, Gaussian, Sigmoid
from molcompat.formula.gate import VetoGate
from molcompat.formula.model import CompatibilityFormula, FeatureTerm, LayerTerm
from molcompat.formula.spec import FeatureSpec, FormulaSpec

#: Bounds (log-slope, log-width, free slope) that keep the optimization away from degenerate
#: extremes in standardized units; the optimum is not expected to sit on them.
LOG_SLOPE_BOUNDS = (-5.0, 5.0)
LOG_WIDTH_BOUNDS = (-4.0, 3.0)
FREE_SLOPE_BOUNDS = (-60.0, 60.0)
CENTER_BOUNDS = (-15.0, 15.0)
WEIGHT_LOGIT_BOUNDS = (-8.0, 8.0)
GATE_LOG_PENALTY_BOUNDS = (-10.0, 4.0)
CENTER_RIDGE = 0.01  # relative strength of the (very light) penalty on centres / midpoints
_EPS = 1e-12


@dataclass(frozen=True)
class FitReport:
    """What a fit did (also stored in the formula's ``meta['fit']``)."""

    n_samples: int
    n_positive: int
    n_negative: int
    n_rows_without_features: int  # rows with no usable feature at all: excluded from the fit
    loss: float  # final objective, including the penalty
    log_loss: float  # the data term alone (class-weighted)
    iterations: int
    converged: bool
    message: str
    l2: float
    class_weight: str | None
    gate: str  # "off" or "soft" as fitted
    gate_penalty: float
    n_vetoed_rows: int
    dropped_features: dict[str, str] = field(default_factory=dict)  # key -> reason

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class FitResult:
    formula: CompatibilityFormula
    report: FitReport


@dataclass
class _Term:
    spec: FeatureSpec
    layer: int  # index into the problem's layer list
    raw: np.ndarray  # raw feature values for the kept rows (NaN = missing)
    usable: np.ndarray  # bool mask of finite values
    center: float = 0.0
    scale: float = 1.0
    z: np.ndarray = field(default_factory=lambda: np.empty(0))  # standardized, 0 where missing
    start: int = -1  # index of this term's first desirability parameter in theta (-1: fixed)


def _robust_center_scale(values: np.ndarray) -> tuple[float, float]:
    center = float(np.median(values))
    q1, q3 = np.percentile(values, [25, 75])
    scale = float((q3 - q1) / 1.349)
    if not scale > 0:
        scale = float(np.std(values))
    return center, scale


class _Problem:
    """Standardized data + parameter layout, with the loss and its exact gradient.

    ``theta`` = [desirability parameters of the fitted terms (2 each)] + [one weight logit per
    term] + [one weight logit per layer] + [gate log-penalty if gate == "soft"].
    """

    def __init__(
        self,
        spec: FormulaSpec,
        columns: Mapping[str, Any],
        y: np.ndarray,
        n_vetoes: np.ndarray,
        *,
        l2: float,
        class_weight: str | None,
        gate: str,
    ) -> None:
        self.l2 = l2
        self.gate = gate
        self.dropped: dict[str, str] = {}

        n_all = len(y)
        raw: dict[str, np.ndarray] = {}
        for feature in spec.features:
            column = columns.get(feature.key)
            if column is None:
                self.dropped[feature.key] = "no such column"
                continue
            values = np.asarray(column, dtype=float)
            if values.shape != (n_all,):
                raise ValueError(f"column {feature.key!r} has shape {values.shape}, need {n_all}")
            raw[feature.key] = values

        # rows that have at least one usable feature (for a feature that will be kept)
        kept_specs = [f for f in spec.features if f.key in raw]
        any_usable = np.zeros(n_all, dtype=bool)
        for feature in kept_specs:
            any_usable |= np.isfinite(raw[feature.key])
        self.rows = np.flatnonzero(any_usable)
        self.n_rows_without_features = int(n_all - len(self.rows))
        if len(self.rows) == 0:
            raise ValueError("no row has a usable feature")
        self.y = y[self.rows]
        self.n_vetoes = n_vetoes[self.rows]
        if self.y.min() == self.y.max():
            raise ValueError("fitting needs both classes among the rows with usable features")

        layer_names: list[str] = []
        self.terms: list[_Term] = []
        for feature in kept_specs:
            values = raw[feature.key][self.rows]
            usable = np.isfinite(values)
            if not usable.any():
                self.dropped[feature.key] = "no finite values in the training rows"
                continue
            if feature.fixed is None:
                center, scale = _robust_center_scale(values[usable])
                if not scale > 0:
                    self.dropped[feature.key] = "constant in the training rows"
                    continue
            else:
                center, scale = 0.0, 1.0
            if feature.layer not in layer_names:
                layer_names.append(feature.layer)
            term = _Term(feature, layer_names.index(feature.layer), values, usable, center, scale)
            term.z = np.where(usable, (np.where(usable, values, 0.0) - center) / scale, 0.0)
            self.terms.append(term)
        if not self.terms:
            raise ValueError(f"no feature could be fitted; dropped: {self.dropped}")
        self.layer_names = layer_names

        self.n = len(self.rows)
        self.K = len(self.terms)
        self.L = len(layer_names)
        self.M = np.column_stack([t.usable for t in self.terms])  # (n, K)
        self.B = np.zeros((self.K, self.L))
        for k, term in enumerate(self.terms):
            self.B[k, term.layer] = 1.0

        cursor = 0
        for term in self.terms:
            if term.spec.fixed is None:
                term.start = cursor
                cursor += 2
        self.n_desirability = cursor
        self.nu_at = cursor
        self.omega_at = cursor + self.K
        self.kappa_at = self.omega_at + self.L if gate == "soft" else -1
        self.size = self.omega_at + self.L + (1 if gate == "soft" else 0)

        n_pos = float(self.y.sum())
        n_neg = float(self.n - n_pos)
        if class_weight == "balanced":
            self.w = np.where(self.y == 1, self.n / (2 * n_pos), self.n / (2 * n_neg))
        elif class_weight is None:
            self.w = np.ones(self.n)
        else:
            raise ValueError("class_weight must be None or 'balanced'")

    # --- parameters ------------------------------------------------------------------------

    def _slope(self, term: _Term, p1: float) -> float:
        direction = term.spec.direction
        return math.exp(p1) if direction == "up" else -math.exp(p1) if direction == "down" else p1

    def initial_theta(self) -> np.ndarray:
        theta = np.zeros(self.size)
        positive = self.y == 1
        for term in self.terms:
            if term.start < 0:
                continue
            z = term.z
            usable = term.usable
            if term.spec.shape == "sigmoid":
                direction = term.spec.direction
                if direction == "free":  # start in the direction the feature correlates with y
                    corr = np.corrcoef(z[usable], self.y[usable])[0, 1] if usable.sum() > 2 else 0.0
                    sign = -1.0 if corr < 0 else 1.0
                    theta[term.start] = sign
                    midpoint = -sign
                else:
                    theta[term.start] = 0.0  # |slope| = 1 in standardized units
                    midpoint = -1.0 if direction == "up" else 1.0
                theta[term.start + 1] = midpoint
            else:
                ok = usable & positive
                values = z[ok] if ok.any() else z[usable]
                theta[term.start] = float(values.mean())
                width = float(np.clip(1.5 * values.std(), 0.5, 3.0)) if len(values) > 1 else 1.0
                theta[term.start + 1] = math.log(width)
        if self.gate == "soft":
            theta[self.kappa_at] = math.log(0.5)
        return theta

    def bounds(self) -> list[tuple[float | None, float | None]]:
        bounds: list[tuple[float | None, float | None]] = [(None, None)] * self.size
        for term in self.terms:
            if term.start < 0:
                continue
            if term.spec.shape == "sigmoid":
                free = term.spec.direction == "free"
                bounds[term.start] = FREE_SLOPE_BOUNDS if free else LOG_SLOPE_BOUNDS
                bounds[term.start + 1] = CENTER_BOUNDS
            else:
                bounds[term.start] = CENTER_BOUNDS
                bounds[term.start + 1] = LOG_WIDTH_BOUNDS
        for i in range(self.nu_at, self.omega_at + self.L):
            bounds[i] = WEIGHT_LOGIT_BOUNDS
        if self.gate == "soft":
            bounds[self.kappa_at] = GATE_LOG_PENALTY_BOUNDS
        return bounds

    # --- objective -------------------------------------------------------------------------

    def loss_and_grad(self, theta: np.ndarray, l2: float | None = None) -> tuple[float, np.ndarray]:
        """``(loss, gradient)``; ``l2`` overrides the penalty strength (0 gives the data term)."""
        from scipy.special import expit

        l2 = self.l2 if l2 is None else l2
        n, K, L = self.n, self.K, self.L
        G = np.zeros((n, K))
        # d g / d (the two parameters of each fitted term), per row
        dg1 = np.zeros((n, K))
        dg2 = np.zeros((n, K))
        penalty = 0.0
        grad_pen = np.zeros(self.size)
        for k, term in enumerate(self.terms):
            if term.start < 0:
                fixed = term.spec.fixed
                assert fixed is not None
                G[:, k] = np.where(term.usable, fixed.log(np.where(term.usable, term.raw, 0.0)), 0)
                continue
            p1, p2 = theta[term.start], theta[term.start + 1]
            z, ok = term.z, term.usable
            if term.spec.shape == "sigmoid":
                a = self._slope(term, p1)
                u = a * (z - p2)
                g = -np.logaddexp(0.0, -u)
                s = expit(-u)  # d g / d u
                dadp = 1.0 if term.spec.direction == "free" else a
                dg1[:, k] = np.where(ok, s * (z - p2) * dadp, 0.0)
                dg2[:, k] = np.where(ok, -s * a, 0.0)
                penalty += a * a + CENTER_RIDGE * p2 * p2
                grad_pen[term.start] += 2.0 * a * dadp
                grad_pen[term.start + 1] += 2.0 * CENTER_RIDGE * p2
            else:
                sd = math.exp(p2)
                u = (z - p1) / sd
                g = -0.5 * u * u
                dg1[:, k] = np.where(ok, u / sd, 0.0)
                dg2[:, k] = np.where(ok, u * u, 0.0)
                penalty += math.exp(-2.0 * p2) + CENTER_RIDGE * p1 * p1
                grad_pen[term.start] += 2.0 * CENTER_RIDGE * p1
                grad_pen[term.start + 1] += -2.0 * math.exp(-2.0 * p2)
            G[:, k] = np.where(ok, g, 0.0)

        nu = theta[self.nu_at : self.nu_at + K]
        omega = theta[self.omega_at : self.omega_at + L]
        V = np.exp(nu)
        W = np.exp(omega)
        penalty += float(nu @ nu + omega @ omega)
        grad_pen[self.nu_at : self.nu_at + K] += 2.0 * nu
        grad_pen[self.omega_at : self.omega_at + L] += 2.0 * omega

        MV = self.M * V  # (n, K)
        S = MV @ self.B  # (n, L): summed feature weights present per layer
        T = (MV * G) @ self.B
        present = S > 0
        S_safe = np.where(present, S, 1.0)
        layer_log = T / S_safe  # (n, L)
        Wmat = present * W
        R = Wmat.sum(axis=1)  # every kept row has >= 1 usable feature, hence R > 0
        log_d = (Wmat * layer_log).sum(axis=1) / R

        if self.gate == "soft":
            gamma = math.exp(theta[self.kappa_at])
            u_total = log_d - gamma * self.n_vetoes
            penalty += gamma * gamma
            grad_pen[self.kappa_at] += 2.0 * gamma * gamma
        else:
            gamma = 0.0
            u_total = log_d
        u_total = np.minimum(u_total, -_EPS)  # keeps p = exp(u) < 1 so log(1 - p) is finite
        p = np.exp(u_total)
        y, w = self.y, self.w
        log_one_minus_p = np.log(-np.expm1(u_total))
        data_loss = float(np.sum(w * (-y * u_total - (1 - y) * log_one_minus_p)) / n)
        d_u = w * (-y + (1 - y) * p / -np.expm1(u_total)) / n  # d loss / d u_total

        grad = l2 * grad_pen
        if self.gate == "soft":
            grad[self.kappa_at] += float(np.sum(d_u * -self.n_vetoes) * gamma)

        C = Wmat / R[:, None]  # d log_d / d layer_log
        grad[self.omega_at : self.omega_at + L] += (
            d_u[:, None] * C * (layer_log - log_d[:, None])
        ).sum(0)

        layer_of = np.array([t.layer for t in self.terms])
        coef = d_u[:, None] * C[:, layer_of] * MV / S_safe[:, layer_of]  # d loss / d G, (n, K)
        grad[self.nu_at : self.nu_at + K] += (coef * (G - layer_log[:, layer_of])).sum(0)
        for k, term in enumerate(self.terms):
            if term.start >= 0:
                grad[term.start] += float(coef[:, k] @ dg1[:, k])
                grad[term.start + 1] += float(coef[:, k] @ dg2[:, k])
        return data_loss + l2 * penalty, grad

    # --- result ----------------------------------------------------------------------------

    def desirability(self, term: _Term, theta: np.ndarray) -> Desirability:
        if term.spec.fixed is not None:
            return term.spec.fixed
        p1, p2 = theta[term.start], theta[term.start + 1]
        if term.spec.shape == "sigmoid":
            slope = self._slope(term, p1) / term.scale
            if abs(slope) < 1e-12:
                slope = math.copysign(1e-12, slope if slope else 1.0)
            return Sigmoid(float(term.center + p2 * term.scale), float(slope))
        return Gaussian(float(term.center + p1 * term.scale), float(math.exp(p2) * term.scale))

    def formula(self, theta: np.ndarray, report_meta: dict[str, Any]) -> CompatibilityFormula:
        nu = theta[self.nu_at : self.nu_at + self.K]
        omega = theta[self.omega_at : self.omega_at + self.L]
        layers = []
        for j, name in enumerate(self.layer_names):
            terms = tuple(
                FeatureTerm(t.spec.feature, self.desirability(t, theta), float(math.exp(nu[k])))
                for k, t in enumerate(self.terms)
                if t.layer == j
            )
            layers.append(LayerTerm(name, terms, float(math.exp(omega[j]))))
        if self.gate == "soft" and float(np.sum(self.n_vetoes > 0)) > 0:
            gate = VetoGate("soft", float(math.exp(theta[self.kappa_at])))
        else:
            gate = VetoGate("off")
        return CompatibilityFormula(tuple(layers), gate, {"fit": report_meta})


class FormulaFitter:
    """Learns a ``CompatibilityFormula`` for a ``FormulaSpec`` (see the module docstring).

    Args:
        spec: which features, which shapes; ``spec.gate == "soft"`` also learns the veto penalty
            (it is dropped to ``"off"`` in the result if the training rows have no vetoes).
        l2: strength of the shrinkage penalty (``0`` = none).
        class_weight: ``None`` (probabilities follow the data) or ``"balanced"`` (classes weigh
            the same, which distorts calibration but can help ranking a rare class).
        max_iter: L-BFGS-B iteration limit.
    """

    def __init__(
        self,
        spec: FormulaSpec,
        *,
        l2: float = 0.01,
        class_weight: str | None = None,
        max_iter: int = 500,
    ) -> None:
        if not math.isfinite(l2) or l2 < 0:
            raise ValueError(f"l2 must be finite and >= 0, got {l2!r}")
        if max_iter < 1:
            raise ValueError("max_iter must be >= 1")
        if class_weight not in (None, "balanced"):
            raise ValueError("class_weight must be None or 'balanced'")
        self.spec = spec
        self.l2 = l2
        self.class_weight = class_weight
        self.max_iter = max_iter

    def problem(
        self, columns: Mapping[str, Any], y: Sequence[float], n_vetoes: Sequence[float] | None
    ) -> _Problem:
        labels = np.asarray(y, dtype=float)
        if labels.ndim != 1 or not np.isin(labels, (0.0, 1.0)).all():
            raise ValueError("y must be a 1-D array of 0/1 labels (1 = compatible)")
        if n_vetoes is None:
            counts = np.zeros(len(labels))
        else:
            counts = np.asarray(n_vetoes, dtype=float)
            if counts.shape != labels.shape or (counts < 0).any():
                raise ValueError("n_vetoes must be non-negative, one per row")
        return _Problem(
            self.spec,
            columns,
            labels,
            counts,
            l2=self.l2,
            class_weight=self.class_weight,
            gate=self.spec.gate,
        )

    def fit(
        self,
        columns: Mapping[str, Any],
        y: Sequence[float],
        n_vetoes: Sequence[float] | None = None,
    ) -> FitResult:
        """Fit on ``columns`` (flat ``"<layer>.<feature>"`` -> 1-D array, NaN = missing),
        labels ``y`` (1 = compatible) and the number of vetoing layers per row."""
        try:
            from scipy.optimize import minimize
        except ImportError as exc:
            raise ImportError(
                "fitting a formula needs SciPy: `pip install 'molcompat[fit]'` "
                "(it is preinstalled on Kaggle)"
            ) from exc

        problem = self.problem(columns, y, n_vetoes)
        result = minimize(
            problem.loss_and_grad,
            problem.initial_theta(),
            jac=True,
            method="L-BFGS-B",
            bounds=problem.bounds(),
            options={"maxiter": self.max_iter},
        )
        theta = np.asarray(result.x, dtype=float)
        data_loss, _ = problem.loss_and_grad(theta, l2=0.0)

        formula_gate = (
            "soft" if self.spec.gate == "soft" and (problem.n_vetoes > 0).any() else "off"
        )
        report = FitReport(
            n_samples=problem.n,
            n_positive=int(problem.y.sum()),
            n_negative=int(problem.n - problem.y.sum()),
            n_rows_without_features=problem.n_rows_without_features,
            loss=float(result.fun),
            log_loss=float(data_loss),
            iterations=int(result.nit),
            converged=bool(result.success),
            message=str(result.message),
            l2=self.l2,
            class_weight=self.class_weight,
            gate=formula_gate,
            gate_penalty=float(math.exp(theta[problem.kappa_at]))
            if formula_gate == "soft"
            else 0.0,
            n_vetoed_rows=int((problem.n_vetoes > 0).sum()),
            dropped_features=dict(problem.dropped),
        )
        return FitResult(problem.formula(theta, report.to_dict()), report)
