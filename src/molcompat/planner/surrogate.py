"""Uncertainty-aware surrogates: cheap features -> the expensive layer scores.

`BootstrapEnsemble` trains many copies of a base learner on bootstrap resamples and reports, for
every candidate and every objective, the ensemble MEAN and a standard deviation made of two parts:

* the spread between the ensemble members (large where the data do not pin the answer down, e.g.
  far from every training molecule), and
* the out-of-bag RMSE (each training row predicted only by the members that did not see it): an
  honest, constant noise floor that also covers what the base learner cannot represent at all.
  Without it a linear model that fits a nonlinear score badly would still look confident.

The two parts are combined in quadrature. Still, this is a heuristic uncertainty, not a
calibrated predictive interval; the planner measures its real coverage on each new batch.

Base learners: `RidgeLearner` (NumPy only, the default) and `TreeLearner` (randomized trees from
scikit-learn, for nonlinear scores; imported lazily). Both fit all objectives at once.
"""

from collections.abc import Callable
from typing import Protocol

import numpy as np
from numpy.typing import ArrayLike

from molcompat._optional import require_sklearn


class Preprocessor:
    """Median imputation, standardization and removal of constant / all-missing columns, all
    learned from the rows given to `fit` (so NaN features and units never reach a learner)."""

    def fit(self, X: ArrayLike) -> "Preprocessor":
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[0] == 0:
            raise ValueError(f"features must be a non-empty 2-D array, got shape {X.shape}")
        if np.isinf(X).any():
            raise ValueError("features must not contain inf (NaN means missing)")
        observed = ~np.isnan(X)
        self.n_columns_ = X.shape[1]
        self.median_ = np.zeros(X.shape[1])
        self.scale_ = np.ones(X.shape[1])
        keep = np.zeros(X.shape[1], dtype=bool)
        for j in range(X.shape[1]):
            column = X[observed[:, j], j]
            if len(column) == 0:
                continue
            self.median_[j] = np.median(column)
            filled = np.where(observed[:, j], X[:, j], self.median_[j])
            spread = filled.std()
            if spread > 0:
                self.scale_[j] = spread
                keep[j] = True
        self.keep_ = keep
        return self

    @property
    def n_features_(self) -> int:
        return int(self.keep_.sum())

    def transform(self, X: ArrayLike) -> np.ndarray:
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[1] != self.n_columns_:
            raise ValueError(f"expected {self.n_columns_} feature columns, got shape {X.shape}")
        filled = np.where(np.isnan(X), self.median_, X)
        return ((filled - self.median_) / self.scale_)[:, self.keep_]

    def fit_transform(self, X: ArrayLike) -> np.ndarray:
        return self.fit(X).transform(X)


class Learner(Protocol):
    def fit(self, X: np.ndarray, Y: np.ndarray) -> "Learner": ...

    def predict(self, X: np.ndarray) -> np.ndarray: ...


class RidgeLearner:
    """Multi-output ridge regression with an intercept (closed form, NumPy only)."""

    def __init__(self, alpha: float = 1.0) -> None:
        if not alpha >= 0:
            raise ValueError("alpha must be >= 0")
        self.alpha = alpha

    def fit(self, X: np.ndarray, Y: np.ndarray) -> "RidgeLearner":
        self.x_mean_ = X.mean(axis=0)
        self.y_mean_ = Y.mean(axis=0)
        centered = X - self.x_mean_
        gram = centered.T @ centered + self.alpha * np.eye(X.shape[1])
        self.coef_ = np.linalg.lstsq(gram, centered.T @ (Y - self.y_mean_), rcond=None)[0]
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        return (X - self.x_mean_) @ self.coef_ + self.y_mean_


class TreeLearner:
    """One randomized regression tree (scikit-learn ``ExtraTreeRegressor``, all objectives at
    once). Bagged many times by `BootstrapEnsemble` it is a random-forest-style surrogate."""

    def __init__(self, seed: int, min_samples_leaf: int = 1) -> None:
        require_sklearn()
        self.seed = seed
        self.min_samples_leaf = min_samples_leaf

    def fit(self, X: np.ndarray, Y: np.ndarray) -> "TreeLearner":
        from sklearn.tree import ExtraTreeRegressor

        self.tree_ = ExtraTreeRegressor(
            min_samples_leaf=self.min_samples_leaf, random_state=self.seed
        ).fit(X, Y)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        return np.asarray(self.tree_.predict(X)).reshape(len(X), -1)


LearnerFactory = Callable[[int], Learner]  # seed -> an unfitted learner


def learner_factory(kind: str) -> LearnerFactory:
    if kind == "ridge":
        return lambda seed: RidgeLearner()
    if kind == "trees":
        return lambda seed: TreeLearner(seed)
    raise ValueError(f"unknown surrogate {kind!r}; choose 'ridge' or 'trees'")


class BootstrapEnsemble:
    """Bagged ``make_learner`` models with mean / uncertainty predictions (see the module doc).

    Args:
        make_learner: ``seed -> learner`` (see `learner_factory`).
        n_models: ensemble size (>= 2; the spread needs at least two members).
    """

    def __init__(self, make_learner: LearnerFactory, n_models: int = 16) -> None:
        if n_models < 2:
            raise ValueError("n_models must be >= 2")
        self.make_learner = make_learner
        self.n_models = n_models

    def fit(self, X: ArrayLike, Y: ArrayLike, rng: np.random.Generator) -> "BootstrapEnsemble":
        """Train on ``X`` (n, d; NaN = missing) and ``Y`` (n, E; finite)."""
        Y = np.asarray(Y, dtype=float)
        if Y.ndim == 1:
            Y = Y[:, None]
        if not np.isfinite(Y).all():
            raise ValueError("training objectives must be finite")
        n = len(Y)
        if n < 2:
            raise ValueError("at least 2 training rows are needed")
        self.pre_ = Preprocessor().fit(X)
        Xp = self.pre_.transform(X)
        if len(Xp) != n:
            raise ValueError("X and Y need the same number of rows")
        self.models_: list[Learner] = []
        oob_sum = np.zeros_like(Y)
        oob_count = np.zeros(n)
        seeds = rng.integers(0, 2**31 - 1, size=self.n_models)
        for seed in seeds:
            rows = rng.integers(0, n, size=n)
            model = self.make_learner(int(seed)).fit(Xp[rows], Y[rows])
            self.models_.append(model)
            out = np.setdiff1d(np.arange(n), rows)
            if len(out):
                oob_sum[out] += model.predict(Xp[out])
                oob_count[out] += 1
        seen = oob_count > 0
        if seen.any():
            residual = Y[seen] - oob_sum[seen] / oob_count[seen, None]
            self.noise_ = np.sqrt((residual**2).mean(axis=0))
        else:  # every row was in every resample: no honest residual, fall back to the spread of Y
            self.noise_ = Y.std(axis=0)
        self.n_train_ = n
        return self

    def predict(self, X: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        """``(mean, std)``, each ``(n, E)``."""
        Xp = self.pre_.transform(X)
        draws = np.stack([m.predict(Xp) for m in self.models_])  # (n_models, n, E)
        spread = draws.std(axis=0)
        return draws.mean(axis=0), np.hypot(spread, self.noise_)


def make_surrogate(kind: str = "ridge", n_models: int = 16) -> BootstrapEnsemble:
    return BootstrapEnsemble(learner_factory(kind), n_models)
