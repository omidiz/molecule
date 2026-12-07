"""Optional symbolic-regression hook (PySR): equation discovery, never a required dependency.

``SymbolicSearch`` picks the most label-correlated features, median-imputes them and hands them to
a regressor with the scikit-learn ``fit(X, y)`` / ``predict(X)`` interface. The default regressor
is ``pysr.PySRRegressor``, built lazily so that importing this module never needs PySR (or the
Julia runtime it drives). Pass ``factory`` to use any other regressor; that is also how the tests
run offline.

The discovered equation is a RANKING score, not a probability: calibrate it (the benchmark does,
with Platt scaling fitted on the training fold only).

STATUS: the interface is exercised in tests with a fake regressor. It has NOT been run against a
real PySR here (no Julia in the development environment), and the ``PySRRegressor`` keyword names
below are written from its documented API, not checked against an installed version.
"""

import importlib.util
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

INSTALL_HINT = (
    "symbolic regression needs PySR and a Julia runtime: pip install 'molcompat[symbolic]' "
    "(see https://github.com/MilesCranmer/PySR for the Julia setup)"
)

RegressorFactory = Callable[[], Any]


def pysr_available() -> bool:
    """Whether ``pysr`` is importable (it is not imported: Julia starts on import)."""
    return importlib.util.find_spec("pysr") is not None


def default_regressor_factory(seed: int = 0, **kwargs: Any) -> RegressorFactory:
    """A factory for ``pysr.PySRRegressor``; ``kwargs`` override the small conservative defaults
    (a short search over ``+ - * /`` and ``exp``/``tanh``). For a reproducible search also pass
    PySR's own determinism options (``deterministic=True`` and its serial-parallelism setting)."""
    options: dict[str, Any] = {
        "niterations": 40,
        "binary_operators": ["+", "-", "*", "/"],
        "unary_operators": ["exp", "tanh"],
        "random_state": seed,
        **kwargs,
    }

    def factory() -> Any:
        if not pysr_available():
            raise ImportError(INSTALL_HINT)
        from pysr import PySRRegressor  # type: ignore[import-not-found]  # optional dependency

        return PySRRegressor(**options)

    return factory


@dataclass
class SymbolicModel:
    """A fitted search: which features it reads, how gaps are filled, the equation."""

    features: tuple[str, ...]
    fill: tuple[float, ...]
    regressor: Any
    equation: str | None

    def predict(self, columns: Mapping[str, Any]) -> np.ndarray:
        """Equation outputs (higher = more compatible is NOT guaranteed: calibrate it)."""
        n = len(next(iter(columns.values())))
        X = np.empty((n, len(self.features)))
        for j, (name, fill) in enumerate(zip(self.features, self.fill, strict=True)):
            col = np.asarray(columns[name], dtype=float) if name in columns else np.full(n, np.nan)
            X[:, j] = np.where(np.isfinite(col), col, fill)
        out = np.asarray(self.regressor.predict(X), dtype=float).reshape(-1)
        if out.shape != (n,):
            raise ValueError(f"the regressor returned {out.shape}, expected ({n},)")
        return out


def _describe(regressor: Any) -> str | None:
    try:
        if hasattr(regressor, "sympy"):
            return str(regressor.sympy())
        equation = getattr(regressor, "equation", None)
        return None if equation is None else str(equation)
    except Exception as exc:  # the equation is a report extra; a failure here must not lose the fit
        return f"<equation unavailable: {type(exc).__name__}>"


class SymbolicSearch:
    """Equation discovery over the ``max_features`` features most correlated with the label."""

    def __init__(
        self,
        factory: RegressorFactory | None = None,
        *,
        max_features: int = 8,
        seed: int = 0,
    ):
        if max_features < 1:
            raise ValueError("max_features must be >= 1")
        self.factory = factory or default_regressor_factory(seed)
        self.max_features = max_features

    def fit(self, columns: Mapping[str, Any], y: Sequence[float]) -> SymbolicModel:
        target = np.asarray(y, dtype=float)
        scored: list[tuple[float, str, float]] = []
        for name, values in columns.items():
            col = np.asarray(values, dtype=float)
            finite = np.isfinite(col)
            if finite.sum() < 3 or np.ptp(col[finite]) == 0:
                continue  # nothing to learn from an (almost) empty or constant column
            fill = float(np.median(col[finite]))
            filled = np.where(finite, col, fill)
            corr = np.corrcoef(filled, target)[0, 1]
            if math.isfinite(corr):
                scored.append((-abs(corr), name, fill))
        if not scored:
            raise ValueError("no usable feature for the symbolic search")
        scored.sort()  # strongest first; ties by name, so the choice is deterministic
        chosen = scored[: self.max_features]
        features = tuple(name for _, name, _ in chosen)
        fill = tuple(f for _, _, f in chosen)
        X = np.column_stack(
            [
                np.where(
                    np.isfinite(np.asarray(columns[name], dtype=float)),
                    np.asarray(columns[name], dtype=float),
                    f,
                )
                for name, f in zip(features, fill, strict=True)
            ]
        )
        regressor = self.factory()
        regressor.fit(X, target)
        return SymbolicModel(features, fill, regressor, _describe(regressor))
