import numpy as np
import pytest

from molcompat.formula import symbolic
from molcompat.formula.symbolic import SymbolicSearch, default_regressor_factory


class LinearFake:
    """Stands in for PySR: a least-squares line through the columns it is given."""

    def __init__(self):
        self.fitted_on = None

    def fit(self, X, y):
        self.fitted_on = (np.array(X), np.array(y))
        design = np.column_stack([X, np.ones(len(X))])
        self.coef = np.linalg.lstsq(design, y, rcond=None)[0]

    def predict(self, X):
        return np.column_stack([X, np.ones(len(X))]) @ self.coef

    @property
    def equation(self):
        return "x0 + 1"


def data(n=200, seed=0):
    rng = np.random.default_rng(seed)
    signal = rng.normal(size=n)
    y = (signal + rng.normal(0, 0.5, n) > 0).astype(float)
    cols = {
        "a.signal": signal,
        "a.noise": rng.normal(size=n),
        "b.const": np.full(n, 2.0),
        "b.empty": np.full(n, np.nan),
        "b.weak": signal * 0.2 + rng.normal(size=n),
    }
    return cols, y


def test_picks_the_most_label_correlated_features_and_skips_unusable_ones():
    cols, y = data()
    model = SymbolicSearch(LinearFake, max_features=2).fit(cols, y)
    assert model.features[0] == "a.signal" and len(model.features) == 2
    assert "b.const" not in model.features and "b.empty" not in model.features
    X, target = model.regressor.fitted_on
    assert X.shape == (200, 2) and np.array_equal(target, y)


def test_missing_values_are_filled_with_the_training_median_in_fit_and_predict():
    cols, y = data()
    cols["a.signal"] = cols["a.signal"].copy()
    cols["a.signal"][:10] = np.nan
    model = SymbolicSearch(LinearFake, max_features=1).fit(cols, y)
    median = float(np.nanmedian(cols["a.signal"]))
    assert model.fill == (pytest.approx(median),)
    assert np.isfinite(model.regressor.fitted_on[0]).all()
    out = model.predict({"a.signal": np.array([np.nan, median])})
    assert out[0] == pytest.approx(out[1])  # a gap behaves like the median
    assert model.predict({"other": np.array([1.0, 2.0])}).shape == (2,)  # absent column: filled


def test_the_equation_is_reported_and_the_search_is_deterministic():
    cols, y = data()
    a = SymbolicSearch(LinearFake).fit(cols, y)
    b = SymbolicSearch(LinearFake).fit(cols, y)
    assert a.equation == "x0 + 1" and a.features == b.features
    assert np.allclose(a.predict(cols), b.predict(cols))


def test_a_failing_equation_printer_does_not_lose_the_fit():
    class Broken(LinearFake):
        def sympy(self):
            raise RuntimeError("julia is sad")

    model = SymbolicSearch(Broken).fit(*data())
    assert model.equation == "<equation unavailable: RuntimeError>"


def test_no_usable_feature_is_an_error():
    with pytest.raises(ValueError, match="no usable feature"):
        SymbolicSearch(LinearFake).fit(
            {"a.c": np.ones(10), "a.n": np.full(10, np.nan)}, np.ones(10)
        )
    with pytest.raises(ValueError, match="max_features"):
        SymbolicSearch(LinearFake, max_features=0)


def test_a_regressor_returning_the_wrong_shape_is_caught():
    class Wrong(LinearFake):
        def predict(self, X):
            return np.zeros(len(X) + 1)

    model = SymbolicSearch(Wrong).fit(*data())
    with pytest.raises(ValueError, match="expected"):
        model.predict({"a.signal": np.zeros(5)})


def test_default_factory_needs_pysr_and_says_how_to_get_it(monkeypatch):
    monkeypatch.setattr(symbolic, "pysr_available", lambda: False)
    with pytest.raises(ImportError, match=r"molcompat\[symbolic\]"):
        default_regressor_factory(seed=3)()


def test_default_factory_passes_options_to_pysr(monkeypatch):
    seen = {}

    class FakePySR:
        def __init__(self, **kwargs):
            seen.update(kwargs)

    import sys
    import types

    module = types.ModuleType("pysr")
    module.PySRRegressor = FakePySR
    monkeypatch.setitem(sys.modules, "pysr", module)
    monkeypatch.setattr(symbolic, "pysr_available", lambda: True)
    default_regressor_factory(seed=7, niterations=5)()
    assert seen["random_state"] == 7 and seen["niterations"] == 5
    assert "+" in seen["binary_operators"]


def test_importing_the_hook_does_not_import_pysr():
    import subprocess
    import sys

    code = "import sys, molcompat.formula.symbolic; print('pysr' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"
