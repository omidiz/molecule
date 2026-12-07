"""Helpers for optional heavy dependencies (imported lazily so `import molcompat` stays light)."""

RDKIT_HINT = (
    "RDKit is required for this feature. Install it with `pip install 'molcompat[chem]'` "
    "(or `pip install rdkit`)."
)


def require_rdkit() -> None:
    """Raise a helpful ImportError if RDKit is not installed."""
    try:
        import rdkit  # noqa: F401
    except ImportError as exc:
        raise ImportError(RDKIT_HINT) from exc


SKLEARN_HINT = (
    "scikit-learn is required for the logistic-regression and gradient-boosting references. "
    "Install it with `pip install 'molcompat[ml]'` (or `pip install scikit-learn`)."
)


def require_sklearn() -> None:
    """Raise a helpful ImportError if scikit-learn is not installed."""
    try:
        import sklearn  # noqa: F401
    except ImportError as exc:
        raise ImportError(SKLEARN_HINT) from exc
