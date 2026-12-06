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
