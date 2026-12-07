"""The unified compatibility formula: desirabilities, layer aggregation, veto gate, fitting.

Scoring (``CompatibilityFormula``) needs only NumPy. Fitting (``FormulaFitter``) needs SciPy
(``pip install 'molcompat[fit]'``), which is imported only when ``fit`` is called.
"""

from molcompat.formula.desirability import Desirability, Gaussian, Sigmoid, desirability_from_dict
from molcompat.formula.fit import FitReport, FitResult, FormulaFitter
from molcompat.formula.gate import VetoGate
from molcompat.formula.model import (
    CompatibilityFormula,
    Explanation,
    FeatureTerm,
    LayerTerm,
    TermExplanation,
    formula_from_terms,
)
from molcompat.formula.spec import DEFAULT_SHAPES, FeatureSpec, FormulaSpec, default_spec

__all__ = [
    "DEFAULT_SHAPES",
    "CompatibilityFormula",
    "Desirability",
    "Explanation",
    "FeatureSpec",
    "FeatureTerm",
    "FitReport",
    "FitResult",
    "FormulaFitter",
    "FormulaSpec",
    "Gaussian",
    "LayerTerm",
    "Sigmoid",
    "TermExplanation",
    "VetoGate",
    "default_spec",
    "desirability_from_dict",
    "formula_from_terms",
]
