"""Benchmarking the compatibility formula against baselines under scaffold cross-validation.

``metrics`` (ROC/PR-AUC, calibration, scaffold-cluster bootstrap) needs only NumPy. ``tasks``,
``table`` and ``cv`` build and evaluate feature tables; the learned methods need SciPy and
scikit-learn extras (``molcompat[fit]``, ``molcompat[ml]``), imported only when they are used.
"""
