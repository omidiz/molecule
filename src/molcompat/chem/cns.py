"""CNS multiparameter optimization (MPO) desirability functions. Pure Python, no RDKit.

Wager et al., ACS Chem. Neurosci. 2010, 1, 435-449 ("Moving beyond rules: the development of a
central nervous system multiparameter optimization (CNS MPO) approach"). Each property maps to
a desirability in [0, 1] via a piecewise-linear function; the CNS MPO score is their sum.

The published score has six terms. ClogD and the pKa of the most basic center need dedicated
predictors that RDKit does not provide, so they are optional here: with only the four
RDKit-computable terms (ClogP, MW, TPSA, HBD) the sum lies in [0, 4] and is NOT the published
0-6 score. Pass ``logd`` and ``pka`` (from your own predictors) to get all six.
"""


def _falling(x: float, full: float, zero: float) -> float:
    """1 at or below ``full``, 0 at or above ``zero``, linear in between."""
    if x <= full:
        return 1.0
    if x >= zero:
        return 0.0
    return (zero - x) / (zero - full)


def _hump(x: float, zero_lo: float, full_lo: float, full_hi: float, zero_hi: float) -> float:
    """0 outside (zero_lo, zero_hi), 1 on [full_lo, full_hi], linear ramps in between."""
    if x <= zero_lo or x >= zero_hi:
        return 0.0
    if x < full_lo:
        return (x - zero_lo) / (full_lo - zero_lo)
    if x > full_hi:
        return (zero_hi - x) / (zero_hi - full_hi)
    return 1.0


def cns_mpo_terms(
    *,
    clogp: float,
    mw: float,
    tpsa: float,
    hbd: float,
    logd: float | None = None,
    pka: float | None = None,
) -> dict[str, float]:
    """Per-property desirabilities (each in [0, 1]); ``logd``/``pka`` terms only if given."""
    terms = {
        "clogp": _falling(clogp, 3.0, 5.0),
        "mw": _falling(mw, 360.0, 500.0),
        "tpsa": _hump(tpsa, 20.0, 40.0, 90.0, 120.0),
        "hbd": _falling(hbd, 0.5, 3.5),
    }
    if logd is not None:
        terms["logd"] = _falling(logd, 2.0, 4.0)
    if pka is not None:
        terms["pka"] = _falling(pka, 8.0, 10.0)
    return terms


def cns_mpo(
    *,
    clogp: float,
    mw: float,
    tpsa: float,
    hbd: float,
    logd: float | None = None,
    pka: float | None = None,
) -> float:
    """Sum of the desirabilities; maximum equals the number of terms (4 without logd/pka)."""
    terms = cns_mpo_terms(clogp=clogp, mw=mw, tpsa=tpsa, hbd=hbd, logd=logd, pka=pka)
    return sum(terms.values())
