import pytest

from molcompat.chem.cns import cns_mpo, cns_mpo_terms


@pytest.mark.parametrize(
    "prop, value, expected",
    [  # Wager et al. 2010 desirability functions
        ("clogp", 3, 1.0), ("clogp", 4, 0.5), ("clogp", 5, 0.0), ("clogp", 8, 0.0),
        ("mw", 360, 1.0), ("mw", 430, 0.5), ("mw", 500, 0.0),
        ("tpsa", 20, 0.0), ("tpsa", 30, 0.5), ("tpsa", 40, 1.0), ("tpsa", 65, 1.0),
        ("tpsa", 90, 1.0), ("tpsa", 105, 0.5), ("tpsa", 120, 0.0), ("tpsa", 0, 0.0),
        ("hbd", 0, 1.0), ("hbd", 0.5, 1.0), ("hbd", 2, 0.5), ("hbd", 3.5, 0.0), ("hbd", 6, 0.0),
    ],
)  # fmt: skip
def test_four_term_desirabilities(prop, value, expected):
    ideal = dict(clogp=1.0, mw=300.0, tpsa=60.0, hbd=0)
    terms = cns_mpo_terms(**{**ideal, prop: value})
    assert terms[prop] == pytest.approx(expected)
    assert set(terms) == {"clogp", "mw", "tpsa", "hbd"}


@pytest.mark.parametrize(
    "prop, value, expected",
    [("logd", 2, 1.0), ("logd", 3, 0.5), ("logd", 4, 0.0),
     ("pka", 8, 1.0), ("pka", 9, 0.5), ("pka", 10, 0.0)],
)  # fmt: skip
def test_optional_logd_and_pka_terms(prop, value, expected):
    terms = cns_mpo_terms(clogp=1.0, mw=300.0, tpsa=60.0, hbd=0, **{prop: value})
    assert terms[prop] == pytest.approx(expected)
    assert len(terms) == 5


def test_sum_is_bounded_by_number_of_terms():
    ideal = dict(clogp=1.0, mw=300.0, tpsa=60.0, hbd=0)
    assert cns_mpo(**ideal) == pytest.approx(4.0)
    assert cns_mpo(**ideal, logd=1.0, pka=7.0) == pytest.approx(6.0)
    assert cns_mpo(clogp=9.0, mw=900.0, tpsa=300.0, hbd=9) == 0.0
