import math

import pytest

from bioactfetch.units import convert, endpoint_of, to_nm


@pytest.mark.parametrize("value,units,expected", [
    (1, "nM", 1), (1, "uM", 1e3), (1, "µM", 1e3), (2, "mM", 2e6), (1, "M", 1e9),
    (500, "pM", 0.5), (1, "umol/L", 1e3),
])
def test_to_nm(value, units, expected):
    assert to_nm(value, units) == pytest.approx(expected)


def test_mass_units_need_mw():
    assert to_nm(1, "ug/mL") is None
    # 1 ug/mL of a 500 g/mol compound is 2 uM
    assert to_nm(1, "ug/mL", mw=500) == pytest.approx(2000)


def test_bad_values():
    assert to_nm(0, "nM") is None
    assert to_nm(-3, "nM") is None
    assert to_nm("abc", "nM") is None
    assert to_nm(5, "%") is None


def test_exact_px():
    c = convert("IC50", "=", 100, "nM")
    assert c["px"] == pytest.approx(7.0)
    assert c["px_relation"] == "="


def test_censored_flips_on_log_scale():
    c = convert("IC50", ">", 10000, "nM")
    assert c["relation"] == ">"
    assert c["px"] == pytest.approx(5.0)
    assert c["px_relation"] == "<"
    assert convert("Ki", "<=", 1, "nM")["px_relation"] == ">"


def test_pic50_records():
    c = convert("pIC50", ">", 6, None)
    assert c["endpoint"] == "IC50"
    assert c["px"] == 6
    assert c["px_relation"] == ">"
    assert c["relation"] == "<"  # IC50 < 1 uM
    assert c["value_nm"] == pytest.approx(1000)


def test_approximate_relation():
    c = convert("Kd", "~", 10, "nM")
    assert c["px_relation"] == "="
    assert c["note"] == "approximate_read_as_equal"


def test_non_concentration_endpoint():
    c = convert("Inhibition", "=", 50, "%")
    assert c["px"] is None
    assert c["note"] == "not_a_concentration_endpoint"
    assert endpoint_of("logIC50") == (None, False)


def test_unknown_units_reported():
    c = convert("IC50", "=", 3, "ppm")
    assert c["px"] is None and c["note"].startswith("unconvertible_units")
    assert not math.isnan(convert("EC50", None, 3, "uM")["px"])
