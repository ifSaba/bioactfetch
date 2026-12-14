import math

import pandas as pd
import pytest

from bioactfetch.curate import _aggregate_group


def _g(rows):
    return pd.DataFrame([
        {"px": px, "px_relation": rel, "document_id": f"D{i}", "assay_id": f"A{i}",
         "molecule_id": "M1", "target_name": "T", "source": "ChEMBL"}
        for i, (px, rel) in enumerate(rows)
    ])


def test_median_of_exact_values():
    out = _aggregate_group(_g([(6.0, "="), (7.0, "="), (8.5, "=")]))
    assert out["px"] == 7.0 and out["px_relation"] == "="
    assert out["px_spread"] == pytest.approx(2.5)
    assert out["spread_gt_1"]
    assert out["n_documents"] == 3


def test_censored_does_not_move_median_but_conflict_is_flagged():
    out = _aggregate_group(_g([(6.5, "="), (5.0, "<")]))
    assert out["px"] == 6.5
    assert out["n_censored"] == 1
    assert out["censor_conflict"]


def test_consistent_censored_is_not_a_conflict():
    out = _aggregate_group(_g([(6.5, "="), (5.0, ">")]))
    assert not out["censor_conflict"]


def test_all_censored_reports_least_restrictive_bound():
    out = _aggregate_group(_g([(5.0, "<"), (4.0, "<")]))
    assert out["px"] == 5.0 and out["px_relation"] == "<"
    assert out["value_relation"] == ">"
    out = _aggregate_group(_g([(8.0, ">"), (9.0, ">")]))
    assert out["px"] == 8.0 and out["px_relation"] == ">"


def test_mixed_direction_bounds_give_no_value():
    out = _aggregate_group(_g([(5.0, "<"), (8.0, ">")]))
    assert math.isnan(out["px"]) and out["px_relation"] == "mixed"
