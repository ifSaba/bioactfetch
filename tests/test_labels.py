import pandas as pd
import pytest

from bioactfetch.labels import Thresholds, _label_one, add_labels

T = Thresholds()  # active below 5000 nM, highly active below 2000 nM


@pytest.mark.parametrize("value,expected", [
    (10, (1, "highly_active")),
    (1999.9, (1, "highly_active")),
    (2000, (1, "moderately_active")),
    (4999, (1, "moderately_active")),
    (5000, (0, "inactive")),
    (100000, (0, "inactive")),
])
def test_exact_values(value, expected):
    assert _label_one(value, "=", T) == expected


def test_censored_above_the_cut_is_inactive():
    assert _label_one(100000, ">", T) == (0, "inactive")
    assert _label_one(5000, ">", T) == (0, "inactive")


def test_censored_below_the_cut_is_undetermined():
    assert _label_one(1000, ">", T) == (None, "undetermined")


def test_upper_bound_below_the_cut_is_active():
    assert _label_one(10, "<", T) == (1, "highly_active")
    assert _label_one(4000, "<", T) == (1, "moderately_active")
    assert _label_one(100000, "<", T) == (None, "undetermined")


def test_thresholds_are_configurable():
    t = Thresholds(active_nm=1000, high_nm=100)
    assert _label_one(500, "=", t) == (1, "moderately_active")
    assert _label_one(5000, "=", t) == (0, "inactive")


def test_high_threshold_follows_a_lower_active_cut():
    from bioactfetch.labels import thresholds_from_args
    t = thresholds_from_args(100.0, None)
    assert t.high_nm == 100.0
    assert thresholds_from_args(50000.0, None).high_nm == 2000.0


def test_bad_thresholds_refused():
    with pytest.raises(ValueError):
        Thresholds(active_nm=1000, high_nm=5000)
    with pytest.raises(ValueError):
        Thresholds(active_nm=0, high_nm=0)


def test_add_labels_keeps_undetermined_out_of_both_classes():
    df = pd.DataFrame({"value_nm": [10, 100000, 1000], "value_relation": ["=", "=", ">"]})
    out = add_labels(df, T)
    assert out["activity_class"].tolist()[:2] == [1, 0]
    assert pd.isna(out["activity_class"].iloc[2])
    assert out["activity_band"].iloc[2] == "undetermined"


def test_add_labels_on_empty_frame():
    out = add_labels(pd.DataFrame({"value_nm": [], "value_relation": []}), T)
    assert list(out.columns)[-2:] == ["activity_class", "activity_band"]
