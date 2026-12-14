"""Activity labels.

Author: Saba Iftkhar. Created 2026-12-11.

Thresholds are concentrations in nM, so they apply to IC50, Ki, Kd and EC50
alike, and the defaults are the ones set for this project:

    inactive          value >= 5000 nM   (5 uM)
    moderately_active 2000 nM <= value < 5000 nM
    highly_active     value < 2000 nM

    activity_class    1 when value < 5000 nM, else 0

Set the thresholds with Thresholds(active_nm=..., high_nm=...) or the CLI's
--active-nm and --high-nm.

A censored value gets a label only when the bound settles the question:

    > 100000 nM  with a 5000 nM cut   inactive, class 0
    <      10 nM with a 5000 nM cut   highly_active, class 1
    >    1000 nM with a 5000 nM cut   no label (the true value may be either side)

Unlabelled rows keep an empty activity_class and the band 'undetermined',
rather than being pushed into the majority class. For a classification set,
drop them explicitly with --labelled-only.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

BANDS = ("highly_active", "moderately_active", "inactive", "undetermined")


@dataclass(frozen=True)
class Thresholds:
    active_nm: float = 5000.0
    high_nm: float = 2000.0

    def __post_init__(self) -> None:
        if not 0 < self.high_nm <= self.active_nm:
            raise ValueError(
                f"need 0 < high_nm <= active_nm, got high_nm={self.high_nm}, "
                f"active_nm={self.active_nm}")

    def as_dict(self) -> dict:
        return {"active_nm": self.active_nm, "high_nm": self.high_nm}


def thresholds_from_args(active_nm: float, high_nm: float | None) -> Thresholds:
    """Build thresholds from CLI values, where --high-nm may be left out."""
    if high_nm is None:
        high_nm = min(2000.0, active_nm)
    return Thresholds(active_nm=active_nm, high_nm=high_nm)


def _label_one(value_nm: float | None, relation: str | None, t: Thresholds):
    """Return (activity_class, band). activity_class is None when undetermined."""
    if value_nm is None or pd.isna(value_nm) or relation not in ("=", "<", ">"):
        return None, "undetermined"
    if relation == "=":
        if value_nm >= t.active_nm:
            return 0, "inactive"
        return 1, "highly_active" if value_nm < t.high_nm else "moderately_active"
    if relation == ">":
        # the true value is above value_nm
        if value_nm >= t.active_nm:
            return 0, "inactive"
        return None, "undetermined"
    # relation '<': the true value is below value_nm
    if value_nm <= t.high_nm:
        return 1, "highly_active"
    if value_nm <= t.active_nm:
        return 1, "moderately_active"  # below the active cut either way
    return None, "undetermined"


def add_labels(df: pd.DataFrame, t: Thresholds, value_col: str = "value_nm",
               relation_col: str = "value_relation") -> pd.DataFrame:
    """Add activity_class and activity_band to a table of concentrations."""
    df = df.copy()
    if df.empty:
        df["activity_class"] = pd.Series(dtype="object")
        df["activity_band"] = pd.Series(dtype="object")
        return df
    pairs = [_label_one(v, r, t) for v, r in zip(df[value_col], df[relation_col], strict=False)]
    df["activity_class"] = [p[0] if p[0] is not None else np.nan for p in pairs]
    df["activity_band"] = [p[1] for p in pairs]
    df["activity_class"] = df["activity_class"].astype("Int64")
    return df
