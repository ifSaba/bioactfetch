"""Assay summary: which experiments each target's numbers came from.

Author: Saba Iftkhar. Created 2026-12-11.

One row per (target, assay), over the records that passed the filters, with the
assay type, confidence score, description, how many records and compounds it
contributed, and the pX range it covers. ChEMBL records carry an assay ID;
BindingDB rows do not, so they are grouped by their source document instead and
the assay_id column reads 'BindingDB:<document>'.
"""

from __future__ import annotations

import pandas as pd

from .filters import kept_mask

COLUMNS = ["target_id", "target_name", "assay_id", "assay_type", "confidence_score",
           "assay_description", "source", "n_records", "n_compounds", "n_documents",
           "n_censored", "px_min", "px_max"]


def assay_table(records: pd.DataFrame) -> pd.DataFrame:
    kept = records[kept_mask(records)].copy()
    if kept.empty:
        return pd.DataFrame(columns=COLUMNS)
    kept["assay_id"] = kept["assay_id"].fillna(
        "BindingDB:" + kept["document_id"].fillna("unknown"))
    rows = []
    for (tid, aid), g in kept.groupby(["target_id", "assay_id"], dropna=False):
        rows.append({
            "target_id": tid,
            "target_name": next(iter(g["target_name"].dropna()), ""),
            "assay_id": aid,
            "assay_type": next(iter(g["assay_type"].dropna()), ""),
            "confidence_score": next(iter(g["confidence_score"].dropna()), ""),
            "assay_description": next(iter(g["assay_description"].dropna()), ""),
            "source": ";".join(sorted(set(g["source"]))),
            "n_records": len(g),
            "n_compounds": g["inchikey"].nunique(),
            "n_documents": g["document_id"].nunique(),
            "n_censored": int((g["px_relation"] != "=").sum()),
            "px_min": round(float(g["px"].min()), 3),
            "px_max": round(float(g["px"].max()), 3),
        })
    return pd.DataFrame(rows, columns=COLUMNS).sort_values(
        ["target_id", "n_records"], ascending=[True, False])
