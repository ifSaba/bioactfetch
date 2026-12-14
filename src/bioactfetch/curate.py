"""Turn raw records into the two output tables.

Author: Saba Iftkhar. Created 2026-12-11.

records table: one row per source record, with unit conversion, pX, the
standardised structure, and `excluded_by` naming the first filter that removed
it (empty if kept). Nothing is deleted from this table.

compounds table: one row per (InChIKey, target, endpoint) over the kept records,
with descriptors and the activity label (see labels.py).
Aggregation rule:
  - If at least one record is exact ('='), px is the median of the exact pX
    values. Censored records are counted but do not move the median.
    `censor_conflict` is True when a censored bound contradicts that median
    (for example pX < 5 recorded alongside a median of 6.5).
  - If every record is censored in the same direction, the least restrictive
    bound is reported: the highest value for '<', the lowest for '>'. This
    claims no more than every record supports.
  - Censored records pointing both ways give px_relation 'mixed' and no px.
  - px_spread is max - min of the exact values; spread_gt_1 flags compounds
    whose replicate pX values differ by more than one log unit.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from .descriptors import add_efficiency, describe_smiles
from .filters import Filters, apply_filters
from .labels import Thresholds, add_labels
from .sources import RAW_COLUMNS
from .standardize import standardize_smiles
from .units import convert, endpoint_of

RECORD_EXTRA = ["endpoint", "relation", "value_nm", "px", "px_relation", "unit_note",
                "std_smiles", "inchikey", "std_note", "excluded_by"]


def build_records(raw: list[dict], tautomers: bool = False) -> pd.DataFrame:
    rows = []
    for r in raw:
        row = {c: r.get(c) for c in RAW_COLUMNS}
        std = standardize_smiles(r.get("smiles") or "", tautomers)
        row.update({"std_smiles": std.smiles, "inchikey": std.inchikey, "std_note": std.note})
        if r.get("relation_raw") == "inactive":
            conv = {"endpoint": endpoint_of(r.get("activity_type"))[0], "relation": "inactive", "value_nm": None, "px": None,
                    "px_relation": None, "note": "pubchem_inactive"}
        else:
            mw = None
            units = str(r.get("units") or "").lower()
            if "g" in units and std.smiles:  # mass concentration needs the parent MW
                from rdkit import Chem
                from rdkit.Chem import Descriptors
                mw = Descriptors.MolWt(Chem.MolFromSmiles(std.smiles))
            conv = convert(r.get("activity_type"), r.get("relation_raw"), r.get("value"),
                           r.get("units"), mw)
        row.update({k: conv[k] for k in ("endpoint", "relation", "value_nm", "px", "px_relation")})
        row["unit_note"] = conv["note"]
        rows.append(row)
    df = pd.DataFrame(rows, columns=RAW_COLUMNS + RECORD_EXTRA[:-1])
    df["px"] = pd.to_numeric(df["px"], errors="coerce")
    df["value_nm"] = pd.to_numeric(df["value_nm"], errors="coerce")
    df["excluded_by"] = ""
    return df


def _aggregate_group(g: pd.DataFrame) -> dict:
    exact = g.loc[g["px_relation"] == "=", "px"].astype(float)
    lower = g.loc[g["px_relation"] == ">", "px"].astype(float)  # pX > bound
    upper = g.loc[g["px_relation"] == "<", "px"].astype(float)  # pX < bound
    out = {
        "n_records": len(g),
        "n_exact": len(exact),
        "n_censored": len(lower) + len(upper),
        "n_documents": g["document_id"].nunique(),
        "n_assays": g["assay_id"].nunique(),
    }
    if len(exact):
        px = float(np.median(exact))
        conflict = bool((upper < px).any() or (lower > px).any())
        out.update(px=px, px_relation="=", px_spread=float(exact.max() - exact.min()),
                   censor_conflict=conflict)
    elif len(upper) and not len(lower):
        out.update(px=float(upper.max()), px_relation="<", px_spread=math.nan, censor_conflict=False)
    elif len(lower) and not len(upper):
        out.update(px=float(lower.min()), px_relation=">", px_spread=math.nan, censor_conflict=False)
    else:
        out.update(px=math.nan, px_relation="mixed", px_spread=math.nan, censor_conflict=True)
    out["spread_gt_1"] = bool(out["px_spread"] > 1) if not math.isnan(out["px_spread"]) else False
    out["value_nm"] = 10 ** (9 - out["px"]) if not math.isnan(out["px"]) else math.nan
    out["value_relation"] = {"=": "=", "<": ">", ">": "<"}.get(out["px_relation"], "mixed")
    out["molecule_ids"] = ";".join(sorted({str(x) for x in g["molecule_id"].dropna()}))
    out["document_ids"] = ";".join(sorted({str(x) for x in g["document_id"].dropna()}))
    out["target_name"] = g["target_name"].dropna().iloc[0] if g["target_name"].notna().any() else ""
    out["source"] = ";".join(sorted(set(g["source"])))
    return out


COMPOUND_FRONT = [
    "inchikey", "std_smiles", "target_id", "target_name", "endpoint", "value_nm",
    "value_relation", "activity_class", "activity_band", "px", "px_relation", "n_records", "n_exact", "n_censored", "n_documents",
    "n_assays", "px_spread", "spread_gt_1", "censor_conflict", "molecule_ids", "document_ids",
    "source",
]


def aggregate(records: pd.DataFrame, all_rdkit: bool = False,
              thresholds: Thresholds | None = None) -> pd.DataFrame:
    kept = records[(records["excluded_by"] == "") & records["px"].notna()]
    if kept.empty:
        return pd.DataFrame(columns=COMPOUND_FRONT)
    groups = []
    for (key, smi, tid, ep), g in kept.groupby(["inchikey", "std_smiles", "target_id", "endpoint"]):
        groups.append({"inchikey": key, "std_smiles": smi, "target_id": tid, "endpoint": ep,
                       **_aggregate_group(g)})
    comp = pd.DataFrame(groups)
    desc = describe_smiles(comp["std_smiles"].unique().tolist(), all_rdkit=all_rdkit)
    comp = comp.merge(desc, on="std_smiles", how="left")
    comp = add_efficiency(comp)
    comp = add_labels(comp, thresholds or Thresholds())
    comp["px"] = comp["px"].round(3)
    comp["px_spread"] = comp["px_spread"].round(3)
    comp["value_nm"] = comp["value_nm"].round(3)
    cols = COMPOUND_FRONT + [c for c in comp.columns if c not in COMPOUND_FRONT]
    return comp[cols].sort_values(["target_id", "endpoint", "px"], ascending=[True, True, False])


def compound_filters(compounds: pd.DataFrame, f: Filters) -> pd.DataFrame:
    """Filters that apply to an aggregated compound row rather than to a record."""
    if compounds.empty:
        return compounds
    if f.min_px is not None:
        # a '<' bound cannot show that pX reaches min_px, so it does not pass
        compounds = compounds[(compounds["px"] >= f.min_px)
                              & compounds["px_relation"].isin(["=", ">"])]
    if f.labelled_only:
        compounds = compounds[compounds["activity_class"].notna()]
    return compounds


def curate(raw: list[dict], filters: Filters, all_rdkit: bool = False,
           tautomers: bool = False, thresholds: Thresholds | None = None):
    records = build_records(raw, tautomers=tautomers)
    records = apply_filters(records, filters)
    compounds = compound_filters(
        aggregate(records, all_rdkit=all_rdkit, thresholds=thresholds), filters)
    return records, compounds
