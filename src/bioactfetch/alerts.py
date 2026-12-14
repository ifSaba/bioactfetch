"""Structural alerts from RDKit's filter catalogues: PAINS and Brenk.

Author: Saba Iftkhar. Created 2026-12-11.

An alert is a named substructure match from a published list, so each hit is
reported with its catalogue and pattern name ("PAINS_A:quinone_A") rather than
only counted. Nothing is dropped on an alert: the PAINS lists came from one
assay panel at one laboratory, so a match is a reason to look at a compound
before trusting its readout, not evidence that the readout is wrong.

Catalogues used:
  PAINS_A, PAINS_B, PAINS_C   Baell and Holloway 2010, in three severity tiers
  BRENK                       Brenk et al. 2008, unwanted groups for lead series
  NIH                          NIH/MLSMR reactive and undesirable functionality

To stop computing alerts (they cost about a millisecond per compound), pass
--no-alerts to the CLI; the columns are then absent and nothing else changes.
"""

from __future__ import annotations

from functools import cache

import pandas as pd
from rdkit import Chem
from rdkit.Chem import FilterCatalog

# Catalogue name -> the RDKit enum entry that loads it.
CATALOGUES = {
    "PAINS_A": FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_A,
    "PAINS_B": FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_B,
    "PAINS_C": FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_C,
    "BRENK": FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK,
    "NIH": FilterCatalog.FilterCatalogParams.FilterCatalogs.NIH,
}

ALERT_COLUMNS = ["pains_hits", "brenk_hits", "nih_hits", "n_alerts", "alert_names"]


@cache
def _catalog(name: str) -> FilterCatalog.FilterCatalog:
    """Build one catalogue. Cached because construction parses every SMARTS."""
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(CATALOGUES[name])
    return FilterCatalog.FilterCatalog(params)


def alerts_for_mol(mol) -> dict:
    """Return the alert columns for one molecule."""
    counts = {"PAINS": 0, "BRENK": 0, "NIH": 0}
    names: list[str] = []
    for cat_name in CATALOGUES:
        for entry in _catalog(cat_name).GetMatches(mol):
            # GetDescription() is the pattern's name in the published list, with
            # the catalogue's own numbering, e.g. "quinone_A(370)"
            names.append(f"{cat_name}:{entry.GetDescription()}")
            counts["PAINS" if cat_name.startswith("PAINS") else cat_name] += 1
    return {
        "pains_hits": counts["PAINS"],
        "brenk_hits": counts["BRENK"],
        "nih_hits": counts["NIH"],
        "n_alerts": sum(counts.values()),
        "alert_names": ";".join(names),
    }


def add_alerts(df: pd.DataFrame, smiles_col: str = "std_smiles") -> pd.DataFrame:
    """Add the alert columns to a table that holds standardised SMILES."""
    df = df.copy()
    if df.empty:
        for c in ALERT_COLUMNS:
            df[c] = pd.Series(dtype="object")
        return df
    # one pass over the unique structures, then a join, since a compound can
    # appear once per target
    rows = []
    for smi in df[smiles_col].unique():
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        rows.append({smiles_col: smi,
                     **(alerts_for_mol(mol) if mol is not None
                        else dict.fromkeys(ALERT_COLUMNS))})
    return df.merge(pd.DataFrame(rows), on=smiles_col, how="left")
