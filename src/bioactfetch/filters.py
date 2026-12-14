"""Record-level filters.

Author: Saba Iftkhar. Created 2026-12-11.

Each filter that removes a record writes its name into `excluded_by`, so the
records table shows why a record is missing from the compound table. Filters
run in the order below and the first one that fails is recorded.

  structure        no structure, RDKit could not parse it, or the record is a
                   multi-component mixture rather than a salt (see standardize.py)
  endpoint         endpoint not in --types ('IC50' and 'pIC50' both select the
                   endpoint IC50, since pIC50 records are converted on read)
  no_px            the value could not be converted (unknown units, missing value,
                   not a concentration endpoint, PubChem inactive)
  assay_type       assay type not in --assay-type (B, F, A, T, P, U). Only ChEMBL
                   records carry an assay type; a record from a source that does
                   not report one is exempt and the report says how many were,
                   unless --require-assay-type is given, which excludes them as
                   'assay_type_missing' 
  confidence       ChEMBL assay confidence score below --min-confidence
  organism         target organism differs from --organism
  validity_flag    ChEMBL data_validity_comment is set (with --exclude-flagged)
  duplicate_flag   ChEMBL potential_duplicate is 1 (with --exclude-duplicates)
  year             document year before --min-year
  literature_not_opted_in
                   the record was read out of a paper with
                   `fetch --literature-file` and --include-literature was not
                   given. Extracted values stay out of the curated set unless
                   they are asked for by name
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

from .units import endpoint_of


@dataclass
class Filters:
    types: list[str] = field(default_factory=lambda: ["IC50", "Ki", "Kd", "EC50"])
    assay_types: list[str] | None = None
    min_confidence: int | None = None
    organism: str | None = None
    exclude_flagged: bool = False
    exclude_duplicates: bool = False
    min_year: int | None = None
    min_px: float | None = None
    labelled_only: bool = False
    require_assay_type: bool = False
    include_literature: bool = False

    def endpoints(self) -> set[str] | None:
        if not self.types:
            return None
        eps = {endpoint_of(t)[0] for t in self.types}
        bad = [t for t in self.types if endpoint_of(t)[0] is None]
        if bad:
            raise ValueError(f"not a concentration endpoint: {', '.join(bad)}")
        return eps

    def as_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if v not in (None, False, [])}


def _blank(s: pd.Series) -> pd.Series:
    return s.isna() | (s.astype(str).str.strip() == "")


def apply_filters(df: pd.DataFrame, f: Filters) -> pd.DataFrame:
    df = df.copy()
    df["excluded_by"] = ""

    def mark(mask: pd.Series, name: str) -> None:
        sel = mask & (df["excluded_by"] == "")
        df.loc[sel, "excluded_by"] = name

    # provenance first: an extracted row is kept out of the curated set unless
    # it was asked for, whatever else it would have passed
    if not f.include_literature:
        mark(df["source"].astype(str) == "literature", "literature_not_opted_in")
    mark(_blank(df["inchikey"]), "structure")
    eps = f.endpoints()
    if eps:
        mark(~df["endpoint"].isin(eps), "endpoint")
    mark(df["px"].isna(), "no_px")
    if f.assay_types:
        allowed = {a.upper() for a in f.assay_types}
        known = ~_blank(df["assay_type"])
        mark(known & ~df["assay_type"].astype(str).str.upper().isin(allowed), "assay_type")
        if f.require_assay_type:
            mark(~known, "assay_type_missing")
    if f.min_confidence is not None:
        conf = pd.to_numeric(df["confidence_score"], errors="coerce")
        chembl = df["source"] == "ChEMBL"
        if chembl.any() and conf[chembl].isna().all():
            raise ValueError(
                "--min-confidence was given but no confidence scores are available "
                "(fixture directory without assay__<target>.json?)")
        mark(conf.isna() | (conf < f.min_confidence), "confidence")
    if f.organism:
        mark(df["organism"].astype(str).str.lower() != f.organism.lower(), "organism")
    if f.exclude_flagged:
        mark(~_blank(df["data_validity_comment"]), "validity_flag")
    if f.exclude_duplicates:
        mark(pd.to_numeric(df["potential_duplicate"], errors="coerce") == 1, "duplicate_flag")
    if f.min_year is not None:
        yr = pd.to_numeric(df["year"], errors="coerce")
        mark(yr.isna() | (yr < f.min_year), "year")
    return df

def kept_mask(records):
    """True where a record passed every filter.

    `excluded_by` holds empty strings in memory, but a records.csv read back
    from disk has NaN there, and when no record was excluded pandas types the
    whole column as float. Filling an empty string into a float column is an
    error in pandas 4, so the column is cast to object first.
    """
    import pandas as pd

    return records["excluded_by"].astype(object).where(
        records["excluded_by"].notna(), "").astype(str).str.strip() == ""
