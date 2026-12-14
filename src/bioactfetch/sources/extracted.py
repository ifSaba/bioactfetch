"""Values read out of a paper, with the reference required on every row.

Author: Saba Iftkhar. Created 2026-12-13.

What this does and does not do. It does not read a PDF and guess at numbers:
pulling IC50 values out of prose or a rendered table is where invented data
gets into a dataset, and a value that cannot be traced to a table and a row is
worth less than no value. It reads a table you supply, which is either a
supplementary file the authors published or a sheet you typed yourself, and it
refuses any row that cannot be checked against the paper.

Required on every row, after column mapping:

  compound_id   the label the paper uses, "7b" or "compound 12"
  smiles        the structure, so the row can carry descriptors
  target        a ChEMBL target ID or a UniProt accession
  activity_type IC50, Ki, Kd, EC50
  value         the number as printed
  units         nM, uM and the rest, converted by units.py
  assay         how it was measured, in the paper's words
  reference     a DOI or a PubMed ID
  locator       where in the paper, such as "Table 2, entry 7b"

A row missing any of these is written to the rejected file with the reason,
never to the records. Relation is optional and defaults to "=", so a ">" or "<"
in the value cell is read and kept.

Every row produced carries source "literature". Those rows are excluded from
the curated set unless --include-literature is given, so an extracted value
cannot drift into a training set by accident.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

# Input column name -> the patterns accepted for it, case and spacing ignored.
COLUMN_PATTERNS = {
    "compound_id": r"^(compound([ _]?id)?|cpd|entry|id|name|label)$",
    "smiles": r"^(smiles|structure|canonical[_ ]?smiles)$",
    "target": r"^(target([_ ]?id)?|protein|uniprot|chembl[_ ]?target)$",
    "activity_type": r"^(activity[_ ]?type|type|endpoint|measure(ment)?|parameter)$",
    "relation": r"^(relation|operator|qualifier|sign)$",
    "value": r"^(value|result|activity|potency|ic50|ki|kd|ec50)$",
    "units": r"^(units?|unit)$",
    "assay": r"^(assay|method|assay[_ ]?description|protocol|conditions?)$",
    "reference": r"^(reference|doi|pmid|pubmed([_ ]?id)?|citation|paper)$",
    "locator": r"^(locator|table|location|source[_ ]?table|page|where)$",
    "organism": r"^(organism|species)$",
}

REQUIRED = ["compound_id", "smiles", "target", "activity_type", "value", "units",
            "assay", "reference", "locator"]

DOI_RE = re.compile(r"\b10\.\d{4,9}/\S+", re.I)
PMID_RE = re.compile(r"\b(?:pmid[:\s]*)?(\d{7,8})\b", re.I)
_VALUE_RE = re.compile(r"^\s*([<>]=?|~)?\s*([0-9]*\.?[0-9]+(?:[eE][-+]?\d+)?)\s*$")


def map_columns(columns: list[str]) -> dict[str, str]:
    """Match the sheet's own headers to the fields above."""
    found: dict[str, str] = {}
    for field, pattern in COLUMN_PATTERNS.items():
        for col in columns:
            if re.match(pattern, str(col).strip().lower().replace(" ", "_")):
                found[field] = col
                break
    return found


def read_table(path: str | Path) -> pd.DataFrame:
    """Read a CSV, TSV or Excel sheet, whichever the file is."""
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(p, dtype=str)
    sep = "\t" if p.suffix.lower() in (".tsv", ".tab") else ","
    return pd.read_csv(p, sep=sep, dtype=str)


def _reference(cell: str) -> tuple[str, str]:
    """Return (document_id, kind) for a reference cell, or ("", "") if unusable."""
    text = str(cell or "").strip()
    doi = DOI_RE.search(text)
    if doi:
        return f"DOI:{doi.group(0).rstrip('.')}", "doi"
    pmid = PMID_RE.search(text)
    if pmid:
        return f"PMID{pmid.group(1)}", "pmid"
    return "", ""


def _value(cell: str) -> tuple[str, float] | None:
    """Split a printed value such as '>100' into its relation and number."""
    m = _VALUE_RE.match(str(cell or ""))
    if not m:
        return None
    return (m.group(1) or "=").replace("=", "") or "=", float(m.group(2))


def read_paper_table(path: str | Path) -> tuple[list[dict], pd.DataFrame, dict]:
    """Read one extraction sheet.

    Returns (records, rejected rows with reasons, the column mapping used).
    """
    table = read_table(path)
    mapping = map_columns(list(table.columns))
    missing = [f for f in REQUIRED if f not in mapping]
    if missing:
        raise ValueError(
            f"{Path(path).name} has no column for {', '.join(missing)}. "
            f"Columns found: {list(table.columns)}. "
            "Rename the sheet's headers, or start from the template that "
            "`bioactfetch literature-template` writes.")

    records: list[dict] = []
    rejected: list[dict] = []
    for position, row in table.iterrows():
        values = {field: (None if pd.isna(row[col]) else str(row[col]).strip())
                  for field, col in mapping.items()}
        reasons = [f for f in REQUIRED if not values.get(f)]
        document_id, _kind = _reference(values.get("reference") or "")
        if not reasons and not document_id:
            reasons.append("reference is neither a DOI nor a PubMed ID")
        parsed = _value(values.get("value") or "")
        if not reasons and parsed is None:
            reasons.append(f"value {values.get('value')!r} is not a number")
        if reasons:
            # a row that cannot be checked against the paper is reported, not kept
            rejected.append({"row": int(position) + 2,  # +2: header line and 1-based
                             "compound_id": values.get("compound_id") or "",
                             "reason": "; ".join(reasons)})
            continue
        relation, number = parsed
        # a sign in the value cell wins; otherwise the relation column is used,
        # so both ">100" and a separate ">" column work
        if relation == "=" and values.get("relation"):
            relation = str(values["relation"]).strip().replace("=", "") or "="
        records.append({
            "source": "literature",
            "activity_id": f"{document_id}:{values['locator']}:{values['compound_id']}",
            "molecule_id": values["compound_id"],
            "target_id": values["target"].upper(),
            "target_name": values["target"].upper(),
            "organism": values.get("organism"),
            "activity_type": values["activity_type"],
            "relation_raw": relation,
            "value": number,
            "units": values["units"],
            "pchembl_value": None,
            # the locator is part of the assay identity: two tables in one paper
            # are usually two assays
            "assay_id": f"{document_id}:{values['locator']}",
            "assay_type": None,
            "assay_description": f"{values['assay']} [{values['locator']}]",
            "confidence_score": None,
            "document_id": document_id,
            "journal": None,
            "year": None,
            "data_validity_comment": None,
            "potential_duplicate": None,
            "smiles": values["smiles"],
        })
    return records, pd.DataFrame(rejected, columns=["row", "compound_id", "reason"]), mapping


TEMPLATE_COLUMNS = ["compound_id", "smiles", "target", "activity_type", "relation",
                    "value", "units", "assay", "reference", "locator", "organism"]

TEMPLATE_ROWS = [
    {"compound_id": "7b", "smiles": "N#C[C@@H]1CCCN1C(=O)CN", "target": "CHEMBL4657",
     "activity_type": "IC50", "relation": "=", "value": "38", "units": "nM",
     "assay": "Recombinant human DPP8, Gly-Pro-AMC substrate, 30 min, pH 7.4",
     "reference": "10.1016/j.bmcl.2005.01.001", "locator": "Table 2, entry 7b",
     "organism": "Homo sapiens"},
    {"compound_id": "7c", "smiles": "N#C[C@@H]1CCCN1C(=O)CNC", "target": "CHEMBL4657",
     "activity_type": "IC50", "relation": ">", "value": "100000", "units": "nM",
     "assay": "Recombinant human DPP8, Gly-Pro-AMC substrate, 30 min, pH 7.4",
     "reference": "PMID 15837283", "locator": "Table 2, entry 7c",
     "organism": "Homo sapiens"},
]


def write_template(path: str | Path) -> Path:
    """Write a two-row example sheet with the columns this reader expects."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(TEMPLATE_ROWS, columns=TEMPLATE_COLUMNS).to_csv(p, index=False)
    return p
