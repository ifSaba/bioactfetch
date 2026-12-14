"""The papers a dataset is made of.

Author: Saba Iftkhar. Created 2026-12-13.

A curated activity table is an aggregate over a handful of publications, and
which publications those are decides what the numbers mean. Two measurements
from one paper share an assay protocol, a compound batch and an author's
judgement about what counts as inactive; two from different papers share none
of that. So the literature table is built from the dataset rather than from a
search: one row per source document, with how many records and compounds it
contributed, which targets it covers and what potency range it spans.

Offline this uses only what the activity records already carry: the ChEMBL
document ID, the journal and the year. With --online the ChEMBL /document
endpoint fills in the title, the DOI and the PubMed ID, which is what turns the
table into a reference list. The enrichment is optional on purpose: the dataset
does not depend on it, and a renamed field leaves a blank column rather than
stopping the run.

A paper contributing most of a target's records is worth opening before the
dataset is used. The concentration column makes that visible: when one document
holds 60% of the records for a target, the dataset is largely that laboratory's
assay.
"""

from __future__ import annotations

import pandas as pd

from .filters import kept_mask

COLUMNS = ["document_id", "title", "journal", "year", "doi", "pubmed_id", "targets",
           "n_records", "n_compounds", "n_assays", "n_censored", "px_min", "px_max",
           "share_of_target_records"]


def literature_table(records: pd.DataFrame, documents: dict[str, dict] | None = None
                     ) -> pd.DataFrame:
    """One row per source document, over the records that passed the filters."""
    kept = records[kept_mask(records)].copy()
    if kept.empty:
        return pd.DataFrame(columns=COLUMNS)
    documents = documents or {}

    # how many kept records each target has, for the concentration column below
    per_target = kept.groupby("target_id").size().to_dict()

    rows = []
    for doc_id, g in kept.groupby("document_id", dropna=False):
        meta = documents.get(doc_id, {})
        targets = sorted({str(t) for t in g["target_id"].dropna()})
        # the largest share this document holds of any one target's records
        share = max((len(g[g["target_id"] == t]) / per_target[t] for t in targets),
                    default=0.0)
        rows.append({
            "document_id": doc_id,
            "title": meta.get("title", ""),
            # the journal from the activity records, with the document record as
            # a fallback: both are present in ChEMBL and they can disagree in case
            "journal": next(iter(g["journal"].dropna()), meta.get("journal", "")),
            "year": next(iter(g["year"].dropna()), meta.get("year", "")),
            "doi": meta.get("doi", ""),
            "pubmed_id": meta.get("pubmed_id", ""),
            "targets": ";".join(targets),
            "n_records": len(g),
            "n_compounds": g["inchikey"].nunique(),
            "n_assays": g["assay_id"].nunique(),
            "n_censored": int((g["px_relation"] != "=").sum()),
            "px_min": round(float(g["px"].min()), 3),
            "px_max": round(float(g["px"].max()), 3),
            "share_of_target_records": round(share, 3),
        })
    return pd.DataFrame(rows, columns=COLUMNS).sort_values("n_records", ascending=False)


def as_text(table: pd.DataFrame, enriched: bool) -> str:
    """The table as a reading list, with a note on any document that dominates."""
    lines = [f"Source literature: {len(table)} documents", ""]
    if table.empty:
        lines.append("No records passed the filters, so there is nothing to list.")
        return "\n".join(lines) + "\n"
    for _, r in table.iterrows():
        reference = f"{r['journal']} {r['year']}".strip()
        lines.append(f"  {r['document_id']}  {reference}  "
                     f"{r['n_records']} records, {r['n_compounds']} compounds, "
                     f"pX {r['px_min']} to {r['px_max']}")
        if r["title"]:
            lines.append(f"      {r['title'][:95]}")
        if r["doi"] or r["pubmed_id"]:
            parts = [f"doi:{r['doi']}" if r["doi"] else "",
                     f"PMID {r['pubmed_id']}" if r["pubmed_id"] else ""]
            lines.append("      " + "  ".join(p for p in parts if p))
    lines.append("")
    dominant = table[table["share_of_target_records"] >= 0.5]
    if not dominant.empty:
        lines.append("Documents holding at least half of a target's records:")
        for _, r in dominant.iterrows():
            lines.append(f"  {r['document_id']}  {r['share_of_target_records']:.0%} of "
                         f"{r['targets']}  ({r['n_records']} records)")
        lines.append("")
        lines.append("For those targets the dataset is largely one laboratory's assay. "
                     "Read the paper's protocol before treating the values as "
                     "comparable with anything else, and before treating its inactives "
                     "as inactive at the concentration you assume.")
    if not enriched:
        lines.append("")
        lines.append("Titles, DOIs and PubMed IDs are blank: run with --online to fill "
                     "them in from the ChEMBL document endpoint.")
    return "\n".join(lines) + "\n"
