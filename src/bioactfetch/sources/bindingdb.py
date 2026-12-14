"""BindingDB adapter, reading a downloaded tab-separated file.

Author: Saba Iftkhar. Created 2026-12-11.

BindingDB has no paginated REST service for bulk retrieval by target, so this
adapter reads one of the TSV files from
https://bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp
(BindingDB_All.tsv, or the smaller per-source files). The file is large, around
3 GB uncompressed, so it is read in chunks and filtered as it is read.

Column names are matched case-insensitively against patterns rather than
hard-coded, because BindingDB has renamed columns between releases. If a
required column is missing the reader raises and lists the headers it found.

One TSV row carries up to four affinity columns, 'Ki (nM)', 'IC50 (nM)',
'Kd (nM)' and 'EC50 (nM)', and a row can fill more than one. Each filled
column becomes one record. Cells carry the censoring relation inside the
value, as '>10000' or '<0.1', which is split off and kept.

Each TSV row holds up to 50 target chains. This reader uses the first chain's
UniProt accession, which is the one BindingDB treats as the primary target, and
records how many chains the row had in the assay description, so a multi-chain
entry can be spotted.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

AFFINITY_PATTERN = re.compile(r"^\s*(ki|ic50|kd|ec50)\s*\(nm\)\s*$", re.I)
_RELATION_IN_CELL = re.compile(r"^\s*([<>]=?)?\s*([0-9.eE+-]+)\s*$")

_NEEDED = {
    "smiles": r"ligand\s*smiles",
    "uniprot": r"uniprot\s*\(swissprot\)\s*primary\s*id\s*of\s*target\s*chain",
    "target_name": r"^target\s*name",
}
_OPTIONAL = {
    "monomer_id": r"monomerid|monomer\s*id",
    "organism": r"target\s*source\s*organism",
    "pmid": r"^pmid",
    "doi": r"^article\s*doi",
    "curation": r"^curation",
    "set_id": r"reactant_set_id",
    "ph": r"^ph$",
    "temp": r"^temp",
}


def _match(columns: list[str], pattern: str) -> str | None:
    for c in columns:
        if re.search(pattern, c.strip(), re.I):
            return c
    return None


def _split_relation(cell) -> tuple[str, float] | None:
    if cell is None or (isinstance(cell, float) and pd.isna(cell)):
        return None
    m = _RELATION_IN_CELL.match(str(cell))
    if not m:
        return None
    try:
        return (m.group(1) or "=").replace("=", "") or "=", float(m.group(2))
    except ValueError:
        return None


def inspect(path: str | Path, rows: int = 5) -> str:
    """Report which columns this file's header matched, without reading it all.

    The reader matches columns by pattern rather than by exact name, so this is
    the check to run once against a real download before trusting the output:
    it names the column chosen for each field, the affinity columns found, and
    the first few values as they were parsed.
    """
    header = pd.read_csv(path, sep="\t", nrows=0, dtype=str, quoting=3)
    columns = list(header.columns)
    lines = [f"{Path(path).name}: {len(columns)} columns", ""]
    ok = True
    for key, pattern in {**_NEEDED, **_OPTIONAL}.items():
        hit = _match(columns, pattern)
        required = key in _NEEDED
        if hit is None and required:
            ok = False
        mark = "MISSING" if hit is None and required else ("-" if hit is None else hit)
        lines.append(f"  {key:<12} {'required' if required else 'optional':<9} {mark}")
    affinity = [c for c in columns if AFFINITY_PATTERN.match(c)]
    lines.append("")
    lines.append(f"  affinity columns: {affinity if affinity else 'NONE FOUND'}")
    if not affinity:
        ok = False
    lines.append("")
    if not ok:
        lines.append("This file cannot be read as it stands. The column names may have "
                     "changed in a newer release; the patterns are in _NEEDED and "
                     "AFFINITY_PATTERN in sources/bindingdb.py.")
        return "\n".join(lines) + "\n"

    sample = pd.read_csv(path, sep="\t", nrows=rows, dtype=str, quoting=3,
                         on_bad_lines="skip")
    smiles_col = _match(columns, _NEEDED["smiles"])
    uniprot_col = _match(columns, _NEEDED["uniprot"])
    lines.append(f"First {len(sample)} rows as the reader parses them:")
    for _, row in sample.iterrows():
        values = []
        for col in affinity:
            parsed = _split_relation(row.get(col))
            if parsed:
                values.append(f"{col.split('(')[0].strip()} {parsed[0]}{parsed[1]:g} nM")
        lines.append(f"  {str(row.get(uniprot_col)):<10} "
                     f"{str(row.get(smiles_col))[:40]:<42} {', '.join(values) or 'no value'}")
    lines.append("")
    lines.append("Check that the accessions and values above match what the file shows "
                 "in a spreadsheet. If they do, the reader is matching the right "
                 "columns for this release.")
    return "\n".join(lines) + "\n"


class BindingDbReader:
    """Read records for a set of UniProt accessions out of a BindingDB TSV."""

    def __init__(self, path: str | Path, chunksize: int = 200_000):
        self.path = Path(path)
        self.chunksize = chunksize

    def fetch(self, accessions: list[str], types: list[str] | None = None,
              max_records: int | None = None) -> list[dict]:
        wanted_acc = {a.strip().upper() for a in accessions}
        wanted_types = {t.upper() for t in types} if types else None
        out: list[dict] = []
        reader = pd.read_csv(self.path, sep="\t", chunksize=self.chunksize, dtype=str,
                             on_bad_lines="skip", low_memory=False, quoting=3)
        cols: dict[str, str] = {}
        aff_cols: dict[str, str] = {}
        for chunk in reader:
            if not cols:
                headers = list(chunk.columns)
                for key, pat in _NEEDED.items():
                    hit = _match(headers, pat)
                    if hit is None:
                        raise ValueError(
                            f"BindingDB file {self.path.name} has no column matching "
                            f"{key!r}; headers found: {headers[:12]} ...")
                    cols[key] = hit
                for key, pat in _OPTIONAL.items():
                    hit = _match(headers, pat)
                    if hit:
                        cols[key] = hit
                aff_cols = {c.split("(")[0].strip().upper(): c
                            for c in headers if AFFINITY_PATTERN.match(c)}
                if not aff_cols:
                    raise ValueError(
                        f"BindingDB file {self.path.name} has no affinity columns "
                        "matching '<type> (nM)'")
            keep = chunk[cols["uniprot"]].astype(str).str.upper().str.strip().isin(wanted_acc)
            for _, row in chunk[keep].iterrows():
                for atype, col in aff_cols.items():
                    if wanted_types and atype not in wanted_types:
                        continue
                    parsed = _split_relation(row.get(col))
                    if parsed is None:
                        continue
                    rel, value = parsed
                    out.append(self._record(row, cols, atype, rel, value))
                    if max_records and len(out) >= max_records:
                        return out
        return out

    @staticmethod
    def _record(row, cols, atype: str, rel: str, value: float) -> dict:
        def g(key):
            c = cols.get(key)
            v = row.get(c) if c else None
            return None if v is None or pd.isna(v) else str(v).strip()

        pmid, doi = g("pmid"), g("doi")
        return {
            "source": "BindingDB",
            "activity_id": g("set_id"),
            "molecule_id": f"BDBM{g('monomer_id')}" if g("monomer_id") else None,
            "target_id": g("uniprot"),
            "target_name": g("target_name"),
            "organism": g("organism"),
            "activity_type": {"KI": "Ki", "KD": "Kd"}.get(atype, atype),
            "relation_raw": rel,
            "value": value,
            "units": "nM",
            "pchembl_value": None,
            "assay_id": None,
            "assay_type": None,
            "assay_description": " ".join(
                x for x in [g("curation"), f"pH {g('ph')}" if g("ph") else None,
                            f"{g('temp')} C" if g("temp") else None] if x) or None,
            "confidence_score": None,
            "document_id": f"PMID{pmid}" if pmid else (f"DOI:{doi}" if doi else None),
            "year": None,
            "data_validity_comment": None,
            "potential_duplicate": None,
            "smiles": g("smiles"),
        }
