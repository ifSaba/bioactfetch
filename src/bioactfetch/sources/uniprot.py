"""Gene symbol to UniProt accession, through the UniProtKB search service.

Author: Saba Iftkhar. Created 2026-12-13.

A gene symbol is a controlled vocabulary, so it is resolved rather than
searched for. The query is an exact match on the gene name, restricted to
reviewed (Swiss-Prot) entries of one organism, which is the difference between
this and the free-text search the package refuses:

    gene_exact:DPP4 AND organism_id:9606 AND reviewed:true

Exact rather than `gene:`, because `gene:DPP4` also matches entries that list
DPP4 as a synonym. Reviewed only, because an unreviewed TrEMBL entry is a
computational prediction and there can be dozens for one symbol. One organism,
because the same symbol names different proteins in different species, and a
dataset that mixed them would be wrong in a way nothing downstream could see.

A symbol that returns nothing is reported as unknown for that organism rather
than retried with looser settings: a withdrawn or renamed symbol should stop
the run, not quietly resolve to something else.
"""

from __future__ import annotations

from pathlib import Path

from . import _http

BASE = "https://rest.uniprot.org/uniprotkb/search"

# Taxonomy IDs for the organisms a user is likely to name. Anything else can be
# given as a number.
ORGANISMS = {"human": 9606, "homo sapiens": 9606, "mouse": 10090,
             "mus musculus": 10090, "rat": 10116, "rattus norvegicus": 10116}


class UniProtClient:
    def __init__(self, fixtures: str | Path | None = None,
                 save_raw: str | Path | None = None):
        self.fixtures = Path(fixtures) if fixtures else None
        self.save_raw = Path(save_raw) if save_raw else None

    def by_gene(self, symbol: str, organism: str | int = 9606) -> list[dict]:
        """Reviewed entries whose gene name is exactly this symbol.

        Returns one dict per entry: accession, entry_name, protein_name, gene,
        synonyms. Fields are read with .get so that a renamed key leaves a blank
        rather than stopping the run; the accession is the part that matters and
        its absence drops the entry.
        """
        taxon = ORGANISMS.get(str(organism).lower(), organism)
        name = f"uniprot_gene__{symbol.upper()}__{taxon}.json"
        if self.fixtures:
            payload = _http.load(self.fixtures, name)
        else:
            payload = _http.get_json(BASE, {
                "query": f"gene_exact:{symbol} AND organism_id:{taxon} AND reviewed:true",
                "fields": "accession,id,protein_name,gene_names",
                "format": "json", "size": 25})
            _http.save(self.save_raw, name, payload)

        out = []
        for entry in payload.get("results", []):
            accession = entry.get("primaryAccession")
            if not accession:
                continue
            description = entry.get("proteinDescription", {})
            recommended = description.get("recommendedName", {})
            genes = entry.get("genes", [{}])
            out.append({
                "accession": accession,
                "entry_name": entry.get("uniProtkbId", ""),
                "protein_name": recommended.get("fullName", {}).get("value", ""),
                "gene": genes[0].get("geneName", {}).get("value", "") if genes else "",
                "synonyms": ";".join(s.get("value", "") for g in genes
                                     for s in g.get("synonyms", [])),
            })
        return out
