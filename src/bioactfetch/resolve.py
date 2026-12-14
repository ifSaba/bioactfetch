"""Accept target identifiers and gene symbols, and refuse free text.

Author: Saba Iftkhar. Created 2026-12-11. Gene symbols added 2026-12-13.

Accepted input:

  CHEMBL4657   a ChEMBL target ID, used as given
  Q6V1X1       a UniProt accession. For ChEMBL it is mapped to a target ID
               through the target-component accession, which is a lookup and
               not a guess. For BindingDB it is used directly, since BindingDB
               keys its target chains by UniProt accession.
  DPP4, MYH7   an HGNC gene symbol, resolved through UniProtKB to the reviewed
               entry for one organism, and from its accession to a ChEMBL
               target. The whole chain is printed and written into the run log,
               so which accession and which target a symbol became is part of
               the record rather than something to reconstruct later.

Free text is still refused. A gene symbol is a controlled vocabulary and
resolves by exact match; "peptidase inhibitors" is not, and whatever a search
ranked first would not be reproducible, because the ranking is not part of the
dataset. The refusal names both search pages.

Anything that resolves to more than one of anything stops the run and lists
what it found: two reviewed UniProt entries for a symbol, or two ChEMBL targets
for an accession. The DPP8 case is why: its accession Q6V1X1 belongs both to
CHEMBL4657, the human single protein, and to CHEMBL3885564, the protein family
"Dipeptidyl peptidase 8/9", and those hold different activity sets.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, replace

CHEMBL_RE = re.compile(r"^CHEMBL\d+$", re.IGNORECASE)
# An HGNC symbol: letters, digits and hyphens, no spaces, short. Matched only
# when it is written in capitals or carries a digit, which is how symbols are
# written and what keeps an ordinary lowercase word out of this branch.
GENE_RE = re.compile(r"^[A-Z][A-Z0-9][A-Z0-9\-]{0,13}$")
# The UniProt accession grammar, as UniProt documents it.
UNIPROT_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")

CHEMBL_SEARCH_URL = "https://www.ebi.ac.uk/chembl/"
UNIPROT_SEARCH_URL = "https://www.uniprot.org/uniprotkb"


@dataclass(frozen=True)
class Candidate:
    """One ChEMBL target, as the accession lookup returned it."""

    chembl_id: str
    pref_name: str = ""
    target_type: str = ""
    organism: str | None = None
    accessions: str = ""
    n_activities: int | None = None
    # how the user's text became this target, step by step
    chain: tuple[str, ...] = ()

    def with_chain(self, steps: list[str]) -> "Candidate":
        return replace(self, chain=tuple(steps))

    def describe_chain(self) -> str:
        return " -> ".join(self.chain) if self.chain else self.chembl_id

    def describe(self) -> str:
        org = f", {self.organism}" if self.organism else ""
        count = "" if self.n_activities is None else f"  {self.n_activities} records"
        name = f"  {self.pref_name}" if self.pref_name else ""
        return f"{self.chembl_id}{name} [{self.target_type}{org}]{count}"


# Terms that name a family or an activity rather than one protein.
FAMILY_HINTS = ("ase family", "ases", "receptors", "kinases", "peptidases",
                "proteases", "channels", "transporters", "inhibitor")


class NotAnIdentifier(ValueError):
    """The user typed a name rather than an identifier or a gene symbol."""

    def __init__(self, query: str):
        self.query = query
        lowercase_symbol = (" If that was meant as a gene symbol, write it in "
                            "capitals." if query.strip().isalpha()
                            and query.strip().islower() and " " not in query.strip()
                            else "")
        super().__init__(
            f"{query!r} is not a target identifier or a gene symbol, so nothing was "
            f"fetched.{lowercase_symbol}\n"
            "Give one of:\n"
            "  a gene symbol, like DPP4 or MYH7      (resolved through UniProt)\n"
            "  a ChEMBL target ID, like CHEMBL4657   "
            f"(search at {CHEMBL_SEARCH_URL})\n"
            "  a UniProt accession, like Q6V1X1      "
            f"(search at {UNIPROT_SEARCH_URL}?query={query.replace(' ', '+')})\n"
            "A UniProt accession works for both ChEMBL and BindingDB. Free text is "
            "refused on purpose: it can match several targets, and which one a search "
            "ranks first is not part of the dataset you would end up with.")


class UnknownGeneSymbol(LookupError):
    """A symbol that UniProt has no reviewed entry for in this organism."""

    def __init__(self, symbol: str, organism: str | int):
        self.symbol = symbol
        super().__init__(
            f"{symbol} is not a reviewed UniProt gene symbol for organism "
            f"{organism}, so nothing was fetched.\n"
            "That happens when the symbol has been withdrawn or renamed, when it "
            "belongs to another species, or when it is simply mistyped. Check it at "
            f"{UNIPROT_SEARCH_URL}?query={symbol} and pass the accession instead, or "
            "use --organism to name the species.")


class AmbiguousGeneSymbol(LookupError):
    """A symbol with more than one reviewed entry in one organism."""

    def __init__(self, symbol: str, entries: list[dict]):
        self.symbol = symbol
        self.entries = entries
        listing = "\n  ".join(
            f"{e['accession']}  {e['entry_name']}  {e['protein_name']}" for e in entries)
        super().__init__(
            f"{symbol} has {len(entries)} reviewed UniProt entries, so nothing was "
            f"fetched:\n  {listing}\n"
            "Pass the accession you mean to --target.")


class AmbiguousAccession(LookupError):
    """One accession mapped to more than one ChEMBL target."""

    def __init__(self, accession: str, candidates: list[Candidate]):
        self.accession = accession
        self.candidates = candidates
        listing = "\n  ".join(c.describe() for c in candidates)
        super().__init__(
            f"{accession} maps to {len(candidates)} ChEMBL targets, so nothing was "
            f"fetched:\n  {listing}\n"
            "Pass the ChEMBL target ID you mean to --target. The single protein and "
            "the protein-family entry hold different activity sets.")


def classify(query: str) -> str:
    """'chembl_target_id', 'uniprot_accession', 'gene_symbol', or 'name'."""
    q = query.strip()
    if CHEMBL_RE.match(q):
        return "chembl_target_id"
    if UNIPROT_RE.match(q.upper()):
        return "uniprot_accession"
    if (GENE_RE.match(q.upper()) and (q.isupper() or any(c.isdigit() for c in q))
            and not any(h in q.lower() for h in FAMILY_HINTS)):
        return "gene_symbol"
    return "name"


def require_identifier(query: str) -> str:
    """Return the kind of identifier, or raise NotAnIdentifier."""
    kind = classify(query)
    if kind == "name":
        raise NotAnIdentifier(query)
    return kind


def resolve_gene(uniprot_client, symbol: str, organism: str | int = 9606) -> dict:
    """One gene symbol to one reviewed UniProt entry, or a refusal."""
    entries = uniprot_client.by_gene(symbol, organism)
    if not entries:
        raise UnknownGeneSymbol(symbol, organism)
    if len(entries) > 1:
        raise AmbiguousGeneSymbol(symbol, entries)
    return entries[0]


def resolve_chembl(client, query: str, with_counts: bool = True,
                   uniprot_client=None, organism: str | int = 9606
                   ) -> list[Candidate]:
    """Resolve one identifier or gene symbol to the ChEMBL targets to fetch.

    A ChEMBL ID is returned as given. A gene symbol becomes an accession first.
    An accession is looked up, and more than one hit stops the run rather than
    picking one. `chain` on each candidate records the steps taken.
    """
    kind = require_identifier(query)
    chain = [query]
    if kind == "gene_symbol":
        if uniprot_client is None:
            from .sources.uniprot import UniProtClient

            uniprot_client = UniProtClient()
        entry = resolve_gene(uniprot_client, query, organism)
        chain.append(f"UniProt {entry['accession']} ({entry['entry_name']}, "
                     f"{entry['protein_name']})")
        try:
            found = resolve_chembl(client, entry["accession"], with_counts=with_counts)
        except LookupError as e:
            # say which symbol led here, so the accession in the message is not
            # a number the user has to trace back themselves
            raise LookupError(f"{query} resolved to {chain[-1]}, but then: {e}") from e
        return [c.with_chain(chain + [f"ChEMBL {c.chembl_id}"]) for c in found]
    if kind == "chembl_target_id":
        # a direct lookup only fills in the name, type and record count for the
        # listing; if it fails the identifier is still used as given
        target_id = query.upper()
        try:
            hits = client.search_targets(target_id, kind="chembl_target_id")
        except (FileNotFoundError, RuntimeError):
            hits = []
        count = client.activity_count(target_id) if with_counts else None
        if hits:
            h = hits[0]
            return [Candidate(chembl_id=target_id, pref_name=h.get("pref_name") or "",
                              target_type=h.get("target_type") or "",
                              organism=h.get("organism"),
                              accessions=h.get("accessions", ""), n_activities=count)]
        return [Candidate(chembl_id=target_id, n_activities=count)]

    hits = client.search_targets(query, kind="uniprot_accession")
    if not hits:
        raise LookupError(
            f"{query} is a well-formed UniProt accession but no ChEMBL target has it "
            "as a component. ChEMBL may hold no data for this protein. It can still "
            "be used with --bindingdb-file, which keys its targets by accession.")
    candidates = []
    for h in hits:
        count = client.activity_count(h["target_chembl_id"]) if with_counts else None
        candidates.append(Candidate(
            chembl_id=h["target_chembl_id"], pref_name=h.get("pref_name") or "",
            target_type=h.get("target_type") or "", organism=h.get("organism"),
            accessions=h.get("accessions", ""), n_activities=count))
    # most records first, so the listing opens with the target the literature used
    candidates.sort(key=lambda c: (c.n_activities is None, -(c.n_activities or 0)))
    if len(candidates) > 1:
        raise AmbiguousAccession(query, candidates)
    return candidates
