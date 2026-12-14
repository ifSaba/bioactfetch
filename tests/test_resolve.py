"""The identifier rules: what is accepted, and what the refusal says."""

import pytest

from bioactfetch.resolve import (
    AmbiguousAccession,
    NotAnIdentifier,
    classify,
    require_identifier,
    resolve_chembl,
)
from bioactfetch.sources.chembl import ChemblClient


@pytest.mark.parametrize("query,kind", [
    ("CHEMBL4657", "chembl_target_id"),
    ("chembl284", "chembl_target_id"),
    ("Q6V1X1", "uniprot_accession"),
    ("P27487", "uniprot_accession"),
    ("DPP8", "gene_symbol"),
    ("peptidases", "name"),
    ("myosin protein", "name"),
    ("", "name"),
])
def test_classify(query, kind):
    assert classify(query) == kind


def test_a_gene_symbol_is_not_treated_as_free_text():
    """Symbols were refused before 2026-12-13; they now resolve through UniProt."""
    assert classify("DPP8") == "gene_symbol"


def test_a_name_is_refused_with_both_search_pages():
    with pytest.raises(NotAnIdentifier) as e:
        require_identifier("peptidase inhibitors")
    message = str(e.value)
    assert "ebi.ac.uk/chembl" in message
    assert "uniprot.org" in message
    assert "peptidase+inhibitors" in message  # the query is carried into the link


def test_chembl_id_resolves_to_itself(chembl_fixtures):
    found = resolve_chembl(ChemblClient(fixtures=chembl_fixtures), "CHEMBL4793")
    assert [c.chembl_id for c in found] == ["CHEMBL4793"]
    assert found[0].n_activities == 1658  # read from the fixture's page_meta


def test_accession_with_one_target(chembl_fixtures):
    found = resolve_chembl(ChemblClient(fixtures=chembl_fixtures), "Q86TI2")
    assert [c.chembl_id for c in found] == ["CHEMBL4793"]


def test_accession_with_two_targets_refuses_and_lists_both(chembl_fixtures):
    with pytest.raises(AmbiguousAccession) as e:
        resolve_chembl(ChemblClient(fixtures=chembl_fixtures), "Q6V1X1")
    message = str(e.value)
    assert "CHEMBL4657" in message and "CHEMBL3885564" in message
    assert "PROTEIN FAMILY" in message
    # the one with more records is listed first
    assert message.index("CHEMBL4657") < message.index("CHEMBL3885564")
