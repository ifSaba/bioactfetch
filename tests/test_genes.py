"""Gene symbols as target input: resolved, never guessed."""

import pandas as pd
import pytest

from bioactfetch.cli import main
from bioactfetch.resolve import (
    AmbiguousGeneSymbol,
    NotAnIdentifier,
    UnknownGeneSymbol,
    classify,
    resolve_chembl,
    resolve_gene,
)
from bioactfetch.sources.chembl import ChemblClient
from bioactfetch.sources.uniprot import UniProtClient


@pytest.fixture
def clients(chembl_fixtures):
    return ChemblClient(fixtures=chembl_fixtures), UniProtClient(fixtures=chembl_fixtures)


@pytest.mark.parametrize("query,kind", [
    ("DPP4", "gene_symbol"),
    ("MYH7", "gene_symbol"),
    ("TP53", "gene_symbol"),
    ("KRAS", "gene_symbol"),
    ("dpp4", "gene_symbol"),          # lowercase with a digit is still a symbol
    ("HLA-A", "gene_symbol"),
    ("CHEMBL4657", "chembl_target_id"),
    ("Q6V1X1", "uniprot_accession"),
    ("kras", "name"),                 # lowercase letters only: ambiguous with a word
    ("peptidases", "name"),
    ("peptidase inhibitors", "name"),
    ("myosin protein", "name"),
])
def test_classify(query, kind):
    assert classify(query) == kind


def test_the_uniprot_query_is_exact_and_reviewed(clients):
    """The client must not fall back to a looser search."""
    _, uniprot = clients
    entry = resolve_gene(uniprot, "DPP4")
    assert entry["accession"] == "P27487"
    assert entry["entry_name"] == "DPP4_HUMAN"
    assert entry["protein_name"] == "Dipeptidyl peptidase 4"
    assert "CD26" in entry["synonyms"]


def test_a_symbol_resolves_to_a_chembl_target_with_its_chain(clients):
    chembl, uniprot = clients
    found = resolve_chembl(chembl, "DPP4", uniprot_client=uniprot)
    assert [c.chembl_id for c in found] == ["CHEMBL284"]
    chain = found[0].describe_chain()
    assert chain == ("DPP4 -> UniProt P27487 (DPP4_HUMAN, Dipeptidyl peptidase 4) "
                     "-> ChEMBL CHEMBL284")


def test_an_unknown_symbol_is_refused_not_guessed(clients):
    chembl, uniprot = clients
    with pytest.raises(UnknownGeneSymbol) as e:
        resolve_chembl(chembl, "NOTAGENE123", uniprot_client=uniprot)
    message = str(e.value)
    assert "withdrawn or renamed" in message
    assert "--organism" in message


def test_two_reviewed_entries_stop_the_run(clients):
    chembl, uniprot = clients
    with pytest.raises(AmbiguousGeneSymbol) as e:
        resolve_chembl(chembl, "TWOWAY", uniprot_client=uniprot)
    assert "P12883" in str(e.value) and "P27487" in str(e.value)


def test_a_symbol_with_no_chembl_target_names_the_symbol(clients):
    """MYH7 is a real gene with a real accession and no ChEMBL target here."""
    chembl, uniprot = clients
    with pytest.raises(LookupError) as e:
        resolve_chembl(chembl, "MYH7", uniprot_client=uniprot)
    message = str(e.value)
    assert message.startswith("MYH7 resolved to UniProt P12883")
    assert "no ChEMBL target" in message


def test_free_text_is_still_refused_and_the_message_mentions_symbols():
    with pytest.raises(NotAnIdentifier) as e:
        resolve_chembl(None, "peptidase inhibitors")
    message = str(e.value)
    assert "a gene symbol, like DPP4 or MYH7" in message
    assert "uniprot.org" in message


def test_a_lowercase_word_is_told_to_use_capitals():
    with pytest.raises(NotAnIdentifier) as e:
        resolve_chembl(None, "kras")
    assert "write it in capitals" in str(e.value)


def test_fetch_by_symbol_records_the_chain(chembl_fixtures, tmp_path, capsys):
    out = tmp_path / "run"
    assert main(["fetch", "--target", "DPP4", "--types", "IC50",
                 "--fixtures", str(chembl_fixtures), "--out", str(out)]) == 0
    err = capsys.readouterr().err
    assert "resolved DPP4 -> UniProt P27487" in err
    records = pd.read_csv(out / "records.csv")
    assert set(records["target_id"]) == {"CHEMBL284"}
    log = (out / "curation_log.txt").read_text()
    assert "DPP4 -> UniProt P27487" in log  # the chain is part of the run record


def test_target_command_prints_the_chain(chembl_fixtures, capsys):
    assert main(["target", "DPP4", "--fixtures", str(chembl_fixtures)]) == 0
    out = capsys.readouterr().out
    assert "DPP4 -> UniProt P27487" in out
    assert "CHEMBL284" in out and "11542 records" in out
