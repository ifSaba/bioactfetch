"""The literature table: the papers a dataset is made of."""

import pandas as pd
import pytest

from bioactfetch.cli import main
from bioactfetch.curate import build_records
from bioactfetch.filters import Filters, apply_filters
from bioactfetch.literature import as_text, literature_table
from bioactfetch.sources.chembl import ChemblClient


@pytest.fixture
def records(chembl_fixtures):
    client = ChemblClient(fixtures=chembl_fixtures)
    raw = client.fetch("CHEMBL4657") + client.fetch("CHEMBL4793")
    return apply_filters(build_records(raw), Filters(types=["IC50"]))


def test_one_row_per_document_with_counts(records):
    table = literature_table(records)
    assert len(table) == 5  # the fixture's records come from five papers
    assert table["n_records"].sum() == int((records["excluded_by"] == "").sum())
    assert table.iloc[0]["n_records"] >= table.iloc[-1]["n_records"]  # sorted
    assert (table["px_min"] <= table["px_max"]).all()


def test_journal_and_year_come_from_the_records(records):
    table = literature_table(records)
    row = table[table["document_id"] == "CHEMBL1141929"].iloc[0]
    assert row["journal"] == "J Med Chem" and row["year"] == 2005


def test_a_dominant_document_is_called_out(records):
    table = literature_table(records)
    text = as_text(table, enriched=False)
    assert "CHEMBL1139622" in text
    assert "at least half of a target's records" in text
    assert "--online" in text  # the enrichment is offered when it was not used


def test_enrichment_fills_the_reference_fields(records, chembl_fixtures):
    documents = ChemblClient(fixtures=chembl_fixtures).documents(["CHEMBL1139622"])
    table = literature_table(records, documents)
    row = table[table["document_id"] == "CHEMBL1139622"].iloc[0]
    assert row["doi"] and row["pubmed_id"]
    assert "--online" not in as_text(table, enriched=True)


def test_missing_document_metadata_leaves_blanks(records):
    table = literature_table(records, documents={})
    assert (table["title"] == "").all()
    assert table["n_records"].sum() > 0  # the counts do not depend on it


def test_empty_input():
    empty = pd.DataFrame(columns=["excluded_by", "document_id", "target_id", "journal",
                                  "year", "inchikey", "assay_id", "px", "px_relation"])
    assert literature_table(empty).empty
    assert "nothing to list" in as_text(literature_table(empty), enriched=False)


def test_cli_writes_both_files(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--types", "IC50",
          "--fixtures", str(chembl_fixtures), "--out", str(out)])
    assert main(["literature", str(out / "records.csv"), "--online",
                 "--fixtures", str(chembl_fixtures), "--out", str(out)]) == 0
    table = pd.read_csv(out / "literature.csv")
    assert table["pubmed_id"].notna().any()
    assert (out / "literature.txt").read_text().startswith("Source literature")
