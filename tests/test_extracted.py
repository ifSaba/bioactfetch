"""Values read out of a paper: what is required, and what happens without it."""

import pandas as pd
import pytest

from bioactfetch.cli import main
from bioactfetch.curate import build_records
from bioactfetch.filters import Filters, apply_filters
from bioactfetch.sources.extracted import read_paper_table, write_template

HEADER = "compound,SMILES,target,type,value,unit,method,doi,table\n"
GOOD = "7b,N#C[C@@H]1CCCN1C(=O)CN,CHEMBL4657,IC50,38,nM,DPP8 AMC assay,10.1000/x,Table 2\n"


def _sheet(tmp_path, body, header=HEADER):
    path = tmp_path / "paper.csv"
    path.write_text(header + body)
    return path


def test_the_template_round_trips(tmp_path):
    path = write_template(tmp_path / "t.csv")
    records, rejected, mapping = read_paper_table(path)
    assert len(records) == 2 and rejected.empty
    assert set(mapping) >= {"compound_id", "smiles", "reference", "locator"}


def test_a_row_carries_its_reference_and_locator(tmp_path):
    records, _, _ = read_paper_table(_sheet(tmp_path, GOOD))
    row = records[0]
    assert row["source"] == "literature"
    assert row["document_id"] == "DOI:10.1000/x"
    assert row["assay_id"] == "DOI:10.1000/x:Table 2"
    assert "Table 2" in row["assay_description"]
    assert row["molecule_id"] == "7b"  # the label the paper uses


@pytest.mark.parametrize("body,reason", [
    ("7b,CCO,CHEMBL4657,IC50,38,nM,assay,,Table 2\n", "reference"),
    ("7b,CCO,CHEMBL4657,IC50,38,nM,assay,10.1000/x,\n", "locator"),
    ("7b,,CHEMBL4657,IC50,38,nM,assay,10.1000/x,Table 2\n", "smiles"),
    ("7b,CCO,CHEMBL4657,IC50,nd,nM,assay,10.1000/x,Table 2\n", "not a number"),
    ("7b,CCO,CHEMBL4657,IC50,38,nM,assay,see ref 14,Table 2\n", "neither a DOI"),
])
def test_an_uncheckable_row_is_rejected_with_the_reason(tmp_path, body, reason):
    records, rejected, _ = read_paper_table(_sheet(tmp_path, body))
    assert not records
    assert reason in rejected.iloc[0]["reason"]
    assert rejected.iloc[0]["row"] == 2  # the sheet's own line number


def test_a_pubmed_id_counts_as_a_reference(tmp_path):
    body = "7b,CCO,CHEMBL4657,IC50,38,nM,assay,PMID 15837283,Table 2\n"
    records, rejected, _ = read_paper_table(_sheet(tmp_path, body))
    assert rejected.empty and records[0]["document_id"] == "PMID15837283"


def test_a_censored_value_keeps_its_sign(tmp_path):
    records, _, _ = read_paper_table(
        _sheet(tmp_path, "7c,CCO,CHEMBL4657,IC50,>100000,nM,assay,10.1000/x,Table 2\n"))
    assert records[0]["relation_raw"] == ">" and records[0]["value"] == 100000


def test_a_separate_relation_column_is_read(tmp_path):
    header = "compound,SMILES,target,type,operator,value,unit,method,doi,table\n"
    body = "7c,CCO,CHEMBL4657,IC50,>,100000,nM,assay,10.1000/x,Table 2\n"
    records, _, _ = read_paper_table(_sheet(tmp_path, body, header))
    assert records[0]["relation_raw"] == ">"


def test_a_sheet_without_the_required_columns_says_which(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("name,value\n7b,38\n")
    with pytest.raises(ValueError, match="smiles"):
        read_paper_table(path)


def test_extracted_rows_stay_out_unless_opted_in(tmp_path):
    records, _, _ = read_paper_table(_sheet(tmp_path, GOOD))
    out = apply_filters(build_records(records), Filters(types=["IC50"]))
    assert out.iloc[0]["excluded_by"] == "literature_not_opted_in"
    opted = apply_filters(build_records(records),
                          Filters(types=["IC50"], include_literature=True))
    assert opted.iloc[0]["excluded_by"] == ""
    assert opted.iloc[0]["px"] == pytest.approx(7.42, abs=0.01)


def test_the_log_explains_why_they_were_held_back(chembl_fixtures, tmp_path):
    sheet = _sheet(tmp_path, GOOD)
    out = tmp_path / "run"
    assert main(["fetch", "--target", "CHEMBL4657", "--types", "IC50",
                 "--literature-file", str(sheet), "--fixtures", str(chembl_fixtures),
                 "--out", str(out)]) == 0
    log = pd.read_csv(out / "curation_log.csv")
    row = log[log["stage"] == "literature_not_opted_in"].iloc[0]
    assert row["records_dropped"] == 1
    assert "checked against the paper" in row["reason"]


def test_rejected_rows_are_written_next_to_the_output(chembl_fixtures, tmp_path):
    sheet = _sheet(tmp_path, GOOD + "9z,CCO,CHEMBL4657,IC50,38,nM,assay,,Table 2\n")
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--types", "IC50", "--literature-file",
          str(sheet), "--include-literature", "--fixtures", str(chembl_fixtures),
          "--out", str(out)])
    rejected = pd.read_csv(out / "literature_rejected.csv")
    assert rejected.iloc[0]["compound_id"] == "9z"
    records = pd.read_csv(out / "records.csv")
    assert (records["source"] == "literature").sum() == 1
