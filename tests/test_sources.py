"""Tests against the recorded ChEMBL responses and the synthetic BindingDB file."""

import pytest

from bioactfetch.curate import build_records, curate
from bioactfetch.filters import Filters
from bioactfetch.sources.bindingdb import BindingDbReader
from bioactfetch.sources.chembl import ChemblClient


def test_chembl_fixture_records(chembl_fixtures):
    c = ChemblClient(fixtures=chembl_fixtures)
    raw = c.fetch("CHEMBL4657") + c.fetch("CHEMBL4793")
    assert len(raw) == 120
    rec = build_records(raw)
    assert rec["inchikey"].nunique() == 77
    assert (rec["px_relation"] == "<").sum() == 65  # 21 DPP8 + 44 DPP9 '>' IC50 records
    # where ChEMBL computed pChEMBL, our pX agrees to its two-decimal rounding
    m = rec[rec["pchembl_value"].notna()]
    assert len(m) == 55
    assert (m["px"] - m["pchembl_value"].astype(float)).abs().max() < 0.006


def test_chembl_target_search_shows_family_entry(chembl_fixtures):
    hits = ChemblClient(fixtures=chembl_fixtures).search_targets("DPP8")
    assert {h["target_type"] for h in hits} == {"SINGLE PROTEIN", "PROTEIN FAMILY"}


def test_chembl_confidence_absent_offline(chembl_fixtures):
    raw = ChemblClient(fixtures=chembl_fixtures).fetch("CHEMBL4657")
    assert all(r["confidence_score"] is None for r in raw)


def test_bindingdb_reads_requested_accessions_only(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q6V1X1", "Q86TI2"])
    assert {r["target_id"] for r in raw} == {"Q6V1X1", "Q86TI2"}
    assert all(r["source"] == "BindingDB" for r in raw)


def test_bindingdb_splits_two_endpoints_in_one_row(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q6V1X1"])
    set1001 = [r for r in raw if r["activity_id"] == "1001"]
    assert {r["activity_type"] for r in set1001} == {"Ki", "IC50"}


def test_bindingdb_censored_cell(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q86TI2"])
    assert len(raw) == 1
    assert raw[0]["relation_raw"] == ">" and raw[0]["value"] == 100000.0


def test_bindingdb_type_filter(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q6V1X1"], types=["IC50"])
    assert {r["activity_type"] for r in raw} == {"IC50"}


def test_bindingdb_salt_collapses_and_bad_structures_excluded(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q6V1X1"], types=["IC50"])
    rec, comp = curate(raw, Filters(types=["IC50"]))
    excluded = dict(zip(rec["activity_id"], rec["excluded_by"], strict=False))
    assert excluded["1004"] == "structure"  # two drug-sized components
    assert excluded["1006"] == "structure"  # unparseable
    assert excluded["1001"] == "" and excluded["1003"] == ""
    # 38 nM and its 42 nM salt record are one compound, median 40 nM
    assert len(comp) == 1
    row = comp.iloc[0]
    assert row["n_records"] == 2 and row["value_nm"] == pytest.approx(40, abs=0.1)


def test_bindingdb_missing_column_names_itself(tmp_path):
    f = tmp_path / "bad.tsv"
    f.write_text("Ligand SMILES\tIC50 (nM)\nCCO\t10\n")
    with pytest.raises(ValueError, match="uniprot"):
        BindingDbReader(f).fetch(["Q6V1X1"])


def test_chembl_and_bindingdb_combine(chembl_fixtures, bindingdb_file):
    raw = ChemblClient(fixtures=chembl_fixtures).fetch("CHEMBL4657")
    raw += BindingDbReader(bindingdb_file).fetch(["Q6V1X1"])
    rec, comp = curate(raw, Filters())
    assert set(rec["source"]) == {"ChEMBL", "BindingDB"}
    # the BindingDB test ligand is the same structure as a ChEMBL record, but the
    # two targets are keyed differently, so they stay as separate compound rows
    assert set(comp["target_id"]) == {"CHEMBL4657", "Q6V1X1"}


def test_bindingdb_check_names_every_matched_column(bindingdb_file):
    from bioactfetch.sources.bindingdb import inspect

    text = inspect(bindingdb_file)
    assert "UniProt (SwissProt) Primary ID of Target Chain" in text
    assert "'IC50 (nM)'" in text
    assert "Q6V1X1" in text  # a parsed sample row
    assert "MISSING" not in text


def test_bindingdb_check_says_what_is_missing(tmp_path):
    from bioactfetch.sources.bindingdb import inspect

    bad = tmp_path / "bad.tsv"
    bad.write_text("Ligand SMILES\tFoo\nCCO\t1\n")
    text = inspect(bad)
    assert "MISSING" in text and "NONE FOUND" in text
    assert "cannot be read as it stands" in text
