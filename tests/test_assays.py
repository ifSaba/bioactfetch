from bioactfetch.assays import assay_table
from bioactfetch.curate import build_records
from bioactfetch.filters import Filters, apply_filters
from bioactfetch.sources.bindingdb import BindingDbReader
from bioactfetch.sources.chembl import ChemblClient


def test_chembl_assays_are_listed_per_target(chembl_fixtures):
    c = ChemblClient(fixtures=chembl_fixtures)
    raw = c.fetch("CHEMBL4657") + c.fetch("CHEMBL4793")
    tab = assay_table(apply_filters(build_records(raw), Filters()))
    assert len(tab) == 8  # four assays per target in the fixture
    assert set(tab["target_id"]) == {"CHEMBL4657", "CHEMBL4793"}
    assert tab["n_records"].sum() == 120
    assert (tab["assay_type"] == "B").all()
    assert tab["assay_description"].str.len().gt(0).all()
    assert (tab["px_min"] <= tab["px_max"]).all()


def test_bindingdb_rows_grouped_by_document(bindingdb_file):
    raw = BindingDbReader(bindingdb_file).fetch(["Q6V1X1", "Q86TI2"])
    tab = assay_table(apply_filters(build_records(raw), Filters()))
    assert all(a.startswith("BindingDB:") for a in tab["assay_id"])


def test_excluded_records_are_not_counted(chembl_fixtures):
    raw = ChemblClient(fixtures=chembl_fixtures).fetch("CHEMBL4657")
    rec = apply_filters(build_records(raw), Filters(types=["Ki"]))
    assert assay_table(rec).empty
