"""The curation log: counts that match the data, and a reason for every stage."""

import pandas as pd

from bioactfetch.curate import aggregate, build_records
from bioactfetch.curationlog import REASONS, build_log, compound_stage_rows
from bioactfetch.filters import Filters, apply_filters
from bioactfetch.sources.chembl import ChemblClient


def _log(chembl_fixtures, **filter_kwargs):
    raw = ChemblClient(fixtures=chembl_fixtures).fetch("CHEMBL4657")
    f = Filters(**filter_kwargs)
    records = apply_filters(build_records(raw), f)
    compounds = aggregate(records)
    return build_log(records, compounds, f), records, compounds, f


def test_counts_chain_from_stage_to_stage(chembl_fixtures):
    log, records, compounds, _ = _log(chembl_fixtures, types=["Ki"])
    assert log.iloc[0]["stage"] == "retrieved"
    assert log.iloc[0]["records_in"] == len(records)
    for previous, current in zip(log.itertuples(), log.iloc[1:].itertuples(),
                                 strict=False):
        if current.stage == "aggregate_replicates":
            continue
        assert current.records_in == previous.records_out
        assert current.records_out == current.records_in - current.records_dropped


def test_every_stage_carries_an_explanation(chembl_fixtures):
    log, *_ = _log(chembl_fixtures, types=["Ki"])
    assert (log["reason"].str.len() > 30).all()
    assert "measurement type" in log[log["stage"] == "endpoint"].iloc[0]["reason"]


def test_a_filter_the_user_did_not_use_is_left_out(chembl_fixtures):
    log, *_ = _log(chembl_fixtures)
    assert "organism" not in set(log["stage"])
    assert "structure" in set(log["stage"])  # always shown, even at zero


def test_compound_stages_are_appended(chembl_fixtures):
    _, records, compounds, _ = _log(chembl_fixtures)
    f = Filters(min_px=6, labelled_only=True)
    rows = compound_stage_rows(compounds, compounds, f)
    assert [r["stage"] for r in rows] == ["min_px", "labelled_only"]
    assert rows[0]["records_dropped"] > 0
    assert "upper bound" in rows[0]["reason"]


def test_every_filter_name_has_a_reason():
    from bioactfetch.filters import apply_filters as _  # noqa: F401
    for stage in ["structure", "endpoint", "no_px", "assay_type", "assay_type_missing",
                  "confidence", "organism", "validity_flag", "duplicate_flag", "year"]:
        assert stage in REASONS


def test_log_is_a_table_that_can_go_in_a_paper(chembl_fixtures, tmp_path):
    log, *_ = _log(chembl_fixtures, types=["IC50"])
    path = tmp_path / "curation_log.csv"
    log.to_csv(path, index=False)
    back = pd.read_csv(path)
    assert list(back.columns) == ["stage", "records_in", "records_out",
                                  "records_dropped", "compounds_out", "reason"]


def test_each_run_writes_its_own_log(chembl_fixtures, tmp_path):
    """A second run into one directory must not erase how the first was made."""
    from bioactfetch.cli import main

    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--out", str(out)])
    main(["fetch", "--target", "CHEMBL4793", "--types", "IC50", "--min-px", "5",
          "--fixtures", str(chembl_fixtures), "--out", str(out)])
    logs = sorted((out / "logs").glob("run_*.txt"))
    assert len(logs) == 2
    first = logs[0].read_text()
    assert "run id:" in first and "CHEMBL4657" in first
    assert "bioactfetch 0.1.0" in first and "ChEMBL fixture replay" in first
    index = (out / "runs.tsv").read_text().strip().split("\n")
    assert len(index) == 3  # header plus one line per run
    assert "min_px" in index[2]


def test_the_run_id_follows_the_settings():
    from bioactfetch.curationlog import run_id

    _, a = run_id({"types": ["IC50"]}, {"ChEMBL": "34"})
    _, b = run_id({"types": ["Ki"]}, {"ChEMBL": "34"})
    _, c = run_id({"types": ["IC50"]}, {"ChEMBL": "35"})
    assert a != b and a != c
    assert run_id({"types": ["IC50"]}, {"ChEMBL": "34"})[1] == a
