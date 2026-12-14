import pandas as pd
import pytest

from bioactfetch.cli import main


def test_fetch_then_filter_round_trip(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    assert main(["fetch", "--target", "CHEMBL4657", "CHEMBL4793",
                 "--fixtures", str(chembl_fixtures), "--out", str(out)]) == 0
    rec = pd.read_csv(out / "records.csv")
    comp = pd.read_csv(out / "compounds.csv")
    assert len(rec) == 120 and len(comp) == 120
    assert set(pd.read_csv(out / "assays.csv")["target_id"]) == {"CHEMBL4657", "CHEMBL4793"}
    assert "records retrieved: 120" in (out / "report.txt").read_text()

    out2 = tmp_path / "refilter"
    assert main(["filter", str(out / "records.csv"), "--out", str(out2)]) == 0
    comp2 = pd.read_csv(out2 / "compounds.csv")
    pd.testing.assert_frame_equal(
        comp.sort_values(["inchikey", "target_id"]).reset_index(drop=True),
        comp2.sort_values(["inchikey", "target_id"]).reset_index(drop=True))


def test_labels_are_written_and_thresholds_apply(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--out", str(out)])
    comp = pd.read_csv(out / "compounds.csv")
    active = comp[comp["activity_class"] == 1]
    assert (active["value_nm"] < 5000).all()
    assert (comp[comp["activity_class"] == 0]["value_nm"] >= 5000).all()
    out2 = tmp_path / "strict"
    main(["filter", str(out / "records.csv"), "--active-nm", "100", "--out", str(out2)])
    strict = pd.read_csv(out2 / "compounds.csv")
    assert strict["activity_class"].sum() < comp["activity_class"].sum()


def test_min_px_drops_upper_bounds(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4793", "--fixtures", str(chembl_fixtures),
          "--min-px", "6", "--out", str(out)])
    comp = pd.read_csv(out / "compounds.csv")
    assert (comp["px"] >= 6).all() and (comp["px_relation"] == "=").all()


def test_all_rdkit_adds_columns(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--all-rdkit", "--out", str(out)])
    comp = pd.read_csv(out / "compounds.csv")
    assert sum(c.startswith("rd_") for c in comp.columns) > 150


def test_missing_confidence_is_an_error(chembl_fixtures, tmp_path, capsys):
    rc = main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
               "--min-confidence", "9", "--out", str(tmp_path / "x")])
    assert rc == 2
    assert "confidence" in capsys.readouterr().err


def test_bindingdb_and_chembl_in_one_run(chembl_fixtures, bindingdb_file, tmp_path):
    out = tmp_path / "run"
    assert main(["fetch", "--target", "CHEMBL4657", "--bindingdb-file", str(bindingdb_file),
                 "--uniprot", "Q6V1X1", "Q86TI2", "--fixtures", str(chembl_fixtures),
                 "--out", str(out)]) == 0
    rec = pd.read_csv(out / "records.csv")
    assert set(rec["source"]) == {"ChEMBL", "BindingDB"}
    assert "BindingDB release: file bindingdb_sample.tsv" in (out / "report.txt").read_text()


def test_bindingdb_without_uniprot_is_refused(bindingdb_file, tmp_path):
    with pytest.raises(SystemExit):
        main(["fetch", "--bindingdb-file", str(bindingdb_file), "--out", str(tmp_path / "x")])


def test_target_shows_what_an_id_is(chembl_fixtures, capsys):
    assert main(["target", "CHEMBL4793", "--fixtures", str(chembl_fixtures)]) == 0
    out = capsys.readouterr().out
    assert "Dipeptidyl peptidase 9" in out and "1658 records" in out


def test_a_name_is_refused_with_where_to_look(chembl_fixtures, capsys):
    rc = main(["target", "peptidase inhibitors", "--fixtures", str(chembl_fixtures)])
    assert rc == 2
    err = capsys.readouterr().err
    assert "not a target identifier" in err
    assert "uniprot.org" in err and "CHEMBL4657" in err


def test_an_accession_with_two_targets_stops_the_run(chembl_fixtures, tmp_path, capsys):
    rc = main(["fetch", "--target", "Q6V1X1", "--fixtures", str(chembl_fixtures),
               "--out", str(tmp_path / "x")])
    assert rc == 2
    err = capsys.readouterr().err
    assert "maps to 2 ChEMBL targets" in err and "CHEMBL3885564" in err
    assert not (tmp_path / "x").exists()  # nothing was written


def test_an_accession_with_one_target_resolves(chembl_fixtures, tmp_path):
    assert main(["fetch", "--target", "Q86TI2", "--fixtures", str(chembl_fixtures),
                 "--out", str(tmp_path / "run")]) == 0
    rec = pd.read_csv(tmp_path / "run" / "records.csv")
    assert set(rec["target_id"]) == {"CHEMBL4793"}


def test_the_curation_log_is_written(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--min-px", "6", "--out", str(out)])
    log = pd.read_csv(out / "curation_log.csv")
    assert list(log["stage"])[:2] == ["retrieved", "structure"]
    assert "min_px" in set(log["stage"])
    assert log.iloc[0]["records_in"] == 60
    assert (out / "curation_log.txt").read_text().startswith("Curation log")


def test_alert_columns_are_present_and_can_be_switched_off(chembl_fixtures, tmp_path):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--out", str(out)])
    comp = pd.read_csv(out / "compounds.csv")
    assert {"pains_hits", "brenk_hits", "n_alerts", "alert_names"} <= set(comp.columns)
    bare = tmp_path / "bare"
    main(["fetch", "--target", "CHEMBL4657", "--fixtures", str(chembl_fixtures),
          "--no-alerts", "--out", str(bare)])
    assert "pains_hits" not in pd.read_csv(bare / "compounds.csv").columns
