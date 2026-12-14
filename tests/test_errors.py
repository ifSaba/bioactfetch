"""Every failure a user can cause should read as a sentence, not a traceback."""

from pathlib import Path

import pandas as pd
import pytest

from bioactfetch.cli import main


def _run(argv, capsys):
    code = main(argv)
    captured = capsys.readouterr()
    return code, captured.err + captured.out


def test_missing_input_file_names_the_folder(tmp_path, capsys):
    code, text = _run(["triage", str(tmp_path / "nothing" / "compounds.csv")], capsys)
    assert code == 2
    assert "no compounds table at" in text
    assert "does not exist either" in text


def test_a_wrong_but_existing_file_lists_what_is_there(chembl_fixtures, tmp_path, capsys):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--types", "IC50",
          "--fixtures", str(chembl_fixtures), "--out", str(out)])
    code, text = _run(["triage", str(out / "typo.csv")], capsys)
    assert code == 2
    assert "compounds.csv" in text and "records.csv" in text


def test_the_two_tables_are_told_apart(chembl_fixtures, tmp_path, capsys):
    out = tmp_path / "run"
    main(["fetch", "--target", "CHEMBL4657", "--types", "IC50",
          "--fixtures", str(chembl_fixtures), "--out", str(out)])
    code, text = _run(["triage", str(out / "records.csv")], capsys)
    assert code == 2
    assert "looks like a records.csv" in text

    code, text = _run(["literature", str(out / "compounds.csv")], capsys)
    assert code == 2
    assert "looks like a compounds.csv" in text


def test_an_empty_file(tmp_path, capsys):
    empty = tmp_path / "compounds.csv"
    empty.write_text("")
    code, text = _run(["triage", str(empty)], capsys)
    assert code == 2 and "is empty" in text

    header_only = tmp_path / "c2.csv"
    header_only.write_text("std_smiles,activity_class\n")
    code, text = _run(["triage", str(header_only)], capsys)
    assert code == 2 and "header but no rows" in text


def test_a_name_instead_of_an_identifier(tmp_path, capsys):
    code, text = _run(["fetch", "--target", "myosin protein",
                       "--out", str(tmp_path / "x")], capsys)
    assert code == 2
    assert "not a target identifier" in text and "uniprot.org" in text


def test_an_endpoint_that_is_not_a_concentration(tmp_path, capsys):
    code, text = _run(["fetch", "--target", "CHEMBL4657", "--types", "Inhibition",
                       "--out", str(tmp_path / "x")], capsys)
    assert code == 2
    assert "not a concentration endpoint" in text


def test_a_run_that_keeps_nothing_says_so(chembl_fixtures, tmp_path, capsys):
    """The fixture holds IC50 records only, so asking for Ki keeps nothing."""
    out = tmp_path / "x"
    code, text = _run(["fetch", "--target", "CHEMBL4657", "--types", "Ki",
                       "--fixtures", str(chembl_fixtures), "--out", str(out)], capsys)
    assert code == 0  # the run worked; the filters were simply too tight
    assert "Nothing survived the filters" in text
    assert "curation_log.txt" in text
    assert pd.read_csv(out / "records.csv").shape[0] == 60  # nothing was deleted


def test_a_broken_fixture_directory(tmp_path, capsys):
    code, text = _run(["fetch", "--target", "CHEMBL4657", "--fixtures", str(tmp_path),
                       "--out", str(tmp_path / "x")], capsys)
    assert code == 2
    assert "no fixture" in text


def test_a_bindingdb_file_without_an_accession(bindingdb_file, tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        main(["fetch", "--bindingdb-file", str(bindingdb_file),
              "--out", str(tmp_path / "x")])
    assert "UniProt accession" in str(e.value)


def test_an_extraction_sheet_missing_columns(tmp_path, capsys):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("name,value\n7b,38\n")
    code, text = _run(["literature-check", str(sheet)], capsys)
    assert code == 2
    assert "literature-template" in text  # it points at the template


def test_doctor_passes_on_this_install(capsys):
    code, text = _run(["doctor"], capsys)
    assert code == 0
    assert "Everything needed is working." in text
    assert "the network was not tested" in text


def test_doctor_checks_the_label_arithmetic(capsys):
    """The self-check must actually exercise curation, not just imports."""
    _, text = _run(["doctor"], capsys)
    assert "labels correct" in text
    assert "InChIKey" in text


def test_plots_without_matplotlib_says_how_to_get_it(monkeypatch, tmp_path):
    import builtins

    from bioactfetch.analyse import plots

    real_import = builtins.__import__

    def no_matplotlib(name, *args, **kwargs):
        if name == "matplotlib":
            raise ImportError("no matplotlib")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_matplotlib)
    with pytest.raises(ImportError, match=r"bioactfetch\[analysis\]"):
        plots._pyplot()


def test_output_directories_are_created(chembl_fixtures, tmp_path):
    deep = tmp_path / "a" / "b" / "c"
    assert main(["fetch", "--target", "CHEMBL4657", "--types", "IC50",
                 "--fixtures", str(chembl_fixtures), "--out", str(deep)]) == 0
    assert (deep / "compounds.csv").exists()
    assert pd.read_csv(deep / "compounds.csv").shape[0] > 0
