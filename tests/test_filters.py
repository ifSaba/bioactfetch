import pandas as pd
import pytest

from bioactfetch.curate import build_records
from bioactfetch.filters import Filters, apply_filters


def _raw(**kw):
    base = {"source": "ChEMBL", "activity_id": 1, "molecule_id": "M", "target_id": "T",
            "target_name": "t", "organism": "Homo sapiens", "activity_type": "IC50",
            "relation_raw": "=", "value": 100, "units": "nM", "assay_id": "A",
            "assay_type": "B", "confidence_score": 9, "document_id": "D", "year": 2015,
            "data_validity_comment": None, "potential_duplicate": 0, "smiles": "CCO"}
    base.update(kw)
    return base


def _run(raws, **f):
    return apply_filters(build_records(raws), Filters(**f))["excluded_by"].tolist()


def test_each_filter_names_itself():
    raws = [
        _raw(),
        _raw(smiles="C1CC("),
        _raw(activity_type="Ki"),
        _raw(units="%"),
        _raw(assay_type="F"),
        _raw(confidence_score=8),
        _raw(organism="Rattus norvegicus"),
        _raw(data_validity_comment="Outside typical range"),
        _raw(potential_duplicate=1),
        _raw(year=1999),
    ]
    got = _run(raws, types=["IC50"], assay_types=["B"], min_confidence=9,
               organism="Homo sapiens", exclude_flagged=True, exclude_duplicates=True,
               min_year=2000)
    assert got == ["", "structure", "endpoint", "no_px", "assay_type", "confidence",
                   "organism", "validity_flag", "duplicate_flag", "year"]


def test_pic50_selects_ic50_records():
    got = _run([_raw(), _raw(activity_type="pIC50", value=7, units=None)], types=["pIC50"])
    assert got == ["", ""]


def test_min_confidence_without_scores_refuses():
    with pytest.raises(ValueError, match="confidence"):
        _run([_raw(confidence_score=None)], min_confidence=9)


def test_non_concentration_type_rejected():
    with pytest.raises(ValueError):
        Filters(types=["Inhibition"]).endpoints()


def test_nothing_is_deleted():
    df = apply_filters(build_records([_raw(), _raw(assay_type="F")]), Filters(assay_types=["B"]))
    assert isinstance(df, pd.DataFrame) and len(df) == 2


def test_records_without_an_assay_type_are_exempt():
    got = _run([_raw(assay_type=None), _raw(assay_type="F")], assay_types=["B"])
    assert got == ["", "assay_type"]


def test_require_assay_type_drops_them():
    got = _run([_raw(assay_type=None)], assay_types=["B"], require_assay_type=True)
    assert got == ["assay_type_missing"]
