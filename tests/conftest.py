from pathlib import Path

import pytest

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def chembl_fixtures():
    return FIX / "chembl"


@pytest.fixture
def bindingdb_file():
    return FIX / "bindingdb" / "bindingdb_sample.tsv"
