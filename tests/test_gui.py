"""The GUI renders and shows the same numbers the CLI does.

Streamlit's AppTest runs the page's script without a browser, so these are real
checks on the layout rather than on an import.
"""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = Path(__file__).parent.parent / "src" / "bioactfetch" / "gui" / "app.py"


@pytest.fixture
def app(chembl_fixtures):
    at = AppTest.from_file(str(APP), default_timeout=300)
    at.run()
    # the second sidebar text input is the fixtures directory, which keeps the
    # test offline
    at.sidebar.text_input[1].set_value(str(chembl_fixtures)).run()
    return at


def test_the_page_runs_offline_and_counts_match_the_library(app):
    assert not app.exception
    assert not app.error
    metrics = {m.label: m.value for m in app.metric}
    assert metrics["records retrieved"] == "60"
    assert metrics["compound rows"] == "60"
    assert int(metrics["active (class 1)"]) > 0


def test_every_tab_is_present(app):
    assert len(app.tabs) == 6
    assert len(app.dataframe) >= 6


def test_the_sidebar_shows_the_equivalent_command(app):
    sidebar_code = "\n".join(c.value for c in app.sidebar.code)
    assert "bioactfetch fetch --target CHEMBL4657" in sidebar_code
    assert "--types IC50" in sidebar_code
    assert "--fixtures" in sidebar_code


def test_the_literature_and_log_panels_have_content(app):
    text = "\n".join(c.value for c in app.code)
    assert "Curation log" in text
    assert "Source literature" in text
    assert "Feature triage" in text


def test_a_name_is_refused_in_the_page_too(chembl_fixtures):
    at = AppTest.from_file(str(APP), default_timeout=300)
    at.run()
    at.sidebar.text_input[0].set_value("peptidases").run()
    assert any("not a target identifier" in e.value for e in at.error)
