"""The bioactfetch page: retrieve, curate, look, download.

Author: Saba Iftkhar. Created 2026-12-13.

Run it with `bioactfetch gui`, which is a wrapper around
`streamlit run .../gui/app.py`.

Layout, in the order the work happens:
  sidebar   the target identifier, the endpoints, the filters and the cut-offs
  tab 1     the curated compounds, with the run report
  tab 2     the curation log, which is the answer to "where did my rows go"
  tab 3     feature triage, with the descriptors it suggests dropping
  tab 4     fragment enrichment
  tab 5     the plots
  tab 6     literature: the papers behind the data, and the extraction sheet

Every tab calls the library directly. Nothing is computed here that the CLI
cannot compute, and every panel names the command that reproduces it.
"""

from __future__ import annotations

import io
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from bioactfetch import __version__
from bioactfetch.alerts import add_alerts
from bioactfetch.analyse import fragments as frag
from bioactfetch.analyse import model as baseline_model
from bioactfetch.analyse import plots as plot_module
from bioactfetch.analyse import triage
from bioactfetch.assays import assay_table
from bioactfetch.curate import aggregate, build_records, compound_filters
from bioactfetch.curationlog import as_text as log_as_text
from bioactfetch.curationlog import build_log, compound_stage_rows
from bioactfetch.filters import Filters
from bioactfetch.filters import apply_filters
from bioactfetch.labels import thresholds_from_args
from bioactfetch.literature import as_text as literature_as_text
from bioactfetch.literature import literature_table
from bioactfetch.report import make_report
from bioactfetch.resolve import NotAnIdentifier, resolve_chembl
from bioactfetch.sources.chembl import ChemblClient
from bioactfetch.sources.extracted import TEMPLATE_COLUMNS, TEMPLATE_ROWS, read_paper_table

st.set_page_config(page_title="bioactfetch", layout="wide")


def _download(label: str, frame: pd.DataFrame, name: str) -> None:
    """A download button for a table, so nothing has to be copied off the screen."""
    buffer = io.StringIO()
    frame.to_csv(buffer, index=False)
    st.download_button(label, buffer.getvalue(), file_name=name, mime="text/csv")


def sidebar() -> dict:
    """Collect every setting. The equivalent command is shown at the bottom."""
    st.sidebar.title("bioactfetch")
    st.sidebar.caption(f"version {__version__}")

    st.sidebar.subheader("Target")
    identifiers = st.sidebar.text_input(
        "ChEMBL target ID or UniProt accession", value="CHEMBL4657",
        help="One per line or separated by spaces. Names are refused: a name can "
             "match several targets and the choice would not be reproducible.")
    fixtures = st.sidebar.text_input(
        "Offline fixtures directory", value="",
        help="Leave empty to query ChEMBL. Set it to tests/fixtures/chembl to replay "
             "the recorded responses without network access.")

    st.sidebar.subheader("Measurements")
    types = st.sidebar.multiselect("Endpoints", ["IC50", "Ki", "Kd", "EC50"],
                                   default=["IC50"])
    assay_types = st.sidebar.multiselect(
        "ChEMBL assay types", ["B", "F", "A", "T", "P", "U"], default=["B"],
        help="B binding, F functional, A ADME, T toxicity")
    min_confidence = st.sidebar.slider("Minimum assay confidence score", 0, 9, 0)
    min_year = st.sidebar.number_input("Earliest document year", 1980, 2030, 1980)
    exclude_flagged = st.sidebar.checkbox("Drop records ChEMBL flagged", value=False)

    st.sidebar.subheader("Activity label")
    active_nm = st.sidebar.number_input("Active below (nM)", 1.0, 1e7, 5000.0, step=100.0)
    high_nm = st.sidebar.number_input("Highly active below (nM)", 1.0, 1e7, 2000.0,
                                      step=100.0)
    labelled_only = st.sidebar.checkbox(
        "Drop rows whose censored value leaves the label undetermined", value=False)

    st.sidebar.subheader("Paper values")
    uploaded = st.sidebar.file_uploader("Extraction sheet (CSV)", type=["csv", "tsv"])
    include_literature = st.sidebar.checkbox(
        "Let extracted values into the curated set", value=False,
        help="Off by default: a value read from a paper is kept apart from database "
             "records until it has been checked against the source.")

    settings = {
        "identifiers": [x for x in identifiers.replace(",", " ").split() if x],
        "fixtures": fixtures or None, "types": types, "assay_types": assay_types,
        "min_confidence": min_confidence or None,
        "min_year": int(min_year) if min_year > 1980 else None,
        "exclude_flagged": exclude_flagged, "active_nm": active_nm, "high_nm": high_nm,
        "labelled_only": labelled_only, "uploaded": uploaded,
        "include_literature": include_literature,
    }
    st.sidebar.subheader("The same run as a command")
    st.sidebar.code(_command(settings), language="bash")
    return settings


def _command(s: dict) -> str:
    """The CLI line that reproduces what the sidebar describes."""
    parts = ["bioactfetch fetch --target " + " ".join(s["identifiers"] or ["CHEMBL4657"])]
    if s["types"]:
        parts.append("--types " + " ".join(s["types"]))
    if s["assay_types"]:
        parts.append("--assay-type " + " ".join(s["assay_types"]))
    if s["min_confidence"]:
        parts.append(f"--min-confidence {s['min_confidence']}")
    if s["min_year"]:
        parts.append(f"--min-year {s['min_year']}")
    if s["exclude_flagged"]:
        parts.append("--exclude-flagged")
    if s["active_nm"] != 5000.0:
        parts.append(f"--active-nm {s['active_nm']:g}")
    if s["high_nm"] != 2000.0:
        parts.append(f"--high-nm {s['high_nm']:g}")
    if s["labelled_only"]:
        parts.append("--labelled-only")
    if s["include_literature"]:
        parts.append("--include-literature")
    if s["fixtures"]:
        parts.append(f"--fixtures {s['fixtures']}")
    return " \\\n  ".join(parts) + " \\\n  --out out"


@st.cache_data(show_spinner=False)
def run_curation(identifiers: tuple, fixtures: str | None, types: tuple,
                 assay_types: tuple, min_confidence: int | None, min_year: int | None,
                 exclude_flagged: bool, active_nm: float, high_nm: float,
                 labelled_only: bool, include_literature: bool,
                 paper_bytes: bytes | None):
    """Retrieve and curate. Cached on the settings, so a tab switch is instant."""
    client = ChemblClient(fixtures=fixtures)
    raw: list[dict] = []
    releases = {"ChEMBL": client.release()}
    resolved = []
    for item in identifiers:
        resolved.extend(resolve_chembl(client, item))
    server_types = list(types) + ["p" + t for t in types]
    for candidate in resolved:
        raw.extend(client.fetch(candidate.chembl_id, types=server_types))

    rejected = pd.DataFrame()
    if paper_bytes:
        path = Path(st.session_state["_paper_path"])
        path.write_bytes(paper_bytes)
        extracted, rejected, _mapping = read_paper_table(path)
        releases["literature"] = f"uploaded sheet, {len(extracted)} rows"
        raw.extend(extracted)

    filters = Filters(types=list(types), assay_types=list(assay_types) or None,
                      min_confidence=min_confidence, min_year=min_year,
                      exclude_flagged=exclude_flagged, labelled_only=labelled_only,
                      include_literature=include_literature)
    thresholds = thresholds_from_args(active_nm, high_nm)
    records = apply_filters(build_records(raw), filters)
    compounds = add_alerts(aggregate(records, thresholds=thresholds))
    log = build_log(records, compounds, filters)
    after = compound_filters(compounds, filters)
    extra = compound_stage_rows(compounds, after, filters)
    if extra:
        log = pd.concat([log, pd.DataFrame(extra)], ignore_index=True)
    params = {"targets": list(identifiers), **filters.as_dict(), **thresholds.as_dict()}
    report = make_report(records, after, params, releases, assay_table(records))
    return records, after, log, report, params, releases, rejected


def main() -> None:
    settings = sidebar()
    st.title("Bioactivity data for a target")
    st.caption("Retrieve from ChEMBL, standardise, label, and look at what you have. "
               "Every panel runs the same code as the command line.")

    if not settings["identifiers"]:
        st.info("Enter a ChEMBL target ID or a UniProt accession in the sidebar.")
        return

    paper_bytes = settings["uploaded"].getvalue() if settings["uploaded"] else None
    if paper_bytes:
        st.session_state.setdefault(
            "_paper_path",
            str(Path(tempfile.mkdtemp(prefix="bioactfetch_sheet_")) / "sheet.csv"))

    try:
        with st.spinner("Retrieving and curating"):
            records, compounds, log, report, params, releases, rejected = run_curation(
                tuple(settings["identifiers"]), settings["fixtures"],
                tuple(settings["types"]), tuple(settings["assay_types"]),
                settings["min_confidence"], settings["min_year"],
                settings["exclude_flagged"], settings["active_nm"], settings["high_nm"],
                settings["labelled_only"], settings["include_literature"], paper_bytes)
    except NotAnIdentifier as e:
        st.error(str(e))
        return
    except (LookupError, ValueError, RuntimeError) as e:
        # the library raises with its own explanation; show that rather than a trace
        st.error(str(e))
        return

    labelled = compounds["activity_class"].notna().sum() if not compounds.empty else 0
    columns = st.columns(4)
    columns[0].metric("records retrieved", len(records))
    columns[1].metric("compound rows", len(compounds))
    columns[2].metric("active (class 1)",
                      int(compounds["activity_class"].sum()) if labelled else 0)
    columns[3].metric("unique structures", records["inchikey"].nunique())

    tabs = st.tabs(["Compounds", "Curation log", "Feature triage", "Fragments",
                    "Plots", "Literature"])

    with tabs[0]:
        if compounds.empty:
            st.warning("Nothing survived the filters. The curation log says where the "
                       "records went.")
        else:
            st.dataframe(compounds, width="stretch", height=420)
            _download("Download compounds.csv", compounds, "compounds.csv")
            _download("Download records.csv", records, "records.csv")
            with st.expander("Run report"):
                st.code(report)

    with tabs[1]:
        st.dataframe(log, width="stretch")
        st.code(log_as_text(log, params))
        if not rejected.empty:
            st.subheader("Rows rejected from the extraction sheet")
            st.caption("A row without a DOI or PubMed ID and a table reference cannot "
                       "be checked against the paper, so it is not used.")
            st.dataframe(rejected, width="stretch")

    with tabs[2]:
        if compounds.empty:
            st.info("No compounds to triage.")
        else:
            text, tables = triage.report(compounds)
            st.code(text)
            for name, table in tables.items():
                with st.expander(name.replace("_", " ")):
                    st.dataframe(table, width="stretch")

    with tabs[3]:
        kind = st.selectbox("Fragmentation", ["brics", "murcko", "recap"])
        support = st.slider("Minimum support in the actives", 0.01, 0.5, 0.05)
        try:
            table = frag.enrichment(compounds, kind=kind, min_support=support)
            active = int((compounds["activity_class"] == 1).sum())
            inactive = int((compounds["activity_class"] == 0).sum())
            st.code(frag.as_text(table, kind, active, inactive))
            st.dataframe(table, width="stretch")
        except ValueError as e:
            st.warning(str(e))

    with tabs[4]:
        if compounds.empty:
            st.info("No compounds to plot.")
        else:
            # a temporary directory, so running the page does not scatter PNG
            # files through whatever folder it was started from
            directory = Path(st.session_state.setdefault(
                "_plot_dir", tempfile.mkdtemp(prefix="bioactfetch_plots_")))
            made = plot_module.all_plots(compounds, directory, settings["active_nm"])
            for path in made:
                st.image(str(path))
        st.divider()
        if st.button("Run the baseline classifier"):
            try:
                results, summary, importances = baseline_model.baseline(compounds)
                st.dataframe(results, width="stretch")
                st.code(baseline_model.as_text(
                    results, summary, importances,
                    len(triage.feature_columns(compounds))))
            except (ValueError, ImportError) as e:
                st.warning(str(e))

    with tabs[5]:
        table = literature_table(records)
        st.subheader("The papers this dataset is made of")
        st.dataframe(table, width="stretch")
        st.code(literature_as_text(table, enriched=False))
        st.divider()
        st.subheader("Reading values out of a paper")
        st.caption("Fill one row per measurement and upload it in the sidebar. Every "
                   "row needs the DOI or PubMed ID and the table it came from, so each "
                   "number can be checked against the source.")
        template = pd.DataFrame(TEMPLATE_ROWS, columns=TEMPLATE_COLUMNS)
        st.dataframe(template, width="stretch")
        _download("Download the extraction template", template,
                  "literature_template.csv")


if __name__ == "__main__":
    main()
