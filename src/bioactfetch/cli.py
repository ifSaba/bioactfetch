"""Command line interface.

Author: Saba Iftkhar. Created 2026-12-11.

Curation stage:
  bioactfetch targets DPP8                      list the ChEMBL targets a name matches
  bioactfetch fetch --target CHEMBL4657 ...     retrieve, curate, label, describe
  bioactfetch filter out/records.csv ...        re-filter and re-label, no network
  bioactfetch bindingdb-check FILE.tsv          check a BindingDB download reads

Analysis stage, all of it reading a compounds.csv the curation stage wrote:
  bioactfetch triage out/compounds.csv          which descriptors to think about dropping
  bioactfetch fragments out/compounds.csv       substructures enriched in the actives
  bioactfetch model out/compounds.csv           baseline classifier on a scaffold split
  bioactfetch plots out/compounds.csv           PCA, correlation, distributions

A fetch writes records.csv (every record retrieved, with the filter that
excluded it), compounds.csv (one row per compound, target and endpoint, with
descriptors, alerts and labels), assays.csv (which experiments the numbers came
from), curation_log.txt and curation_log.csv (what each stage dropped and why),
and report.txt.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .alerts import add_alerts
from .analyse import fragments as frag
from .analyse import model as baseline_model
from .analyse import plots as plot_module
from .analyse import triage
from .assays import assay_table
from .curate import aggregate, build_records, compound_filters
from .filters import Filters, apply_filters, kept_mask
from .labels import thresholds_from_args
from .literature import as_text as literature_as_text
from .literature import literature_table
from .curationlog import build_log, compound_stage_rows, write_run
from .doctor import run as run_doctor
from .report import make_report
from .resolve import require_identifier, resolve_chembl
from .sources.bindingdb import BindingDbReader, inspect as inspect_bindingdb
from .sources.chembl import ChemblClient
from .sources.uniprot import UniProtClient
from .sources.extracted import read_paper_table, write_template


def _add_common_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("filters")
    g.add_argument("--types", nargs="+", default=["IC50", "Ki", "Kd", "EC50"],
                   help="endpoints to keep (default: IC50 Ki Kd EC50). pIC50 is the same as IC50")
    g.add_argument("--assay-type", nargs="+", dest="assay_types",
                   help="ChEMBL assay types to keep: B binding, F functional, A ADME, T tox")
    g.add_argument("--require-assay-type", action="store_true",
                   help="with --assay-type, also drop records from sources that report no "
                        "assay type (BindingDB reports none)")
    g.add_argument("--min-confidence", type=int,
                   help="minimum ChEMBL assay confidence score (9 = direct single protein)")
    g.add_argument("--organism", help='keep one target organism, e.g. "Homo sapiens"')
    g.add_argument("--exclude-flagged", action="store_true",
                   help="drop records with a ChEMBL data_validity_comment")
    g.add_argument("--exclude-duplicates", action="store_true",
                   help="drop records ChEMBL marks potential_duplicate")
    g.add_argument("--min-year", type=int, help="drop records from documents before this year")
    g.add_argument("--min-px", type=float,
                   help="keep compound rows with pX >= this (a '<' bound never passes)")
    g.add_argument("--include-literature", action="store_true",
                   help="let values read from a paper (--literature-file) into the "
                        "curated set. Without it they are retrieved, standardised and "
                        "logged, but excluded")
    g.add_argument("--labelled-only", action="store_true",
                   help="drop compound rows whose censored value leaves the label undetermined")
    lab = p.add_argument_group("activity labels")
    lab.add_argument("--active-nm", type=float, default=5000.0,
                     help="below this concentration a compound is class 1 (default: 5000 nM)")
    lab.add_argument("--high-nm", type=float, default=None,
                     help="below this it is banded highly_active (default: 2000 nM, or "
                          "--active-nm when that is lower)")
    p.add_argument("--all-rdkit", action="store_true",
                   help="add every RDKit 2D descriptor (about 210 columns)")
    p.add_argument("--no-alerts", action="store_true",
                   help="skip the PAINS, Brenk and NIH alert columns")


def _filters(a) -> Filters:
    return Filters(types=a.types, assay_types=a.assay_types, min_confidence=a.min_confidence,
                   organism=a.organism, exclude_flagged=a.exclude_flagged,
                   exclude_duplicates=a.exclude_duplicates, min_year=a.min_year,
                   min_px=a.min_px, labelled_only=a.labelled_only,
                   require_assay_type=a.require_assay_type,
                   include_literature=a.include_literature)


def _curate_and_write(out: Path, raw_records, f: Filters, thresholds, a, params: dict,
                      releases: dict) -> None:
    """The shared tail of `fetch` and `filter`: curate, log, describe, write.

    Kept in one place so that the two commands cannot drift apart in what they
    write or in the order they apply things.
    """
    records = apply_filters(raw_records, f)
    compounds = aggregate(records, all_rdkit=a.all_rdkit, thresholds=thresholds)
    if not a.no_alerts and not compounds.empty:
        compounds = add_alerts(compounds)
    # the log is built before the compound-level filters, then extended with them,
    # so that every stage appears in the order it ran
    log = build_log(records, compounds, f)
    after = compound_filters(compounds, f)
    extra = compound_stage_rows(compounds, after, f)
    if extra:
        log = pd.concat([log, pd.DataFrame(extra)], ignore_index=True)
    compounds = after
    assays = assay_table(records)
    report = make_report(records, compounds, params, releases, assays)

    out.mkdir(parents=True, exist_ok=True)
    records.to_csv(out / "records.csv", index=False, float_format="%.10g")
    compounds.to_csv(out / "compounds.csv", index=False)
    assays.to_csv(out / "assays.csv", index=False)
    # the log goes to a per-run file as well as the fixed name, so a second run
    # into the same directory cannot erase how the first one was made
    log_text_path, _ = write_run(out, log, params, releases)
    if compounds.empty:
        print("\nNothing survived the filters: compounds.csv has a header and no rows.\n"
              f"The curation log in {out}/curation_log.txt says which stage removed "
              "what. Loosening --types, --assay-type or --min-confidence is the usual "
              "fix.", file=sys.stderr)
    (out / "report.txt").write_text(report)
    print(report)
    print(log_text_path.read_text())
    print(f"wrote {out}/records.csv, compounds.csv, assays.csv, report.txt, "
          f"curation_log.txt and .csv, {log_text_path.relative_to(out)} "
          f"(this run's own log), runs.tsv")


def cmd_target(a) -> int:
    """Show what one identifier or gene symbol resolves to, fetching nothing."""
    client = ChemblClient(fixtures=a.fixtures)
    found = resolve_chembl(client, a.identifier,
                           uniprot_client=UniProtClient(fixtures=a.fixtures),
                           organism=a.organism)
    for c in found:
        if c.chain:
            print(c.describe_chain())
        print(c.describe())
    print("\nFetch it with: bioactfetch fetch --target "
          + " ".join(c.chembl_id for c in found) + " --out out")
    return 0


def cmd_bindingdb_check(a) -> int:
    """Show which columns of a BindingDB file the reader matched."""
    print(inspect_bindingdb(a.file, rows=a.rows))
    return 0


def cmd_fetch(a) -> int:
    f = _filters(a)
    thresholds = thresholds_from_args(a.active_nm, a.high_nm)
    # check what can be checked without the network first, so a typo fails in a
    # second rather than after a download
    endpoints = sorted(f.endpoints() or [])
    for item in (a.target or []) + (a.uniprot or []):
        require_identifier(item)
    raw: list[dict] = []
    releases: dict[str, str] = {}
    chains: list[str] = []
    if not a.target and not a.bindingdb_file:
        sys.exit("give --target CHEMBL4657 (or a UniProt accession), and/or "
                 "--bindingdb-file FILE --uniprot ACCESSION")

    if a.target:
        client = ChemblClient(fixtures=a.fixtures, save_raw=a.save_raw)
        releases["ChEMBL"] = client.release()
        # resolve every identifier first, so that a bad one stops the run before
        # any data is downloaded
        uniprot = UniProtClient(fixtures=a.fixtures, save_raw=a.save_raw)
        resolved = []
        for item in a.target:
            resolved.extend(resolve_chembl(client, item, uniprot_client=uniprot,
                                           organism=a.gene_organism))
        chains = [c.describe_chain() for c in resolved if c.chain]
        for line in chains:
            # the chain goes on screen and into the run log, so which target a
            # symbol became is part of the record
            print(f"resolved {line}", file=sys.stderr)
        # ChEMBL stores a pIC50 record under its p-form, so ask for both
        server_types = endpoints + ["p" + b for b in endpoints]
        for c in resolved:
            rows = client.fetch(c.chembl_id, types=server_types, max_records=a.max_records)
            print(f"ChEMBL {c.chembl_id}: {len(rows)} records", file=sys.stderr)
            raw.extend(rows)

    if a.bindingdb_file:
        if not a.uniprot:
            sys.exit("--bindingdb-file needs --uniprot ACCESSION: BindingDB keys its "
                     "target chains by UniProt accession and has no target ID of its own")
        reader = BindingDbReader(a.bindingdb_file)
        releases["BindingDB"] = f"file {Path(a.bindingdb_file).name}"
        rows = reader.fetch(a.uniprot, types=endpoints, max_records=a.max_records)
        print(f"BindingDB {','.join(a.uniprot)}: {len(rows)} records", file=sys.stderr)
        raw.extend(rows)

    if a.literature_file:
        extracted, rejected, mapping = read_paper_table(a.literature_file)
        print(f"literature {Path(a.literature_file).name}: {len(extracted)} rows read, "
              f"{len(rejected)} rejected", file=sys.stderr)
        if not rejected.empty:
            # every rejected row is written out with its reason: a silently
            # missing compound is worse than a noisy one
            rejected_path = Path(a.out) / "literature_rejected.csv"
            rejected_path.parent.mkdir(parents=True, exist_ok=True)
            rejected.to_csv(rejected_path, index=False)
            print(f"  rejected rows written to {rejected_path}", file=sys.stderr)
        releases["literature"] = (f"file {Path(a.literature_file).name}, "
                                  f"{len(extracted)} rows"
                                  + ("" if a.include_literature else ", not opted in"))
        raw.extend(extracted)

    if not raw:
        asked = ", ".join(a.target or a.uniprot or [])
        raise ValueError(
            f"no records came back for {asked} with endpoints "
            f"{' '.join(a.types)}. Either ChEMBL holds no activity of those types "
            "for this target, or the identifier names a target with no data. "
            "Check what it has with: bioactfetch target " + (asked.split(", ")[0]
                                                             or "CHEMBL4657"))
    params = {"targets": a.target, "uniprot": a.uniprot, **f.as_dict(),
              **thresholds.as_dict()}
    if a.target and chains:
        params["resolved"] = chains
    _curate_and_write(Path(a.out), build_records(raw, tautomers=a.tautomers), f,
                      thresholds, a, params, releases)
    return 0


def cmd_filter(a) -> int:
    f = _filters(a)
    thresholds = thresholds_from_args(a.active_nm, a.high_nm)
    params = {"input": str(a.records), **f.as_dict(), **thresholds.as_dict()}
    _curate_and_write(Path(a.out), pd.read_csv(a.records), f, thresholds, a, params,
                      {"input": "re-filtered from an earlier run"})
    return 0


# ---------------------------------------------------------------- analysis stage

def _read_csv(path: Path, what: str) -> pd.DataFrame:
    """Read a CSV the user named, and say plainly when it is not there.

    pandas raises FileNotFoundError with the path alone, which does not tell
    someone who mistyped an output directory what to do next.
    """
    path = Path(path)
    if not path.exists():
        hint = ""
        if path.parent.exists():
            siblings = sorted(p.name for p in path.parent.glob("*.csv"))
            if siblings:
                hint = f" That folder holds: {', '.join(siblings)}."
        else:
            hint = (f" The folder {path.parent} does not exist either; run "
                    "`bioactfetch fetch ... --out " f"{path.parent}` first.")
        raise FileNotFoundError(f"no {what} at {path}.{hint}")
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError as e:
        raise ValueError(f"{path} is empty, so there is no {what} to read. "
                         "Re-run the fetch that was meant to write it.") from e
    if df.empty:
        raise ValueError(f"{path} has a header but no rows. The run that wrote it "
                         "kept nothing: read its curation log to see which stage "
                         "removed everything.")
    return df


def _read_compounds(path: Path) -> pd.DataFrame:
    df = _read_csv(path, "compounds table")
    missing = {"std_smiles", "activity_class"} - set(df.columns)
    if missing:
        likely = ("That looks like a records.csv. The analysis commands take "
                  "compounds.csv, which is the one with one row per compound."
                  if "excluded_by" in df.columns else
                  "It should be a compounds.csv written by `bioactfetch fetch`.")
        raise ValueError(f"{path} has no {' or '.join(sorted(missing))} column. {likely}")
    return df


def cmd_gui(a) -> int:
    """Start the Streamlit page, which calls the same library code as the CLI."""
    try:
        from streamlit.web import cli as streamlit_cli
    except ImportError as e:
        raise ImportError("the GUI needs Streamlit: pip install 'bioactfetch[gui]'") from e
    app = Path(__file__).parent / "gui" / "app.py"
    argv = ["streamlit", "run", str(app), "--server.port", str(a.port)]
    if a.no_browser:
        argv += ["--server.headless", "true"]
    sys.argv = argv
    return streamlit_cli.main(standalone_mode=False) or 0


def cmd_literature_template(a) -> int:
    """Write the extraction sheet the literature reader expects."""
    path = write_template(a.path)
    print(f"wrote {path}\n\nFill one row per measurement. Every row needs the DOI or "
          "PubMed ID and the table it came from, or it is rejected, so each number can "
          "be checked against the paper.\nThen: bioactfetch fetch --literature-file "
          f"{path} --include-literature --out out")
    return 0


def cmd_literature_check(a) -> int:
    """Validate an extraction sheet without fetching anything."""
    records, rejected, mapping = read_paper_table(a.path)
    print(f"{Path(a.path).name}: {len(records)} rows usable, {len(rejected)} rejected")
    print("\ncolumn mapping")
    for field, column in mapping.items():
        print(f"  {field:<14} {column}")
    if not rejected.empty:
        print("\nrejected rows")
        print(rejected.to_string(index=False))
    if records:
        print("\nfirst usable row as it will be read")
        for key in ("molecule_id", "target_id", "activity_type", "relation_raw",
                    "value", "units", "document_id", "assay_id"):
            print(f"  {key:<14} {records[0][key]}")
    return 0 if records else 1


def cmd_literature(a) -> int:
    """List the papers behind a curated dataset."""
    records = _read_csv(a.records, "records table")
    if "excluded_by" not in records.columns:
        likely = ("That looks like a compounds.csv. This command takes records.csv, "
                  "which is the one with every retrieved record."
                  if "activity_class" in records.columns else
                  "It should be a records.csv written by `bioactfetch fetch`.")
        raise ValueError(f"{a.records} has no excluded_by column. {likely}")
    documents = {}
    if a.online:
        # only the documents that survived the filters are looked up
        kept = records[kept_mask(records)]
        ids = sorted({str(d) for d in kept["document_id"].dropna()
                      if str(d).startswith("CHEMBL")})
        documents = ChemblClient(fixtures=a.fixtures).documents(ids)
    table = literature_table(records, documents)
    text = literature_as_text(table, enriched=bool(documents))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "literature.csv", index=False)
    (out / "literature.txt").write_text(text)
    print(text)
    print(f"wrote {out}/literature.csv and literature.txt")
    return 0


def cmd_triage(a) -> int:
    df = _read_compounds(a.compounds)
    text, tables = triage.report(df, corr_cutoff=a.corr_cutoff, dominance=a.dominance)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    (out / "triage.txt").write_text(text)
    print(text)
    print(f"wrote {out}/triage.txt and three CSV files")
    return 0


def cmd_fragments(a) -> int:
    df = _read_compounds(a.compounds)
    table = frag.enrichment(df, kind=a.fragments, min_support=a.min_support,
                            max_inactive_support=a.max_inactive_support,
                            min_atoms=a.min_fragment_atoms)
    labelled = df[df["activity_class"].notna()]
    text = frag.as_text(table, a.fragments, int((labelled["activity_class"] == 1).sum()),
                        int((labelled["activity_class"] == 0).sum()))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / f"fragments_{a.fragments}.csv", index=False)
    (out / f"fragments_{a.fragments}.txt").write_text(text)
    print(text)
    print(f"wrote {out}/fragments_{a.fragments}.csv and .txt")
    return 0


def cmd_model(a) -> int:
    df = _read_compounds(a.compounds)
    results, summary, importances = baseline_model.baseline(
        df, test_fraction=a.test_fraction, seed=a.seed)
    features = len(triage.feature_columns(df))
    text = baseline_model.as_text(results, summary, importances, features)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out / "baseline_metrics.csv", index=False)
    (out / "baseline_model.txt").write_text(text)
    print(text)
    print(f"wrote {out}/baseline_metrics.csv and baseline_model.txt")
    return 0


def cmd_plots(a) -> int:
    df = _read_compounds(a.compounds)
    made = plot_module.all_plots(df, Path(a.out), active_nm=a.active_nm)
    for path in made:
        print(f"wrote {path}")
    return 0 if made else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="bioactfetch", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    t = sub.add_parser("target", help="show what a ChEMBL ID or UniProt accession is")
    t.add_argument("identifier",
                   help="a gene symbol (DPP4), a ChEMBL target ID (CHEMBL4657) or a "
                        "UniProt accession (Q6V1X1). Free text is refused")
    t.add_argument("--organism", default=9606,
                   help="taxonomy ID or name for resolving a gene symbol "
                        "(default: 9606, human)")
    t.add_argument("--fixtures", help="replay saved responses from this directory")
    t.set_defaults(func=cmd_target)

    bc = sub.add_parser("bindingdb-check",
                        help="check that a downloaded BindingDB TSV can be read")
    bc.add_argument("file", help="path to a BindingDB TSV download")
    bc.add_argument("--rows", type=int, default=5, help="sample rows to show")
    bc.set_defaults(func=cmd_bindingdb_check)

    f = sub.add_parser("fetch", help="retrieve records, curate, label and describe them")
    f.add_argument("--target", nargs="+",
                   help="ChEMBL target IDs or UniProt accessions. Not names")
    f.add_argument("--gene-organism", default=9606,
                   help="taxonomy ID or name used when a target is given as a gene "
                        "symbol (default: 9606, human)")
    f.add_argument("--literature-file",
                   help="a table of values read out of a paper (CSV, TSV or Excel). "
                        "`bioactfetch literature-template` writes an example")
    f.add_argument("--bindingdb-file", help="path to a downloaded BindingDB TSV file")
    f.add_argument("--uniprot", nargs="+",
                   help="UniProt accessions to read from the BindingDB file")
    f.add_argument("--out", default="out", help="output directory (default: out)")
    f.add_argument("--max-records", type=int, help="stop after this many records per target")
    f.add_argument("--fixtures", help="replay saved ChEMBL responses from here, no network")
    f.add_argument("--save-raw", help="save raw ChEMBL responses here, for replay")
    f.add_argument("--tautomers", action="store_true", help="canonicalise tautomers")
    _add_common_args(f)
    f.set_defaults(func=cmd_fetch)

    r = sub.add_parser("filter", help="re-apply filters and labels to an earlier records.csv")
    r.add_argument("records", type=Path)
    r.add_argument("--out", default="out_filtered")
    _add_common_args(r)
    r.set_defaults(func=cmd_filter)

    d = sub.add_parser("doctor", help="check that this install works")
    d.add_argument("--online", action="store_true",
                   help="also check that ChEMBL can be reached from this machine")
    d.set_defaults(func=lambda a: run_doctor(online=a.online))

    g = sub.add_parser("gui", help="open the browser interface")
    g.add_argument("--port", type=int, default=8501)
    g.add_argument("--no-browser", action="store_true",
                   help="do not open a browser window, just serve the page")
    g.set_defaults(func=cmd_gui)

    lt = sub.add_parser("literature-template",
                        help="write an example extraction sheet to fill in")
    lt.add_argument("path", nargs="?", default="literature_template.csv")
    lt.set_defaults(func=cmd_literature_template)

    lc = sub.add_parser("literature-check",
                        help="validate an extraction sheet and show what it maps to")
    lc.add_argument("path")
    lc.set_defaults(func=cmd_literature_check)

    lit = sub.add_parser("literature",
                         help="the papers a curated dataset is made of")
    lit.add_argument("records", type=Path, help="a records.csv from `fetch`")
    lit.add_argument("--out", default="analysis")
    lit.add_argument("--online", action="store_true",
                     help="fill in titles, DOIs and PubMed IDs from ChEMBL")
    lit.add_argument("--fixtures", help="replay saved document responses from here")
    lit.set_defaults(func=cmd_literature)

    tr = sub.add_parser("triage", help="which descriptors to think about dropping")
    tr.add_argument("compounds", type=Path, help="a compounds.csv from `fetch`")
    tr.add_argument("--out", default="analysis")
    tr.add_argument("--corr-cutoff", type=float, default=0.9,
                    help="report descriptor pairs at or above this |r| (default: 0.9)")
    tr.add_argument("--dominance", type=float, default=0.95,
                    help="call a descriptor near-constant when one value covers this "
                         "share of compounds (default: 0.95)")
    tr.set_defaults(func=cmd_triage)

    fr = sub.add_parser("fragments", help="substructures enriched in the active compounds")
    fr.add_argument("compounds", type=Path)
    fr.add_argument("--out", default="analysis")
    fr.add_argument("--fragments", choices=["murcko", "brics", "recap"], default="brics",
                    help="how to cut the molecules up (default: brics)")
    fr.add_argument("--min-support", type=float, default=0.05,
                    help="smallest share of actives a fragment must appear in (0.05)")
    fr.add_argument("--max-inactive-support", type=float, default=1.0,
                    help="largest share of inactives it may appear in (default: 1.0, "
                         "no limit; MoSS calls this maximum complement support)")
    fr.add_argument("--min-fragment-atoms", type=int, default=4,
                    help="smallest fragment to keep, in heavy atoms (default: 4)")
    fr.set_defaults(func=cmd_fragments)

    m = sub.add_parser("model", help="baseline classifier on a scaffold split")
    m.add_argument("compounds", type=Path)
    m.add_argument("--out", default="analysis")
    m.add_argument("--test-fraction", type=float, default=0.2)
    m.add_argument("--seed", type=int, default=0)
    m.set_defaults(func=cmd_model)

    pl = sub.add_parser("plots", help="PCA, correlation heatmap and distributions")
    pl.add_argument("compounds", type=Path)
    pl.add_argument("--out", default="analysis/plots")
    pl.add_argument("--active-nm", type=float, default=5000.0,
                    help="where to draw the class line on the activity histogram")
    pl.set_defaults(func=cmd_plots)
    return p


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    try:
        return a.func(a)
    except (ValueError, LookupError, FileNotFoundError, ImportError) as e:
        # every error this tool raises on purpose carries its own explanation,
        # so print it plainly rather than a traceback
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
