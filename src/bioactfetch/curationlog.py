"""Stage-by-stage account of what the curation did to the dataset.

Author: Saba Iftkhar. Created 2026-12-11.

The log answers one question for every record that is not in the final table:
which stage removed it, and why. It is built from the records table rather than
kept as a running tally, because `apply_filters` writes the name of the first
failing filter into `excluded_by` and leaves every record in place, so the
counts can be recovered after the fact and cannot drift away from the data.

Every run writes its own log under a name that cannot collide with an earlier
one, so a CSV found months later can be traced back to the run that made it:

  logs/run_<UTC timestamp>_<id>.txt   the log as prose, with the run header
  logs/run_<UTC timestamp>_<id>.csv   one row per stage, for a supplementary table
  runs.tsv                            one line per run in that directory, appended
  curation_log.txt, curation_log.csv  a copy of the newest run, for convenience

The run id is the first eight characters of a SHA-256 over the parameters, the
sources and their releases, so two runs started in the same second with
different settings still get different names, and a repeat of the same run is
recognisable by its id.

Stage order follows the filter order in filters.py, so "records in" at each
stage is what survived every earlier one.
"""

from __future__ import annotations

import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import rdkit

from . import __version__
from .filters import Filters, kept_mask

# Plain-language reason for every value `excluded_by` can take. A stage with no
# entry here would print without an explanation, so a new filter has to be added
# in both places, which is deliberate.
REASONS = {
    "literature_not_opted_in":
        "The record was read out of a paper with --literature-file, and "
        "--include-literature was not given. Values extracted from a publication "
        "are kept apart from database records by default: they have not been "
        "through a curator, and a mistake in the extraction sheet would be "
        "invisible once the row is mixed into the training set. Each one carries "
        "its DOI or PubMed ID and the table it came from, so it can be checked "
        "against the paper before it is let in.",
    "structure": "No structure was given, RDKit could not parse the SMILES, or the "
                 "record is a mixture of two drug-sized components rather than a salt. "
                 "A salt or solvate is not dropped here: the counter-ion or solvent is "
                 "removed and the parent is kept.",
    "endpoint": "The measurement type is not one of the endpoints asked for. "
                "A record deposited as pIC50 counts as IC50 and is not dropped here.",
    "no_px": "The value could not be turned into a concentration, so no pX exists for "
             "it. Causes: units that cannot be converted without more information "
             "(percent inhibition, mg/kg), a missing or non-positive value, or an "
             "endpoint that is not a concentration at all.",
    "assay_type": "The assay type is not one of those asked for.",
    "assay_type_missing": "The source reports no assay type and --require-assay-type "
                          "was given.",
    "confidence": "The ChEMBL assay confidence score is below the cut, so the link "
                  "between the assay and the named protein is less certain than asked.",
    "organism": "The target organism is not the one asked for.",
    "validity_flag": "ChEMBL's curators attached a data validity comment to the record, "
                     "such as 'Outside typical range' or 'Potential transcription error'.",
    "duplicate_flag": "ChEMBL marks the record as a potential duplicate, which usually "
                      "means a value cited from another paper rather than measured again.",
    "year": "The source document is older than the year asked for.",
}

# records_in and records_out count rows at that stage: source records for the
# filter stages, compound rows from the aggregation stage on. compounds_out
# always counts unique standardised structures.
COLUMNS = ["stage", "records_in", "records_out", "records_dropped", "compounds_out",
           "reason"]


def _compound_count(records: pd.DataFrame, survivors: pd.Series) -> int:
    """Unique standardised compounds among the records that reached a stage."""
    keys = records.loc[survivors, "inchikey"].dropna()
    return int(keys.nunique())


def build_log(records: pd.DataFrame, compounds: pd.DataFrame, f: Filters,
              stage_order: list[str] | None = None) -> pd.DataFrame:
    """Return the stage table. `records` must carry the `excluded_by` column."""
    # Stage order has to match the order apply_filters tests the filters in,
    # otherwise "records in" at a later stage would be wrong.
    order = stage_order or ["literature_not_opted_in", "structure", "endpoint",
                            "no_px", "assay_type",
                            "assay_type_missing", "confidence", "organism",
                            "validity_flag", "duplicate_flag", "year"]
    rows = [{
        "stage": "retrieved",
        "records_in": len(records),
        "records_out": len(records),
        "records_dropped": 0,
        "compounds_out": _compound_count(records, pd.Series(True, index=records.index)),
        "reason": "Records as the sources returned them, before any filter.",
    }]
    alive = pd.Series(True, index=records.index)
    counts = records["excluded_by"].value_counts()
    for stage in order:
        dropped = int(counts.get(stage, 0))
        if dropped == 0 and stage not in ("structure", "no_px"):
            continue  # a filter the user did not ask for is left out of the log
        before = int(alive.sum())
        alive = alive & (records["excluded_by"] != stage)
        rows.append({
            "stage": stage,
            "records_in": before,
            "records_out": before - dropped,
            "records_dropped": dropped,
            "compounds_out": _compound_count(records, alive),
            "reason": REASONS.get(stage, "No explanation registered for this stage."),
        })

    # Aggregation is not a filter: records are merged, not removed. The drop count
    # here is the number of records that collapsed into another record's compound row.
    kept = int(kept_mask(records).sum())
    before_px = len(compounds)
    rows.append({
        "stage": "aggregate_replicates",
        "records_in": kept,
        "records_out": before_px,
        "records_dropped": kept - before_px,
        # unique structures, as in every other row: a compound measured against
        # two targets is two rows of compounds.csv but one compound
        "compounds_out": _compound_count(records, kept_mask(records)),
        "reason": "Replicate measurements of one compound against one target and "
                  "endpoint were collapsed to a single row. With at least one exact "
                  "value the row carries the median of the exact values; otherwise it "
                  "carries the least restrictive censored bound. Nothing was discarded: "
                  "n_records in compounds.csv says how many records each row stands for.",
    })
    return pd.DataFrame(rows, columns=COLUMNS)


def compound_stage_rows(before: pd.DataFrame, after: pd.DataFrame, f: Filters) -> list[dict]:
    """Stages that act on compound rows rather than on records (min_px, labels)."""
    rows = []
    n = len(before)
    if f.min_px is not None:
        kept = before[(before["px"] >= f.min_px) & before["px_relation"].isin(["=", ">"])]
        rows.append({
            "stage": "min_px",
            "records_in": n, "records_out": len(kept),
            "records_dropped": n - len(kept),
            "compounds_out": kept["inchikey"].nunique(),
            "reason": f"Compound rows below pX {f.min_px} were dropped. An upper bound "
                      "(for example pIC50 < 5) never passes, because it cannot show that "
                      "the compound reaches the cut.",
        })
        n = len(kept)
        before = kept
    if f.labelled_only:
        kept = before[before["activity_class"].notna()]
        rows.append({
            "stage": "labelled_only",
            "records_in": n, "records_out": len(kept),
            "records_dropped": n - len(kept), "compounds_out": kept["inchikey"].nunique(),
            "reason": "Compound rows whose censored value leaves the activity class "
                      "undetermined were dropped, which is what a classification set "
                      "needs. They are still in records.csv.",
        })
    return rows


def as_text(log: pd.DataFrame, params: dict, header: list[str] | None = None) -> str:
    """The same table as prose, with one paragraph per stage."""
    lines = ["Curation log", ""]
    lines.extend(header or [f"parameters: {params}"])
    lines.append("")
    width = max(len(s) for s in log["stage"])
    lines.append(f"{'stage'.ljust(width)}   in    out  dropped  compounds")
    for _, r in log.iterrows():
        lines.append(f"{r['stage'].ljust(width)} {r['records_in']:>5} {r['records_out']:>6} "
                     f"{r['records_dropped']:>8} {r['compounds_out']:>10}")
    lines.append("")
    lines.append("Why each stage dropped what it dropped")
    lines.append("")
    for _, r in log.iterrows():
        if r["records_dropped"] == 0 and r["stage"] != "retrieved":
            lines.append(f"{r['stage']}: nothing dropped.")
            continue
        lines.append(f"{r['stage']} ({r['records_dropped']} dropped)")
        for chunk in _wrap(r["reason"], 76):
            lines.append(f"  {chunk}")
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _wrap(text: str, width: int) -> list[str]:
    out, line = [], ""
    for word in str(text).split():
        if len(line) + len(word) + 1 > width:
            out.append(line)
            line = word
        else:
            line = f"{line} {word}".strip()
    if line:
        out.append(line)
    return out


def run_id(params: dict, releases: dict) -> tuple[str, str]:
    """Return (timestamp, id) for this run. The id is a hash of what it used."""
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    payload = json.dumps({"params": params, "releases": releases}, sort_keys=True,
                         default=str)
    return stamp, hashlib.sha256(payload.encode()).hexdigest()[:8]


def run_header(stamp: str, identifier: str, params: dict, releases: dict) -> list[str]:
    """The provenance block that opens every run log."""
    return [
        f"run id:      {stamp}_{identifier}",
        f"run at:      {stamp} (UTC)",
        f"tool:        bioactfetch {__version__}, RDKit {rdkit.__version__}, "
        f"pandas {pd.__version__}, Python {platform.python_version()}",
        "sources:     " + ", ".join(f"{k} {v}" for k, v in releases.items()),
        f"parameters:  {params}",
    ]


def write_run(directory: Path, log: pd.DataFrame, params: dict,
              releases: dict) -> tuple[Path, Path]:
    """Write this run's log, update runs.tsv, and refresh the convenience copies.

    Returns the two per-run paths. Nothing an earlier run wrote is overwritten.
    """
    stamp, identifier = run_id(params, releases)
    logs = directory / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    base = f"run_{stamp}_{identifier}"
    text = as_text(log, params, header=run_header(stamp, identifier, params, releases))
    text_path, csv_path = logs / f"{base}.txt", logs / f"{base}.csv"
    text_path.write_text(text)
    log.to_csv(csv_path, index=False)

    # the index: one line per run, appended, so the directory's history is in
    # one place without opening every log
    index = directory / "runs.tsv"
    if not index.exists():
        index.write_text("run_id\trun_at_utc\ttargets\tsources\trecords_in\t"
                         "rows_out\tlog_file\tparameters\n")
    targets = params.get("targets") or params.get("uniprot") or params.get("input")
    with index.open("a") as fh:
        fh.write(f"{stamp}_{identifier}\t{stamp}\t{targets}\t"
                 f"{';'.join(releases)}\t{log.iloc[0]['records_in']}\t"
                 f"{log.iloc[-1]['records_out']}\t{text_path.name}\t{params}\n")

    # convenience copies of the newest run, at the fixed names
    (directory / "curation_log.txt").write_text(text)
    log.to_csv(directory / "curation_log.csv", index=False)
    return text_path, csv_path
