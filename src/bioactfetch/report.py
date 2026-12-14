"""Plain-text run report written next to the CSV files.

Author: Saba Iftkhar. Created 2026-12-11.
"""

from __future__ import annotations

import platform
from datetime import datetime, timezone

import pandas as pd
import rdkit

from .filters import kept_mask

from . import __version__


def _n(count: int, noun: str) -> str:
    return f"{count} {noun}" + ("" if count == 1 else "s")


def make_report(records: pd.DataFrame, compounds: pd.DataFrame, params: dict,
                releases: dict[str, str], assays: pd.DataFrame | None = None) -> str:
    lines = ["bioactfetch run report", ""]
    lines.append(f"created_utc: {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
    lines.append(f"bioactfetch {__version__}, RDKit {rdkit.__version__}, pandas {pd.__version__}, "
                 f"Python {platform.python_version()}")
    for src, rel in releases.items():
        lines.append(f"{src} release: {rel}")
    lines.append(f"parameters: {params}")
    lines.append("")
    lines.append(f"records retrieved: {len(records)}")
    kept = kept_mask(records)
    lines.append(f"records kept:      {int(kept.sum())}")
    ex = records.loc[~kept, "excluded_by"].value_counts()
    for name, n in ex.items():
        lines.append(f"  excluded by {name:<15} {n}")
    if params.get("assay_types"):
        exempt = int(kept.sum() - (records.loc[kept, "assay_type"].astype(str).str.strip()
                                   .replace("nan", "").str.len() > 0).sum())
        if exempt:
            lines.append(f"  kept without an assay type, exempt from --assay-type: {exempt}")
    if not kept.any():
        return "\n".join(lines) + "\n"
    k = records[kept]
    lines.append("")
    lines.append("kept records by target, endpoint and pX relation")
    tab = k.groupby(["target_id", "endpoint", "px_relation"]).size()
    for (t, e, r), n in tab.items():
        label = {"=": "exact", "<": "censored (pX <)", ">": "censored (pX >)"}.get(r, r)
        lines.append(f"  {t:<14} {e:<8} {label:<17} {n}")
    lines.append("")
    lines.append(f"unique standardised structures in kept records: {k['inchikey'].nunique()}")
    lines.append(f"compound rows (InChIKey x target x endpoint):  {len(compounds)}")
    if not compounds.empty:
        lines.append("")
        lines.append(f"activity labels (active below {params.get('active_nm', 5000):.0f} nM)")
        for band, n in compounds["activity_band"].value_counts().items():
            lines.append(f"  {band:<18} {n}")
        cls = compounds["activity_class"].value_counts(dropna=True)
        lines.append(f"  class 1 (active)   {int(cls.get(1, 0))}")
        lines.append(f"  class 0 (inactive) {int(cls.get(0, 0))}")
        lines.append(f"  no label           {int(compounds['activity_class'].isna().sum())}")
        lines.append("")
        rel = compounds["px_relation"].value_counts()
        for r, n in rel.items():
            lines.append(f"  px_relation {r:<6} {n}")
        lines.append(f"  replicate spread > 1 log unit: {int(compounds['spread_gt_1'].sum())}")
        lines.append(f"  censored bound contradicts median: {int(compounds['censor_conflict'].sum())}")
        if "lipinski_pass" in compounds:
            lines.append(f"  compound rows passing Lipinski (<= 1 violation): {int(compounds['lipinski_pass'].sum())}")
            lines.append(f"  distinct Murcko scaffolds: {compounds['murcko_scaffold'].nunique()}")
    if assays is not None and not assays.empty:
        lines.append("")
        lines.append("assays contributing to the kept records")
        for _, a in assays.iterrows():
            conf = f" confidence {a['confidence_score']}" if str(a["confidence_score"]) else ""
            lines.append(f"  {a['target_id']} {a['assay_id']} type {a['assay_type'] or '-'}{conf}: "
                         f"{_n(a['n_records'], 'record')} from "
                         f"{_n(a['n_documents'], 'document')}, "
                         f"{_n(a['n_compounds'], 'compound')}, "
                         f"{a['n_censored']} censored, "
                         f"pX {a['px_min']} to {a['px_max']}")
            if a["assay_description"]:
                lines.append(f"      {str(a['assay_description'])[:95]}")
    return "\n".join(lines) + "\n"
