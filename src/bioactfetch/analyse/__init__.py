"""Descriptive analysis of a curated dataset: fragments, feature triage, plots, baseline model.

Author: Saba Iftkhar. Created 2026-12-11.

Everything here reads compounds.csv and writes files next to it. No module in
this subpackage touches the curation code, so the curation stage can be used on
its own, and this stage can be replaced without changing it. The only contract
between the two is the column set of compounds.csv.
"""
