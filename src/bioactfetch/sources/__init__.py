"""Data source adapters. Each returns raw records in one shared schema (RAW_COLUMNS).

Author: Saba Iftkhar. Created 2026-12-11.
"""

RAW_COLUMNS = [
    "source", "activity_id", "molecule_id", "target_id", "target_name", "organism",
    "activity_type", "relation_raw", "value", "units", "pchembl_value",
    "assay_id", "assay_type", "assay_description", "confidence_score",
    "document_id", "journal", "year", "data_validity_comment", "potential_duplicate",
    "smiles",
]
