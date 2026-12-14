#!/usr/bin/env bash
# Worked example: DPP8 (CHEMBL4657) and DPP9 (CHEMBL4793), end to end.
#
# Author: Saba Iftkhar. Created 2026-12-11.
#
# Runs offline against the recorded ChEMBL responses in tests/fixtures/chembl and
# the synthetic BindingDB sample. For real data, drop --fixtures and point
# --bindingdb-file at a file downloaded from BindingDB.
set -euo pipefail
OUT=${1:-out}
FIX=tests/fixtures/chembl

# 1. Check what an identifier is before fetching anything. A name is refused here.
bioactfetch target DPP4 --fixtures "$FIX"

# 2. Retrieve, curate, label and describe. Binding assays only, IC50 only.
bioactfetch fetch \
  --target CHEMBL4657 CHEMBL4793 \
  --bindingdb-file tests/fixtures/bindingdb/bindingdb_sample.tsv --uniprot Q6V1X1 Q86TI2 \
  --types IC50 --assay-type B \
  --fixtures "$FIX" --out "$OUT/dpp89"

# 3. The same records at a different cut, without touching the network again.
bioactfetch filter "$OUT/dpp89/records.csv" --labelled-only --min-px 6 \
  --out "$OUT/dpp89_potent"

# 4. Analysis stage, all of it reading the compounds.csv written above.
bioactfetch triage    "$OUT/dpp89/compounds.csv" --out "$OUT/analysis"
bioactfetch fragments "$OUT/dpp89/compounds.csv" --out "$OUT/analysis" --fragments brics
bioactfetch model     "$OUT/dpp89/compounds.csv" --out "$OUT/analysis"
bioactfetch plots     "$OUT/dpp89/compounds.csv" --out "$OUT/analysis/plots"

# 5. The papers behind the dataset, and the sheet for values read out of one.
bioactfetch literature "$OUT/dpp89/records.csv" --out "$OUT/analysis"
bioactfetch literature-template "$OUT/literature_template.csv"
bioactfetch literature-check "$OUT/literature_template.csv"
