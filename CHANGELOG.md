# Changelog

## Unreleased

- Gene symbols (DPP4, MYH7) are accepted as target input, resolved through
  UniProtKB by exact match on the gene name among reviewed entries of one
  organism, then from the accession to a ChEMBL target. The chain is printed
  and written into the run log. A symbol that is unknown, has two reviewed
  entries, or leads to an accession with no ChEMBL target stops the run and
  says which. `doctor --online` resolves DPP4 end to end.

- `bioactfetch gui`: a Streamlit page over the same library code as the CLI,
  with the equivalent command shown in the sidebar.
- `--literature-file`: measurements read out of a paper, with the compound
  label, the assay, the measurement, the value, a DOI or PubMed ID and the
  table reference required on every row. Rows that cannot be traced to the
  paper are rejected with a reason. Extracted rows stay out of the curated set
  unless `--include-literature` is given.
- `bioactfetch literature`: the source documents behind a dataset, with each
  one's share of a target's records.
- Every run writes its own log under `logs/`, with a provenance header, and a
  line in `runs.tsv`.
- `bioactfetch bindingdb-check`: verify a real BindingDB download reads.

## 0.1.0

First release.

Curation: ChEMBL and BindingDB retrieval, unit standardisation to nM and
pX with censored values kept as bounds, RDKit standardisation and InChIKey
de-duplication, replicate aggregation, descriptors and rule-of-thumb filters,
activity labels with configurable thresholds, record-level filters, PAINS,
Brenk and NIH alerts, the per-target assay table, and a stage-by-stage curation
log with a plain-language reason for every drop. Targets are given as a ChEMBL
ID or a UniProt accession; names are refused.

Analysis: fragment enrichment over Murcko, BRICS or RECAP fragments with a
Fisher exact test and Benjamini-Hochberg correction, descriptor triage
(near-constant, correlated pairs, class separation) with a suggested feature
set, a scaffold-split baseline classifier scored against a majority-class
predictor, and four plots.
