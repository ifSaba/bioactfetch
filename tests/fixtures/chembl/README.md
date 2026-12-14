Fixtures recorded from ChEMBL 34 on 2026-12-10:

  activity__CHEMBL4657.json, activity__CHEMBL4793.json
      the first 60 IC50 records for DPP8 and DPP9, with page_meta.total_count
      intact (2,103 and 1,658), so the fixture is a slice and says so
  target_search__DPP8.json
      the two targets the gene symbol DPP8 matches

Derived, not recorded:

  target_search__Q6V1X1.json   the same two targets, as the accession lookup
                               would return them for DPP8's accession
  target_search__Q86TI2.json   one target, built from the DPP8 entry with the
                               DPP9 identifiers substituted

The derived files exist so that the accession path can be tested offline. The
identifiers and accessions in them are real; the responses were not recorded
from the web service. `tools/record_fixtures.py` re-records everything on a
machine with network access to the EBI.

document.json is invented, not recorded. The ChEMBL document IDs in it are real
and match the activity fixtures, but the titles, DOIs and PubMed IDs are
placeholders ("Fixture title 1 ...", doi 10.0000/fixture-1). They exist so the
--online enrichment path can be tested offline. Nothing in the package writes
them anywhere a reader could mistake them for citations, and a real run against
ChEMBL replaces all of them. Do not quote them.

target_search__P27487.json and activity__CHEMBL284.json are derived, not
recorded: they carry the real identifiers for DPP4 (UniProt P27487, ChEMBL
CHEMBL284) but their activity rows are a copy of the DPP9 fixture, and the
record count is set by hand. They exist so the gene-symbol chain
DPP4 -> P27487 -> CHEMBL284 can be followed offline. The numbers in them are
not DPP4 data; do not read them as such.

target_search__P12883.json is an empty target list, which is what ChEMBL
returns for an accession it holds no target for. It makes the MYH7 case
testable: a real gene symbol, a real accession, and no ChEMBL target behind it.
