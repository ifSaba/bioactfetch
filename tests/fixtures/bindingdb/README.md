bindingdb_sample.tsv is hand-written, not a slice of a real download. The column
headers follow the spelling of BindingDB_All.tsv (first column
"BindingDB Reactant_set_id", affinities in "Ki (nM)", "IC50 (nM)", "Kd (nM)",
"EC50 (nM)", target accession in "UniProt (SwissProt) Primary ID of Target
Chain"), and the SMILES and UniProt accessions are real, but the affinity values
and reactant set IDs are invented. It covers the cases the reader has to get
right: two endpoints in one row, a censored cell written ">100000", a salt that
collapses onto the free base, a mixture, an unparseable SMILES, and a row for a
target that was not asked for.

The reader matches columns by pattern rather than by exact name, so a release
that renames a column still works as long as the pattern still matches. Point it
at a real download to check:

    bioactfetch fetch --bindingdb-file BindingDB_All.tsv --uniprot Q6V1X1 Q86TI2 --out out

The BindingDB REST service is not used: it has no paginated bulk retrieval by
target, and its JSON field names are not stable enough to parse unseen.
