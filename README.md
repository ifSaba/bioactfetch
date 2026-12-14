# bioactfetch

Retrieve bioactivity measurements from ChEMBL and BindingDB, standardise them,
compute RDKit descriptors, label them for classification, and look at what you
ended up with. Written by Saba Iftkhar, 2026.

Two stages in one repository. The curation stage goes from a target identifier
to a table of compounds. The analysis stage reads that table and says what it
contains. They share nothing but the column set of `compounds.csv`, so either
one can be replaced without touching the other.

```
bioactfetch gui                           all of the below, in a browser page

bioactfetch target CHEMBL4657             what an identifier is, before fetching
bioactfetch fetch --target CHEMBL4657     retrieve, curate, label, describe
bioactfetch filter out/records.csv        re-filter and re-label, no network

bioactfetch literature out/records.csv    the papers the dataset is made of
bioactfetch literature-template s.csv     a sheet for values read out of a paper
bioactfetch literature-check s.csv        validate one before using it

bioactfetch triage    out/compounds.csv   which descriptors to think about dropping
bioactfetch fragments out/compounds.csv   substructures enriched in the actives
bioactfetch model     out/compounds.csv   baseline classifier on a scaffold split
bioactfetch plots     out/compounds.csv   PCA, correlation, distributions
```

## What one fetch produces

| file | contents |
| --- | --- |
| `records.csv` | every record retrieved, one row each, with the unit conversion, the pX, the standardised structure, and the name of the filter that excluded it (empty when kept) |
| `compounds.csv` | one row per standardised compound, target and endpoint, with the aggregated value, the activity label, the descriptors and the structural alerts |
| `assays.csv` | one row per target and assay: assay type, ChEMBL confidence score, description, how many records and compounds it contributed, and the pX range it covers |
| `logs/run_<timestamp>_<id>.txt` and `.csv` | that run's own log: when it ran, which identifiers, which filters, which ChEMBL release or BindingDB file, then how many records went into each stage, how many came out, and a plain-language reason for every drop |
| `runs.tsv` | one appended line per run in that directory, so the history of a folder is readable without opening every log |
| `curation_log.txt`, `curation_log.csv` | a copy of the newest run, at a fixed name |
| `report.txt` | counts for each step, the activity label breakdown, the assay list, and the tool and database versions used |

Nothing is deleted from `records.csv`, so the set of records a filter removed
stays visible and countable.

## What you can type as a target

A gene symbol, a ChEMBL target ID or a UniProt accession. Free text is refused.

```
$ bioactfetch target DPP4
DPP4 -> UniProt P27487 (DPP4_HUMAN, Dipeptidyl peptidase 4) -> ChEMBL CHEMBL284
CHEMBL284  Dipeptidyl peptidase IV [SINGLE PROTEIN, Homo sapiens]  11542 records
```

A symbol is resolved, not searched for. The UniProt query is an exact match on
the gene name, restricted to reviewed entries of one organism
(`gene_exact:DPP4 AND organism_id:9606 AND reviewed:true`), and `--gene-organism`
changes the species. That chain is printed when you fetch and written into the
run log, so which accession and which target a symbol became is part of the
record rather than something to reconstruct months later.

Each step refuses rather than guesses. A symbol UniProt has no reviewed entry
for, because it was withdrawn, renamed or belongs to another species, stops the
run and says so. A symbol with two reviewed entries lists both accessions. A
symbol that resolves to an accession with no ChEMBL target says which symbol
led there:

```
$ bioactfetch target MYH7
error: MYH7 resolved to UniProt P12883 (MYH7_HUMAN, Myosin-7), but then: P12883
is a well-formed UniProt accession but no ChEMBL target has it as a component.
```

Gene symbols need `rest.uniprot.org` as well as ChEMBL. A ChEMBL ID or an
accession works without it.

A name is still refused:

```
$ bioactfetch fetch --target "peptidase inhibitors"
error: 'peptidase inhibitors' is not a target identifier or a gene symbol, so nothing was fetched.
Give one of:
  a gene symbol, like DPP4 or MYH7      (resolved through UniProt)
  a ChEMBL target ID, like CHEMBL4657   (search at https://www.ebi.ac.uk/chembl/)
  a UniProt accession, like Q6V1X1      (search at https://www.uniprot.org/uniprotkb?query=peptidase+inhibitors)
```

A gene symbol is a controlled vocabulary and resolves by exact match. Free text
is not: it matches whatever a search ranks first, and that ranking is not part
of the dataset, so the dataset cannot be rebuilt from it. A lowercase word with
no digit, like `kras`, is read as free text and the message says to write the
symbol in capitals.

An accession, whether you typed it or a symbol resolved to it, is mapped to a
ChEMBL target through the target-component
accession, which is a lookup rather than a guess. When one accession maps to
more than one target, the run stops and shows them, with the record count that
usually settles the choice:

```
$ bioactfetch fetch --target Q6V1X1
error: Q6V1X1 maps to 2 ChEMBL targets, so nothing was fetched:
  CHEMBL4657  Dipeptidyl peptidase 8 [SINGLE PROTEIN, Homo sapiens]  2103 records
  CHEMBL3885564  Dipeptidyl peptidase 8/9 [PROTEIN FAMILY, Homo sapiens]
```

For BindingDB the accession is used directly, since BindingDB keys its target
chains by UniProt accession and has no target ID of its own.

## Install

From a clone:

```
git clone https://github.com/sabaiftkhar/bioactfetch.git
cd bioactfetch
python -m venv venv && source venv/bin/activate     # Windows: venv\Scripts\activate
pip install -e ".[dev]"
bioactfetch doctor
```

From the zip, if that is what you have:

```
unzip bioactfetch-0.1.0.zip
cd bioactfetch-0.1.0
python -m venv venv && source venv/bin/activate
pip install ".[dev]"
bioactfetch doctor
```

`doctor` is the one line that says whether the install works. It checks the
Python version, the required and optional packages, that RDKit was built with
the InChI module (without it, de-duplication silently keys on nothing), that
the alert catalogues are present, and that a three-record curation comes out
with the right labels. None of it touches the network. Add `--online` once to
check that ChEMBL and UniProt are reachable from the machine; it resolves DPP4
end to end as part of that.

```
$ bioactfetch doctor
  [ok  ] Python 3.13.18 at /home/you/bioactfetch/venv/bin/python3
  [ok  ] rdkit 2026.09.3
  ...
  [ok  ] curation, pX conversion, censored values and labels: 3 records in, 3 compounds out, labels correct
  [note] the network was not tested

Everything needed is working.
```

Install without the extras (`pip install .`) if you only want the curation
stage. The commands that need the extras then stop with the line that installs
them, rather than a traceback.

Verified on Python 3.11, 3.12 and 3.13, on Linux, from a clean virtualenv with
nothing preinstalled. RDKit, pandas, NumPy and requests for the curation stage;
matplotlib (`[analysis]`) for plots, scikit-learn (`[model]`) for the baseline
and Streamlit (`[gui]`) for the browser page, each imported only when the
command that needs it runs. 141 tests, no network access needed; about three
minutes, most of it the GUI tests, which run the page without a browser.

## Worked example: DPP8 and DPP9

`bash examples/dpp8_dpp9.sh out` runs the commands below against recorded
ChEMBL responses in `tests/fixtures/chembl`, so it works offline and gives the
same numbers every time. Drop `--fixtures` to query the live web service.

### Check the identifier

```
$ bioactfetch target CHEMBL4793 --fixtures tests/fixtures/chembl
CHEMBL4793  Dipeptidyl peptidase 9 [SINGLE PROTEIN, Homo sapiens]  1658 records
```

### Fetch, curate and label

```
$ bioactfetch fetch --target CHEMBL4657 CHEMBL4793 \
    --bindingdb-file tests/fixtures/bindingdb/bindingdb_sample.tsv \
    --uniprot Q6V1X1 Q86TI2 \
    --types IC50 --assay-type B --fixtures tests/fixtures/chembl --out out/dpp89
```

Report from that run, abridged. A compound measured against both enzymes gives
two rows, which is why 77 structures give 122 compound rows:

```
records retrieved: 125
records kept:      123
  excluded by structure       2
  kept without an assay type, exempt from --assay-type: 3

kept records by target, endpoint and pX relation
  CHEMBL4657     IC50     censored (pX <)   21
  CHEMBL4657     IC50     exact             39
  CHEMBL4793     IC50     censored (pX <)   44
  CHEMBL4793     IC50     exact             16
  Q6V1X1         IC50     exact              2
  Q86TI2         IC50     censored (pX <)    1

unique standardised structures in kept records: 77
compound rows (InChIKey x target x endpoint):  122

activity labels (active below 5000 nM)
  inactive           103
  highly_active      14
  moderately_active   5
  class 1 (active)   19
  class 0 (inactive) 103
  no label           0
```

Two numbers there are worth reading twice. Sixty-five of the 120 ChEMBL records
are censored: `IC50 > 100000 nM` and similar. Dropping them would remove half
the data and bias what is left towards potency; reading the number and ignoring
the `>` would turn a bound into a measurement. Both are common. And 103 of the
122 compound rows are inactive, because this target family was screened mostly as
a counter-screen, so a classification set built from it is unbalanced before any
sampling choice is made.

### Read the curation log

```
stage                  in    out  dropped  compounds
retrieved              125    125        0         77
structure              125    123        2         77
no_px                  123    123        0         77
aggregate_replicates   123    122        1         77

structure (2 dropped)
  No structure was given, RDKit could not parse the SMILES, or the record is a
  mixture of two drug-sized components rather than a salt. A salt or solvate
  is not dropped here: the counter-ion or solvent is removed and the parent is
  kept.
```

Every log opens with a run header, so a CSV found months later can be traced
back to the run that produced it:

```
run id:      20261211T165044Z_fc68d06c
run at:      20261211T165044Z (UTC)
tool:        bioactfetch 0.1.0, RDKit 2026.09.3, pandas 3.0.5, Python 3.13.18
sources:     ChEMBL 34
parameters:  {'targets': ['CHEMBL4657'], 'types': ['IC50'], 'active_nm': 5000.0}
```

Each run writes its own file under `logs/`, named by the UTC timestamp and a
hash of the settings and the source releases, so running twice into one output
directory never erases the first run's account of itself. Every stage that ran
appears, with its counts and a sentence saying what it removes and what it does
not. The `.csv` holds the same thing as a table for a supplementary file. The stages are the filters in the order they
run, so "in" at each stage is what survived every earlier one, and the compound
column counts unique standardised structures throughout.

### Re-filter without fetching again

```
$ bioactfetch filter out/dpp89/records.csv --labelled-only --min-px 6 --out out/potent
```

`filter` re-applies the filters and the labels to a `records.csv` from an
earlier run, so trying a different threshold costs no requests.

## How values are handled

**Units.** Everything is converted to nM, including uM, mM, M, pM and mol/L.
Mass concentrations (ug/mL, mg/L) are converted using the molecular weight of
the standardised structure. A unit that cannot be converted leaves the record
with no pX and the note `unconvertible_units:<units>`.

**pX.** pX = 9 - log10(value in nM), so pIC50, pKi, pKd and pEC50 come out on
one scale. Records deposited as pIC50 are read as such and converted back to a
concentration. Where ChEMBL also supplies `pchembl_value`, the two agree to
within its own two-decimal rounding, which the test suite checks on all 55
fixture records that have one.

**Censored values.** `IC50 > 10000 nM` means `pIC50 < 5`, so the relation flips
with the logarithm. Each record carries both: `relation` applies to `value_nm`
and `px_relation` applies to `px`. ChEMBL's `~` is read as `=` with a note.

**Structures.** RDKit `Cleanup`, then the largest organic fragment, then charge
neutralisation. Tautomer canonicalisation is available with `--tautomers` and
off by default. The key for de-duplication is the standard InChIKey, so a salt
and its free base become one compound. A record whose second-largest organic
fragment has more than seven heavy atoms is a mixture rather than a salt: it is
excluded by the `structure` filter instead of being reduced to one of its
components. A SMILES RDKit cannot parse is excluded the same way.

**Aggregation.** Replicate measurements of one compound against one target and
endpoint collapse to one row. When at least one record is exact, the value is
the median of the exact records, and censored records are counted but do not
move it; `censor_conflict` marks a compound whose bound contradicts that median.
When every record is censored in the same direction, the least restrictive bound
is reported, which claims no more than every record supports. Bounds pointing
both ways give `px_relation` `mixed` and no value. `px_spread` is the range of
the exact values and `spread_gt_1` marks the compounds that disagree by more
than one log unit between studies.

**Labels.** `activity_class` is 1 below 5000 nM and 0 at or above it.
`activity_band` adds `highly_active` below 2000 nM, `moderately_active` from
2000 to 5000 nM, and `inactive` above. Change either cut with `--active-nm` and
`--high-nm`. A censored value is labelled only when the bound settles the
question: `> 100000 nM` is inactive, `< 10 nM` is active, and `> 1000 nM` is
left as `undetermined` with an empty class rather than pushed into either one.
`--labelled-only` drops those rows when you want a classification set.

For regression, use `px` (or `value_nm`) and ignore the labels.

## Descriptors

`compounds.csv` carries MW, Crippen clogp, TPSA, Lipinski HBD and HBA,
rotatable bonds, heavy atoms, rings, aromatic rings, Fsp3, formal charge, QED
and the Murcko scaffold, plus Lipinski violations and pass, Veber pass and
Ghose pass. `le` (1.37 * pX / heavy atoms) and `lle` (pX - clogp) are filled
only where the pX is exact, since the efficiency of a bound is itself a bound.
`--all-rdkit` adds every 2D descriptor in `rdkit.Chem.Descriptors.descList`
with an `rd_` prefix, about 210 more columns.

Structural alerts come from RDKit's own catalogues: PAINS A, B and C (Baell and
Holloway 2010), Brenk (Brenk et al. 2008) and the NIH reactive-compound list.
Each hit is named, as `BRENK:nitro_group`, not only counted, and nothing is
dropped on an alert. The PAINS lists came from one assay panel at one
laboratory, so a match is a reason to look at a compound's readout before
trusting it. `--no-alerts` leaves the columns out.

Count scaffolds, not compounds, when you judge how much data you have: the DPP8
fixture holds 77 structures on 36 Murcko scaffolds.

## Filters

| flag | effect |
| --- | --- |
| `--types IC50 Ki Kd EC50` | endpoints to keep. `pIC50` selects the same endpoint as `IC50` |
| `--assay-type B F A T` | ChEMBL assay type. BindingDB reports none, so its records are exempt and the report says how many were; `--require-assay-type` excludes them instead |
| `--min-confidence 9` | ChEMBL assay confidence score. 9 is a direct single-protein target. It fails loudly when no scores are available rather than passing every record |
| `--organism "Homo sapiens"` | target organism |
| `--exclude-flagged` | records carrying a ChEMBL `data_validity_comment` |
| `--exclude-duplicates` | records ChEMBL marks `potential_duplicate` |
| `--min-year 2000` | document year |
| `--min-px 6` | compound rows at or above a potency. An upper bound never passes |
| `--labelled-only` | compound rows whose label is undetermined |



## The browser interface

```
pip install -e ".[gui]"
bioactfetch gui
```

A page opens with the target, the endpoints, the filters and the activity
cut-offs in the sidebar, and six tabs: the curated compounds with the run
report, the curation log, feature triage, fragment enrichment, the plots and
the baseline model, and the literature panel. The curated tables download as
CSV from the page.

The sidebar shows the command line that reproduces whatever the controls
currently describe, so a result found by clicking can be put in a methods
section as a command. No analysis runs in the page: every panel calls the same
library function the CLI calls.

Streamlit rather than a desktop toolkit, because the install is `pip install`
and the interface is the browser already on the machine. The same page serves
over a port for a group, which Qt would not.

## Values read out of a paper

ChEMBL lags the literature, and some assays never reach it. `--literature-file`
takes a table of measurements you have read out of a paper, standardises them
with the same code as the database records, and keeps them traceable.

```
$ bioactfetch literature-template sheet.csv
$ bioactfetch literature-check sheet.csv
sheet.csv: 2 rows usable, 2 rejected

rejected rows
 row compound_id                     reason
   4          9c                  reference
   5          9d value 'nd' is not a number
```

Every row needs the compound label the paper uses, the structure, the target,
how it was measured, the measurement type and value, a DOI or a PubMed ID, and
where in the paper it came from (`Table 2, entry 7b`). A row missing any of
those is written to `literature_rejected.csv` with the reason and is not used.
The point is that each number can be checked against its source months later.

What this does not do is read a PDF and pull numbers out of it. Parsing values
out of prose or a rendered table is where invented data gets into a dataset,
and a value that cannot be traced to a table and a row is worth less than no
value. Give it a supplementary file the authors published, or a sheet you typed.

Extracted rows carry `source = literature` and are **excluded from the curated
set unless `--include-literature` is given**. They still appear in
`records.csv`, standardised and counted, and the curation log says why they
were held back. They have not been through a curator, and a slip in the
extraction sheet would be invisible once mixed into a training set.

## The papers behind a dataset

```
$ bioactfetch literature out/records.csv
Source literature: 5 documents

  CHEMBL1139622  Bioorg Med Chem Lett 2005  67 records, 41 compounds, pX 4.0 to 5.585
  CHEMBL1144288  Bioorg Med Chem Lett 2005  18 records, 18 compounds, pX 4.0 to 7.854
  ...

Documents holding at least half of a target's records:
  CHEMBL1139622  68% of CHEMBL4657;CHEMBL4793  (67 records)
```

One row per source document, with how many records and compounds it
contributed and the potency range it spans. The last block is the one to read:
when a single 2005 paper is 68% of a target's records, the dataset is largely
that laboratory's assay, and its definition of inactive is the dataset's
definition of inactive. `--online` fills in titles, DOIs and PubMed IDs from
ChEMBL's document endpoint.

## Analysis stage

Four commands, each reading a `compounds.csv` and writing text, a table and in
one case PNG files. None of them changes the input.

### `triage`: which descriptors to think about dropping

Three checks, each producing a recommendation and never a deletion:

- **Near-constant descriptors.** One value in at least 95% of compounds
  (`--dominance`). On the DPP8/9 example, `lipinski_pass` is true for every
  compound, so it separates nothing in this set whatever it means in general.
- **Correlated pairs** at `|r| >= 0.9` (`--corr-cutoff`), with one of the pair
  named as the one to keep. `mw` and `heavy_atoms` come out at r = 0.99.
- **Descriptors that do not separate the classes**, scored as the probability
  that a random active has a higher value than a random inactive, which is the
  ROC AUC of that descriptor alone. A value near 0.5 means the two
  distributions sit on top of each other.

The report ends with a suggested feature set and a sentence on why it is a
suggestion: a descriptor that is flat on 122 compounds may not be on 2,000, and
one of a correlated pair is a choice between two readings of one property.

### `fragments`: substructures enriched in the actives

This is the part of MoSS (Borgelt's molecular substructure miner) that is
usually wanted, done with RDKit instead of frequent subgraph mining.

```
$ bioactfetch fragments out/dpp89/compounds.csv --fragments brics
Fragment enrichment (brics), 19 active and 103 inactive compounds

33 fragments tested, 4 with q < 0.05.

  41% of actives, 2% of inactives  q=0.0017   C1CCCCC1
  47% of actives, 5% of inactives  q=0.00195  NCC=O
  29% of actives, 2% of inactives  q=0.0138   N#C[C@@H]1CCCN1
  24% of actives, 0% of inactives  q=0.0138   c1ccc2c(c1)CNC2
```

The third line is the 2-cyanopyrrolidine, which is the warhead of the DPP8/9
inhibitor series, so the method finds on this fixture what the medicinal
chemistry literature already says.

Molecules are cut with Bemis-Murcko (`--fragments murcko`), BRICS (`brics`,
the default) or RECAP (`recap`), and a fragment counts as present in a compound
when it appears in that compound's own decomposition. Each fragment reaching
`--min-support` in the actives gets a one-sided Fisher exact test, and the
q-value is a Benjamini-Hochberg correction over every fragment tested.
`--max-inactive-support` is MoSS's maximum complement support.

What this shares with MoSS: per-compound fragment sets, a minimum support in
the focus class, a maximum support in the complement, and a ranked list. What
it does not: MoSS enumerates every frequent connected subgraph, so it can find
a substructure no fragmentation rule would ever cut out, and this will miss
such a substructure. In exchange it reports exact enrichment statistics, which
MoSS does not, and it needs no Java.

### `model`: a baseline, not a model

```
              model  accuracy  balanced_accuracy  mcc  roc_auc
     majority class    0.9762                0.5  0.0      NaN
logistic regression    0.9762                0.5  0.0   0.9268
      random forest    0.9762                0.5  0.0   0.8537
```

Three things here are deliberate. The split is by Murcko scaffold, not random,
because a random split puts analogues of one series on both sides and a model
then scores well by recognising the series. A majority-class predictor is
scored alongside, because on a set that is 84% inactive an accuracy of 0.98 is
what guessing gives. And neither model is tuned, because tuning against the
test split is how a baseline turns into a result that does not replicate.

The numbers above are the honest outcome on this fixture: the scaffold split
leaves one active compound in the test set, so nothing can be concluded, and
the command says so rather than reporting the ROC AUC as a success.

### `plots`

`activity_distribution.png` (pX by class, with the threshold drawn and the
censored count in the title), `descriptor_panels.png` (the best and worst
separating descriptors per class), `correlation_heatmap.png`, and
`pca_scores.png` (the first two components coloured by class, with unlabelled
compounds drawn as open circles).

## Data sources

**ChEMBL**, through its REST service at `https://www.ebi.ac.uk/chembl/api/data`.
Live runs page through `/activity` until the last page, so nothing is truncated
unless `--max-records` is set. Assay confidence scores come from `/assay` in
batches of 200, since the activity records do not carry them. `--save-raw DIR`
writes every response to disk and `--fixtures DIR` replays it, which makes a run
repeatable and keeps the test suite offline.

**BindingDB** is in the package but set aside for now: the reader works on a
file you download, and it has been tested against a hand-written sample rather
than a real release. `bioactfetch bindingdb-check FILE` is the check to run
before trusting it. From one of the tab-separated files at
[the BindingDB download page](https://bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp).
Rows are selected by the UniProt accession of the target chain
(`--uniprot Q6V1X1`), the file is read in chunks so the 3 GB full release does
not have to fit in memory, and column names are matched by pattern rather than
hard-coded, because BindingDB has renamed columns between releases. A row can
fill more than one of `Ki (nM)`, `IC50 (nM)`, `Kd (nM)` and `EC50 (nM)`, and
each filled column becomes a record. Cells carry the relation inside the value,
as `>100000`, which is split off and kept.

Two sources are deliberately absent. PubChem BioAssay was dropped: its concise
activity tables have no relation column, so a censored value cannot be told
apart from an exact one, and most of the assays for a popular target are
single-concentration screens with no potency value. IUPHAR/BPS Guide to
PHARMACOLOGY is worth adding and is not here yet: its interaction download needs
a licence acceptance that this tool should not work around, so the adapter has
to read a file the user has already downloaded, as the BindingDB one does.

## Why one repository

The analysis stage only ever reads what the curation stage wrote, so splitting
them across two repositories would mean versioning a CSV schema between two
release cycles and keeping two installs in step for one piece of work. They are
two subpackages and two groups of commands instead: `bioactfetch.analyse` does
not import anything from the curation modules except the descriptor column
list, so it can be lifted out later if the stages ever need separate release
cycles.

## Reproducing a dataset

`report.txt` records the bioactfetch, RDKit, pandas and Python versions, the
ChEMBL release, the BindingDB file name, and every parameter of the run. Keep it
with the CSV files. A ChEMBL release changes the record counts, so a dataset
without its release number cannot be rebuilt.

## Caveats

The ChEMBL fixtures in `tests/fixtures/chembl` are the first 60 IC50 records per
target, recorded on 2026-12-10 against ChEMBL 34. ChEMBL reports 2,103 IC50
records for DPP8 and 1,658 for DPP9, so the counts in the worked example are
counts over the fixture, not over the database.

`tests/fixtures/bindingdb/bindingdb_sample.tsv` is hand-written to the column
spelling of `BindingDB_All.tsv`. The SMILES and accessions in it are real; the
affinity values and reactant set IDs are invented. It tests the reader, not
BindingDB. Check a real download once with:

```
$ bioactfetch bindingdb-check BindingDB_All.tsv
  smiles       required  Ligand SMILES
  uniprot      required  UniProt (SwissProt) Primary ID of Target Chain
  ...
  affinity columns: ['Ki (nM)', 'IC50 (nM)', 'Kd (nM)', 'EC50 (nM)']

First 5 rows as the reader parses them:
  Q6V1X1     N[C@@H](CC(=O)N1CCn2cnnc2C1)Cc1ccc(F)c(F   Ki =120 nM, IC50 =38 nM
```

It reads the header and five rows, names the column it chose for each field,
and shows the values as parsed. If a release renames a column, the check says
which field is missing and which pattern to change.

Aggregation across documents uses the median, which treats two studies of
different quality as equal. If that matters for your dataset, use `n_documents`
and `px_spread` in `compounds.csv` to find the compounds where it does.

## When something goes wrong

The commands do not print tracebacks for anything a person can cause. They say
what happened and what to do:

| what you did | what it says |
| --- | --- |
| gave a name instead of an identifier | names gene symbols and both search pages, with your text in the UniProt query |
| gave a gene symbol UniProt does not know | says it may be withdrawn, renamed or from another species |
| gave a symbol with two reviewed entries | lists both accessions and stops |
| gave an accession that maps to two ChEMBL targets | lists them with record counts and stops |
| pointed at a file that is not there | names the folder and lists the CSV files that are in it |
| passed `records.csv` where `compounds.csv` was wanted | says which one the command takes |
| set filters that keep nothing | points at the curation log and names the filters to loosen |
| ran a command without its optional package | gives the `pip install` line for it |
| had no network | names the host it could not reach and offers `--fixtures` |

If a command does print a traceback, that is a bug rather than your input.
`bioactfetch doctor` and the versions it prints are the thing to report with it.

## Licence

MIT.
