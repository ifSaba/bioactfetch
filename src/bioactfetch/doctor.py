"""One command that says whether this install works: `bioactfetch doctor`.

Author: Saba Iftkhar. Created 2026-12-13.

The checks run in the order the package needs them, and each one prints a
single line. A check that fails says what to do about it rather than only that
it failed. Nothing here touches the network unless --online is given, so the
command works on a laptop with no connection and on a cluster node behind a
firewall.

Exit code 0 when every required check passed, 1 otherwise. The optional
dependencies (matplotlib, scikit-learn, Streamlit) report as "not installed"
and do not fail the run: a curation-only install is a supported install.
"""

from __future__ import annotations

import platform
import sys
from importlib import import_module

OK, WARN, FAIL = "ok  ", "note", "FAIL"

REQUIRED = {
    "rdkit": "pip install rdkit",
    "pandas": "pip install pandas",
    "numpy": "pip install numpy",
    "requests": "pip install requests",
}
OPTIONAL = {
    "matplotlib": ("plots", 'pip install "bioactfetch[analysis]"'),
    "sklearn": ("the baseline model", 'pip install "bioactfetch[model]"'),
    "streamlit": ("the browser page", 'pip install "bioactfetch[gui]"'),
}


def _line(status: str, text: str, advice: str = "") -> str:
    return f"  [{status}] {text}" + (f"\n         {advice}" if advice else "")


def _version(name: str) -> str:
    try:
        return str(import_module(name).__version__)
    except Exception:
        return "unknown version"


def check_python(lines: list[str]) -> bool:
    version = sys.version_info
    if version < (3, 10):
        lines.append(_line(FAIL, f"Python {platform.python_version()} is too old",
                           "bioactfetch needs Python 3.10 or later. Make a new "
                           "environment with a newer Python and install again."))
        return False
    lines.append(_line(OK, f"Python {platform.python_version()} at {sys.executable}"))
    return True


def check_imports(lines: list[str]) -> bool:
    good = True
    for name, advice in REQUIRED.items():
        try:
            import_module(name)
        except ImportError:
            good = False
            lines.append(_line(FAIL, f"{name} is not installed", advice))
        else:
            lines.append(_line(OK, f"{name} {_version(name)}"))
    for name, (what, advice) in OPTIONAL.items():
        try:
            import_module(name)
        except ImportError:
            lines.append(_line(WARN, f"{name} is not installed, so {what} will not run",
                               advice))
        else:
            lines.append(_line(OK, f"{name} {_version(name)}, for {what}"))
    return good


def check_chemistry(lines: list[str]) -> bool:
    """Standardise a salt, compute descriptors and run the alert catalogues.

    This is the part of an install that breaks quietly: an RDKit built without
    the InChI module gives no InChIKey, and de-duplication then silently keys
    on nothing.
    """
    try:
        from rdkit import Chem

        from .alerts import alerts_for_mol
        from .descriptors import basic_descriptors
        from .standardize import standardize_smiles
    except ImportError as e:
        lines.append(_line(FAIL, f"the package itself will not import: {e}",
                           "Reinstall with: pip install -e ."))
        return False

    result = standardize_smiles("CC(=O)Oc1ccccc1C(=O)O.Cl")
    if not result.inchikey:
        lines.append(_line(FAIL, "RDKit produced no InChIKey",
                           "This RDKit was built without the InChI module, and "
                           "de-duplication needs it. Install RDKit from conda-forge "
                           "or PyPI rather than from a distribution package."))
        return False
    if result.inchikey != "BSYNRYMUTXBXSQ-UHFFFAOYSA-N":
        lines.append(_line(FAIL, f"aspirin hydrochloride standardised to an unexpected "
                                 f"key: {result.inchikey}",
                           "Expected BSYNRYMUTXBXSQ-UHFFFAOYSA-N after the salt is "
                           "stripped. Report this with your RDKit version."))
        return False
    lines.append(_line(OK, "RDKit standardisation and InChIKey: salt stripped correctly"))

    descriptors = basic_descriptors(Chem.MolFromSmiles(result.smiles))
    if round(descriptors["mw"]) != 180:
        lines.append(_line(FAIL, f"descriptors look wrong: MW {descriptors['mw']}"))
        return False
    lines.append(_line(OK, f"descriptors: {len(descriptors)} columns, aspirin MW "
                           f"{descriptors['mw']}"))

    alerts = alerts_for_mol(Chem.MolFromSmiles("O=C1C=CC(=O)C=C1"))
    if alerts["pains_hits"] < 1:
        lines.append(_line(FAIL, "the PAINS catalogue matched nothing on a quinone",
                           "RDKit's filter catalogues are missing or empty in this "
                           "build. Reinstall RDKit."))
        return False
    lines.append(_line(OK, f"alert catalogues: quinone matched {alerts['n_alerts']} "
                           "PAINS, Brenk and NIH patterns"))
    return True


def check_pipeline(lines: list[str]) -> bool:
    """Run a curation end to end on records made up in memory.

    No files and no network: this checks the wiring, not the data.
    """
    try:
        from .curate import aggregate, build_records
        from .curationlog import build_log
        from .filters import Filters, apply_filters
        from .labels import Thresholds

        raw = []
        for i, (smiles, value, relation) in enumerate([
            ("CC(=O)Oc1ccccc1C(=O)O", 50, "="),
            ("CN1C=NC2=C1C(=O)N(C)C(=O)N2C", 100000, ">"),
            ("CCOc1ccccc1C(=O)O", 3000, "="),
        ]):
            raw.append({
                "source": "self-check", "activity_id": i, "molecule_id": f"M{i}",
                "target_id": "CHEMBL1", "target_name": "self-check target",
                "organism": "Homo sapiens", "activity_type": "IC50",
                "relation_raw": relation, "value": value, "units": "nM",
                "pchembl_value": None, "assay_id": "A1", "assay_type": "B",
                "assay_description": "self-check", "confidence_score": 9,
                "document_id": "D1", "journal": "self-check", "year": 2026,
                "data_validity_comment": None, "potential_duplicate": 0,
                "smiles": smiles,
            })
        records = apply_filters(build_records(raw), Filters(types=["IC50"]))
        compounds = aggregate(records, thresholds=Thresholds())
        log = build_log(records, compounds, Filters(types=["IC50"]))
    except Exception as e:  # a broken install can fail in many ways; name it
        lines.append(_line(FAIL, f"the curation pipeline raised {type(e).__name__}: {e}",
                           "Reinstall the package and run `bioactfetch doctor` again. "
                           "If it persists, this is a bug worth reporting with the "
                           "versions printed above."))
        return False

    labels = dict(zip(compounds["molecule_ids"], compounds["activity_band"], strict=False))
    expected = {"M0": "highly_active", "M1": "inactive", "M2": "moderately_active"}
    if labels != expected:
        lines.append(_line(FAIL, f"activity labels came out as {labels}, expected "
                                 f"{expected}"))
        return False
    lines.append(_line(OK, "curation, pX conversion, censored values and labels: "
                           "3 records in, 3 compounds out, labels correct"))
    lines.append(_line(OK, f"curation log: {len(log)} stages recorded"))
    return True


def check_gene_resolution(lines: list[str]) -> bool:
    """Resolve DPP4 end to end: symbol, accession, ChEMBL target.

    This is the second live path, and it crosses two services, so it is checked
    on its own rather than inferred from ChEMBL answering.
    """
    from .resolve import resolve_chembl
    from .sources.chembl import ChemblClient
    from .sources.uniprot import UniProtClient

    try:
        found = resolve_chembl(ChemblClient(), "DPP4", uniprot_client=UniProtClient())
    except Exception as e:
        lines.append(_line(FAIL, f"the gene symbol DPP4 did not resolve: {e}",
                           "Gene symbols need https://rest.uniprot.org as well as "
                           "ChEMBL. A ChEMBL ID or a UniProt accession still works "
                           "without it."))
        return False
    chain = found[0].describe_chain()
    if "P27487" not in chain:
        lines.append(_line(FAIL, f"DPP4 resolved unexpectedly: {chain}",
                           "Expected UniProt P27487. Report this with the line above."))
        return False
    lines.append(_line(OK, f"gene symbols resolve: {chain}"))
    return True


def check_network(lines: list[str]) -> bool:
    """Ask ChEMBL for its release. Only run with --online."""
    from .sources.chembl import ChemblClient

    try:
        release = ChemblClient().release()
    except Exception as e:
        lines.append(_line(FAIL, f"ChEMBL could not be reached: {e}",
                           "Check the connection and any proxy. Everything else works "
                           "offline with --fixtures, but `fetch` needs this host: "
                           "https://www.ebi.ac.uk/chembl/api/data"))
        return False
    if release in ("unknown", ""):
        lines.append(_line(WARN, "ChEMBL answered but did not give a release number",
                           "Retrieval will still work; the release will read 'unknown' "
                           "in the run log."))
        return True
    lines.append(_line(OK, f"ChEMBL is reachable, release {release}"))
    return True


def run(online: bool = False) -> int:
    """Print the report and return the exit code."""
    lines: list[str] = ["bioactfetch self-check", ""]
    good = check_python(lines)
    good = check_imports(lines) and good
    if good:
        good = check_chemistry(lines) and good
        good = check_pipeline(lines) and good
    if online:
        good = check_network(lines) and good
        good = check_gene_resolution(lines) and good
    else:
        lines.append(_line(WARN, "the network was not tested",
                           "Run `bioactfetch doctor --online` once to check that "
                           "ChEMBL and UniProt are reachable from this machine."))
    lines.append("")
    lines.append("Everything needed is working." if good else
                 "Something above needs fixing before the tool will run.")
    print("\n".join(lines))
    return 0 if good else 1
