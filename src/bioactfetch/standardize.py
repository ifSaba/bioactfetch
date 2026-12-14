"""Structure standardisation with RDKit.

Author: Saba Iftkhar. Created 2026-12-11.

Steps, in order:
  1. parse the SMILES; a structure RDKit cannot parse gets note 'parse_failed'
  2. rdMolStandardize.Cleanup (functional group normalisation, metal disconnection)
  3. keep the largest organic fragment, which removes counter-ions and solvents.
     A record whose second-largest organic fragment has more than
     MIXTURE_MIN_HEAVY_ATOMS heavy atoms is a real mixture rather than a salt,
     so it gets note 'mixture' and is excluded by the structure filter instead
     of being silently reduced to one of its components.
  4. neutralise charges where a neutral form exists
  5. optionally, canonicalise the tautomer (off by default: it is slow and can
     merge records that the depositor meant as different species)

The InChIKey of the result is the compound key used for de-duplication, so a
salt and its free base collapse onto one compound.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")


@dataclass(frozen=True)
class StdResult:
    smiles: str | None
    inchikey: str | None
    note: str

    @property
    def ok(self) -> bool:
        return self.inchikey is not None and "mixture" not in self.note


MIXTURE_MIN_HEAVY_ATOMS = 7

_largest = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_uncharger = rdMolStandardize.Uncharger()


def _is_organic(mol) -> bool:
    return any(a.GetSymbol() == "C" for a in mol.GetAtoms())


def _std_mol(smiles: str, tautomers: bool = False):
    """Return (mol, notes) or (None, notes)."""
    notes: list[str] = []
    if not smiles or not isinstance(smiles, str):
        return None, ["no_structure"]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, ["parse_failed"]
    mol = rdMolStandardize.Cleanup(mol)
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(frags) > 1:
        organic = sorted((f for f in frags if _is_organic(f)),
                         key=lambda m: m.GetNumHeavyAtoms(), reverse=True)
        mol = _largest.choose(mol)
        notes.append("fragments_removed")
        if len(organic) > 1 and organic[1].GetNumHeavyAtoms() > MIXTURE_MIN_HEAVY_ATOMS:
            notes.append("mixture")
    charge_before = Chem.GetFormalCharge(mol)
    mol = _uncharger.uncharge(mol)
    if Chem.GetFormalCharge(mol) != charge_before:
        notes.append("neutralised")
    if tautomers:
        mol = rdMolStandardize.TautomerEnumerator().Canonicalize(mol)
        notes.append("tautomer_canonicalised")
    return mol, notes


@lru_cache(maxsize=200_000)
def standardize_smiles(smiles: str, tautomers: bool = False) -> StdResult:
    mol, notes = _std_mol(smiles, tautomers)
    if mol is None:
        return StdResult(None, None, ";".join(notes))
    if "mixture" in notes:
        return StdResult(Chem.MolToSmiles(mol), None, ";".join(notes))
    key = Chem.MolToInchiKey(mol) or None
    if key is None:
        notes.append("inchikey_failed")
    return StdResult(Chem.MolToSmiles(mol), key, ";".join(notes))
