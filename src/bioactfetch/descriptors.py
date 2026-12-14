"""Physicochemical descriptors, rule-of-thumb filters and efficiency metrics.

Author: Saba Iftkhar. Created 2026-12-11.

Default columns (computed on the standardised parent structure):

  mw, clogp (Crippen), tpsa, hbd, hba, rotb, heavy_atoms, rings, aromatic_rings,
  fsp3, formal_charge, qed, murcko_scaffold
  lipinski_violations, lipinski_pass   Lipinski 1997, counts N+O as acceptors and
                                       NH+OH as donors; pass allows one violation
  veber_pass                           rotb <= 10 and tpsa <= 140
  ghose_pass                           160<=MW<=480, -0.4<=logP<=5.6,
                                       40<=MR<=130, 20<=atoms<=70

With all_rdkit=True every descriptor in rdkit.Chem.Descriptors.descList is added
with an `rd_` prefix (about 210 columns).
"""

from __future__ import annotations

import math

import pandas as pd
from rdkit import Chem
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

BASIC_COLUMNS = [
    "mw", "clogp", "tpsa", "hbd", "hba", "rotb", "heavy_atoms", "rings",
    "aromatic_rings", "fsp3", "formal_charge", "qed", "murcko_scaffold",
    "lipinski_violations", "lipinski_pass", "veber_pass", "ghose_pass",
]


def basic_descriptors(mol) -> dict:
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = rdMolDescriptors.CalcNumLipinskiHBD(mol)
    hba = rdMolDescriptors.CalcNumLipinskiHBA(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    mr = Crippen.MolMR(mol)
    n_atoms = Chem.AddHs(mol).GetNumAtoms()
    violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    try:
        qed = QED.qed(mol)
    except Exception:  # QED fails on a few exotic valences
        qed = math.nan
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:
        scaffold = ""
    return {
        "mw": round(mw, 3),
        "clogp": round(logp, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotb": rotb,
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "fsp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 3),
        "formal_charge": Chem.GetFormalCharge(mol),
        "qed": round(qed, 3),
        "murcko_scaffold": scaffold,
        "lipinski_violations": violations,
        "lipinski_pass": violations <= 1,
        "veber_pass": rotb <= 10 and tpsa <= 140,
        "ghose_pass": 160 <= mw <= 480 and -0.4 <= logp <= 5.6 and 40 <= mr <= 130
        and 20 <= n_atoms <= 70,
    }


def all_rdkit_descriptors(mol) -> dict:
    out = {}
    for name, fn in Descriptors.descList:
        try:
            out[f"rd_{name}"] = fn(mol)
        except Exception:
            out[f"rd_{name}"] = math.nan
    return out


def describe_smiles(smiles_list, all_rdkit: bool = False) -> pd.DataFrame:
    """Descriptor table indexed by the input SMILES (standardised SMILES expected)."""
    rows = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            rows.append({"std_smiles": smi})
            continue
        row = {"std_smiles": smi, **basic_descriptors(mol)}
        if all_rdkit:
            row.update(all_rdkit_descriptors(mol))
        rows.append(row)
    return pd.DataFrame(rows)


def add_efficiency(df: pd.DataFrame) -> pd.DataFrame:
    """Ligand efficiency and lipophilic efficiency, only where pX is an exact value.

    LE  = 1.37 * pX / heavy_atoms   (kcal/mol per heavy atom, 298 K)
    LLE = pX - clogp
    A censored pX gives a censored efficiency, so those rows are left empty.
    """
    exact = df["px_relation"] == "="
    df["le"] = (1.37 * df["px"] / df["heavy_atoms"]).where(exact).round(3)
    df["lle"] = (df["px"] - df["clogp"]).where(exact).round(3)
    return df
