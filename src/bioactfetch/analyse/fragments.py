"""Which substructures are enriched in the active compounds.

Author: Saba Iftkhar. Created 2026-12-11.

This is the part of MoSS (Borgelt's molecular substructure miner) that a
medicinal chemist usually wants, done with RDKit instead of frequent subgraph
mining. What it shares with MoSS: a fragment set per compound, a minimum
support in the active class, a maximum support in the inactive class, and a
ranked list of fragments that separate the two. What it does not share: MoSS
enumerates every frequent connected subgraph, so it can find a substructure
that no fragmentation rule would ever cut out. This module only sees fragments
that RDKit's rules produce, so it will miss such a substructure. It gains
exact enrichment statistics, which MoSS does not report, and it needs no Java.

Three fragment sets, chosen with --fragments:
  murcko   Bemis-Murcko scaffolds, and the generic (element-stripped) form.
           One scaffold per compound, so this answers "which skeleton".
  brics    BRICS retrosynthetic cuts (Degen et al. 2008). Many fragments per
           compound, sized by --min-fragment-atoms.
  recap    RECAP cuts (Lewell et al. 1998), which are fewer and more
           synthesis-like than BRICS.

A fragment counts as present in a compound when it appears in that compound's
own decomposition, not by a substructure search over the whole set. The
difference matters: BRICS will not cut a ring, so a ring system that is part of
a larger fused system is not counted as present in it.

Enrichment is a one-sided Fisher exact test per fragment with a
Benjamini-Hochberg correction over all fragments tested (see stats.py). A
fragment is reported when it reaches --min-support in the actives; the q-value
says how much of the ranking to believe.
"""

from __future__ import annotations

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, Recap

# Stripping an attachment point can leave an aromatic ring RDKit cannot kekulise
# when it is re-parsed; that fragment is dropped below, so the warning is noise.
RDLogger.DisableLog("rdApp.*")
from rdkit.Chem.Scaffolds import MurckoScaffold

from .stats import benjamini_hochberg, fisher_exact_greater

COLUMNS = ["fragment", "kind", "n_total", "n_active", "n_inactive", "support_active",
           "support_inactive", "enrichment", "p_value", "q_value"]


def _strip_dummies(smiles: str) -> str:
    """BRICS fragments carry attachment-point dummy atoms ([16*] and so on).

    They are removed so that the same chemical fragment cut at different points
    does not appear as several distinct strings.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    edit = Chem.RWMol(mol)
    for atom in reversed(list(edit.GetAtoms())):
        if atom.GetAtomicNum() == 0:
            edit.RemoveAtom(atom.GetIdx())
    try:
        out = Chem.MolToSmiles(edit.GetMol())
    except Exception:
        return smiles
    return out or smiles


def fragments_of(mol, kind: str, min_atoms: int = 4) -> set[str]:
    """The fragment set of one molecule, for one fragmentation rule."""
    if kind == "murcko":
        # the scaffold, plus its generic form, which groups series that differ
        # only in heteroatom placement
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        if scaffold is None or scaffold.GetNumHeavyAtoms() == 0:
            return set()
        generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
        return {Chem.MolToSmiles(scaffold), Chem.MolToSmiles(generic)}
    if kind == "brics":
        out = set()
        for frag in BRICS.BRICSDecompose(mol, returnMols=False, minFragmentSize=min_atoms):
            clean = _strip_dummies(frag)
            m = Chem.MolFromSmiles(clean)
            if m is not None and m.GetNumHeavyAtoms() >= min_atoms:
                out.add(Chem.MolToSmiles(m))
        return out
    if kind == "recap":
        tree = Recap.RecapDecompose(mol)
        out = set()
        for smi in tree.GetAllChildren():
            clean = _strip_dummies(smi)
            m = Chem.MolFromSmiles(clean)
            if m is not None and m.GetNumHeavyAtoms() >= min_atoms:
                out.add(Chem.MolToSmiles(m))
        return out
    raise ValueError(f"unknown fragment kind {kind!r}; use murcko, brics or recap")


def enrichment(compounds: pd.DataFrame, kind: str = "murcko", min_support: float = 0.05,
               max_inactive_support: float = 1.0, min_atoms: int = 4,
               smiles_col: str = "std_smiles") -> pd.DataFrame:
    """Rank fragments by their enrichment in the active class.

    compounds needs std_smiles and activity_class. Rows with no class are left
    out: an undetermined label cannot be counted as either side of the table.
    """
    df = compounds[compounds["activity_class"].notna()].drop_duplicates(
        subset=[smiles_col, "activity_class"])
    if df.empty:
        return pd.DataFrame(columns=COLUMNS)
    n_active = int((df["activity_class"] == 1).sum())
    n_inactive = int((df["activity_class"] == 0).sum())
    if n_active == 0 or n_inactive == 0:
        raise ValueError("both classes are needed for an enrichment test; this set has "
                         f"{n_active} active and {n_inactive} inactive compounds")

    # count, per fragment, how many compounds of each class contain it
    counts: dict[str, list[int]] = {}
    for smi, cls in zip(df[smiles_col], df["activity_class"], strict=False):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        for frag in fragments_of(mol, kind, min_atoms):
            slot = counts.setdefault(frag, [0, 0])
            slot[int(cls) == 1] += 1  # index 1 holds actives, 0 inactives

    rows = []
    for frag, (inact, act) in counts.items():
        support_a = act / n_active
        support_i = inact / n_inactive
        if support_a < min_support or support_i > max_inactive_support:
            continue
        p = fisher_exact_greater(act, n_active - act, inact, n_inactive - inact)
        rows.append({
            "fragment": frag,
            "kind": kind,
            "n_total": act + inact,
            "n_active": act,
            "n_inactive": inact,
            "support_active": round(support_a, 4),
            "support_inactive": round(support_i, 4),
            # ratio of the two supports, with the inactive support floored at one
            # compound so that a fragment seen in no inactive still gets a number
            "enrichment": round(support_a / max(support_i, 1 / n_inactive), 3),
            "p_value": p,
        })
    if not rows:
        return pd.DataFrame(columns=COLUMNS)
    out = pd.DataFrame(rows)
    out["q_value"] = benjamini_hochberg(out["p_value"].tolist())
    out["p_value"] = out["p_value"].map(lambda v: float(f"{v:.3g}"))
    out["q_value"] = out["q_value"].map(lambda v: float(f"{v:.3g}"))
    return out[COLUMNS].sort_values(["q_value", "enrichment"], ascending=[True, False])


def as_text(table: pd.DataFrame, kind: str, n_active: int, n_inactive: int,
            top: int = 15) -> str:
    """Short reading of the fragment table."""
    lines = [f"Fragment enrichment ({kind}), {n_active} active and {n_inactive} "
             f"inactive compounds", ""]
    if table.empty:
        lines.append("No fragment reached the minimum support. Lower --min-support, or "
                     "use --fragments brics for smaller pieces than a whole scaffold.")
        return "\n".join(lines) + "\n"
    significant = table[table["q_value"] < 0.05]
    lines.append(f"{len(table)} fragments tested, {len(significant)} with q < 0.05.")
    if significant.empty:
        lines.append("Nothing survives the multiple-testing correction, which with a few "
                     "hundred compounds is the usual outcome. Read the list below as a "
                     "ranking to look at, not as a set of findings.")
    lines.append("")
    for _, r in table.head(top).iterrows():
        lines.append(f"  {r['support_active']:.0%} of actives, {r['support_inactive']:.0%} "
                     f"of inactives  q={r['q_value']:.3g}  {r['fragment']}")
    return "\n".join(lines) + "\n"
