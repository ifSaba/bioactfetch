"""Which descriptors to think about dropping, and why.

Author: Saba Iftkhar. Created 2026-12-11.

Three checks, each producing a recommendation and never a deletion. The
decision belongs to whoever knows the chemistry, so this module writes a list
and leaves the file alone.

1. Near-constant descriptors. A descriptor with one value in almost every
   compound carries no information about this set, whatever it means in general.
   Measured as the share of compounds holding the most common value, and for
   continuous columns also as the coefficient of variation.

2. Correlated pairs. Two descriptors with |Pearson r| above the cut-off say the
   same thing twice. Keeping both inflates the apparent dimensionality, and for
   a linear model it makes the coefficients unstable and unreadable. The
   suggestion names which of the pair to keep: the one with fewer missing values,
   and on a tie the one that is cheaper to explain in a paper, which is taken to
   be the one appearing earlier in the standard descriptor list.

3. Descriptors that do not separate the classes. Scored as the probability that
   a random active has a higher value than a random inactive (the
   Mann-Whitney U statistic over the two groups, which is the ROC AUC of that
   one descriptor). A value near 0.5 means the descriptor's distribution is the
   same in both classes. This is a univariate check: a descriptor at 0.5 alone
   can still matter in combination with another, which is why the output says
   "consider" rather than "drop".
"""

from __future__ import annotations

import numpy as np
import pandas as pd

# Columns that are identifiers, labels or provenance rather than features.
NON_FEATURE = {
    "inchikey", "std_smiles", "target_id", "target_name", "endpoint", "value_nm",
    "value_relation", "activity_class", "activity_band", "px", "px_relation",
    "n_records", "n_exact", "n_censored", "n_documents", "n_assays", "px_spread",
    "spread_gt_1", "censor_conflict", "molecule_ids", "document_ids", "source",
    "murcko_scaffold", "alert_names", "le", "lle",
}


def feature_columns(df: pd.DataFrame) -> list[str]:
    """Numeric columns that are descriptors, in the order they appear."""
    return [c for c in df.columns
            if c not in NON_FEATURE and pd.api.types.is_numeric_dtype(df[c])]


def near_constant(df: pd.DataFrame, features: list[str],
                  dominance: float = 0.95) -> pd.DataFrame:
    """Descriptors where one value covers at least `dominance` of the compounds."""
    rows = []
    for col in features:
        series = df[col].dropna()
        if series.empty:
            rows.append({"descriptor": col, "top_value_share": 1.0, "n_unique": 0,
                         "cv": np.nan, "note": "every value is missing"})
            continue
        share = series.value_counts(normalize=True).iloc[0]
        mean = series.mean()
        cv = float(series.std() / abs(mean)) if mean else np.nan
        if share >= dominance or series.nunique() == 1:
            rows.append({
                "descriptor": col,
                "top_value_share": round(float(share), 4),
                "n_unique": int(series.nunique()),
                "cv": None if pd.isna(cv) else round(cv, 4),
                "note": f"{share:.0%} of compounds share one value "
                        f"({series.value_counts().index[0]})",
            })
    return pd.DataFrame(rows, columns=["descriptor", "top_value_share", "n_unique",
                                       "cv", "note"])


def correlated_pairs(df: pd.DataFrame, features: list[str],
                     cutoff: float = 0.9) -> pd.DataFrame:
    """Pairs of descriptors with |r| at or above the cut-off, strongest first."""
    usable = [c for c in features if df[c].nunique(dropna=True) > 1]
    if len(usable) < 2:
        return pd.DataFrame(columns=["descriptor_a", "descriptor_b", "r", "suggestion"])
    corr = df[usable].corr(method="pearson", numeric_only=True)
    rows = []
    for i, a in enumerate(usable):
        for b in usable[i + 1:]:
            r = corr.loc[a, b]
            if pd.isna(r) or abs(r) < cutoff:
                continue
            # keep the column with fewer missing values; on a tie keep the first,
            # which is the one defined earlier in descriptors.py
            keep, drop = (a, b) if df[a].notna().sum() >= df[b].notna().sum() else (b, a)
            rows.append({"descriptor_a": a, "descriptor_b": b, "r": round(float(r), 4),
                         "suggestion": f"keep {keep}, consider dropping {drop}"})
    return pd.DataFrame(rows).sort_values("r", key=lambda s: s.abs(), ascending=False)


def class_separation(df: pd.DataFrame, features: list[str]) -> pd.DataFrame:
    """Univariate AUC per descriptor, with the two class means."""
    labelled = df[df["activity_class"].notna()]
    act = labelled[labelled["activity_class"] == 1]
    ina = labelled[labelled["activity_class"] == 0]
    if act.empty or ina.empty:
        return pd.DataFrame(columns=["descriptor", "auc", "mean_active", "mean_inactive",
                                     "note"])
    rows = []
    for col in features:
        x, y = act[col].dropna(), ina[col].dropna()
        if x.empty or y.empty:
            continue
        # AUC from the rank sum: U / (n_x * n_y) handles ties through average ranks
        ranks = pd.concat([x, y]).rank()
        u = ranks.iloc[:len(x)].sum() - len(x) * (len(x) + 1) / 2
        auc = float(u / (len(x) * len(y)))
        rows.append({
            "descriptor": col,
            "auc": round(auc, 4),
            "mean_active": round(float(x.mean()), 4),
            "mean_inactive": round(float(y.mean()), 4),
            "note": "same distribution in both classes" if abs(auc - 0.5) < 0.05 else "",
        })
    return pd.DataFrame(rows).sort_values("auc", key=lambda s: (s - 0.5).abs(),
                                          ascending=False)


def pca(df: pd.DataFrame, features: list[str], n_components: int = 2):
    """PCA on standardised descriptors, through NumPy's SVD.

    Returns (scores, explained variance ratio, loadings, used feature names).
    Columns with no variance are left out, because they would divide by zero on
    standardisation and contribute nothing in any case.
    """
    usable = [c for c in features if df[c].std(skipna=True) not in (0, None)
              and not pd.isna(df[c].std(skipna=True))]
    x = df[usable].astype(float)
    x = x.fillna(x.mean())  # mean imputation: PCA cannot take a hole
    x = (x - x.mean()) / x.std(ddof=0)
    matrix = x.to_numpy()
    u, s, vt = np.linalg.svd(matrix, full_matrices=False)
    k = min(n_components, len(s))
    scores = u[:, :k] * s[:k]
    variance = (s ** 2) / (s ** 2).sum()
    return scores, variance[:k], vt[:k], usable


def report(df: pd.DataFrame, corr_cutoff: float = 0.9, dominance: float = 0.95):
    """Run the three checks and return (text, {name: table})."""
    features = feature_columns(df)
    constant = near_constant(df, features, dominance)
    pairs = correlated_pairs(df, features, corr_cutoff)
    separation = class_separation(df, features)

    lines = ["Feature triage", ""]
    lines.append(f"{len(df)} compound rows, {len(features)} numeric descriptors.")
    lines.append("")
    lines.append("These are suggestions. Nothing was removed from compounds.csv.")
    lines.append("")

    lines.append(f"Near-constant descriptors ({len(constant)})")
    if constant.empty:
        lines.append("  none above the dominance cut.")
    for _, r in constant.iterrows():
        lines.append(f"  {r['descriptor']:<22} {r['note']}")
    lines.append("")

    lines.append(f"Correlated pairs at |r| >= {corr_cutoff} ({len(pairs)})")
    if pairs.empty:
        lines.append("  none.")
    for _, r in pairs.head(25).iterrows():
        lines.append(f"  {r['descriptor_a']:<18} {r['descriptor_b']:<18} "
                     f"r={r['r']:+.3f}  {r['suggestion']}")
    if len(pairs) > 25:
        lines.append(f"  ... {len(pairs) - 25} more pairs in correlated_pairs.csv")
    lines.append("")

    flat = separation[separation["note"] != ""]
    lines.append(f"Descriptors with the same distribution in both classes ({len(flat)})")
    if flat.empty:
        lines.append("  none; every descriptor shifts at least a little between classes.")
    for _, r in flat.iterrows():
        lines.append(f"  {r['descriptor']:<22} AUC {r['auc']:.3f}  "
                     f"active mean {r['mean_active']}, inactive mean {r['mean_inactive']}")
    lines.append("")

    lines.append("Most separating descriptors, as a sanity check on the dataset")
    for _, r in separation.head(8).iterrows():
        direction = "higher in actives" if r["auc"] > 0.5 else "higher in inactives"
        lines.append(f"  {r['descriptor']:<22} AUC {r['auc']:.3f}  {direction}")
    lines.append("")

    # one list of what could go: the near-constant columns, plus the weaker half
    # of every correlated pair
    candidates = set(constant["descriptor"])
    for suggestion in pairs.get("suggestion", []):
        candidates.add(suggestion.split("consider dropping ")[1])
    drop_candidates = sorted(candidates)
    if drop_candidates:
        lines.append(f"Suggested feature set: drop {len(drop_candidates)} of "
                     f"{len(features)} descriptors")
        lines.append("  " + ", ".join(drop_candidates))
        lines.append("")
        lines.append("A descriptor that is flat here may still matter on a larger set, "
                     "and one of a correlated pair is a choice between two readings of "
                     "the same property, not a removal of information.")
    return "\n".join(lines) + "\n", {
        "near_constant": constant,
        "correlated_pairs": pairs,
        "class_separation": separation,
    }
