"""The four plots that say most about a curated set, as PNG files.

Author: Saba Iftkhar. Created 2026-12-11.

matplotlib is imported inside the functions, so the curation stage does not
need it installed. Install it with `pip install bioactfetch[analysis]`.

  activity_distribution.png  pX histogram split by activity class, with the
                             threshold drawn, plus the count of censored rows,
                             which a histogram of values alone hides
  descriptor_pairs.png       descriptor distributions per class, one small panel
                             each, for the descriptors that separate the classes
                             best and worst
  correlation_heatmap.png    the descriptor correlation matrix
  pca_scores.png             the first two principal components coloured by class

Every figure is drawn at 150 dpi on a white background, which is readable in a
thesis at one column width. No style sheet is set, so a user's own matplotlibrc
still applies.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .triage import class_separation, feature_columns, pca

ACTIVE_COLOUR = "#1b6ca8"
INACTIVE_COLOUR = "#b8b8b8"


def _pyplot():
    """Import matplotlib with a non-interactive backend, or say what is missing."""
    try:
        import matplotlib
    except ImportError as e:  # the analysis extra was not installed
        raise ImportError(
            "plots need matplotlib: pip install 'bioactfetch[analysis]'") from e
    matplotlib.use("Agg")  # no display in a container or on a cluster node
    import matplotlib.pyplot as plt
    return plt


def activity_distribution(df: pd.DataFrame, out: Path, active_nm: float = 5000.0) -> Path:
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(6, 3.6), dpi=150)
    act = df[df["activity_class"] == 1]["px"].dropna()
    ina = df[df["activity_class"] == 0]["px"].dropna()
    bins = np.histogram_bin_edges(pd.concat([act, ina]), bins=25)
    ax.hist(ina, bins=bins, color=INACTIVE_COLOUR, label=f"inactive (n={len(ina)})")
    ax.hist(act, bins=bins, color=ACTIVE_COLOUR, label=f"active (n={len(act)})")
    # the class cut, drawn on the pX scale the histogram uses
    cut = 9 - np.log10(active_nm)
    ax.axvline(cut, color="black", linestyle="--", linewidth=1)
    ax.annotate(f"{active_nm:.0f} nM", (cut, ax.get_ylim()[1] * 0.92),
                xytext=(4, 0), textcoords="offset points", fontsize=8)
    censored = int((df["px_relation"] != "=").sum())
    ax.set_xlabel("pX  (9 - log10 value in nM)")
    ax.set_ylabel("compound rows")
    ax.set_title(f"Activity distribution ({censored} of {len(df)} rows censored)",
                 fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return out


def descriptor_panels(df: pd.DataFrame, out: Path, n: int = 6) -> Path:
    """Distributions per class for the most and least separating descriptors."""
    plt = _pyplot()
    features = feature_columns(df)
    sep = class_separation(df, features)
    if sep.empty:
        raise ValueError("both classes are needed to compare descriptor distributions")
    chosen = list(sep["descriptor"].head(n // 2)) + list(sep["descriptor"].tail(n // 2))
    rows = (len(chosen) + 2) // 3
    fig, axes = plt.subplots(rows, 3, figsize=(9, 2.6 * rows), dpi=150)
    for ax, col in zip(np.ravel(axes), chosen, strict=False):
        # cast to float: a boolean column (lipinski_pass and friends) makes
        # numpy warn about the conversion when it bins
        act = df[df["activity_class"] == 1][col].dropna().astype(float)
        ina = df[df["activity_class"] == 0][col].dropna().astype(float)
        bins = np.histogram_bin_edges(pd.concat([act, ina]), bins=15)
        ax.hist(ina, bins=bins, color=INACTIVE_COLOUR, density=True, alpha=0.9)
        ax.hist(act, bins=bins, color=ACTIVE_COLOUR, density=True, alpha=0.7)
        auc = float(sep.loc[sep["descriptor"] == col, "auc"].iloc[0])
        ax.set_title(f"{col}  (AUC {auc:.2f})", fontsize=9)
        ax.tick_params(labelsize=7)
    for ax in np.ravel(axes)[len(chosen):]:
        ax.axis("off")
    fig.suptitle("Descriptor distributions: active (blue) against inactive (grey)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return out


def correlation_heatmap(df: pd.DataFrame, out: Path) -> Path:
    plt = _pyplot()
    features = [c for c in feature_columns(df) if df[c].nunique(dropna=True) > 1]
    corr = df[features].corr()
    size = max(4.5, 0.32 * len(features))
    fig, ax = plt.subplots(figsize=(size, size), dpi=150)
    image = ax.imshow(corr, vmin=-1, vmax=1, cmap="RdBu_r")
    ax.set_xticks(range(len(features)), features, rotation=90, fontsize=7)
    ax.set_yticks(range(len(features)), features, fontsize=7)
    # annotate only when the matrix is small enough for the numbers to be read
    if len(features) <= 20:
        for i in range(len(features)):
            for j in range(len(features)):
                value = corr.iloc[i, j]
                if i != j and abs(value) >= 0.5:
                    ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=6)
    fig.colorbar(image, ax=ax, shrink=0.7, label="Pearson r")
    ax.set_title("Descriptor correlation", fontsize=10)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return out


def pca_scores(df: pd.DataFrame, out: Path) -> Path:
    plt = _pyplot()
    scores, variance, loadings, used = pca(df, feature_columns(df))
    fig, ax = plt.subplots(figsize=(5.6, 4.6), dpi=150)
    classes = df["activity_class"]
    for value, colour, label in [(0, INACTIVE_COLOUR, "inactive"),
                                 (1, ACTIVE_COLOUR, "active")]:
        mask = (classes == value).to_numpy()
        ax.scatter(scores[mask, 0], scores[mask, 1], s=18, c=colour, label=label,
                   edgecolor="none")
    unlabelled = classes.isna().to_numpy()
    if unlabelled.any():
        ax.scatter(scores[unlabelled, 0], scores[unlabelled, 1], s=18,
                   facecolor="none", edgecolor="black", linewidth=0.5,
                   label="no label")
    ax.set_xlabel(f"PC1 ({variance[0]:.0%} of variance)")
    ax.set_ylabel(f"PC2 ({variance[1]:.0%} of variance)")
    ax.set_title(f"PCA of {len(used)} descriptors", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return out


def all_plots(df: pd.DataFrame, directory: Path, active_nm: float = 5000.0) -> list[Path]:
    """Draw every plot that this dataset supports, skipping those it does not."""
    directory.mkdir(parents=True, exist_ok=True)
    made: list[Path] = []
    jobs = [
        ("activity_distribution.png", lambda p: activity_distribution(df, p, active_nm)),
        ("descriptor_panels.png", lambda p: descriptor_panels(df, p)),
        ("correlation_heatmap.png", lambda p: correlation_heatmap(df, p)),
        ("pca_scores.png", lambda p: pca_scores(df, p)),
    ]
    for name, draw in jobs:
        try:
            made.append(draw(directory / name))
        except (ValueError, np.linalg.LinAlgError) as e:
            # a plot that this dataset cannot support is reported, not fatal
            print(f"  skipped {name}: {e}")
    return made
