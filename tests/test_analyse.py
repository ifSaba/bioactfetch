"""The analysis stage: statistics, fragments, triage, baseline model, plots."""

import numpy as np
import pandas as pd
import pytest

from bioactfetch.analyse import fragments, model, plots, triage
from bioactfetch.analyse.stats import benjamini_hochberg, fisher_exact_greater


# ---- statistics ---------------------------------------------------------

def test_fisher_matches_the_tea_tasting_table():
    # Fisher's own 4-cup example: one-sided p for 3 of 4 correct is 0.2429
    assert fisher_exact_greater(3, 1, 1, 3) == pytest.approx(0.2429, abs=1e-4)


def test_fisher_perfect_separation_is_tiny():
    assert fisher_exact_greater(10, 0, 0, 10) == pytest.approx(5.41e-6, rel=1e-2)


def test_fisher_no_difference_is_large():
    assert fisher_exact_greater(5, 5, 5, 5) > 0.5


def test_fisher_empty_table():
    assert fisher_exact_greater(0, 0, 0, 0) == 1.0


def test_benjamini_hochberg_textbook_values():
    got = benjamini_hochberg([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205])
    assert got[0] == pytest.approx(0.008)
    assert got[1] == pytest.approx(0.032)
    assert got[2] == pytest.approx(0.0672, abs=1e-4)
    assert all(a <= b + 1e-12 for a, b in zip(sorted(got), sorted(got)[1:], strict=False))


def test_benjamini_hochberg_keeps_input_order():
    assert benjamini_hochberg([0.2, 0.001]) == pytest.approx([0.2, 0.002])
    assert benjamini_hochberg([]) == []


# ---- fragments ----------------------------------------------------------

def _toy_set():
    """Twenty compounds: every active carries a piperidine amide, no inactive does."""
    actives = ["O=C(CCN1CCCCC1)Nc1ccccc1", "O=C(CCN1CCCCC1)Nc1ccc(C)cc1",
               "O=C(CCN1CCCCC1)Nc1ccc(F)cc1", "O=C(CCN1CCCCC1)Nc1ccc(Cl)cc1",
               "O=C(CCN1CCCCC1)Nc1ccc(OC)cc1"]
    inactives = ["CCOc1ccccc1C(=O)O", "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
                 "CN1C=NC2=C1C(=O)N(C)C(=O)N2C", "CC(=O)Oc1ccccc1C(=O)O",
                 "c1ccc2[nH]ccc2c1", "CCCCCCCCO", "O=C(O)c1ccccc1O",
                 "CCN(CC)CCOC(=O)c1ccccc1", "Clc1ccccc1Cl", "CCc1ccccc1"]
    rows = [{"std_smiles": s, "activity_class": 1} for s in actives]
    rows += [{"std_smiles": s, "activity_class": 0} for s in inactives]
    return pd.DataFrame(rows)


def test_the_shared_fragment_comes_top():
    table = fragments.enrichment(_toy_set(), kind="brics", min_support=0.2)
    assert not table.empty
    top = table.iloc[0]
    assert top["n_active"] == 5 and top["n_inactive"] == 0
    assert top["support_active"] == 1.0
    assert top["q_value"] < 0.01


def test_undetermined_rows_are_left_out():
    df = _toy_set()
    df.loc[len(df)] = {"std_smiles": "O=C(CCN1CCCCC1)Nc1ccccc1", "activity_class": None}
    table = fragments.enrichment(df, kind="murcko", min_support=0.2)
    assert table["n_active"].max() == 5  # not 6


def test_one_class_only_is_refused():
    df = _toy_set()
    df["activity_class"] = 1
    with pytest.raises(ValueError, match="both classes"):
        fragments.enrichment(df)


def test_min_support_filters_the_table():
    many = fragments.enrichment(_toy_set(), kind="brics", min_support=0.0)
    few = fragments.enrichment(_toy_set(), kind="brics", min_support=0.9)
    assert len(few) < len(many)


def test_unknown_fragment_kind():
    from rdkit import Chem
    with pytest.raises(ValueError, match="unknown fragment kind"):
        fragments.fragments_of(Chem.MolFromSmiles("CCO"), "mordred")


# ---- triage -------------------------------------------------------------

def _descriptor_frame():
    rng = np.random.default_rng(0)
    n = 60
    mw = rng.normal(350, 50, n)
    return pd.DataFrame({
        "std_smiles": [f"C{'C' * (i % 5)}O" for i in range(n)],
        "murcko_scaffold": ["c1ccccc1"] * n,
        "activity_class": [1] * 30 + [0] * 30,
        "mw": mw,
        "heavy_atoms": mw / 13.5 + rng.normal(0, 0.2, n),  # nearly a copy of mw
        "formal_charge": [0] * n,                          # constant
        "clogp": list(rng.normal(4, 1, 30)) + list(rng.normal(1, 1, 30)),  # separates
        "qed": rng.normal(0.6, 0.1, n),                    # does not separate
    })


def test_constant_descriptor_is_named():
    df = _descriptor_frame()
    out = triage.near_constant(df, triage.feature_columns(df))
    assert "formal_charge" in set(out["descriptor"])


def test_correlated_pair_is_found_with_a_suggestion():
    df = _descriptor_frame()
    pairs = triage.correlated_pairs(df, triage.feature_columns(df), cutoff=0.9)
    assert {"mw", "heavy_atoms"} == set(pairs.iloc[0][["descriptor_a", "descriptor_b"]])
    assert "consider dropping" in pairs.iloc[0]["suggestion"]


def test_separation_ranks_the_separating_descriptor_first():
    df = _descriptor_frame()
    sep = triage.class_separation(df, triage.feature_columns(df))
    assert sep.iloc[0]["descriptor"] == "clogp"
    assert sep.iloc[0]["auc"] > 0.9
    flat = sep[sep["note"] != ""]
    assert "qed" in set(flat["descriptor"])


def test_report_recommends_without_changing_the_data():
    df = _descriptor_frame()
    before = df.copy()
    text, tables = triage.report(df)
    assert "Nothing was removed" in text
    assert "consider dropping" in text
    pd.testing.assert_frame_equal(df, before)
    assert set(tables) == {"near_constant", "correlated_pairs", "class_separation"}


def test_pca_returns_two_components():
    df = _descriptor_frame()
    scores, variance, loadings, used = triage.pca(df, triage.feature_columns(df))
    assert scores.shape == (len(df), 2)
    assert 0 < variance[0] <= 1 and variance[0] >= variance[1]
    assert "formal_charge" not in used  # no variance, so it is left out


# ---- baseline model -----------------------------------------------------

def test_scaffold_split_keeps_a_scaffold_on_one_side():
    df = pd.DataFrame({"murcko_scaffold": ["a"] * 10 + ["b"] * 10 + ["c"] * 10})
    train, test = model.scaffold_split(df, test_fraction=0.34, seed=1)
    train_scaffolds = set(df.loc[train, "murcko_scaffold"])
    test_scaffolds = set(df.loc[test, "murcko_scaffold"])
    assert not (train_scaffolds & test_scaffolds)
    assert train.sum() + test.sum() == len(df)


def test_baseline_reports_a_majority_class_row():
    rng = np.random.default_rng(1)
    n = 120
    df = pd.DataFrame({
        "std_smiles": ["CCO"] * n,
        "murcko_scaffold": [f"s{i % 20}" for i in range(n)],
        "activity_class": ([1] * 40 + [0] * 80),
        "mw": list(rng.normal(300, 20, 40)) + list(rng.normal(420, 20, 80)),
        "clogp": rng.normal(3, 1, n),
    })
    results, summary, importances = model.baseline(df, test_fraction=0.3, seed=0)
    assert results.iloc[0]["model"] == "majority class"
    assert set(results["model"]) == {"majority class", "logistic regression",
                                     "random forest"}
    assert summary.n_train + summary.n_test == n
    assert "random forest" in importances
    # the two classes differ in mw, so a model should beat the majority baseline
    assert results["mcc"].max() > 0


def test_baseline_needs_both_classes():
    df = pd.DataFrame({"std_smiles": ["CCO"] * 10, "murcko_scaffold": ["a"] * 10,
                       "activity_class": [1] * 10, "mw": range(10)})
    with pytest.raises(ValueError, match="both classes"):
        model.baseline(df)


# ---- plots --------------------------------------------------------------

def test_every_plot_is_written(tmp_path):
    df = _descriptor_frame()
    df["px"] = np.linspace(4, 9, len(df))
    df["px_relation"] = "="
    made = plots.all_plots(df, tmp_path)
    assert {p.name for p in made} == {"activity_distribution.png", "descriptor_panels.png",
                                      "correlation_heatmap.png", "pca_scores.png"}
    assert all(p.stat().st_size > 1000 for p in made)
