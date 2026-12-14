"""A baseline classifier, to show what the dataset supports before any tuning.

Author: Saba Iftkhar. Created 2026-12-11.

The point of a baseline is not a good model. It is a number to beat and a check
that the dataset is learnable at all, so three things here are deliberate.

1. The split is by Bemis-Murcko scaffold, not random. A random split puts
   analogues of one series on both sides, and a model then scores well by
   recognising the series. Scaffold splitting gives the harder and more honest
   estimate, and the gap between the two says how much of the apparent
   performance was series memorisation.

2. A majority-class predictor is scored alongside the models. On a set that is
   85% inactive, accuracy of 0.85 is what guessing gives, so accuracy is
   reported next to balanced accuracy and MCC, which guessing cannot inflate.

3. Two models only, both with default settings: penalised logistic regression on
   standardised descriptors, and a random forest. Neither is tuned. Tuning on
   the test split is how a baseline turns into a result that does not replicate.

scikit-learn is imported inside the function, so the rest of the package runs
without it. Install it with `pip install bioactfetch[model]`.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .triage import feature_columns


@dataclass
class SplitSummary:
    n_train: int
    n_test: int
    train_actives: int
    test_actives: int
    scaffolds_train: int
    scaffolds_test: int


def scaffold_split(df: pd.DataFrame, test_fraction: float = 0.2, seed: int = 0):
    """Split so that no Murcko scaffold appears on both sides.

    Scaffolds are shuffled with a fixed seed and taken into the test set until
    it reaches the requested fraction, largest group first, which keeps the
    split reproducible and stops one large series from dominating the test set.
    """
    rng = np.random.default_rng(seed)
    groups = df.groupby("murcko_scaffold").indices
    names = list(groups)
    rng.shuffle(names)
    names.sort(key=lambda s: len(groups[s]), reverse=True)
    target = int(len(df) * test_fraction)
    test_idx: list[int] = []
    for name in names:
        if len(test_idx) >= target:
            break
        test_idx.extend(groups[name])
    test_mask = df.index.isin(df.index[test_idx])
    return ~test_mask, test_mask


def _metrics(y_true, y_pred, y_score=None) -> dict:
    from sklearn.metrics import (
        average_precision_score,
        balanced_accuracy_score,
        confusion_matrix,
        matthews_corrcoef,
        roc_auc_score,
    )
    out = {
        "accuracy": float((y_true == y_pred).mean()),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "mcc": float(matthews_corrcoef(y_true, y_pred)),
    }
    if y_score is not None and len(set(y_true)) == 2:
        out["roc_auc"] = float(roc_auc_score(y_true, y_score))
        out["pr_auc"] = float(average_precision_score(y_true, y_score))
    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    out.update(tn=int(tn), fp=int(fp), fn=int(fn), tp=int(tp))
    return out


def baseline(df: pd.DataFrame, test_fraction: float = 0.2, seed: int = 0,
             features: list[str] | None = None):
    """Train the baselines and return (results table, split summary, text)."""
    try:
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.linear_model import LogisticRegression
        from sklearn.pipeline import make_pipeline
        from sklearn.preprocessing import StandardScaler
    except ImportError as e:
        raise ImportError(
            "the baseline model needs scikit-learn: pip install 'bioactfetch[model]'"
        ) from e

    data = df[df["activity_class"].notna()].copy()
    if data["activity_class"].nunique() < 2:
        raise ValueError("a classifier needs both classes; this set has one")
    cols = features or feature_columns(data)
    x = data[cols].astype(float)
    x = x.fillna(x.median())  # median rather than mean: descriptors are skewed
    y = data["activity_class"].astype(int).to_numpy()

    train, test = scaffold_split(data, test_fraction, seed)
    if y[test].sum() == 0 or y[test].sum() == test.sum():
        raise ValueError(
            "the scaffold split put all of one class on one side, which happens on a "
            "small or heavily imbalanced set. Raise --test-fraction or use more data.")
    summary = SplitSummary(
        n_train=int(train.sum()), n_test=int(test.sum()),
        train_actives=int(y[train].sum()), test_actives=int(y[test].sum()),
        scaffolds_train=data.loc[train, "murcko_scaffold"].nunique(),
        scaffolds_test=data.loc[test, "murcko_scaffold"].nunique())

    rows = []
    # the number any model has to beat: always predict the training majority
    majority = int(round(y[train].mean()))
    rows.append({"model": "majority class", **_metrics(y[test],
                                                       np.full(test.sum(), majority))})

    models = {
        # class_weight balanced, because the set is mostly inactive and an
        # unweighted fit would learn to answer 0
        "logistic regression": make_pipeline(
            StandardScaler(),
            LogisticRegression(max_iter=2000, class_weight="balanced")),
        "random forest": RandomForestClassifier(
            n_estimators=500, class_weight="balanced", random_state=seed, n_jobs=-1),
    }
    importances: dict[str, pd.Series] = {}
    for name, model in models.items():
        model.fit(x[train], y[train])
        pred = model.predict(x[test])
        score = model.predict_proba(x[test])[:, 1]
        rows.append({"model": name, **_metrics(y[test], pred, score)})
        if name == "random forest":
            importances[name] = pd.Series(model.feature_importances_,
                                          index=cols).sort_values(ascending=False)

    results = pd.DataFrame(rows).round(4)
    return results, summary, importances


def as_text(results: pd.DataFrame, summary: SplitSummary,
            importances: dict[str, pd.Series], features: int) -> str:
    lines = ["Baseline classification", ""]
    lines.append(f"Scaffold split: {summary.n_train} train compounds "
                 f"({summary.train_actives} active, {summary.scaffolds_train} scaffolds), "
                 f"{summary.n_test} test ({summary.test_actives} active, "
                 f"{summary.scaffolds_test} scaffolds).")
    lines.append(f"Features: {features} descriptors, untuned models.")
    lines.append("")
    lines.append(results.to_string(index=False))
    lines.append("")
    best = results.iloc[1:]["mcc"].max() if len(results) > 1 else 0
    if best <= 0.1:
        lines.append("Neither model beats guessing by a useful margin. On a set this "
                     "small and this imbalanced that is the expected result, and it is "
                     "worth reporting as it stands rather than tuning until it moves.")
    else:
        lines.append("Read MCC and balanced accuracy, not accuracy: the majority-class "
                     "row shows what accuracy a model gets for doing nothing.")
    if "random forest" in importances:
        lines.append("")
        lines.append("Random forest feature importance, top 10")
        for name, value in importances["random forest"].head(10).items():
            lines.append(f"  {name:<22} {value:.4f}")
        lines.append("")
        lines.append("Importance here is impurity-based, which favours continuous "
                     "descriptors over binary ones. Treat the order as a hint.")
    return "\n".join(lines) + "\n"
