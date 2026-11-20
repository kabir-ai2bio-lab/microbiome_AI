#!/usr/bin/env python
"""Benchmark LR, DT, RF, XGBoost and CatBoost on the merged genus table.

Tasks
  binary : AD + MCI (positive) vs NC
  3-class: AD vs MCI vs NC

Protocol (no information from a test fold is used for training or tuning)
  * input: results/merged/merged_genus_counts_filtered.csv (genera in >= 2 samples and
    >= 0.001 % of reads, as in Wang et al. 2026); samples without a label are dropped
  * features: per-sample relative abundance, log10(x + 1e-6); standardised for LR only
  * outer CV: stratified 5-fold (strata = diagnosis x dataset, so each fold holds every study),
    seed 42; the same folds are used for every model
  * tuning: grid search with an inner stratified 3-fold CV on the training folds only,
    scoring AUROC (macro one-vs-rest for 3-class)
  * class imbalance: balanced class weights in every model
  * metrics on each outer test fold, reported as mean +/- SD over the 5 folds:
      binary  - accuracy, balanced accuracy, precision / recall / F1 of the positive class, AUROC
      3-class - accuracy, balanced accuracy, macro precision / recall / F1, macro one-vs-rest AUROC
                (balanced accuracy equals macro recall for multi-class)

Usage
  python Scripts/ml/benchmark_models.py --input results/merged/merged_genus_counts_filtered.csv \
      --outdir outputs/ml [--sheet benchmark_result.csv] [--jobs 16]
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.base import clone
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, f1_score,
                             precision_score, recall_score, roc_auc_score)
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.utils.class_weight import compute_sample_weight

import xgboost
import catboost
from xgboost import XGBClassifier
from catboost import CatBoostClassifier

SEED = 42
META = ["sample-id", "Dataset", "Project", "Diagnosis_provisional"]
MODELS = ["LR", "DT", "RF", "XGBoost", "CatBoost"]
METRICS = ["Accuracy", "Balanced Accuracy", "Precision", "Recall", "F1", "AUROC"]


class BalancedXGB(XGBClassifier):
    """XGBoost with balanced sample weights (XGBoost has no class_weight option)."""

    def fit(self, X, y, **kw):
        return super().fit(X, y, sample_weight=compute_sample_weight("balanced", y), **kw)


def models_and_grids():
    one = dict(random_state=SEED)
    return {
        "LR": (make_pipeline(StandardScaler(), LogisticRegression(
                   class_weight="balanced", max_iter=10000, **one)),
               {"logisticregression__C": [0.001, 0.01, 0.1, 1.0]}),
        "DT": (DecisionTreeClassifier(class_weight="balanced", **one),
               {"max_depth": [3, 5, 8, None], "min_samples_leaf": [1, 5, 10]}),
        "RF": (RandomForestClassifier(n_estimators=500, class_weight="balanced", n_jobs=1, **one),
               {"max_features": ["sqrt", 0.1], "min_samples_leaf": [1, 3]}),
        "XGBoost": (BalancedXGB(n_estimators=500, subsample=0.8, colsample_bytree=0.5,
                                tree_method="hist", n_jobs=1, **one),
                    {"learning_rate": [0.03, 0.1], "max_depth": [3, 6]}),
        "CatBoost": (CatBoostClassifier(iterations=800, auto_class_weights="Balanced",
                                        thread_count=1, verbose=0, allow_writing_files=False,
                                        random_seed=SEED),
                     {"learning_rate": [0.03, 0.1], "depth": [4, 6]}),
    }


def load(path: Path):
    df = pd.read_csv(path)
    df = df[df["Diagnosis_provisional"].isin(["AD", "MCI", "NC"])].reset_index(drop=True)
    counts = df.drop(columns=[c for c in META if c in df.columns]).astype(float)
    rel = counts.div(counts.sum(axis=1), axis=0)
    X = np.log10(rel.to_numpy() + 1e-6)
    return df, X, list(counts.columns)


def fold_metrics(task, y, pred, proba):
    if task == "binary":
        kw = dict(average="binary", pos_label=1, zero_division=0)
        auc = roc_auc_score(y, proba[:, 1])
    else:
        kw = dict(average="macro", zero_division=0)
        auc = roc_auc_score(y, proba, multi_class="ovr", average="macro")
    return {"Accuracy": accuracy_score(y, pred),
            "Balanced Accuracy": balanced_accuracy_score(y, pred),
            "Precision": precision_score(y, pred, **kw),
            "Recall": recall_score(y, pred, **kw),
            "F1": f1_score(y, pred, **kw),
            "AUROC": auc}


def run(args):
    df, X, genera = load(args.input)
    diag = df["Diagnosis_provisional"].to_numpy()
    tasks = {
        "binary": (np.where(diag == "NC", 0, 1), ["NC", "AD+MCI"]),
        "3class": (pd.Categorical(diag, categories=["AD", "MCI", "NC"]).codes.astype(int),
                   ["AD", "MCI", "NC"]),
    }
    strata = (df["Diagnosis_provisional"] + "|" + df["Dataset"]).to_numpy()
    outer = list(StratifiedKFold(5, shuffle=True, random_state=SEED).split(X, strata))
    print(f"{len(df)} samples x {X.shape[1]} genera; "
          f"AD {np.sum(diag == 'AD')}, MCI {np.sum(diag == 'MCI')}, NC {np.sum(diag == 'NC')}", flush=True)

    args.outdir.mkdir(parents=True, exist_ok=True)
    rows, best, oof_rows, timing = [], {}, [], {}
    for task, (y, names) in tasks.items():
        scoring = "roc_auc" if task == "binary" else "roc_auc_ovr"
        for name, (est, grid) in models_and_grids().items():
            t0 = time.time()
            for k, (tr, te) in enumerate(outer):
                inner = StratifiedKFold(3, shuffle=True, random_state=SEED)
                gs = GridSearchCV(clone(est), grid, scoring=scoring, cv=inner,
                                  n_jobs=args.jobs, refit=True)
                gs.fit(X[tr], y[tr])
                proba = gs.predict_proba(X[te])
                pred = proba.argmax(axis=1)
                m = fold_metrics(task, y[te], pred, proba)
                rows.append({"task": task, "model": name, "fold": k + 1, **m})
                best.setdefault(task, {}).setdefault(name, []).append(
                    {k2: (v if isinstance(v, (int, float, str)) or v is None else str(v))
                     for k2, v in gs.best_params_.items()})
                for i, idx in enumerate(te):
                    oof_rows.append({"task": task, "model": name, "fold": k + 1,
                                     "sample-id": df.at[idx, "sample-id"],
                                     "Dataset": df.at[idx, "Dataset"],
                                     "true": names[y[idx]], "pred": names[pred[i]],
                                     **{f"p_{n}": proba[i, j] for j, n in enumerate(names)}})
            timing[f"{task}/{name}"] = round(time.time() - t0, 1)
            r = pd.DataFrame([x for x in rows if x["task"] == task and x["model"] == name])
            print(f"{task:7s} {name:9s} AUROC {r.AUROC.mean():.3f} +/- {r.AUROC.std():.3f}  "
                  f"BalAcc {r['Balanced Accuracy'].mean():.3f}  ({timing[f'{task}/{name}']:.0f} s)",
                  flush=True)

    folds = pd.DataFrame(rows)
    folds.to_csv(args.outdir / "benchmark_folds.csv", index=False)
    pd.DataFrame(oof_rows).to_csv(args.outdir / "benchmark_oof_predictions.csv", index=False)
    summary = folds.groupby(["task", "model"], sort=False)[METRICS].agg(["mean", "std"])
    summary.columns = [f"{a} {b}" for a, b in summary.columns]
    summary.reset_index().to_csv(args.outdir / "benchmark_summary.csv", index=False)
    (args.outdir / "benchmark_best_params.json").write_text(json.dumps(best, indent=1))
    (args.outdir / "benchmark_provenance.json").write_text(json.dumps({
        "input": str(args.input), "n_samples": int(len(df)), "n_genera": int(X.shape[1]),
        "class_counts": df["Diagnosis_provisional"].value_counts().to_dict(),
        "seed": SEED, "outer_cv": "StratifiedKFold(5) on diagnosis x dataset",
        "inner_cv": "StratifiedKFold(3), GridSearchCV scoring AUROC",
        "features": "relative abundance, log10(x + 1e-6); StandardScaler for LR",
        "grids": {n: g for n, (_, g) in models_and_grids().items()},
        "seconds": timing, "jobs": args.jobs,
        "versions": {"python": platform.python_version(), "sklearn": sklearn.__version__,
                     "xgboost": xgboost.__version__, "catboost": catboost.__version__,
                     "numpy": np.__version__, "pandas": pd.__version__},
    }, indent=1, default=str))

    if args.sheet:
        write_sheet(args.sheet, folds)
    return folds


def write_sheet(path: Path, folds: pd.DataFrame):
    """Fill the professor's benchmark sheet: mean +/- SD over the 5 outer folds."""
    def cell(task, model, metric):
        v = folds[(folds.task == task) & (folds.model == model)][metric]
        return f"{v.mean():.3f} ± {v.std():.3f}"

    lines = [
        ["", "", "Binary classification[AD+MCI, NC]", "", "", "", "", "", "",
         "3-class classification[AD, MCI, NC]", "", "", "", "", ""],
        ["", ""] + METRICS + [""] + METRICS,
        [""] * 15,
    ]
    for i, model in enumerate(MODELS):
        lines.append(["Overall performance - 5-fold CV" if i == 0 else "", model]
                     + [cell("binary", model, m) for m in METRICS] + [""]
                     + [cell("3class", model, m) for m in METRICS])
    pd.DataFrame(lines).to_csv(path, index=False, header=False, encoding="utf-8-sig")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, default=Path("results/merged/merged_genus_counts_filtered.csv"))
    p.add_argument("--outdir", type=Path, default=Path("outputs/ml"))
    p.add_argument("--sheet", type=Path, help="benchmark sheet CSV to fill")
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    run(p.parse_args())
