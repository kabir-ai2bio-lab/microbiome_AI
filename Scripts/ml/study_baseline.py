#!/usr/bin/env python
"""Baseline that knows only which study a sample comes from (no microbiome data).

For each outer fold (the same folds as benchmark_models.py), a test sample gets the class
proportions of its own study in the training folds. If this baseline scores well, part of
the models' performance can come from recognising the study (batch) rather than disease.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

import benchmark_models as bm

p = argparse.ArgumentParser()
p.add_argument("--input", type=Path, required=True)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()

df, X, _ = bm.load(a.input)
diag = df["Diagnosis_provisional"].to_numpy()
ds = df["Dataset"].to_numpy()
strata = (df["Diagnosis_provisional"] + "|" + df["Dataset"]).to_numpy()
outer = list(StratifiedKFold(5, shuffle=True, random_state=bm.SEED).split(X, strata))
tasks = {"binary": np.where(diag == "NC", 0, 1),
         "3class": pd.Categorical(diag, categories=["AD", "MCI", "NC"]).codes.astype(int)}
rows = []
for task, y in tasks.items():
    k = y.max() + 1
    for f, (tr, te) in enumerate(outer):
        prior = {d: np.bincount(y[tr][ds[tr] == d], minlength=k) / max((ds[tr] == d).sum(), 1)
                 for d in np.unique(ds)}
        proba = np.vstack([prior[d] for d in ds[te]])
        # balanced decision: divide by the overall class frequency before argmax
        pred = (proba / (np.bincount(y[tr], minlength=k) / len(tr))).argmax(axis=1)
        rows.append({"task": task, "model": "Study only (baseline)", "fold": f + 1,
                     **bm.fold_metrics(task, y[te], pred, proba)})
r = pd.DataFrame(rows)
r.to_csv(a.out, index=False)
print(r.groupby("task")[bm.METRICS].agg(["mean", "std"]).round(3).T.to_string())
