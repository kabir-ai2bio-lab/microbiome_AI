#!/usr/bin/env python
"""TabPFN on the merged genus matrix, with exactly the folds, tasks and metrics of benchmark_models.py.

TabPFN is a pretrained transformer: the training folds are given to it as context (in-context
learning), so there is no training and no hyperparameter tuning. Class imbalance is handled with
balance_probabilities=True (the counterpart of the balanced class weights of the other models).

  python Scripts/ml/tabpfn_benchmark.py --input <matrix.csv> --outdir <dir> [--version v2|v2.5|v3.5 ...]
        [--features selection.csv | --fold-features 'selection_fold{fold}.csv'] [--min-methods 7]
        [--raw]            # relative abundance instead of log10(relative abundance + 1e-6)

Outputs the same files as benchmark_models.py (benchmark_folds.csv, benchmark_oof_predictions.csv,
benchmark_summary.csv, benchmark_provenance.json), so paper_style_metrics.py works on them.
"""
import argparse
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
import benchmark_models as bm  # noqa: E402

import tabpfn  # noqa: E402
from tabpfn import TabPFNClassifier  # noqa: E402
from tabpfn.constants import ModelVersion  # noqa: E402


def main(a):
    torch.set_num_threads(a.threads)
    df, X, genera = bm.load(a.input)
    if a.subset:                    # one population, as in the paper's per-population models
        keep = df["Project"].isin(a.subset.split(",")).to_numpy()
        df, X = df[keep].reset_index(drop=True), X[keep]
    if a.raw:
        X = 10 ** X - 1e-6          # back to relative abundance
    diag = df["Diagnosis_provisional"].to_numpy()
    tasks = {"binary": (np.where(diag == "NC", 0, 1), ["NC", "AD+MCI"]),
             "3class": (pd.Categorical(diag, categories=["AD", "MCI", "NC"]).codes.astype(int), ["AD", "MCI", "NC"])}
    tasks = {t: tasks[t] for t in a.tasks.split(",")}
    strata = (df["Diagnosis_provisional"] + "|" + df["Dataset"]).to_numpy()
    outer = list(StratifiedKFold(5, shuffle=True, random_state=bm.SEED).split(X, strata))
    if a.fold_features:
        cols = [bm.selected(Path(a.fold_features.format(fold=k + 1)), a.min_methods, genera) for k in range(5)]
    elif a.features:
        cols = [bm.selected(a.features, a.min_methods, genera)] * 5
    else:
        cols = [np.arange(X.shape[1])] * 5
    version = ModelVersion(a.version)
    name = f"TabPFN-{a.version}"
    print(f"{name}: {len(df)} samples, genera per fold {[len(c) for c in cols]}, "
          f"{'relative' if a.raw else 'log'} abundance, {torch.get_num_threads()} threads", flush=True)

    a.outdir.mkdir(parents=True, exist_ok=True)
    rows, oof, timing = [], [], {}
    for task, (y, names) in tasks.items():
        t0 = time.time()
        for k, (tr, te) in enumerate(outer):
            clf = TabPFNClassifier.create_default_for_version(
                version, device=a.device, random_state=bm.SEED, balance_probabilities=True,
                ignore_pretraining_limits=True)
            Xk = X[:, cols[k]]
            clf.fit(Xk[tr], y[tr])
            proba = clf.predict_proba(Xk[te])
            pred = proba.argmax(axis=1)
            rows.append({"task": task, "model": name, "fold": k + 1, **bm.fold_metrics(task, y[te], pred, proba)})
            for i, idx in enumerate(te):
                oof.append({"task": task, "model": name, "fold": k + 1, "sample-id": df.at[idx, "sample-id"],
                            "Dataset": df.at[idx, "Dataset"], "true": names[y[idx]], "pred": names[pred[i]],
                            **{f"p_{n}": proba[i, j] for j, n in enumerate(names)}})
            print(f"  {task} fold {k + 1}: AUROC {rows[-1]['AUROC']:.3f} ({time.time() - t0:.0f} s)", flush=True)
        timing[task] = round(time.time() - t0, 1)
        r = pd.DataFrame([x for x in rows if x["task"] == task])
        print(f"{task:7s} {name} AUROC {r.AUROC.mean():.3f} +/- {r.AUROC.std():.3f}  "
              f"BalAcc {r['Balanced Accuracy'].mean():.3f}  ({timing[task]:.0f} s)", flush=True)

    folds = pd.DataFrame(rows)
    folds.to_csv(a.outdir / "benchmark_folds.csv", index=False)
    pd.DataFrame(oof).to_csv(a.outdir / "benchmark_oof_predictions.csv", index=False)
    s = folds.groupby(["task", "model"], sort=False)[bm.METRICS].agg(["mean", "std"])
    s.columns = [f"{x} {y}" for x, y in s.columns]
    s.reset_index().to_csv(a.outdir / "benchmark_summary.csv", index=False)
    (a.outdir / "benchmark_provenance.json").write_text(json.dumps({
        "model": name, "input": str(a.input), "n_samples": int(len(df)), "subset_projects": a.subset,
        "n_genera_per_fold": [int(len(c)) for c in cols],
        "feature_selection": str(a.fold_features or a.features or "none"), "min_methods": a.min_methods,
        "features": "relative abundance" if a.raw else "relative abundance, log10(x + 1e-6)",
        "outer_cv": "StratifiedKFold(5) on diagnosis x dataset, seed 42 (same folds as benchmark_models.py)",
        "tabpfn_settings": {"version": a.version, "balance_probabilities": True, "random_state": bm.SEED,
                            "other": "package defaults, no tuning"},
        "seconds": timing, "device": a.device, "threads": torch.get_num_threads(),
        "versions": {"python": platform.python_version(), "tabpfn": tabpfn.__version__ if hasattr(tabpfn, "__version__") else "?",
                     "torch": torch.__version__},
    }, indent=1))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, default=Path("results/merged/merged_genus_counts_filtered.csv"))
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--version", default="v2", help="TabPFN model version, e.g. v2, v2.5, v3.5")
    p.add_argument("--features", type=Path)
    p.add_argument("--fold-features")
    p.add_argument("--min-methods", type=int, default=7)
    p.add_argument("--raw", action="store_true")
    p.add_argument("--subset", help="comma list of projects to keep (one population)")
    p.add_argument("--tasks", default="binary,3class")
    p.add_argument("--device", default="cpu")
    p.add_argument("--threads", type=int, default=os.cpu_count())
    main(p.parse_args())
