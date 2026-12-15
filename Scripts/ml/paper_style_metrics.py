#!/usr/bin/env python
"""3-class metrics in the format of Wang et al. 2026, Table 2, from out-of-fold predictions.

Macro averages over AD / MCI / NC (one-vs-rest): sensitivity, specificity, PPV, NPV,
accuracy (mean of the per-class one-vs-rest accuracies), F1, and macro AUROC with a
bootstrap 95 % CI (2,000 resamples of the pooled out-of-fold predictions).
Groups as in the paper: overall, Chinese, Turkish + Kazakh, American + Canadian.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

CLASSES = ["AD", "MCI", "NC"]
GROUPS = {
    "Chinese": ["PRJNA496408", "PRJNA633959", "PRJNA489760", "PRJNA611839", "PRJNA554111",
                "PRJNA946900", "PRJNA792014", "PRJNA855571", "PRJNA690972"],
    "Turkish and Kazakh": ["PRJNA811324", "PRJNA734525"],
    "American and Canadian": ["PRJEB51982", "PRJNA801673", "PRJNA770746", "PRJEB86129"],
}


def macro(true, pred, proba, rng=None, n_boot=2000):
    s = {k: [] for k in ["Sensitivity", "Specificity", "PPV", "NPV", "Accuracy", "F1"]}
    present = [c for c in CLASSES if (true == c).any()]
    for c in present:
        t, p = true == c, pred == c
        tp, fp, fn, tn = (t & p).sum(), (~t & p).sum(), (t & ~p).sum(), (~t & ~p).sum()
        sens, ppv = tp / (tp + fn), (tp / (tp + fp) if tp + fp else 0.0)
        s["Sensitivity"].append(sens); s["Specificity"].append(tn / (tn + fp))
        s["PPV"].append(ppv); s["NPV"].append(tn / (tn + fn) if tn + fn else 0.0)
        s["Accuracy"].append((tp + tn) / len(t))
        s["F1"].append(2 * ppv * sens / (ppv + sens) if ppv + sens else 0.0)
    out = {k: float(np.mean(v)) for k, v in s.items()}
    P = proba[:, [CLASSES.index(c) for c in present]]
    P = P / P.sum(axis=1, keepdims=True)

    def auc(idx):
        return roc_auc_score(true[idx], P[idx], multi_class="ovr", average="macro", labels=present) \
            if len(present) > 2 else roc_auc_score(true[idx] == present[1], P[idx, 1])
    idx = np.arange(len(true))
    out["AUC"] = auc(idx)
    boots = []
    for _ in range(n_boot):
        b = rng.choice(idx, len(idx))
        if all((true[b] == c).any() for c in present):
            boots.append(auc(b))
    out["AUC low"], out["AUC high"] = np.percentile(boots, [2.5, 97.5])
    return out


p = argparse.ArgumentParser()
p.add_argument("--oof", type=Path, required=True)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
oof = pd.read_csv(a.oof)
oof = oof[oof.task == "3class"]
oof["project"] = oof["Dataset"].str.split("_").str[0]
rows = []
for model, d in oof.groupby("model", sort=False):
    for group, keep in [("Overall", None)] + list(GROUPS.items()):
        g = d if keep is None else d[d.project.isin(keep)]
        if g["true"].nunique() < 2:   # population not in this run (per-population models)
            continue
        r = macro(g["true"].to_numpy(), g["pred"].to_numpy(),
                  g[[f"p_{c}" for c in CLASSES]].to_numpy(), np.random.default_rng(42))
        rows.append({"Group": group, "N": len(g), "Model": model, **r})
res = pd.DataFrame(rows)
res.to_csv(a.out, index=False)
pd.set_option("display.width", 200)
print(res.round(3).to_string(index=False))
