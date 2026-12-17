#!/usr/bin/env python
"""One benchmark sheet (the professor's layout) with several result blocks, e.g. the tree models
and TabPFN for each data version. Each block: a label and one or more benchmark_folds.csv files.

  python combine_sheets.py --out sheet.csv \
      --block "Label A" folds1.csv folds2.csv --block "Label B" folds3.csv ...
"""
import argparse

import pandas as pd

METRICS = ["Accuracy", "Balanced Accuracy", "Precision", "Recall", "F1", "AUROC"]
ORDER = ["LR", "DT", "RF", "GBM", "XGBoost", "CatBoost"]

p = argparse.ArgumentParser()
p.add_argument("--out", required=True)
p.add_argument("--block", nargs="+", action="append", required=True, metavar=("LABEL", "FOLDS"))
a = p.parse_args()


def cell(f, task, model, m):
    v = f[(f.task == task) & (f.model == model)][m]
    return f"{v.mean():.3f} ± {v.std():.3f}" if len(v) else ""


lines = [["", "", "Binary classification[AD+MCI, NC]"] + [""] * 6 + ["3-class classification[AD, MCI, NC]"] + [""] * 5,
         ["", ""] + METRICS + [""] + METRICS]
for label, *files in a.block:
    f = pd.concat([pd.read_csv(x) for x in files])
    models = [m for m in ORDER if m in set(f.model)] + sorted(set(f.model) - set(ORDER))
    lines.append([""] * 15)
    for i, model in enumerate(models):
        lines.append([label if i == 0 else "", model] + [cell(f, "binary", model, m) for m in METRICS] + [""]
                     + [cell(f, "3class", model, m) for m in METRICS])
pd.DataFrame(lines).to_csv(a.out, index=False, header=False, encoding="utf-8-sig")
print(f"wrote {a.out}")
