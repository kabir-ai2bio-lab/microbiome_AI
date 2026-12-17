# Comparison with Wang et al. 2026 (mSystems 11:e01754-25)

3-class (AD / MCI / NC), macro averages, 5-fold CV, class weights. AUC 95% CI: 2,000 bootstrap resamples.

## Setup

| Step | Paper | Ours, A: paper's method | Ours, B: leakage-free |
|---|---|---|---|
| Samples | 1,700 (15 studies) | 1,635 (14 studies; PRJNA611839 has no labels) | 1,635 |
| Genus filter | ≥2 samples, ≥0.001% reads | same (348 genera) | same |
| Batch correction | MMUPHin 1.20.0 | MMUPHin 1.20.0, diagnosis as covariate | MMUPHin 1.20.0, no labels used |
| Study R² (adonis, Bray-Curtis) | 19.29% → 7.00% | 18.30% → 4.28% | 18.30% → 3.90% |
| Genus selection | microbiomeMarker 1.4.0, 7 methods, all samples | same, all samples | same, inside each training fold only |
| Genera chosen by all 7 methods | 35 | 46 | 35–38 per fold |
| Genera chosen by ≥5 methods | 78 | 98 | 74–86 per fold |

## Overall population

| Model | Version | Sens | Spec | PPV | NPV | Acc | F1 | AUC (95% CI) |
|---|---|---|---|---|---|---|---|---|
| RF | Paper | 0.705 | 0.728 | 0.545 | 0.840 | 0.724 | 0.575 | 0.773 (0.754–0.794) |
| RF | A | 0.535 | 0.813 | 0.595 | 0.822 | 0.787 | 0.534 | 0.822 (0.805–0.838) |
| RF | B | 0.526 | 0.811 | 0.560 | 0.820 | 0.784 | 0.520 | 0.808 (0.790–0.825) |
| GBM | Paper | 0.655 | 0.729 | 0.519 | 0.801 | 0.699 | 0.543 | 0.734 (0.714–0.758) |
| GBM | A | 0.557 | 0.808 | 0.579 | 0.812 | 0.777 | 0.564 | 0.803 (0.785–0.820) |
| GBM | B | 0.541 | 0.802 | 0.544 | 0.802 | 0.763 | 0.542 | 0.767 (0.747–0.786) |
| XGBoost | Paper | 0.672 | 0.721 | 0.518 | 0.808 | 0.701 | 0.549 | 0.744 (0.725–0.765) |
| XGBoost | A | 0.555 | 0.813 | 0.596 | 0.819 | 0.785 | 0.564 | 0.825 (0.808–0.841) |
| XGBoost | B | 0.536 | 0.810 | 0.565 | 0.817 | 0.782 | 0.539 | 0.802 (0.784–0.819) |
| TabPFN-3.5 | A | 0.651 | 0.827 | 0.610 | 0.808 | 0.746 | 0.578 | 0.843 (0.827–0.858) |
| TabPFN-3.5 | B | 0.628 | 0.815 | 0.595 | 0.796 | 0.725 | 0.552 | 0.826 (0.809–0.841) |
| TabPFN-v2 | A | 0.631 | 0.815 | 0.584 | 0.801 | 0.744 | 0.572 | 0.808 (0.790–0.825) |
| TabPFN-v2 | B | 0.587 | 0.803 | 0.560 | 0.787 | 0.724 | 0.538 | 0.784 (0.764–0.802) |

TabPFN is not in the paper; it was run on the same folds and genera (`results/tabpfn/`, no tuning).

## By population (AUC; separate model per population, genera from the overall selection)

| Population (N paper / ours) | RF paper | RF A | GBM paper | GBM A | XGBoost paper | XGBoost A | TabPFN-3.5 A (95% CI) | TabPFN-v2 A |
|---|---|---|---|---|---|---|---|---|
| Chinese (1,180 / 1,115) | 0.826 | 0.886 | 0.772 | 0.853 | 0.803 | 0.885 | 0.908 (0.893–0.921) | 0.883 |
| Turkish + Kazakh (209 / 209) | 0.770 | 0.740 | 0.747 | 0.719 | 0.729 | 0.729 | 0.745 (0.698–0.791) | 0.722 |
| American + Canadian (311 / 311) | 0.628 | 0.633 | 0.575 | 0.579 | 0.568 | 0.607 | 0.642 (0.592–0.687) | 0.607 |

## Sensitivity analysis (genera chosen by ≥5 methods, overall, RF AUC)

Paper 0.791 (78 genera); ours 0.834 (98 genera).

## Summary

1. The pipeline reproduces the paper's setup closely: MMUPHin removes most of the study effect, the
   7 methods agree on a similar number of genera, and the same ranking holds (RF/XGBoost > GBM;
   Chinese > Turkish + Kazakh > American + Canadian). The Turkish + Kazakh and American + Canadian
   results are within ±0.04 AUC of the paper.
2. Our AUC and specificity are higher, but our sensitivity is lower. A likely reason is how the
   predicted class is chosen (we take the most likely class; the paper does not say how it decides).
   MCI is the hardest class.
3. Leakage effect: selecting genera on all samples (paper) vs only on the training folds (B)
   changes the overall RF AUC from 0.822 to 0.808, GBM from 0.803 to 0.767, XGBoost from 0.825 to 0.802.
   So the paper's numbers are slightly optimistic, but the signal is real.
4. Without batch correction, the RF AUC was 0.854. MMUPHin lowers it to 0.822, because part of
   the earlier score came from recognising the study.
5. TabPFN-3.5 (not in the paper) has the highest AUC in A (0.843) and B (0.826), and the highest
   sensitivity of our models (0.651 vs 0.535–0.557), so it finds more MCI. It is also best in the
   Chinese and American + Canadian groups. TabPFN-v2 is close to the tree models.
