# Project overview: diagnosing Alzheimer's disease from gut bacteria

This page explains the whole project in plain words: what we did, what came out,
and how it compares with the published paper we follow. For installation and
commands, see the [README](README.md).

---

## 1. The question

Can we tell from a stool sample whether a person has **Alzheimer's disease (AD)**,
**mild cognitive impairment (MCI**, an early stage of memory problems), or is a
**normal control (NC)**?

The idea: the bacteria living in our gut differ between healthy people and people
with Alzheimer's. If a computer can learn those differences, a stool test could
one day help with early diagnosis.

We follow the study of **Wang et al. 2026** (*mSystems* 11:e01754-25). They combined
15 public studies from China, Turkey, Kazakhstan, the USA and Canada (1,700 people)
and trained computer models on them. We redo their work from the raw data, with
open code, so anyone can check and reuse it.

---

## 2. What the project does, step by step

```
 Raw DNA reads (public)  →  Clean reads  →  Name the bacteria  →  Count table
          ↓                                                           ↓
  15 studies, 1,700 people                          one row per person, one column per bacterium
                                                                      ↓
                           Combine studies  →  Remove study differences  →  Pick useful bacteria
                                                                      ↓
                                     Train computer models  →  Test them  →  Compare with the paper
```

### Part 1: from raw data to a bacteria table (done for 14 of 15 studies)

| Step | In simple words | Tool |
|---|---|---|
| Download | Get each person's raw DNA reads from the public NCBI database | SRA Toolkit |
| Clean | Cut off primer sequences and remove low-quality reads | Cutadapt, FIGARO, DADA2 |
| Name | Compare each DNA sequence with a reference library to find which bacterium it is | VSEARCH + SILVA 138 |
| Count | For each person, count how many reads belong to each bacterial **genus** (a group of related bacteria, e.g. *Bacteroides*) | QIIME 2 |

This is the slow part: about **63 hours** of computing for all studies on one PC.
Every step is the same as in the paper.

### Part 2: combine the studies

* The 14 studies are joined into **one table: 1,635 people × 1,032 genera**.
* Rare genera are removed, the same way as in the paper (a genus must appear in at least 2
  people and make up at least 0.001% of all reads). **348 genera** are left.
* One study (PRJNA611839, 65 people) is not used because nobody published which person has
  which diagnosis. That is why we have 1,635 people instead of 1,700.

| Diagnosis | People |
|---|---|
| AD (Alzheimer's) | 778 |
| MCI (early stage) | 170 |
| NC (healthy) | 687 |

### Part 3: remove the differences between studies (MMUPHin)

Each study used its own lab, machine and DNA method. This leaves a "fingerprint" in the
data: samples from the same study look alike even if the people are different. A model
could then learn **which study** a sample came from instead of **which disease** the person has.

**MMUPHin** is a tool that removes these study fingerprints. We measure how much of the
difference between samples is explained by the study:

| | Before MMUPHin | After MMUPHin |
|---|---|---|
| Paper | 19.3% | 7.0% |
| Ours | 18.3% | 4.3% |

So the correction works as well as in the paper.

### Part 4: pick the most useful bacteria

Seven different statistical tests look for genera that differ between AD, MCI and NC
(Kruskal-Wallis, DESeq2, edgeR, voom, LEfSe, metagenomeSeq, ANCOM).
A genus is kept only if **all seven** agree.

| | Genera picked by all 7 tests |
|---|---|
| Paper | 35 |
| Ours | 46 |

### Part 5: train and test the models

We use 6 common machine-learning models, plus one new pretrained model:

| Model | In simple words |
|---|---|
| LR (logistic regression) | draws a straight line between groups; the simplest model |
| DT (decision tree) | a single flowchart of yes/no questions |
| RF (random forest) | many decision trees that vote |
| GBM (gradient boosting) | trees built one after another, each fixing the last one's mistakes |
| XGBoost | a faster, stronger version of GBM |
| CatBoost | another strong version of GBM |
| **TabPFN** (v2 and 3.5) | a model already trained on millions of made-up tables; it predicts right away, without training or tuning on our data |

Two tasks:

* **Binary:** sick (AD or MCI) vs healthy (NC).
* **3-class:** AD vs MCI vs NC. This is harder, and it is the task the paper reports.

**How we test (5-fold cross-validation):** the 1,635 people are split into 5 groups.
The model learns from 4 groups and is tested on the 5th group, which it has never seen.
This is repeated 5 times so every person is tested once. We report the average (± the
spread over the 5 rounds).

Other details:
* **Class weights:** there are few MCI people (170), so mistakes on them count more.
  Otherwise the model would just ignore MCI.
* **Settings:** each model's settings (e.g. tree depth) are tuned only on the training groups.
  TabPFN uses its default settings (nothing to tune).
* **Same test for all:** every model, TabPFN included, sees exactly the same 5 groups and the
  same bacteria, so the scores can be compared directly.

---

## 3. How to read the scores

All scores go from 0 to 1. Higher is better.

| Score | Meaning |
|---|---|
| **Accuracy** | share of people classified correctly |
| **Balanced accuracy** | accuracy where each group counts equally, so a small group like MCI is not ignored |
| **Precision** | when the model says "sick", how often it is right |
| **Recall (sensitivity)** | of the people who are sick, how many the model finds |
| **Specificity** | of the healthy people, how many the model correctly calls healthy |
| **F1** | a balance of precision and recall |
| **AUROC (AUC)** | how well the model ranks sick people above healthy ones: 0.5 = coin flip, 1.0 = perfect. Roughly: 0.7 is fair, 0.8 good, 0.9 excellent |

---

## 4. Results

We ran three versions:

| Version | What it does | Why |
|---|---|---|
| **1. No correction** | all 348 genera, no MMUPHin | a quick first baseline |
| **2. Paper's method** | MMUPHin + the 7-test genus selection on **all** people, then train and test | to copy the paper exactly |
| **3. Fair version** | MMUPHin without using diagnoses + genus selection **only on the training groups** | the honest result (see below) |

**Why a "fair version"?** In the paper, the 7 tests pick the bacteria using *all* people,
including the people later used for testing. That is like letting a student see the exam
questions while choosing what to study: the test score looks a little better than it really
is. In version 3 the test people are kept completely out of the selection.

### Binary task: sick (AD + MCI) vs healthy (NC), AUROC

| Model | 1. No correction | 2. Paper's method | 3. Fair version |
|---|---|---|---|
| LR | 0.735 | 0.695 | 0.677 |
| DT | 0.671 | 0.653 | 0.626 |
| RF | 0.843 | 0.814 | 0.814 |
| GBM | – | 0.777 | 0.772 |
| XGBoost | 0.847 | 0.808 | 0.801 |
| CatBoost | 0.839 | 0.814 | 0.815 |
| TabPFN-v2 | 0.815 | 0.808 | 0.790 |
| TabPFN-3.5 | **0.864** | **0.848** | **0.835** |

### 3-class task: AD vs MCI vs NC, AUROC

| Model | 1. No correction | 2. Paper's method | 3. Fair version |
|---|---|---|---|
| LR | 0.780 | 0.742 | 0.717 |
| DT | 0.688 | 0.654 | 0.652 |
| RF | 0.855 | 0.823 | 0.809 |
| GBM | – | 0.805 | 0.770 |
| XGBoost | 0.861 | 0.826 | 0.803 |
| CatBoost | 0.853 | 0.817 | 0.799 |
| TabPFN-v2 | 0.842 | 0.809 | 0.784 |
| TabPFN-3.5 | **0.879** | **0.844** | **0.827** |

All six scores for every model and version are in the result tables listed in section 7.

**What this means:**
* **TabPFN-3.5 is the best model everywhere**, without any tuning (more below).
* Of the classic models, the tree-based ones (RF, XGBoost, CatBoost) are the best; single decision trees are the weakest.
* Telling sick from healthy works well (AUROC about **0.81**, "good").
* Telling AD, MCI and NC apart is harder. AD and NC are recognised quite well, but
  **MCI is often confused** with the other two groups, because there are few MCI people and they
  are "in between".
* MMUPHin lowers the scores a little (e.g. RF 3-class 0.855 → 0.823). This is expected: before
  correction, part of the score came from recognising the study, not the disease.
  A check that knows *only* the study name, and nothing about the bacteria, already reached
  3-class AUROC 0.72.
* The fair version is only slightly lower than the paper's method (RF 3-class 0.823 → 0.809).
  So the paper's results are a bit optimistic, but **the bacterial signal is real**.

### New: TabPFN, a "pretrained" model for tables

The models above learn from our data from scratch and need their settings tuned.
**TabPFN** is different: it was trained beforehand on millions of made-up tables, so it can
predict a new table right away, with **no training and no tuning**. We tested the open version
(TabPFN-v2) and the newest one (TabPFN-3.5), on exactly the same groups and the same bacteria as
the other models. Everything ran on our own computer (graphics card); no data were uploaded.

| AUROC | Best tree model | TabPFN-v2 | TabPFN-3.5 |
|---|---|---|---|
| Binary, 1. No correction | 0.847 | 0.815 | **0.864** |
| Binary, 2. Paper's method | 0.814 | 0.808 | **0.848** |
| Binary, 3. Fair version | 0.815 | 0.790 | **0.835** |
| 3-class, 1. No correction | 0.861 | 0.842 | **0.879** |
| 3-class, 2. Paper's method | 0.826 | 0.809 | **0.844** |
| 3-class, 3. Fair version | 0.809 | 0.784 | **0.827** |

* **TabPFN-3.5 is the best model in every version**, without any tuning.
* It finds MCI much better: 3-class balanced accuracy 0.65 vs about 0.56 for the tree models
  (paper's method), 0.63 vs 0.55 (fair version).
* By population (3-class AUC, paper's method): Chinese **0.908** (paper 0.826), Turkish + Kazakh
  0.745 (paper 0.770), American + Canadian 0.642 (paper 0.628).
* It does not need the 7-test bacteria selection: with all 348 genera it scores about the same.
* The older TabPFN-v2 is slightly below the tree models.

---

## 5. Comparison with the paper

The paper reports the 3-class task with RF, GBM and XGBoost.

### All people

| Model | | Sensitivity | Specificity | Precision | F1 | AUC (95% range) |
|---|---|---|---|---|---|---|
| RF | Paper | 0.705 | 0.728 | 0.545 | 0.575 | 0.773 (0.754–0.794) |
| | Ours, paper's method | 0.535 | 0.813 | 0.595 | 0.534 | 0.822 (0.805–0.838) |
| | Ours, fair version | 0.526 | 0.811 | 0.560 | 0.520 | 0.808 (0.790–0.825) |
| GBM | Paper | 0.655 | 0.729 | 0.519 | 0.543 | 0.734 (0.714–0.758) |
| | Ours, paper's method | 0.557 | 0.808 | 0.579 | 0.564 | 0.803 (0.785–0.820) |
| | Ours, fair version | 0.541 | 0.802 | 0.544 | 0.542 | 0.767 (0.747–0.786) |
| XGBoost | Paper | 0.672 | 0.721 | 0.518 | 0.549 | 0.744 (0.725–0.765) |
| | Ours, paper's method | 0.555 | 0.813 | 0.596 | 0.564 | 0.825 (0.808–0.841) |
| | Ours, fair version | 0.536 | 0.810 | 0.565 | 0.539 | 0.802 (0.784–0.819) |
| TabPFN-3.5 | (not in paper) | | | | | |
| | Ours, paper's method | 0.651 | 0.827 | 0.610 | 0.578 | **0.843 (0.827–0.858)** |
| | Ours, fair version | 0.628 | 0.815 | 0.595 | 0.552 | 0.826 (0.809–0.841) |

### By population (AUC, one model per population, paper's method)

| Population | People (paper / ours) | RF paper | RF ours | GBM paper | GBM ours | XGBoost paper | XGBoost ours | TabPFN-3.5 ours |
|---|---|---|---|---|---|---|---|---|
| Chinese | 1,180 / 1,115 | 0.826 | 0.886 | 0.772 | 0.853 | 0.803 | 0.885 | **0.908** |
| Turkish + Kazakh | 209 / 209 | 0.770 | 0.740 | 0.747 | 0.719 | 0.729 | 0.729 | 0.745 |
| American + Canadian | 311 / 311 | 0.628 | 0.633 | 0.575 | 0.579 | 0.568 | 0.607 | **0.642** |

### Extra check from the paper (bacteria picked by at least 5 of the 7 tests)

| | Genera | RF AUC |
|---|---|---|
| Paper | 78 | 0.791 |
| Ours | 98 | 0.834 |

### Summary of the comparison

**What matches the paper:**
* MMUPHin removes the study differences about as well (19.3% → 7.0% in the paper; 18.3% → 4.3% for us).
* A similar number of bacteria is picked (35 vs 46; 35–38 in the fair version).
* The same ranking: RF and XGBoost beat GBM.
* The same population pattern: Chinese best, Turkish + Kazakh middle, American + Canadian worst.
  The last two are within about 0.04 AUC of the paper.

**What is different:**
* **Our AUC and specificity are higher; our sensitivity is lower.** Our models are more careful:
  they make fewer false alarms but miss more of the smaller groups (especially MCI). The paper does
  not say exactly how it turns model scores into a final answer, which can explain this.
* **65 fewer people** (one study without published diagnoses).
* **Software details differ slightly:** the paper used R for the models; we use Python with the
  same model types and class weights.

**What we add beyond the paper:**
* A **fair version** that keeps the test people out of the bacteria selection.
* **TabPFN-3.5**, a pretrained model the paper did not test. It beats every model of the paper
  and our own tree models, in all versions, and finds MCI better (3-class balanced accuracy
  0.65 vs about 0.56), with no tuning.

**Bottom line:** we reproduce the paper's main findings from raw public data with open code.
With a stricter, fairer test, the performance drops only a little, so the link between gut
bacteria and Alzheimer's in these data is real. Separating MCI from the other groups remains
the hardest part; TabPFN-3.5 improves it the most.

---

## 6. Limitations

* Data come from 14 different studies with different methods; MMUPHin reduces but cannot
  remove all differences.
* MCI has only 170 people, and they come from just 6 studies.
* All results are from cross-validation inside these studies. A test on a completely new study
  (train on some studies, test on another) would show how well the models work for new hospitals.
* Diagnoses come from the original studies; for two studies we took them from the papers' supplements.
* TabPFN-3.5 needs a free Prior Labs account (license + token) to download its weights; it still
  runs entirely on our own computer. TabPFN-v2 is fully open.
* The TabPFN one-model-per-population results use the paper's method (genus selection on all
  people); a fair per-population version is not done yet.

---

## 7. Where to find everything

| What | Where |
|---|---|
| Install and run the pipeline | [README](README.md) |
| Bacteria tables of each study | `results/<study>/full/` |
| Combined table (1,635 people) | `results/merged/` |
| Version 1 results (no correction) | `results/ml/` |
| Version 2 results (paper's method) | `results/ml_paper/A/` |
| Version 3 results (fair version) | `results/ml_paper/B/` |
| Filled benchmark tables (all six scores, mean ± spread) | `results/ml/benchmark_sheet.csv`, `results/ml_paper/A/overall/benchmark_sheet.csv`, `results/ml_paper/B/overall/benchmark_sheet.csv` |
| Paper-style tables (by population) | `results/ml_paper/*/*/paper_style_metrics.csv` |
| TabPFN results (all versions, by population, extra checks) | `results/tabpfn/` |
| Professor's table with every model incl. TabPFN | `results/tabpfn/benchmark_sheet_with_TabPFN.csv` |
| Model code | `Scripts/ml/` |

To rerun all machine-learning steps (about 1 hour on a 16-core PC, then about 1.5 hours for
TabPFN on a graphics card; most of that is TabPFN-v2, while 3.5 needs about 10 minutes):

```bash
bash Scripts/ml/run_paper_method.sh results/merged/merged_genus_counts_filtered.csv results/ml_paper
bash Scripts/ml/run_tabpfn.sh cuda v2 v3.5        # see the README for the TabPFN install and token
```
