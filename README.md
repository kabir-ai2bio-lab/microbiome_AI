# microbiome_informed_disease_prediction

A framework for predicting disease from the gut microbiome:
**raw public sequencing data → genus-abundance matrix → statistics and ML → report.**

It covers the **15 public 16S rRNA datasets** of Alzheimer's disease (AD), mild cognitive
impairment (MCI) and normal controls (NC) used by Wang et al. 2026 (*mSystems* 11:e01754-25),
1,700 participants in total. They are processed the way that paper describes:
SRA Toolkit → FIGARO → DADA2 (QIIME 2) → VSEARCH against SILVA 138 (99%) → genus tables →
merged table with the paper's genus filter.

**New here?** Read the [project overview](OVERVIEW.md): what the project does, the results, and how
they compare with the paper, in plain language.

---

## Contents

```
Scripts/amplicon_16s/
  run_end_to_end.sh            ← one command per dataset: dry run → full run → analysis report
  run_16s.sh                   ← the preprocessing pipeline (activates the conda envs)
  preprocess_16s_amplicon.py   ← SRA → QIIME 2 / DADA2 / VSEARCH-SILVA → genus tables
  analyze_genus.py             ← diversity, PERMANOVA, differential abundance, ML baseline → HTML report
  merge_genus_tables.py        ← combine finished datasets into one matrix (paper's genus filter)
  compare_with_results.py      ← check that your runs are identical to the committed results/
Scripts/ml/
  benchmark_models.py          ← LR, DT, RF, XGBoost, CatBoost; binary and 3-class; nested 5-fold CV
  study_baseline.py            ← control: predicts the label from the study alone (no microbiome data)
  paper_style_metrics.py       ← 3-class metrics in the format of the paper's Table 2, per population
  mmuphin_correct.R            ← MMUPHin batch correction + adonis check (paper: MMUPHin 1.20.0)
  select_genera.R              ← 7 microbiomeMarker methods → candidate genera (paper: 1.4.0)
  run_paper_method.sh          ← the paper's ML method (A) and a leakage-free version (B), end to end
  tabpfn_benchmark.py          ← TabPFN (pretrained model for tables) on the same folds as the other models
  run_tabpfn.sh                ← all TabPFN runs (v2 and 3.5) + the combined table
  combine_sheets.py            ← the benchmark table with every model, mean ± SD
configs/                       ← one YAML per dataset (16 files: PRJNA734525 has two sequencing batches)
labels/                        ← diagnosis labels you supply for the 3 datasets without labels in NCBI
envs/
  setup_local.sh               ← one-time install (Linux / macOS / WSL)
  windows/setup_wsl.ps1        ← Windows: creates the Linux environment, then installs
  ml.yml                       ← conda environment for Scripts/ml/ (Python)
  r_ml.yml                     ← conda environment for the R scripts in Scripts/ml/
  tabpfn_requirements.txt      ← pip packages for TabPFN (GPU)
docs/16S_PREPROCESSING.md      ← technical reference: steps, options, troubleshooting
results/<dataset>/full/        ← finished results of all 14 labelled datasets (section 6)
results/merged/                ← the 14 datasets merged into one matrix (1,635 samples)
results/ml/                    ← machine-learning benchmark on the merged matrix (no batch correction)
results/ml_paper/              ← the paper's method (A) and the leakage-free version (B)
results/tabpfn/                ← TabPFN v2 and 3.5 results; benchmark_sheet_with_TabPFN.csv has every model
OVERVIEW.md                    ← plain-language summary of the project, results and paper comparison
```

## Quick start

```bash
git clone https://github.com/kabir-ai2bio-lab/microbiome_AI.git
cd microbiome_AI
bash envs/setup_local.sh                                                         # 1. install (once)
bash Scripts/amplicon_16s/run_end_to_end.sh --dry-run-only                       # 2. verify (~10-15 min)
CONFIG=configs/PRJNA554111.yaml bash Scripts/amplicon_16s/run_end_to_end.sh      # 3. one dataset
```

Each dataset's results go to `outputs/<dataset>/`. The ML input is
`outputs/<dataset>/full/genus/genus_relative_with_provisional_labels.csv` and the report is
`outputs/<dataset>/full/analysis/analysis_report.html`.

**Already done:** the finished results of all 14 labelled datasets are in `results/`, so ML can
start without re-running anything: one dataset at
`results/<dataset>/full/genus/genus_relative_with_provisional_labels.csv`, or all of them at
`results/merged/merged_genus_relative_filtered.csv` (see [section 6](#6-results)).

---

## Reproduce our results, step by step

The pipeline is deterministic. With the same software (QIIME 2 2026.7, installed by step 2) and
the same public data, every number comes out **identical** to `results/`, whatever the number
of CPU cores. The PRJNA496408 results here are identical to an earlier run on Google Colab.

**1. Get the code.** Linux / macOS / WSL: `git clone https://github.com/kabir-ai2bio-lab/microbiome_AI.git`.
On Windows without git, use **Code → Download ZIP** on GitHub and unzip it.

**2. Install (once, 20–60 min).** Linux / macOS:

```bash
cd microbiome_AI
bash envs/setup_local.sh
```

On Windows, run `powershell -ExecutionPolicy Bypass -File envs\windows\setup_wsl.ps1` in PowerShell
from the unzipped folder, then open Linux with `wsl -d BiomeFM -u root` and `cd ~/microbiome_AI`
([details](#windows)). Every command below runs in that Linux shell.

**3. Check the installation (~15 min).**

```bash
bash Scripts/amplicon_16s/run_end_to_end.sh --dry-run-only
```

It must end with `REPRODUCIBILITY CHECK PASSED` (3 samples, 71 ASVs, see
[Verify the installation](#verify-the-installation)). If it does not, stop here: the full runs
will not match either.

**4. Run one small dataset (~30 min)** and compare it with the committed result:

```bash
CONFIG=configs/PRJNA801673.yaml bash Scripts/amplicon_16s/run_end_to_end.sh
source ~/miniforge3/etc/profile.d/conda.sh && conda activate rachis-qiime2-2026.7
python Scripts/amplicon_16s/compare_with_results.py PRJNA801673
```

The full run also logs `REPRODUCIBILITY CHECK PASSED` (every config holds the reference ASV and
read counts), and the comparison prints `PRJNA801673  IDENTICAL`. It checks the samples, labels,
ASV count, DADA2 reads per sample, and every value of the genus table.

**5. Run all 14 datasets (~63 h on 16 threads, ~90 GB disk)** with the loop in
[section 4](#all-datasets), inside `tmux` so it survives closing the terminal. Rerunning the same
command resumes where it stopped. Then merge and compare everything:

```bash
python Scripts/amplicon_16s/merge_genus_tables.py
python Scripts/amplicon_16s/compare_with_results.py      # one line per dataset + merged: IDENTICAL
```

| Run time on 16 threads | Datasets |
|---|---|
| under 1 h | PRJNA801673, PRJEB51982, PRJEB86129, PRJNA770746 |
| 1–3 h | PRJNA690972, PRJNA792014, PRJNA554111, PRJNA496408_figaro |
| 4–5 h | PRJNA489760, PRJNA734525_batch2, PRJNA633959 |
| 8–13 h | PRJNA946900, PRJNA734525_batch1, PRJNA811324, PRJNA855571 |

Expect 3–4× longer on a 4-core laptop. Per-step times of our runs are in
`results/<dataset>/full/step_timings.json`.

**If something differs:** check the QIIME 2 version in the log (`qiime --version` must say 2026.7),
and the `expected_results_check.json` file in `~/biomefm_runs/<dataset>/cohorts/full/`, which lists
the numbers that differ. If NCBI ever changes a project's metadata, the pipeline stops at the first
step with a message about the sample or group counts, so it never silently uses other samples.

---

## 1. The 15 datasets

Every config reproduces the sample selection of the paper's Table 1: the pipeline checks the
run count and group counts against it and stops if NCBI gives anything else.

| # | Dataset (config) | Samples | AD / MCI / NC | Reads | Notes |
|---|---|---|---|---|---|
| 1 | PRJNA496408 | 93 | 33 / 32 / 28 | V3–V4, 2×300 | FIGARO run in `results/PRJNA496408_figaro/`; the Colab-identical run in `results/PRJNA496408/` |
| 2 | PRJNA633959 | 171 | 100 / – / 71 | V3–V4, 2×300 | |
| 3 | PRJNA489760 | 90 | 30 / 30 / 30 | V3–V4, 2×300 | stool runs only (the other 90 runs are blood) |
| 4 | PRJNA611839 | 65 | 21 / – / 44 | V3–V4, 2×301 | ⚠ labels needed ([section 5](#5-the-3-datasets-without-labels-in-ncbi)) |
| 5 | PRJNA554111 | 86 | 43 / – / 43 | V3–V4, 2×301 | |
| 6 | PRJNA946900 | 438 | 225 / 38 / 175 | V4–V5, 2×238 | mixed read orientation, re-oriented automatically |
| 7 | PRJNA792014 | 26 | 13 / – / 13 | V3–V4, 2×250 | |
| 8 | PRJNA855571 | 165 | 125 / – / 40 | V3–V4, single (merged) | gut runs only (the other 171 are oral) |
| 9 | PRJNA690972 | 46 | – / 13 / 33 | V3–V4, single (merged) | labels from the original paper (`labels/`) |
| 10 | PRJNA811324 | 84 | 41 / – / 43 | V3–V4, single (merged) | ASVs in ≥ 2 samples only (`asv_filter`, see Caveats) |
| 11 | PRJNA734525_batch1 + _batch2 | 62 + 63 | 47 / 27 / 51 | V3–V4, 2×232 and 2×281 | two sequencing batches, each denoised on its own |
| 12 | PRJEB51982 | 50 | 25 / – / 25 | V4, 2×251 | |
| 13 | PRJNA801673 | 60 | – / 30 / 30 | V4, 2×153 | labels from the original paper (`labels/`) |
| 14 | PRJNA770746 | 99 | 45 / – / 54 | V4, 2×251 | stool runs only (the other 99 are oral) |
| 15 | PRJEB86129 | 102 | 51 / – / 51 | V4, single 251 | stool runs only (saliva and a blank excluded) |

**14 datasets are done** (results in `results/`, summary in [section 6](#6-results)). 12 take their labels from NCBI and 2 from their original papers (`labels/`). PRJNA611839 still needs labels from its authors ([section 5](#5-the-3-datasets-without-labels-in-ncbi)).

How each dataset's samples and labels were found (all from NCBI metadata, checked against Table 1):
sample/library name prefixes (e.g. `AD12` / `CON7`), or BioSample attributes such as
`disease`, `host disease status`, `patient_group` or the BioSample title. Every config explains
its own choice in its header comment.

## 2. What you need

| | Minimum | Recommended |
|---|---|---|
| OS | Linux, macOS (Intel or Apple Silicon), or Windows 10/11 (through WSL, set up by the helper script) | Linux |
| CPU | 4 cores | 8+ cores (every core is used automatically) |
| RAM | 16 GB | 32 GB |
| Disk | 2–20 GB per dataset (PRJNA946900 is the largest); ~90 GB for all 14 | |
| Internet | to download the data (NCBI SRA) and the SILVA reference | |

**Run time.** The slowest step is taxonomy assignment (VSEARCH against SILVA), which grows
with the number of distinct sequences (ASVs) and shrinks with more cores. Measured on 16 threads
(Ryzen 7 5800X): PRJNA496408 (93 samples) took 93 min, of which VSEARCH was 71 min. Expect
0.4–12.5 h per dataset on 16 threads (63 h for the 14 labelled datasets), and 3–4× longer on a
4-core laptop. The SILVA reference is downloaded once (~5 min) and shared by all datasets.

## 3. Install

### Linux or macOS

```bash
git clone https://github.com/kabir-ai2bio-lab/microbiome_AI.git
cd microbiome_AI
bash envs/setup_local.sh
```

This installs into your home folder. No admin rights are needed, except `apt` packages
on Ubuntu and Rosetta 2 on Apple Silicon Macs (QIIME 2 only ships Intel macOS builds).
It creates:

| conda env | contents |
|---|---|
| `rachis-qiime2-2026.7` | QIIME 2 2026.7 with cutadapt, DADA2, feature-classifier, RESCRIPt, taxa |
| `biomefm-tools` | SRA Toolkit (`prefetch`, `fasterq-dump`), `pigz` |
| `figaro` | FIGARO (chooses DADA2 truncation lengths), pinned version, cloned to `~/opt/figaro` |

The script can be re-run safely. Anything already installed is skipped.

### Windows

QIIME 2 does not run natively on Windows, so it runs inside Linux (WSL). In PowerShell,
from the repository folder:

```powershell
powershell -ExecutionPolicy Bypass -File envs\windows\setup_wsl.ps1
```

The helper creates an Ubuntu environment called `BiomeFM` and installs everything inside it.
If CPU virtualization is turned off in the BIOS, it falls back to WSL1 automatically.
If Windows asks for a reboot, reboot and run the script again. Afterwards, open the
Linux shell and continue there:

```powershell
wsl -d BiomeFM -u root
cd ~/microbiome_AI
```

### Verify the installation

```bash
bash Scripts/amplicon_16s/run_end_to_end.sh --dry-run-only
```

This runs **every pipeline step** on 3 samples of PRJNA496408 (5,000 read pairs each).
DADA2 is deterministic, so a correct installation reproduces these numbers **exactly**:

| Sample | Group | Reads in | Reads after DADA2 |
|---|---|---|---|
| SRR8061802 | MCI | 4,992 | 3,558 |
| SRR8061776 | AD | 4,990 | 3,203 |
| SRR8061756 | NC | 4,994 | 3,082 |

That gives **71 ASVs**, and the log prints `REPRODUCIBILITY CHECK PASSED`. If the numbers
differ, check that QIIME 2 2026.7 was installed.

## 4. Run the datasets

### One dataset

```bash
CONFIG=configs/PRJNA554111.yaml bash Scripts/amplicon_16s/run_end_to_end.sh --dry-run-only   # ~10 min check
CONFIG=configs/PRJNA554111.yaml bash Scripts/amplicon_16s/run_end_to_end.sh                  # full run + report
```

The dry run processes 2–3 samples (one per group) through every step and stops on any
problem (wrong sample counts, primers not found, too few reads kept), so start with it.
The full run then downloads every sample, denoises all of them in **one joint DADA2 run**,
assigns taxonomy and writes the genus tables and the analysis report.

### All datasets

```bash
for c in PRJNA792014 PRJNA690972 PRJEB51982 PRJNA801673 PRJNA811324 PRJNA554111 PRJNA734525_batch1 PRJNA734525_batch2 \
         PRJNA496408_figaro PRJNA489760 PRJNA770746 PRJEB86129 PRJNA855571 PRJNA633959 PRJNA946900; do
  CONFIG=configs/$c.yaml bash Scripts/amplicon_16s/run_end_to_end.sh || echo "FAILED: $c"
done
```

These, plus `PRJNA496408_figaro` (PRJNA496408 with FIGARO, as in the paper), are the 14 datasets
that have labels, smallest first. Their finished results are already in `results/`. Add PRJNA611839 once its label file exists ([section 5](#5-the-3-datasets-without-labels-in-ncbi)).

* **Long runs:** start them inside `tmux` (or `screen`) so they survive closing the terminal.
* **Interrupted?** Run the same command again. Finished steps (downloads, QIIME
  artifacts, SILVA) are skipped automatically.
* **Options** (environment variables): `THREADS=8` limits CPU use, `EXPORT_DIR=/path`
  changes the output folder (default `outputs/`), and `COMPARE_TO=/path/to/matrix.csv`
  compares the result with a previous one.

### Merge the datasets into one matrix

```bash
source ~/miniforge3/etc/profile.d/conda.sh && conda activate rachis-qiime2-2026.7
python Scripts/amplicon_16s/merge_genus_tables.py            # every finished dataset in outputs/
```

This writes `outputs/merged/`: one samples × genera table with `Dataset`, `Project` and
`Diagnosis_provisional` columns, before and after the paper's filter (keep genera present in at
least 2 samples and at least 0.001% of all reads). The two PRJNA734525 batches are joined here.
When both `PRJNA496408` and `PRJNA496408_figaro` are present, only the FIGARO run is used.
The merged result of the 14 datasets is already in `results/merged/`.
The paper then removes study effects with MMUPHin (R package); that step is not part of this
repository yet.

## 5. The 3 datasets without labels in NCBI

PRJNA611839, PRJNA801673 and PRJNA690972 have no diagnosis in their NCBI metadata.

* **PRJNA801673** and **PRJNA690972**: the labels were taken from the original papers' supplementary
  tables and are in `labels/`. They reproduce the paper's counts exactly, so these run like the others.
* **PRJNA611839**: its paper publishes no per-sample table, so the labels must come from the authors.
  The pipeline stops with a clear message until `labels/PRJNA611839.csv` exists.

See [labels/README.md](labels/README.md).

## 6. Results

### The 14 finished datasets

Full runs finished on 2026-11-09 (QIIME 2 2026.7, 16 threads). Every dataset passed all QC gates,
kept every selected sample, and matches the paper's Table 1 sample and group counts.
Each one is in `results/<dataset>/full/`.

| Dataset | Samples | AD / MCI / NC | DADA2 truncation (F/R), maxEE | ASVs | Genus columns (after filter) | Median DADA2 retention |
|---|---|---|---|---|---|---|
| PRJNA792014 | 26 | 13 / – / 13 | FIGARO 218/223, 2/1 | 2,067 | 295 (214) | 58.8% |
| PRJNA690972 | 46 | – / 13 / 33 | single-end, full length, 2 | 2,202 | 336 (195) | 89.1% |
| PRJEB51982 | 50 | 25 / – / 25 | FIGARO 126/147, 1/2 | 2,849 | 217 (168) | 86.1% |
| PRJNA801673 | 60 | – / 30 / 30 | FIGARO 133/132, 1/1 | 2,609 | 214 (168) | 77.4% |
| PRJNA734525_batch1 | 62 | 17 / 27 / 18 | FIGARO 229/218, 3/3 | 4,357 | 217 (177) | 52.7% |
| PRJNA734525_batch2 | 63 | 30 / – / 33 | FIGARO 235/212, 3/3 | 4,546 | 252 (184) | 71.2% |
| PRJNA811324 | 84 | 41 / – / 43 | single-end, full length, 2 | 7,435 of 65,074 | 743 (491) | 74.5% |
| PRJNA554111 | 86 | 43 / – / 43 | FIGARO 265/184, 2/1 | 2,964 | 288 (194) | 75.1% |
| PRJNA489760 | 90 | 30 / 30 / 30 | FIGARO 254/195, 2/2 | 2,876 | 248 (182) | 74.7% |
| PRJNA496408_figaro | 93 | 33 / 32 / 28 | FIGARO 250/199, 3/3 | 3,771 | 298 (187) | 69.2% |
| PRJNA770746 | 99 | 45 / – / 54 | FIGARO 159/114, 1/1 | 4,136 | 200 (160) | 70.9% |
| PRJEB86129 | 102 | 51 / – / 51 | single-end, 240, 2 | 3,743 | 258 (190) | 89.4% |
| PRJNA855571 | 165 | 125 / – / 40 | single-end, full length, 2 | 9,011 | 425 (247) | 58.0% |
| PRJNA633959 | 171 | 100 / – / 71 | FIGARO 252/197, 2/3 | 4,620 | 281 (197) | 49.0% |
| PRJNA946900 | 438 | 225 / 38 / 175 | FIGARO 218/182, 2/1 | 9,816 | 326 (168) | 76.4% |
| **merged** | **1,635** | **778 / 170 / 687** | | | **1,032 (348)** | |

`results/PRJNA496408/full/` also keeps the earlier PRJNA496408 run with the Colab settings (250/240,
2,002 ASVs; see [Reference results](#reference-results-prjna496408)). The merge uses the FIGARO run.
The 1,635 merged samples are the paper's 1,700 minus the 65 of PRJNA611839 (no labels yet).

**Merged matrix** (`results/merged/`, from `merge_genus_tables.py`):

| File | What it is |
|---|---|
| `merged_genus_relative_filtered.csv` | **ML input for all datasets**: 1,635 samples × 348 genera + `Dataset`, `Project`, `Diagnosis_provisional` |
| `merged_genus_counts_filtered.csv` | the same as counts |
| `merged_genus_counts.csv`, `merged_genus_relative.csv` | all 1,032 genus columns, before the filter |
| `merged_summary.csv` | samples per dataset and group |

No batch correction has been applied yet. The paper uses MMUPHin for that.

### Files per dataset

`outputs/<dataset>/full/` (the same layout as `results/<dataset>/full/`):

| File | What it is |
|---|---|
| `genus/genus_relative_with_provisional_labels.csv` | **ML input**: samples × genera (relative abundance) + `Diagnosis_provisional` |
| `genus/genus_counts.csv`, `genus_relative_abundance.csv` | the same without labels (counts / proportions) |
| `genus/*_filtered_single_project.csv` | genera present in ≥2 samples and ≥0.001% of reads |
| `analysis/analysis_report.html` | **report**: QC, composition, alpha/beta diversity, differential abundance, ML baseline |
| `analysis/*.csv` | every table in the report |
| `dada2_per_sample_stats.csv`, `pre_dada2_qc.csv` | read counts through each step, per sample |
| `asv_taxonomy_consensus.csv` | taxonomy for every ASV |
| `figaro/` | FIGARO report; `dada2_params.json` = the truncation / maxEE DADA2 used |
| `*.qzv` | QIIME 2 quality plots, viewable at <https://view.qiime2.org> |
| `run_provenance.json` | every parameter and tool version used (`dada2_used` = truncation actually applied) |
| `asv_filter_report.csv`, `asv_filter.json` | only PRJNA811324: ASVs and reads kept per sample by `asv_filter` |

The analysis report contains:

1. **QC**: read depth and DADA2 retention by group
2. **Composition**: top genera per group
3. **Alpha diversity**: Shannon, Simpson, observed genera (rarefied), Kruskal-Wallis / Mann-Whitney
4. **Beta diversity**: Bray-Curtis PCoA, PERMANOVA (overall and pairwise)
5. **Differential abundance**: CLR transform, nonparametric tests, BH-FDR
6. **ML baseline**: random forest and logistic regression for every pair of groups (and 3-class
   when there are three), with repeated stratified CV AUC and a label-permutation test
7. **Reproduction check** against a reference matrix (with `COMPARE_TO`)

To re-run only the analysis on an existing result:

```bash
source ~/miniforge3/etc/profile.d/conda.sh && conda activate rachis-qiime2-2026.7
python Scripts/amplicon_16s/analyze_genus.py --cohort-dir ~/biomefm_runs/<dataset>/cohorts/full
```

## Reference results (PRJNA496408)

Produced on 2026-10-22 by the full run (16 threads, 93 min) and committed in
[`results/PRJNA496408/full/`](results/PRJNA496408/full/). The genus matrix is
**identical** to the original Colab run: all 93 samples, every value and every label.

| | |
|---|---|
| Samples | 93 (AD 33, MCI 32, NC 28; provisional labels) |
| Reads | 4,295,280 raw pairs → 3,054,807 after DADA2 (median retention 71.96%, range 48.7–78.9%) |
| Features | 2,002 ASVs → 224 named genera (162 after the prevalence/abundance filter) |
| ML input | [`genus/genus_relative_with_provisional_labels.csv`](results/PRJNA496408/full/genus/genus_relative_with_provisional_labels.csv) (93 × 225 + label) |

| Analysis | Result |
|---|---|
| Alpha diversity | Shannon differs between groups (Kruskal-Wallis p = 0.015); observed genera p = 0.083 |
| Beta diversity | Bray-Curtis PERMANOVA R² = 0.063, p = 0.001; all pairwise comparisons p < 0.05 |
| Differential abundance | no genus significant after BH-FDR; top candidates *[Eubacterium] hallii group*, *Bacteroides*, *[Eubacterium] brachy group*, *Klebsiella*, *Alistipes* |
| ML baseline (5-fold CV × 10, logistic L2) | AD vs MCI AUC 0.80 ± 0.11 (perm p = 0.005); MCI vs NC 0.74 ± 0.12 (p = 0.02); AD vs NC 0.64 ± 0.16 (p = 0.08); 3-class 0.72 ± 0.08 (p = 0.005) |
| ML baseline (random forest) | AD vs MCI 0.74; MCI vs NC 0.69; AD vs NC 0.56; 3-class 0.64 |

Sequencing depth also differs between groups (Kruskal-Wallis p = 0.045), which can
contribute to the diversity and ML differences. With 93 samples and provisional labels,
these are exploratory baselines, not validated findings.

## Machine-learning benchmark (merged matrix, 14 datasets)

Five models on the merged matrix (`results/merged/merged_genus_counts_filtered.csv`:
1,635 labelled samples (AD 778, MCI 170, NC 687) × 348 genera after the paper's filter).

```bash
mamba env create -f envs/ml.yml          # once
conda activate ml
python Scripts/ml/benchmark_models.py --outdir results/ml --sheet results/ml/benchmark_sheet.csv
python Scripts/ml/study_baseline.py --input results/merged/merged_genus_counts_filtered.csv \
       --out results/ml/study_baseline_folds.csv
python Scripts/ml/paper_style_metrics.py --oof results/ml/benchmark_oof_predictions.csv \
       --out results/ml/paper_style_metrics.csv
```

The benchmark took 25 minutes on 16 threads; the other two scripts take less than a minute.

How the models are trained and tested:

* **Features:** each sample's genus counts → relative abundance → log10(x + 10⁻⁶); standardised for LR only.
* **Outer CV:** stratified 5-fold, with strata = diagnosis × dataset so every fold contains every
  study; seed 42; the same folds for every model.
* **Tuning:** grid search with an inner 3-fold CV on the training folds only (AUROC), so test
  samples are never used for training or tuning. The grids are in `benchmark_provenance.json` and
  the chosen values in `benchmark_best_params.json`.
* **Class weights** are balanced in every model.
* **Metrics:** binary (AD+MCI = positive vs NC): precision, recall and F1 of the positive class.
  3-class: macro averages, and AUROC is macro one-vs-rest (so balanced accuracy = macro recall).

Results (mean ± SD over the 5 outer folds):

| Model | Binary bal. acc | Binary F1 | Binary AUROC | 3-class bal. acc | 3-class F1 | 3-class AUROC |
|---|---|---|---|---|---|---|
| LR | 0.678 ± 0.028 | 0.703 ± 0.023 | 0.735 ± 0.037 | 0.613 ± 0.058 | 0.573 ± 0.039 | 0.780 ± 0.021 |
| DT | 0.624 ± 0.018 | 0.676 ± 0.013 | 0.671 ± 0.024 | 0.508 ± 0.028 | 0.469 ± 0.039 | 0.688 ± 0.029 |
| RF | 0.728 ± 0.014 | 0.766 ± 0.018 | 0.843 ± 0.009 | 0.562 ± 0.009 | 0.571 ± 0.013 | 0.855 ± 0.012 |
| XGBoost | **0.753 ± 0.007** | **0.796 ± 0.008** | **0.847 ± 0.009** | 0.576 ± 0.011 | 0.587 ± 0.015 | **0.861 ± 0.012** |
| CatBoost | 0.735 ± 0.021 | 0.779 ± 0.021 | 0.839 ± 0.009 | 0.581 ± 0.030 | **0.590 ± 0.035** | 0.853 ± 0.016 |
| *Study only (control)* | *0.583* | *0.668* | *0.615* | *0.579* | *0.508* | *0.722* |

All six metrics per task are in [`results/ml/benchmark_sheet.csv`](results/ml/benchmark_sheet.csv)
and per fold in `benchmark_folds.csv`; every sample's out-of-fold prediction is in
`benchmark_oof_predictions.csv`.

**Read with care.** The control row predicts the label from the study a sample comes from, with no
microbiome data. For the binary task the models are far above it (AUROC 0.84 vs 0.62), but for
3-class the study alone already reaches balanced accuracy 0.58 and AUROC 0.72, because MCI
samples come from only 6 studies. Part of the 3-class performance is therefore recognising the
study, not the disease.

**Comparison with Wang et al. 2026, Table 2** (3-class, macro; `paper_style_metrics.csv`):

| | Sens | Spec | PPV | NPV | F1 | AUC (95% CI) |
|---|---|---|---|---|---|---|
| Paper RF (N = 1,700) | 0.705 | 0.728 | 0.545 | 0.840 | 0.575 | 0.773 (0.754–0.794) |
| This repo, RF (N = 1,635) | 0.562 | 0.819 | 0.629 | 0.828 | 0.570 | 0.854 (0.839–0.869) |
| Paper XGBoost | 0.672 | 0.721 | 0.518 | 0.808 | 0.549 | 0.744 (0.725–0.765) |
| This repo, XGBoost | 0.576 | 0.824 | 0.624 | 0.831 | 0.587 | 0.860 (0.845–0.875) |

By population (RF AUC, paper vs this repo): Chinese 0.826 vs 0.909, Turkish + Kazakh 0.770 vs 0.703,
American + Canadian 0.628 vs 0.675. The two are not directly comparable:
* the paper removed between-study differences with MMUPHin, which this benchmark does not do;
* the paper used 35 genera selected by 7 differential-abundance methods on all samples, while this
  benchmark uses all 348 genera;
* the paper trained a separate model per population, while this benchmark trains one model on all
  samples and scores each population;
* PRJNA611839 (65 samples) has no labels here yet.

### The paper's method: MMUPHin + 7-method genus selection

`Scripts/ml/run_paper_method.sh` adds the paper's two missing steps and runs two versions:

* **A, the paper's method:** MMUPHin 1.20.0 batch correction (study as batch, diagnosis as
  covariate) and the 7 microbiomeMarker 1.4.0 methods (Kruskal-Wallis, DESeq2, edgeR, voom, LEfSe,
  metagenomeSeq with the multi-group ZIG model, ANCOM; package defaults) on all samples. The genera
  found by all 7 methods are the features. Then: overall models, the ≥ 5-methods sensitivity
  analysis, and one model per population.
* **B, leakage-free:** MMUPHin without labels, and the 7 methods run again inside each training
  fold, so test samples never influence the features.

```bash
mamba env create -f envs/r_ml.yml        # once; then install MMUPHin 1.20.0 as described in the file
bash Scripts/ml/run_paper_method.sh results/merged/merged_genus_counts_filtered.csv results/ml_paper
```

It takes about 35 minutes on 16 threads.

| | Paper | A (paper's method) | B (leakage-free) |
|---|---|---|---|
| Study R² before → after MMUPHin (adonis, Bray-Curtis) | 19.29% → 7.00% | 18.30% → 4.28% | 18.30% → 3.90% |
| Genera found by all 7 methods | 35 | 46 | 35–38 per fold |
| 3-class RF AUC (95% CI) | 0.773 (0.754–0.794) | 0.822 (0.805–0.838) | 0.808 (0.790–0.825) |
| 3-class XGBoost AUC | 0.744 | 0.825 | 0.802 |
| 3-class GBM AUC | 0.734 | 0.803 | 0.767 |
| RF AUC: Chinese / Turkish + Kazakh / American + Canadian | 0.826 / 0.770 / 0.628 | 0.886 / 0.740 / 0.633 | – |
| ≥ 5 methods: genera, RF AUC | 78, 0.791 | 98, 0.834 | – |

The full tables (all models, both tasks, all metrics) are in `results/ml_paper/`, and the
comparison is explained in plain language in [OVERVIEW.md](OVERVIEW.md).

### TabPFN (a pretrained model for tables)

[TabPFN](https://github.com/PriorLabs/TabPFN) is a transformer pretrained on millions of synthetic
tables. It predicts a new table in one forward pass, with no training or tuning on our data.
`Scripts/ml/tabpfn_benchmark.py` runs it on **the same 5 outer folds and features** as the other
models (`balance_probabilities=True`, package defaults otherwise), for TabPFN-v2 (open weights) and
TabPFN-3.5 (needs a free Prior Labs account and `TABPFN_TOKEN`; everything runs locally).

```bash
pip install -r envs/tabpfn_requirements.txt --extra-index-url https://download.pytorch.org/whl/cu128
export TABPFN_TOKEN=...                   # only for v2.5 and newer; never commit it
bash Scripts/ml/run_tabpfn.sh cuda v2 v3.5
```

On an RTX 3080, TabPFN-3.5 takes about 1 minute per task with 348 genera; TabPFN-v2 about 9 minutes.

AUROC (mean of the 5 folds), best tree model vs TabPFN:

| Version | Binary: best tree / v2 / 3.5 | 3-class: best tree / v2 / 3.5 | 3-class bal. acc: best tree / 3.5 |
|---|---|---|---|
| 1. No correction (348 genera) | 0.847 / 0.815 / **0.864** | 0.861 / 0.842 / **0.879** | 0.581 / **0.715** |
| 2. Paper's method (MMUPHin + 46 genera) | 0.814 / 0.808 / **0.848** | 0.826 / 0.809 / **0.844** | 0.558 / **0.651** |
| 3. Leakage-free (MMUPHin + 35–38 genera per fold) | 0.815 / 0.790 / **0.835** | 0.809 / 0.784 / **0.827** | 0.547 / **0.628** |

Paper-style comparison (3-class, macro, 95% bootstrap CI of the AUC):

| | Sens | Spec | PPV | NPV | F1 | AUC (95% CI) |
|---|---|---|---|---|---|---|
| Paper RF | 0.705 | 0.728 | 0.545 | 0.840 | 0.575 | 0.773 (0.754–0.794) |
| RF, paper's method | 0.535 | 0.813 | 0.595 | 0.822 | 0.534 | 0.822 (0.805–0.838) |
| TabPFN-3.5, paper's method | 0.651 | 0.827 | 0.610 | 0.808 | 0.578 | 0.843 (0.827–0.858) |
| TabPFN-3.5, leakage-free | 0.628 | 0.815 | 0.595 | 0.796 | 0.552 | 0.826 (0.809–0.841) |

One model per population (3-class AUC, paper's method): Chinese — paper RF 0.826, our RF 0.886,
TabPFN-3.5 **0.908** (0.893–0.921); Turkish + Kazakh — 0.770, 0.740, 0.745 (0.698–0.791);
American + Canadian — 0.628, 0.633, 0.642 (0.592–0.687). TabPFN-v2: 0.883 / 0.722 / 0.607.

Extra checks (AUROC binary / 3-class): TabPFN-3.5 on all 348 genera after MMUPHin, without genus
selection, 0.846 / 0.854 (vs 0.848 / 0.844 with the 46 genera); on raw relative abundance without
the log transform, 0.854 / 0.875 (vs 0.864 / 0.879 with it).

**In short:** TabPFN-3.5 has the best AUROC in every version and a much better 3-class balanced
accuracy (it finds more MCI), with no tuning. The older TabPFN-v2 is slightly below the tree
models. All tables are in `results/tabpfn/`; the professor's sheet with every model is
`results/tabpfn/benchmark_sheet_with_TabPFN.csv`.

## 7. Adding a new dataset

Copy the config of a similar dataset (same read layout and primers) to
`configs/<BioProject>.yaml` and edit it. The keys:

| Key | Meaning |
|---|---|
| `project` / `dataset` | NCBI BioProject; optional `dataset` name for the output folder (e.g. one sequencing batch) |
| `layout` | `paired` (default) or `single` |
| `expected` | run count and group counts from the publication; the pipeline stops if the metadata gives anything else |
| `labels` | the metadata column with the diagnosis, and either `regex` (+ `map`, e.g. `CON` → `NC`) or `patterns` ({group: regex}); or `file` for labels you supply |
| `biosample_attributes` | `true` when the diagnosis or sample type is only in the NCBI BioSample record |
| `include` / `include_regex` | keep only matching runs, e.g. `isolation_source: feces` when a project also has oral or blood samples |
| `primers` | primers at the start of R1 / R2 (`r1`, `r2`), optional `r1_3prime` for reads spanning the whole amplicon, or `null` when the reads start after the primer |
| `reorient` | `true` for libraries sequenced in both orientations |
| `dada2.truncation` | `figaro` (paired-end: FIGARO's best truncation and maxEE, as in the paper) or `config` (`trunc_f` / `trunc_r` / `max_ee_*`, needed for single-end) |
| `figaro` | amplicon length without primers, and primer lengths including any spacer before them |
| `asv_filter` | optional `{min_samples: n}`: name only ASVs found in ≥ n samples (for data where DADA2 keeps an unusually large number of single-sample ASVs) |
| `expected_results` | reference numbers; a matching run logs `REPRODUCIBILITY CHECK PASSED` |

Check the primers against a few raw reads (`fastq-dump -X 3000 --split-files <run>`), then
run the dry run and look at `pre_dada2_qc.csv` and `figaro/` before the full run.

## Caveats

* Diagnosis labels are **inferred** from NCBI metadata (sample names or BioSample attributes),
  not from verified clinical records. Their counts match the paper's Table 1.
* Primers and amplicon regions were inferred from the reads, not from the original protocols.
* The paper does not report DADA2 or VSEARCH settings. Paired-end datasets use FIGARO's choice;
  single-end datasets (FIGARO cannot model them) use full-length reads or a quality-based
  truncation stated in their config. PRJNA496408 keeps the fixed settings of the original
  Colab run (250/240), so its results stay identical to that run; `PRJNA496408_figaro` is the
  same samples with FIGARO, and the merged matrix uses it.
* **PRJNA811324** (deviation from the exact method): its reads have only 4 binned quality values,
  so DADA2 kept 65,074 ASVs (other datasets have 2,000–10,000). 89% of them occur in a single
  sample and hold 5.1% of the reads, and naming all of them with VSEARCH would take about 40 h.
  Only the 7,435 ASVs found in ≥ 2 samples (94.9% of reads) were assigned taxonomy
  (`asv_filter: {min_samples: 2}`). Genera present in only one sample are removed by the paper's
  genus filter anyway, so the filtered tables are affected very little.
* DADA2 retention is lowest for PRJNA633959 (median 49%) and PRJNA734525_batch1 (52.7%); every
  sample is still above the 20% QC gate.
* Genus assignment uses a permissive 90% VSEARCH identity.
* The per-dataset analysis reports (`analyze_genus.py`) use no batch correction, so treat their
  p-values and AUCs as exploratory. The merged-matrix ML includes MMUPHin (`results/ml_paper/`,
  `results/tabpfn/`).
* All ML results are 5-fold cross-validation within the 14 studies; a leave-one-study-out test
  (does a model work on a new study?) is not done yet.
