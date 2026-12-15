#!/usr/bin/env bash
# Wang et al. 2026 machine-learning method on the merged matrix, in two versions:
#   A  paper's method: MMUPHin (diagnosis as covariate) and 7-method genus selection on ALL samples,
#      then 5-fold CV (overall, >= 5 methods sensitivity analysis, and one model per population)
#   B  leakage-free: MMUPHin without labels, genus selection repeated inside each training fold
#
#   bash Scripts/ml/run_paper_method.sh [INPUT] [OUTDIR]       (run from the repository root)
# Needs the conda envs `rml` (envs/r_ml.yml) and `ml` (envs/ml.yml).
set -euo pipefail
IN=${1:-results/merged/merged_genus_counts_filtered.csv}
OUT=${2:-outputs/ml_paper}
J=${JOBS:-$(nproc)}
S=Scripts/ml
source ~/miniforge3/etc/profile.d/conda.sh
mkdir -p $OUT/A $OUT/B
CHINESE=PRJNA496408,PRJNA633959,PRJNA489760,PRJNA611839,PRJNA554111,PRJNA946900,PRJNA792014,PRJNA855571,PRJNA690972
TURKKAZ=PRJNA811324,PRJNA734525
AMERCAN=PRJEB51982,PRJNA801673,PRJNA770746,PRJEB86129
step() { echo; echo "=== $* ($(date +%H:%M:%S))"; }

# ---------------- A: paper's method ----------------
conda activate rml
step "A1 MMUPHin (covariate: diagnosis)"
[ -s $OUT/A/adjusted.csv ] || Rscript $S/mmuphin_correct.R --input $IN --out $OUT/A/adjusted.csv --report $OUT/A/mmuphin_report.csv
step "A2 7-method genus selection on all samples"
[ -s $OUT/A/selection_all.csv ] || Rscript $S/select_genera.R --input $OUT/A/adjusted.csv --out $OUT/A/selection_all.csv
conda activate ml
step "A3 overall, genera found by all 7 methods"
[ -s $OUT/A/overall/benchmark_folds.csv ] || python $S/benchmark_models.py --input $OUT/A/adjusted.csv --features $OUT/A/selection_all.csv --min-methods 7 \
  --models LR,DT,RF,GBM,XGBoost,CatBoost --outdir $OUT/A/overall --sheet $OUT/A/overall/benchmark_sheet.csv --jobs $J
python $S/paper_style_metrics.py --oof $OUT/A/overall/benchmark_oof_predictions.csv --out $OUT/A/overall/paper_style_metrics.csv
step "A4 sensitivity analysis, genera found by >= 5 methods"
[ -s $OUT/A/overall_5methods/benchmark_folds.csv ] || python $S/benchmark_models.py --input $OUT/A/adjusted.csv --features $OUT/A/selection_all.csv --min-methods 5 \
  --models RF,GBM,XGBoost --tasks 3class --outdir $OUT/A/overall_5methods --jobs $J
python $S/paper_style_metrics.py --oof $OUT/A/overall_5methods/benchmark_oof_predictions.csv --out $OUT/A/overall_5methods/paper_style_metrics.csv
for pop in chinese:$CHINESE turkish_kazakh:$TURKKAZ american_canadian:$AMERCAN; do
  step "A5 population ${pop%%:*}"
  [ -s $OUT/A/${pop%%:*}/benchmark_folds.csv ] || python $S/benchmark_models.py --input $OUT/A/adjusted.csv --features $OUT/A/selection_all.csv --min-methods 7 \
    --subset ${pop#*:} --models RF,GBM,XGBoost --tasks 3class --outdir $OUT/A/${pop%%:*} --jobs $J
  python $S/paper_style_metrics.py --oof $OUT/A/${pop%%:*}/benchmark_oof_predictions.csv --out $OUT/A/${pop%%:*}/paper_style_metrics.csv
done

# ---------------- B: leakage-free ----------------
conda activate rml
step "B1 MMUPHin (no labels)"
[ -s $OUT/B/adjusted.csv ] || Rscript $S/mmuphin_correct.R --input $IN --out $OUT/B/adjusted.csv --report $OUT/B/mmuphin_report.csv --covariate none
conda activate ml
python $S/benchmark_models.py --input $OUT/B/adjusted.csv --folds-out $OUT/B/folds.csv --outdir $OUT/B
conda activate rml
step "B2 7-method genus selection inside each training fold (5 in parallel)"
for k in 1 2 3 4 5; do
  [ -s $OUT/B/selection_fold$k.csv ] || Rscript $S/select_genera.R --input $OUT/B/adjusted.csv --folds $OUT/B/folds.csv \
     --fold $k --out $OUT/B/selection_fold$k.csv > $OUT/B/selection_fold$k.log 2>&1 &
done
wait; cat $OUT/B/selection_fold*.log
conda activate ml
step "B3 overall, genera found by all 7 methods in the training folds"
python $S/benchmark_models.py --input $OUT/B/adjusted.csv --fold-features "$OUT/B/selection_fold{fold}.csv" --min-methods 7 \
  --models LR,DT,RF,GBM,XGBoost,CatBoost --outdir $OUT/B/overall --sheet $OUT/B/overall/benchmark_sheet.csv --jobs $J
python $S/paper_style_metrics.py --oof $OUT/B/overall/benchmark_oof_predictions.csv --out $OUT/B/overall/paper_style_metrics.csv
step "ALL DONE"
