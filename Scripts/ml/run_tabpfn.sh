#!/usr/bin/env bash
# TabPFN on the same 5 outer folds as benchmark_models.py, for the three feature versions,
# one model per population (paper's method), and two extra checks.
#
#   bash Scripts/ml/run_tabpfn.sh [cuda|cpu] [versions...]      e.g.  bash Scripts/ml/run_tabpfn.sh cuda v2 v3.5
#
# Needs results/ml_paper from run_paper_method.sh. TabPFN v2.5 and newer need a free Prior Labs
# account: accept the model license at https://ux.priorlabs.ai and export TABPFN_TOKEN=<your token>
# (never commit the token). Finished runs are skipped.
set -euo pipefail
DEV=${1:-cuda}; shift || true
VERSIONS=${*:-v2 v3.5}
S=Scripts/ml; O=results/tabpfn; P=results/ml_paper
IN=results/merged/merged_genus_counts_filtered.csv

run() {  # run <version> <out dir> <args...>
  local v=$1 out=$2; shift 2
  [ -f "$out/benchmark_folds.csv" ] && { echo "skip $out"; return; }
  echo "=== $v $out"
  python "$S/tabpfn_benchmark.py" --version "$v" --device "$DEV" --outdir "$out" "$@"
  python "$S/paper_style_metrics.py" --oof "$out/benchmark_oof_predictions.csv" --out "$out/paper_style_metrics.csv"
}

declare -A POP=(
  [chinese]=PRJNA496408,PRJNA633959,PRJNA489760,PRJNA611839,PRJNA554111,PRJNA946900,PRJNA792014,PRJNA855571,PRJNA690972
  [turkish_kazakh]=PRJNA811324,PRJNA734525
  [american_canadian]=PRJEB51982,PRJNA801673,PRJNA770746,PRJEB86129
)

for v in $VERSIONS; do
  run "$v" "$O/$v/1_no_correction" --input "$IN"
  run "$v" "$O/$v/2_paper_method"  --input "$P/A/adjusted.csv" --features "$P/A/selection_all.csv"
  run "$v" "$O/$v/3_fair"          --input "$P/B/adjusted.csv" --fold-features "$P/B/selection_fold{fold}.csv"
  for pop in chinese turkish_kazakh american_canadian; do
    run "$v" "$O/$v/pop_2_paper_method/$pop" --input "$P/A/adjusted.csv" --features "$P/A/selection_all.csv" \
        --tasks 3class --subset "${POP[$pop]}"
  done
  # extra checks: all 348 genera after MMUPHin (no genus selection); raw relative abundance (no log)
  run "$v" "$O/$v/x_mmuphin_all_genera" --input "$P/B/adjusted.csv"
  run "$v" "$O/$v/x_no_correction_raw"  --input "$IN" --raw
done

# the professor's table: every model, the three versions as blocks
blocks=()
for tag in 1_no_correction 2_paper_method 3_fair; do
  case $tag in
    1_no_correction) label="Overall performance - 5-fold CV (no batch correction, 348 genera)"; base=results/ml/benchmark_folds.csv ;;
    2_paper_method)  label="With MMUPHin + selected genera (paper's method)"; base=$P/A/overall/benchmark_folds.csv ;;
    3_fair)          label="With MMUPHin + selected genera (leakage-free)";   base=$P/B/overall/benchmark_folds.csv ;;
  esac
  files=("$base"); for v in $VERSIONS; do files+=("$O/$v/$tag/benchmark_folds.csv"); done
  blocks+=(--block "$label" "${files[@]}")
done
python "$S/combine_sheets.py" --out "$O/benchmark_sheet_with_TabPFN.csv" "${blocks[@]}"
