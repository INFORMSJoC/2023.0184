#!/usr/bin/env bash
# Pareto column generation experiments (paper Section 7.3, Tables 4-5, Figures 7-12).
#
#   scripts/run_pcg.sh <prostate|hn> <cort_case_dir> [results_dir] [threads]
#
# Runs the depth (approximate sandwich), Fixed-Weight and breadth strategies with shared and
# independent columns, rho in {0.25, 0.5, 0.75}, in the row order of Tables 4-5; one hour each
# with CG-BCG, epsilon = 10 and phi0 = 200 (10 runs, ~10 h).
set -euo pipefail
case_name=${1:?prostate or hn}; data=${2:?CORT case folder}
root=$(cd "$(dirname "$0")/.." && pwd)
results=${3:-$root/results/raw/${case_name}_pcg}; threads=${4:-5}
exe=$root/build/pcg
config=$root/data/configs/${case_name}_pcg.txt
mkdir -p "$results"
python3 "$root/scripts/tools/check_config.py" "$config" "$data" >/dev/null || { echo "data folder incomplete: run scripts/tools/check_config.py $config $data"; exit 1; }
# <columns> <strategy> <rho>
for run in "shared depth 0.5" "shared fixed-weight 0.5" "shared breadth 0.25" "shared breadth 0.5" "shared breadth 0.75" \
           "independent depth 0.5" "independent fixed-weight 0.5" "independent breadth 0.25" "independent breadth 0.5" "independent breadth 0.75"; do
  set -- $run
  echo ">> $case_name  columns=$1  strategy=$2  rho=$3"
  PCG_RESULTS_DIR=$results "$exe" --data "$data" --case $case_name --config "$config" \
      --columns $1 --strategy $2 --rho $3 --epsilon 10 --phi0 200 --time-limit 3600 --threads $threads \
      > "$results/stdout_$1_$2_$3.log" 2>&1
done
echo "Summary rows: $results/MainResults.log"
