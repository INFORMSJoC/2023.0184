#!/usr/bin/env bash
# Weighted problem for one weight vector: CG-BCG compared with CG-FW and CPLEX
# (paper Section 7.2, Tables 2-3 for scenario SC2; Appendix H for SC1 / SC3).
#
#   scripts/run_single_objective.sh <prostate|hn> <cort_case_dir> [results_dir] [threads] [algorithms] [scenario]
#
# algorithms: default "bcg fw"; add cplex for CG with a CPLEX RMP (build with -DPCG_WITH_CPLEX=ON).
# scenario:   SC2 (default, data/configs/<case>_weighted.txt), SC1 or SC3 (Appendix G weights).
# 180 s per run.
set -euo pipefail
case_name=${1:?prostate or hn}; data=${2:?CORT case folder}
root=$(cd "$(dirname "$0")/.." && pwd)
results=${3:-$root/results/raw/${case_name}_single}; threads=${4:-5}; algs=${5:-"bcg fw"}; sc=${6:-SC2}
exe=$root/build/pcg
mkdir -p "$results"
config=$root/data/configs/${case_name}_weighted.txt
if [ "$sc" != SC2 ]; then
  config=$results/${case_name}_${sc}.txt
  python3 "$root/scripts/tools/make_weight_config.py" $case_name $sc "$config"
fi
for alg in $algs; do
  out=$results/${sc}_$alg; mkdir -p "$out"
  echo ">> $case_name $sc algorithm=$alg"
  PCG_RESULTS_DIR=$out "$exe" --data "$data" --case $case_name --config "$config" \
      --algorithm $alg --time-limit 180 --threads $threads --series 7000 > "$out/stdout.log" 2>&1
  python3 "$root/scripts/tools/summarize_trace.py" "$out"/Instance_*_trace.csv > "$out/time_levels.csv"
  cat "$out/time_levels.csv"
done
