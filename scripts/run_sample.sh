#!/usr/bin/env bash
# Quick run on the small prostate sample shipped in data/sample (no download needed):
# PCG (breadth strategy, shared columns, CG-BCG), then the weighted problem for one weight
# vector (SC2) with CG-BCG and CG-FW. The runs stop on iteration limits (--max-iterations), not
# on time, so the results are the same on any computer: PCG 60,000 column-generation iterations
# (about 5 minutes on an Apple M4 Pro), CG-BCG 20,000 (about 1 minute), CG-FW 20,000 (it stops
# earlier, at its 1,000-column limit). About 7 minutes in total, about 7 GB of memory.
#
#   scripts/run_sample.sh [results_dir] [threads]
#
# Compare the summary rows with results/sample/MainResults.log: the objective values, numbers of
# points and columns and gaps should be identical; only the times differ.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
results=${1:-$root/results/raw/sample}; threads=${2:-5}
exe=$root/build/pcg; data=$root/data/sample/prostate
mkdir -p "$results"
run() { name=$1; shift; mkdir -p "$results/$name"
  echo ">> sample: $name"
  PCG_RESULTS_DIR=$results/$name "$exe" --data "$data" --case prostate --threads $threads "$@" \
      > "$results/$name/stdout.log" 2>&1
  tail -n 1 "$results/$name/MainResults.log"; echo; }
run pcg --config "$root/data/sample/prostate_sample.txt" --max-iterations 60000
run bcg --config "$root/data/sample/prostate_sample_weighted.txt" --algorithm bcg --max-iterations 20000
run fw  --config "$root/data/sample/prostate_sample_weighted.txt" --algorithm fw  --max-iterations 20000
# final state of the single-weight-vector runs (header + last row of the CG trace)
for name in bcg fw; do
  trace=$(ls "$results/$name"/Instance_*_trace.csv)
  { head -n 1 "$trace"; tail -n 1 "$trace"; } > "$results/$name/final.csv"
  echo ">> $name final:"; cat "$results/$name/final.csv"
done
echo "Outputs in $results"
