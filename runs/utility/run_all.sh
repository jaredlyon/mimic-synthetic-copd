#!/bin/bash
# Source analyses, one C-ME fit, parallel replicates, then a complete-only summary.
# Development: ./run_all.sh 20 8; final: ./run_all.sh 50 8.
cd "$(dirname "$0")" || exit 1
M=${1:-50}; PAR=${2:-8}
U=$PWD
S="/srv/project/R Scripts"
P=/srv/project/runs/inputs/deid
rm -f "$U/run_all.done"
if ! [[ "$M" =~ ^[1-9][0-9]*$ && "$PAR" =~ ^[1-9][0-9]*$ ]]; then
  echo "invalid replicate or parallel count" > "$U/run_all.done"
  exit 1
fi
Rscript "$S/utility_measures.R" source "$P" "$U" > "$U/source.log" 2>&1 || { echo "source failed" > "$U/run_all.done"; exit 1; }
mkdir -p "$U/fits/Cme" || { echo "Cme fit failed" > "$U/run_all.done"; exit 1; }
FIT_ONLY=1 NCORES=$PAR Rscript "$S/arm_C_me_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "" "$U/fits/Cme" > "$U/fits/Cme.log" 2>&1 || { echo "Cme fit failed" > "$U/run_all.done"; exit 1; }
seq 1 "$M" | xargs -P "$PAR" -I{} ./rep.sh {}
failed=()
for ((r = 1; r <= M; r++)); do
  grep -q ' done exit=0$' "$U/reps/$r/status" 2>/dev/null || failed+=("$r")
done
if [ "${#failed[@]}" -ne 0 ]; then
  echo "reps failed: ${failed[*]}" > "$U/run_all.done"
  exit 1
fi
Rscript "$S/utility_measures.R" summary "$U" > "$U/summary.log" 2>&1
result=$?
echo "summary exit=$result" > "$U/run_all.done"
exit "$result"
