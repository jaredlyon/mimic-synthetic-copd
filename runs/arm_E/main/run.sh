#!/bin/bash
# Arm E proper-bootstrap hybrid generation. Run detached with nohup/setsid.
# Finished when done exists; the marker contains the generator exit code.
cd "$(dirname "$0")" || exit 1
P=/srv/project/runs/inputs/deid
rm -f done
NCORES=2 /usr/bin/time -f "e wall=%es maxrss=%MKB" -o e.time \
  Rscript "/srv/project/R Scripts/arm_E_hybrid_synthetic_copd.R" \
  "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" \
  "$PWD/e" > e.log 2>&1
status=$?
printf 'e exit=%s\n' "$status" > done
exit "$status"
