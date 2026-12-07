#!/bin/bash
# Patient-level C-copula fit + generation. Run detached with nohup/setsid.
# Finished when c.done exists; exit code in c.status, timing in c.time.
cd "$(dirname "$0")" || exit 1
P=/srv/project/runs/inputs/deid
rm -f c.done
/usr/bin/time -f "c wall=%es maxrss=%MKB" -o c.time \
  Rscript "/srv/project/R Scripts/arm_C_copula_synthetic_copd.R" \
  "$P/02_patient_summary_baseline.csv" "$PWD/c" > c.log 2>&1
status=$?
printf 'c exit=%s\n' "$status" > c.status
touch c.done
exit "$status"
