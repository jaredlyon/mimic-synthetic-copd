#!/bin/bash
# C-ME fit + generation on Arm A's skeleton. Run detached with nohup/setsid.
# Finished when c.done exists; exit code in c.status, timing in c.time.
cd "$(dirname "$0")" || exit 1
P=/srv/project/runs/inputs/deid
rm -f c.done
NCORES=${NCORES:-4} /usr/bin/time -f "c wall=%es maxrss=%MKB" -o c.time \
  Rscript "/srv/project/R Scripts/arm_C_me_synthetic_copd.R" \
  "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" \
  /srv/project/runs/inputs/armA_skeleton "$PWD/c" > c.log 2>&1
status=$?
printf 'c exit=%s\n' "$status" > c.status
touch c.done
exit "$status"
