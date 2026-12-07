#!/bin/bash
# Arm C prototype: serial diagnostic (database) + mixed-effects lab values on Arm A's synthetic events.
cd "$(dirname "$0")"
S="/srv/project/R Scripts"
mkdir -p /srv/project/runs/arm_C0/serial_diagnostic
/usr/bin/time -f "diag wall=%es maxrss=%MKB" -o diag.time duckdb -readonly /srv/project/db/mimic.duckdb -f "$S/arm_C_serial_diagnostic.sql" > diag.log 2>&1
echo "diag exit=$?" > status
/usr/bin/time -f "C wall=%es maxrss=%MKB" -o c.time Rscript "$S/arm_C_mixed_effects_synthetic_copd.R" \
  /srv/project/runs/inputs/deid/04_baseline_deidentified_release.csv /srv/project/runs/inputs/armA_skeleton "$PWD/c" > c.log 2>&1
echo "C exit=$?" >> status
touch done
