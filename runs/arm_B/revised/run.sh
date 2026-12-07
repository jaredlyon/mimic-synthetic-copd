#!/bin/bash
# Revised Arm B on the baseline de-identification outputs (runs/inputs/deid), default settings.
cd "$(dirname "$0")"
P=/srv/project/runs/inputs/deid
/usr/bin/time -f "B wall=%es maxrss=%MKB" -o b.time Rscript "/srv/project/R Scripts/arm_B_cart_tree_synthetic_copd_revised.R" $P/02_patient_summary_baseline.csv $P/04_baseline_deidentified_release.csv "$PWD/b" auto > b.log 2>&1
echo "B exit=$?" > status; touch done
