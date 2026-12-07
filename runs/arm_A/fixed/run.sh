#!/bin/bash
# Arm A with Rong's dplyr::select fix (5 lines), default settings, on the baseline de-identification outputs.
cd "$(dirname "$0")"
P=/srv/project/runs/inputs/deid
/usr/bin/time -f "A wall=%es maxrss=%MKB" -o a.time Rscript "/srv/project/R Scripts/arm_A_parametric_multivariate_synthetic_copd_revised_dplyrfix.R" $P/02_patient_summary_baseline.csv $P/04_baseline_deidentified_release.csv "$PWD/a" auto > a.log 2>&1
echo "A exit=$?" > status; touch done
