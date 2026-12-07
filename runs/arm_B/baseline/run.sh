#!/bin/bash
# Baseline: de-identification pipeline -> Arm B, both scripts unmodified, all settings default.
cd "$(dirname "$0")"
S="/srv/project/R Scripts"
/usr/bin/time -f "P wall=%es maxrss=%MKB" -o p.time Rscript "$S/copd_reidentification_simulation_pipeline_k5_enforced_revised (2).R" /srv/project/Data/SmallCopd.csv "$PWD/p" > p.log 2>&1
echo "P exit=$?" > status
/usr/bin/time -f "B wall=%es maxrss=%MKB" -o b.time Rscript "$S/arm_B_cart_tree_synthetic_copd.R" "$PWD/p/02_patient_summary_baseline.csv" "$PWD/p/04_baseline_deidentified_release.csv" "$PWD/b" auto > b.log 2>&1
echo "B exit=$?" >> status
touch done
