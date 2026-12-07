#!/bin/bash
# Bayesian Arm C v2: expect a multi-hour run (4 chains x 3 threads on the 12 cores).
# The scalar Kalman loop is slower than the vectorized OU likelihood; use ITER=600 / WARMUP=300.
# Run detached: setsid nohup ./run.sh > /dev/null 2>&1 &
# Finished when full_v2.done exists; exit code in full_v2.status, timing in full_v2.time.
cd "$(dirname "$0")"
P=/srv/project/runs/inputs/deid
rm -rf full_v2 full_v2.done
CHAINS=4 THREADS_PER_CHAIN=3 ITER=600 WARMUP=300 /usr/bin/time -f "full_v2 wall=%es maxrss=%MKB" -o full_v2.time \
  Rscript "/srv/project/R Scripts/arm_C_bayes_synthetic_copd.R" \
  $P/03_internal_analytic_dataset.csv $P/02_patient_summary_baseline.csv /srv/project/runs/inputs/armA_skeleton "$PWD/full_v2" > full_v2.log 2>&1
echo "full_v2 exit=$?" > full_v2.status; touch full_v2.done
