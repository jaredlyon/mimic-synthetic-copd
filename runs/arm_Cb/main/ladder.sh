#!/bin/bash
# Scale ladder for the Bayesian Arm C: fit only the N highest-volume lab types.
#   setsid nohup ./ladder.sh 50 > /dev/null 2>&1 &      -> output in top50/, done when top50.done exists
cd "$(dirname "$0")"
N=$1; O=top$N
P=/srv/project/runs/inputs/deid
rm -rf $O $O.done
TOP_ITEMS=$N CHAINS=4 THREADS_PER_CHAIN=3 ITER=1000 WARMUP=600 /usr/bin/time -f "$O wall=%es maxrss=%MKB" -o $O.time \
  Rscript "/srv/project/R Scripts/arm_C_bayes_synthetic_copd.R" \
  $P/03_internal_analytic_dataset.csv $P/02_patient_summary_baseline.csv /srv/project/runs/inputs/armA_skeleton "$PWD/$O" > $O.log 2>&1
echo "$O exit=$?" > $O.status; touch $O.done
