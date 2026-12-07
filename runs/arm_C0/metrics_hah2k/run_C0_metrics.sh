
#!/usr/bin/env bash
set -euo pipefail

M=50
WORKERS=2

S="/srv/project/R Scripts"
P="/srv/project/runs/inputs/deid"
OUT=$(mktemp -d /srv/project/runs/arm_C0/metrics_hah2k/C0_metrics_XXXXXX)
chmod 2770 "$OUT"  # mktemp creates 0700; let the team read results

A_SCRIPT="/srv/project/runs/arm_A/20261117_slide_dbirouty/code/fast_arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R"

mkdir -p "$OUT/code"

cp "$A_SCRIPT" "$OUT/code/generate_A.R"
cp "$S/arm_C0_baseline_hah2k.R" "$OUT/code/generate_C0.R"
cp "$S/utility_measures.R" "$S/arm_C_shared.R" "$OUT/code/"

export P OUT
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export READR_NUM_THREADS=1
export TOP_K=10
export N_PERM=5
export LAB_PMSE_N=50000
export CART_CP=1e-4

echo "Results folder: $OUT"

Rscript "$OUT/code/utility_measures.R" source "$P" "$OUT" \
  > "$OUT/source.log" 2>&1

run_rep() {
  set -euo pipefail

  rep=$1
  export SEED=$((20260507 + rep))

  d="$OUT/generated/$rep"
  mkdir -p "$d"

  Rscript "$OUT/code/generate_A.R" \
    "$P/02_patient_summary_baseline.csv" \
    "$P/04_baseline_deidentified_release.csv" \
    "$d/A" > "$d/A.log" 2>&1

  Rscript "$OUT/code/generate_C0.R" \
    "$P/04_baseline_deidentified_release.csv" \
    "$d/A" "$d/C0" > "$d/C0.log" 2>&1

  Rscript "$OUT/code/utility_measures.R" arm "$OUT" C0 "$rep" \
    "$d/C0/synthetic_C_mixed_patients.csv" \
    "$d/C0/synthetic_C_mixed_labevents.csv" \
    > "$d/evaluation.log" 2>&1

  touch "$d/success"

  rm "$d/A/synthetic_A_parametric_patients.csv" \
     "$d/A/synthetic_A_parametric_labevents.csv" \
     "$d/C0/synthetic_C_mixed_patients.csv" \
     "$d/C0/synthetic_C_mixed_labevents.csv"

  echo "Replicate $rep completed"
}

export -f run_rep

seq 1 "$M" | xargs -n1 -P "$WORKERS" \
  bash -c 'run_rep "$1"' _

for rep in $(seq 1 "$M"); do
  test -f "$OUT/generated/$rep/success"
done

Rscript "$OUT/code/utility_measures.R" summary "$OUT" \
  > "$OUT/summary.log" 2>&1

Rscript - "$OUT" "$M" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
expected <- as.integer(args[2])

specific <- read.csv(file.path(out, "summary", "specific_measures_summary.csv"))
pmse <- read.csv(file.path(out, "summary", "pmse_summary.csv"))

s <- subset(specific, arm == "C0" & level == "lab")
p <- subset(pmse, arm == "C0" & level == "lab" & model == "cart_xperm")

stopifnot(
  nrow(s) == 1,
  nrow(p) == 1,
  s$n_replicates == expected,
  p$n_replicates == expected
)

values <- c(
  s$IO_combined,
  s$max_d_combined,
  100 * s$sign_significance_agreement_combined,
  p$standardized_pmse_median
)

stopifnot(all(is.finite(values)))

passed <- c(
  values[1] > 0.5,
  values[2] < 1.96 * sqrt(1.1),
  values[3] >= 80,
  values[4] < 2
)

results <- data.frame(
  Metric = c(
    "Mean coefficient interval overlap",
    "Maximum standardized coefficient difference",
    "Sign + significance agreement (%)",
    "Standardized CART pMSE"
  ),
  Value = values,
  Target = c("> 0.5", "< 2.056", ">= 80%", "< 2"),
  Status = ifelse(passed, "PASS", "FAIL"),
  Replicates = expected
)

print(results, row.names = FALSE, digits = 4)

write.csv(
  results,
  file.path(out, "four_lab_metrics.csv"),
  row.names = FALSE
)
RSCRIPT

echo "Finished. Metrics saved to $OUT/four_lab_metrics.csv"
