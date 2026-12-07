#!/bin/bash
# Generate and score one seeded replicate. C0/Cme/Cb/D use A's patient skeleton;
# E uses its own proper-bootstrap skeleton; Cb needs a converged full fit.
# Ccop is enabled only when its script exists.
# Cache successful replicates by script/fit fingerprint; retain large labs only for r = 1.
set -o pipefail
r=$1
U=/srv/project/runs/utility
S="/srv/project/R Scripts"
P=/srv/project/runs/inputs/deid
D=$U/reps/$r; G=$U/gen/$r
M="$S/utility_measures.R"
CB_FIT_DIR=${CB_FIT_DIR:-/srv/project/runs/arm_Cb/main/full}
mkdir -p "$D" "$G" || exit 1
USE_CB=0; USE_CCOP=0
[ ! -e "$CB_FIT_DIR/converged" ] || USE_CB=1
[ ! -f "$S/arm_C_copula_synthetic_copd.R" ] || USE_CCOP=1
INPUTS=(
  "$S/arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R"
  "$S/arm_A_parametric_multivariate_synthetic_copd_hurdle_loglab.R"
  "$S/arm_B_cart_tree_synthetic_copd_revised.R"
  "$S/arm_C_mixed_effects_synthetic_copd.R"
  "$S/arm_C_me_synthetic_copd.R"
  "$S/arm_D_cart_trajectory_synthetic_copd.R"
  "$S/arm_E_hybrid_synthetic_copd.R"
)
[ "$USE_CB" = 0 ] || INPUTS+=("$S/arm_C_bayes_synthetic_copd.R")
[ "$USE_CCOP" = 0 ] || INPUTS+=("$S/arm_C_copula_synthetic_copd.R")
INPUTS+=("$S/arm_C_shared.R" "$M" "$U/fits/Cme/fit_params_Cme.rds")
[ "$USE_CB" = 0 ] || INPUTS+=("$CB_FIT_DIR/fit_params.rds")
fingerprint=$(cat "${INPUTS[@]}" | sha256sum | cut -c1-16)
fingerprint_rc=$?
if [ "$fingerprint_rc" = 0 ] && grep -q ' done exit=0$' "$D/status" 2>/dev/null &&
   [ -f "$D/fingerprint" ] && [ "$(cat "$D/fingerprint")" = "$fingerprint" ]; then
  exit 0
fi
# Remove stale scores, including formerly enabled optional arms and the old C label.
rm -f "$D/status" "$D/fingerprint" "$D"/*.csv
export SEED=$((20260507 + r))
FAILS=0
step() {
  echo "$(date -u +%H:%M:%S) $1 exit=$2" >> "$D/status"
  if [ "$2" -ne 0 ]; then FAILS=$((FAILS + 1)); fi
}
if [ "$fingerprint_rc" -ne 0 ]; then
  step fingerprint "$fingerprint_rc"
  step done "$FAILS"
  exit 1
fi

Rscript "$S/arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R" "$P/02_patient_summary_baseline.csv" "$P/04_baseline_deidentified_release.csv" "$G/A" > "$G/A.log" 2>&1; step genA $?
Rscript "$S/arm_A_parametric_multivariate_synthetic_copd_hurdle_loglab.R" "$P/02_patient_summary_baseline.csv" "$P/04_baseline_deidentified_release.csv" "$G/Ah" > "$G/Ah.log" 2>&1; step genAh $?
MAKE_FIGURES=FALSE Rscript "$S/arm_B_cart_tree_synthetic_copd_revised.R" "$P/02_patient_summary_baseline.csv" "$P/04_baseline_deidentified_release.csv" "$G/B" > "$G/B.log" 2>&1; step genB $?
Rscript "$S/arm_C_mixed_effects_synthetic_copd.R" "$P/04_baseline_deidentified_release.csv" "$G/A" "$G/C" > "$G/C.log" 2>&1; step genC0 $?
FIT_FILE="$U/fits/Cme/fit_params_Cme.rds" Rscript "$S/arm_C_me_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$G/A" "$G/Cme" > "$G/Cme.log" 2>&1; step genCme $?
Rscript "$S/arm_D_cart_trajectory_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$G/A" "$G/D" > "$G/D.log" 2>&1; step genD $?
NCORES=2 Rscript "$S/arm_E_hybrid_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$G/E" > "$G/E.log" 2>&1; step genE $?
if [ "$USE_CB" = 1 ]; then
  {
    mkdir -p "$G/Cb" && cp "$CB_FIT_DIR/fit_params.rds" "$G/Cb/fit_params.rds" &&
      REUSE_FIT=1 Rscript "$S/arm_C_bayes_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$G/A" "$G/Cb"
  } > "$G/Cb.log" 2>&1; step genCb $?
else
  echo "$(date -u +%H:%M:%S) step genCb skipped" >> "$D/status"
fi
if [ "$USE_CCOP" = 1 ]; then
  Rscript "$S/arm_C_copula_synthetic_copd.R" "$P/02_patient_summary_baseline.csv" "$G/Ccop" > "$G/Ccop.log" 2>&1; step genCcop $?
else
  echo "$(date -u +%H:%M:%S) step genCcop skipped" >> "$D/status"
fi

Rscript "$M" arm "$U" A "$r" "$G/A/synthetic_A_parametric_patients.csv" "$G/A/synthetic_A_parametric_labevents.csv" > "$D/A.log" 2>&1; step evalA $?
Rscript "$M" arm "$U" Ah "$r" "$G/Ah/synthetic_A_parametric_patients.csv" "$G/Ah/synthetic_A_parametric_labevents.csv" > "$D/Ah.log" 2>&1; step evalAh $?
Rscript "$M" arm "$U" B "$r" "$G/B/synthetic_B_cart_patients.csv" "$G/B/synthetic_B_cart_labevents.csv" > "$D/B.log" 2>&1; step evalB $?
Rscript "$M" arm "$U" C0 "$r" "$G/C/synthetic_C_mixed_patients.csv" "$G/C/synthetic_C_mixed_labevents.csv" > "$D/C0.log" 2>&1; step evalC0 $?
Rscript "$M" arm "$U" Cme "$r" "$G/Cme/synthetic_Cme_patients.csv" "$G/Cme/synthetic_Cme_labevents.csv" > "$D/Cme.log" 2>&1; step evalCme $?
Rscript "$M" arm "$U" D "$r" "$G/D/synthetic_D_patients.csv" "$G/D/synthetic_D_labevents.csv" > "$D/D.log" 2>&1; step evalD $?
Rscript "$M" arm "$U" E "$r" "$G/E/synthetic_E_patients.csv" "$G/E/synthetic_E_labevents.csv" > "$D/E.log" 2>&1; step evalE $?
if [ "$USE_CB" = 1 ]; then
  Rscript "$M" arm "$U" Cb "$r" "$G/Cb/synthetic_C_bayes_patients.csv" "$G/Cb/synthetic_C_bayes_labevents.csv" > "$D/Cb.log" 2>&1; step evalCb $?
fi
if [ "$USE_CCOP" = 1 ]; then
  Rscript "$M" arm "$U" Ccop "$r" "$G/Ccop/synthetic_Ccop_patients.csv" - > "$D/Ccop.log" 2>&1; step evalCcop $?
fi

[ "$r" = 1 ] || rm -f "$G"/*/*labevents.csv
if [ "$FAILS" = 0 ]; then
  printf '%s\n' "$fingerprint" > "$D/fingerprint"; step fingerprint $?
fi
result=$FAILS
step done "$result"
exit "$((result != 0))"
