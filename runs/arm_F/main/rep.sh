#!/bin/bash
# Cache successful replicates by script/fit fingerprint; retain large labs only for r = 1.
set -o pipefail
cd "$(dirname "$0")" || exit 1
source ./env.sh
if [ "$#" -ne 1 ] || ! [[ "$1" =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: rep.sh <r>"
  exit 1
fi
r=$1
D=$U/reps/$r; G=$U/gen/$r
M="$S/utility_measures.R"
mkdir -p "$D" "$G" || exit 1
INPUTS=(
  "$SCRIPT" "$F/arm_F_finish.R" "$F/crosslab.R" "$F/rep.sh"
  "$S/arm_E_hybrid_synthetic_copd.R" "$S/arm_C_shared.R" "$M" "$W/fits/prep.pt"
)
for ARM in $ARMS; do
  m=${ARM#F}
  INPUTS+=("$W/fits/$m/model.pt")
done
fingerprint=$( { cat "${INPUTS[@]}" && echo "${SERIES_FIX:-1} ${MARGINAL_FIX:-1} ${COEF_CALIBRATE:-1} ${CALIBRATE_ITER:-2} ${ARMF_DIFF_ETA:-0} ${SEED_BASE:-20260507} ${CART25:-0} ${PATH_FIX:-1} ${PATH_JITTER:-0.5} ${RESYNTH_BY_COPD:-0} ${COUNT_SHRINK:-0} ${E_CALIBRATE_ITER:-4} ${PATH_RETUNE:-0}"; } | sha256sum | cut -c1-16)
fingerprint_rc=$?
if [ "$fingerprint_rc" = 0 ] && grep -q ' done exit=0$' "$D/status" 2>/dev/null &&
   [ -f "$D/fingerprint" ] && [ "$(cat "$D/fingerprint")" = "$fingerprint" ]; then
  exit 0
fi
rm -f "$D/status" "$D/fingerprint" "$D"/*.csv
export SEED=$(( ${SEED_BASE:-20260507} + r ))
# cart25 <ARM> <patients> <labevents>: lab CART against a 25-permutation null (Daniel's sensitivity check), when CART25=1
cart25() {
  [ "${CART25:-0}" = 1 ] || return 0
  N_PERM=25 Rscript "$M" arm "$U/cart25" "$1" "$r" "$2" "$3" > "$D/$1.cart25.log" 2>&1; step "cart25$1" $?
}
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

NCORES=2 CALIBRATE_ITER=${E_CALIBRATE_ITER:-4} Rscript "$S/arm_E_hybrid_synthetic_copd.R" "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$G/E" > "$G/E.log" 2>&1; step genE $?
Rscript "$M" arm "$U" E "$r" "$G/E/synthetic_E_patients.csv" "$G/E/synthetic_E_labevents.csv" > "$D/E.log" 2>&1; step evalE $?
cart25 E "$G/E/synthetic_E_patients.csv" "$G/E/synthetic_E_labevents.csv"
Rscript "$F/crosslab.R" rep "$U" E "$r" "$G/E/synthetic_E_labevents.csv" >> "$D/E.log" 2>&1; step crossE $?
for ARM in $ARMS; do
  m=${ARM#F}
  mkdir -p "$G/$ARM"
  ARMF_ERROR_LOG="$G/$ARM/error.log" "$PY" "$SCRIPT" sample "$m" "$W/fits" "$G/E/synthetic_E_labevents.csv" "$G/$ARM/values.csv" > "$G/$ARM.log" 2>&1; step "sample$ARM" $?
  Rscript "$F/arm_F_finish.R" rep "$ARM" "$G/E" "$G/$ARM/values.csv" "$G/$ARM" "$W/fits/privacy_ref.rds" >> "$G/$ARM.log" 2>&1; step "finish$ARM" $?
  Rscript "$M" arm "$U" "$ARM" "$r" "$G/$ARM/synthetic_${ARM}_patients.csv" "$G/$ARM/synthetic_${ARM}_labevents.csv" > "$D/$ARM.log" 2>&1; step "eval$ARM" $?
  Rscript "$F/arm_F_finish.R" adopt "$U" "$r" "$ARM" >> "$D/$ARM.log" 2>&1; step "adopt$ARM" $?
  cart25 "$ARM" "$G/$ARM/synthetic_${ARM}_patients.csv" "$G/$ARM/synthetic_${ARM}_labevents.csv"
  Rscript "$F/crosslab.R" rep "$U" "$ARM" "$r" "$G/$ARM/synthetic_${ARM}_labevents.csv" >> "$D/$ARM.log" 2>&1; step "cross$ARM" $?
done
if [ "$LINK_SHARED" = 1 ]; then
  shopt -s nullglob
  files=("$SHARED_U/reps/$r"/{A,C0,Cme,D}_*.csv)
  shopt -u nullglob
  if [ "${#files[@]}" -gt 0 ]; then
    ln -sf "${files[@]}" "$D/"; step link $?
  else
    step link 1
  fi
fi
if [ -n "${ARMF_FAKE_A:-}" ]; then
  Rscript "$M" arm "$U" A "$r" "$ARMF_FAKE_A/synthetic_A_parametric_patients.csv" "$ARMF_FAKE_A/synthetic_A_parametric_labevents.csv" > "$D/A.log" 2>&1; step evalA $?
fi
[ "$r" = 1 ] || rm -f "$G"/*/*labevents.csv "$G"/*/values.csv
if [ "$FAILS" = 0 ]; then
  printf '%s\n' "$fingerprint" > "$D/fingerprint"; step fingerprint $?
fi
result=$FAILS
step done "$result"
exit "$((result != 0))"
