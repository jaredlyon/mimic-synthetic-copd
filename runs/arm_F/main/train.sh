#!/bin/bash
cd "$(dirname "$0")" || exit 1
source ./env.sh
mkdir -p "$W/fits" || exit 1
rm -f "$W/fits/train.done"
ARMF_ERROR_LOG="$W/fits/error.log" "$PY" "$SCRIPT" prep "$P/03_internal_analytic_dataset.csv" "$P/02_patient_summary_baseline.csv" "$W/fits" > "$W/fits/prep.log" 2>&1
result=$?
printf 'prep exit=%s\n' "$result" >> "$W/fits/train.done"
[ "$result" = 0 ] || exit 1
FAILS=0
for ARM in $ARMS; do
  m=${ARM#F}
  mkdir -p "$W/fits/$m"
  ARMF_ERROR_LOG="$W/fits/$m/error.log" "$PY" "$SCRIPT" train "$m" "$W/fits" > "$W/fits/$m/train.log" 2>&1
  result=$?
  printf '%s exit=%s\n' "$m" "$result" >> "$W/fits/train.done"
  [ "$result" = 0 ] || FAILS=$((FAILS + 1))
done
exit "$((FAILS != 0))"
