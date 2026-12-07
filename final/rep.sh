#!/bin/bash
# One validation replicate: stage 1, then each stage-2 engine, each scored. Successful replicates are cached by a
# fingerprint of the code, fits, coding and seed base; large lab files are kept only for replicate 1.
# Usage: rep.sh <dev|confirm|reserve|fresh|cycle1|cycle2> <r>   (called by validate.sh)
set -o pipefail
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
source "$FINAL/config.sh"
SET=$1; r=$2; base=$(seed_base "$SET")
if [ "$#" -ne 2 ] || [ -z "$base" ] || ! [[ "$r" =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: rep.sh <dev|confirm|reserve|fresh|cycle1|cycle2> <r>"
  exit 1
fi
P=$OUT/prepared; FITS=$OUT/fits; U=$OUT/validate/$SET
D=$U/reps/$r; G=$U/gen/$r
mkdir -p "$D" "$G" || exit 1
CART25=0; [ "$SET" = dev ] || CART25=1
INPUTS=("$FINAL"/*.R "$FINAL"/*.py "$FINAL"/*.sh "$FITS/prep.pt" "$FITS/noncopy_ref.rds")
for e in $ENGINES; do INPUTS+=("$FITS/$e/model.pt"); done
fingerprint=$( { cat "${INPUTS[@]}" && echo "$SCHEME $base $CART25 $ENGINES"; } | sha256sum | cut -c1-16)
fingerprint_rc=$?
if [ "$fingerprint_rc" = 0 ] && grep -q ' done exit=0$' "$D/status" 2>/dev/null &&
   [ -f "$D/fingerprint" ] && [ "$(cat "$D/fingerprint")" = "$fingerprint" ]; then
  exit 0
fi
rm -f "$D/status" "$D/fingerprint" "$D"/*.csv "$U/cart25/reps/$r"/*.csv
export SEED=$((base + r))
FAILS=0
step() {
  echo "$(date -u +%H:%M:%S) $1 exit=$2" >> "$D/status"
  if [ "$2" -ne 0 ]; then FAILS=$((FAILS + 1)); fi
}
# Lab CART against a 25-permutation null (Daniel's sensitivity check), on every non-dev set, including cycle1/cycle2.
cart25() {
  [ "$CART25" = 1 ] || return 0
  N_PERM=25 Rscript "$FINAL/score.R" arm "$U/cart25" "$1" "$r" "$G/$1" > "$D/$1.cart25.log" 2>&1; step "cart25_$1" $?
}
if [ "$fingerprint_rc" -ne 0 ]; then
  step fingerprint "$fingerprint_rc"
  step done "$FAILS"
  exit 1
fi

Rscript "$FINAL/stage1.R" "$P" "$G/stage1" > "$G/stage1.log" 2>&1; step gen_stage1 $?
Rscript "$FINAL/score.R" arm "$U" stage1 "$r" "$G/stage1" > "$D/stage1.log" 2>&1; step score_stage1 $?
cart25 stage1
for e in $ENGINES; do
  mkdir -p "$G/$e"
  STAGE2_ERROR_LOG="$G/$e/error.log" "$PY" "$FINAL/stage2.py" sample "$e" "$FITS" "$G/stage1" "$G/$e/values.csv" > "$G/$e.log" 2>&1; step "sample_$e" $?
  Rscript "$FINAL/stage2_finish.R" rep "$G/stage1" "$G/$e/values.csv" "$G/$e" "$FITS/noncopy_ref.rds" >> "$G/$e.log" 2>&1; step "finish_$e" $?
  Rscript "$FINAL/score.R" arm "$U" "$e" "$r" "$G/$e" > "$D/$e.log" 2>&1; step "score_$e" $?
  Rscript "$FINAL/stage2_finish.R" adopt "$U" "$r" "$e" >> "$D/$e.log" 2>&1; step "adopt_$e" $?
  cart25 "$e"
done
[ "$r" = 1 ] || rm -f "$G"/*/synthetic_labevents.csv "$G"/*/values.csv
if [ "$FAILS" = 0 ]; then
  printf '%s\n' "$fingerprint" > "$D/fingerprint"; step fingerprint $?
fi
result=$FAILS
step done "$result"
exit "$((result != 0))"
