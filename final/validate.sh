#!/bin/bash
# Validation: source analyses, real-vs-real controls, REPS seeded replicates in parallel, summary and bar reports;
# fresh is the untouched round-3 headline set; cycle1 and cycle2 are the generator-cycle headline sets.
# Usage: validate.sh <dev|confirm|reserve|fresh|cycle1|cycle2> [REPS] [PAR]   (needs run.sh's prepared data and fits)
# Writes $OUT/validate/<set>/summary/bars_<arm>.txt and validate.done ("summary exit=0" on success).
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
source "$FINAL/config.sh"
SET=$1; REPS=${2:-$REPS}; PAR=${3:-$PAR}
P=$OUT/prepared; FITS=$OUT/fits; U=$OUT/validate/$SET
if [ "$#" -lt 1 ] || [ "$#" -gt 3 ] || [ -z "$(seed_base "$SET")" ] || ! [[ "$REPS" =~ ^[1-9][0-9]*$ && "$PAR" =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: validate.sh <dev|confirm|reserve|fresh|cycle1|cycle2> [REPS] [PAR]"
  exit 1
fi
mkdir -p "$U" || exit 1
rm -f "$U/validate.done"
fail() { echo "$1" > "$U/validate.done"; echo "validate $SET complete: no ($1)"; exit 1; }
[ -f "$P/patients.csv" ] && [ -f "$P/events.csv" ] || fail "missing prepared data: run run.sh first"
[ -f "$FITS/prep.pt" ] && [ -f "$FITS/noncopy_ref.rds" ] || fail "missing fits: run run.sh first"
for e in $ENGINES; do [ -f "$FITS/$e/model.pt" ] || fail "missing fit $e"; done
if [ -d "$U/reps" ] && ls "$U/reps" | awk -v n="$REPS" '$1 > n { bad = 1 } END { exit !bad }'; then
  fail "replicates beyond $REPS exist in $U: move them away first"
fi
mkdir -p "$U"/{reps,gen,summary,controls} "$U/cart25/reps" || fail "setup failed"
ln -sfn ../source "$U/cart25/source" || fail "setup failed"
echo "source analyses"
(unset SEED; Rscript "$FINAL/score.R" source "$P" "$U" > "$U/source.log" 2>&1) || fail "source analyses failed"
echo "real-vs-real controls"
Rscript "$FINAL/controls.R" "$P" "$U" "$REPS" > "$U/controls.log" 2>&1 || fail "controls failed"
echo "replicates ($REPS, $PAR at a time)"
seq 1 "$REPS" | xargs -P "$PAR" -I{} "$FINAL/rep.sh" "$SET" {}
failed=()
for ((r = 1; r <= REPS; r++)); do
  grep -q ' done exit=0$' "$U/reps/$r/status" 2>/dev/null || failed+=("$r")
done
[ "${#failed[@]}" -eq 0 ] || fail "reps failed: ${failed[*]}"
echo "summary"
Rscript "$FINAL/score.R" summary "$U" > "$U/summary.log" 2>&1
result=$?
if [ "$result" = 0 ]; then
  for arm in stage1 $ENGINES; do
    Rscript "$FINAL/bars.R" report "$U" "$arm" "$REPS" > "$U/summary/bars_$arm.log" 2>&1
    grep -E "^$arm .* passed: " "$U/summary/bars_$arm.txt"
  done
fi
echo "summary exit=$result" > "$U/validate.done"
echo "validate $SET complete: $([ "$result" = 0 ] && echo yes || echo no)"
exit "$result"
