#!/bin/bash
# Privacy with a true holdout: five folds, each building the whole pipeline (prep, training, stage 1, stage 2) on 80%
# of the patients and holding 20% out, then attacks.R per arm. Two folds run at a time.
# PRIVACY_SEED_BASE (default 9000) sets the holdout folds and stage-1/sampling seeds (base + 100 + k).
# Writes $OUT/privacy/summary/attacks_<arm>.txt and $OUT/privacy/privacy.done ("exit=0" on success).
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
source "$FINAL/config.sh"
V=$OUT/privacy
mkdir -p "$V" || exit 1
rm -f "$V/privacy.done"

fold() {  # fold <k>: build fold k; its status lines go to $V/<k>/status
  local k=$1 F=$V/$1 rc=0 e
  rm -rf "$F" && mkdir -p "$F/gen" || return 1
  run() { local name=$1; shift; "$@" > "$F/$name.log" 2>&1; local s=$?; echo "$(date -u +%H:%M:%S) $name exit=$s" >> "$F/status"; [ "$s" = 0 ] || rc=1; return "$s"; }
  run prep Rscript "$FINAL/prep.R" "$DATA_CSV" "$F/prepared" "$F/holdout" "$k" || return 1
  run stage2_prep env STAGE2_ERROR_LOG="$F/stage2_prep.error.log" "$PY" "$FINAL/stage2.py" prep "$F/prepared" "$F/fits" || return 1
  for e in $ENGINES; do
    run "train_$e" train_env env STAGE2_ERROR_LOG="$F/train_$e.error.log" "$PY" "$FINAL/stage2.py" train "$e" "$F/fits" || return 1
  done
  run noncopy_ref Rscript "$FINAL/stage2_finish.R" ref "$F/prepared" "$F/fits/noncopy_ref.rds" || return 1
  export SEED=$((PRIVACY_SEED_BASE + 100 + k))
  run stage1 Rscript "$FINAL/stage1.R" "$F/prepared" "$F/gen/stage1" || return 1
  for e in $ENGINES; do
    run "sample_$e" env STAGE2_ERROR_LOG="$F/sample_$e.error.log" "$PY" "$FINAL/stage2.py" sample "$e" "$F/fits" "$F/gen/stage1" "$F/gen/$e/values.csv" || return 1
    run "finish_$e" Rscript "$FINAL/stage2_finish.R" rep "$F/gen/stage1" "$F/gen/$e/values.csv" "$F/gen/$e" "$F/fits/noncopy_ref.rds" || return 1
  done
  echo "$(date -u +%H:%M:%S) done exit=$rc" >> "$F/status"
  return "$rc"
}

for pair in "1 2" "3 4" "5"; do
  for k in $pair; do fold "$k" & done
  wait
done
failed=()
for k in 1 2 3 4 5; do grep -q ' done exit=0$' "$V/$k/status" 2>/dev/null || failed+=("$k"); done
if [ "${#failed[@]}" -ne 0 ]; then
  echo "exit=1 folds failed: ${failed[*]}" > "$V/privacy.done"
  echo "privacy complete: no (folds failed: ${failed[*]})"
  exit 1
fi
result=0
for arm in stage1 $ENGINES; do
  Rscript "$FINAL/attacks.R" "$V" "$arm" 2> "$V/attacks_$arm.log" || result=1
done
echo "exit=$result" > "$V/privacy.done"
echo "privacy complete: $([ "$result" = 0 ] && echo yes || echo no)"
exit "$result"
