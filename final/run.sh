#!/bin/bash
# The product: raw extract -> prepared data -> stage 1 -> stage 2 (each engine) -> scores -> release and Level 1 gates.
# Trains the stage-2 networks when the prepared data changed or a fit is missing.
# Writes $OUT/release/synthetic_copd_patients.csv and synthetic_copd_labevents.csv (the FINAL_ENGINE dataset) only
# when Level 1 passes and the file is no worse than 90% of dev validation replicates on every single-file check.
# Exit 0 = released, 1 = either gate failed or inputs pending (no final files), 2 = a generation/scoring/copy step failed.
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 2
source "$FINAL/config.sh"
P=$OUT/prepared; FITS=$OUT/fits; R=$OUT/release
mkdir -p "$OUT" "$FITS" || exit 2
step() {  # step <name> <command...>: run quietly, log to $OUT/logs, print yes/no
  local name=$1; shift
  "$@" > "$OUT/logs/$name.log" 2>&1
  local rc=$?
  echo "$name: $([ "$rc" = 0 ] && echo yes || echo no)"
  [ "$rc" = 0 ] || { echo "run complete: no (step $name)"; exit 2; }
}
mkdir -p "$OUT/logs" || exit 2
step prep Rscript "$FINAL/prep.R" "$DATA_CSV" "$P"

inputs=$(cat "$P/patients.csv" "$P/events.csv" | sha256sum | cut -c1-16)
retrain=0
[ "$(cat "$FITS/inputs" 2>/dev/null)" = "$inputs" ] || retrain=1
for e in $ENGINES; do [ -f "$FITS/$e/model.pt" ] || retrain=1; done
if [ "$retrain" = 1 ]; then
  rm -f "$FITS/inputs"
  step stage2_prep env STAGE2_ERROR_LOG="$OUT/logs/stage2_prep.error.log" "$PY" "$FINAL/stage2.py" prep "$P" "$FITS"
  for e in $ENGINES; do
    step "train_$e" train_env env STAGE2_ERROR_LOG="$OUT/logs/train_$e.error.log" "$PY" "$FINAL/stage2.py" train "$e" "$FITS"
    echo "early stopping reached ($e): $([ -f "$FITS/$e/converged" ] && echo yes || echo no)"
  done
  echo "$inputs" > "$FITS/inputs"
fi
step noncopy_ref Rscript "$FINAL/stage2_finish.R" ref "$P" "$FITS/noncopy_ref.rds"

rm -rf "$R" && mkdir -p "$R/score/gen/1" || exit 2
export SEED=$RELEASE_SEED
step release_stage1 Rscript "$FINAL/stage1.R" "$P" "$R/stage1"
for e in $ENGINES; do
  step "release_sample_$e" env STAGE2_ERROR_LOG="$OUT/logs/release_sample_$e.error.log" "$PY" "$FINAL/stage2.py" sample "$e" "$FITS" "$R/stage1" "$R/$e/values.csv"
  step "release_finish_$e" Rscript "$FINAL/stage2_finish.R" rep "$R/stage1" "$R/$e/values.csv" "$R/$e" "$FITS/noncopy_ref.rds"
done
step release_source env -u SEED Rscript "$FINAL/score.R" source "$P" "$R/score"
for arm in stage1 $ENGINES; do
  ln -sfn "../../../$arm" "$R/score/gen/1/$arm" || exit 2
  step "release_score_$arm" Rscript "$FINAL/score.R" arm "$R/score" "$arm" 1 "$R/$arm"
  [ "$arm" = stage1 ] || step "release_adopt_$arm" Rscript "$FINAL/stage2_finish.R" adopt "$R/score" 1 "$arm"
done
step release_summary Rscript "$FINAL/score.R" summary "$R/score"
REF=$OUT/validate/dev   # the release must be a typical draw from the validated generator (see bars.R release)
if [ ! -f "$REF/summary/single_file_summary.csv" ]; then
  echo "release gate pending: run validate.sh dev first, then run.sh again"
  exit 1
fi
for arm in stage1 $ENGINES; do
  Rscript "$FINAL/bars.R" release "$R/score" "$arm" "$REF" > "$R/gate_$arm.txt" 2>&1
  tail -n 1 "$R/gate_$arm.txt"
done
if [ ! -f "$OUT/validate/$GATE_SET/summary/bars_$FINAL_ENGINE.csv" ] ||
   [ ! -f "$OUT/privacy/summary/attacks_${FINAL_ENGINE}_lines.csv" ]; then
  echo "gate pending: run validate.sh $GATE_SET and privacy.sh first"
  exit 1
fi
Rscript "$FINAL/gate.R" "$OUT/validate/$GATE_SET" "$OUT/privacy" "$FINAL_ENGINE" > "$R/gate_level_$FINAL_ENGINE.txt" 2>&1 || {
  echo "gate level 1 not passed: no final files written"
  exit 1
}
grep -E "^$FINAL_ENGINE (level 1 passes|level 2 passes|gate level reached): " "$R/gate_level_$FINAL_ENGINE.txt"
if grep -q "^$FINAL_ENGINE release gate passes: yes$" "$R/gate_$FINAL_ENGINE.txt" &&
   grep -q "^$FINAL_ENGINE level 1 passes: yes$" "$R/gate_level_$FINAL_ENGINE.txt"; then
  cp "$R/$FINAL_ENGINE/synthetic_patients.csv" "$R/synthetic_copd_patients.csv" &&
    cp "$R/$FINAL_ENGINE/synthetic_labevents.csv" "$R/synthetic_copd_labevents.csv" || exit 2
  echo "synthetic_copd_patients.csv"; echo "synthetic_copd_labevents.csv"
  echo "run complete: yes"
  exit 0
fi
if ! grep -q "^$FINAL_ENGINE level 1 passes: yes$" "$R/gate_level_$FINAL_ENGINE.txt"; then
  echo "gate level 1 not passed: no final files written"
else
  echo "release gate failed: no final files written"
fi
exit 1
