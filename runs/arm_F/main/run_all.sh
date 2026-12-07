#!/bin/bash
# Parallel replicates, then a complete-only sandbox summary and reports.
cd "$(dirname "$0")" || exit 1
source ./env.sh
M=${1:-50}; PAR=${2:-4}
mkdir -p "$W" || exit 1
rm -f "$W/run_all.done"
if [ "$#" -gt 2 ] || ! [[ "$M" =~ ^[1-9][0-9]*$ && "$PAR" =~ ^[1-9][0-9]*$ ]]; then
  echo "invalid replicate or parallel count" > "$W/run_all.done"
  exit 1
fi
mkdir -p "$U"/{reps,gen,summary,crosslab} || { echo "sandbox setup failed" > "$W/run_all.done"; exit 1; }
for u in "$U" "$U/cart25"; do
  mkdir -p "$u/reps" && { [ -e "$u/source" ] || ln -s "$SHARED_U/source" "$u/source"; } || { echo "source link failed" > "$W/run_all.done"; exit 1; }
done
for ARM in $ARMS; do
  m=${ARM#F}
  [ -f "$W/fits/$m/model.pt" ] || { echo "missing fit $m" > "$W/run_all.done"; exit 1; }
done
if [ ! -f "$W/fits/privacy_ref.rds" ]; then
  Rscript "$F/arm_F_finish.R" prep "$P" "$W/fits/privacy_ref.rds" > "$W/fits/privacy_ref.log" 2>&1 || { echo "privacy reference failed" > "$W/run_all.done"; exit 1; }
fi
seq 1 "$M" | xargs -P "$PAR" -I{} ./rep.sh {}
failed=()
for ((r = 1; r <= M; r++)); do
  grep -q ' done exit=0$' "$U/reps/$r/status" 2>/dev/null || failed+=("$r")
done
if [ "${#failed[@]}" -ne 0 ]; then
  echo "reps failed: ${failed[*]}" > "$W/run_all.done"
  exit 1
fi
Rscript "$S/utility_measures.R" summary "$U" > "$U/summary.log" 2>&1
result=$?
if [ "$result" = 0 ]; then
  for ARM in ${CHECK_E:+E} $ARMS; do  # CHECK_E=1 also scores E on this sandbox's seeds
    Rscript "$F/check_original_bars_F.R" "$M" "$ARM" "$U" > "$U/summary/check_$ARM.log" 2>&1
    Rscript "$F/check_calibrated_bars_F.R" "$M" "$ARM" "$U" >> "$U/summary/check_$ARM.log" 2>&1
  done
  Rscript "$F/crosslab.R" summary "$U" E $ARMS > "$U/summary/crosslab.log" 2>&1
fi
echo "summary exit=$result" > "$W/run_all.done"
exit "$result"
