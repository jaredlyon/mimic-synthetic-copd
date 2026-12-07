#!/bin/bash
# Stage-1 in/out attack on profiles and schedules; lab values are not covered.
# OUTLIER_TARGETS_EACH defaults to 5 per kind, OUTLIER_BUILDS to 10; jobs use PAR workers.
# Writes $OUT/outlier/{status,outlier.done,summary/outlier_attack.{txt,csv}}; build directories are removed.
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
source "$FINAL/config.sh"
V=$OUT/outlier
B=${OUTLIER_BUILDS:-10}
mkdir -p "$V" || exit 1
trap 'rc=$?; printf "exit=%s\n" "$rc" > "$V/outlier.done"' EXIT
if [ ! -f "$OUT/prepared/patients.csv" ]; then
  echo "outlier prepared: no"
  exit 1
fi
if ! [[ "$B" =~ ^[1-9][0-9]*$ && "$PAR" =~ ^[1-9][0-9]*$ && "$PRIVACY_SEED_BASE" =~ ^[1-9][0-9]*$ ]]; then
  echo "outlier settings: no"
  exit 1
fi
rm -rf "$V" && mkdir -p "$V/prepared_out" "$V/gen" "$V/scores" "$V/logs" "$V/summary" || exit 1

echo "outlier targets"
Rscript "$FINAL/outlier.R" targets "$OUT/prepared" "$V/targets.csv" > "$V/logs/targets.log" 2>&1 || {
  echo "outlier targets: no"
  exit 1
}
: > "$V/jobs"
for ((b = 1; b <= B; b++)); do printf 'in 0 %s\n' "$b" >> "$V/jobs"; done
while IFS=, read -r t rest; do
  [ "$t" = t ] && continue
  Rscript "$FINAL/outlier.R" drop "$OUT/prepared" "$V/targets.csv" "$t" "$V/prepared_out/$t" > "$V/logs/drop_$t.log" 2>&1 || {
    echo "outlier drop: no"
    exit 1
  }
  for ((b = 1; b <= B; b++)); do printf 'out %s %s\n' "$t" "$b" >> "$V/jobs"; done
done < "$V/targets.csv"

outlier_job() {
  local world=$1 t=$2 b=$3 name=$1.$2.$3 rc=0 prepared seed
  local build=$V/gen/$name
  if [ "$world" = in ]; then
    prepared=$OUT/prepared
    seed=$((PRIVACY_SEED_BASE + 1000 + b))
  else
    prepared=$V/prepared_out/$t
    seed=$((PRIVACY_SEED_BASE + 2000 + 100 * t + b))
  fi
  {
    SEED=$seed Rscript "$FINAL/stage1.R" "$prepared" "$build" &&
      Rscript "$FINAL/outlier.R" score "$OUT/prepared" "$V/targets.csv" "$build" "$world" "$t" "$b" "$V/scores/$name.csv"
  } > "$V/logs/$name.log" 2>&1 || rc=1
  rm -rf "$build" >> "$V/logs/$name.log" 2>&1 || rc=1
  printf '%s %s exit=%s\n' "$(date -u +%H:%M:%S)" "$name" "$rc" >> "$V/status"
  return "$rc"
}
export FINAL OUT V PRIVACY_SEED_BASE
export -f outlier_job
echo "outlier builds"
if ! xargs -P "$PAR" -n 3 bash -c 'outlier_job "$@"' _ < "$V/jobs" > "$V/logs/jobs.log" 2>&1; then
  echo "outlier complete: no"
  exit 1
fi
Rscript "$FINAL/outlier.R" report "$V/scores" "$V/summary" 2> "$V/logs/report.log" || {
  echo "outlier complete: no"
  exit 1
}
echo "outlier complete: yes"
