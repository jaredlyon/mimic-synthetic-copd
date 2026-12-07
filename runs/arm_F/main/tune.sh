#!/bin/bash
cd "$(dirname "$0")" || exit 1
source ./env.sh || exit 1
TUNE_MODELS=${TUNE_MODELS:-"vae tf diff"}
TRIALS=${TRIALS:-40}
CONC=${CONC:-4}
rm -f "$W/fits/tune.done" || exit 1
[ -f "$W/fits/prep.pt" ] || exit 1
for m in $TUNE_MODELS; do
  case "$m" in vae|tf|diff) ;; *) exit 1 ;; esac
done
if [ ! -f "$W/fits/privacy_ref.rds" ]; then
  Rscript "$F/arm_F_finish.R" prep "$P" "$W/fits/privacy_ref.rds" > "$W/fits/privacy_ref.log" 2>&1 || exit 1
fi

privacy_check() {
  local m=$1 C="$W/tunecheck/$1" source_dir result=error
  if rm -rf "$C" && mkdir -p "$C/utility" &&
     ln -s "$W/fits" "$C/fits" &&
     source_dir=$(readlink -f "$U/source") && [ -d "$source_dir" ] &&
     ln -s "$source_dir" "$C/utility/source" &&
     mkdir -p "$C/utility/reps" "$C/utility/gen" "$C/utility/crosslab"; then
    (
      unset ARMF_FAKE_A
      ARMF_WORK="$C" ARMS="F$m" ARMF_LINK_SHARED=0 ./rep.sh 1 > /dev/null 2>&1
    )
    if cp "$C/utility/reps/1/status" "$W/fits/$m/tunecheck_rank${k}_status" &&
       grep -q ' done exit=0$' "$C/utility/reps/1/status"; then
      result=$(Rscript - "$C/utility/gen/1/F$m/validation_F${m}_privacy_noncopying.csv" 2>/dev/null <<'RS'
args <- commandArgs(TRUE)
ok <- tryCatch(withCallingHandlers({
  privacy <- read.csv(args[1L], check.names = FALSE)
  stopifnot(identical(names(privacy), c("metric", "value")),
    !anyDuplicated(privacy$metric), is.numeric(privacy$value))
  pv <- setNames(privacy$value, privacy$metric)
  gates <- vapply(c("traj", "diff"), function(prefix) {
    metrics <- c(paste0(prefix, c("_exact_match_share_syn", "_exact_match_share_holdout",
      "_nn_median_syn", "_nn_median_holdout")),
      if (prefix == "traj") "n_series_compared" else "n_diff_series_compared")
    values <- pv[metrics]
    all(is.finite(values)) && values[5L] > 0 &&
      values[1L] <= values[2L] && values[3L] >= .9 * values[4L]
  }, logical(1))
  all(gates)
}, warning = function(w) invokeRestart("muffleWarning")), error = function(e) FALSE)
cat(if (isTRUE(ok)) "yes\n" else "no\n")
RS
      ) || result=error
      case "$result" in yes|no) ;; *) result=error ;; esac
    fi
  fi
  rm -rf "$C" || result=error
  printf '%s\n' "$result"
}

FAILS=0
for m in $TUNE_MODELS; do
  mkdir -p "$W/fits/$m" || exit 1
  ARMF_ERROR_LOG="$W/fits/$m/tune_error.log" "$PY" "$SCRIPT" tune "$m" "$W/fits" "$TRIALS" "$CONC" > "$W/fits/$m/tune.log" 2>&1
  result=$?
  printf '%s tune exit=%s\n' "$m" "$result" >> "$W/fits/tune.done"
  if [ "$result" -ne 0 ]; then
    FAILS=$((FAILS + 1))
    continue
  fi
  accepted=
  for k in 1 2 3; do
    "$PY" "$SCRIPT" pick "$m" "$W/fits" "$k" > "$W/fits/$m/pick.log" 2>&1 || break
    ARMF_ERROR_LOG="$W/fits/$m/error.log" "$PY" "$SCRIPT" train "$m" "$W/fits" > "$W/fits/$m/train.log" 2>&1
    result=$?
    privacy=error
    if [ "$result" -ne 0 ]; then
      FAILS=$((FAILS + 1))
    else
      privacy=$(privacy_check "$m" 2>/dev/null)
    fi
    printf '%s rank=%s train exit=%s privacy=%s\n' "$m" "$k" "$result" "$privacy" >> "$W/fits/tune.done"
    if [ "$privacy" = yes ]; then
      accepted=$k
      break
    fi
  done
  if [ -z "$accepted" ]; then
    rm -f "$W/fits/$m/hparams.json" || exit 1
    ARMF_ERROR_LOG="$W/fits/$m/error.log" "$PY" "$SCRIPT" train "$m" "$W/fits" > "$W/fits/$m/train.log" 2>&1
    [ "$?" = 0 ] || FAILS=$((FAILS + 1))
    accepted=default
  fi
  printf '%s accepted=%s\n' "$m" "$accepted" >> "$W/fits/tune.done"
done
exit "$((FAILS != 0))"
