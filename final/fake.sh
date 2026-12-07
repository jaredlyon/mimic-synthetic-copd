#!/bin/bash
# Self-test on wholly artificial data: make_fake.R -> selftest -> run.sh -> validate.sh dev (3 replicates), then
# known-truth checks per arm. Needs no real data, so a reviewer without MIMIC access can run the whole product.
# FAKE GATE <arm>: PASS needs, in the bar report: lab CI overlap > 0.5 and lab sign+significance agreement >= 80%
# (the checks the project's fake gate has always used), coverage, no impossible records, every category present;
# in every replicate: the planted COPD effect positive and significant for labs 51001, 51002, 51003 and 51009, and
# 51001-51002 the most correlated lab pair. Exit 1 on any FAIL.
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
export OUT=/tmp/final_fake DATA_CSV=/tmp/final_fake/fake.csv REPS=3 PAR=3
source "$FINAL/config.sh"
rm -rf "$OUT" && mkdir -p "$OUT" || exit 1
Rscript "$FINAL/make_fake.R" "$DATA_CSV" || exit 1
"$PY" "$FINAL/stage2.py" selftest || { echo "selftest: no"; exit 1; }
"$FINAL/run.sh"
rc=$?
[ "$rc" -le 1 ] || { echo "run.sh failed"; exit 1; }
echo "release gate on fake data: not evaluated (it compares the release with 10+ dev replicates; fake runs 3)"
"$FINAL/validate.sh" dev "$REPS" "$PAR" || exit 1
Rscript - "$OUT/validate/dev" "$REPS" stage1 $ENGINES <<'RS'
args <- commandArgs(TRUE)
U <- args[1L]; reps <- as.integer(args[2L]); arms <- args[-(1:2)]
yn <- function(x) if (isTRUE(x)) "yes" else "no"
passed <- vapply(arms, function(arm) {
  lines <- trimws(readLines(file.path(U, "summary", paste0("bars_", arm, ".txt")), warn = FALSE))
  has <- function(label) { hit <- lines[startsWith(lines, paste(arm, label))]; length(hit) >= 1L && all(endsWith(hit, " yes")) }
  checks <- c(
    lab_overlap = has("primary lab CI overlap > 0.5:"),
    lab_agreement = has("primary lab sign+significance agreement >= 80%:"),
    coverage = has("coverage gate holds in all replicates:"),
    validity = has("no impossible records in any replicate:"),
    categories = has("every real patient category present in every replicate:"),
    planted_copd = all(vapply(seq_len(reps), function(r) {
      d <- read.csv(file.path(U, "reps", r, paste0(arm, "_lab_coefs.csv")), colClasses = c(analysis = "character"))
      all(vapply(c("51001", "51002", "51003", "51009"), function(id) {
        x <- d[d$analysis == paste0("lab_mixed_", id) & d$term == "copdYes", ]
        nrow(x) == 1L && x$estimate > 0 && x$p_value < .05
      }, logical(1)))
    }, logical(1))),
    planted_pair = all(vapply(seq_len(reps), function(r) {
      d <- read.csv(file.path(U, "reps", r, paste0(arm, "_crosslab.csv")), colClasses = c(lab_a = "character", lab_b = "character"))
      d <- d[is.finite(d$r), ]
      nrow(d) > 0L && d$lab_a[which.max(d$r)] == "51001" && d$lab_b[which.max(d$r)] == "51002"
    }, logical(1))))
  for (k in names(checks)) cat(sprintf("FAKE CHECK %s %s: %s\n", arm, k, yn(checks[[k]])))
  ok <- all(checks)
  cat(sprintf("FAKE GATE %s: %s\n", arm, if (ok) "PASS" else "FAIL"))
  ok
}, logical(1))
quit(save = "no", status = as.integer(!all(passed)))
RS
