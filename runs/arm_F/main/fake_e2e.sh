#!/bin/bash
cd "$(dirname "$0")" || exit 1
rm -rf /tmp/armf_fake || exit 1
Rscript /srv/project/fake/make_fake.R /tmp/armf_fake/fx || exit 1
export ARMF_WORK=/tmp/armf_fake ARMF_P=/tmp/armf_fake/fx/p ARMF_LINK_SHARED=0 ARMF_FAKE_A=/tmp/armf_fake/fx/a
source ./env.sh
for ARM in $ARMS; do
  m=${ARM#F}
  if [ -f "$F/fits/$m/hparams.json" ]; then
    mkdir -p "/tmp/armf_fake/fits/$m" || exit 1
    cp "$F/fits/$m/hparams.json" "/tmp/armf_fake/fits/$m/hparams.json" || exit 1
  fi
done
Rscript "$S/utility_measures.R" source "$P" "$U" > "$W/source.log" 2>&1 || exit 1
./train.sh || exit 1
./run_all.sh 3 3 || exit 1
Rscript - "$U" $ARMS <<'RS'
args <- commandArgs(TRUE)
U <- args[1L]
stopifnot(identical(U, "/tmp/armf_fake/utility"))
arms <- args[-1L]
passed <- vapply(arms, function(arm) {
  path <- file.path(U, "summary", paste0("bars_original_", arm, ".txt"))
  lines <- if (file.exists(path)) readLines(path, warn = FALSE) else character()
  labels <- paste(arm, c("lab IO combined > 0.5:", "lab sign+significance agreement >= 80%:",
    "acf error < A:", "coverage gate holds in all replicates:"))
  ok <- all(vapply(labels, function(label) {
    line <- lines[startsWith(lines, label)]
    length(line) == 1L && grepl("[[:space:]]yes[[:space:]]*$", line)
  }, logical(1)))
  cat(sprintf("FAKE GATE %s: %s\n", arm, if (ok) "PASS" else "FAIL"))
  ok
}, logical(1))
for (arm in c("E", arms)) {
  files <- list.files(file.path(U, "crosslab"), full.names = TRUE)
  files <- files[endsWith(basename(files), paste0("_", arm, ".csv"))]
  pair <- lapply(files, function(path) {
    d <- read.csv(path, colClasses = c(lab_a = "character", lab_b = "character"))
    d[d$lab_a == "51001" & d$lab_b == "51002", c("r_real", "r_syn"), drop = FALSE]
  })
  pair <- do.call(rbind, pair)
  med <- function(x) if (any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
  cat(sprintf("FAKE PAIR %s 51001 51002 median r_real=%s r_syn=%s\n", arm, med(pair$r_real), med(pair$r_syn)))
}
quit(save = "no", status = as.integer(!all(passed)))
RS
