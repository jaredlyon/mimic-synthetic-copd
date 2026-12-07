# MIMIC COPD arms scoreboard: Daniel's 8 validation tests (primary) and the 44 calibrated bars (secondary), one row
# per arm, read from finished utility-harness folders. Prints only yes/no and counts.
# Usage: Rscript score.R <label>=<U_dir>[:ARM,ARM...] [...]
#   U_dir is a harness folder holding summary/ (and optionally cart25/reps/ from a CART25=1 run); the optional
#   arm list limits the rows (default: every arm in the folder's summary, including linked comparators).
# Daniel's 8 (runs/arm_Cme/20261119_hurdle_confirmation_dbirouty/summarize.py): for the patient and lab models,
#   coefficient interval overlap > 0.5, max coefficient gap inside 1.96*sqrt(1.1), sign+significance agreement >= 80%,
#   CART standardized pMSE < 2 (patient: cart, lab: cart_xperm). "cart25": the lab CART check against a
#   25-permutation null, median z < 2 over replicates, as in his sensitivity check.
suppressPackageStartupMessages({library(dplyr); library(readr)})
options(warn = -1)

yn <- function(x) if (length(x) != 1L || is.na(x)) "-" else if (x) "yes" else "no"

own_bars <- function(S, arm, kind) {
  f <- file.path(S, paste0("bars_", kind, "_", arm, ".txt"))
  if (!file.exists(f) && arm == "E") f <- file.path(S, paste0("bars_", kind, ".txt"))  # shared harness scores only E
  if (!file.exists(f)) return("-")
  x <- grep(paste0("^", arm, " .*: (yes|no) *$"), readLines(f, warn = FALSE), value = TRUE)
  x <- x[!grepl("not a bar|passes every", x)]
  if (!length(x)) "-" else sprintf("%d/%d", sum(grepl(": yes *$", x)), length(x))
}

cart25 <- function(U, arm) {
  files <- Sys.glob(file.path(U, "cart25", "reps", "*", paste0(arm, "_pmse.csv")))
  if (!length(files)) return(c(test = NA, n = 0))
  z <- vapply(files, function(f) {
    r <- read_csv(f, show_col_types = FALSE, progress = FALSE) %>% filter(level == "lab", model == "cart_xperm")
    if (nrow(r) == 1L && is.finite(r$null_sd) && r$null_sd > 0) (r$pmse - r$null_mean) / r$null_sd else NA_real_
  }, numeric(1))
  c(test = if (all(is.finite(z))) median(z) < 2 else NA, n = length(z))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || !all(grepl("^[^=]+=.+$", args))) stop("usage")
  cat(sprintf("%-8s %-10s %-4s | %-27s | %-27s | %-5s | %-9s | %-6s %-6s\n", "arm", "run", "reps",
    "patient: ovl gap sign cart", "lab: ovl gap sign cart", "Dan8", "cart25", "calib", "orig"))
  for (a in args) {
    label <- sub("=.*", "", a); spec <- sub("^[^=]+=", "", a)
    U <- sub(":.*", "", spec); keep <- if (grepl(":", spec)) strsplit(sub("^[^:]*:", "", spec), ",")[[1]] else NULL
    S <- file.path(U, "summary")
    sm <- read_csv(file.path(S, "specific_measures_summary.csv"), show_col_types = FALSE, progress = FALSE)
    pm <- read_csv(file.path(S, "pmse_summary.csv"), show_col_types = FALSE, progress = FALSE)
    for (arm in sort(intersect(unique(sm$arm), if (is.null(keep)) unique(sm$arm) else keep))) {
      tests <- character(); n <- NA
      for (lv in c("patient", "lab")) {
        r <- sm %>% filter(.data$arm == !!arm, level == lv)
        cm <- pm %>% filter(.data$arm == !!arm, level == lv, model == if (lv == "lab") "cart_xperm" else "cart")
        if (nrow(r) != 1L || nrow(cm) != 1L) { tests <- c(tests, rep("-", 4)); next }
        n <- r$n_replicates
        tests <- c(tests, yn(r$IO_combined > .5), yn(r$max_d_combined < 1.96 * sqrt(1.1)),
          yn(r$sign_significance_agreement_combined >= .8), yn(cm$standardized_pmse_median < 2))
      }
      scored <- sum(tests != "-")
      c25 <- cart25(U, arm)
      cat(sprintf("%-8s %-10s %-4s | %-7s %-3s %-4s %-4s     | %-7s %-3s %-4s %-4s | %-5s | %-9s | %-6s %-6s\n",
        arm, label, n, tests[1], tests[2], tests[3], tests[4], tests[5], tests[6], tests[7], tests[8],
        if (scored) sprintf("%d/%d", sum(tests == "yes"), scored) else "-",
        if (c25[["n"]]) sprintf("%s (%d)", yn(as.logical(c25[["test"]])), c25[["n"]]) else "-",
        own_bars(S, arm, "calibrated"), own_bars(S, arm, "original")))
    }
  }
}

tryCatch(main(), error = function(e) { message("scoreboard complete: no"); quit(save = "no", status = 1L) })
