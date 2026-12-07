# Validation bars: yes/no lines only, read from score.R's summary and controls.R's controls.
# Usage:
#   Rscript bars.R report  <U> <arm> [<expected_reps>=50]   writes <U>/summary/bars_<arm>.txt and .csv and prints the text
#   Rscript bars.R release <U> <arm> <validation_U>         release file vs the validation replicates; exit 1 if any fails
# Sections (cutoffs are project rules; gate v1 provenance is disclosed in GATE.md):
#   PRIMARY     Daniel's 8: patient and lab CI overlap > 0.5, max gap inside 1.96*sqrt(1.1), sign+significance >= 80%,
#               CART standardized pMSE < 2 (patient cart, lab cart_xperm).
#   CALIBRATED  the 44 recalibrated bars of the project, with the four ACF-vs-other-arm bars replaced by one ACF bar
#               against a real-vs-real control: 41 bars.
#   ORIGINAL    the pre-recalibration bars, without the ACF-vs-other-arm bars: 33 bars (shown for the manuscript).
#   HELD-OUT    analyses neither stage calibrates to: 7 families x 3 rules.
#   LEVEL 2     held-out families and slope: overlap, 95% inside band, sign+significance.
#   SHAPE       nine distribution features within the real-vs-real control's 95th percentile.
#   TABLES      patient two-way tables: worst median pMSE ratio < 10 (synthpop guidance).
#   VALIDITY    no impossible records; every real patient category present.
#   SINGLE FILE how many replicates pass the single-file checks (not a bar).
# PRIMARY, LEVEL 2 and VALIDITY feed gate.R; every other section is a diagnostic (see GATE.md).
suppressPackageStartupMessages({ library(dplyr); library(readr) })
options(warn = -1)
BAND <- 1.96 * sqrt(1.1)
LEVELS <- c("patient", "lab", "slope")
HELD <- c("death", "labcount", "abnormal", "variability", "crosslab", "next10lab", "next10slope")
SHAPE <- c("value", "series_sd", "abs_change", "gap_hours", "followup", "labs_per_patient", "encounters", "icc", "crosslab")
GATE_NAMES <- paste(rep(c("traj", "diff", "profile", "panel"), each = 2L), rep(c("exact", "nn"), 4L))
NONCOPYING_METRICS <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
  "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
  "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared", "profile_exact_match_share_syn",
  "profile_exact_match_share_holdout", "profile_nn_median_syn", "profile_nn_median_holdout", "n_profiles_compared",
  "panel_exact_match_share_syn", "panel_exact_match_share_holdout", "panel_nn_median_syn", "panel_nn_median_holdout",
  "n_panels_compared")

yn <- function(x) if (isTRUE(x)) "yes" else "no"
read_or_null <- function(f) if (file.exists(f)) tryCatch(read.csv(f, check.names = FALSE), error = function(e) NULL) else NULL
one_row <- function(d, ...) { if (is.null(d)) return(data.frame()); keep <- Reduce(`&`, list(...)); d[keep %in% TRUE, , drop = FALSE] }

# Per-replicate non-copying gates and coverage, as the project's bar scripts check them.
privacy_record <- function(dir) {
  missing <- setNames(rep(FALSE, length(GATE_NAMES) + 2L), c("valid", "coverage", GATE_NAMES))
  tryCatch({
    privacy <- read_or_null(file.path(dir, "noncopying.csv")); summary <- read_or_null(file.path(dir, "generation_summary.csv"))
    if (is.null(privacy) || is.null(summary)) return(missing)
    schema <- identical(names(privacy), c("metric", "value")) && identical(as.character(privacy$metric), NONCOPYING_METRICS) &&
      is.numeric(privacy$value) && all(is.finite(privacy$value))
    cov <- if (identical(names(summary), c("metric", "value"))) summary$value[summary$metric == "share_numeric_rows_modelled"] else NULL
    if (!schema || length(cov) != 1L || !is.finite(cov)) return(missing)
    pv <- setNames(privacy$value, privacy$metric)
    if (!all(pv[c("n_series_compared", "n_diff_series_compared", "n_profiles_compared", "n_panels_compared")] > 0)) return(missing)
    gates <- unlist(lapply(c("traj", "diff", "profile", "panel"), function(prefix) {
      c(pv[[paste0(prefix, "_exact_match_share_syn")]] <= pv[[paste0(prefix, "_exact_match_share_holdout")]],
        pv[[paste0(prefix, "_nn_median_syn")]] >= .9 * pv[[paste0(prefix, "_nn_median_holdout")]])
    }), use.names = FALSE)
    c(valid = TRUE, coverage = cov > .9, setNames(gates, GATE_NAMES))
  }, error = function(e) missing)
}

report <- function(U, ARM, expected) {
  S <- file.path(U, "summary")
  m <- read_or_null(file.path(S, "specific_measures_summary.csv")); p <- read_or_null(file.path(S, "pmse_summary.csv"))
  held <- read_or_null(file.path(S, "held_measures_summary.csv")); shape <- read_or_null(file.path(S, "shape_summary.csv"))
  tables <- read_or_null(file.path(S, "tables_summary.csv")); validity <- read_or_null(file.path(S, "validity_summary.csv"))
  single <- read_or_null(file.path(S, "single_file_summary.csv")); acf_rep <- read_or_null(file.path(S, "serial_acf_by_rep.csv"))
  coefficients <- read_or_null(file.path(S, "specific_measures_by_coefficient.csv"))
  held_coefficients <- read_or_null(file.path(S, "held_measures_by_coefficient.csv"))
  C <- file.path(U, "controls")
  acf_ctl <- read_or_null(file.path(C, "acf_control.csv")); shape_ctl <- read_or_null(file.path(C, "shape_control.csv"))
  priv_ctl <- read_or_null(file.path(C, "privacy_control.csv"))
  totals <- list(); rows <- list(); section <- NULL
  head <- function(name) { section <<- name; totals[[name]] <<- logical(); cat(sprintf("\n== %s\n", name)) }
  bar <- function(label, ok) {
    ok <- isTRUE(ok); totals[[section]] <<- c(totals[[section]], ok)
    rows[[length(rows) + 1L]] <<- data.frame(section = section, label = sub(":$", "", sub("^\\S+ ", "", label)), pass = ok, kind = "bar")
    cat(label, yn(ok), "\n")
  }
  info <- function(label, ok) {
    rows[[length(rows) + 1L]] <<- data.frame(section = section, label = sub(":$", "", sub("^\\S+ ", "", label)),
      pass = if (is.na(ok)) NA else isTRUE(ok), kind = "info")
    cat(label, if (is.na(ok)) "-" else yn(ok), "\n")
  }
  em <- function(level) one_row(m, m$arm == ARM, m$level == level)
  ep <- function(level, model) one_row(p, p$arm == ARM, p$level == level, p$model == model)

  cat(sprintf("VALIDATION BARS %s\n", ARM))
  cat("replicates:", yn(!is.null(m) && nrow(m) > 0L && all(m$n_replicates[m$arm == ARM] == expected)), "(expected count)\n")

  head("PRIMARY")
  for (level in c("patient", "lab")) {
    r <- em(level); cm <- ep(level, if (level == "lab") "cart_xperm" else "cart")
    bar(sprintf("%s primary %s CI overlap > 0.5:", ARM, level), nrow(r) == 1L && r$IO_combined > .5)
    bar(sprintf("%s primary %s max gap inside band:", ARM, level), nrow(r) == 1L && r$max_d_combined < BAND)
    bar(sprintf("%s primary %s sign+significance agreement >= 80%%:", ARM, level),
      nrow(r) == 1L && r$sign_significance_agreement_combined >= .8)
    bar(sprintf("%s primary %s CART standardized pMSE < 2:", ARM, level), nrow(cm) == 1L && cm$standardized_pmse_median < 2)
  }
  files <- Sys.glob(file.path(U, "cart25", "reps", "*", paste0(ARM, "_pmse.csv")))
  z <- vapply(files, function(f) {
    r <- read_or_null(f); r <- one_row(r, r$level == "lab", r$model == "cart_xperm")
    if (nrow(r) == 1L && is.finite(r$null_sd) && r$null_sd > 0) (r$pmse - r$null_mean) / r$null_sd else NA_real_
  }, numeric(1))
  info(sprintf("%s primary sensitivity lab CART vs 25-permutation null (not a bar):", ARM),
    if (length(z) && all(is.finite(z))) median(z) < 2 else NA)
  cat(sprintf("%s passes all 8 primary tests: %s\n", ARM, yn(all(totals$PRIMARY))))

  # Coefficient and pMSE bars shared by the calibrated and original sections.
  coefficient_bars <- function() for (level in LEVELS) {
    r <- em(level)
    bar(sprintf("%s %s IO combined > 0.5:", ARM, level), nrow(r) == 1L && r$IO_combined > .5)
    bar(sprintf("%s %s IO combined > 0.7:", ARM, level), nrow(r) == 1L && r$IO_combined > .7)
    bar(sprintf("%s %s IO single > 0.5:", ARM, level), nrow(r) == 1L && r$IO_single > .5)
    bar(sprintf("%s %s max d combined inside band:", ARM, level), nrow(r) == 1L && r$max_d_combined < BAND)
    bar(sprintf("%s %s share above band <= 10%%:", ARM, level), nrow(r) == 1L && r$share_d_above_band_q95 <= .1)
    bar(sprintf("%s %s share below band <= 50%%:", ARM, level), nrow(r) == 1L && r$share_d_below_band_q05 <= .5)
    bar(sprintf("%s %s sign+significance agreement >= 80%%:", ARM, level),
      nrow(r) == 1L && r$sign_significance_agreement_combined >= .8)
  }
  pmse_bars <- function(levels, models) for (i in seq_along(levels)) {
    r <- ep(levels[i], models[i])
    bar(sprintf("%s %s %s standardized pMSE < 2:", ARM, levels[i], models[i]), nrow(r) == 1L && r$standardized_pmse_median < 2)
    bar(sprintf("%s %s %s pMSE ratio < 1.5:", ARM, levels[i], models[i]), nrow(r) == 1L && r$pmse_ratio_median < 1.5)
  }
  reps <- list.dirs(file.path(U, "reps"), recursive = FALSE, full.names = FALSE)
  records <- lapply(reps, function(r) privacy_record(file.path(U, "gen", r, ARM)))
  complete <- length(reps) == expected && all(vapply(records, `[[`, logical(1), "valid"))
  coverage_ok <- complete && all(vapply(records, `[[`, logical(1), "coverage"))
  failures <- setNames(vapply(GATE_NAMES, function(g) sum(!vapply(records, `[[`, logical(1), g)), numeric(1)), GATE_NAMES)

  head("CALIBRATED")
  coefficient_bars()
  pmse_bars(c("patient", "trajectory", "patient", "lab", "lab"), c("cart", "logistic_cv", "logistic_xperm", "logistic_xperm", "cart_xperm"))
  arm_acf <- if (!is.null(acf_rep)) median(acf_rep$error[acf_rep$arm == ARM]) else NA_real_
  ctl <- if (!is.null(acf_ctl)) acf_ctl$error[is.finite(acf_ctl$error)] else numeric()
  bar(sprintf("%s acf error within real-vs-real control (<= control q95):", ARM),
    is.finite(arm_acf) && length(ctl) == expected && arm_acf <= unname(quantile(ctl, .95)))
  info(sprintf("%s acf error <= control median (not a bar):", ARM),
    if (is.finite(arm_acf) && length(ctl)) arm_acf <= median(ctl) else NA)
  control_ok <- !is.null(priv_ctl) && identical(names(priv_ctl), c("gate", "part", "n_splits", "n_fail")) &&
    nrow(priv_ctl) == length(GATE_NAMES) && setequal(paste(priv_ctl$gate, priv_ctl$part), GATE_NAMES) &&
    all(priv_ctl$n_splits == expected) && all(priv_ctl$n_fail >= 0 & priv_ctl$n_fail <= priv_ctl$n_splits)
  for (g in GATE_NAMES) {
    cmp <- if (control_ok) priv_ctl$n_fail[paste(priv_ctl$gate, priv_ctl$part) == g] else NA_real_
    bar(sprintf("%s %s failure rate not above real-vs-real control (one-sided Fisher p >= .05):", ARM, g),
      complete && control_ok && length(cmp) == 1L &&
        fisher.test(matrix(c(failures[[g]], expected - failures[[g]], cmp, expected - cmp), 2L), alternative = "greater")$p.value >= .05)
  }
  bar(paste(ARM, "coverage gate holds in all replicates:"), coverage_ok)
  cat(sprintf("%s passes every calibrated bar: %s\n", ARM, yn(all(totals$CALIBRATED))))

  head("ORIGINAL")
  coefficient_bars()
  pmse_bars(c("patient", "patient", "lab", "lab", "trajectory"), c("logistic", "cart", "logistic", "cart", "logistic_cv"))
  bar(paste(ARM, "strict privacy gates hold in all replicates:"), complete && all(failures == 0))
  bar(paste(ARM, "coverage gate holds in all replicates:"), coverage_ok)
  cat(sprintf("%s passes every original bar: %s\n", ARM, yn(all(totals$ORIGINAL))))

  head("HELD-OUT")
  for (family in HELD) {
    r <- one_row(held, held$arm == ARM, held$level == family)
    ok_n <- nrow(r) == 1L && r$n_replicates == expected
    bar(sprintf("%s held %s CI overlap > 0.5:", ARM, family), ok_n && r$IO_combined > .5)
    bar(sprintf("%s held %s max gap inside band:", ARM, family), ok_n && r$max_d_combined < BAND)
    bar(sprintf("%s held %s sign+significance agreement >= 80%%:", ARM, family), ok_n && r$sign_significance_agreement_combined >= .8)
  }

  head("LEVEL 2")
  for (family in c("slope", HELD)) {
    r <- if (family == "slope") em("slope") else one_row(held, held$arm == ARM, held$level == family)
    d <- if (family == "slope") coefficients else held_coefficients
    k <- if (!is.null(d) && all(c("arm", "level", "is_intercept", "unstable_in_source", "d_combined") %in% names(d)) &&
             is.logical(d$is_intercept) && is.logical(d$unstable_in_source)) {
      selected <- one_row(d, d$arm == ARM, d$level == family)
      if (anyNA(selected$is_intercept) || anyNA(selected$unstable_in_source)) data.frame() else
        one_row(selected, !selected$is_intercept, !selected$unstable_in_source)
    } else data.frame()
    ok_n <- nrow(r) == 1L && is.numeric(r$n_replicates) && isTRUE(r$n_replicates == expected)
    bar(sprintf("%s level2 %s CI overlap > 0.5:", ARM, family),
      ok_n && is.numeric(r$IO_combined) && is.finite(r$IO_combined) && r$IO_combined > .5)
    bar(sprintf("%s level2 %s at least 95%% of coefficients inside band:", ARM, family),
      ok_n && nrow(k) > 0L && is.numeric(k$d_combined) && all(is.finite(k$d_combined)) && mean(k$d_combined < BAND) >= .95)
    bar(sprintf("%s level2 %s sign+significance agreement >= 80%%:", ARM, family),
      ok_n && is.numeric(r$sign_significance_agreement_combined) && is.finite(r$sign_significance_agreement_combined) &&
        r$sign_significance_agreement_combined >= .8)
  }
  cat(sprintf("%s passes all 24 level 2 checks: %s\n", ARM, yn(all(totals[["LEVEL 2"]]))))

  head("SHAPE")
  for (f in SHAPE) {
    r <- one_row(shape, shape$arm == ARM, shape$feature == f)
    c95 <- if (!is.null(shape_ctl)) shape_ctl$value[shape_ctl$feature == f] else numeric()
    c95 <- c95[is.finite(c95)]
    bar(sprintf("%s shape %s within real-vs-real control (<= control q95):", ARM, f),
      nrow(r) == 1L && r$n_replicates == expected && is.finite(r$value_median) && length(c95) == expected &&
        r$value_median <= unname(quantile(c95, .95)))
  }

  head("TABLES")
  tr <- one_row(tables, tables$arm == ARM)
  worst <- if (nrow(tr) && all(is.finite(tr$ratio_median))) max(tr$ratio_median) else NA_real_
  bar(sprintf("%s patient two-way tables worst median ratio < 10:", ARM), is.finite(worst) && all(tr$n_replicates == expected) && worst < 10)
  info(sprintf("%s patient two-way tables worst median ratio < 3 (not a bar):", ARM), if (is.finite(worst)) worst < 3 else NA)

  head("VALIDITY")
  v <- one_row(validity, validity$arm == ARM)
  full <- nrow(v) == 6L && all(v$n_replicates == expected)
  bar(sprintf("%s no impossible records in any replicate:", ARM),
    full && all(v$count_max[v$check != "real_patient_category_missing"] == 0))
  bar(sprintf("%s every real patient category present in every replicate:", ARM),
    full && all(v$count_max[v$check == "real_patient_category_missing"] == 0))

  head("SINGLE FILE")
  s <- one_row(single, single$arm == ARM)
  passing <- if (nrow(s)) s %>% group_by(rep) %>% summarise(ok = n() == 10L && all(pass %in% TRUE), .groups = "drop") else data.frame(ok = logical())
  cat(sprintf("%s replicates passing the single-file checks: %d of %d (not a bar)\n", ARM, sum(passing$ok), nrow(passing)))
  for (level in LEVELS) {
    label <- sprintf("%s %s coefficients with between-replicate variance above ubar*(r+1/M) (not a bar):", ARM, level)
    if (is.null(coefficients) || !all(c("arm", "level", "is_intercept", "unstable_in_source", "b_var", "ubar", "r") %in% names(coefficients))) {
      cat(label, "-\n")
    } else {
      r <- one_row(coefficients, coefficients$arm == ARM, coefficients$level == level,
                   !coefficients$is_intercept, !coefficients$unstable_in_source, is.finite(coefficients$b_var))
      if (all(is.finite(r$ubar)) && all(is.finite(r$r))) {
        cat(sprintf("%s %d of %d\n", label, sum(r$b_var > r$ubar * (r$r + 1 / expected)), nrow(r)))
      } else cat(label, "-\n")
    }
  }

  stopifnot(sum(vapply(rows, function(r) r$kind == "bar", logical(1))) == 139L)
  write.csv(do.call(rbind, rows), file.path(S, paste0("bars_", ARM, ".csv")), row.names = FALSE)

  cat("\n== TOTALS\n")
  for (name in names(totals)) if (length(totals[[name]]))
    cat(sprintf("%s %s passed: %d/%d\n", ARM, name, sum(totals[[name]]), length(totals[[name]])))
  TRUE
}

# Typical-file gate (Jared's ruling, 2026-11-22, made after the first release under the fixed-threshold rule failed on
# sign+significance): the released file passes when, on every single-file check, it is no worse than the 10th
# percentile of the validation replicates on the same check. "Share too close" is better when lower, so its bound is
# the 90th percentile. A shipped file that passes is not an unlucky draw from the validated generator. Absolute
# levels are reported beside it, without gating.
release <- function(U, ARM, REF) {
  s <- read_or_null(file.path(U, "summary", "single_file_summary.csv"))
  s <- one_row(s, s$arm == ARM, s$rep == 1L)
  ref <- read_or_null(file.path(REF, "summary", "single_file_summary.csv"))
  ref <- one_row(ref, ref$arm == ARM)
  cat(sprintf("RELEASE GATE %s (reference: %d validation replicates)\n", ARM, length(unique(ref$rep))))
  ok <- nrow(s) == 10L && length(unique(ref$rep)) >= 10L
  for (i in seq_len(nrow(s))) {
    lower_better <- grepl("too close", s$check[i])
    r <- ref$value[ref$check == s$check[i] & is.finite(ref$value)]
    bound <- if (length(r) >= 10L) unname(quantile(r, if (lower_better) .9 else .1, type = 7)) else NA_real_
    typical <- is.finite(s$value[i]) && is.finite(bound) && (if (lower_better) s$value[i] <= bound else s$value[i] >= bound)
    ok <- ok && typical
    cat(sprintf("%s release %s, no worse than 90%% of validation replicates:", ARM, s$check[i]), yn(typical), "\n")
    cat(sprintf("%s release %s, absolute level (not a bar):", ARM, s$check[i]), yn(isTRUE(as.logical(s$pass[i]))), "\n")
  }
  cat(sprintf("%s release gate passes: %s\n", ARM, yn(ok)))
  ok
}

main <- function(args) {
  if (length(args) >= 3L && args[1L] == "report" && length(args) <= 4L) {
    expected <- if (length(args) == 4L) suppressWarnings(as.integer(args[4L])) else 50L
    if (is.na(expected) || expected < 1L || grepl("_", args[3L])) stop("Invalid arguments")
    con <- file(file.path(args[2L], "summary", paste0("bars_", args[3L], ".txt")), open = "wt")
    sink(con, split = TRUE)
    on.exit({ sink(); close(con) }, add = TRUE)
    report(args[2L], args[3L], expected)
  } else if (length(args) == 4L && args[1L] == "release") {
    release(args[2L], args[3L], args[4L])
  } else stop("Usage: bars.R report <U> <arm> [<expected_reps>] | release <U> <arm> <validation_U>")
}

if (sys.nframe() == 0L) {
  ok <- tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) { cat("Checks complete: no\n"); FALSE })
  if (!isTRUE(ok)) quit(save = "no", status = 1L)
}
