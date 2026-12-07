# ORIGINAL validation bars (as defined before Arm E). Some are failed by real-vs-real data; see check_calibrated_bars.R.
main <- function() {
S <- "/srv/project/runs/utility/summary"
con <- file(file.path(S, "bars_original.txt"), open = "wt")
sink(con, split = TRUE)
on.exit({ sink(); close(con) }, add = TRUE)
cat("ORIGINAL validation bars\n")
tryCatch(withCallingHandlers({
args <- commandArgs(TRUE)
expected <- if (length(args)) suppressWarnings(as.integer(args[1])) else 50L
if (length(expected) != 1L || is.na(expected) || expected < 1L) stop("Invalid expected replicate count")
yn <- function(x) ifelse(isTRUE(x), "yes", "no")
m <- read.csv(file.path(S, "specific_measures_summary.csv"))
p <- read.csv(file.path(S, "pmse_summary.csv"))
p <- p[p$model %in% c("logistic", "cart", "logistic_cv"), , drop = FALSE]
cat("replicates:", yn(nrow(m) > 0L && all(m$n_replicates == expected)), "(expected count)\n\n")
for (i in seq_len(nrow(m))) with(m[i, ], {
  cat(sprintf("%s %s\n", arm, level))
  cat("  IO combined > 0.5 / > 0.7:                   ", yn(IO_combined > .5), "/", yn(IO_combined > .7), "\n")
  cat("  IO single (optimistic) > 0.5:                ", yn(IO_single > .5), "\n")
  cat("  max d (combined) inside closed-form q95 band:", yn(max_d_combined < 1.96 * sqrt(1.1)), "\n")
  cat("  >10% of coefficients above band (distorted): ", yn(share_d_above_band_q95 > .1), "\n")
  cat("  >50% of coefficients below band (copying):   ", yn(share_d_below_band_q05 > .5), "\n")
  cat("  sign+significance agreement >= 80% (combined):", yn(sign_significance_agreement_combined >= .8), "\n")
})
cat("\npMSE (standardized median: < 2 = indistinguishable by this model)\n")
for (i in seq_len(nrow(p))) with(p[i, ], cat(sprintf("  %-3s %-8s %-9s", arm, level, model),
  "std < 2:", yn(standardized_pmse_median < 2), "| ratio < 1.5:", yn(pmse_ratio_median < 1.5), "\n"))

cat("\nSERIAL\n")
s <- read.csv(file.path(S, "serial_acf_summary.csv"))
for (other in c("A", "C0")) {
  if (all(c("Cme", other) %in% s$arm)) {
    cat(sprintf("Cme acf error < %s: ", other),
        yn(s$acf_abs_error_median[s$arm == "Cme"] < s$acf_abs_error_median[s$arm == other]), "\n")
  }
}
for (other in c("A", "C0", "Cme")) {
  if (all(c("D", other) %in% s$arm)) {
    cat(sprintf("D acf error < %s: ", other),
        yn(s$acf_abs_error_median[s$arm == "D"] < s$acf_abs_error_median[s$arm == other]), "\n")
  }
}
e_acf <- function(other) {
  e <- s[s$arm == "E", , drop = FALSE]
  cmp <- s[s$arm == other, , drop = FALSE]
  nrow(e) == 1L && nrow(cmp) == 1L && is.finite(e$acf_abs_error_median) &&
    is.finite(cmp$acf_abs_error_median) && e$acf_abs_error_median < cmp$acf_abs_error_median
}
for (other in c("A", "C0", "Cme", "D")) {
  cat(sprintf("E acf error < %s: ", other), yn(e_acf(other)), "\n")
}
cm <- m[m$arm == "Cme" & m$level == "lab", , drop = FALSE]
cp <- p[p$arm == "Cme" & p$model %in% c("logistic", "cart", "logistic_cv"), , drop = FALSE]
cat("\nC-ME criteria (2):",
    yn(nrow(cm) == 1L && cm$IO_combined > .5 &&
       cm$sign_significance_agreement_combined >= .8 &&
       nrow(cp) > 0L && all(cp$standardized_pmse_median < 2)), "\n")
dm <- m[m$arm == "D" & m$level == "lab", , drop = FALSE]
dp <- p[p$arm == "D" & p$model %in% c("logistic", "cart", "logistic_cv"), , drop = FALSE]
cat("\nD criteria (2):",
    yn(nrow(dm) == 1L && dm$IO_combined > .5 &&
       dm$sign_significance_agreement_combined >= .8 &&
       nrow(dp) > 0L && all(dp$standardized_pmse_median < 2)), "\n")

cat("\nC vs D\n")
if (nrow(dm) == 1L && nrow(cm) == 1L) {
  cat("D lab IO combined > Cme: ", yn(dm$IO_combined > cm$IO_combined), "\n")
  cat("D sign+sig agreement (combined) > Cme: ",
      yn(dm$sign_significance_agreement_combined > cm$sign_significance_agreement_combined), "\n")
}
for (i in seq_len(nrow(dp))) {
  cmp <- cp[cp$level == dp$level[i] & cp$model == dp$model[i], , drop = FALSE]
  cat(sprintf("D standardized pMSE < Cme (%s %s): ", dp$level[i], dp$model[i]),
      yn(nrow(cmp) == 1L && dp$standardized_pmse_median[i] < cmp$standardized_pmse_median), "\n")
}

cat("\nE UNDER ORIGINAL BARS\n")
e_checks <- logical()
e_bar <- function(label, ok) {
  ok <- isTRUE(ok)
  e_checks <<- c(e_checks, ok)
  cat(label, yn(ok), "\n")
}
for (level in c("patient", "lab", "slope")) {
  em <- m[m$arm == "E" & m$level == level, , drop = FALSE]
  e_bar(sprintf("E %s IO combined > 0.5:", level), nrow(em) == 1L && em$IO_combined > .5)
  e_bar(sprintf("E %s IO combined > 0.7:", level), nrow(em) == 1L && em$IO_combined > .7)
  e_bar(sprintf("E %s IO single > 0.5:", level), nrow(em) == 1L && em$IO_single > .5)
  e_bar(sprintf("E %s max d combined inside band:", level), nrow(em) == 1L && em$max_d_combined < 1.96 * sqrt(1.1))
  e_bar(sprintf("E %s share above band <= 10%%:", level), nrow(em) == 1L && em$share_d_above_band_q95 <= .1)
  e_bar(sprintf("E %s share below band <= 50%%:", level), nrow(em) == 1L && em$share_d_below_band_q05 <= .5)
  e_bar(sprintf("E %s sign+significance agreement >= 80%%:", level),
    nrow(em) == 1L && em$sign_significance_agreement_combined >= .8)
}
e_pmse <- data.frame(level = c("patient", "patient", "lab", "lab", "trajectory"),
  model = c("logistic", "cart", "logistic", "cart", "logistic_cv"))
for (i in seq_len(nrow(e_pmse))) {
  ep <- p[p$arm == "E" & p$level == e_pmse$level[i] & p$model == e_pmse$model[i], , drop = FALSE]
  e_bar(sprintf("E %s %s standardized pMSE < 2:", e_pmse$level[i], e_pmse$model[i]),
    nrow(ep) == 1L && ep$standardized_pmse_median < 2)
  e_bar(sprintf("E %s %s pMSE ratio < 1.5:", e_pmse$level[i], e_pmse$model[i]),
    nrow(ep) == 1L && ep$pmse_ratio_median < 1.5)
}
for (other in c("A", "C0", "Cme", "D")) {
  e_bar(sprintf("E acf error < %s:", other), e_acf(other))
}
# Lab files are discarded after scoring; validate the retained metrics in every replicate.
e_gate_names <- paste(rep(c("traj", "diff", "profile", "panel"), each = 2L), rep(c("exact", "nn"), 4L))
e_missing_privacy <- setNames(rep(FALSE, length(e_gate_names) + 2L), c("valid", "coverage", e_gate_names))
e_privacy <- function(dir) {
  tryCatch(withCallingHandlers({
    files <- file.path(dir, c("validation_E_privacy_noncopying.csv", "validation_E_summary.csv"))
    if (!all(file.exists(files))) return(e_missing_privacy)
    privacy <- read.csv(files[1L], check.names = FALSE)
    summary <- read.csv(files[2L], check.names = FALSE)
    privacy_metrics <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
      "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
      "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared", "profile_exact_match_share_syn",
      "profile_exact_match_share_holdout", "profile_nn_median_syn", "profile_nn_median_holdout", "n_profiles_compared",
      "panel_exact_match_share_syn", "panel_exact_match_share_holdout", "panel_nn_median_syn", "panel_nn_median_holdout",
      "n_panels_compared")
    summary_metrics <- c("n_labs_eligible", "n_categories", "share_numeric_rows_modelled", "share_series_primary_donor",
      "share_series_stitched", "share_blocks_global_pool", "share_series_value_donor_is_skeleton_donor",
      "share_labs_mixed_model", "proper_bootstrap", "share_labs_calibrated", "share_segments_pair_fallback")
    schema <- function(x, metrics) identical(names(x), c("metric", "value")) &&
      identical(as.character(x$metric), metrics) && is.numeric(x$value) && all(is.finite(x$value))
    if (!schema(privacy, privacy_metrics) || !schema(summary, summary_metrics)) return(e_missing_privacy)
    pv <- setNames(privacy$value, privacy$metric)
    sm <- setNames(summary$value, summary$metric)
    counts <- c("n_series_compared", "n_diff_series_compared", "n_profiles_compared", "n_panels_compared")
    if (!all(pv[counts] > 0)) return(e_missing_privacy)
    gates <- unlist(lapply(c("traj", "diff", "profile", "panel"), function(prefix) {
      c(pv[[paste0(prefix, "_exact_match_share_syn")]] <= pv[[paste0(prefix, "_exact_match_share_holdout")]],
        pv[[paste0(prefix, "_nn_median_syn")]] >= .9 * pv[[paste0(prefix, "_nn_median_holdout")]])
    }), use.names = FALSE)
    c(valid = TRUE, coverage = sm[["share_numeric_rows_modelled"]] > .9 &&
        sm[["share_series_value_donor_is_skeleton_donor"]] == 0,
      setNames(gates, e_gate_names))
  }, warning = function(w) invokeRestart("muffleWarning")), error = function(e) e_missing_privacy)
}
e_reps <- list.dirs(file.path(dirname(S), "reps"), recursive = FALSE, full.names = FALSE)
e_records <- lapply(e_reps, function(r) e_privacy(file.path(dirname(S), "gen", r, "E")))
e_complete <- length(e_reps) == expected && all(vapply(e_records, `[[`, logical(1), "valid"))
e_coverage_ok <- e_complete && all(vapply(e_records, `[[`, logical(1), "coverage"))
e_failures <- setNames(vapply(e_gate_names, function(gate) {
  sum(!vapply(e_records, `[[`, logical(1), gate))
}, numeric(1)), e_gate_names)
e_bar("E strict privacy gates hold in all replicates:", e_complete && all(e_failures == 0))
e_bar("E coverage + skeleton-donor exclusion gates hold in all replicates:", e_coverage_ok)
cat("E passes every original bar:", yn(all(e_checks)), "\n")
TRUE
}, warning = function(w) invokeRestart("muffleWarning")),
error = function(e) { cat("Checks complete: no\n"); FALSE })
}
if (!main()) quit(save = "no", status = 1L)
