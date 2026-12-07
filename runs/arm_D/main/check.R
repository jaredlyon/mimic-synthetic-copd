# Local yes/no gate; never print data-derived counts or values.
# Usage: Rscript check.R [output_directory], default: c beside this script.
args <- commandArgs(TRUE)
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
D <- if (length(args)) args[[1]] else file.path(self_dir, "c")
flag <- function(label, ok) cat(label, if (isTRUE(ok)) "yes" else "no", "\n")
main <- function() {
  files <- file.path(D, c("synthetic_D_patients.csv", "synthetic_D_labevents.csv",
    "validation_D_privacy_noncopying.csv", "validation_D_donor_nodes.csv", "validation_D_summary.csv"))
  flag("Files present:", all(file.exists(files)))
  if (!all(file.exists(files))) return(invisible(NULL))
  columns <- names(read.csv(files[2L], nrows = 0L, check.names = FALSE))
  a_columns <- c("synthetic_patient_id", "synthetic_labevent_id", "synthetic_lab_index", "gender_public",
    "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public", "n_encounters",
    "itemid", "category", "fluid", "priority", "flag", "valueuom", "valuenum", "ref_range_lower", "ref_range_upper")
  flag("Output columns match Arm A plus hours:", identical(columns, c(a_columns, "hours_since_series_start")))
  privacy <- read.csv(files[3L]); nodes <- read.csv(files[4L]); summary <- read.csv(files[5L])
  privacy_metrics <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
    "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
    "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared")
  summary_metrics <- c("n_labs_eligible", "n_categories", "share_numeric_rows_modelled",
    "share_series_primary_donor", "share_series_stitched", "share_blocks_global_pool")
  flag("Validation columns and metrics match:", identical(names(privacy), c("metric", "value")) &&
    identical(as.character(privacy$metric), privacy_metrics) && identical(names(summary), c("metric", "value")) &&
    identical(as.character(summary$metric), summary_metrics) && identical(names(nodes), c("category", "node", "n_donor_patients")))
  value <- function(x, key) { ix <- which(x$metric == key); if (length(ix) == 1L) x$value[ix] else NA_real_ }
  flag("Numeric rows modelled:", value(summary, "share_numeric_rows_modelled") > .9)
  flag("Series use the primary block donor:", value(summary, "share_series_primary_donor") > .5)
  flag("Trajectory noncopying (exact share <= holdout, NN median >= 0.9 x holdout):",
    value(privacy, "traj_exact_match_share_syn") <= value(privacy, "traj_exact_match_share_holdout") &&
    value(privacy, "traj_nn_median_syn") >= 0.9 * value(privacy, "traj_nn_median_holdout"))
  flag("Difference noncopying (exact share <= holdout, NN median >= 0.9 x holdout):",
    value(privacy, "diff_exact_match_share_syn") <= value(privacy, "diff_exact_match_share_holdout") &&
    value(privacy, "diff_nn_median_syn") >= 0.9 * value(privacy, "diff_nn_median_holdout"))
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { flag("Checks complete:", FALSE); quit(save = "no", status = 1L) })
