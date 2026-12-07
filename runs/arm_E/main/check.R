# Yes/no contract and noncopying gates; never print data-derived counts or values.
# Usage: Rscript check.R [output_directory], default: e beside this script.
args <- commandArgs(TRUE)
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
D <- if (length(args)) args[[1]] else file.path(self_dir, "e")
flag <- function(label, ok) cat(label, if (isTRUE(ok)) "yes" else "no", "\n")
main <- function() {
  files <- file.path(D, c("synthetic_E_patients.csv", "synthetic_E_labevents.csv",
    "validation_E_privacy_noncopying.csv", "validation_E_summary.csv"))
  present <- all(file.exists(files))
  flag("Files present:", present)
  if (!present) quit(save = "no", status = 1L)
  patient_columns <- c("synthetic_patient_id", "gender_public", "age_group_k5", "race_group_k5",
    "insurance_group", "copd_public", "deceased_public", "n_encounters", "n_labs")
  lab_columns <- c("synthetic_patient_id", "synthetic_labevent_id", "synthetic_lab_index", "gender_public",
    "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public", "n_encounters",
    "itemid", "category", "fluid", "priority", "flag", "valueuom", "valuenum", "ref_range_lower",
    "ref_range_upper", "hours_since_series_start")
  patient_header <- names(read.csv(files[1L], nrows = 0L, check.names = FALSE))
  lab_header <- names(read.csv(files[2L], nrows = 0L, check.names = FALSE))
  privacy <- read.csv(files[3L], check.names = FALSE)
  summary <- read.csv(files[4L], check.names = FALSE)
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
  privacy_schema <- schema(privacy, privacy_metrics)
  summary_schema <- schema(summary, summary_metrics)
  value <- function(x, key) { ix <- which(x$metric == key); if (length(ix) == 1L) x$value[ix] else NA_real_ }
  ids_ok <- FALSE
  if (identical(patient_header, patient_columns)) {
    patients <- read.csv(files[1L], colClasses = c("character", rep("NULL", length(patient_columns) - 1L)), check.names = FALSE)
    ids_ok <- nrow(patients) > 0L && identical(patients$synthetic_patient_id, sprintf("E_%06d", seq_len(nrow(patients))))
  }
  counts <- c("n_series_compared", "n_diff_series_compared", "n_profiles_compared", "n_panels_compared")
  checks <- c("Patient columns match contract:" = identical(patient_header, patient_columns),
    "Lab columns match contract:" = identical(lab_header, lab_columns),
    "Privacy columns and metrics match contract:" = privacy_schema,
    "Summary columns and metrics match contract:" = summary_schema,
    "Synthetic patient identifiers valid:" = ids_ok,
    "Privacy comparison counts positive:" = privacy_schema && all(vapply(counts, function(key) value(privacy, key) > 0, logical(1))),
    "Numeric rows modelled:" = summary_schema && value(summary, "share_numeric_rows_modelled") > .9,
    "Value donors exclude skeleton donors:" = summary_schema && value(summary, "share_series_value_donor_is_skeleton_donor") == 0)
  for (prefix in c("traj", "diff", "profile", "panel")) {
    checks[paste0(prefix, " noncopying (exact share <= holdout, NN median >= holdout tolerance):")] <- privacy_schema &&
      value(privacy, paste0(prefix, "_exact_match_share_syn")) <= value(privacy, paste0(prefix, "_exact_match_share_holdout")) &&
      value(privacy, paste0(prefix, "_nn_median_syn")) >= .9 * value(privacy, paste0(prefix, "_nn_median_holdout"))
  }
  for (label in names(checks)) flag(label, checks[[label]])
  if (!all(checks)) quit(save = "no", status = 1L)
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { flag("Checks complete:", FALSE); quit(save = "no", status = 1L) })
