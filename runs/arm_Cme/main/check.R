# Local yes/no gate; never print data-derived counts or values.
# Usage: Rscript check.R [output_directory], default: c beside this script.
args <- commandArgs(TRUE)
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
D <- if (length(args)) args[[1]] else file.path(self_dir, "c")
flag <- function(label, ok) cat(label, if (isTRUE(ok)) "yes" else "no", "\n")
main <- function() {
  files <- file.path(D, c("fit_params_Cme.rds", "validation_Cme_tiers.csv", "validation_Cme_summary.csv", "validation_Cme_privacy_noncopying.csv"))
  flag("Files present:", all(file.exists(files)))
  if (!all(file.exists(files))) return(invisible(NULL))
  fit <- readRDS(files[1]); tiers <- read.csv(files[2], colClasses = "character")
  summary <- read.csv(files[3]); privacy <- read.csv(files[4])
  value <- function(x, key) { ix <- which(x$metric == key); if (length(ix) == 1L) x$value[ix] else NA_real_ }
  eligible <- fit$items$itemid[fit$items$eligible]
  flag("Every eligible lab has a tier:", all(eligible %in% tiers$itemid) && !anyDuplicated(tiers$itemid) && all(tiers$tier %in% c("ou2", "ou", "ri", "a")))
  flag("No failed random-intercept fits:", !any(tiers$reason == "ri_failed"))
  flag("OU tier present:", value(summary, "n_tier_ou") + value(summary, "n_tier_ou2") > 0)
  flag("Any lab in tier ou2:", any(tiers$tier == "ou2"))
  flag("Numeric rows modelled:", value(summary, "share_numeric_rows_modelled") > .9)
  flag("Share of eligible labs in tier ou above threshold:", length(eligible) > 0 && sum(tiers$itemid %in% eligible & tiers$tier %in% c("ou", "ou2")) / length(eligible) > .5)
  # Same-distribution draws tie with the real holdout on average, so allow sampling noise; copying shows as distances near 0.
  flag("Trajectory noncopying (exact share <= holdout, NN median >= 0.9 x holdout):",
    value(privacy, "traj_exact_match_share_syn") <= value(privacy, "traj_exact_match_share_holdout") &&
    value(privacy, "traj_nn_median_syn") >= 0.9 * value(privacy, "traj_nn_median_holdout"))
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
         error = function(e) { flag("Checks complete:", FALSE); quit(save = "no", status = 1L) })
