# Yes/no contract gate; never print data-derived counts, levels or values.
# Usage: Rscript check.R [output_directory] [02_patient_summary_baseline.csv]
# Defaults: c beside this script, PATIENT_FILE or the baseline source summary.
# N_SYN uses the generator default (ten times source patients) when unset.
args <- commandArgs(TRUE)
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
D <- if (length(args) >= 1L) args[[1]] else file.path(self_dir, "c")
P <- if (length(args) >= 2L) args[[2]] else Sys.getenv("PATIENT_FILE", "/srv/project/runs/inputs/deid/02_patient_summary_baseline.csv")
flag <- function(label, ok) cat(label, if (isTRUE(ok)) "yes" else "no", "\n")
clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t"), "Yes", ifelse(x %in% c("no", "n", "0", "false", "f"), "No", "Unknown")) }
main <- function() {
  files <- file.path(D, c("synthetic_Ccop_patients.csv", "validation_Ccop_privacy_noncopying.csv"))
  present <- all(file.exists(c(files, P)))
  flag("Files present:", present)
  if (!present) quit(save = "no", status = 1L)
  source <- read.csv(P, colClasses = "character", check.names = FALSE)
  synthetic <- read.csv(files[1], colClasses = "character", check.names = FALSE)
  privacy <- read.csv(files[2], check.names = FALSE)
  categorical <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
  counts <- c("n_encounters", "n_labs")
  expected <- c("synthetic_patient_id", categorical, counts)
  columns_ok <- identical(names(synthetic), expected)
  source_ok <- all(c(setdiff(categorical, "insurance_group"), "insurance_public_coarse", counts) %in% names(source))
  n_syn <- suppressWarnings(as.numeric(Sys.getenv("N_SYN", as.character(10 * nrow(source)))))
  rows_ok <- length(n_syn) == 1L && is.finite(n_syn) && n_syn > 0 && n_syn == round(n_syn) && nrow(synthetic) == n_syn
  levels_ok <- columns_ok && source_ok && all(vapply(categorical, function(v) {
    src <- source[[if (v == "insurance_group") "insurance_public_coarse" else v]]
    src <- if (v %in% c("copd_public", "deceased_public")) yes_no(src) else clean_chr(src)
    all(!is.na(synthetic[[v]]) & synthetic[[v]] %in% src)
  }, logical(1)))
  counts_ok <- columns_ok && all(vapply(counts, function(v) {
    x <- suppressWarnings(as.numeric(synthetic[[v]]))
    all(is.finite(x) & x >= 0 & x == round(x))
  }, logical(1)))
  ids_ok <- columns_ok && identical(synthetic$synthetic_patient_id, sprintf("Ccop_%06d", seq_len(nrow(synthetic))))
  metrics <- c("profile_exact_match_share_syn", "profile_exact_match_share_holdout", "nn_median_syn", "nn_median_holdout", "n_compared")
  privacy_schema <- identical(names(privacy), c("metric", "value")) && identical(as.character(privacy$metric), metrics) && is.numeric(privacy$value) && all(is.finite(privacy$value))
  privacy_ok <- FALSE
  if (privacy_schema) {
    value <- setNames(privacy$value, privacy$metric)
    privacy_ok <- all(value[metrics[1:2]] >= 0 & value[metrics[1:2]] <= 1) &&
      all(value[metrics[3:4]] >= 0) && value[["n_compared"]] == min(2000, nrow(synthetic), floor(nrow(source) / 2)) &&
      value[["n_compared"]] > 0 && value[["profile_exact_match_share_syn"]] <= value[["profile_exact_match_share_holdout"]] &&
      value[["nn_median_syn"]] >= 0.9 * value[["nn_median_holdout"]]
  }
  checks <- c("Output columns match contract:" = columns_ok, "Row count equals N_SYN:" = rows_ok,
              "Synthetic patient identifiers valid:" = ids_ok, "Categorical levels are source levels:" = levels_ok,
              "Counts are nonnegative integers:" = counts_ok, "Privacy metric columns and names match contract:" = privacy_schema,
              "Profile noncopying (exact share <= holdout, NN median >= holdout tolerance):" = privacy_ok)
  for (label in names(checks)) flag(label, checks[[label]])
  if (!all(checks)) quit(save = "no", status = 1L)
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
         error = function(e) { flag("Checks complete:", FALSE); quit(save = "no", status = 1L) })
