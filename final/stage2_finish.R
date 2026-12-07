# STAGE 2 finish (Arm F in the project history): splice the learned values into the stage-1 lab file.
# Modes:
#   ref   <prepared_dir> <noncopy_ref.rds>                      real-trajectory reference for the non-copying checks
#   rep   <stage1_dir> <values.csv> <out_dir> <noncopy_ref.rds>  splice, calibrate, flags, non-copying metrics
#   adopt <U> <rep> <arm>                                       copy stage 1's patient scores (same patients file)
# rep calibrates each lab's slope-model coefficients onto stage 1's: stage 1 already matches the real data there,
# and the learned values carry the shape. The stage-1 patients file is copied unchanged.
# rep realigns residual patient levels across labs before calibration.
# SEED (rep) seeds the rounding offsets and the non-copying reference halves.
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({library(dplyr); library(readr)})
source(file.path(self_dir, "common.R"))
MIN_PATIENTS <- 11
CALIBRATE_ITER <- 8  # validated setting

NONCOPYING_METRICS <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
  "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
  "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared", "profile_exact_match_share_syn",
  "profile_exact_match_share_holdout", "profile_nn_median_syn", "profile_nn_median_holdout", "n_profiles_compared",
  "panel_exact_match_share_syn", "panel_exact_match_share_holdout", "panel_nn_median_syn", "panel_nn_median_holdout",
  "n_panels_compared")

reporting_decimals <- function(v) {
  for (k in 0:4) {
    scaled <- v * 10^k
    if (all(is.finite(scaled) & abs(scaled - round(scaled)) < 1e-6)) return(k)
  }
  NA_integer_
}

# Shift each lab's values by X (beta_stage1 - beta_stage2) until the slope-model coefficients match stage 1's.
calibrate_to_stage1 <- function(syn, e_value, rows, SEED) {
  value <- syn$valuenum
  set.seed(SEED)  # the rounding offsets depend on the replicate seed only
  for (ix in split(rows, syn$itemid[rows])) {
    d <- data.frame(pid = syn$synthetic_patient_id[ix],
      yrs = as.numeric(syn$hours_since_series_start[ix]) / 8766,
      copd = yes_no(syn$copd[ix]),
      age_band = clean_chr(syn$age_band[ix]),
      gender = clean_chr(syn$gender[ix]))
    s <- sd(e_value[ix])
    if (n_distinct(d$pid) < MIN_PATIENTS || !is.finite(s) || s == 0) next
    mu <- mean(e_value[ix])
    zE <- (e_value[ix] - mu) / s
    zF <- (value[ix] - mu) / s
    covariates <- c("copd", "age_band", "gender")
    levels <- lapply(setNames(covariates, covariates), function(v) sort(unique(d[[v]])))
    varying <- covariates[lengths(levels) > 1L]
    for (v in varying) d[[v]] <- factor(d[[v]], levels = levels[[v]])
    fixed <- paste(c(if ("copd" %in% varying) "copd * yrs" else "yrs",
      setdiff(varying, "copd")), collapse = " + ")
    X <- model.matrix(as.formula(paste("~", fixed)), d)
    coefs <- function(z) {
      d$z <- z
      fit <- suppressMessages(tryCatch(lme4::lmer(as.formula(paste("z ~", fixed, "+ (1 | pid)")),
        data = d, control = lme4::lmerControl(calc.derivs = FALSE)), error = function(e) NULL))
      if (is.null(fit)) {
        fit <- tryCatch(lm(as.formula(paste("z ~", fixed)), data = d), error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        beta <- coef(fit)
      } else beta <- lme4::fixef(fit)
      result <- setNames(numeric(ncol(X)), colnames(X))
      common <- intersect(names(result), names(beta))
      result[common] <- beta[common]
      result[!is.finite(result)] <- 0
      result
    }
    bE <- coefs(zE)
    if (is.null(bE)) next
    dec <- reporting_decimals(value[ix])
    lo <- min(value[ix]); hi <- max(value[ix])
    # Rounding stalls corrections under half a step, so keep the unrounded running correction (cont) and round it
    # through a fixed per-row offset: a sub-step correction then moves a matching share of rows by one step.
    step <- if (is.na(dec)) 0 else 10^-dec
    du <- if (is.na(dec)) 0 else runif(length(ix), -.49, .49) * step
    cont <- zF
    ran <- FALSE
    for (iteration in seq_len(CALIBRATE_ITER)) {
      bF <- coefs(zF)
      if (is.null(bF)) break
      shift <- drop(X %*% (bE - bF))
      if (max(abs(shift)) < 1e-6) break  # already matches stage 1 (stage 1's own values stop here)
      cont <- pmin(pmax(cont + shift, (lo - mu - step / 2) / s), (hi - mu + step / 2) / s)
      raw <- mu + s * cont + du
      if (!is.na(dec)) raw <- round(raw, dec)
      raw <- clamp(raw, lo, hi)
      zF <- (raw - mu) / s
      ran <- TRUE
    }
    if (ran && all(is.finite(raw))) value[ix] <- raw
  }
  value
}

mode_ref <- function(prepared, out_rds) {
  message("Preparing non-copying reference")
  pt <- read_csv(file.path(prepared, "patients.csv"), col_types = cols(.default = col_character()), progress = FALSE,
    col_select = c(patient_id, gender, age_band, race_group, insurance_group, copd, deceased, n_encounters, n_labs)) %>%
    distinct(patient_id, .keep_all = TRUE)
  categorical <- c("gender", "age_band", "race_group", "insurance_group", "copd", "deceased")
  counts <- c("n_encounters", "n_labs")
  for (v in categorical) pt[[v]] <- if (v %in% c("copd", "deceased")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
  for (v in counts) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
  if (nrow(pt) < 2L || anyNA(pt$patient_id) || any(!nzchar(trimws(pt$patient_id))) ||
      any(!is.finite(as.matrix(pt[counts])))) stop("Invalid patient summary")
  all_ev <- read_csv(file.path(prepared, "events.csv"), col_types = cols(.default = col_character()), progress = FALSE,
    col_select = c(patient_id, event_id, itemid, charttime, valuenum)) %>%
    mutate(itemid = as.character(itemid), valuenum = as.numeric(valuenum),
      t = as.numeric(as.POSIXct(charttime, tz = "UTC")) / 3600) %>%
    filter(patient_id %in% pt$patient_id)
  num_ev <- all_ev %>% filter(is.finite(valuenum), is.finite(t))
  ded_ev <- num_ev %>% distinct(patient_id, itemid, charttime, valuenum, .keep_all = TRUE) %>%
    arrange(patient_id, itemid, t, event_id) %>% group_by(patient_id, itemid) %>%
    mutate(hours = t - min(t)) %>% ungroup()
  items <- num_ev %>% group_by(itemid) %>% summarise(mu = mean(valuenum), sd = sd(valuenum),
    n_patients = n_distinct(patient_id), .groups = "drop") %>%
    mutate(eligible = n_patients >= MIN_PATIENTS & is.finite(sd) & sd > 0)
  eligible <- which(items$eligible)
  if (!length(eligible)) stop("No numeric labs")
  ded_by_lab <- split(seq_len(nrow(ded_ev)), ded_ev$itemid)
  marginals <- lapply(items$itemid[eligible], function(id) lab_marginal(ded_ev$valuenum[ded_by_lab[[id]]]))
  for (name in c("transform", "lambda", "tmu", "tsd")) {
    items[[name]] <- if (name == "transform") rep(NA_character_, nrow(items)) else rep(NA_real_, nrow(items))
    items[[name]][eligible] <- vapply(marginals, function(m) m[[name]], marginals[[1L]][[name]])
  }
  real_rows <- ded_ev %>% filter(itemid %in% items$itemid[eligible]) %>%
    transmute(pid = as.character(patient_id), itemid, ord = t, value = valuenum)
  cl_rows <- which(ded_ev$itemid %in% items$itemid[eligible])
  cell <- paste(pt$copd, pt$age_band, pt$gender)[match(ded_ev$patient_id[cl_rows], pt$patient_id)]
  crosslab <- crosslab_target(ded_ev$patient_id[cl_rows], ded_ev$itemid[cl_rows], ded_ev$valuenum[cl_rows], cell)
  items <- items[eligible, c("itemid", "transform", "lambda", "tmu", "tsd")]
  saveRDS(list(items = items, real_traj = trajectories(real_rows, items),
    real_diff = diff_trajectories(real_rows, items), patients = unique(as.character(ded_ev$patient_id)),
    crosslab = crosslab), out_rds)
  message(basename(out_rds))
}

mode_rep <- function(stage1_dir, values_csv, out_dir, ref_rds, SEED) {
  message("Finishing stage 2")
  syn <- read_csv(file.path(stage1_dir, "synthetic_labevents.csv"), col_types = cols(.default = col_character()), progress = FALSE)
  v <- data.table::fread(values_csv, na.strings = "NA")$valuenum
  if (length(v) != nrow(syn)) stop("Wrong value count")
  rows <- which(!is.na(v))
  original <- as.numeric(syn$valuenum)
  if (any(!is.finite(original[rows])) || any(!is.finite(v[rows]))) stop("Nonfinite replacement")
  ref <- readRDS(ref_rds)
  syn$valuenum <- original
  syn$valuenum[rows] <- v[rows]
  if (is.null(ref$crosslab)) stop("Reference lacks crosslab target: rerun stage2_finish.R ref")
  set.seed(SEED)
  cell <- paste(yes_no(syn$copd), clean_chr(syn$age_band), clean_chr(syn$gender))
  # Keep each lab's reporting precision: calibration reads its rounding step from these values.
  dec <- vapply(split(v[rows], syn$itemid[rows]), reporting_decimals, integer(1))[syn$itemid[rows]]
  aligned <- crosslab_align(syn$synthetic_patient_id[rows], syn$itemid[rows], syn$valuenum[rows], cell[rows], ref$crosslab)
  syn$valuenum[rows] <- ifelse(is.na(dec), aligned, round(aligned, ifelse(is.na(dec), 0L, dec)))
  message("Calibrating coefficients to stage 1")
  syn$valuenum <- calibrate_to_stage1(syn, original, rows, SEED)
  syn$flag <- recompute_flags(syn, syn$flag, rows)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(syn, file.path(out_dir, "synthetic_labevents.csv"))
  if (!file.copy(file.path(stage1_dir, "synthetic_patients.csv"), file.path(out_dir, "synthetic_patients.csv"), overwrite = TRUE)) stop("Patient copy failed")
  synthetic_rows <- syn %>% filter(itemid %in% ref$items$itemid, is.finite(valuenum)) %>%
    transmute(pid = synthetic_patient_id, itemid, ord = as.integer(synthetic_lab_index), value = valuenum)
  traj <- privacy_metrics(ref$real_traj, trajectories(synthetic_rows, ref$items), ref$patients, SEED)
  diffs <- privacy_metrics(ref$real_diff, diff_trajectories(synthetic_rows, ref$items), ref$patients, SEED)
  # Profile and panel metrics depend only on the patients file and schedule, which are stage 1's.
  e <- read_csv(file.path(stage1_dir, "noncopying.csv"), show_col_types = FALSE, progress = FALSE)
  if (!identical(e$metric, NONCOPYING_METRICS)) stop("Wrong privacy schema")
  write_csv(tibble(metric = NONCOPYING_METRICS, value = c(unname(traj), unname(diffs), e$value[11:20])), file.path(out_dir, "noncopying.csv"))
  denom <- sum(is.finite(original) & syn$itemid %in% ref$items$itemid)
  write_csv(tibble(metric = c("n_labs_modelled", "share_numeric_rows_modelled"),
    value = c(n_distinct(syn$itemid[rows]), if (denom) length(rows) / denom else NA_real_)), file.path(out_dir, "generation_summary.csv"))
  message("synthetic_labevents.csv"); message("synthetic_patients.csv"); message("noncopying.csv"); message("generation_summary.csv")
}

mode_adopt <- function(U, rep, arm) {
  message("Adopting patient scores")
  D <- file.path(U, "reps", rep)
  if (arm == "stage1" || grepl("_", arm)) stop("Invalid arm label")
  target <- file.path(D, paste0(arm, "_patient_coefs.csv"))
  if (!file.copy(file.path(D, "stage1_patient_coefs.csv"), target, overwrite = TRUE)) stop("Patient score copy failed")
  message(basename(target))
  for (suffix in c("_pmse.csv", "_pmse_perm.csv")) {
    e <- read_csv(file.path(D, paste0("stage1", suffix)), col_types = cols(.default = col_character()), progress = FALSE)
    target <- file.path(D, paste0(arm, suffix))
    f <- read_csv(target, col_types = cols(.default = col_character()), progress = FALSE)
    write_csv(bind_rows(filter(e, level == "patient"), filter(f, level != "patient")), target)
    message(basename(target))
  }
}

main <- function(args) {
  counts <- c(ref = 3L, rep = 5L, adopt = 4L)
  if (!length(args) || !args[1L] %in% names(counts) || length(args) != counts[[args[1L]]] || !all(nzchar(args)))
    stop("Usage: stage2_finish.R ref <prepared_dir> <ref.rds> | rep <stage1_dir> <values.csv> <out_dir> <ref.rds> | adopt <U> <rep> <arm>")
  if (args[1L] == "ref") mode_ref(args[2L], args[3L])
  else if (args[1L] == "rep") {
    seed <- suppressWarnings(as.numeric(Sys.getenv("SEED", "")))
    if (!is.finite(seed)) stop("SEED is required")
    mode_rep(args[2L], args[3L], args[4L], args[5L], seed)
  } else mode_adopt(args[2L], args[3L], args[4L])
  message("stage2 finish complete: yes")
}

if (sys.nframe() == 0L) {
  tryCatch(withCallingHandlers(main(commandArgs(trailingOnly = TRUE)), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { message("stage2 finish complete: no"); quit(save = "no", status = 1L) })
}
