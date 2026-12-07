suppressPackageStartupMessages({library(dplyr); library(readr)})
source("/srv/project/R Scripts/arm_C_shared.R")
SEED <- as.numeric(Sys.getenv("SEED", "20260507"))
MIN_PATIENTS <- as.numeric(Sys.getenv("MIN_PATIENTS", "11"))
COEF_CALIBRATE <- Sys.getenv("COEF_CALIBRATE", "1") == "1"
CALIBRATE_ITER <- as.integer(Sys.getenv("CALIBRATE_ITER", "2"))

privacy_names <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
  "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
  "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared", "profile_exact_match_share_syn",
  "profile_exact_match_share_holdout", "profile_nn_median_syn", "profile_nn_median_holdout", "n_profiles_compared",
  "panel_exact_match_share_syn", "panel_exact_match_share_holdout", "panel_nn_median_syn", "panel_nn_median_holdout", "n_panels_compared")

reporting_decimals <- function(v) {
  for (k in 0:4) {
    scaled <- v * 10^k
    if (all(is.finite(scaled) & abs(scaled - round(scaled)) < 1e-6)) return(k)
  }
  NA_integer_
}

calibrate_to_E <- function(syn, e_value, rows) {
  value <- syn$valuenum
  set.seed(SEED)  # the rounding offsets depend on the replicate seed only
  for (ix in split(rows, syn$itemid[rows])) {
    d <- data.frame(pid = syn$synthetic_patient_id[ix],
      yrs = as.numeric(syn$hours_since_series_start[ix]) / 8766,
      copd_public = yes_no(syn$copd_public[ix]),
      age_group_k5 = clean_chr(syn$age_group_k5[ix]),
      gender_public = clean_chr(syn$gender_public[ix]))
    s <- sd(e_value[ix])
    if (n_distinct(d$pid) < MIN_PATIENTS || !is.finite(s) || s == 0) next
    mu <- mean(e_value[ix])
    zE <- (e_value[ix] - mu) / s
    zF <- (value[ix] - mu) / s
    covariates <- c("copd_public", "age_group_k5", "gender_public")
    levels <- lapply(setNames(covariates, covariates), function(v) sort(unique(d[[v]])))
    varying <- covariates[lengths(levels) > 1L]
    for (v in varying) d[[v]] <- factor(d[[v]], levels = levels[[v]])
    fixed <- paste(c(if ("copd_public" %in% varying) "copd_public * yrs" else "yrs",
      setdiff(varying, "copd_public")), collapse = " + ")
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
      if (max(abs(shift)) < 1e-6) break  # already matches E (E's own values stop here)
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

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  counts <- c(prep = 3L, rep = 6L, adopt = 4L)
  ok <- length(args) && args[1L] %in% names(counts) && all(nzchar(args)) &&
    (length(args) == counts[[args[1L]]] || (args[1L] == "adopt" && length(args) == 5L))
  if (!ok) {
    message("Usage: arm_F_finish.R prep <P_DIR> <privacy_ref.rds> | rep <ARM> <E_GEN_DIR> <values.csv> <OUT_DIR> <privacy_ref.rds> | adopt <U> <REP> <ARM> [FROM=E]")
    stop("Invalid arguments")
  }
  mode <- args[1L]
  if (mode == "prep") {
    message("Preparing privacy reference")
    P <- args[2L]
    pt <- read_csv(file.path(P, "02_patient_summary_baseline.csv"), col_types = cols(.default = col_character()), progress = FALSE,
      col_select = c(public_patient_id, gender_public, age_group_k5, race_group_k5,
        insurance_public_coarse, copd_public, deceased_public, n_encounters, n_labs)) %>%
      rename(insurance_group = insurance_public_coarse) %>% distinct(public_patient_id, .keep_all = TRUE)
    categorical <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
    counts <- c("n_encounters", "n_labs")
    for (v in categorical) pt[[v]] <- if (v %in% c("copd_public", "deceased_public")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
    for (v in counts) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
    if (nrow(pt) < 2L || anyNA(pt$public_patient_id) || any(!nzchar(trimws(pt$public_patient_id))) ||
        any(!is.finite(as.matrix(pt[counts])))) stop("Invalid patient summary")
    all_ev <- read_csv(file.path(P, "03_internal_analytic_dataset.csv"), col_types = cols(.default = col_character()), progress = FALSE,
      col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum)) %>%
      mutate(itemid = as.character(itemid), valuenum = as.numeric(valuenum),
        t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600) %>%
      filter(public_patient_id %in% pt$public_patient_id)
    num_ev <- all_ev %>% filter(is.finite(valuenum), is.finite(t))
    ded_ev <- num_ev %>% distinct(public_patient_id, itemid, charttime_parsed, valuenum, .keep_all = TRUE) %>%
      arrange(public_patient_id, itemid, t, labevent_id) %>% group_by(public_patient_id, itemid) %>%
      mutate(hours = t - min(t)) %>% ungroup()
    items <- num_ev %>% group_by(itemid) %>% summarise(mu = mean(valuenum), sd = sd(valuenum),
      n_patients = n_distinct(public_patient_id), .groups = "drop") %>%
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
      transmute(pid = as.character(public_patient_id), itemid, ord = t, value = valuenum)
    items <- items[eligible, c("itemid", "transform", "lambda", "tmu", "tsd")]
    saveRDS(list(items = items, real_traj = trajectories(real_rows, items),
      real_diff = diff_trajectories(real_rows, items), patients = unique(as.character(ded_ev$public_patient_id))), args[3L])
    message(basename(args[3L]))
  } else if (mode == "rep") {
    ARM <- args[2L]; E <- args[3L]; OUT <- args[5L]
    if (grepl("_", ARM)) stop("Invalid arm label")
    message("Finishing arm ", ARM)
    syn <- read_csv(file.path(E, "synthetic_E_labevents.csv"), col_types = cols(.default = col_character()), progress = FALSE)
    v <- data.table::fread(args[4L], na.strings = "NA")$valuenum
    if (length(v) != nrow(syn)) stop("Wrong value count")
    rows <- which(!is.na(v))
    original <- as.numeric(syn$valuenum)
    if (any(!is.finite(original[rows])) || any(!is.finite(v[rows]))) stop("Nonfinite replacement")
    ref <- readRDS(args[6L])
    syn$valuenum <- original
    syn$valuenum[rows] <- v[rows]
    if (COEF_CALIBRATE) {
      message("Calibrating coefficients to Arm E")
      syn$valuenum <- calibrate_to_E(syn, original, rows)
    }
    syn$flag <- recompute_flags(syn, syn$flag, rows)
    dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
    labfile <- paste0("synthetic_", ARM, "_labevents.csv")
    patientfile <- paste0("synthetic_", ARM, "_patients.csv")
    write_csv(syn, file.path(OUT, labfile))
    if (!file.copy(file.path(E, "synthetic_E_patients.csv"), file.path(OUT, patientfile), overwrite = TRUE)) stop("Patient copy failed")
    synthetic_rows <- syn %>% filter(itemid %in% ref$items$itemid, is.finite(valuenum)) %>%
      transmute(pid = synthetic_patient_id, itemid, ord = as.integer(synthetic_lab_index), value = valuenum)
    traj <- privacy_metrics(ref$real_traj, trajectories(synthetic_rows, ref$items), ref$patients, SEED)
    diffs <- privacy_metrics(ref$real_diff, diff_trajectories(synthetic_rows, ref$items), ref$patients, SEED)
    e <- read_csv(file.path(E, "validation_E_privacy_noncopying.csv"), show_col_types = FALSE, progress = FALSE)
    if (!identical(e$metric, privacy_names)) stop("Wrong privacy schema")
    privacyfile <- paste0("validation_", ARM, "_privacy_noncopying.csv")
    summaryfile <- paste0("validation_", ARM, "_summary.csv")
    write_csv(tibble(metric = privacy_names, value = c(unname(traj), unname(diffs), e$value[11:20])), file.path(OUT, privacyfile))
    denom <- sum(is.finite(original) & syn$itemid %in% ref$items$itemid)
    write_csv(tibble(metric = c("n_labs_modelled", "share_numeric_rows_modelled"),
      value = c(n_distinct(syn$itemid[rows]), if (denom) length(rows) / denom else NA_real_)), file.path(OUT, summaryfile))
    message(labfile); message(patientfile); message(privacyfile); message(summaryfile)
  } else {
    message("Adopting patient scores")
    D <- file.path(args[2L], "reps", args[3L]); ARM <- args[4L]
    FROM <- if (length(args) == 5L) args[5L] else "E"  # the arm whose patients file this arm reuses
    if (ARM == FROM || grepl("_", ARM) || grepl("_", FROM)) stop("Invalid arm label")
    target <- file.path(D, paste0(ARM, "_patient_coefs.csv"))
    if (!file.copy(file.path(D, paste0(FROM, "_patient_coefs.csv")), target, overwrite = TRUE)) stop("Patient score copy failed")
    message(basename(target))
    for (suffix in c("_pmse.csv", "_pmse_perm.csv")) {
      e <- read_csv(file.path(D, paste0(FROM, suffix)), col_types = cols(.default = col_character()), progress = FALSE)
      target <- file.path(D, paste0(ARM, suffix))
      f <- read_csv(target, col_types = cols(.default = col_character()), progress = FALSE)
      write_csv(bind_rows(filter(e, level == "patient"), filter(f, level != "patient")), target)
      message(basename(target))
    }
  }
  message("Arm F finish complete: yes")
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { message("Arm F finish complete: no"); quit(save = "no", status = 1L) })
