################################################################################
# UTILITY MEASURES: how well does a synthetic cohort preserve the analyses?
#
# Implements Research/utility_measures.pdf ("Assessing How Well a Synthetic Cohort
# Preserves an Analysis", Behseta) for Arms A, Ah, B, C0, Cme, D, E, Cb and Ccop:
#
#   Specific measures, per fitted model, per coefficient k:
#     1. interval overlap J_k and IO = mean_k J_k (Karr et al. 2006); the probability
#        version I_k as a supplement
#     2. standardized difference d_k = |b_syn - b_src| / SE(b_src), summarized as max_k,
#        calibrated by replication (M synthetic datasets) and by the closed-form
#        half-normal band; two-sided (too close to the source is a privacy finding)
#     3. sign-and-significance agreement
#   General measure:
#     4. propensity-score pMSE (Snoke et al. 2018): pMSE ratio and standardized pMSE,
#        for a logistic and a CART propensity model
#        plus logistic_xperm (patient/lab) and cart_xperm (lab), calibrated by
#        per-replicate patient-level permutations; original iid-null rows retained.
#
# Analyses scored:
#   patient  COPD logistic regression, same specification as Arms A and B.
#            C0, Cme, D and Cb reuse Arm A's patients; score A, Ah, B, Ccop and E only.
#   lab      for the TOP_K most common lab types, a linear mixed model
#              z ~ copd_public + age_group_k5 + gender_public + (1 | patient)
#            with z = lab value standardized by that lab type's source mean and SD.
#            Within-patient dependence changes the coefficient SEs and the patient
#            variance, which is what separates Arms A/B (independent lab draws) from C.
#   slope    COPD x elapsed years mixed model for each TOP_K lab.
#   serial   consecutive-pair ACF in elapsed-hour bins, with source-weighted error.
#   trajectory patient-level lab features, logistic five-fold CV pMSE and a
#            per-replicate permutation null (N_PERM, also used by CART).
#
# New files: source/{serial_acf,slope_coefs}.csv, <ARM>_{serial_acf,slope_coefs}.csv,
# trajectory rows in <ARM>_pmse.csv, and summary/serial_acf_summary.csv.
# Source cache includes per-item gap models; labs retain elapsed hours.
# Honest synthetic intervals combine M replicates with the simple-synthesis rule
# (Raab, Nowok & Dibben 2016): qbar = mean_m b_m, T = ubar * (r + 1/M), where ubar is the
# mean within-replicate variance and r = n_synthetic / n_source (here ~10).
#
# Modes:
#   Rscript utility_measures.R source  <P_DIR> <OUT_DIR>
#   Rscript utility_measures.R arm     <OUT_DIR> <ARM> <REP> <synthetic_patients.csv> <synthetic_labevents.csv|->
# A "-" lab argument skips all lab, slope, serial and trajectory analyses.
#   Rscript utility_measures.R summary <OUT_DIR>
# Console output names stages and files only; no data-derived values are printed.
################################################################################

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
source(file.path(self_dir, "arm_C_shared.R"))

TOP_K  <- as.integer(Sys.getenv("TOP_K", "10"))            # lab types in the lab-level analysis
LAB_PMSE_N <- as.integer(Sys.getenv("LAB_PMSE_N", "50000")) # rows per group in the lab-level pMSE stack
N_PERM <- as.integer(Sys.getenv("N_PERM", "5"))             # CART and trajectory permutations per replicate
CART_CP <- as.numeric(Sys.getenv("CART_CP", "1e-4"))       # propensity tree complexity; at 1e-3 noise rarely splits, leaving no null
MIN_PATIENTS <- 11L                                          # small-cell rule, as everywhere else
Z_CLAMP <- 10                                                # pMSE only: keeps >10 SD outliers from steering the logistic fit
SEED <- as.integer(Sys.getenv("SEED", "20261022"))
# Coefficients this unstable in the source (quasi-separation with 44 COPD cases) carry no information
# about recovery; they are kept in the per-coefficient table but left out of the summaries.
UNSTABLE_SE <- 10

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else ""

clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t", "positive"), "Yes",
                                                          ifelse(x %in% c("no", "n", "0", "false", "f", "negative"), "No", "Unknown")) }
COVS <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
LAB_COVS <- c("copd_public", "age_group_k5", "gender_public")

as_factors <- function(df, lv, vars) { for (v in vars) df[[v]] <- factor(clean_chr(df[[v]]), levels = lv[[v]]); df }

# ---- analyses ------------------------------------------------------------------

# Same specification as fit_copd_regression() in Arms A and B.
fit_patient <- function(pt, lv) {
  d <- as_factors(pt, lv, COVS) %>% mutate(copd_binary = as.integer(copd_public == "Yes"))
  m <- suppressMessages(suppressWarnings(glm(
    copd_binary ~ gender_public + age_group_k5 + race_group_k5 + insurance_group + n_encounters + n_labs,
    data = d, family = binomial())))
  s <- summary(m)$coefficients
  tibble(analysis = "patient_copd_logistic", term = rownames(s), estimate = s[, 1], std_error = s[, 2],
         p_value = s[, 4], n = nrow(d))
}

fit_labs <- function(labs, items, lv) {
  res <- lapply(items$itemid, function(it) {
    d <- as_factors(labs[labs$itemid == it, ], lv, LAB_COVS) %>% filter(if_all(all_of(LAB_COVS), ~ !is.na(.x)))
    if (n_distinct(d$pid) < MIN_PATIENTS) return(NULL)
    m <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(
      z ~ copd_public + age_group_k5 + gender_public + (1 | pid), data = d,
      control = lme4::lmerControl(calc.derivs = FALSE)))), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    b <- lme4::fixef(m); se <- sqrt(diag(as.matrix(vcov(m))))
    vc <- as.data.frame(lme4::VarCorr(m))
    sp <- vc$vcov[vc$grp == "pid"]; sr <- vc$vcov[vc$grp == "Residual"]
    list(coefs = tibble(analysis = paste0("lab_mixed_", it), term = names(b), estimate = unname(b), std_error = unname(se),
                        p_value = 2 * pnorm(-abs(unname(b) / unname(se))), n = n_distinct(d$pid)),
         varcomp = tibble(itemid = it, var_patient = sp, var_residual = sr, icc = sp / (sp + sr), n_patients = n_distinct(d$pid)))
  })
  res <- Filter(Negate(is.null), res)
  list(coefs = bind_rows(coef_rows(), bind_rows(lapply(res, `[[`, "coefs"))),
       varcomp = bind_rows(tibble(itemid = character(), var_patient = double(), var_residual = double(),
                                 icc = double(), n_patients = integer()), bind_rows(lapply(res, `[[`, "varcomp"))))
}

coef_rows <- function() tibble(analysis = character(), term = character(), estimate = double(),
                               std_error = double(), p_value = double(), n = integer())

# Keep the existing value/order features; add actual or source-model elapsed hours.
prep_labs <- function(df, items, order_cols, gaps = NULL) {
  d <- df %>% inner_join(items %>% select(itemid, mu, sd), by = "itemid") %>%
    mutate(z = (valuenum - mu) / sd) %>%
    arrange(across(all_of(c("pid", "itemid", order_cols))))
  if ("t" %in% names(d)) {
    d <- d %>% group_by(pid, itemid) %>% mutate(hours = t - min(t)) %>% ungroup()
  } else {
    if (!"hours_since_series_start" %in% names(d)) d$hours_since_series_start <- NA_real_
    d <- d %>% group_by(pid, itemid) %>%
      mutate(hours = if (all(is.finite(hours_since_series_start))) hours_since_series_start
                     else draw_hours(rep(1L, n()), rep(match(itemid[1L], gaps$keys), n()), gaps$Q, gaps$pooled)) %>% ungroup()
  }
  d %>% group_by(pid, itemid) %>% mutate(prev_z = lag(z)) %>% ungroup() %>%
    select(pid, itemid, z, prev_z, flag, all_of(LAB_COVS), any_of("t"), hours)
}

serial_acf <- function(labs, var_by_item) {
  empty <- tibble(itemid = character(), bin = character(), n_pairs = integer(), n_patients = integer(), acf = double())
  if (!nrow(labs)) return(empty)
  pairs <- labs %>% arrange(pid, itemid, hours) %>% group_by(pid, itemid) %>%
    mutate(gap = hours - lag(hours), dz = z - lag(z)) %>% ungroup() %>%
    filter(is.finite(gap), gap >= 0, is.finite(dz)) %>%
    mutate(bin = as.character(cut(gap, c(0, 1, 6, 24, 72, 336, Inf), right = FALSE,
                                  labels = c("0-1", "1-6", "6-24", "24-72", "72-336", "336+"))))
  pairs %>% group_by(itemid, bin) %>%
    summarise(n_pairs = n(), n_patients = n_distinct(pid), mean_dz2 = mean(dz^2), .groups = "drop") %>%
    left_join(var_by_item, by = "itemid") %>%
    mutate(acf = ifelse(n_pairs >= 2 & is.finite(var_z) & var_z > 0, 1 - mean_dz2 / (2 * var_z), NA_real_)) %>%
    select(all_of(names(empty)))
}

fit_slopes <- function(labs, items, lv) {
  res <- lapply(items$itemid, function(it) {
    d <- as_factors(labs[labs$itemid == it, ], lv, LAB_COVS) %>%
      filter(is.finite(hours), if_all(all_of(LAB_COVS), ~ !is.na(.x))) %>% mutate(yrs = hours / 8766)
    if (n_distinct(d$pid) < MIN_PATIENTS) return(NULL)
    m <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(
      z ~ copd_public * yrs + age_group_k5 + gender_public + (1 | pid), data = d,
      control = lme4::lmerControl(calc.derivs = FALSE)))), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    b <- lme4::fixef(m); se <- sqrt(diag(as.matrix(vcov(m))))
    tibble(analysis = paste0("slope_", it), term = names(b), estimate = unname(b), std_error = unname(se),
           p_value = 2 * pnorm(-abs(unname(b) / unname(se))), n = n_distinct(d$pid))
  })
  bind_rows(coef_rows(), bind_rows(res))
}

# ---- pMSE (Snoke et al. 2018) -----------------------------------------------------

pmse_models <- function(stack, logit_f, cart_f, level) {
  N <- nrow(stack); cc <- mean(stack$is_syn)
  lg <- suppressWarnings(glm(logit_f, data = stack, family = binomial()))
  k <- sum(!is.na(coef(lg)))
  pm_l <- mean((fitted(lg) - cc)^2)
  # Regression tree on the 0/1 indicator: its risk is the squared error the pMSE measures. A classification tree
  # never split the unbalanced patient stack (c = 0.91), not even under permutation, which left no null to compare.
  cart <- function(d) {
    m <- rpart::rpart(cart_f, data = d, method = "anova", control = rpart::rpart.control(cp = CART_CP, minbucket = 5, xval = 0))
    mean((predict(m) - cc)^2)
  }
  obs <- cart(stack)
  perm <- vapply(seq_len(N_PERM), function(i) { d <- stack; d$is_syn <- sample(d$is_syn); cart(d) }, numeric(1))
  pmse <- tibble(level = level, model = c("logistic", "cart"), pmse = c(pm_l, obs), n = N, c = cc, k_params = c(k, NA),
    null_mean = c((k - 1) * (1 - cc)^2 * cc / N, NA), null_sd = c(sqrt(2 * (k - 1)) * (1 - cc)^2 * cc / N, NA),
    propensity_model = c(deparse1(logit_f), paste0(deparse1(cart_f), " | rpart regression tree, cp=", CART_CP, " minbucket=5")))
  if (level == "patient") {
    # Extra calibration must not change existing arms' downstream random draws.
    rng <- .Random.seed
    on.exit(assign(".Random.seed", rng, envir = .GlobalEnv))
    null <- vapply(seq_len(N_PERM), function(i) {
      d <- stack; d$is_syn <- sample(d$is_syn)
      fit <- suppressWarnings(glm(logit_f, data = d, family = binomial()))
      mean((fitted(fit) - cc)^2)
    }, numeric(1))
    pmse <- bind_rows(pmse, pmse[1L, ] %>% mutate(model = "logistic_xperm",
      null_mean = mean(null), null_sd = sd(null),
      propensity_model = paste0(deparse1(logit_f), " | patient-level permutation null; per-replicate")))
  }
  list(pmse = pmse, perm = tibble(level = level, model = "cart", perm_pmse = perm))
}

patient_stack <- function(src_pt, syn_pt, lv) {
  bind_rows(src_pt %>% mutate(is_syn = 0L), syn_pt %>% mutate(is_syn = 1L)) %>%
    as_factors(lv, COVS) %>% mutate(ln_encounters = log1p(n_encounters), ln_labs = log1p(n_labs)) %>%
    select(is_syn, all_of(COVS), ln_encounters, ln_labs)
}
PATIENT_LOGIT <- is_syn ~ (gender_public + age_group_k5 + race_group_k5 + insurance_group + copd_public + deceased_public +
                           ln_encounters + ln_labs)^2
PATIENT_CART <- is_syn ~ gender_public + age_group_k5 + race_group_k5 + insurance_group + copd_public + deceased_public +
                ln_encounters + ln_labs

lab_stack <- function(src_lab, syn_lab, lv) {
  smp <- function(d) d[sample.int(nrow(d), min(nrow(d), LAB_PMSE_N)), ]
  bind_rows(smp(src_lab) %>% mutate(is_syn = 0L), smp(syn_lab) %>% mutate(is_syn = 1L)) %>%
    as_factors(lv, LAB_COVS) %>%
    mutate(itemid = factor(itemid), flag = factor(clean_chr(flag)), has_prev = as.integer(!is.na(prev_z)),
           z = pmin(pmax(z, -Z_CLAMP), Z_CLAMP), prev_z = pmin(pmax(coalesce(prev_z, 0), -Z_CLAMP), Z_CLAMP))
}
LAB_LOGIT <- is_syn ~ itemid * (z + prev_z + z:prev_z) + has_prev + flag + copd_public + age_group_k5 + gender_public
LAB_CART  <- is_syn ~ itemid + z + prev_z + has_prev + flag + copd_public + age_group_k5 + gender_public

lab_xperm <- function(src_lab, syn_lab, lv, observed) {
  rng <- .Random.seed
  on.exit(assign(".Random.seed", rng, envir = .GlobalEnv))
  pool <- bind_rows(src_lab %>% mutate(pid = paste0("s", pid)),
                    syn_lab %>% mutate(pid = paste0("y", pid)))
  pids <- unique(pool$pid)
  n_source <- n_distinct(src_lab$pid)
  null <- vapply(seq_len(N_PERM), function(i) {
    source_pids <- sample(pids, n_source)
    is_source <- pool$pid %in% source_pids
    d <- lab_stack(pool[is_source, ], pool[!is_source, ], lv)
    cc <- mean(d$is_syn)
    lg <- suppressWarnings(glm(LAB_LOGIT, data = d, family = binomial()))
    tree <- rpart::rpart(LAB_CART, data = d, method = "anova",
      control = rpart::rpart.control(cp = CART_CP, minbucket = 5, xval = 0))
    c(mean((fitted(lg) - cc)^2), mean((predict(tree) - cc)^2))
  }, numeric(2))
  observed[match(c("logistic", "cart"), observed$model), ] %>%
    mutate(model = paste0(model, "_xperm"), null_mean = rowMeans(null),
      null_sd = apply(null, 1L, sd),
      propensity_model = paste0(propensity_model, " | patient-level permutation null; per-replicate"))
}

# Patient trajectories, not individual lab rows, are the cross-validation units.
traj_pmse <- function(src_labs, syn_labs, src_cov, syn_cov) {
  items <- sort(unique(src_labs$itemid))
  features <- function(labs, cov) {
    wide <- labs %>% arrange(pid, itemid, hours) %>% group_by(pid, itemid) %>%
      summarise(has = 1, ln_n = log1p(n()), mean_z = mean(z),
                sd_z = if (n() < 2) 0 else sd(z),
                mad = if (n() < 2) 0 else mean(abs(diff(z))),
                lgap = if (n() < 2) 0 else median(log(pmax(diff(hours), MIN_GAP_HOURS))),
                .groups = "drop") %>%
      pivot_wider(id_cols = pid, names_from = itemid,
                  values_from = c(has, ln_n, mean_z, sd_z, mad, lgap), names_glue = "{.value}_{itemid}")
    needed <- as.vector(outer(c("has", "ln_n", "mean_z", "sd_z", "mad", "lgap"), items, paste, sep = "_"))
    for (v in setdiff(needed, names(wide))) wide[[v]] <- 0
    wide %>% mutate(across(all_of(needed), ~ coalesce(.x, 0))) %>%
      inner_join(cov %>% select(pid, all_of(LAB_COVS)) %>% distinct(pid, .keep_all = TRUE), by = "pid") %>%
      select(pid, all_of(needed), all_of(LAB_COVS))
  }
  a <- features(src_labs, src_cov); b <- features(syn_labs, syn_cov)
  if (!nrow(a) || !nrow(b)) return(tibble())
  if (nrow(b) < nrow(a)) stop("Insufficient synthetic trajectory patients")
  b <- b[sample.int(nrow(b), nrow(a)), ]
  stack <- bind_rows(a, b) %>% select(-pid)
  lv <- lapply(setNames(LAB_COVS, LAB_COVS), function(v) sort(unique(clean_chr(src_cov[[v]]))))
  stack <- as_factors(stack, lv, LAB_COVS)
  if (anyNA(stack)) stop("Incomplete trajectory features or unseen covariates")
  keep <- names(stack)[vapply(stack, function(x) n_distinct(x) > 1, logical(1))]
  f <- if (length(keep)) reformulate(keep) else ~ 1
  x <- model.matrix(f, data = stack)
  y <- c(rep(0L, nrow(a)), rep(1L, nrow(b)))
  # Reuse the same patient folds for observed and permuted labels.
  folds <- sample(rep(seq_len(5L), length.out = length(y)))
  cv <- function(labels) {
    p <- numeric(length(labels))
    for (fold in sort(unique(folds))) {
      test <- folds == fold
      if (length(unique(labels[!test])) < 2) {
        p[test] <- mean(labels[!test])
      } else {
        m <- suppressMessages(suppressWarnings(glm.fit(x[!test, , drop = FALSE], labels[!test], family = binomial())))
        beta <- m$coefficients; beta[is.na(beta)] <- 0
        p[test] <- plogis(drop(x[test, , drop = FALSE] %*% beta))
      }
    }
    mean((p - 0.5)^2)
  }
  obs <- cv(y)
  null <- vapply(seq_len(N_PERM), function(i) cv(sample(y)), numeric(1))
  tibble(level = "trajectory", model = "logistic_cv", pmse = obs, n = length(y), c = 0.5,
         k_params = qr(x)$rank, null_mean = mean(null), null_sd = sd(null),
         propensity_model = paste0("logistic main effects; five-fold patient CV; per-lab presence, log1p count, ",
           "mean z, SD z, mean absolute successive z difference, median log gap hours; ",
           "copd_public + age_group_k5 + gender_public; constant features dropped"))
}

# ---- modes ---------------------------------------------------------------------

if (mode == "source") {
  P <- args[2]; OUT <- args[3]; dir.create(file.path(OUT, "source"), recursive = TRUE, showWarnings = FALSE)
  set.seed(SEED)
  message("Reading source")
  pt <- read_csv(file.path(P, "02_patient_summary_baseline.csv"), show_col_types = FALSE) %>%
    transmute(pid = public_patient_id, gender_public = clean_chr(gender_public), age_group_k5 = clean_chr(age_group_k5),
              race_group_k5 = clean_chr(race_group_k5), insurance_group = clean_chr(insurance_public_coarse),
              copd_public = yes_no(copd_public), deceased_public = yes_no(deceased_public),
              n_encounters = pmax(as.integer(round(as.numeric(n_encounters))), 0L), n_labs = pmax(as.integer(round(as.numeric(n_labs))), 0L))
  lv <- lapply(setNames(COVS, COVS), function(v) sort(unique(pt[[v]])))
  ev <- read_csv(file.path(P, "03_internal_analytic_dataset.csv"), show_col_types = FALSE,
                 col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum, flag)) %>%
    transmute(pid = public_patient_id, labevent_id, itemid = clean_chr(itemid),
              t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600,
              valuenum = suppressWarnings(as.numeric(valuenum)), flag) %>%
    filter(is.finite(valuenum), !is.na(t), pid %in% pt$pid)
  items <- ev %>% group_by(itemid) %>%
    summarise(n_rows = n(), n_patients = n_distinct(pid), mu = mean(valuenum), sd = sd(valuenum), .groups = "drop") %>%
    filter(n_patients >= MIN_PATIENTS, sd > 0) %>% slice_max(n_rows, n = TOP_K, with_ties = FALSE)
  gaps <- gap_quantiles(ev %>% filter(itemid %in% items$itemid) %>%
                          transmute(key = itemid, series = interaction(pid, itemid, drop = TRUE), t))
  labs <- prep_labs(ev %>% inner_join(pt %>% select(pid, all_of(LAB_COVS)), by = "pid"), items, c("t", "labevent_id"))
  saveRDS(list(patients = pt, labs = labs, items = items, levels = lv, gaps = gaps), file.path(OUT, "source", "source.rds"))
  message("Fitting source analyses")
  fl <- fit_labs(labs, items, lv)
  write_csv(fit_patient(pt, lv), file.path(OUT, "source", "patient_coefs.csv"))
  write_csv(fl$coefs, file.path(OUT, "source", "lab_coefs.csv"))
  write_csv(fl$varcomp, file.path(OUT, "source", "lab_varcomp.csv"))
  write_csv(items %>% select(itemid, n_rows, n_patients), file.path(OUT, "source", "lab_items.csv"))
  write_csv(fit_slopes(labs, items, lv), file.path(OUT, "source", "slope_coefs.csv"))
  write_csv(serial_acf(labs, labs %>% group_by(itemid) %>% summarise(var_z = var(z), .groups = "drop")),
            file.path(OUT, "source", "serial_acf.csv"))
  message("Source done: ", paste(list.files(file.path(OUT, "source")), collapse = ", "))

} else if (mode == "arm") {
  OUT <- args[2]; ARM <- args[3]; REP <- args[4]; SP <- args[5]; SL <- args[6]
  set.seed(SEED + as.integer(REP))
  src <- readRDS(file.path(OUT, "source", "source.rds"))
  D <- file.path(OUT, "reps", REP); dir.create(D, recursive = TRUE, showWarnings = FALSE)
  message("Scoring arm ", ARM)
  pm <- list(); trajectory <- tibble()
  if (ARM %in% c("A", "Ah", "B", "Ccop", "E")) {
    sp <- read_csv(SP, show_col_types = FALSE) %>%
      transmute(pid = synthetic_patient_id, gender_public = clean_chr(gender_public), age_group_k5 = clean_chr(age_group_k5),
                race_group_k5 = clean_chr(race_group_k5), insurance_group = clean_chr(insurance_group),
                copd_public = yes_no(copd_public), deceased_public = yes_no(deceased_public),
                n_encounters = as.integer(n_encounters), n_labs = as.integer(n_labs))
    # glm silently drops NA rows; an overflowed count (NA) would shrink the cohort unnoticed.
    if (anyNA(sp$n_encounters) || anyNA(sp$n_labs)) stop("incomplete synthetic cohort: NA n_encounters/n_labs")
    write_csv(fit_patient(sp, src$levels), file.path(D, paste0(ARM, "_patient_coefs.csv")))
    pm[[length(pm) + 1L]] <- pmse_models(patient_stack(src$patients, sp, src$levels), PATIENT_LOGIT, PATIENT_CART, "patient")
  }
  if (SL != "-") {
    sl <- read_csv(SL, show_col_types = FALSE,
                   col_select = c(synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index, itemid, valuenum, flag,
                                  all_of(LAB_COVS), any_of("hours_since_series_start")))
    if (!"hours_since_series_start" %in% names(sl)) sl$hours_since_series_start <- NA_real_
    sl <- sl %>%
      transmute(pid = synthetic_patient_id, synthetic_lab_index, synthetic_labevent_id, itemid = clean_chr(itemid),
                valuenum = suppressWarnings(as.numeric(valuenum)), flag, copd_public = yes_no(copd_public),
                age_group_k5 = clean_chr(age_group_k5), gender_public = clean_chr(gender_public),
                hours_since_series_start = suppressWarnings(as.numeric(hours_since_series_start))) %>%
      filter(is.finite(valuenum), itemid %in% src$items$itemid)
    labs <- prep_labs(sl, src$items, c("synthetic_lab_index", "synthetic_labevent_id"), src$gaps)
    fl <- fit_labs(labs, src$items, src$levels)
    write_csv(fl$coefs, file.path(D, paste0(ARM, "_lab_coefs.csv")))
    write_csv(fl$varcomp, file.path(D, paste0(ARM, "_lab_varcomp.csv")))
    write_csv(fit_slopes(labs, src$items, src$levels), file.path(D, paste0(ARM, "_slope_coefs.csv")))
    write_csv(serial_acf(labs, labs %>% group_by(itemid) %>% summarise(var_z = var(z), .groups = "drop")),
              file.path(D, paste0(ARM, "_serial_acf.csv")))
    if (nrow(labs)) {
      lab_pm <- pmse_models(lab_stack(src$labs, labs, src$levels), LAB_LOGIT, LAB_CART, "lab")
      lab_pm$pmse <- bind_rows(lab_pm$pmse, lab_xperm(src$labs, labs, src$levels, lab_pm$pmse))
      pm[[length(pm) + 1L]] <- lab_pm
      trajectory <- traj_pmse(src$labs, labs, src$patients, sl)
    }
  }
  write_csv(bind_rows(tibble(level = character(), model = character(), pmse = double(), n = integer(), c = double(),
                             k_params = integer(), null_mean = double(), null_sd = double(), propensity_model = character()),
                      bind_rows(lapply(pm, `[[`, "pmse")), trajectory), file.path(D, paste0(ARM, "_pmse.csv")))
  write_csv(bind_rows(tibble(level = character(), model = character(), perm_pmse = double()),
                      bind_rows(lapply(pm, `[[`, "perm"))), file.path(D, paste0(ARM, "_pmse_perm.csv")))
  message("Arm ", ARM, " done")

} else if (mode == "summary") {
  OUT <- args[2]; S <- file.path(OUT, "summary"); dir.create(S, showWarnings = FALSE)
  reps <- list.dirs(file.path(OUT, "reps"), recursive = FALSE, full.names = TRUE)
  rd <- function(pattern) bind_rows(lapply(reps, function(d) bind_rows(lapply(list.files(d, pattern, full.names = TRUE), function(f)
    read_csv(f, show_col_types = FALSE) %>%
      mutate(across(any_of("itemid"), as.character), rep = as.integer(basename(d)), arm = sub("_.*", "", basename(f)))))))
  src_c <- bind_rows(read_csv(file.path(OUT, "source", "patient_coefs.csv"), show_col_types = FALSE),
                     read_csv(file.path(OUT, "source", "lab_coefs.csv"), show_col_types = FALSE),
                     read_csv(file.path(OUT, "source", "slope_coefs.csv"), show_col_types = FALSE)) %>%
    rename(b_src = estimate, se_src = std_error, p_src = p_value, n_src = n)
  syn_c <- bind_rows(rd("_patient_coefs\\.csv$"), rd("_lab_coefs\\.csv$"), rd("_slope_coefs\\.csv$"))
  M <- n_distinct(syn_c$rep); first_rep <- min(syn_c$rep)
  message("Summarizing replicates")

  overlap_J <- function(l1, u1, l2, u2) { w <- pmin(u1, u2) - pmax(l1, l2); pmax(0, 0.5 * (w / (u1 - l1) + w / (u2 - l2))) }
  overlap_I <- function(b1, s1, b2, s2) {
    l1 <- b1 - 1.96 * s1; u1 <- b1 + 1.96 * s1; l2 <- b2 - 1.96 * s2; u2 <- b2 + 1.96 * s2
    0.5 * ((pnorm(u2, b1, s1) - pnorm(l2, b1, s1)) + (pnorm(u1, b2, s2) - pnorm(l1, b2, s2)))
  }
  agree <- function(b1, p1, b2, p2) sign(b1) == sign(b2) & (p1 < 0.05) == (p2 < 0.05)

  per_rep <- syn_c %>% inner_join(src_c, by = c("analysis", "term")) %>%
    mutate(d = abs(estimate - b_src) / se_src)
  by_coef <- per_rep %>% group_by(arm, analysis, term) %>%
    summarise(b_src = first(b_src), se_src = first(se_src), p_src = first(p_src), n_src = first(n_src),
              r = mean(n) / first(n_src),
              b1 = estimate[rep == first_rep][1], se1 = std_error[rep == first_rep][1], p1 = p_value[rep == first_rep][1],
              qbar = mean(estimate), ubar = mean(std_error^2), b_var = var(estimate),
              d_rep_median = median(d), d_rep_q95 = unname(quantile(d, 0.95)), .groups = "drop") %>%
    mutate(T_comb = ubar * (r + 1 / M), se_comb = sqrt(T_comb), p_comb = 2 * pnorm(-abs(qbar / se_comb)),
           J_single = overlap_J(b_src - 1.96 * se_src, b_src + 1.96 * se_src, b1 - 1.96 * se1, b1 + 1.96 * se1),
           J_combined = overlap_J(b_src - 1.96 * se_src, b_src + 1.96 * se_src, qbar - 1.96 * se_comb, qbar + 1.96 * se_comb),
           I_single = overlap_I(b_src, se_src, b1, se1), I_combined = overlap_I(b_src, se_src, qbar, se_comb),
           d_single = abs(b1 - b_src) / se_src, d_combined = abs(qbar - b_src) / se_src,
           # closed-form band: independent estimate at r x the source size -> d ~ half-normal, scale sqrt(1 + 1/r)
           band_scale = sqrt(1 + 1 / r), band_q05 = qnorm(0.525) * band_scale, band_median = qnorm(0.75) * band_scale,
           band_q95 = qnorm(0.975) * band_scale,
           agree_single = agree(b_src, p_src, b1, p1), agree_combined = agree(b_src, p_src, qbar, p_comb),
           is_intercept = term == "(Intercept)", unstable_in_source = !is.finite(se_src) | se_src > UNSTABLE_SE,
           level = case_when(grepl("^lab_", analysis) ~ "lab", grepl("^slope_", analysis) ~ "slope", TRUE ~ "patient"))
  write_csv(by_coef, file.path(S, "specific_measures_by_coefficient.csv"))

  use <- by_coef %>% filter(!is_intercept, !unstable_in_source, is.finite(b1))
  summ <- use %>% group_by(arm, level) %>%
    summarise(n_coefficients = n(),
              IO_single = mean(J_single), IO_combined = mean(J_combined),
              I_mean_single = mean(I_single), I_mean_combined = mean(I_combined),
              max_d_single = max(d_single), max_d_combined = max(d_combined),
              term_max_d_single = paste(analysis[which.max(d_single)], term[which.max(d_single)]),
              share_d_above_band_q95 = mean(d_single > band_q95), share_d_below_band_q05 = mean(d_single < band_q05),
              sign_significance_agreement_single = mean(agree_single), sign_significance_agreement_combined = mean(agree_combined),
              coefficient_correlation_single = suppressWarnings(cor(b_src, b1)), .groups = "drop")
  # Replication calibration of max_k d_k: its distribution over the M replicates.
  maxd <- per_rep %>% semi_join(use %>% select(arm, analysis, term), by = c("arm", "analysis", "term")) %>%
    mutate(level = case_when(grepl("^lab_", analysis) ~ "lab", grepl("^slope_", analysis) ~ "slope", TRUE ~ "patient")) %>%
    group_by(arm, level, rep) %>% summarise(max_d = max(d), .groups = "drop") %>%
    group_by(arm, level) %>% summarise(max_d_rep_median = median(max_d), max_d_rep_q95 = unname(quantile(max_d, 0.95)), .groups = "drop")
  n_unstable <- by_coef %>% filter(!is_intercept) %>% group_by(arm, level) %>%
    summarise(unstable_coefficients_excluded = sum(unstable_in_source), .groups = "drop")
  summ <- summ %>% left_join(maxd, by = c("arm", "level")) %>% left_join(n_unstable, by = c("arm", "level")) %>%
    mutate(n_replicates = M)
  write_csv(summ, file.path(S, "specific_measures_summary.csv"))

  # Logistic retains its closed-form null; logistic_cv and *_xperm keep per-rep nulls.
  # Only the original exact-match "cart" row uses pooled permutations.
  pm <- rd("_pmse\\.csv$"); pr <- rd("_pmse_perm\\.csv$")
  cart_null <- pr %>% group_by(arm, level) %>% summarise(pool_mean = mean(perm_pmse), pool_sd = sd(perm_pmse), n_perm = n(), .groups = "drop")
  pm_s <- pm %>% left_join(cart_null, by = c("arm", "level")) %>%
    mutate(null_mean = ifelse(model == "cart", pool_mean, null_mean), null_sd = ifelse(model == "cart", pool_sd, null_sd),
           ratio = pmse / null_mean, standardized = ifelse(null_sd > 0, (pmse - null_mean) / null_sd, NA_real_)) %>%
    group_by(arm, level, model) %>%
    summarise(pmse_median = median(pmse), pmse_ratio_median = median(ratio), standardized_pmse_median = median(standardized),
              standardized_pmse_q95 = unname(quantile(standardized, 0.95, na.rm = TRUE)), n_stack = first(n), c = first(c),
              propensity_model = first(propensity_model), n_replicates = n(), .groups = "drop")
  write_csv(pm_s, file.path(S, "pmse_summary.csv"))

  vc <- bind_rows(read_csv(file.path(OUT, "source", "lab_varcomp.csv"), show_col_types = FALSE,
                           col_types = cols(itemid = col_character())) %>% mutate(arm = "source", rep = 0L),
                  rd("_lab_varcomp\\.csv$"))
  write_csv(vc %>% group_by(arm, itemid) %>% summarise(icc_median = median(icc), var_patient_median = median(var_patient),
                                                      var_residual_median = median(var_residual), .groups = "drop") %>%
              pivot_wider(names_from = arm, values_from = c(icc_median, var_patient_median, var_residual_median)),
            file.path(S, "lab_variance_components.csv"))
  src_acf <- read_csv(file.path(OUT, "source", "serial_acf.csv"), show_col_types = FALSE,
                      col_types = cols(itemid = col_character())) %>%
    filter(n_patients >= MIN_PATIENTS, is.finite(acf)) %>%
    select(itemid, bin, acf_src = acf, weight = n_pairs)
  acf <- bind_rows(tibble(itemid = character(), bin = character(), acf = double(), rep = integer(), arm = character()),
                   rd("_serial_acf\\.csv$"))
  acf_error <- acf %>% inner_join(src_acf, by = c("itemid", "bin")) %>% filter(is.finite(acf)) %>%
    group_by(arm, rep) %>% summarise(error = weighted.mean(abs(acf - acf_src), weight), .groups = "drop")
  write_csv(acf_error %>% group_by(arm) %>%
              summarise(acf_abs_error_median = median(error), acf_abs_error_q95 = unname(quantile(error, 0.95)),
                        n_replicates = n_distinct(rep), .groups = "drop"),
            file.path(S, "serial_acf_summary.csv"))
  message("Summary written: ", paste(list.files(S), collapse = ", "))
} else {
  stop("mode must be source, arm or summary")
}
