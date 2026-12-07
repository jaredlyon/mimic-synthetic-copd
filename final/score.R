################################################################################
# SCORE: how well does a synthetic cohort preserve the analyses a researcher would run?
#
# Follows "Assessing How Well a Synthetic Cohort Preserves an Analysis" (Behseta):
#   Specific measures, per fitted model and coefficient k:
#     1. interval overlap J_k and IO = mean_k J_k (Karr et al. 2006); the probability version I_k as a supplement
#     2. standardized difference d_k = |b_syn - b_src| / SE(b_src), summarized as max_k, calibrated by replication
#        and by the closed-form half-normal band; two-sided (too close to the source is a privacy finding)
#     3. sign-and-significance agreement
#   General measure:
#     4. propensity-score pMSE (Snoke et al. 2018): pMSE ratio and standardized pMSE for logistic and CART propensity
#        models, plus logistic_xperm (patient/lab) and cart_xperm (lab) calibrated by patient-level permutations.
#
# Scored analyses (the generators calibrate to the lab and slope models; held-out analyses check what they do not):
#   patient     COPD logistic regression: gender + age_band + race_group + insurance_group + n_encounters + n_labs.
#               Stage 2 reuses stage 1's patients, so only stage1 is scored here; stage2_finish.R adopt copies it.
#   lab         TOP_K most common labs: z ~ copd + age_band + gender + (1 | patient), z standardised by the source.
#   slope       z ~ copd * yrs + age_band + gender + (1 | patient), yrs = hours since series start / 8766.
#   serial      consecutive-pair ACF in elapsed-hour bins, with source-weighted error.
#   trajectory  per-patient lab features; logistic five-fold CV pMSE with a permutation null.
#   held        death logistic, lab-count model, abnormal-flag share, within-patient variability, lab-to-lab
#               association and the lab/slope models on labs ranked 11-20.
#   shape       KS distances of values, within-patient SD, successive changes, gaps, follow-up, lab and encounter
#               counts; ICC and cross-lab correlation differences.
#   tables      two-way tables of the patient fields (pMSE ratio of the saturated cell model).
#   validity    impossible records.
# Synthetic intervals combine M replicates with the simple-synthesis rule (Raab, Nowok & Dibben 2016):
#   qbar = mean_m b_m, T = ubar * (r + 1/M), ubar the mean within-replicate variance, r = n_synthetic / n_source.
#
# Modes:
#   Rscript score.R source  <prepared_dir> <U>
#   SEED=<s> Rscript score.R arm <U> <arm> <rep> <arm_dir>
#   Rscript score.R summary <U>
# Console output names stages and files only; no data-derived values are printed.
################################################################################

self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
source(file.path(self_dir, "common.R"))

TOP_K  <- 10L                                                # lab types in the lab-level analysis
LAB_PMSE_N <- 50000L                                         # rows per group in the lab-level pMSE stack
N_PERM <- as.integer(Sys.getenv("N_PERM", "5"))             # CART and trajectory permutations per replicate (25: sensitivity)
CART_CP <- 1e-4                                              # propensity tree complexity; at 1e-3 noise rarely splits
MIN_PATIENTS <- 11L                                          # small-cell rule, as everywhere else
Z_CLAMP <- 10                                                # pMSE only: keeps >10 SD outliers from steering the logistic fit
SEED <- as.integer(Sys.getenv("SEED", "20261022"))
# Coefficients this unstable in the source (quasi-separation) carry no information about recovery; they are kept in
# the per-coefficient table but left out of the summaries.
UNSTABLE_SE <- 10

clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t", "positive"), "Yes",
                                                          ifelse(x %in% c("no", "n", "0", "false", "f", "negative"), "No", "Unknown")) }
COVS <- c("gender", "age_band", "race_group", "insurance_group", "copd", "deceased")
LAB_COVS <- c("copd", "age_band", "gender")

as_factors <- function(df, lv, vars) { for (v in vars) df[[v]] <- factor(clean_chr(df[[v]]), levels = lv[[v]]); df }

# ---- analyses ------------------------------------------------------------------

fit_patient <- function(pt, lv) {
  d <- as_factors(pt, lv, COVS) %>% mutate(copd_binary = as.integer(copd == "Yes"))
  m <- suppressMessages(suppressWarnings(glm(
    copd_binary ~ gender + age_band + race_group + insurance_group + n_encounters + n_labs,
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
      z ~ copd + age_band + gender + (1 | pid), data = d,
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

# Value/order features plus actual (source) or written (synthetic) elapsed hours.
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
      z ~ copd * yrs + age_band + gender + (1 | pid), data = d,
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
    # Extra calibration must not change downstream random draws.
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
PATIENT_LOGIT <- is_syn ~ (gender + age_band + race_group + insurance_group + copd + deceased +
                           ln_encounters + ln_labs)^2
PATIENT_CART <- is_syn ~ gender + age_band + race_group + insurance_group + copd + deceased +
                ln_encounters + ln_labs

lab_stack <- function(src_lab, syn_lab, lv) {
  smp <- function(d) d[sample.int(nrow(d), min(nrow(d), LAB_PMSE_N)), ]
  bind_rows(smp(src_lab) %>% mutate(is_syn = 0L), smp(syn_lab) %>% mutate(is_syn = 1L)) %>%
    as_factors(lv, LAB_COVS) %>%
    mutate(itemid = factor(itemid), flag = factor(clean_chr(flag)), has_prev = as.integer(!is.na(prev_z)),
           z = pmin(pmax(z, -Z_CLAMP), Z_CLAMP), prev_z = pmin(pmax(coalesce(prev_z, 0), -Z_CLAMP), Z_CLAMP))
}
LAB_LOGIT <- is_syn ~ itemid * (z + prev_z + z:prev_z) + has_prev + flag + copd + age_band + gender
LAB_CART  <- is_syn ~ itemid + z + prev_z + has_prev + flag + copd + age_band + gender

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
           "copd + age_band + gender; constant features dropped"))
}

# ---- held-out analyses: none is calibrated by either stage -------------------------

coef_table <- function(analysis, m, n) {
  tryCatch({  # m is a promise: a fit that fails (one-level factor, singular design) is skipped
    s <- summary(m)$coefficients
    tibble(analysis = analysis, term = rownames(s), estimate = s[, 1], std_error = s[, 2], p_value = s[, 4], n = n)
  }, error = function(e) NULL)
}

usable <- function(y, n) n >= MIN_PATIENTS && length(unique(y[is.finite(y)])) > 1L

held_patient <- function(pt, lv) {
  d <- as_factors(pt, lv, COVS) %>% mutate(dead = as.integer(deceased == "Yes"), ln_labs = log1p(n_labs),
                                           ln_encounters = log1p(n_encounters))
  out <- list()
  death <- dead ~ copd + age_band + gender + race_group + insurance_group + ln_encounters + ln_labs
  frame <- model.frame(death, d, na.action = na.omit)
  if (usable(model.response(frame), nrow(frame))) out$death <- coef_table("held_death",
    suppressWarnings(glm(death, data = frame, family = binomial())), nrow(frame))
  labcount <- ln_labs ~ copd + age_band + gender + race_group + insurance_group
  frame <- model.frame(labcount, d, na.action = na.omit)
  if (usable(model.response(frame), nrow(frame))) out$labcount <- coef_table("held_labcount",
    lm(labcount, data = frame), nrow(frame))
  bind_rows(coef_rows(), bind_rows(out))
}

# Per-patient lab summaries on the scored labs; covariates are constant within a patient.
patient_lab_summary <- function(labs) {
  labs %>% filter(is.finite(z)) %>% group_by(pid, itemid) %>%
    summarise(n = n(), mean_z = mean(z), sd_z = if (n() >= 3L) sd(z) else NA_real_,
              abnormal = mean(!is.na(flag) & flag == "abnormal"),
              copd = first(copd), age_band = first(age_band), gender = first(gender), .groups = "drop")
}

held_labs <- function(labs, items, lv, items_next, labs_next) {
  ps <- as_factors(patient_lab_summary(labs), lv, LAB_COVS)
  ids <- items$itemid  # ordered by source row count, most common first
  out <- list()
  for (it in ids) {
    d <- ps[ps$itemid == it, ]
    formula <- abnormal ~ copd + age_band + gender
    frame <- model.frame(formula, d, na.action = na.omit)
    if (usable(model.response(frame), nrow(frame))) out[[length(out) + 1L]] <- coef_table(paste0("held_abnormal_", it),
      lm(formula, data = frame), nrow(frame))
    d <- d[is.finite(d$sd_z), ]
    formula <- sd_z ~ copd + age_band + gender
    frame <- model.frame(formula, d, na.action = na.omit)
    if (usable(model.response(frame), nrow(frame))) out[[length(out) + 1L]] <- coef_table(paste0("held_variability_", it),
      lm(formula, data = frame), nrow(frame))
  }
  for (j in seq_len(max(0L, length(ids) - 1L))) {
    a <- ps[ps$itemid == ids[j], c("pid", "mean_z", "copd", "age_band", "gender")]
    b <- ps[ps$itemid == ids[j + 1L], c("pid", "mean_z")]
    d <- inner_join(a, b, by = "pid", suffix = c("_a", "_b"))
    formula <- mean_z_b ~ mean_z_a + copd + age_band + gender
    frame <- model.frame(formula, d, na.action = na.omit)
    if (usable(model.response(frame), nrow(frame))) out[[length(out) + 1L]] <- coef_table(paste0("held_crosslab_", ids[j], "_", ids[j + 1L]),
      lm(formula, data = frame), nrow(frame))
  }
  nxt <- if (nrow(items_next)) list(
    fit_labs(labs_next, items_next, lv)$coefs %>% mutate(analysis = sub("^lab_mixed_", "held_next10lab_", analysis)),
    fit_slopes(labs_next, items_next, lv) %>% mutate(analysis = sub("^slope_", "held_next10slope_", analysis))) else list()
  bind_rows(coef_rows(), bind_rows(out), bind_rows(nxt))
}

# ---- shape: distances a real-vs-real split also has --------------------------------

ks_stat <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2L || length(y) < 2L) return(NA_real_)
  w <- sort(unique(c(x, y)))
  max(abs(ecdf(x)(w) - ecdf(y)(w)))
}

# Per-lab samples of the shape features, plus patient-level counts and per-patient lab means.
shape_parts <- function(labs, pt) {
  d <- labs %>% filter(is.finite(z)) %>% group_by(pid, itemid) %>%
    mutate(gap = hours - lag(hours), change = abs(z - prev_z)) %>% ungroup()
  ser <- d %>% group_by(pid, itemid) %>%
    summarise(n = n(), sd_z = if (n() >= 2L) sd(z) else NA_real_, mean_z = mean(z),
              followup = if (n() >= 2L && all(is.finite(hours))) max(hours) - min(hours) else NA_real_, .groups = "drop")
  by_lab <- function(x, lab) split(x, lab)
  list(value = by_lab(d$z, d$itemid), abs_change = by_lab(d$change, d$itemid), gap_hours = by_lab(d$gap, d$itemid),
       series_sd = by_lab(ser$sd_z, ser$itemid), followup = by_lab(ser$followup, ser$itemid),
       labs_per_patient = pt$n_labs, encounters = pt$n_encounters, means = ser %>% select(pid, itemid, mean_z))
}

lab_pair_cor <- function(means, ids) {
  pairs <- if (length(ids) >= 2L) combn(sort(ids), 2L, simplify = FALSE) else list()
  bind_rows(tibble(lab_a = character(), lab_b = character(), r = double(), n = integer()), lapply(pairs, function(p) {
    x <- means[means$itemid == p[1L], c("pid", "mean_z")]; y <- means[means$itemid == p[2L], c("pid", "mean_z")]
    both <- inner_join(x, y, by = "pid", suffix = c("_a", "_b"))
    tibble(lab_a = p[1L], lab_b = p[2L], r = if (nrow(both) >= MIN_PATIENTS) cor(both$mean_z_a, both$mean_z_b) else NA_real_,
           n = nrow(both))
  }))
}

# Nine shape features comparing B with A; per-lab KS distances are averaged over labs present on both sides.
shape_distance <- function(A, B, vc_a, vc_b, ids) {
  per_lab <- function(what) {
    d <- vapply(ids, function(l) ks_stat(A[[what]][[l]], B[[what]][[l]]), numeric(1))
    if (any(is.finite(d))) mean(d[is.finite(d)]) else NA_real_
  }
  icc <- inner_join(vc_a %>% select(itemid, icc_a = icc), vc_b %>% select(itemid, icc_b = icc), by = "itemid")
  ca <- lab_pair_cor(A$means, ids); cb <- lab_pair_cor(B$means, ids)
  cr <- inner_join(ca, cb, by = c("lab_a", "lab_b"), suffix = c("_a", "_b")) %>% filter(is.finite(r_a), is.finite(r_b))
  tibble(feature = c("value", "series_sd", "abs_change", "gap_hours", "followup", "labs_per_patient", "encounters", "icc", "crosslab"),
         value = c(per_lab("value"), per_lab("series_sd"), per_lab("abs_change"), per_lab("gap_hours"), per_lab("followup"),
                   ks_stat(A$labs_per_patient, B$labs_per_patient), ks_stat(A$encounters, B$encounters),
                   if (nrow(icc)) mean(abs(icc$icc_a - icc$icc_b), na.rm = TRUE) else NA_real_,
                   if (nrow(cr)) mean(abs(cr$r_a - cr$r_b)) else NA_real_))
}

# ---- two-way tables of the patient fields ------------------------------------------

TABLE_FIELDS <- c(COVS, "n_encounters", "n_labs")

table_ratios <- function(src_pt, syn_pt) {
  cut_count <- function(x, ref) {
    br <- unique(c(-Inf, unname(quantile(ref, c(.25, .5, .75), type = 7)), Inf))
    as.character(cut(x, br, right = TRUE))
  }
  both <- bind_rows(src_pt %>% mutate(is_syn = 0L), syn_pt %>% mutate(is_syn = 1L))
  for (v in COVS) both[[v]] <- clean_chr(both[[v]])
  for (v in c("n_encounters", "n_labs")) both[[v]] <- cut_count(both[[v]], src_pt[[v]])
  N <- nrow(both); cc <- mean(both$is_syn)
  pairs <- combn(TABLE_FIELDS, 2L, simplify = FALSE)
  bind_rows(lapply(pairs, function(p) {
    g <- both %>% group_by(across(all_of(p))) %>% summarise(n = n(), syn = sum(is_syn), .groups = "drop")
    K <- nrow(g)
    pmse <- sum(g$n * (g$syn / g$n - cc)^2) / N
    null <- (K - 1) * (1 - cc)^2 * cc / N
    tibble(var_a = p[1L], var_b = p[2L], ratio = if (null > 0) pmse / null else NA_real_)
  }))
}

# ---- validity: impossible records ---------------------------------------------------

validity_counts <- function(syn, syn_pt, ref, lv) {
  num <- suppressWarnings(as.numeric(syn$valuenum)); hrs <- suppressWarnings(as.numeric(syn$hours_since_series_start))
  rg <- ref$ranges[match(syn$itemid, ref$ranges$itemid), ]
  tol <- 1e-9 * pmax(1, abs(num))
  outside <- is.finite(num) & !is.na(rg$lo) & (num < rg$lo - tol | num > rg$hi + tol)
  ord <- order(syn$synthetic_patient_id, syn$itemid, as.numeric(syn$synthetic_lab_index))
  s <- tibble(p = syn$synthetic_patient_id[ord], i = syn$itemid[ord], h = hrs[ord]) %>% filter(is.finite(h)) %>%
    group_by(p, i) %>% mutate(back = h - lag(h)) %>% ungroup()
  bad_time <- sum(s$h < 0) + sum(is.finite(s$back) & s$back < 0)
  unknown <- sum(!clean_chr(syn$itemid) %in% ref$sets$itemid) +
    sum(vapply(c("category", "fluid", "priority", "valueuom"), function(v) sum(!clean_chr(syn[[v]]) %in% ref$sets[[v]]), numeric(1))) +
    sum(vapply(COVS, function(v) sum(!clean_chr(syn_pt[[v]]) %in% lv[[v]]), numeric(1)))
  lo <- suppressWarnings(as.numeric(syn$ref_range_lower)); hi <- suppressWarnings(as.numeric(syn$ref_range_upper))
  valid <- is.finite(num) & is.finite(lo) & is.finite(hi) & lo <= hi
  # Same rule as recompute_flags.
  clear_out <- valid & (num < lo | num > hi)
  clear_in <- valid & num >= lo & num <= hi
  abnormal <- !is.na(syn$flag) & syn$flag == "abnormal"
  contradiction <- sum(clear_out & !abnormal) + sum(clear_in & abnormal)
  dup <- sum(duplicated(syn$synthetic_labevent_id)) + sum(duplicated(syn_pt$synthetic_patient_id))
  missing_levels <- sum(vapply(COVS, function(v) sum(!lv[[v]] %in% clean_chr(syn_pt[[v]])), numeric(1)))
  tibble(check = c("value_outside_real_range", "time_negative_or_decreasing", "unknown_category",
                   "flag_contradicts_range", "duplicate_id", "real_patient_category_missing"),
         count = c(sum(outside), bad_time, unknown, contradiction, dup, missing_levels))
}

read_chr <- function(path, cols) {
  d <- data.table::fread(path, select = cols, colClasses = "character", na.strings = c("", "NA"), showProgress = FALSE)
  tibble::as_tibble(d)
}

# Everything after the legacy scores: held-out coefficients, shape, cross-lab, tables, validity. No random draws.
new_measures <- function(src, D, ARM, arm_dir, labs, varcomp, SP) {
  sp <- read_csv(SP, show_col_types = FALSE, progress = FALSE) %>%
    transmute(pid = synthetic_patient_id, synthetic_patient_id, gender = clean_chr(gender), age_band = clean_chr(age_band),
              race_group = clean_chr(race_group), insurance_group = clean_chr(insurance_group),
              copd = yes_no(copd), deceased = yes_no(deceased),
              n_encounters = as.integer(n_encounters), n_labs = as.integer(n_labs))
  syn <- read_chr(file.path(arm_dir, "synthetic_labevents.csv"),
    c("synthetic_patient_id", "synthetic_labevent_id", "synthetic_lab_index", "itemid", "category", "fluid", "priority",
      "valueuom", "valuenum", "flag", "ref_range_lower", "ref_range_upper", "hours_since_series_start", LAB_COVS))
  nxt <- syn %>% filter(itemid %in% src$items_next$itemid) %>%
    transmute(pid = synthetic_patient_id, synthetic_lab_index = as.numeric(synthetic_lab_index), synthetic_labevent_id,
              itemid = clean_chr(itemid), valuenum = suppressWarnings(as.numeric(valuenum)), flag,
              copd = yes_no(copd), age_band = clean_chr(age_band), gender = clean_chr(gender),
              t = suppressWarnings(as.numeric(hours_since_series_start))) %>%
    filter(is.finite(valuenum))
  labs_next <- prep_labs(nxt, src$items_next, c("synthetic_lab_index", "synthetic_labevent_id"))
  write_csv(bind_rows(held_patient(sp, src$levels), held_labs(labs, src$items, src$levels, src$items_next, labs_next)),
            file.path(D, paste0(ARM, "_held_coefs.csv")))
  parts <- shape_parts(labs, sp)
  write_csv(shape_distance(src$shape, parts, src$varcomp, varcomp, src$items$itemid), file.path(D, paste0(ARM, "_shape.csv")))
  write_csv(lab_pair_cor(parts$means, src$items$itemid), file.path(D, paste0(ARM, "_crosslab.csv")))
  write_csv(table_ratios(src$patients, sp), file.path(D, paste0(ARM, "_tables.csv")))
  write_csv(validity_counts(syn, sp, src$validity, src$levels), file.path(D, paste0(ARM, "_validity.csv")))
}

# ---- summary helpers ----------------------------------------------------------------

overlap_J <- function(l1, u1, l2, u2) { w <- pmin(u1, u2) - pmax(l1, l2); pmax(0, 0.5 * (w / (u1 - l1) + w / (u2 - l2))) }
overlap_I <- function(b1, s1, b2, s2) {
  l1 <- b1 - 1.96 * s1; u1 <- b1 + 1.96 * s1; l2 <- b2 - 1.96 * s2; u2 <- b2 + 1.96 * s2
  0.5 * ((pnorm(u2, b1, s1) - pnorm(l2, b1, s1)) + (pnorm(u1, b2, s2) - pnorm(l1, b2, s2)))
}
agree <- function(b1, p1, b2, p2) sign(b1) == sign(b2) & (p1 < 0.05) == (p2 < 0.05)
legacy_level <- function(analysis) case_when(grepl("^lab_", analysis) ~ "lab", grepl("^slope_", analysis) ~ "slope", TRUE ~ "patient")
held_level <- function(analysis) sub("^held_([a-z0-9]+).*$", "\\1", analysis)

# Coefficient recovery per (arm, level): by-coefficient table and summary, as in Behseta's measures.
specific_summary <- function(src_c, syn_c, level_of, inventory) {
  M <- n_distinct(inventory$rep); first_rep <- min(inventory$rep)
  # Keep every source coefficient in every replicate so failed fits cannot improve recovery.
  per_rep <- expand_grid(inventory, src_c) %>%
    left_join(syn_c, by = c("arm", "rep", "analysis", "term")) %>%
    mutate(d = abs(estimate - b_src) / se_src)
  stopifnot(nrow(per_rep) == nrow(inventory) * nrow(src_c))
  by_coef <- per_rep %>% group_by(arm, analysis, term) %>%
    summarise(b_src = first(b_src), se_src = first(se_src), p_src = first(p_src), n_src = first(n_src),
              r = mean(n[is.finite(estimate)]) / first(n_src),
              b1 = estimate[rep == first_rep][1], se1 = std_error[rep == first_rep][1], p1 = p_value[rep == first_rep][1],
              qbar = mean(estimate[is.finite(estimate)]), ubar = mean(std_error[is.finite(estimate)]^2),
              b_var = var(estimate[is.finite(estimate)]), n_estimates = sum(is.finite(estimate)),
              d_rep_median = median(d, na.rm = TRUE), d_rep_q95 = unname(quantile(d, 0.95, na.rm = TRUE)), .groups = "drop") %>%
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
           level = level_of(analysis))
  use <- by_coef %>% filter(!is_intercept, !unstable_in_source)
  summ <- use %>% group_by(arm, level) %>%
    summarise(n_coefficients = n(), incomplete_coefficients = sum(n_estimates < M | !is.finite(b1)),
              IO_single = mean(J_single), IO_combined = mean(J_combined),
              I_mean_single = mean(I_single), I_mean_combined = mean(I_combined),
              max_d_single = max(d_single), max_d_combined = max(d_combined),
              term_max_d_single = if (all(is.na(d_single))) NA_character_ else paste(analysis[which.max(d_single)], term[which.max(d_single)]),
              share_d_above_band_q95 = mean(d_single > band_q95), share_d_below_band_q05 = mean(d_single < band_q05),
              sign_significance_agreement_single = mean(agree_single), sign_significance_agreement_combined = mean(agree_combined),
              coefficient_correlation_single = suppressWarnings(cor(b_src, b1)), .groups = "drop")
  # Replication calibration of max_k d_k: its distribution over the M replicates.
  maxd <- per_rep %>% semi_join(use %>% select(arm, analysis, term), by = c("arm", "analysis", "term")) %>%
    mutate(level = level_of(analysis)) %>%
    group_by(arm, level, rep) %>% summarise(max_d = max(d), .groups = "drop") %>%
    group_by(arm, level) %>% summarise(max_d_rep_median = median(max_d), max_d_rep_q95 = unname(quantile(max_d, 0.95, na.rm = TRUE)), .groups = "drop")
  n_unstable <- by_coef %>% filter(!is_intercept) %>% group_by(arm, level) %>%
    summarise(unstable_coefficients_excluded = sum(unstable_in_source), .groups = "drop")
  summ <- summ %>% left_join(maxd, by = c("arm", "level")) %>% left_join(n_unstable, by = c("arm", "level")) %>%
    mutate(n_replicates = M,
           across(-any_of(c("arm", "level", "n_coefficients", "incomplete_coefficients", "unstable_coefficients_excluded", "n_replicates")),
                  ~ replace(.x, incomplete_coefficients > 0L, NA)))
  list(by_coef = by_coef, summary = summ)
}

# One released file judged alone: its SEs are inflated by sqrt(r + 1) before testing significance (Raab et al. 2016).
single_file_checks <- function(src_c, syn_c, OUT, inventory) {
  d <- expand_grid(inventory, src_c) %>%
    left_join(syn_c, by = c("arm", "rep", "analysis", "term")) %>%
    filter(term != "(Intercept)", is.finite(se_src), se_src <= UNSTABLE_SE) %>%
    mutate(level = legacy_level(analysis), r = n / n_src,
           J = overlap_J(b_src - 1.96 * se_src, b_src + 1.96 * se_src, estimate - 1.96 * std_error, estimate + 1.96 * std_error),
           close = abs(estimate - b_src) / se_src < qnorm(0.525) * sqrt(1 + 1 / r),
           p_adj = 2 * pnorm(-abs(estimate / (std_error * sqrt(r + 1)))),
           agree = agree(b_src, p_src, estimate, p_adj))
  lv <- d %>% group_by(arm, rep, level) %>%
    summarise(io = mean(J), close = mean(close), agree = mean(agree), incomplete = any(!is.finite(estimate)), .groups = "drop") %>%
    mutate(across(c(io, close, agree), ~ replace(.x, incomplete, NA_real_)))
  checks <- bind_rows(
    lv %>% transmute(arm, rep, check = paste(level, "CI overlap > 0.5"), value = io, pass = is.finite(io) & io > .5),
    lv %>% transmute(arm, rep, check = paste(level, "share too close <= 50%"), value = close, pass = is.finite(close) & close <= .5),
    lv %>% transmute(arm, rep, check = paste(level, "sign+significance agreement >= 80%"), value = agree, pass = is.finite(agree) & agree >= .8))
  coverage <- inventory %>% rowwise() %>% mutate(value = {
    f <- file.path(OUT, "gen", rep, arm, "generation_summary.csv")
    g <- if (file.exists(f)) read_csv(f, show_col_types = FALSE, progress = FALSE) else NULL
    v <- if (is.null(g)) NA_real_ else g$value[g$metric == "share_numeric_rows_modelled"]
    if (length(v) == 1L) v else NA_real_
  }) %>% ungroup() %>% transmute(arm, rep, check = "coverage > 90%", value, pass = is.finite(value) & value > .9)
  bind_rows(checks, coverage) %>% arrange(arm, rep, check)
}

# ---- modes ---------------------------------------------------------------------

mode_source <- function(P, OUT) {
  dir.create(file.path(OUT, "source"), recursive = TRUE, showWarnings = FALSE)
  set.seed(SEED)
  message("Reading source")
  pt <- read_csv(file.path(P, "patients.csv"), show_col_types = FALSE) %>%
    transmute(pid = patient_id, gender = clean_chr(gender), age_band = clean_chr(age_band),
              race_group = clean_chr(race_group), insurance_group = clean_chr(insurance_group),
              copd = yes_no(copd), deceased = yes_no(deceased),
              n_encounters = pmax(as.integer(round(as.numeric(n_encounters))), 0L), n_labs = pmax(as.integer(round(as.numeric(n_labs))), 0L))
  lv <- lapply(setNames(COVS, COVS), function(v) sort(unique(pt[[v]])))
  ev <- read_csv(file.path(P, "events.csv"), show_col_types = FALSE,
                 col_select = c(patient_id, event_id, itemid, charttime, valuenum, flag)) %>%
    transmute(pid = patient_id, event_id, itemid = clean_chr(itemid),
              t = as.numeric(as.POSIXct(charttime, tz = "UTC")) / 3600,
              valuenum = suppressWarnings(as.numeric(valuenum)), flag) %>%
    filter(is.finite(valuenum), !is.na(t), pid %in% pt$pid)
  ranked <- ev %>% group_by(itemid) %>%
    summarise(n_rows = n(), n_patients = n_distinct(pid), mu = mean(valuenum), sd = sd(valuenum), .groups = "drop") %>%
    filter(n_patients >= MIN_PATIENTS, sd > 0)
  items <- ranked %>% slice_max(n_rows, n = TOP_K, with_ties = FALSE)
  gaps <- gap_quantiles(ev %>% filter(itemid %in% items$itemid) %>%
                          transmute(key = itemid, series = interaction(pid, itemid, drop = TRUE), t))
  labs <- prep_labs(ev %>% inner_join(pt %>% select(pid, all_of(LAB_COVS)), by = "pid"), items, c("t", "event_id"))
  message("Fitting source analyses")
  fl <- fit_labs(labs, items, lv)
  write_csv(fit_patient(pt, lv), file.path(OUT, "source", "patient_coefs.csv"))
  write_csv(fl$coefs, file.path(OUT, "source", "lab_coefs.csv"))
  write_csv(fl$varcomp, file.path(OUT, "source", "lab_varcomp.csv"))
  write_csv(items %>% select(itemid, n_rows, n_patients), file.path(OUT, "source", "lab_items.csv"))
  write_csv(fit_slopes(labs, items, lv), file.path(OUT, "source", "slope_coefs.csv"))
  write_csv(serial_acf(labs, labs %>% group_by(itemid) %>% summarise(var_z = var(z), .groups = "drop")),
            file.path(OUT, "source", "serial_acf.csv"))
  # New measures: labs ranked 11-20, held-out analyses, shape parts and validity references.
  items_next <- ranked %>% filter(!itemid %in% items$itemid) %>% slice_max(n_rows, n = TOP_K, with_ties = FALSE)
  labs_next <- prep_labs(ev %>% filter(itemid %in% items_next$itemid) %>%
                           inner_join(pt %>% select(pid, all_of(LAB_COVS)), by = "pid"), items_next, c("t", "event_id"))
  write_csv(bind_rows(held_patient(pt, lv), held_labs(labs, items, lv, items_next, labs_next)),
            file.path(OUT, "source", "held_coefs.csv"))
  shape <- shape_parts(labs, pt)
  write_csv(lab_pair_cor(shape$means, items$itemid), file.path(OUT, "source", "crosslab.csv"))
  meta <- read_chr(file.path(P, "events.csv"), c("patient_id", "itemid", "valuenum", "category", "fluid", "priority", "valueuom")) %>%
    filter(patient_id %in% pt$pid)
  meta_num <- suppressWarnings(as.numeric(meta$valuenum))
  ranges <- tibble(itemid = meta$itemid, v = meta_num) %>% filter(is.finite(v)) %>%
    group_by(itemid) %>% summarise(lo = min(v), hi = max(v), .groups = "drop")
  sets <- lapply(setNames(c("itemid", "category", "fluid", "priority", "valueuom"), c("itemid", "category", "fluid", "priority", "valueuom")),
                 function(v) unique(clean_chr(meta[[v]])))
  saveRDS(list(patients = pt, labs = labs, items = items, levels = lv, gaps = gaps,
               items_next = items_next, shape = shape, varcomp = fl$varcomp,
               validity = list(ranges = ranges, sets = sets)), file.path(OUT, "source", "source.rds"))
  message("Source done: ", paste(list.files(file.path(OUT, "source")), collapse = ", "))
}

mode_arm <- function(OUT, ARM, REP, arm_dir) {
  if (grepl("_", ARM)) stop("Invalid arm label")
  SP <- file.path(arm_dir, "synthetic_patients.csv"); SL <- file.path(arm_dir, "synthetic_labevents.csv")
  set.seed(SEED + as.integer(REP))
  src <- readRDS(file.path(OUT, "source", "source.rds"))
  D <- file.path(OUT, "reps", REP); dir.create(D, recursive = TRUE, showWarnings = FALSE)
  message("Scoring arm ", ARM)
  pm <- list(); trajectory <- tibble()
  if (ARM == "stage1") {
    sp <- read_csv(SP, show_col_types = FALSE) %>%
      transmute(pid = synthetic_patient_id, gender = clean_chr(gender), age_band = clean_chr(age_band),
                race_group = clean_chr(race_group), insurance_group = clean_chr(insurance_group),
                copd = yes_no(copd), deceased = yes_no(deceased),
                n_encounters = as.integer(n_encounters), n_labs = as.integer(n_labs))
    # glm silently drops NA rows; an overflowed count (NA) would shrink the cohort unnoticed.
    if (anyNA(sp$n_encounters) || anyNA(sp$n_labs)) stop("incomplete synthetic cohort: NA n_encounters/n_labs")
    write_csv(fit_patient(sp, src$levels), file.path(D, paste0(ARM, "_patient_coefs.csv")))
    pm[[length(pm) + 1L]] <- pmse_models(patient_stack(src$patients, sp, src$levels), PATIENT_LOGIT, PATIENT_CART, "patient")
  }
  sl <- read_csv(SL, show_col_types = FALSE,
                 col_select = c(synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index, itemid, valuenum, flag,
                                all_of(LAB_COVS), any_of("hours_since_series_start")))
  if (!"hours_since_series_start" %in% names(sl)) sl$hours_since_series_start <- NA_real_
  sl <- sl %>%
    transmute(pid = synthetic_patient_id, synthetic_lab_index, synthetic_labevent_id, itemid = clean_chr(itemid),
              valuenum = suppressWarnings(as.numeric(valuenum)), flag, copd = yes_no(copd),
              age_band = clean_chr(age_band), gender = clean_chr(gender),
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
  write_csv(bind_rows(tibble(level = character(), model = character(), pmse = double(), n = integer(), c = double(),
                             k_params = integer(), null_mean = double(), null_sd = double(), propensity_model = character()),
                      bind_rows(lapply(pm, `[[`, "pmse")), trajectory), file.path(D, paste0(ARM, "_pmse.csv")))
  write_csv(bind_rows(tibble(level = character(), model = character(), perm_pmse = double()),
                      bind_rows(lapply(pm, `[[`, "perm"))), file.path(D, paste0(ARM, "_pmse_perm.csv")))
  rm(sl)
  message("Scoring new measures")
  new_measures(src, D, ARM, arm_dir, labs, fl$varcomp, SP)
  message("Arm ", ARM, " done")
}

mode_summary <- function(OUT) {
  S <- file.path(OUT, "summary"); dir.create(S, showWarnings = FALSE)
  reps <- list.dirs(file.path(OUT, "reps"), recursive = FALSE, full.names = TRUE)
  rd <- function(pattern) bind_rows(lapply(reps, function(d) bind_rows(lapply(list.files(d, pattern, full.names = TRUE), function(f)
    read_csv(f, show_col_types = FALSE) %>%
      mutate(across(any_of(c("itemid", "lab_a", "lab_b")), as.character), rep = as.integer(basename(d)), arm = sub("_.*", "", basename(f)))))))
  src_c <- bind_rows(read_csv(file.path(OUT, "source", "patient_coefs.csv"), show_col_types = FALSE),
                     read_csv(file.path(OUT, "source", "lab_coefs.csv"), show_col_types = FALSE),
                     read_csv(file.path(OUT, "source", "slope_coefs.csv"), show_col_types = FALSE)) %>%
    rename(b_src = estimate, se_src = std_error, p_src = p_value, n_src = n)
  syn_c <- bind_rows(rd("_patient_coefs\\.csv$"), rd("_lab_coefs\\.csv$"), rd("_slope_coefs\\.csv$"))
  # File names retain arms whose coefficient files contain no fitted rows.
  arms <- unique(unlist(lapply(reps, function(d) sub("_.*", "", list.files(d, "_(patient|lab|slope|held)_coefs\\.csv$")))))
  inventory <- expand_grid(arm = arms, rep = as.integer(basename(reps)))
  message("Summarizing replicates")
  sm <- specific_summary(src_c, syn_c, legacy_level, inventory)
  write_csv(sm$by_coef, file.path(S, "specific_measures_by_coefficient.csv"))
  write_csv(sm$summary, file.path(S, "specific_measures_summary.csv"))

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

  # New summaries.
  write_csv(acf_error, file.path(S, "serial_acf_by_rep.csv"))
  held_src <- read_csv(file.path(OUT, "source", "held_coefs.csv"), show_col_types = FALSE) %>%
    rename(b_src = estimate, se_src = std_error, p_src = p_value, n_src = n)
  held <- specific_summary(held_src, rd("_held_coefs\\.csv$"), held_level, inventory)
  write_csv(held$by_coef, file.path(S, "held_measures_by_coefficient.csv"))
  write_csv(held$summary, file.path(S, "held_measures_summary.csv"))
  write_csv(rd("_shape\\.csv$") %>% group_by(arm, feature) %>%
              summarise(value_median = median(value, na.rm = TRUE), n_replicates = n_distinct(rep), .groups = "drop"),
            file.path(S, "shape_summary.csv"))
  write_csv(rd("_tables\\.csv$") %>% group_by(arm, var_a, var_b) %>%
              summarise(ratio_median = median(ratio, na.rm = TRUE), n_replicates = n_distinct(rep), .groups = "drop"),
            file.path(S, "tables_summary.csv"))
  write_csv(rd("_validity\\.csv$") %>% group_by(arm, check) %>%
              summarise(count_max = max(count), n_replicates = n_distinct(rep), .groups = "drop"),
            file.path(S, "validity_summary.csv"))
  write_csv(single_file_checks(src_c, syn_c, OUT, inventory), file.path(S, "single_file_summary.csv"))
  message("Summary written: ", paste(list.files(S), collapse = ", "))
}

main <- function(args) {
  mode <- if (length(args)) args[1L] else ""
  if (mode == "source" && length(args) == 3L) mode_source(args[2L], args[3L])
  else if (mode == "arm" && length(args) == 5L) mode_arm(args[2L], args[3L], args[4L], args[5L])
  else if (mode == "summary" && length(args) == 2L) mode_summary(args[2L])
  else stop("Usage: score.R source <prepared_dir> <U> | arm <U> <arm> <rep> <arm_dir> | summary <U>")
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
