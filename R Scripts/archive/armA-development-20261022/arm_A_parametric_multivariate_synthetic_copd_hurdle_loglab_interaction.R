################################################################################
# ARM A: PARAMETRIC / SEQUENTIAL CONDITIONAL SYNTHETIC COPD DATA GENERATOR
#
# Purpose:
#   Generate a larger synthetic COPD cohort from the de-identified data using a
#   transparent multivariate sequential simulation model.
#
# Core idea:
#   We do NOT simulate variables independently. Instead, we simulate a full
#   patient profile in clinically meaningful order:
#
#     demographics -> insurance/context -> COPD -> encounters -> death -> labs
#
#   This preserves associations better than univariate sampling.
#
# Inputs:
#   02_patient_summary_baseline.csv
#   04_baseline_deidentified_release.csv
#
# Outputs:
#   synthetic_A_parametric_patients.csv
#   synthetic_A_parametric_labevents.csv
#   validation_A_distribution_summary.csv
#   validation_A_regression_coefficients.csv
#   validation_A_correlation_summary.csv
#   validation_A_privacy_noncopying.csv
#
# Notes:
#   - This is Arm A only.
#   - Arms B and C should be implemented independently from the same input files.
#   - This script preserves repeated-measures structure by generating a synthetic
#     number of lab events per patient and then generating event-level rows.
################################################################################

# ---------------------------- USER SETTINGS ---------------------------------- #

# Revised for larger inputs and reruns.
# Usage examples:
#   Rscript arm_A_parametric_multivariate_synthetic_copd_revised.R \
#     /path/to/02_patient_summary_baseline.csv \
#     /path/to/04_baseline_deidentified_release.csv \
#     /path/to/synthetic_arm_A_outputs \
#     auto
#
# The fourth argument may be a number, or "auto" to generate 10 times the
# number of source patients. Environment variables with the same names below
# also work and are overridden by command-line arguments.

args <- commandArgs(trailingOnly = TRUE)

get_arg_or_env <- function(i, env_name, default = NA_character_) {
  if (length(args) >= i && nzchar(args[[i]])) return(args[[i]])
  val <- Sys.getenv(env_name, unset = default)
  val
}

BASE_PATH <- normalizePath(
  get_arg_or_env(5, "BASE_PATH", getwd()),
  mustWork = FALSE
)

INPUT_PATIENT_FILE <- normalizePath(
  get_arg_or_env(1, "INPUT_PATIENT_FILE", file.path(BASE_PATH, "02_patient_summary_baseline.csv")),
  mustWork = FALSE
)
INPUT_EVENT_FILE <- normalizePath(
  get_arg_or_env(2, "INPUT_EVENT_FILE", file.path(BASE_PATH, "04_baseline_deidentified_release.csv")),
  mustWork = FALSE
)

OUTPUT_DIR <- normalizePath(
  get_arg_or_env(3, "OUTPUT_DIR", file.path(dirname(INPUT_PATIENT_FILE), "synthetic_arm_A_outputs")),
  mustWork = FALSE
)

SYNTHETIC_N_PATIENTS_SETTING <- get_arg_or_env(4, "SYNTHETIC_N_PATIENTS", "auto")
SEED <- as.integer(Sys.getenv("SEED", unset = "20260507"))

# Event-level generation can be very large. For a large source cohort, the full
# 10x event table may contain many millions of rows. Use MAX_SYNTHETIC_EVENT_ROWS
# during testing, then set it to Inf for the final full run.
GENERATE_EVENT_LEVEL <- tolower(Sys.getenv("GENERATE_EVENT_LEVEL", unset = "TRUE")) %in% c("true", "t", "1", "yes", "y")
MAX_SYNTHETIC_EVENT_ROWS <- suppressWarnings(as.numeric(Sys.getenv("MAX_SYNTHETIC_EVENT_ROWS", unset = "Inf")))

# Small smoothing amount for discrete conditional sampling.
LAPLACE_ALPHA <- as.numeric(Sys.getenv("LAPLACE_ALPHA", unset = "0.5"))

if (!file.exists(INPUT_PATIENT_FILE)) stop("INPUT_PATIENT_FILE not found: ", INPUT_PATIENT_FILE)
if (!file.exists(INPUT_EVENT_FILE)) stop("INPUT_EVENT_FILE not found: ", INPUT_EVENT_FILE)

# ---------------------------- PACKAGE SETUP ---------------------------------- #

required_packages <- c(
  "dplyr", "tidyr", "readr", "tibble", "stringr", "purrr",
  "MASS", "nnet", "pROC", "pscl"
)

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

install_if_missing(required_packages)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(purrr)
  library(MASS)
  library(nnet)
  library(pROC)
})

set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------- HELPER FUNCTIONS -------------------------------- #

clean_chr <- function(x) {
  x <- as.character(x)
  x[is.na(x) | stringr::str_trim(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"
  x
}

make_age_group_k5 <- function(age_band_public) {
  x <- clean_chr(age_band_public)
  dplyr::case_when(
    x %in% c("18-44", "0-17", "30-39", "40-49") ~ "Under 50",
    x %in% c("45-64", "50-59", "60-69", "65-79", "70-79") ~ "50-79",
    x %in% c("80-89", "90+", "80+", "90") ~ "80+",
    TRUE ~ "Unknown"
  )
}

normalize_yes_no <- function(x) {
  x <- tolower(clean_chr(x))
  dplyr::case_when(
    x %in% c("yes", "y", "1", "true", "t", "positive") ~ "Yes",
    x %in% c("no", "n", "0", "false", "f", "negative") ~ "No",
    TRUE ~ "Unknown"
  )
}

safe_factor <- function(x) {
  factor(clean_chr(x))
}

sample_categorical <- function(probs, n = 1) {
  probs <- probs[is.finite(probs) & !is.na(probs)]
  if (length(probs) == 0 || sum(probs) <= 0) {
    stop("No valid probabilities supplied.")
  }
  probs <- probs / sum(probs)
  sample(names(probs), size = n, replace = TRUE, prob = probs)
}

# Empirical multinomial sampler with optional conditioning and Laplace smoothing.
# This is robust for small cells and preserves empirical multivariate structure.
fit_conditional_sampler <- function(df, target, predictors = character(0), alpha = 0.5) {
  dat <- df %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(c(target, predictors)), clean_chr))

  target_levels <- sort(unique(dat[[target]]))
  global_counts <- table(dat[[target]])
  global_probs <- (global_counts + alpha) / sum(global_counts + alpha)

  if (length(predictors) == 0) {
    return(function(newdata) {
      sample_categorical(global_probs, nrow(newdata))
    })
  }

  group_counts <- dat %>%
    dplyr::count(dplyr::across(dplyr::all_of(c(predictors, target))), name = "n")

  return(function(newdata) {
    newdata <- newdata %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(predictors), clean_chr))

    out <- character(nrow(newdata))

    for (i in seq_len(nrow(newdata))) {
      filt <- rep(TRUE, nrow(group_counts))
      for (p in predictors) {
        filt <- filt & group_counts[[p]] == newdata[[p]][i]
      }

      sub <- group_counts[filt, , drop = FALSE]

      if (nrow(sub) == 0) {
        probs <- global_probs
      } else {
        counts <- setNames(rep(0, length(target_levels)), target_levels)
        counts[as.character(sub[[target]])] <- sub$n
        probs <- (counts + alpha) / sum(counts + alpha)
      }

      out[i] <- sample_categorical(probs, 1)
    }

    out
  })
}

safe_binary_glm <- function(formula, data) {
  out <- tryCatch(
    glm(formula, data = data, family = binomial()),
    error = function(e) NULL
  )
  out
}

predict_binary_prob <- function(model, newdata, fallback_prob) {
  if (is.null(model)) {
    return(rep(fallback_prob, nrow(newdata)))
  }
  p <- suppressWarnings(tryCatch(
    predict(model, newdata = newdata, type = "response"),
    error = function(e) rep(fallback_prob, nrow(newdata))
  ))
  p <- pmin(pmax(as.numeric(p), 0.001), 0.999)
  p
}

# Experimental encounter hurdle: logit occurrence and zero-truncated NB counts.
fit_encounter_hurdle <- function(formula, data) {
  m <- pscl::hurdle(formula, data=data, dist='negbin', zero.dist='binomial', link='logit')
  stopifnot(isTRUE(m$converged), all(is.finite(coef(m))),
            all(is.finite(vcov(m))), all(diag(vcov(m))>0),
            length(m$theta)==1, is.finite(m$theta), m$theta>0)
  m
}
hurdle_parameters <- function(model, newdata) {
  mu <- as.numeric(predict(model,newdata=newdata,type='count'))
  p_positive <- 1-as.numeric(predict(model,newdata=newdata,type='prob',at=0:1)[,1])
  theta <- as.numeric(model$theta)
  stopifnot(length(mu)==nrow(newdata),length(p_positive)==length(mu),
            all(is.finite(mu)),all(mu>0),all(is.finite(p_positive)),
            all(p_positive>=0 & p_positive<=1),is.finite(theta),theta>0)
  list(mu=mu,p_positive=p_positive,theta=theta)
}
draw_hurdle_counts <- function(mu,p_positive,theta) {
  stopifnot(length(mu)==length(p_positive),all(is.finite(mu)),all(mu>0),
            all(is.finite(p_positive)),all(p_positive>=0 & p_positive<=1),
            length(theta)==1,is.finite(theta),theta>0)
  out <- numeric(length(mu)); positive <- which(runif(length(mu))<p_positive)
  if(length(positive)) {
    # Inverse survival form avoids cancellation when NB probability at zero is near 1.
    log_survival <- pnbinom(0,mu=mu[positive],size=theta,lower.tail=FALSE,log.p=TRUE)
    out[positive] <- qnbinom(log(runif(length(positive)))+log_survival,
                            mu=mu[positive],size=theta,lower.tail=FALSE,log.p=TRUE)
    stopifnot(all(is.finite(out[positive])),all(out[positive]>=1))
  }
  stopifnot(all(out==floor(out)),all(out>=0));out
}
simulate_encounter_hurdle <- function(model,newdata) {
  pars <- hurdle_parameters(model,newdata)
  draw_hurdle_counts(pars$mu,pars$p_positive,pars$theta)
}

safe_nb_model <- function(formula, data) {
  out <- tryCatch(
    MASS::glm.nb(formula, data = data),
    error = function(e) NULL,
    warning = function(w) {
      suppressWarnings(tryCatch(MASS::glm.nb(formula, data = data), error = function(e) NULL))
    }
  )
  out
}

predict_count_mu <- function(model, newdata, fallback_mu) {
  if (is.null(model)) {
    return(rep(fallback_mu, nrow(newdata)))
  }
  mu <- suppressWarnings(tryCatch(
    predict(model, newdata = newdata, type = "response"),
    error = function(e) rep(fallback_mu, nrow(newdata))
  ))
  mu <- pmax(as.numeric(mu), 0.01)
  mu
}

simulate_nb_from_model <- function(model, newdata, fallback_values) {
  fallback_values <- as.numeric(fallback_values)
  fallback_mu <- mean(fallback_values, na.rm = TRUE)
  if (!is.finite(fallback_mu)) fallback_mu <- 1

  mu <- predict_count_mu(model, newdata, fallback_mu)

  if (!is.null(model) && !is.null(model$theta) && is.finite(model$theta)) {
    out <- rnbinom(length(mu), mu = mu, size = model$theta)
  } else {
    # fallback: estimate overdispersion by method of moments
    m <- mean(fallback_values, na.rm = TRUE)
    v <- var(fallback_values, na.rm = TRUE)
    if (is.finite(v) && v > m && m > 0) {
      size <- m^2 / (v - m)
      out <- rnbinom(length(mu), mu = mu, size = size)
    } else {
      out <- rpois(length(mu), lambda = mu)
    }
  }

  pmax(as.integer(round(out)), 0L)
}

winsorize <- function(x, probs = c(0.005, 0.995)) {
  x_num <- suppressWarnings(as.numeric(x))
  q <- quantile(x_num, probs = probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x_num, q[1]), q[2])
}

safe_auc <- function(y, p) {
  y <- normalize_yes_no(y)
  if (length(unique(y[y != "Unknown"])) < 2) return(NA_real_)
  y_bin <- ifelse(y == "Yes", 1, 0)
  as.numeric(tryCatch(pROC::auc(y_bin, p), error = function(e) NA_real_))
}

js_divergence_numeric <- function(x, y, bins = 30) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  if (length(x) < 5 || length(y) < 5) return(NA_real_)

  rng <- range(c(x, y), na.rm = TRUE)
  if (!all(is.finite(rng)) || rng[1] == rng[2]) return(0)

  brks <- seq(rng[1], rng[2], length.out = bins + 1)
  hx <- hist(x, breaks = brks, plot = FALSE)$counts
  hy <- hist(y, breaks = brks, plot = FALSE)$counts

  px <- hx / sum(hx)
  py <- hy / sum(hy)
  m <- 0.5 * (px + py)

  kld <- function(p, q) {
    idx <- p > 0 & q > 0
    sum(p[idx] * log2(p[idx] / q[idx]))
  }

  0.5 * kld(px, m) + 0.5 * kld(py, m)
}

# Simple mixed-type distance for non-copying evaluation.
# Categorical mismatch = 1, numeric scaled absolute difference.
mixed_distance_to_source <- function(syn_df, src_df, vars, max_syn_eval = 1000) {
  set.seed(SEED + 99)

  syn_eval <- syn_df
  if (nrow(syn_eval) > max_syn_eval) {
    syn_eval <- syn_eval[sample(seq_len(nrow(syn_eval)), max_syn_eval), , drop = FALSE]
  }

  src_eval <- src_df

  numeric_vars <- vars[vapply(src_eval[vars], is.numeric, logical(1))]
  cat_vars <- setdiff(vars, numeric_vars)

  src_scaled <- src_eval
  syn_scaled <- syn_eval

  for (v in numeric_vars) {
    s <- sd(src_eval[[v]], na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    src_scaled[[v]] <- src_eval[[v]] / s
    syn_scaled[[v]] <- syn_eval[[v]] / s
  }

  nn <- numeric(nrow(syn_scaled))

  for (i in seq_len(nrow(syn_scaled))) {
    d <- rep(0, nrow(src_scaled))
    for (v in numeric_vars) {
      d <- d + abs(src_scaled[[v]] - syn_scaled[[v]][i])
    }
    for (v in cat_vars) {
      d <- d + as.numeric(clean_chr(src_scaled[[v]]) != clean_chr(syn_scaled[[v]][i]))
    }
    nn[i] <- min(d, na.rm = TRUE)
  }

  nn
}

# ---------------------------- READ INPUTS ------------------------------------ #

patient_df <- readr::read_csv(INPUT_PATIENT_FILE, show_col_types = FALSE) %>%
  dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>%
  dplyr::mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public),
    race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse),
    insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown",
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    n_encounters = pmax(as.integer(round(suppressWarnings(as.numeric(n_encounters)))), 0L),
    n_labs = pmax(as.integer(round(suppressWarnings(as.numeric(n_labs)))), 0L),
    n_rows_patient = pmax(as.integer(round(suppressWarnings(as.numeric(n_rows_patient)))), 0L)
  )

if (tolower(SYNTHETIC_N_PATIENTS_SETTING) %in% c("auto", "10x", "tenx")) {
  SYNTHETIC_N_PATIENTS <- 10L * nrow(patient_df)
} else {
  SYNTHETIC_N_PATIENTS <- as.integer(SYNTHETIC_N_PATIENTS_SETTING)
}
if (!is.finite(SYNTHETIC_N_PATIENTS) || SYNTHETIC_N_PATIENTS <= 0) {
  stop("SYNTHETIC_N_PATIENTS must be a positive integer or 'auto'.")
}

event_df <- readr::read_csv(INPUT_EVENT_FILE, show_col_types = FALSE) %>%
  dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>%
  dplyr::mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public),
    race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse),
    insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown",
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    itemid = clean_chr(itemid),
    fluid = clean_chr(fluid),
    category = clean_chr(category),
    priority = clean_chr(priority),
    flag = clean_chr(flag),
    valueuom = clean_chr(valueuom),
    valuenum = suppressWarnings(as.numeric(valuenum)),
    ref_range_lower = suppressWarnings(as.numeric(ref_range_lower)),
    ref_range_upper = suppressWarnings(as.numeric(ref_range_upper))
  )

message("Source patients: ", nrow(patient_df))
message("Source event rows: ", nrow(event_df))
message("Synthetic patients requested: ", SYNTHETIC_N_PATIENTS)

# ------------------------ FIT ARM A PATIENT MODELS --------------------------- #

# Sequential order:
# gender -> age -> race -> insurance -> COPD -> encounters -> death -> labs

gender_sampler <- fit_conditional_sampler(patient_df, "gender_public", predictors = character(0), alpha = LAPLACE_ALPHA)
age_sampler <- fit_conditional_sampler(patient_df, "age_group_k5", predictors = "gender_public", alpha = LAPLACE_ALPHA)
race_sampler <- fit_conditional_sampler(patient_df, "race_group_k5", predictors = c("gender_public", "age_group_k5"), alpha = LAPLACE_ALPHA)
insurance_sampler <- fit_conditional_sampler(patient_df, "insurance_group", predictors = c("gender_public", "age_group_k5", "race_group_k5"), alpha = LAPLACE_ALPHA)

patient_model_df <- patient_df %>%
  dplyr::mutate(
    copd_binary = ifelse(copd_public == "Yes", 1, 0),
    death_binary = ifelse(deceased_public == "Yes", 1, 0),
    gender_public = factor(gender_public),
    age_group_k5 = factor(age_group_k5),
    race_group_k5 = factor(race_group_k5),
    insurance_group = factor(insurance_group)
  )

copd_model <- safe_binary_glm(
  copd_binary ~ gender_public + age_group_k5 + race_group_k5 + insurance_group,
  patient_model_df
)

death_model <- safe_binary_glm(
  death_binary ~ copd_binary + gender_public + age_group_k5 + race_group_k5 + n_encounters,
  patient_model_df
)

enc_model <- fit_encounter_hurdle(
  n_encounters ~ copd_binary + gender_public + age_group_k5 + race_group_k5 + insurance_group,
  patient_model_df
)

# Experimental lab predictor: separate log1p encounter slopes by COPD status.
lab_model <- safe_nb_model(
  n_labs ~ copd_binary * log1p(n_encounters) + death_binary + gender_public + age_group_k5 + race_group_k5 + insurance_group,
  patient_model_df
)

# ------------------------ GENERATE SYNTHETIC PATIENTS ------------------------ #

syn_pat <- tibble::tibble(synthetic_patient_id = sprintf("SYNPT_%07d", seq_len(SYNTHETIC_N_PATIENTS)))

syn_pat$gender_public <- gender_sampler(syn_pat)
syn_pat$age_group_k5 <- age_sampler(syn_pat)
syn_pat$race_group_k5 <- race_sampler(syn_pat)
syn_pat$insurance_group <- insurance_sampler(syn_pat)

# Align factor levels for prediction
pred_pat <- syn_pat %>%
  dplyr::mutate(
    gender_public = factor(gender_public, levels = levels(patient_model_df$gender_public)),
    age_group_k5 = factor(age_group_k5, levels = levels(patient_model_df$age_group_k5)),
    race_group_k5 = factor(race_group_k5, levels = levels(patient_model_df$race_group_k5)),
    insurance_group = factor(insurance_group, levels = levels(patient_model_df$insurance_group))
  )

fallback_copd <- mean(patient_model_df$copd_binary, na.rm = TRUE)
p_copd <- predict_binary_prob(copd_model, pred_pat, fallback_copd)
syn_pat$copd_public <- ifelse(rbinom(SYNTHETIC_N_PATIENTS, 1, p_copd) == 1, "Yes", "No")
syn_pat$copd_prob_armA <- p_copd

pred_pat$copd_binary <- ifelse(syn_pat$copd_public == "Yes", 1, 0)

# Simulate encounters before death because death model can use encounter burden.
syn_pat$n_encounters <- simulate_encounter_hurdle(enc_model, pred_pat)
pred_pat$n_encounters <- syn_pat$n_encounters

fallback_death <- mean(patient_model_df$death_binary, na.rm = TRUE)
p_death <- predict_binary_prob(death_model, pred_pat, fallback_death)
syn_pat$deceased_public <- ifelse(rbinom(SYNTHETIC_N_PATIENTS, 1, p_death) == 1, "Yes", "No")
syn_pat$death_prob_armA <- p_death

pred_pat$death_binary <- ifelse(syn_pat$deceased_public == "Yes", 1, 0)

syn_pat$n_labs <- simulate_nb_from_model(lab_model, pred_pat, patient_model_df$n_labs)
syn_pat$n_rows_patient <- syn_pat$n_labs

# Create banded count variables for consistency with previous reports.
syn_pat <- syn_pat %>%
  dplyr::mutate(
    n_encounters_band_synthetic = dplyr::case_when(
      n_encounters <= 1 ~ "0-1",
      n_encounters <= 10 ~ "2-10",
      n_encounters <= 50 ~ "11-50",
      TRUE ~ "51+"
    ),
    n_labs_band_synthetic = dplyr::case_when(
      n_labs <= 10 ~ "0-10",
      n_labs <= 100 ~ "11-100",
      n_labs <= 500 ~ "101-500",
      TRUE ~ "501+"
    )
  )

readr::write_csv(syn_pat, file.path(OUTPUT_DIR, "synthetic_A_parametric_patients.csv"))

# ------------------------ FIT EVENT-LEVEL CONDITIONAL SAMPLERS ---------------- #

# These models synthesize repeated lab-event rows conditional on the synthetic
# patient's generated profile. The continuous variables use group-level Gaussian
# noise centered around empirical item-level means, which preserves lab-specific
# distributions while generating non-identical values.

if (GENERATE_EVENT_LEVEL) {

  total_events <- sum(syn_pat$n_labs, na.rm = TRUE)
  if (is.finite(MAX_SYNTHETIC_EVENT_ROWS)) {
    total_events_to_generate <- min(total_events, MAX_SYNTHETIC_EVENT_ROWS)
    # downscale event counts proportionally for testing if capped
    scale_factor <- total_events_to_generate / total_events
    syn_pat <- syn_pat %>%
      dplyr::mutate(n_labs_for_events = rbinom(dplyr::n(), size = n_labs, prob = scale_factor))
  } else {
    syn_pat <- syn_pat %>% dplyr::mutate(n_labs_for_events = n_labs)
    total_events_to_generate <- total_events
  }

  message("Synthetic event rows to generate: ", total_events_to_generate)

  event_category_sampler <- fit_conditional_sampler(
    event_df, "category",
    predictors = c("copd_public", "age_group_k5"),
    alpha = LAPLACE_ALPHA
  )

  event_fluid_sampler <- fit_conditional_sampler(
    event_df, "fluid",
    predictors = c("category"),
    alpha = LAPLACE_ALPHA
  )

  event_item_sampler <- fit_conditional_sampler(
    event_df, "itemid",
    predictors = c("category", "fluid"),
    alpha = LAPLACE_ALPHA
  )

  event_priority_sampler <- fit_conditional_sampler(
    event_df, "priority",
    predictors = c("itemid", "copd_public"),
    alpha = LAPLACE_ALPHA
  )

  event_flag_sampler <- fit_conditional_sampler(
    event_df, "flag",
    predictors = c("itemid", "copd_public"),
    alpha = LAPLACE_ALPHA
  )

  event_uom_sampler <- fit_conditional_sampler(
    event_df, "valueuom",
    predictors = c("itemid"),
    alpha = LAPLACE_ALPHA
  )

  # Item-level continuous summaries. Use fallback to category-level/global if sparse.
  global_cont <- event_df %>%
    dplyr::summarise(
      valuenum_mean = mean(valuenum, na.rm = TRUE),
      valuenum_sd = sd(valuenum, na.rm = TRUE),
      lower_mean = mean(ref_range_lower, na.rm = TRUE),
      lower_sd = sd(ref_range_lower, na.rm = TRUE),
      upper_mean = mean(ref_range_upper, na.rm = TRUE),
      upper_sd = sd(ref_range_upper, na.rm = TRUE)
    )

  item_cont <- event_df %>%
    dplyr::group_by(itemid) %>%
    dplyr::summarise(
      valuenum_mean = mean(valuenum, na.rm = TRUE),
      valuenum_sd = sd(valuenum, na.rm = TRUE),
      lower_mean = mean(ref_range_lower, na.rm = TRUE),
      lower_sd = sd(ref_range_lower, na.rm = TRUE),
      upper_mean = mean(ref_range_upper, na.rm = TRUE),
      upper_sd = sd(ref_range_upper, na.rm = TRUE),
      n_item = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      valuenum_sd = ifelse(!is.finite(valuenum_sd) | valuenum_sd == 0, global_cont$valuenum_sd, valuenum_sd),
      lower_sd = ifelse(!is.finite(lower_sd) | lower_sd == 0, global_cont$lower_sd, lower_sd),
      upper_sd = ifelse(!is.finite(upper_sd) | upper_sd == 0, global_cont$upper_sd, upper_sd),
      valuenum_mean = ifelse(!is.finite(valuenum_mean), global_cont$valuenum_mean, valuenum_mean),
      lower_mean = ifelse(!is.finite(lower_mean), global_cont$lower_mean, lower_mean),
      upper_mean = ifelse(!is.finite(upper_mean), global_cont$upper_mean, upper_mean)
    )

  # Create event skeleton.
  event_skeleton <- syn_pat %>%
    dplyr::select(
      synthetic_patient_id, gender_public, age_group_k5, race_group_k5,
      insurance_group, copd_public, deceased_public, n_encounters, n_labs_for_events
    ) %>%
    tidyr::uncount(weights = n_labs_for_events, .id = "synthetic_lab_index") %>%
    dplyr::mutate(synthetic_labevent_id = sprintf("SYNEVT_%010d", dplyr::row_number()))

  # Sequential event synthesis.
  event_skeleton$category <- event_category_sampler(event_skeleton)
  event_skeleton$fluid <- event_fluid_sampler(event_skeleton)
  event_skeleton$itemid <- event_item_sampler(event_skeleton)
  event_skeleton$priority <- event_priority_sampler(event_skeleton)
  event_skeleton$flag <- event_flag_sampler(event_skeleton)
  event_skeleton$valueuom <- event_uom_sampler(event_skeleton)

  syn_events <- event_skeleton %>%
    dplyr::left_join(item_cont, by = "itemid") %>%
    dplyr::mutate(
      valuenum = rnorm(dplyr::n(), mean = valuenum_mean, sd = pmax(valuenum_sd, 1e-6)),
      ref_range_lower = rnorm(dplyr::n(), mean = lower_mean, sd = pmax(lower_sd, 1e-6)),
      ref_range_upper = rnorm(dplyr::n(), mean = upper_mean, sd = pmax(upper_sd, 1e-6))
    )

  # Keep numeric values in plausible empirical source ranges.
  syn_events$valuenum <- pmin(pmax(syn_events$valuenum, min(event_df$valuenum, na.rm = TRUE)), max(event_df$valuenum, na.rm = TRUE))
  syn_events$ref_range_lower <- pmin(pmax(syn_events$ref_range_lower, min(event_df$ref_range_lower, na.rm = TRUE)), max(event_df$ref_range_lower, na.rm = TRUE))
  syn_events$ref_range_upper <- pmin(pmax(syn_events$ref_range_upper, min(event_df$ref_range_upper, na.rm = TRUE)), max(event_df$ref_range_upper, na.rm = TRUE))

  syn_events <- syn_events %>%
    dplyr::select(
      synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index,
      gender_public, age_group_k5, race_group_k5, insurance_group,
      copd_public, deceased_public, n_encounters,
      itemid, category, fluid, priority, flag, valueuom,
      valuenum, ref_range_lower, ref_range_upper
    )

  readr::write_csv(syn_events, file.path(OUTPUT_DIR, "synthetic_A_parametric_labevents.csv"))

} else {
  syn_events <- tibble::tibble()
}

# ---------------------------- VALIDATION: DISTRIBUTIONS ---------------------- #

cat_vars <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
num_vars <- c("n_encounters", "n_labs", "n_rows_patient")

dist_cat <- purrr::map_dfr(cat_vars, function(v) {
  src <- patient_df %>% dplyr::count(.data[[v]], name = "source_n") %>% dplyr::rename(level = 1)
  syn <- syn_pat %>% dplyr::count(.data[[v]], name = "synthetic_n") %>% dplyr::rename(level = 1)

  dplyr::full_join(src, syn, by = "level") %>%
    dplyr::mutate(
      variable = v,
      source_n = ifelse(is.na(source_n), 0, source_n),
      synthetic_n = ifelse(is.na(synthetic_n), 0, synthetic_n),
      source_pct = source_n / sum(source_n),
      synthetic_pct = synthetic_n / sum(synthetic_n),
      abs_pct_diff = abs(source_pct - synthetic_pct)
    ) %>%
    dplyr::select(variable, level, source_n, synthetic_n, source_pct, synthetic_pct, abs_pct_diff)
})

dist_num <- purrr::map_dfr(num_vars, function(v) {
  tibble::tibble(
    variable = v,
    source_mean = mean(patient_df[[v]], na.rm = TRUE),
    synthetic_mean = mean(syn_pat[[v]], na.rm = TRUE),
    source_sd = sd(patient_df[[v]], na.rm = TRUE),
    synthetic_sd = sd(syn_pat[[v]], na.rm = TRUE),
    mean_diff = synthetic_mean - source_mean,
    js_divergence = js_divergence_numeric(patient_df[[v]], syn_pat[[v]])
  )
})

readr::write_csv(dist_cat, file.path(OUTPUT_DIR, "validation_A_distribution_categorical.csv"))
readr::write_csv(dist_num, file.path(OUTPUT_DIR, "validation_A_distribution_numeric.csv"))

# ---------------------------- VALIDATION: REGRESSION ------------------------- #

fit_copd_regression <- function(df) {
  dat <- df %>%
    dplyr::mutate(
      copd_binary = ifelse(copd_public == "Yes", 1, 0),
      gender_public = factor(gender_public),
      age_group_k5 = factor(age_group_k5),
      race_group_k5 = factor(race_group_k5),
      insurance_group = factor(insurance_group)
    )

  mod <- glm(
    copd_binary ~ gender_public + age_group_k5 + race_group_k5 + insurance_group + n_encounters + n_labs,
    data = dat,
    family = binomial()
  )

  pred <- predict(mod, type = "response")
  coefs <- as.data.frame(summary(mod)$coefficients)
  coefs$term <- rownames(coefs)
  rownames(coefs) <- NULL

  coefs %>%
    dplyr::rename(
      estimate = Estimate,
      std_error = `Std. Error`,
      statistic = `z value`,
      p_value = `Pr(>|z|)`
    ) %>%
    dplyr::mutate(
      odds_ratio = exp(estimate),
      auc = safe_auc(dat$copd_public, pred)
    )
}

source_reg <- fit_copd_regression(patient_df) %>% dplyr::mutate(dataset = "source_deidentified")
syn_reg <- fit_copd_regression(syn_pat) %>% dplyr::mutate(dataset = "synthetic_A_parametric")

reg_out <- dplyr::bind_rows(source_reg, syn_reg) %>%
  dplyr::select(dataset, term, estimate, std_error, statistic, p_value, odds_ratio, auc)

reg_compare <- source_reg %>%
  dplyr::select(term, source_estimate = estimate, source_or = odds_ratio) %>%
  dplyr::left_join(
    syn_reg %>% dplyr::select(term, synthetic_estimate = estimate, synthetic_or = odds_ratio),
    by = "term"
  ) %>%
  dplyr::mutate(
    estimate_difference = synthetic_estimate - source_estimate,
    or_ratio = synthetic_or / source_or
  )

readr::write_csv(reg_out, file.path(OUTPUT_DIR, "validation_A_regression_coefficients_long.csv"))
readr::write_csv(reg_compare, file.path(OUTPUT_DIR, "validation_A_regression_coefficients_comparison.csv"))

# ---------------------------- VALIDATION: CORRELATION ------------------------ #

corr_vars <- c("n_encounters", "n_labs", "n_rows_patient")
src_corr <- cor(patient_df[corr_vars], use = "pairwise.complete.obs")
syn_corr <- cor(syn_pat[corr_vars], use = "pairwise.complete.obs")
corr_diff <- syn_corr - src_corr

corr_summary <- tibble::tibble(
  metric = c("frobenius_norm_corr_difference", "max_abs_corr_difference"),
  value = c(
    sqrt(sum(corr_diff^2, na.rm = TRUE)),
    max(abs(corr_diff), na.rm = TRUE)
  )
)

readr::write_csv(as.data.frame(src_corr), file.path(OUTPUT_DIR, "validation_A_source_correlation_matrix.csv"))
readr::write_csv(as.data.frame(syn_corr), file.path(OUTPUT_DIR, "validation_A_synthetic_correlation_matrix.csv"))
readr::write_csv(corr_summary, file.path(OUTPUT_DIR, "validation_A_correlation_summary.csv"))

# ---------------------------- VALIDATION: NON-COPYING ------------------------ #

copy_vars <- c(
  "gender_public", "age_group_k5", "race_group_k5", "insurance_group",
  "copd_public", "deceased_public", "n_encounters", "n_labs"
)

src_keys <- patient_df %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(copy_vars), as.character)) %>%
  tidyr::unite("profile_key", dplyr::all_of(copy_vars), sep = "||", remove = FALSE) %>%
  dplyr::pull(profile_key)

syn_keys <- syn_pat %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(copy_vars), as.character)) %>%
  tidyr::unite("profile_key", dplyr::all_of(copy_vars), sep = "||", remove = FALSE) %>%
  dplyr::pull(profile_key)

exact_profile_match_rate <- mean(syn_keys %in% src_keys)

nn_dist <- mixed_distance_to_source(
  syn_df = syn_pat,
  src_df = patient_df,
  vars = copy_vars,
  max_syn_eval = 1000
)

privacy_noncopy <- tibble::tibble(
  metric = c(
    "synthetic_n",
    "source_n",
    "exact_profile_match_rate_on_selected_variables",
    "nearest_neighbor_distance_median_sample1000",
    "nearest_neighbor_distance_p05_sample1000",
    "nearest_neighbor_distance_min_sample1000"
  ),
  value = c(
    nrow(syn_pat),
    nrow(patient_df),
    exact_profile_match_rate,
    median(nn_dist, na.rm = TRUE),
    quantile(nn_dist, 0.05, na.rm = TRUE),
    min(nn_dist, na.rm = TRUE)
  )
)

readr::write_csv(privacy_noncopy, file.path(OUTPUT_DIR, "validation_A_privacy_noncopying.csv"))















# ===================== SOURCE VS SYNTHETIC ARM A PLOTS ===================== #

library(dplyr)
library(readr)
library(ggplot2)
library(tidyr)
library(stringr)
library(forcats)
library(patchwork)

# ------------------------- FILE PATHS -------------------------------------- #

# Reuse the configured input/output paths from the generation section above.
SOURCE_PATIENT_FILE   <- INPUT_PATIENT_FILE
SOURCE_EVENT_FILE     <- INPUT_EVENT_FILE

SYNTH_PATIENT_FILE    <- file.path(OUTPUT_DIR, "synthetic_A_parametric_patients.csv")
SYNTH_EVENT_FILE      <- file.path(OUTPUT_DIR, "synthetic_A_parametric_labevents.csv")

FIGURE_OUTPUT_DIR <- file.path(OUTPUT_DIR, "figures_source_vs_synthetic")
dir.create(FIGURE_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------- READ DATA --------------------------------------- #

source_patient <- read_csv(SOURCE_PATIENT_FILE, show_col_types = FALSE)
source_event   <- read_csv(SOURCE_EVENT_FILE, show_col_types = FALSE)

synthetic_patient <- read_csv(SYNTH_PATIENT_FILE, show_col_types = FALSE)
synthetic_event   <- if (file.exists(SYNTH_EVENT_FILE)) read_csv(SYNTH_EVENT_FILE, show_col_types = FALSE) else tibble::tibble(valuenum = numeric(0))

# ------------------------- BASIC CLEANING ---------------------------------- #

clean_chr <- function(x) {
  x <- as.character(x)
  x[is.na(x) | str_trim(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"
  x
}

make_age_group_k5 <- function(age_band_public) {
  x <- clean_chr(age_band_public)
  case_when(
    x %in% c("18-44", "0-17", "30-39", "40-49") ~ "Under 50",
    x %in% c("45-64", "50-59", "60-69", "65-79", "70-79") ~ "50-79",
    x %in% c("80-89", "90+", "80+", "90") ~ "80+",
    TRUE ~ "Unknown"
  )
}

normalize_yes_no <- function(x) {
  x <- tolower(clean_chr(x))
  case_when(
    x %in% c("yes", "y", "1", "true", "t", "positive") ~ "Yes",
    x %in% c("no", "n", "0", "false", "f", "negative") ~ "No",
    TRUE ~ "Unknown"
  )
}

# Ensure source patient variables match synthetic naming
source_patient <- source_patient %>%
  mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public),
    race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse),
    insurance_group = if ("insurance_group" %in% names(.)) clean_chr(insurance_group)
    else if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse)
    else "Unknown",
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    n_encounters = as.numeric(n_encounters),
    n_labs = as.numeric(n_labs)
  )

synthetic_patient <- synthetic_patient %>%
  mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = clean_chr(age_group_k5),
    race_group_k5 = clean_chr(race_group_k5),
    insurance_group = clean_chr(insurance_group),
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    n_encounters = as.numeric(n_encounters),
    n_labs = as.numeric(n_labs)
  )

source_event <- source_event %>%
  mutate(
    valuenum = as.numeric(valuenum),
    dataset = "Source de-identified"
  )

synthetic_event <- synthetic_event %>%
  mutate(
    valuenum = as.numeric(valuenum),
    dataset = "Synthetic Arm A"
  )

source_patient <- source_patient %>% mutate(dataset = "Source de-identified")
synthetic_patient <- synthetic_patient %>% mutate(dataset = "Synthetic Arm A")

patient_combined <- bind_rows(source_patient, synthetic_patient)
event_combined <- bind_rows(
  source_event %>% dplyr::select(dataset, valuenum),
  synthetic_event %>% dplyr::select(dataset, valuenum)
)

# ------------------------- NUMERIC PLOTS ----------------------------------- #
# Variables:
#   event-level: valuenum
#   patient-level: n_encounters, n_labs

# ------------------------- FIXED NUMERIC PLOTS ------------------------------ #

safe_numeric_df <- function(df, var) {
  df %>%
    dplyr::mutate(value = suppressWarnings(as.numeric(.data[[var]]))) %>%
    dplyr::filter(!is.na(value), is.finite(value))
}

plot_box_numeric <- function(df, var, title, ylab = NULL, use_log = FALSE) {
  d <- safe_numeric_df(df, var)
  
  p <- ggplot(d, aes(x = dataset, y = value, fill = dataset)) +
    geom_boxplot(alpha = 0.65, outlier.alpha = 0.10) +
    labs(
      title = title,
      x = NULL,
      y = ifelse(is.null(ylab), var, ylab)
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 15, hjust = 1)
    )
  
  if (use_log) {
    p <- p + scale_y_continuous(trans = "log1p")
  }
  
  p
}

plot_density_numeric <- function(df, var, title, xlab = NULL, use_log = FALSE) {
  d <- safe_numeric_df(df, var)
  
  # For log scale, keep only non-negative values
  if (use_log) {
    d <- d %>% dplyr::filter(value >= 0)
  }
  
  p <- ggplot(d, aes(x = value, color = dataset, fill = dataset)) +
    geom_density(alpha = 0.25, linewidth = 1, na.rm = TRUE) +
    labs(
      title = title,
      x = ifelse(is.null(xlab), var, xlab),
      y = "Density"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
  
  if (use_log) {
    p <- p + scale_x_continuous(trans = "log1p")
  }
  
  p
}

# ------------------------- BOXPLOTS ---------------------------------------- #
# Do NOT log-transform valuenum because it may include negative values.
# Use log scale only for counts.

p_val_box <- plot_box_numeric(
  event_combined,
  "valuenum",
  "Lab Value Distribution: Source vs Synthetic",
  "Lab value (valuenum)",
  use_log = FALSE
)

p_enc_box <- plot_box_numeric(
  patient_combined,
  "n_encounters",
  "Encounter Count Distribution: Source vs Synthetic",
  "Number of encounters",
  use_log = TRUE
)

p_lab_box <- plot_box_numeric(
  patient_combined,
  "n_labs",
  "Lab Count Distribution: Source vs Synthetic",
  "Number of labs",
  use_log = TRUE
)

numeric_boxplot_panel <- (p_val_box | p_enc_box | p_lab_box) +
  patchwork::plot_annotation(
    title = "Side-by-Side Boxplots of Key Numeric Variables",
    subtitle = "Counts are shown on log1p scale; lab values are shown on original scale."
  )

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_numeric_side_by_side_boxplots.png"),
  plot = numeric_boxplot_panel,
  width = 15,
  height = 5,
  dpi = 300
)

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_numeric_side_by_side_boxplots.pdf"),
  plot = numeric_boxplot_panel,
  width = 15,
  height = 5
)

# ------------------------- DENSITY PLOTS ----------------------------------- #
# Use log scale for counts only. Keep valuenum on original scale.

p_val_density <- plot_density_numeric(
  event_combined,
  "valuenum",
  "Lab Value Density: Source vs Synthetic",
  "Lab value (valuenum)",
  use_log = FALSE
)

p_enc_density <- plot_density_numeric(
  patient_combined,
  "n_encounters",
  "Encounter Count Density: Source vs Synthetic",
  "Number of encounters",
  use_log = TRUE
)

p_lab_density <- plot_density_numeric(
  patient_combined,
  "n_labs",
  "Lab Count Density: Source vs Synthetic",
  "Number of labs",
  use_log = TRUE
)

numeric_density_panel <- (p_val_density | p_enc_density | p_lab_density) +
  patchwork::plot_annotation(
    title = "Density Plots of Key Numeric Variables",
    subtitle = "Source and synthetic distributions should show similar shape, center, and spread."
  )

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_numeric_density_comparisons.png"),
  plot = numeric_density_panel,
  width = 15,
  height = 5,
  dpi = 300
)

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_numeric_density_comparisons.pdf"),
  plot = numeric_density_panel,
  width = 15,
  height = 5
)

# ------------------------- CATEGORICAL PLOTS ------------------------------- #
# Correct Arm A variable names:
#   gender_public
#   age_group_k5
#   race_group_k5
#   insurance_group
#   copd_public
#   deceased_public

categorical_vars <- c(
  "gender_public",
  "age_group_k5",
  "race_group_k5",
  "insurance_group",
  "copd_public",
  "deceased_public"
)

plot_categorical_prop <- function(df, var, title = NULL) {
  d <- df %>%
    mutate(value = clean_chr(.data[[var]])) %>%
    count(dataset, value, name = "n") %>%
    group_by(dataset) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
  
  ggplot(d, aes(x = fct_reorder(value, prop, .fun = max), y = prop, fill = dataset)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    coord_flip() +
    labs(
      title = ifelse(is.null(title), paste("Distribution of", var), title),
      x = NULL,
      y = "Percent"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
}

cat_plots <- lapply(categorical_vars, function(v) {
  plot_categorical_prop(
    patient_combined,
    v,
    title = paste("Distribution of", v)
  )
})

categorical_panel <- (
  (cat_plots[[1]] | cat_plots[[2]]) /
    (cat_plots[[3]] | cat_plots[[4]]) /
    (cat_plots[[5]] | cat_plots[[6]])
) +
  plot_annotation(
    title = "Categorical Variable Distributions: Source vs Synthetic Arm A",
    subtitle = "Bars compare marginal proportions in the de-identified source data and simulated Arm A data."
  )

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_categorical_distribution_comparisons.png"),
  plot = categorical_panel,
  width = 14,
  height = 15,
  dpi = 300
)

ggsave(
  filename = file.path(FIGURE_OUTPUT_DIR, "fig_categorical_distribution_comparisons.pdf"),
  plot = categorical_panel,
  width = 14,
  height = 15
)

# ------------------------- SAVE SUMMARY TABLES ------------------------------ #

numeric_summary <- bind_rows(
  patient_combined %>%
    dplyr::select(dataset, n_encounters, n_labs) %>%
    pivot_longer(cols = c(n_encounters, n_labs), names_to = "variable", values_to = "value"),
  event_combined %>%
    dplyr::select(dataset, valuenum) %>%
    pivot_longer(cols = valuenum, names_to = "variable", values_to = "value")
) %>%
  group_by(dataset, variable) %>%
  summarise(
    n = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    q25 = quantile(value, 0.25, na.rm = TRUE),
    q75 = quantile(value, 0.75, na.rm = TRUE),
    min = min(value, na.rm = TRUE),
    max = max(value, na.rm = TRUE),
    .groups = "drop"
  )

categorical_summary <- patient_combined %>%
  dplyr::select(dataset, all_of(categorical_vars)) %>%
  pivot_longer(cols = all_of(categorical_vars), names_to = "variable", values_to = "level") %>%
  mutate(level = clean_chr(level)) %>%
  count(dataset, variable, level, name = "n") %>%
  group_by(dataset, variable) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write_csv(numeric_summary, file.path(FIGURE_OUTPUT_DIR, "summary_numeric_source_vs_synthetic.csv"))
write_csv(categorical_summary, file.path(FIGURE_OUTPUT_DIR, "summary_categorical_source_vs_synthetic.csv"))

message("Done. Figures and summary tables saved to:")
message(OUTPUT_DIR)







# ---------------------------- CONSOLE SUMMARY -------------------------------- #

message("\nArm A synthetic data generation complete.")
message("Outputs written to: ", normalizePath(OUTPUT_DIR))
message("Key files:")
message(" - synthetic_A_parametric_patients.csv")
if (GENERATE_EVENT_LEVEL) message(" - synthetic_A_parametric_labevents.csv")
message(" - validation_A_distribution_categorical.csv")
message(" - validation_A_distribution_numeric.csv")
message(" - validation_A_regression_coefficients_comparison.csv")
message(" - validation_A_correlation_summary.csv")
message(" - validation_A_privacy_noncopying.csv")
message("\nInterpretation note:")
message("Arm A is a multivariate sequential conditional generator. It is independent of future Arms B and C.")
message("It preserves repeated-measures structure by first simulating patient-level profiles and then simulating lab/event rows conditional on those profiles.")
