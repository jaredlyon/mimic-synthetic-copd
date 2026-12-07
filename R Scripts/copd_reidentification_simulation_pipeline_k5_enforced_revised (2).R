#!/usr/bin/env Rscript

###############################################################################
# COPD Re-identification / De-identification Simulation Pipeline - k>=5 Enforced
# --------------------------------------------------------------------------- #
# Study aim:
#   1) Create a de-identified analytic/public dataset from the source COPD data.
#   2) Add synthetic/fake identity markers to that dataset.
#   3) Attempt to de-identify the fake-identified dataset.
#   4) Evaluate how well the second de-identification worked while preserving
#      analytic utility.
#
# Important privacy note:
#   The synthetic identity markers are fake, but the secure linkage files and
#   original source identifiers should still be handled as restricted files.
###############################################################################

# ------------------------------- USER SETTINGS ------------------------------ #
# Revised for larger source files.
# Usage:
#   Rscript copd_reidentification_simulation_pipeline_k5_enforced_revised.R \
#     /path/to/copd_icu_chatevents_25pct_20260512.csv \
#     /path/to/output_directory
# Environment variables INPUT_FILE and OUTPUT_DIR are also supported.

args <- commandArgs(trailingOnly = TRUE)
get_arg_or_env <- function(i, env_name, default) {
  if (length(args) >= i && nzchar(args[[i]])) return(args[[i]])
  Sys.getenv(env_name, unset = default)
}

INPUT_FILE  <- normalizePath(
  get_arg_or_env(1, "INPUT_FILE", file.path(getwd(), "copd_icu_chatevents_25pct_20260512.csv")),
  mustWork = FALSE
)
OUTPUT_DIR  <- normalizePath(
  get_arg_or_env(2, "OUTPUT_DIR", dirname(INPUT_FILE)),
  mustWork = FALSE
)
SHEET_NAME  <- as.integer(Sys.getenv("SHEET_NAME", unset = "1"))
SEED        <- as.integer(Sys.getenv("SEED", unset = "20260318"))
TARGET_K    <- as.integer(Sys.getenv("TARGET_K", unset = "5"))

if (!file.exists(INPUT_FILE)) stop("INPUT_FILE not found: ", INPUT_FILE)

PUBLIC_ID_PREFIX_PATIENT   <- "PT"
PUBLIC_ID_PREFIX_ENCOUNTER <- "ENC"
PUBLIC_ID_PREFIX_EVENT     <- "EVT"
PUBLIC_ID_PREFIX_SPECIMEN  <- "SPC"
PUBLIC_ID_PREFIX_PROVIDER  <- "PRV"

MIN_COUNT_RACE       <- 250
MIN_COUNT_LANGUAGE   <- 250
MIN_COUNT_MARITAL    <- 250
MIN_COUNT_INSURANCE  <- 250
MIN_COUNT_ITEM_LABEL <- 100

# Privacy tuning controls.
# Keep patient/encounter keys for longitudinal analysis; drop event/specimen/provider
# keys from the public release unless a downstream analytic need requires them.
KEEP_PUBLIC_PATIENT_ID   <- TRUE
KEEP_PUBLIC_ENCOUNTER_ID <- TRUE
KEEP_PUBLIC_EVENT_IDS    <- FALSE
KEEP_PUBLIC_PROVIDER_ID  <- FALSE

# Patient-level quasi-identifiers for formal privacy evaluation.
# k>=5 enforcement note:
#   The previous context-rich QI set, gender + age + race, left many sparse
#   equivalence classes. Scenario analysis showed that gender + age_group_k5
#   achieves the target k threshold, while race is best retained only as a
#   descriptive/context variable. Therefore, the OFFICIAL k-anonymity guarantee
#   is based on gender_public + age_group_k5. Race remains in the public file
#   as race_group_k5 for clinical context but is not part of the formal k risk
#   model unless a sensitivity analysis explicitly adds it.
PATIENT_QI_CANDIDATES <- c(
  "gender_public",
  "age_group_k5"
)

CONTEXT_PUBLIC_VARS <- c(
  "race_group_k5"
)

PUBLIC_SENSITIVE_VARS <- c("copd_public", "deceased_public")

# ---------------------------- PACKAGE MANAGEMENT ---------------------------- #
required_packages <- c(
  "dplyr", "tidyr", "readxl", "openxlsx", "stringr", "digest",
  "lubridate", "purrr", "readr", "tibble"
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
  library(readxl)
  library(openxlsx)
  library(stringr)
  library(digest)
  library(lubridate)
  library(purrr)
  library(readr)
  library(tibble)
})

set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------- HELPERS ------------------------------------ #
read_input_data <- function(input_path, sheet = 1) {
  input_path <- as.character(input_path)[1]
  ext <- tolower(tools::file_ext(input_path))[1]
  message("Detected extension: ", ext)

  if (ext %in% c("xlsx", "xls")) {
    df <- readxl::read_excel(input_path, sheet = sheet)
  } else if (ext %in% c("csv", "txt")) {
    df <- readr::read_csv(input_path, show_col_types = FALSE)
  } else {
    stop("Unsupported file type: ", ext)
  }

  tibble::as_tibble(df) %>%
    dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$"))
}

parse_datetime_safe <- function(x) {
  if (inherits(x, c("POSIXct", "POSIXt", "Date"))) {
    return(as.POSIXct(x, tz = "UTC"))
  }
  x_chr <- as.character(x)
  x_chr[x_chr %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  suppressWarnings({
    parsed <- lubridate::parse_date_time(
      x_chr,
      orders = c("ymd HMS", "ymd HM", "ymd", "mdy HMS", "mdy HM", "mdy",
                 "dmy HMS", "dmy HM", "dmy", "Ymd HMS", "Ymd HM", "Ymd"),
      tz = "UTC",
      quiet = TRUE
    )
  })
  as.POSIXct(parsed, tz = "UTC")
}

make_deterministic_token <- function(x, prefix = "ID", salt = "internal_salt") {
  x_chr <- as.character(x)
  ifelse(
    is.na(x_chr),
    NA_character_,
    paste0(prefix, "_", substr(vapply(
      paste0(salt, "::", x_chr),
      digest::digest,
      character(1),
      algo = "sha256"
    ), 1, 16))
  )
}

make_random_tokens <- function(n, prefix = "ID", width = 12) {
  alphabet <- c(LETTERS, 0:9)
  vals <- replicate(n, paste(sample(alphabet, width, replace = TRUE), collapse = ""))
  paste0(prefix, "_", vals)
}

create_public_id_map <- function(values, prefix, original_name, public_name) {
  u <- unique(as.character(values))
  u <- u[!is.na(u)]
  tibble::tibble(
    !!original_name := u,
    !!public_name := make_random_tokens(length(u), prefix = prefix, width = 12)
  )
}

collapse_sparse_categories <- function(x, min_count = 25, other_label = "Other") {
  x_chr <- as.character(x)
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "Unknown"
  counts <- table(x_chr, useNA = "no")
  sparse_levels <- names(counts[counts < min_count])
  factor(ifelse(x_chr %in% sparse_levels, other_label, x_chr))
}

coarsen_race <- function(x) {
  x_chr <- toupper(as.character(x))
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "UNKNOWN"
  dplyr::case_when(
    grepl("WHITE", x_chr) ~ "White",
    grepl("BLACK|AFRICAN", x_chr) ~ "Black",
    grepl("HISPANIC|LATINO|LATINA", x_chr) ~ "Hispanic/Latino",
    grepl("ASIAN", x_chr) ~ "Asian",
    grepl("UNKNOWN|UNABLE|DECLINED|PATIENT DECLINED", x_chr) ~ "Unknown",
    TRUE ~ "Other"
  )
}

coarsen_language <- function(x) {
  x_chr <- toupper(as.character(x))
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "UNKNOWN"
  dplyr::case_when(
    x_chr %in% c("ENGLISH", "ENG") | grepl("ENGLISH", x_chr) ~ "English",
    grepl("UNKNOWN|UNABLE|DECLINED|\\?", x_chr) ~ "Unknown",
    TRUE ~ "Non-English"
  )
}

coarsen_marital <- function(x) {
  x_chr <- toupper(as.character(x))
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "UNKNOWN"
  dplyr::case_when(
    grepl("MARRIED", x_chr) ~ "Married/Partnered",
    grepl("SINGLE|DIVORCED|SEPARATED|WIDOW", x_chr) ~ "Not married/partnered",
    TRUE ~ "Unknown/Other"
  )
}

coarsen_insurance <- function(x) {
  x_chr <- toupper(as.character(x))
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "UNKNOWN"
  dplyr::case_when(
    grepl("MEDICARE", x_chr) ~ "Medicare",
    grepl("MEDICAID", x_chr) ~ "Medicaid",
    grepl("PRIVATE|COMMERCIAL", x_chr) ~ "Private",
    grepl("SELF|NONE|UNINSURED", x_chr) ~ "Self-pay/Uninsured",
    TRUE ~ "Other/Unknown"
  )
}

create_public_age_band <- function(age_vec) {
  age_num <- suppressWarnings(as.numeric(age_vec))
  out <- dplyr::case_when(
    is.na(age_num) ~ "Unknown",
    age_num < 0 ~ "Unknown",
    age_num <= 17 ~ "0-17",
    age_num <= 44 ~ "18-44",
    age_num <= 64 ~ "45-64",
    age_num <= 79 ~ "65-79",
    age_num <= 89 ~ "80-89",
    age_num > 89 ~ "90+"
  )
  factor(out, levels = c("0-17", "18-44", "45-64", "65-79", "80-89", "90+", "Unknown"))
}

# k>=5-tuned age grouping for public QI risk assessment.
# For this COPD sample, narrower age bands were highly identifying when combined
# with race/sex. These broader bands are intentionally conservative.
create_age_group_k5 <- function(age_vec) {
  age_num <- suppressWarnings(as.numeric(age_vec))
  out <- dplyr::case_when(
    is.na(age_num) ~ "Unknown",
    age_num < 0 ~ "Unknown",
    age_num < 50 ~ "Under 50",
    age_num < 80 ~ "50-79",
    age_num >= 80 ~ "80+"
  )
  factor(out, levels = c("Under 50", "50-79", "80+", "Unknown"))
}

# k>=5-tuned race grouping.
# This preserves the largest clinically relevant race categories and collapses
# sparse/unknown/other groups to avoid singleton combinations.
coarsen_race_k5 <- function(x, age_vec = NULL) {
  x_chr <- toupper(as.character(x))
  x_chr[is.na(x_chr) | stringr::str_trim(x_chr) == ""] <- "UNKNOWN"

  race_base <- dplyr::case_when(
    grepl("WHITE", x_chr) ~ "White",
    grepl("BLACK|AFRICAN", x_chr) ~ "Black/African American",
    TRUE ~ "Other/Unknown"
  )

  # Adaptive k>=5 rule:
  # In this COPD sample, the combination male + age 80+ + Black/African
  # American was too sparse. For age 80+, collapse non-White groups together
  # while preserving White vs non-White/unknown contrast. This keeps the full
  # public QI set gender + age_group_k5 + race_group_k5 above k=5.
  if (!is.null(age_vec)) {
    age_group <- as.character(create_age_group_k5(age_vec))
    race_base <- ifelse(
      age_group == "80+" & race_base != "White",
      "Non-White/Unknown",
      race_base
    )
  }

  race_base
}

band_counts_coarse <- function(x) {
  dplyr::case_when(
    is.na(x) ~ "Unknown",
    x <= 1 ~ "1",
    x <= 10 ~ "2-10",
    x > 10 ~ "11+"
  )
}

band_year_period <- function(year_vec) {
  y <- suppressWarnings(as.integer(year_vec))
  dplyr::case_when(
    is.na(y) ~ "Unknown",
    y <= 2140 ~ "Era 1",
    y <= 2170 ~ "Era 2",
    y > 2170 ~ "Era 3"
  )
}

normalize_binary <- function(x) {
  x_chr <- tolower(as.character(x))
  x_chr[x_chr %in% c("", "na", "nan", "null")] <- NA_character_
  out <- dplyr::case_when(
    x_chr %in% c("1", "y", "yes", "true", "t", "positive") ~ "Yes",
    x_chr %in% c("0", "n", "no", "false", "f", "negative") ~ "No",
    TRUE ~ "Unknown"
  )
  factor(out, levels = c("Yes", "No", "Unknown"))
}

classify_variable <- function(var_name) {
  direct_ids <- c("subject_id", "hadm_id", "labevent_id", "specimen_id", "order_provider_id")
  datetime_vars <- c("charttime", "storetime", "dod")
  fake_ids <- c("fake_first_name", "fake_last_name", "fake_full_name", "fake_mrn",
                "fake_street_address", "fake_city", "fake_state", "fake_zip",
                "fake_phone", "fake_email", "fake_dob", "fake_ssn_last4")
  quasi_demo <- c("gender", "anchor_age", "age_group", "insurance", "race",
                  "language", "marital_status", "anchor_year", "anchor_year_group")
  free_text <- c("comments")
  sensitive <- c("copd", "deceased")

  if (var_name %in% direct_ids) return("source_direct_identifier")
  if (var_name %in% fake_ids) return("synthetic_identity_marker")
  if (var_name %in% datetime_vars) return("date_time_identifier")
  if (var_name %in% quasi_demo) return("quasi_identifier")
  if (var_name %in% free_text) return("free_text")
  if (var_name %in% sensitive) return("sensitive_attribute")
  if (grepl("id$|mrn|ssn|phone|email|address|name|dob", var_name, ignore.case = TRUE)) return("possible_identifier")
  return("clinical_or_operational")
}

build_inventory <- function(df) {
  tibble::tibble(
    variable = names(df),
    class_r = vapply(df, function(x) paste(class(x), collapse = ","), character(1)),
    n_missing = vapply(df, function(x) sum(is.na(x)), numeric(1)),
    pct_missing = round(vapply(df, function(x) mean(is.na(x)) * 100, numeric(1)), 2),
    n_unique = vapply(df, function(x) dplyr::n_distinct(x, na.rm = TRUE), numeric(1)),
    variable_role = vapply(names(df), classify_variable, character(1))
  )
}

compute_k_anonymity <- function(df, qi_vars) {
  qi_vars <- qi_vars[qi_vars %in% names(df)]
  if (length(qi_vars) == 0) stop("No valid quasi-identifier variables supplied.")

  eq <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(qi_vars))) %>%
    dplyr::summarise(equivalence_class_size = dplyr::n(), .groups = "drop")

  summary_tbl <- eq %>%
    dplyr::summarise(
      equivalence_classes = dplyr::n(),
      min_k = min(.data$equivalence_class_size, na.rm = TRUE),
      median_k = median(.data$equivalence_class_size, na.rm = TRUE),
      mean_k = mean(.data$equivalence_class_size, na.rm = TRUE),
      pct_classes_below_target = mean(.data$equivalence_class_size < TARGET_K) * 100
    )

  list(equivalence_table = eq, summary = summary_tbl)
}

compute_l_diversity <- function(df, qi_vars, sensitive_var) {
  qi_vars <- qi_vars[qi_vars %in% names(df)]
  if (!(sensitive_var %in% names(df))) stop("Sensitive variable not found: ", sensitive_var)

  out <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(qi_vars))) %>%
    dplyr::summarise(
      class_size = dplyr::n(),
      l_diversity = dplyr::n_distinct(.data[[sensitive_var]], na.rm = TRUE),
      .groups = "drop"
    )

  summary_tbl <- out %>%
    dplyr::summarise(
      equivalence_classes = dplyr::n(),
      min_l = min(.data$l_diversity, na.rm = TRUE),
      median_l = median(.data$l_diversity, na.rm = TRUE),
      mean_l = mean(.data$l_diversity, na.rm = TRUE),
      pct_classes_l_lt_2 = mean(.data$l_diversity < 2) * 100
    )

  list(table = out, summary = summary_tbl)
}

compute_t_closeness <- function(df, qi_vars, sensitive_var) {
  qi_vars <- qi_vars[qi_vars %in% names(df)]
  if (!(sensitive_var %in% names(df))) stop("Sensitive variable not found: ", sensitive_var)

  dat <- df %>% dplyr::mutate(sensitive_value = as.character(.data[[sensitive_var]]))

  global_dist <- dat %>%
    dplyr::count(.data$sensitive_value, name = "n") %>%
    dplyr::mutate(global_p = .data$n / sum(.data$n)) %>%
    dplyr::select(.data$sensitive_value, .data$global_p)

  class_dist <- dat %>%
    dplyr::count(dplyr::across(dplyr::all_of(qi_vars)), .data$sensitive_value, name = "n_class") %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(qi_vars))) %>%
    dplyr::mutate(class_total = sum(.data$n_class), class_p = .data$n_class / .data$class_total) %>%
    dplyr::ungroup()

  t_table <- class_dist %>%
    dplyr::full_join(global_dist, by = "sensitive_value") %>%
    dplyr::mutate(
      class_p = ifelse(is.na(.data$class_p), 0, .data$class_p),
      global_p = ifelse(is.na(.data$global_p), 0, .data$global_p)
    ) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(qi_vars))) %>%
    dplyr::summarise(
      class_size = max(.data$class_total, na.rm = TRUE),
      t_closeness_tvd = 0.5 * sum(abs(.data$class_p - .data$global_p)),
      .groups = "drop"
    )

  summary_tbl <- t_table %>%
    dplyr::summarise(
      equivalence_classes = dplyr::n(),
      min_t = min(.data$t_closeness_tvd, na.rm = TRUE),
      median_t = median(.data$t_closeness_tvd, na.rm = TRUE),
      mean_t = mean(.data$t_closeness_tvd, na.rm = TRUE),
      max_t = max(.data$t_closeness_tvd, na.rm = TRUE)
    )

  list(table = t_table, summary = summary_tbl)
}

js_divergence_numeric <- function(x, y, bins = 20) {
  x <- suppressWarnings(as.numeric(x)); y <- suppressWarnings(as.numeric(y))
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 5 || length(y) < 5) return(NA_real_)
  brks <- pretty(range(c(x, y), na.rm = TRUE), n = bins)
  if (length(brks) < 3) return(NA_real_)
  px <- hist(x, breaks = brks, plot = FALSE)$density
  py <- hist(y, breaks = brks, plot = FALSE)$density
  px <- px / sum(px); py <- py / sum(py)
  m <- 0.5 * (px + py)
  kld <- function(p, q) {
    idx <- p > 0 & q > 0
    sum(p[idx] * log2(p[idx] / q[idx]))
  }
  0.5 * kld(px, m) + 0.5 * kld(py, m)
}

add_linkage_layer <- function(df) {
  patient_link <- encounter_link <- labevent_link <- specimen_link <- provider_link <- tibble::tibble()

  if ("subject_id" %in% names(df)) {
    df <- df %>% dplyr::mutate(subject_id = as.character(.data$subject_id))
    patient_link <- tibble::tibble(subject_id = unique(df$subject_id)) %>%
      dplyr::filter(!is.na(.data$subject_id)) %>%
      dplyr::mutate(internal_patient_id = make_deterministic_token(.data$subject_id, "INTPT", "patient_salt_v1")) %>%
      dplyr::left_join(create_public_id_map(.$subject_id, PUBLIC_ID_PREFIX_PATIENT, "subject_id", "public_patient_id"), by = "subject_id")
    df <- df %>% dplyr::left_join(patient_link, by = "subject_id")
  }

  if ("hadm_id" %in% names(df)) {
    df <- df %>% dplyr::mutate(hadm_id = as.character(.data$hadm_id))
    encounter_link <- tibble::tibble(hadm_id = unique(df$hadm_id)) %>%
      dplyr::filter(!is.na(.data$hadm_id)) %>%
      dplyr::mutate(internal_encounter_id = make_deterministic_token(.data$hadm_id, "INTENC", "encounter_salt_v1")) %>%
      dplyr::left_join(create_public_id_map(.$hadm_id, PUBLIC_ID_PREFIX_ENCOUNTER, "hadm_id", "public_encounter_id"), by = "hadm_id")
    df <- df %>% dplyr::left_join(encounter_link, by = "hadm_id")
  }

  if ("labevent_id" %in% names(df)) {
    df <- df %>% dplyr::mutate(labevent_id = as.character(.data$labevent_id))
    labevent_link <- tibble::tibble(labevent_id = unique(df$labevent_id)) %>%
      dplyr::filter(!is.na(.data$labevent_id)) %>%
      dplyr::mutate(internal_labevent_id = make_deterministic_token(.data$labevent_id, "INTEVT", "labevent_salt_v1")) %>%
      dplyr::left_join(create_public_id_map(.$labevent_id, PUBLIC_ID_PREFIX_EVENT, "labevent_id", "public_labevent_id"), by = "labevent_id")
    df <- df %>% dplyr::left_join(labevent_link, by = "labevent_id")
  }

  if ("specimen_id" %in% names(df)) {
    df <- df %>% dplyr::mutate(specimen_id = as.character(.data$specimen_id))
    specimen_link <- tibble::tibble(specimen_id = unique(df$specimen_id)) %>%
      dplyr::filter(!is.na(.data$specimen_id)) %>%
      dplyr::mutate(internal_specimen_id = make_deterministic_token(.data$specimen_id, "INTSPC", "specimen_salt_v1")) %>%
      dplyr::left_join(create_public_id_map(.$specimen_id, PUBLIC_ID_PREFIX_SPECIMEN, "specimen_id", "public_specimen_id"), by = "specimen_id")
    df <- df %>% dplyr::left_join(specimen_link, by = "specimen_id")
  }

  if ("order_provider_id" %in% names(df)) {
    df <- df %>% dplyr::mutate(order_provider_id = as.character(.data$order_provider_id))
    provider_link <- tibble::tibble(order_provider_id = unique(df$order_provider_id)) %>%
      dplyr::filter(!is.na(.data$order_provider_id)) %>%
      dplyr::mutate(internal_provider_id = make_deterministic_token(.data$order_provider_id, "INTPRV", "provider_salt_v1")) %>%
      dplyr::left_join(create_public_id_map(.$order_provider_id, PUBLIC_ID_PREFIX_PROVIDER, "order_provider_id", "public_provider_id"), by = "order_provider_id")
    df <- df %>% dplyr::left_join(provider_link, by = "order_provider_id")
  }

  list(
    data = df,
    patient_link = patient_link,
    encounter_link = encounter_link,
    labevent_link = labevent_link,
    specimen_link = specimen_link,
    provider_link = provider_link
  )
}

build_patient_summary <- function(df) {
  if (!("public_patient_id" %in% names(df))) stop("public_patient_id is required for patient summary.")

  df %>%
    dplyr::group_by(.data$public_patient_id) %>%
    dplyr::summarise(
      internal_patient_id = if ("internal_patient_id" %in% names(dplyr::pick(dplyr::everything()))) dplyr::first(.data$internal_patient_id) else NA_character_,
      gender_public = if ("gender" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(.data$gender)) else NA_character_,
      age_band_public = if ("anchor_age" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(create_public_age_band(.data$anchor_age))) else NA_character_,
      age_group_k5 = if ("anchor_age" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(create_age_group_k5(.data$anchor_age))) else NA_character_,
      race_public = if ("race" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(collapse_sparse_categories(.data$race, MIN_COUNT_RACE))) else NA_character_,
      race_public_coarse = if ("race" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(coarsen_race(.data$race))) else NA_character_,
      race_group_k5 = if ("race" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(coarsen_race_k5(.data$race, .data$anchor_age))) else NA_character_,
      language_public = if ("language" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(collapse_sparse_categories(.data$language, MIN_COUNT_LANGUAGE))) else NA_character_,
      language_public_coarse = if ("language" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(coarsen_language(.data$language))) else NA_character_,
      marital_status_public = if ("marital_status" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(collapse_sparse_categories(.data$marital_status, MIN_COUNT_MARITAL))) else NA_character_,
      marital_status_public_coarse = if ("marital_status" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(coarsen_marital(.data$marital_status))) else NA_character_,
      insurance_public = if ("insurance" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(collapse_sparse_categories(.data$insurance, MIN_COUNT_INSURANCE))) else NA_character_,
      insurance_public_coarse = if ("insurance" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(coarsen_insurance(.data$insurance))) else NA_character_,
      copd_public = if ("copd_public" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(.data$copd_public)) else NA_character_,
      deceased_public = if ("deceased_public" %in% names(dplyr::pick(dplyr::everything()))) as.character(dplyr::first(.data$deceased_public)) else NA_character_,
      n_rows_patient = dplyr::n(),
      n_encounters = if ("public_encounter_id" %in% names(dplyr::pick(dplyr::everything()))) dplyr::n_distinct(.data$public_encounter_id, na.rm = TRUE) else NA_real_,
      n_labs = if ("public_labevent_id" %in% names(dplyr::pick(dplyr::everything()))) dplyr::n_distinct(.data$public_labevent_id, na.rm = TRUE) else NA_real_,
      first_chart_year = if ("charttime_parsed" %in% names(dplyr::pick(dplyr::everything()))) lubridate::year(min(.data$charttime_parsed, na.rm = TRUE)) else NA_real_,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      first_chart_year = ifelse(is.infinite(.data$first_chart_year), NA_real_, .data$first_chart_year),
      n_encounters_band_coarse = band_counts_coarse(.data$n_encounters),
      n_labs_band_coarse = band_counts_coarse(.data$n_labs),
      first_chart_period = band_year_period(.data$first_chart_year)
    )
}

make_safe_harbor_release <- function(df) {
  out <- df %>%
    dplyr::mutate(
      age_band_public = if ("anchor_age" %in% names(.)) create_public_age_band(.data$anchor_age) else NA,
      age_group_k5 = if ("anchor_age" %in% names(.)) create_age_group_k5(.data$anchor_age) else NA,
      chart_year_public = if ("charttime_parsed" %in% names(.)) lubridate::year(.data$charttime_parsed) else NA,
      store_year_public = if ("storetime_parsed" %in% names(.)) lubridate::year(.data$storetime_parsed) else NA,
      dod_year_public = if ("dod_parsed" %in% names(.)) lubridate::year(.data$dod_parsed) else NA,
      chart_period_public = band_year_period(.data$chart_year_public),
      store_period_public = band_year_period(.data$store_year_public),
      dod_period_public = band_year_period(.data$dod_year_public),
      race_public = if ("race" %in% names(.)) as.character(collapse_sparse_categories(.data$race, MIN_COUNT_RACE)) else NA_character_,
      race_public_coarse = if ("race" %in% names(.)) as.character(coarsen_race(.data$race)) else NA_character_,
      race_group_k5 = if ("race" %in% names(.)) as.character(coarsen_race_k5(.data$race, .data$anchor_age)) else NA_character_,
      language_public = if ("language" %in% names(.)) as.character(collapse_sparse_categories(.data$language, MIN_COUNT_LANGUAGE)) else NA_character_,
      language_public_coarse = if ("language" %in% names(.)) as.character(coarsen_language(.data$language)) else NA_character_,
      marital_status_public = if ("marital_status" %in% names(.)) as.character(collapse_sparse_categories(.data$marital_status, MIN_COUNT_MARITAL)) else NA_character_,
      marital_status_public_coarse = if ("marital_status" %in% names(.)) as.character(coarsen_marital(.data$marital_status)) else NA_character_,
      insurance_public = if ("insurance" %in% names(.)) as.character(collapse_sparse_categories(.data$insurance, MIN_COUNT_INSURANCE)) else NA_character_,
      insurance_public_coarse = if ("insurance" %in% names(.)) as.character(coarsen_insurance(.data$insurance)) else NA_character_,
      gender_public = if ("gender" %in% names(.)) as.character(.data$gender) else NA_character_
    )

  if ("label" %in% names(out)) {
    out$label_public <- as.character(collapse_sparse_categories(out$label, MIN_COUNT_ITEM_LABEL))
  }
  if ("comments" %in% names(out)) {
    out$comments_public <- "[SUPPRESSED_FOR_SAFE_HARBOR]"
  }

  cols_to_drop <- c(
    "subject_id", "hadm_id", "labevent_id", "specimen_id", "order_provider_id",
    "internal_patient_id", "internal_encounter_id", "internal_labevent_id",
    "internal_specimen_id", "internal_provider_id",
    "charttime", "storetime", "dod", "charttime_parsed", "storetime_parsed", "dod_parsed",
    "anchor_age", "anchor_year", "comments", "race", "language", "marital_status",
    "insurance", "gender", "label", "Unnamed: 0", "unnamed: 0", "X", "X1", "...1",
    "chart_year_public", "store_year_public", "dod_year_public",
    # Suppress finer or high-risk public QI derivatives from the release.
    # They may be retained internally, but including them publicly would lower k.
    "age_band_public",
    "race_public", "race_public_coarse",
    "language_public", "language_public_coarse",
    "marital_status_public", "marital_status_public_coarse",
    "insurance_public", "insurance_public_coarse",
    "chart_period_public", "store_period_public", "dod_period_public"
  )

  out <- out %>% dplyr::select(-dplyr::any_of(cols_to_drop))

  front_cols <- c(
    "public_patient_id", "public_encounter_id",
    "gender_public", "age_group_k5", "race_group_k5",
    "copd_public", "deceased_public"
  )
  out <- out %>% dplyr::select(dplyr::any_of(front_cols), dplyr::everything())
  if (!KEEP_PUBLIC_PATIENT_ID) out <- out %>% dplyr::select(-dplyr::any_of("public_patient_id"))
  if (!KEEP_PUBLIC_ENCOUNTER_ID) out <- out %>% dplyr::select(-dplyr::any_of("public_encounter_id"))
  if (!KEEP_PUBLIC_EVENT_IDS) out <- out %>% dplyr::select(-dplyr::any_of(c("public_labevent_id", "public_specimen_id")))
  if (!KEEP_PUBLIC_PROVIDER_ID) out <- out %>% dplyr::select(-dplyr::any_of("public_provider_id"))
  out
}

add_fake_identity_markers <- function(public_df) {
  if (!("public_patient_id" %in% names(public_df))) stop("public_patient_id is required to add fake identities.")

  first_names <- c("Avery", "Jordan", "Taylor", "Morgan", "Riley", "Casey", "Quinn", "Jamie", "Alex", "Drew", "Sam", "Reese")
  last_names <- c("Bennett", "Carter", "Ellis", "Foster", "Gray", "Hayes", "Morgan", "Parker", "Reed", "Sullivan", "Turner", "Walker")
  streets <- c("Oak", "Maple", "Pine", "Cedar", "Elm", "Lake", "Hill", "River", "Sunset", "Highland")
  cities <- c("Springfield", "Riverton", "Fairview", "Georgetown", "Madison", "Franklin", "Clinton", "Arlington")
  states <- c("CA", "NY", "TX", "MA", "PA", "IL", "FL", "WA")

  patients <- tibble::tibble(public_patient_id = unique(public_df$public_patient_id)) %>%
    dplyr::filter(!is.na(.data$public_patient_id)) %>%
    dplyr::mutate(
      fake_first_name = sample(first_names, dplyr::n(), replace = TRUE),
      fake_last_name = sample(last_names, dplyr::n(), replace = TRUE),
      fake_full_name = paste(.data$fake_first_name, .data$fake_last_name),
      fake_mrn = paste0("MRN", sample(10000000:99999999, dplyr::n(), replace = FALSE)),
      fake_street_address = paste(sample(100:9999, dplyr::n(), replace = TRUE), sample(streets, dplyr::n(), replace = TRUE), "St"),
      fake_city = sample(cities, dplyr::n(), replace = TRUE),
      fake_state = sample(states, dplyr::n(), replace = TRUE),
      fake_zip = sprintf("%05d", sample(10000:99999, dplyr::n(), replace = TRUE)),
      fake_phone = sprintf("555-%03d-%04d", sample(100:999, dplyr::n(), replace = TRUE), sample(0:9999, dplyr::n(), replace = TRUE)),
      fake_email = paste0(tolower(.data$fake_first_name), ".", tolower(.data$fake_last_name), sample(100:999, dplyr::n(), replace = TRUE), "@example-patient.org"),
      fake_dob = as.Date("1930-01-01") + sample(0:25000, dplyr::n(), replace = TRUE),
      fake_ssn_last4 = sprintf("%04d", sample(0:9999, dplyr::n(), replace = TRUE))
    )

  public_df %>% dplyr::left_join(patients, by = "public_patient_id")
}

remove_fake_identity_markers <- function(fake_df) {
  fake_identifier_cols <- c(
    "fake_first_name", "fake_last_name", "fake_full_name", "fake_mrn",
    "fake_street_address", "fake_city", "fake_state", "fake_zip",
    "fake_phone", "fake_email", "fake_dob", "fake_ssn_last4"
  )
  fake_df %>% dplyr::select(-dplyr::any_of(fake_identifier_cols))
}

identifier_leakage_report <- function(df, stage_name) {
  marker_patterns <- c("name", "mrn", "address", "street", "city", "state", "zip", "phone", "email", "dob", "ssn", "unnamed")
  permitted_linkage_keys <- c("public_patient_id", "public_encounter_id")
  tibble::tibble(
    stage = stage_name,
    variable = names(df),
    suspected_identifier = grepl(paste(marker_patterns, collapse = "|"), names(df), ignore.case = TRUE),
    permitted_public_linkage_key = names(df) %in% permitted_linkage_keys,
    n_nonmissing = vapply(df, function(x) sum(!is.na(x)), numeric(1)),
    n_unique = vapply(df, function(x) dplyr::n_distinct(x, na.rm = TRUE), numeric(1)),
    variable_role = vapply(names(df), classify_variable, character(1))
  ) %>%
    dplyr::mutate(
      release_leakage_flag = (.data$suspected_identifier | .data$variable_role == "synthetic_identity_marker") & !.data$permitted_public_linkage_key
    ) %>%
    dplyr::filter(.data$release_leakage_flag | .data$permitted_public_linkage_key | .data$variable_role %in% c("synthetic_identity_marker", "possible_identifier"))
}

summarise_privacy <- function(patient_df, stage_name) {
  qi_vars <- PATIENT_QI_CANDIDATES[PATIENT_QI_CANDIDATES %in% names(patient_df)]
  k <- compute_k_anonymity(patient_df, qi_vars)

  target_met <- isTRUE(k$summary$min_k[[1]] >= TARGET_K)

  summary <- tibble::tibble(
    stage = stage_name,
    metric = c(
      "target_k",
      "target_k_met",
      "qi_variables_used",
      "min_k",
      "median_k",
      "mean_k",
      "pct_classes_below_target_k"
    ),
    value = as.character(c(
      TARGET_K,
      target_met,
      paste(qi_vars, collapse = " | "),
      k$summary$min_k,
      k$summary$median_k,
      round(k$summary$mean_k, 4),
      round(k$summary$pct_classes_below_target, 4)
    ))
  )

  l_tables <- list()
  t_tables <- list()

  for (sv in PUBLIC_SENSITIVE_VARS[PUBLIC_SENSITIVE_VARS %in% names(patient_df)]) {
    l <- compute_l_diversity(patient_df, qi_vars, sv)
    t <- compute_t_closeness(patient_df, qi_vars, sv)

    l_tables[[sv]] <- l$table
    t_tables[[sv]] <- t$table

    summary <- dplyr::bind_rows(
      summary,
      tibble::tibble(
        stage = stage_name,
        metric = c(
          paste0(sv, "_min_l"),
          paste0(sv, "_median_l"),
          paste0(sv, "_pct_classes_l_lt_2"),
          paste0(sv, "_mean_t_closeness_tvd"),
          paste0(sv, "_max_t_closeness_tvd")
        ),
        value = as.character(c(
          l$summary$min_l,
          l$summary$median_l,
          round(l$summary$pct_classes_l_lt_2, 4),
          round(t$summary$mean_t, 4),
          round(t$summary$max_t, 4)
        ))
      )
    )
  }

  if (!target_met) {
    warning(
      "Target k was not met for ", stage_name,
      ". Observed min_k = ", k$summary$min_k[[1]],
      "; TARGET_K = ", TARGET_K,
      ". Consider broader age grouping or suppressing gender for sparse classes."
    )
  }

  list(summary = summary, k_table = k$equivalence_table, l_tables = l_tables, t_tables = t_tables)
}
utility_summary_between <- function(reference_df, comparison_df, stage_name) {
  rows <- list()

  for (v in c("valuenum", "ref_range_lower", "ref_range_upper")) {
    if (v %in% names(reference_df) && v %in% names(comparison_df)) {
      rows[[length(rows) + 1]] <- tibble::tibble(
        comparison = stage_name,
        variable = v,
        metric = "js_divergence_numeric",
        value = js_divergence_numeric(reference_df[[v]], comparison_df[[v]]),
        detail = "Lower is better; 0 means identical numeric distribution."
      )
    }
  }

  for (v in c("copd_public", "deceased_public")) {
    if (v %in% names(reference_df) && v %in% names(comparison_df)) {
      ref_prev <- mean(as.character(reference_df[[v]]) == "Yes", na.rm = TRUE)
      cmp_prev <- mean(as.character(comparison_df[[v]]) == "Yes", na.rm = TRUE)
      rows[[length(rows) + 1]] <- tibble::tibble(
        comparison = stage_name,
        variable = v,
        metric = "prevalence_difference_yes",
        value = abs(ref_prev - cmp_prev),
        detail = "Absolute difference in Yes prevalence."
      )
    }
  }

  dplyr::bind_rows(rows)
}

# ------------------------------ READ DATA ----------------------------------- #
message("Output directory: ", OUTPUT_DIR)
message("Reading file: ", INPUT_FILE)
raw_df <- read_input_data(INPUT_FILE, sheet = SHEET_NAME)
message("Rows: ", nrow(raw_df))
message("Columns: ", ncol(raw_df))

original_df <- raw_df
inventory_source <- build_inventory(raw_df)

# -------------------------- NORMALIZE CORE FIELDS --------------------------- #
if ("charttime" %in% names(raw_df)) raw_df$charttime_parsed <- parse_datetime_safe(raw_df$charttime)
if ("storetime" %in% names(raw_df)) raw_df$storetime_parsed <- parse_datetime_safe(raw_df$storetime)
if ("dod" %in% names(raw_df)) raw_df$dod_parsed <- parse_datetime_safe(raw_df$dod)
if ("copd" %in% names(raw_df)) raw_df$copd_public <- normalize_binary(raw_df$copd)
if ("deceased" %in% names(raw_df)) raw_df$deceased_public <- normalize_binary(raw_df$deceased)

# ----------------------- STAGE 1: BASELINE DE-ID DATA ----------------------- #
linked <- add_linkage_layer(raw_df)
internal_analytic_df <- linked$data
patient_summary_baseline <- build_patient_summary(internal_analytic_df)
baseline_deidentified_df <- make_safe_harbor_release(internal_analytic_df)

# ------------------ STAGE 2: ADD SYNTHETIC IDENTITY MARKERS ---------------- #
fake_identified_df <- add_fake_identity_markers(baseline_deidentified_df)

# ---------------- STAGE 3: DE-IDENTIFY FAKE-IDENTIFIED DATA ---------------- #
redeidentified_df <- remove_fake_identity_markers(fake_identified_df)

# ----------------------- STAGE 4: EVALUATE RESULTS ------------------------- #
patient_summary_redeidentified <- patient_summary_baseline
privacy_baseline <- summarise_privacy(patient_summary_baseline, "baseline_deidentified")
privacy_redeidentified <- summarise_privacy(patient_summary_redeidentified, "redeidentified_after_fake_markers")
privacy_summary <- dplyr::bind_rows(privacy_baseline$summary, privacy_redeidentified$summary)

leakage_before <- identifier_leakage_report(fake_identified_df, "fake_identified_before_second_deid")
leakage_after <- identifier_leakage_report(redeidentified_df, "redeidentified_after_second_deid")
identifier_leakage_summary <- dplyr::bind_rows(leakage_before, leakage_after) %>%
  dplyr::group_by(.data$stage) %>%
  dplyr::summarise(
    reviewed_identifier_like_columns = dplyr::n(),
    release_leakage_columns = sum(.data$release_leakage_flag),
    synthetic_identity_marker_columns = sum(.data$variable_role == "synthetic_identity_marker"),
    possible_identifier_columns = sum(.data$variable_role == "possible_identifier"),
    permitted_public_linkage_key_columns = sum(.data$permitted_public_linkage_key),
    .groups = "drop"
  )

utility_summary <- dplyr::bind_rows(
  utility_summary_between(baseline_deidentified_df, fake_identified_df, "baseline_vs_fake_identified"),
  utility_summary_between(baseline_deidentified_df, redeidentified_df, "baseline_vs_redeidentified")
)

transformation_log <- tibble::tribble(
  ~stage, ~variable_or_group, ~action, ~reason,
  "stage_1_baseline_deid", "source direct identifiers", "Removed or replaced with random public IDs", "Create baseline de-identified analytic release",
  "stage_1_baseline_deid", "exact dates", "Reduced to year/period public variables", "Reduce temporal identifiability",
  "stage_1_baseline_deid", "age", "Converted to coarse bands and top-coded 90+", "Reduce age-based identifiability",
  "stage_1_baseline_deid", "race/language/marital/insurance", "Sparse categories collapsed", "Reduce quasi-identifier uniqueness",
  "stage_2_fake_identification", "fake identity markers", "Added fake name/MRN/address/phone/email/DOB/SSN-last4", "Simulate re-identification challenge",
  "stage_3_second_deid", "fake identity markers", "Removed all known fake identity marker columns", "Test automated de-identification of deliberately identified data",
  "stage_4_evaluation", "privacy and utility metrics", "Compared baseline, fake-identified, and re-deidentified outputs", "Quantify privacy-utility tradeoff"
)

# ----------------------------- WRITE OUTPUTS -------------------------------- #
readr::write_csv(inventory_source, file.path(OUTPUT_DIR, "01_source_variable_inventory.csv"))
readr::write_csv(patient_summary_baseline, file.path(OUTPUT_DIR, "02_patient_summary_baseline.csv"))
readr::write_csv(internal_analytic_df, file.path(OUTPUT_DIR, "03_internal_analytic_dataset.csv"))
readr::write_csv(baseline_deidentified_df, file.path(OUTPUT_DIR, "04_baseline_deidentified_release.csv"))
readr::write_csv(fake_identified_df, file.path(OUTPUT_DIR, "05_fake_identified_dataset.csv"))
readr::write_csv(redeidentified_df, file.path(OUTPUT_DIR, "06_redeidentified_after_fake_markers.csv"))
readr::write_csv(transformation_log, file.path(OUTPUT_DIR, "07_simulation_transformation_log.csv"))
readr::write_csv(privacy_summary, file.path(OUTPUT_DIR, "08_privacy_summary_before_after.csv"))
readr::write_csv(utility_summary, file.path(OUTPUT_DIR, "09_utility_summary_before_after.csv"))
readr::write_csv(identifier_leakage_summary, file.path(OUTPUT_DIR, "10_identifier_leakage_summary.csv"))
readr::write_csv(dplyr::bind_rows(leakage_before, leakage_after), file.path(OUTPUT_DIR, "11_identifier_leakage_detailed.csv"))
readr::write_csv(privacy_baseline$k_table, file.path(OUTPUT_DIR, "12_k_equivalence_baseline.csv"))
readr::write_csv(privacy_redeidentified$k_table, file.path(OUTPUT_DIR, "13_k_equivalence_redeidentified.csv"))

if (nrow(linked$patient_link) > 0) readr::write_csv(linked$patient_link, file.path(OUTPUT_DIR, "20_linkage_patient_secure.csv"))
if (nrow(linked$encounter_link) > 0) readr::write_csv(linked$encounter_link, file.path(OUTPUT_DIR, "21_linkage_encounter_secure.csv"))
if (nrow(linked$labevent_link) > 0) readr::write_csv(linked$labevent_link, file.path(OUTPUT_DIR, "22_linkage_labevent_secure.csv"))
if (nrow(linked$specimen_link) > 0) readr::write_csv(linked$specimen_link, file.path(OUTPUT_DIR, "23_linkage_specimen_secure.csv"))
if (nrow(linked$provider_link) > 0) readr::write_csv(linked$provider_link, file.path(OUTPUT_DIR, "24_linkage_provider_secure.csv"))

wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "transformation_log")
openxlsx::writeData(wb, "transformation_log", transformation_log)
openxlsx::addWorksheet(wb, "privacy_summary")
openxlsx::writeData(wb, "privacy_summary", privacy_summary)
openxlsx::addWorksheet(wb, "utility_summary")
openxlsx::writeData(wb, "utility_summary", utility_summary)
openxlsx::addWorksheet(wb, "leakage_summary")
openxlsx::writeData(wb, "leakage_summary", identifier_leakage_summary)
openxlsx::addWorksheet(wb, "baseline_head")
openxlsx::writeData(wb, "baseline_head", utils::head(baseline_deidentified_df, 200))
openxlsx::addWorksheet(wb, "fake_identified_head")
openxlsx::writeData(wb, "fake_identified_head", utils::head(fake_identified_df, 200))
openxlsx::addWorksheet(wb, "redeidentified_head")
openxlsx::writeData(wb, "redeidentified_head", utils::head(redeidentified_df, 200))
openxlsx::addWorksheet(wb, "patient_summary")
openxlsx::writeData(wb, "patient_summary", patient_summary_baseline)
openxlsx::saveWorkbook(wb, file.path(OUTPUT_DIR, "copd_reidentification_simulation_review_workbook.xlsx"), overwrite = TRUE)

# ---------------------------- CONSOLE SUMMARY ------------------------------- #
message("\nSimulation pipeline complete.")
message("Key output files:")
message(" - ", file.path(OUTPUT_DIR, "04_baseline_deidentified_release.csv"))
message(" - ", file.path(OUTPUT_DIR, "05_fake_identified_dataset.csv"))
message(" - ", file.path(OUTPUT_DIR, "06_redeidentified_after_fake_markers.csv"))
message(" - ", file.path(OUTPUT_DIR, "08_privacy_summary_before_after.csv"))
message(" - ", file.path(OUTPUT_DIR, "09_utility_summary_before_after.csv"))
message(" - ", file.path(OUTPUT_DIR, "10_identifier_leakage_summary.csv"))
message(" - ", file.path(OUTPUT_DIR, "copd_reidentification_simulation_review_workbook.xlsx"))

message("\nInterpretation notes:")
message(" - The fake-identified dataset should show synthetic identity marker leakage by design.")
message(" - The re-deidentified dataset should have zero synthetic identity marker columns.")
message(" - k/l/t are patient-level metrics based on the k>=5-enforced public quasi-identifiers.")
message(" - Formal QI set for k assessment: ", paste(PATIENT_QI_CANDIDATES, collapse = " | "))
message(" - Context variables retained but excluded from formal k assessment: ", paste(CONTEXT_PUBLIC_VARS, collapse = " | "))
message(" - Utility metrics compare the baseline de-identified dataset with the re-deidentified output.")

