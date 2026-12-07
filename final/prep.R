# Prepare the raw MIMIC-IV COPD extract for the generator: one row per patient and one per lab event, with the
# coarsened patient fields the generator models. These files are internal (real data) and are never released.
# Usage: Rscript prep.R <raw_csv> <prepared_dir> [<holdout_dir> <k>]
#   With <holdout_dir> <k>, 20% of patients (seed PRIVACY_SEED_BASE + k, default base 9000) go to <holdout_dir>
#   and the rest to <prepared_dir>; new bases give independent privacy folds.
# SCHEME=fine (default): six race groups at every age and six age bands. SCHEME=k5: the de-identification pipeline's
# k>=5 coding (three age bands; three race groups, non-White merged at 80+), the coding of the earlier arms.
# Derivations follow the team's de-identification pipeline (copd_reidentification_simulation_pipeline_k5_enforced_revised):
# patient fields come from each subject's first row, encounters = distinct hadm_id, labs = distinct labevent_id.
# Console: stage names, file names and yes/no only.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
PRIVACY_SEED_BASE <- Sys.getenv("PRIVACY_SEED_BASE", "9000")
if (!grepl("^[1-9][0-9]*$", PRIVACY_SEED_BASE) || is.na(suppressWarnings(as.integer(PRIVACY_SEED_BASE))))
  stop("Invalid PRIVACY_SEED_BASE")
PRIVACY_SEED_BASE <- as.integer(PRIVACY_SEED_BASE)

NEEDED <- c("subject_id", "hadm_id", "labevent_id", "itemid", "charttime", "valuenum", "valueuom", "ref_range_lower",
  "ref_range_upper", "flag", "priority", "fluid", "category", "gender", "anchor_age", "insurance", "race", "copd", "deceased")

parse_datetime_safe <- function(x) {
  if (inherits(x, c("POSIXct", "POSIXt", "Date"))) return(as.POSIXct(x, tz = "UTC"))
  x_chr <- as.character(x)
  x_chr[x_chr %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  suppressWarnings({
    parsed <- lubridate::parse_date_time(x_chr,
      orders = c("ymd HMS", "ymd HM", "ymd", "mdy HMS", "mdy HM", "mdy", "dmy HMS", "dmy HM", "dmy", "Ymd HMS", "Ymd HM", "Ymd"),
      tz = "UTC", quiet = TRUE)
  })
  as.POSIXct(parsed, tz = "UTC")
}

blank_to <- function(x, label) { x <- toupper(as.character(x)); x[is.na(x) | trimws(x) == ""] <- label; x }

coarsen_race <- function(x) {
  x_chr <- blank_to(x, "UNKNOWN")
  case_when(grepl("WHITE", x_chr) ~ "White", grepl("BLACK|AFRICAN", x_chr) ~ "Black",
    grepl("HISPANIC|LATINO|LATINA", x_chr) ~ "Hispanic/Latino", grepl("ASIAN", x_chr) ~ "Asian",
    grepl("UNKNOWN|UNABLE|DECLINED|PATIENT DECLINED", x_chr) ~ "Unknown", TRUE ~ "Other")
}

coarsen_insurance <- function(x) {
  x_chr <- blank_to(x, "UNKNOWN")
  case_when(grepl("MEDICARE", x_chr) ~ "Medicare", grepl("MEDICAID", x_chr) ~ "Medicaid",
    grepl("PRIVATE|COMMERCIAL", x_chr) ~ "Private", grepl("SELF|NONE|UNINSURED", x_chr) ~ "Self-pay/Uninsured",
    TRUE ~ "Other/Unknown")
}

create_public_age_band <- function(age_vec) {
  age_num <- suppressWarnings(as.numeric(age_vec))
  case_when(is.na(age_num) ~ "Unknown", age_num < 0 ~ "Unknown", age_num <= 17 ~ "0-17", age_num <= 44 ~ "18-44",
    age_num <= 64 ~ "45-64", age_num <= 79 ~ "65-79", age_num <= 89 ~ "80-89", age_num > 89 ~ "90+")
}

create_age_group_k5 <- function(age_vec) {
  age_num <- suppressWarnings(as.numeric(age_vec))
  case_when(is.na(age_num) ~ "Unknown", age_num < 0 ~ "Unknown", age_num < 50 ~ "Under 50", age_num < 80 ~ "50-79",
    age_num >= 80 ~ "80+")
}

coarsen_race_k5 <- function(x, age_vec) {
  x_chr <- blank_to(x, "UNKNOWN")
  race <- case_when(grepl("WHITE", x_chr) ~ "White", grepl("BLACK|AFRICAN", x_chr) ~ "Black/African American",
    TRUE ~ "Other/Unknown")
  ifelse(create_age_group_k5(age_vec) == "80+" & race != "White", "Non-White/Unknown", race)
}

normalize_binary <- function(x) {
  x_chr <- tolower(as.character(x))
  x_chr[x_chr %in% c("", "na", "nan", "null")] <- NA_character_
  case_when(x_chr %in% c("1", "y", "yes", "true", "t", "positive") ~ "Yes",
    x_chr %in% c("0", "n", "no", "false", "f", "negative") ~ "No", TRUE ~ "Unknown")
}

id_text <- function(x) sub("\\.0$", "", as.character(x))

write_set <- function(patients, events, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(patients, file.path(dir, "patients.csv"))
  write_csv(events, file.path(dir, "events.csv"))
  message(file.path(basename(dir), "patients.csv")); message(file.path(basename(dir), "events.csv"))
}

main <- function(args) {
  if (!length(args) %in% c(2L, 4L) || !all(nzchar(args))) stop("Usage: prep.R <raw_csv> <prepared_dir> [<holdout_dir> <k>]")
  scheme <- Sys.getenv("SCHEME", "fine")
  if (!scheme %in% c("fine", "k5")) stop("Invalid SCHEME")
  message("Reading raw extract")
  # Types are guessed as the pipeline guesses them; text columns are fixed so an all-empty sample cannot turn them logical.
  text <- c("flag", "category", "fluid", "priority", "valueuom", "gender", "race", "insurance")
  raw <- read_csv(args[1L], show_col_types = FALSE, progress = FALSE, name_repair = "unique_quiet",
    col_types = do.call(cols, c(list(.default = col_guess()), setNames(rep(list(col_character()), length(text)), text))))
  missing <- setdiff(NEEDED, names(raw))
  if (length(missing)) stop("Missing input column: ", missing[1L])
  raw <- raw[!is.na(raw$subject_id), NEEDED]
  if (!nrow(raw)) stop("No patients")
  sid <- id_text(raw$subject_id)

  message("Deriving patient fields (scheme ", scheme, ")")
  first <- !duplicated(sid)
  p <- raw[first, ]
  subjects <- sid[first]
  ranked <- subjects[order(suppressWarnings(as.numeric(subjects)), subjects)]
  patient_id <- sprintf("P%04d", match(sid, ranked))
  enc <- id_text(raw$hadm_id); lab <- id_text(raw$labevent_id)
  counts <- tibble(pid = patient_id, enc, lab) %>% group_by(pid) %>%
    summarise(n_encounters = n_distinct(enc, na.rm = TRUE), n_labs = n_distinct(lab, na.rm = TRUE), .groups = "drop")
  patients <- tibble(patient_id = patient_id[first], gender = as.character(p$gender),
      age_band = if (scheme == "fine") create_public_age_band(p$anchor_age) else create_age_group_k5(p$anchor_age),
      race_group = if (scheme == "fine") coarsen_race(p$race) else coarsen_race_k5(p$race, p$anchor_age),
      insurance_group = coarsen_insurance(p$insurance), copd = normalize_binary(p$copd),
      deceased = normalize_binary(p$deceased)) %>%
    left_join(counts, by = c("patient_id" = "pid")) %>% arrange(patient_id)

  message("Preparing lab events")
  ids <- suppressWarnings(as.numeric(lab))
  events <- tibble(patient_id, event_id = ifelse(is.na(ids), NA_character_, formatC(match(ids, sort(unique(ids))), width = 7, flag = "0")),
    itemid = id_text(raw$itemid), charttime = parse_datetime_safe(raw$charttime), valuenum = raw$valuenum,
    ref_range_lower = raw$ref_range_lower, ref_range_upper = raw$ref_range_upper, flag = raw$flag,
    category = raw$category, fluid = raw$fluid, priority = raw$priority, valueuom = raw$valueuom)

  if (length(args) == 4L) {
    k <- suppressWarnings(as.integer(args[4L]))
    if (is.na(k)) stop("Invalid fold")
    set.seed(PRIVACY_SEED_BASE + k)
    held <- sample(sort(patients$patient_id), round(0.2 * nrow(patients)))
    write_set(patients[!patients$patient_id %in% held, ], events[!events$patient_id %in% held, ], args[2L])
    write_set(patients[patients$patient_id %in% held, ], events[events$patient_id %in% held, ], args[3L])
  } else write_set(patients, events, args[2L])
  message("charttime parsed in every row: ", if (all(!is.na(events$charttime))) "yes" else "no")
  message("prep complete: yes")
}

if (sys.nframe() == 0L) {
  tryCatch(withCallingHandlers(main(commandArgs(trailingOnly = TRUE)), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { message("prep complete: no"); quit(save = "no", status = 1L) })
}
