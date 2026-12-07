#!/usr/bin/env Rscript
# Throwaway, wholly artificial Arm C fixture. Never reads any existing data.
# Console: stages, file names and yes/no only. Numeric truth is written to CSV.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[[1L]])) {
  stop("Usage: Rscript make_fake.R <outdir>", call. = FALSE)
}
if (!requireNamespace("readr", quietly = TRUE)) stop("readr required", call. = FALSE)
SEED <- 20260507L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(SEED)
outdir <- args[[1L]]
dir.create(file.path(outdir, "p"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "a"), recursive = TRUE, showWarnings = FALSE)
check <- function(ok) if (!isTRUE(ok)) stop("Fixture self-check failed", call. = FALSE)

message("Generating artificial patients")
make_patients <- function(n, prefix) {
  grid <- expand.grid(copd_public = c("No", "Yes"),
                      age_group_k5 = c("40-59", "60-74", "75+"),
                      gender_public = c("F", "M"), stringsAsFactors = FALSE)
  cov <- grid[rep(seq_len(nrow(grid)), length.out = n), , drop = FALSE]
  cov <- cov[sample.int(n), , drop = FALSE]
  data.frame(public_patient_id = sprintf("%s%04d", prefix, seq_len(n)),
             gender_public = cov$gender_public, age_group_k5 = cov$age_group_k5,
             race_group_k5 = sample(c("Asian", "Black", "White"), n, TRUE),
             insurance_public_coarse = sample(c("Medicare", "Private"), n, TRUE),
             copd_public = cov$copd_public,
             deceased_public = sample(c("No", "Yes"), n, TRUE, c(.92, .08)),
             n_encounters = sample.int(5L, n, TRUE), n_labs = integer(n),
             stringsAsFactors = FALSE)
}
pt <- make_patients(150L, "fake_source_")
# beta names exactly match treatment coding with sorted source levels.
X <- model.matrix(~ copd_public + age_group_k5 + gender_public,
                  transform(pt, copd_public = factor(copd_public, c("No", "Yes")),
                            age_group_k5 = factor(age_group_k5, c("40-59", "60-74", "75+")),
                            gender_public = factor(gender_public, c("F", "M"))))
base_beta <- setNames(c(-.35, .55, .12, .24, .18), colnames(X))
lab <- data.frame(
  itemid = as.character(51001:51009),
  category = c("Chemistry", "Chemistry", "Hematology", "Hematology",
               "Hematology", "Chemistry", "Hematology", "Chemistry", "Chemistry"),
  transform = c(rep("boxcox", 4L), "yeojohnson", "yeojohnson", "boxcox", "boxcox", "boxcox"),
  lambda = c(0, 0, 0, .5, 1, 1, 0, 0, 0),
  tmu = c(3, 4, 2.5, 30, -2, -1, 3, 3.5, 3),
  tsd = c(.35, .30, .40, 3, 4, 3, .30, .35, .35),
  sd_b = c(.65, .70, .60, .65, .70, .75, .65, .65, .60),
  sigma = c(.75, .80, .70, .75, .80, .70, .75, .75, .75),
  range = c(12, 18, 8, 16, 10, NA, 12, 12, NA),
  nugget = c(.20, .25, .30, .20, .25, NA, .20, .25, .15),
  tier = c(rep("ou", 5L), "ri", "a", "ou", "ou2"),
  stringsAsFactors = FALSE)

inverse_transform <- function(z, kind, lambda) {
  if (kind == "boxcox") {
    if (lambda == 0) return(exp(z))
    check(all(1 + lambda * z > 0))
    return((1 + lambda * z)^(1 / lambda))
  }
  # The negative-valued fixtures use the exact Yeo-Johnson identity.
  check(kind == "yeojohnson" && lambda == 1)
  z
}
forward_transform <- function(y, kind, lambda) {
  if (kind == "yeojohnson") return(y)
  if (lambda == 0) log(y) else (y^lambda - 1) / lambda
}
# Stationary OU plus independent measurement error, on the latent x scale.
# sigma is TOTAL residual SD; nugget is the residual variance fraction.
draw_residual <- function(hours, sigma, range, nugget) {
  if (is.na(range)) return(rnorm(length(hours), sd = sigma))
  u <- numeric(length(hours))
  ou_var <- sigma^2 * (1 - nugget)
  u[1L] <- rnorm(1L, sd = sqrt(ou_var))
  if (length(hours) > 1L) for (j in 2:length(hours)) {
    rho <- exp(-(hours[j] - hours[j - 1L]) / range)
    u[j] <- rho * u[j - 1L] + sqrt(-expm1(-2 * (hours[j] - hours[j - 1L]) / range) * ou_var) * rnorm(1L)
  }
  u + rnorm(length(hours), sd = sigma * sqrt(nugget))
}
# Integer-second timestamps: the likelihood sees exactly the gaps used below.
draw_seconds <- function(n, redraw = FALSE) {
  short <- runif(n - 1L) < .8
  gaps <- rlnorm(n - 1L, ifelse(short, log(2), log(336)), ifelse(short, .75, .5))
  seconds <- c(0, cumsum(pmax(60, round(gaps * 3600))))
  if (redraw) seconds <- sort(c(seconds, seconds[seq(1L, n, by = 2L)] + sample(c(60, 120, 180, 240), ceiling(n / 2), TRUE)))
  seconds
}
# Correlated PATIENT intercepts, not correlated OU innovations or row errors.
R <- diag(nrow(lab))
R[1L, 2L] <- R[2L, 1L] <- .6
b <- matrix(rnorm(nrow(pt) * nrow(lab)), nrow(pt)) %*% chol(R)
b <- sweep(b, 2L, lab$sd_b, "*")

message("Generating artificial lab series")
blocks <- vector("list", nrow(lab))
truth <- list()
add_truth <- function(itemid, param, value) {
  truth[[length(truth) + 1L]] <<- data.frame(itemid = itemid, param = param,
                                           value = as.character(value), stringsAsFactors = FALSE)
}
add_truth("all", "seed", SEED)
add_truth("all", "n_source_patients", nrow(pt))
add_truth("all", "n_synthetic_patients", 600L)
add_truth("all", "gap_short_weight", .8)
add_truth("all", "gap_short_meanlog_hours", log(2))
add_truth("all", "gap_short_sdlog_hours", .75)
add_truth("all", "gap_long_meanlog_hours", log(336))
add_truth("all", "gap_long_sdlog_hours", .5)
add_truth("all", "copd_reference", "No")
add_truth("all", "age_reference", "40-59")
add_truth("all", "gender_reference", "F")
origin <- as.POSIXct("2020-01-01 00:00:00", tz = "UTC")
for (k in seq_len(nrow(lab))) {
  spec <- lab[k, ]
  patients <- if (k == 7L) seq_len(8L) else if (k == 5L) which(pt$gender_public == "F") else seq_len(nrow(pt))
  beta <- base_beta
  rows <- lapply(patients, function(i) {
    n <- if (k == 6L) 1L + i %% 2L else 48L
    seconds <- draw_seconds(n, redraw = k == 8L)
    residual <- if (spec$tier == "ou2") {
      sou <- spec$sigma * sqrt((1 - spec$nugget) / 2)
      draw_residual(seconds / 3600, sou, 2, 0) +
        draw_residual(seconds / 3600, sou, 150, 0) +
        rnorm(length(seconds), sd = spec$sigma * sqrt(spec$nugget))
    } else draw_residual(seconds / 3600, spec$sigma, spec$range, spec$nugget)
    x <- drop(X[i, , drop = FALSE] %*% beta) + b[i, k] + residual
    raw <- inverse_transform(spec$tmu + spec$tsd * x, spec$transform, spec$lambda)
    if (k == 4L) raw <- round(raw)
    # Verify the model/inverse relationship before any duplicate rows are added.
    reconstructed <- inverse_transform(spec$tmu + spec$tsd * x, spec$transform, spec$lambda)
    check(all(is.finite(raw)) && max(abs(raw - reconstructed)) <= if (k == 4L) .5 else 1e-10)
    data.frame(public_patient_id = pt$public_patient_id[i],
               itemid = spec$itemid,
               charttime_parsed = format(origin + i * 86400 + k * 1800 + seconds,
                                        "%Y-%m-%d %H:%M:%S", tz = "UTC"),
               valuenum = raw, category = spec$category, stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  yt <- forward_transform(d$valuenum, spec$transform, spec$lambda)
  observed_mu <- mean(yt)
  observed_sd <- sd(yt)
  scale <- spec$tsd / observed_sd
  ref <- inverse_transform(spec$tmu + spec$tsd * c(-1.2, 1.2), spec$transform, spec$lambda)
  if (k == 4L) ref <- round(ref)
  d$flag <- ifelse(d$valuenum < ref[1L] | d$valuenum > ref[2L], "abnormal", "normal")
  d$ref_range_lower <- ref[1L]
  d$ref_range_upper <- ref[2L]
  blocks[[k]] <- d
  for (param in c("category", "transform", "lambda", "tmu", "tsd", "sd_b", "sigma", "range", "nugget")) {
    add_truth(spec$itemid, param, spec[[param]])
  }
  add_truth(spec$itemid, "expected_tier", spec$tier)
  if (spec$tier == "ou2") {
    add_truth(spec$itemid, "range_fast", 2)
    add_truth(spec$itemid, "range_slow", 150)
    add_truth(spec$itemid, "s2_fast", spec$sigma^2 * (1 - spec$nugget) / 2)
    add_truth(spec$itemid, "s2_slow", spec$sigma^2 * (1 - spec$nugget) / 2)
    add_truth(spec$itemid, "sd_n", spec$sigma * sqrt(spec$nugget))
    add_truth(spec$itemid, "fit_s2_fast", scale^2 * spec$sigma^2 * (1 - spec$nugget) / 2)
    add_truth(spec$itemid, "fit_s2_slow", scale^2 * spec$sigma^2 * (1 - spec$nugget) / 2)
    add_truth(spec$itemid, "fit_sd_n", scale * spec$sigma * sqrt(spec$nugget))
  }
  add_truth(spec$itemid, "expected_reason", if (k == 6L) "few_series" else if (k == 7L) "few_patients" else "")
  add_truth(spec$itemid, "is_integer", k == 4L)
  add_truth(spec$itemid, "n_patients", length(patients))
  add_truth(spec$itemid, "n_unique_rows", nrow(d))
  for (term in names(beta)) {
    add_truth(spec$itemid, paste0("beta_", term), beta[[term]])
    if (k == 5L && term == "gender_publicM") next
    fit_beta <- if (term == "(Intercept)") (spec$tmu + spec$tsd * beta[[term]] - observed_mu) / observed_sd else scale * beta[[term]]
    add_truth(spec$itemid, paste0("fit_beta_", term), fit_beta)
  }
  add_truth(spec$itemid, "fit_tmu", observed_mu)
  add_truth(spec$itemid, "fit_tsd", observed_sd)
  add_truth(spec$itemid, "fit_sd_b", scale * spec$sd_b)
  add_truth(spec$itemid, "fit_sigma", scale * spec$sigma)
  add_truth(spec$itemid, "corr_with_51002", if (k == 1L) .6 else NA_real_)
  if (k == 2L) add_truth(spec$itemid, "corr_with_51001", .6)
}
ev <- do.call(rbind, blocks)
ev$labevent_id <- sprintf("fake_event_%08d", seq_len(nrow(ev)))
source_event_cols <- c("public_patient_id", "labevent_id", "itemid", "charttime_parsed",
                       "valuenum", "category", "flag", "ref_range_lower", "ref_range_upper")
ev <- ev[, source_event_cols]
# Same patient, item, timestamp AND value; not a near-redraw with new noise.
duplicates <- unlist(lapply(c("51001", "51003", "51008"), function(it) which(ev$itemid == it)[1:3]))
ev <- rbind(ev, ev[duplicates, , drop = FALSE])
ev <- ev[order(ev$public_patient_id, ev$charttime_parsed, ev$itemid, ev$labevent_id), ]
pt$n_labs <- as.integer(table(factor(ev$public_patient_id, levels = pt$public_patient_id)))
add_truth("all", "n_exact_duplicate_rows", length(duplicates))

message("Generating artificial Arm A skeleton")
sp <- make_patients(600L, "fake_synthetic_")
# Every synthetic patient has all categories, but only females have the
# single-gender lab, matching the source edge case.
a_rows <- lapply(seq_len(nrow(lab)), function(k) {
  spec <- lab[k, ]
  ids <- if (k == 5L) which(sp$gender_public == "F") else seq_len(nrow(sp))
  n_each <- if (k == 6L) 2L else 16L
  ids <- rep(ids, each = n_each)
  d <- blocks[[k]]
  raw <- rnorm(length(ids), mean(d$valuenum), sd(d$valuenum))
  lo <- d$ref_range_lower[1L]; hi <- d$ref_range_upper[1L]
  data.frame(synthetic_patient_id = sp$public_patient_id[ids],
             gender_public = sp$gender_public[ids], age_group_k5 = sp$age_group_k5[ids],
             race_group_k5 = sp$race_group_k5[ids], insurance_group = sp$insurance_public_coarse[ids],
             copd_public = sp$copd_public[ids], deceased_public = sp$deceased_public[ids],
             n_encounters = sp$n_encounters[ids], itemid = spec$itemid,
             category = spec$category, fluid = "Blood", priority = "ROUTINE",
             flag = ifelse(raw < lo | raw > hi, "abnormal", "normal"), valueuom = "fake_unit",
             valuenum = raw, ref_range_lower = lo, ref_range_upper = hi,
             stringsAsFactors = FALSE)
})
ae <- do.call(rbind, a_rows)
ae <- ae[order(ae$synthetic_patient_id), ]
ae$synthetic_lab_index <- as.integer(ave(seq_len(nrow(ae)), ae$synthetic_patient_id, FUN = seq_along))
ae$synthetic_labevent_id <- sprintf("fake_synthetic_event_%08d", seq_len(nrow(ae)))
# Invalid bounds must leave flags unchanged even when the value is modelled.
bad_bounds <- which(ae$itemid == "51001")[1:4]
ae$ref_range_lower[bad_bounds] <- ae$ref_range_upper[bad_bounds] + 1
# Non-abnormal label is still the modal "normal" label across A.
ae$flag[bad_bounds] <- "normal"
a_event_cols <- c("synthetic_patient_id", "synthetic_labevent_id", "synthetic_lab_index",
                  "gender_public", "age_group_k5", "race_group_k5", "insurance_group",
                  "copd_public", "deceased_public", "n_encounters", "itemid", "category",
                  "fluid", "priority", "flag", "valueuom", "valuenum", "ref_range_lower", "ref_range_upper")
ae <- ae[, a_event_cols]
sp$n_labs <- as.integer(table(factor(ae$synthetic_patient_id, levels = sp$public_patient_id)))
ap <- data.frame(synthetic_patient_id = sp$public_patient_id,
                 gender_public = sp$gender_public, age_group_k5 = sp$age_group_k5,
                 race_group_k5 = sp$race_group_k5, insurance_group = sp$insurance_public_coarse,
                 copd_public = sp$copd_public, n_encounters = sp$n_encounters,
                 deceased_public = sp$deceased_public, n_labs = sp$n_labs,
                 n_rows_patient = sp$n_labs,
                 n_encounters_band_synthetic = ifelse(sp$n_encounters <= 2, "1-2", "3-5"),
                 n_labs_band_synthetic = ifelse(sp$n_labs < 100, "1-99", "100+"),
                 stringsAsFactors = FALSE)
a_patient_cols <- c("synthetic_patient_id", "gender_public", "age_group_k5", "race_group_k5",
                    "insurance_group", "copd_public", "n_encounters", "deceased_public", "n_labs",
                    "n_rows_patient", "n_encounters_band_synthetic", "n_labs_band_synthetic")
check(identical(names(ae), a_event_cols) && identical(names(ap), a_patient_cols))
check(nrow(pt) == 150L && nrow(ap) == 600L && all(ae$synthetic_lab_index >= 1L))
check(all(vapply(split(ae$synthetic_lab_index, ae$synthetic_patient_id),
                 function(x) identical(x, seq_along(x)), logical(1))))
check(any(blocks[[5L]]$valuenum < 0) && all(blocks[[4L]]$valuenum == round(blocks[[4L]]$valuenum)))
check(max(table(blocks[[6L]]$public_patient_id)) == 2L && length(unique(blocks[[7L]]$public_patient_id)) == 8L)
check(length(unique(blocks[[9L]]$public_patient_id)) == 150L &&
        all(table(blocks[[9L]]$public_patient_id) == 48L) && all(blocks[[9L]]$valuenum > 0))
check(sum(duplicated(ev[, c("public_patient_id", "itemid", "charttime_parsed", "valuenum")])) == length(duplicates))
add_truth("all", "n_A_invalid_bounds", length(bad_bounds))

message("Writing fixture files")
files <- c("p/02_patient_summary_baseline.csv", "p/03_internal_analytic_dataset.csv",
           "a/synthetic_A_parametric_patients.csv", "a/synthetic_A_parametric_labevents.csv", "truth.csv")
tables <- list(pt, ev, ap, ae, do.call(rbind, truth))
for (j in seq_along(files)) {
  readr::write_csv(tables[[j]], file.path(outdir, files[[j]]), na = "")
  message(files[[j]])
}
message("Fixture self-check: yes")
