#!/usr/bin/env Rscript
# Wholly artificial SmallCopd-shaped extract with planted effects, for the self-test (fake.sh). Reads no data.
# Usage: Rscript make_fake.R <out_csv>
# Planted truth (latent scale): every lab has a COPD effect of +0.55 and small age/gender effects; patient intercepts
# of labs 51001 and 51002 correlate 0.6; residuals follow an Ornstein-Uhlenbeck process plus measurement error.
# Edge cases: 51004 integer-valued, 51005 female patients only and negative values, 51006 one or two values per series,
# 51007 only 8 patients (too few to model), 51008 near-duplicate redraws, 51009 two-timescale residual, 51010 text-only,
# exact duplicate rows, zero-encounter patients, and nine raw race strings covering all six race groups.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[[1L]])) stop("Usage: Rscript make_fake.R <out_csv>", call. = FALSE)
suppressPackageStartupMessages(library(readr))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20260507L)
check <- function(ok) if (!isTRUE(ok)) stop("Fixture self-check failed", call. = FALSE)
N <- 150L
RACES <- c("WHITE", "WHITE - OTHER EUROPEAN", "BLACK/AFRICAN AMERICAN", "HISPANIC/LATINO - PUERTO RICAN", "ASIAN - CHINESE",
           "UNKNOWN", "PATIENT DECLINED TO ANSWER", "OTHER", "AMERICAN INDIAN/ALASKA NATIVE")

message("Generating artificial patients")
pt <- data.frame(subject_id = 10000000L + sample.int(899999L, N), copd = rep(0:1, length.out = N)[sample.int(N)],
                 gender = rep(c("F", "M"), length.out = N)[sample.int(N)], anchor_age = sample(25:93, N, TRUE),
                 race = sample(RACES, N, TRUE, c(.45, .1, .14, .08, .07, .06, .03, .04, .03)),
                 insurance = sample(c("Medicare", "Medicaid", "Private", "Other"), N, TRUE, c(.5, .15, .25, .1)),
                 n_enc = sample(0:6, N, TRUE, c(.1, .3, .2, .15, .1, .1, .05)), stringsAsFactors = FALSE)
pt$anchor_age[1:5] <- c(30, 50, 70, 85, 92)   # every age band occurs
pt$deceased <- rbinom(N, 1L, .06 + .1 * pt$copd)
X <- cbind(1, pt$copd, (pt$anchor_age - 60) / 10, pt$gender == "M")
base_beta <- c(-.35, .55, .06, .18)
lab <- data.frame(
  itemid = as.character(51001:51009),
  label = paste("Fake lab", 1:9), fluid = c("Blood", "Blood", "Blood", "Blood", "Blood", "Urine", "Blood", "Blood", "Blood"),
  category = c("Chemistry", "Chemistry", "Hematology", "Hematology", "Hematology", "Chemistry", "Hematology", "Chemistry", "Chemistry"),
  transform = c(rep("boxcox", 4L), "yeojohnson", "yeojohnson", "boxcox", "boxcox", "boxcox"),
  lambda = c(0, 0, 0, .5, 1, 1, 0, 0, 0),
  tmu = c(3, 4, 2.5, 30, -2, -1, 3, 3.5, 3), tsd = c(.35, .30, .40, 3, 4, 3, .30, .35, .35),
  sd_b = c(.65, .70, .60, .65, .70, .75, .65, .65, .60), sigma = c(.75, .80, .70, .75, .80, .70, .75, .75, .75),
  range = c(12, 18, 8, 16, 10, NA, 12, 12, NA), nugget = c(.20, .25, .30, .20, .25, NA, .20, .25, .15),
  tier = c(rep("ou", 5L), "ri", "a", "ou", "ou2"), decimals = c(1, 1, 2, 0, 1, 1, 1, 1, 1), stringsAsFactors = FALSE)

inverse_transform <- function(z, kind, lambda) {
  if (kind == "boxcox") return(if (lambda == 0) exp(z) else (1 + lambda * z)^(1 / lambda))
  z  # Yeo-Johnson with lambda 1 is the identity
}
draw_residual <- function(hours, sigma, range, nugget) {
  if (is.na(range)) return(rnorm(length(hours), sd = sigma))
  u <- numeric(length(hours)); ou_var <- sigma^2 * (1 - nugget)
  u[1L] <- rnorm(1L, sd = sqrt(ou_var))
  if (length(hours) > 1L) for (j in 2:length(hours)) {
    rho <- exp(-(hours[j] - hours[j - 1L]) / range)
    u[j] <- rho * u[j - 1L] + sqrt(-expm1(-2 * (hours[j] - hours[j - 1L]) / range) * ou_var) * rnorm(1L)
  }
  u + rnorm(length(hours), sd = sigma * sqrt(nugget))
}
# Whole-minute timestamps, as MIMIC charttimes are: mostly short gaps, some two-week gaps.
draw_minutes <- function(n, redraw = FALSE) {
  short <- runif(n - 1L) < .8
  gaps <- rlnorm(n - 1L, ifelse(short, log(2), log(336)), ifelse(short, .75, .5))
  minutes <- c(0, cumsum(pmax(1, round(gaps * 60))))
  if (redraw) minutes <- sort(c(minutes, minutes[seq(1L, n, by = 2L)] + sample(1:4, ceiling(n / 2), TRUE)))
  minutes
}
R <- diag(nrow(lab)); R[1L, 2L] <- R[2L, 1L] <- .6
b <- sweep(matrix(rnorm(N * nrow(lab)), N) %*% chol(R), 2L, lab$sd_b, "*")

message("Generating artificial lab series")
origin <- as.POSIXct("2150-01-01 00:00:00", tz = "UTC")
rows <- list()
for (k in seq_len(nrow(lab))) {
  spec <- lab[k, ]
  who <- if (k == 7L) seq_len(8L) else if (k == 5L) which(pt$gender == "F") else seq_len(N)
  for (i in who) {
    n <- if (k == 6L) 1L + i %% 2L else 48L
    minutes <- draw_minutes(n, redraw = k == 8L)
    residual <- if (spec$tier == "ou2") {
      sou <- spec$sigma * sqrt((1 - spec$nugget) / 2)
      draw_residual(minutes / 60, sou, 2, 0) + draw_residual(minutes / 60, sou, 150, 0) +
        rnorm(length(minutes), sd = spec$sigma * sqrt(spec$nugget))
    } else draw_residual(minutes / 60, spec$sigma, spec$range, spec$nugget)
    x <- drop(X[i, ] %*% base_beta) + b[i, k] + residual
    raw <- round(inverse_transform(spec$tmu + spec$tsd * x, spec$transform, spec$lambda), spec$decimals)
    rows[[length(rows) + 1L]] <- data.frame(i = i, itemid = spec$itemid, label = spec$label, fluid = spec$fluid,
      category = spec$category, when = origin + i * 86400 + k * 1800 + minutes * 60, valuenum = raw, stringsAsFactors = FALSE)
  }
}
ev <- do.call(rbind, rows)
ref <- do.call(rbind, lapply(split(ev$valuenum, ev$itemid), function(v) quantile(v, c(.1, .9), names = FALSE)))
ev$ref_range_lower <- ref[ev$itemid, 1L]; ev$ref_range_upper <- ref[ev$itemid, 2L]
text_rows <- data.frame(i = rep(seq_len(N), each = 2L), itemid = "51010", label = "Fake text lab", fluid = "Urine",
  category = "Chemistry", when = origin + rep(seq_len(N), each = 2L) * 86400 + c(600, 7800), valuenum = NA_real_,
  ref_range_lower = NA_real_, ref_range_upper = NA_real_, stringsAsFactors = FALSE)
ev <- rbind(ev, text_rows)
dups <- unlist(lapply(c("51001", "51003", "51008"), function(it) which(ev$itemid == it)[1:3]))
ev <- rbind(ev, ev[dups, ])
ev <- ev[order(ev$i, ev$when, ev$itemid), ]

message("Writing the extract")
enc <- lapply(seq_len(N), function(i) if (pt$n_enc[i]) 20000000L + i * 10L + seq_len(pt$n_enc[i]) else integer())
p <- pt[ev$i, ]
hadm <- vapply(ev$i, function(i) if (length(enc[[i]])) as.numeric(enc[[i]][sample.int(length(enc[[i]]), 1L)]) else NA_real_, numeric(1))
stamp <- function(t) format(t, "%m/%d/%Y %H:%M", tz = "UTC")
n <- nrow(ev)
out <- data.frame(
  idx = seq_len(n) - 1L, unnamed = seq_len(n) - 1L, labevent_id = 30000000L + seq_len(n), subject_id = p$subject_id,
  hadm_id = hadm, specimen_id = 40000000L + seq_len(n), itemid = as.integer(ev$itemid), order_provider_id = NA,
  charttime = stamp(ev$when), storetime = stamp(ev$when + 3600),
  value = ifelse(is.na(ev$valuenum), "POS", format(ev$valuenum, trim = TRUE)), valuenum = ev$valuenum,
  valueuom = ifelse(is.na(ev$valuenum), NA, "mg/dL"), ref_range_lower = ev$ref_range_lower, ref_range_upper = ev$ref_range_upper,
  flag = ifelse(!is.na(ev$valuenum) & (ev$valuenum < ev$ref_range_lower | ev$valuenum > ev$ref_range_upper), "abnormal", NA),
  priority = ifelse(ev$i %% 4L == 0L, "STAT", "ROUTINE"), comments = NA, lab_events_hosp = 1L, label = ev$label,
  fluid = ev$fluid, category = ev$category, gender = p$gender, anchor_age = p$anchor_age, anchor_year = 2150L,
  anchor_year_group = "2011 - 2013", dod = NA, age_group = NA, copd = p$copd, deceased = p$deceased,
  insurance = p$insurance, race = p$race, language = "ENGLISH", marital_status = "MARRIED", stringsAsFactors = FALSE)
names(out)[1:2] <- c("", "Unnamed: 0")
check(ncol(out) == 34L && length(unique(out$subject_id)) == N && any(pt$n_enc == 0L) && sum(duplicated(out[, c("subject_id", "itemid", "charttime", "valuenum")])) >= 9L)
check(length(unique(out$subject_id[out$itemid == 51007L])) == 8L && all(out$gender[out$itemid == 51005L] == "F"))
dir.create(dirname(args[[1L]]), recursive = TRUE, showWarnings = FALSE)
write_csv(out, args[[1L]], na = "")
message(basename(args[[1L]]))
message("Fixture self-check: yes")
