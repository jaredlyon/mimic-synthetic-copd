# ARM E: smoothed-bootstrap hybrid with optional proper bootstrap and parameter draws.
# Inputs: 03_internal_analytic_dataset.csv, 02_patient_summary_baseline.csv, OUTPUT_DIR.
# Whole-patient bootstrap and smoothed panel counts keep patient/lab totals coherent.
# CART resynthesizes race, insurance, then deceased status; donor self-matches are redrawn.
# RESYNTH_BY_COPD=1 resamples within a leaf from donors of the same COPD status; COUNT_SHRINK=1 keeps the spread of smoothed encounter counts.
# Raw-z mixed models include COPD x time, age and gender.
# Exact-cell residual-window donors exclude the skeleton original, with broader-cell fallback.
# Variability-matched two-donor blending has optional difference-scaled jitter (PAIR_JITTER_SD=0).
# REVERSE_PROB (0.5) reverses windows; PAIR_CANDIDATES (20) limits closest-SD partners.
# Stitched series use skeleton-donor timing, appending population gaps when needed.
# Iterative slope calibration precedes source-precision rounding and clamping.
# Outputs: synthetic_E_{patients,labevents}.csv; validation_E_{privacy_noncopying,summary}.csv.
# Privacy checks stay in files; source rows/fits stay in memory; console is stages/files/yes-no.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, env, default) if (length(args) >= i && nzchar(args[[i]])) args[[i]] else Sys.getenv(env, default)
EVENT_FILE <- arg(1, "EVENT_FILE", "03_internal_analytic_dataset.csv")
PATIENT_FILE <- arg(2, "PATIENT_FILE", "02_patient_summary_baseline.csv")
OUTPUT_DIR <- arg(3, "OUTPUT_DIR", "synthetic_arm_E_outputs")
SEED <- as.numeric(Sys.getenv("SEED", "20260507"))
MIN_PATIENTS <- as.numeric(Sys.getenv("MIN_PATIENTS", "11"))
N_SYN_FACTOR <- as.numeric(Sys.getenv("N_SYN_FACTOR", "10"))
PROPER <- as.numeric(Sys.getenv("PROPER", "0"))
PARAM_DRAW <- as.numeric(Sys.getenv("PARAM_DRAW", "1"))
CALIBRATE <- as.numeric(Sys.getenv("CALIBRATE", "1"))
CALIBRATE_ITER <- as.numeric(Sys.getenv("CALIBRATE_ITER", "2"))
NCORES <- as.numeric(Sys.getenv("NCORES", "2"))
COUNT_BW_SCALE <- as.numeric(Sys.getenv("COUNT_BW_SCALE", "3.5"))
LEVEL_BW_SCALE <- as.numeric(Sys.getenv("LEVEL_BW_SCALE", "1.0"))
VALUE_JITTER_SD <- as.numeric(Sys.getenv("VALUE_JITTER_SD", "0.15"))
GAP_JITTER_LOGSD <- as.numeric(Sys.getenv("GAP_JITTER_LOGSD", "0.1"))
JITTER_FLOOR <- as.numeric(Sys.getenv("JITTER_FLOOR", "0.5"))
PAIR_WEIGHT <- as.numeric(Sys.getenv("PAIR_WEIGHT", "0.5"))
PAIR_JITTER_SD <- as.numeric(Sys.getenv("PAIR_JITTER_SD", "0"))
LAB_COUNT_LOGSD <- as.numeric(Sys.getenv("LAB_COUNT_LOGSD", "0.2"))
RESYNTH_CATS <- as.numeric(Sys.getenv("RESYNTH_CATS", "1"))
RESYNTH_BY_COPD <- as.numeric(Sys.getenv("RESYNTH_BY_COPD", "0"))
COUNT_SHRINK <- as.numeric(Sys.getenv("COUNT_SHRINK", "0"))
REVERSE_PROB <- as.numeric(Sys.getenv("REVERSE_PROB", "0.5"))
PAIR_CANDIDATES <- as.numeric(Sys.getenv("PAIR_CANDIDATES", "20"))
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source(file.path(self_dir, "arm_C_shared.R"))

# Prefer primaries three values longer so random windows can avoid the donor prefix.
PRIMARY_LENGTH_MARGIN <- 3
COV <- c("copd_public", "age_group_k5", "gender_public")
CATEGORICAL <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
COUNTS <- c("n_encounters", "n_labs")
PROFILE <- c(CATEGORICAL, COUNTS)
PATIENT_COLS <- c("synthetic_patient_id", PROFILE)
EVENT_COLS <- c("synthetic_patient_id", "synthetic_labevent_id", "synthetic_lab_index",
  CATEGORICAL, "n_encounters", "itemid", "category", "fluid", "priority", "flag", "valueuom",
  "valuenum", "ref_range_lower", "ref_range_upper", "hours_since_series_start")
# sample(x, 1) treats a lone numeric index as a range; always sample positions.
one <- function(x) x[sample.int(length(x), 1L)]


window <- function(index, n, s_dev, s_gaps, s_size, s_sd, pool, pair_info, excluded) {
  m <- s_size[index]
  take <- min(m, n)
  start <- if (m - n + 1L >= 2L) 1L + sample.int(m - n, 1L) else 1L
  ix <- seq.int(start, length.out = take)
  dev <- s_dev[[index]][ix]
  gaps <- if (take > 1L) s_gaps[[index]][ix[-length(ix)]] else numeric()
  if (REVERSE_PROB > 0 && runif(1L) < REVERSE_PROB) {
    dev <- rev(dev); gaps <- rev(gaps)
  }
  partner <- integer(); pair_fallback <- TRUE
  candidates <- pool[s_size[pool] >= take & !pair_info$orig_pid[pool] %in%
    c(pair_info$orig_pid[index], excluded)]
  if (length(candidates)) {
    closest <- head(candidates[order(abs(pair_info$sd_dev[candidates] - pair_info$sd_dev[index]))], PAIR_CANDIDATES)
    partner <- one(closest)
    partner_start <- sample.int(s_size[partner] - take + 1L, 1L)
    partner_ix <- seq.int(partner_start, length.out = take)
    partner_dev <- s_dev[[partner]][partner_ix]
    if (REVERSE_PROB > 0 && runif(1L) < REVERSE_PROB) partner_dev <- rev(partner_dev)
    dev <- sqrt(1 - PAIR_WEIGHT) * dev + sqrt(PAIR_WEIGHT) * partner_dev
    pair_fallback <- FALSE
  }
  if (pair_fallback) {
    dev <- dev * sqrt(1 - VALUE_JITTER_SD^2) + rnorm(take, 0, VALUE_JITTER_SD * s_sd[index])
  }
  if (!pair_fallback && PAIR_JITTER_SD > 0) {
    difference_sd <- if (take >= 3L) sd(diff(dev)) else 0
    if (!is.finite(difference_sd)) difference_sd <- 0
    dev <- dev * sqrt(1 - PAIR_JITTER_SD^2) +
      rnorm(take, 0, PAIR_JITTER_SD * difference_sd / sqrt(2))
  }
  list(dev = dev, partner = partner, pair_fallback = pair_fallback, gaps = gaps)
}

transplant <- function(first, pool, n, q, gm, s_level, s_dev, s_gaps, s_size, s_sd, smoothing, timing_gaps, pair_info, excluded) {
  draw <- window(first, n, s_dev, s_gaps, s_size, s_sd, pool, pair_info, excluded)
  partners <- draw$partner
  segments <- 1L; pair_fallbacks <- as.integer(draw$pair_fallback)
  filled <- length(draw$dev)
  stitched <- filled < n
  dev <- numeric(n); gaps <- numeric(n - 1L)
  dev[seq_len(filled)] <- draw$dev
  if (filled > 1L) gaps[seq_len(filled - 1L)] <- draw$gaps
  used <- integer(n); used[1L] <- first; n_used <- 1L
  while (filled < n) {
    candidates <- setdiff(pool, used[seq_len(n_used)])
    if (!length(candidates)) candidates <- pool
    donor <- one(candidates)
    next_draw <- window(donor, n - filled, s_dev, s_gaps, s_size, s_sd, pool, pair_info, excluded)
    partners <- c(partners, next_draw$partner)
    segments <- segments + 1L; pair_fallbacks <- pair_fallbacks + as.integer(next_draw$pair_fallback)
    take <- length(next_draw$dev)
    dev[filled + seq_len(take)] <- next_draw$dev
    filled <- filled + take
    n_used <- n_used + 1L; used[n_used] <- donor
  }
  shrink <- if (smoothing$variance > 0) sqrt(1 + smoothing$bw^2 / smoothing$variance) else 1
  level <- smoothing$mean + (s_level[first] - smoothing$mean + rnorm(1L, 0, smoothing$bw)) / shrink
  if (stitched) {
    own <- head(timing_gaps, n - 1L)
    gaps <- numeric(n - 1L)
    if (length(own)) gaps[seq_along(own)] <- own
    missing <- n - 1L - length(own)
    if (missing > 0L) gaps[length(own) + seq_len(missing)] <-
      diff(draw_hours(rep(1L, missing + 1L), rep(q, missing + 1L), gm$Q, gm$pooled))
  }
  gaps <- pmax(gaps * exp(rnorm(n - 1L, 0, GAP_JITTER_LOGSD)), MIN_GAP_HOURS)
  hours <- cumsum(c(0, gaps))
  if (any(!is.finite(hours)) || hours[1L] != 0 || any(diff(hours) <= 0)) stop("Generation self-check failed")
  list(e = level + dev, hours = hours, stitched = stitched,
    used = unique(c(used[seq_len(n_used)], partners)), segments = segments, pair_fallbacks = pair_fallbacks)
}

mean_data <- function(model, nd) {
  for (v in names(model$levels)) {
    x <- as.character(nd[[v]]); x[!x %in% model$levels[[v]]] <- model$levels[[v]][1L]
    nd[[v]] <- factor(x, levels = model$levels[[v]])
  }
  nd
}

mean_matrix <- function(model, nd) model.matrix(model$formula, data = mean_data(model, nd))

fit_mean <- function(dat) {
  levels <- lapply(setNames(COV, COV), function(v) sort(unique(dat[[v]])))
  varying <- COV[lengths(levels) > 1L]
  for (v in varying) dat[[v]] <- factor(dat[[v]], levels = levels[[v]])
  fixed <- c(if ("copd_public" %in% varying) "copd_public * yrs" else "yrs", setdiff(varying, "copd_public"))
  formula <- as.formula(paste("~", paste(fixed, collapse = " + ")))
  model <- list(formula = formula, levels = levels[varying])
  X <- mean_matrix(model, dat)
  fit <- suppressMessages(tryCatch(lme4::lmer(as.formula(paste("z", deparse(formula), "+ (1 | instance)")),
    data = dat, control = lme4::lmerControl(calc.derivs = FALSE)), error = function(e) NULL))
  mixed <- !is.null(fit)
  beta <- if (mixed) lme4::fixef(fit) else {
    fit <- tryCatch(lm(as.formula(paste("z", paste(deparse(formula), collapse = " "))), data = dat), error = function(e) NULL)
    if (is.null(fit)) numeric() else coef(fit)
  }
  model$beta <- setNames(numeric(ncol(X)), colnames(X))
  common <- intersect(names(beta), names(model$beta))
  model$beta[common] <- beta[common]
  model$beta[!is.finite(model$beta)] <- 0
  e <- dat$z - drop(X %*% model$beta)
  covariance <- if (is.null(fit)) NULL else tryCatch(as.matrix(vcov(fit)), error = function(e) NULL)
  list(model = model, e = e, mixed = mixed, covariance = covariance)
}

draw_mean <- function(model, covariance) {
  if (PARAM_DRAW == 0L || is.null(covariance) || !nrow(covariance) ||
      any(!is.finite(covariance)) || !isSymmetric(covariance) ||
      is.null(rownames(covariance)) || !all(rownames(covariance) %in% names(model$beta))) return(model)
  root <- tryCatch(chol(covariance), error = function(e) NULL)
  if (is.null(root)) return(model)
  terms <- rownames(covariance)
  draw <- model$beta[terms] + drop(t(root) %*% rnorm(length(terms)))
  if (all(is.finite(draw))) model$beta[terms] <- draw
  model
}

calibrate_mean <- function(model, dat) {
  unchanged <- list(z = dat$z, calibrated = FALSE)
  if (CALIBRATE == 0L || n_distinct(dat$pid) < MIN_PATIENTS) return(unchanged)
  dat <- mean_data(model, dat)
  X <- model.matrix(model$formula, data = dat)
  fixed <- paste(deparse(model$formula), collapse = " ")
  fit <- suppressMessages(tryCatch(lme4::lmer(as.formula(paste("z", fixed, "+ (1 | pid)")),
    data = dat, control = lme4::lmerControl(calc.derivs = FALSE)), error = function(e) NULL))
  if (!is.null(fit)) {
    beta <- lme4::fixef(fit)
  } else {
    fit <- tryCatch(lm(as.formula(paste("z", fixed)), data = dat), error = function(e) NULL)
    if (is.null(fit)) return(unchanged)
    beta <- coef(fit)
  }
  beta_syn <- setNames(numeric(ncol(X)), colnames(X))
  common <- intersect(names(beta_syn), names(beta))
  beta_syn[common] <- beta[common]
  beta_syn[is.na(beta_syn)] <- 0
  if (any(!is.finite(beta_syn))) return(unchanged)
  z <- dat$z + drop(X %*% (model$beta - beta_syn))
  if (any(!is.finite(z))) return(unchanged)
  list(z = z, calibrated = TRUE)
}

smooth_count <- function(source, donors) {
  positive <- source > 0
  result <- numeric(length(donors)); active <- which(source[donors] > 0)
  x <- log(source[positive])
  if (!length(active)) return(result)
  m <- mean(x); s <- sd(x)
  h <- if (is.finite(s) && s > 0) COUNT_BW_SCALE * 1.06 * s * length(x)^(-1 / 5) else 0
  xd <- log(source[donors[active]])
  # Retain centered arithmetic so cleanup preserves seeded output exactly.
  xp <- if (COUNT_SHRINK == 1L && h > 0) m + (xd - m + h * rnorm(length(active))) / sqrt(1 + h^2 / s^2) else m + (xd - m) + h * rnorm(length(active))
  result[active] <- pmax(1, round(exp(xp)))
  if (any(!is.finite(result)) || any(result > .Machine$integer.max)) stop("Invalid generated counts")
  as.integer(result)
}

draw_patient_counts <- function(inst_pt, donors) {
  encounters <- smooth_count(inst_pt$n_encounters, donors)
  list(encounters = encounters, scale = exp(rnorm(length(donors), 0, LAB_COUNT_LOGSD)))
}

fit_profile_tree <- function(inst_pt, target) {
  if (n_distinct(inst_pt[[target]]) < 2L) return(NULL)
  categorical <- c("gender_public", "age_group_k5", "copd_public",
    if (target == "deceased_public") c("race_group_k5", "insurance_group") else
      c("deceased_public", if (target == "insurance_group") "race_group_k5"))
  dat <- as.data.frame(inst_pt[, c(target, categorical)])
  levels <- lapply(dat[categorical], function(x) sort(unique(x)))
  for (v in categorical) dat[[v]] <- factor(dat[[v]], levels = levels[[v]])
  dat[[target]] <- factor(dat[[target]])
  dat$log_encounters <- log1p(inst_pt$n_encounters)
  dat$log_labs <- log1p(inst_pt$n_labs)
  predictors <- c(categorical, "log_encounters", "log_labs")
  fit <- tryCatch(rpart::rpart(reformulate(predictors, response = target), data = dat,
    method = "class", control = rpart::rpart.control(minbucket = 5L, cp = 1e-4, xval = 0L)),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  list(fit = fit, levels = levels, pools = split(seq_len(nrow(inst_pt)), fit$where),
    values = inst_pt[[target]], copd = inst_pt$copd_public)
}

resynthesize_rows <- function(patients, rows, models) {
  if (RESYNTH_CATS == 0L || !length(rows)) return(patients)
  nd <- as.data.frame(patients[rows, ])
  nd$log_encounters <- log1p(nd$n_encounters)
  nd$log_labs <- log1p(nd$n_labs)
  for (target in names(models)) {
    model <- models[[target]]
    if (is.null(model)) next
    predictors <- nd
    for (v in names(model$levels)) {
      x <- as.character(predictors[[v]])
      x[!x %in% model$levels[[v]]] <- model$levels[[v]][1L]
      predictors[[v]] <- factor(x, levels = model$levels[[v]])
    }
    leaf <- tryCatch({
      frame <- model.frame(delete.response(model$fit$terms), data = predictors,
        xlev = attr(model$fit, "xlevels"), na.action = na.pass)
      as.character(rpart:::pred.rpart(model$fit, rpart:::rpart.matrix(frame)))
    }, error = function(e) NULL)
    if (is.null(leaf)) next
    by_leaf <- split(seq_len(nrow(nd)), leaf)
    for (key in names(by_leaf)) {
      pool <- model$pools[[key]]
      if (!length(pool)) next
      query <- by_leaf[[key]]
      if (RESYNTH_BY_COPD == 1L) {
        # Same COPD status within the leaf, so the leaf keeps its COPD-by-category link.
        for (status in unique(nd$copd_public[query])) {
          q <- query[nd$copd_public[query] == status]
          sub <- pool[model$copd[pool] == status]
          if (!length(sub)) sub <- pool
          nd[[target]][q] <- model$values[sub[sample.int(length(sub), length(q), replace = TRUE)]]
        }
      } else nd[[target]][query] <- model$values[pool[sample.int(length(pool), length(query), replace = TRUE)]]
    }
  }
  patients[rows, names(models)] <- nd[, names(models), drop = FALSE]
  patients
}

profile_keys <- function(patients) {
  parts <- lapply(PROFILE, function(v) {
    x <- if (v %in% COUNTS) sprintf("%.0f", patients[[v]]) else as.character(patients[[v]])
    paste0(nchar(x, type = "bytes"), ":", x)
  })
  do.call(paste0, parts)
}

reporting_decimals <- function(v) {
  for (k in 0:4) {
    scaled <- v * 10^k
    if (all(is.finite(scaled) & abs(scaled - round(scaled)) < 1e-6)) return(k)
  }
  NA_integer_
}

draw_skeleton_counts <- function(skeleton, scale) {
  count <- stochastic_round(skeleton$size * scale[skeleton$pidx])
  count[skeleton$numeric_value] <- pmax(1, count[skeleton$numeric_value])
  if (any(!is.finite(count)) || any(count > .Machine$integer.max)) stop("Invalid generated counts")
  count
}

make_skeleton <- function(recipients, original, active, groups, scale) {
  skeleton <- tibble::tibble(pidx = recipients, public_patient_id = original[recipients],
    active = active[recipients]) %>% filter(active) %>% inner_join(groups, by = "public_patient_id")
  skeleton$count <- draw_skeleton_counts(skeleton, scale)
  skeleton$extra <- 0L
  skeleton
}

patient_lab_counts <- function(skeleton, n) {
  totals <- numeric(n)
  if (nrow(skeleton)) {
    summed <- rowsum(skeleton$count, skeleton$pidx, reorder = FALSE)
    totals[as.integer(rownames(summed))] <- summed[, 1L]
  }
  if (any(totals > .Machine$integer.max)) stop("Invalid generated counts")
  as.integer(totals)
}

stochastic_round <- function(x) floor(x) + as.integer(runif(length(x)) < x - floor(x))

profile_privacy_compare <- function(query, reference, scale) {
  if (!nrow(query) || !nrow(reference)) return(c(exact = NA_real_, nn = NA_real_, n = 0))
  qnum <- sweep(log1p(as.matrix(query[COUNTS])), 2, scale, `/`)
  rnum <- sweep(log1p(as.matrix(reference[COUNTS])), 2, scale, `/`)
  exact <- logical(nrow(query)); nearest <- numeric(nrow(query))
  for (i in seq_len(nrow(query))) {
    mismatch <- integer(nrow(reference))
    for (v in CATEGORICAL) mismatch <- mismatch + (reference[[v]] != query[[v]][i])
    delta <- sweep(rnum, 2, qnum[i, ], `-`)
    nearest[i] <- min(mismatch + rowSums(abs(delta)))
    same <- mismatch == 0L
    for (v in COUNTS) same <- same & reference[[v]] == query[[v]][i]
    exact[i] <- any(same)
  }
  c(exact = mean(exact), nn = median(nearest), n = nrow(query))
}

panel_counts <- function(pid, itemid, patients, labs) {
  ans <- matrix(0L, nrow = length(patients), ncol = length(labs))
  p <- match(pid, patients); k <- match(itemid, labs)
  keep <- !is.na(p) & !is.na(k)
  ans[] <- tabulate(p[keep] + (k[keep] - 1L) * length(patients), nbins = length(ans))
  ans
}

panel_privacy_compare <- function(query, reference) {
  query <- query[rowSums(query) > 0, , drop = FALSE]
  reference <- reference[rowSums(reference) > 0, , drop = FALSE]
  if (!nrow(query) || !nrow(reference)) return(c(exact = NA_real_, nn = NA_real_, n = 0))
  qlog <- log1p(query); rlog <- log1p(reference)
  exact <- logical(nrow(query)); nearest <- numeric(nrow(query))
  for (i in seq_len(nrow(query))) {
    exact[i] <- any(rowSums(sweep(reference, 2, query[i, ], `!=`)) == 0)
    nearest[i] <- min(rowSums(abs(sweep(rlog, 2, qlog[i, ], `-`))))
  }
  c(exact = mean(exact), nn = median(nearest), n = nrow(query))
}

main <- function() {
  settings <- c(SEED, MIN_PATIENTS, N_SYN_FACTOR, PROPER, PARAM_DRAW, CALIBRATE, CALIBRATE_ITER, NCORES,
    COUNT_BW_SCALE, LEVEL_BW_SCALE, VALUE_JITTER_SD, GAP_JITTER_LOGSD, LAB_COUNT_LOGSD,
    JITTER_FLOOR, PAIR_WEIGHT, RESYNTH_CATS, PAIR_JITTER_SD, REVERSE_PROB, PAIR_CANDIDATES, RESYNTH_BY_COPD, COUNT_SHRINK)
  integers <- c(SEED, MIN_PATIENTS, PROPER, PARAM_DRAW, CALIBRATE, CALIBRATE_ITER, NCORES, RESYNTH_CATS, PAIR_CANDIDATES, RESYNTH_BY_COPD, COUNT_SHRINK)
  if (any(!is.finite(settings)) || any(integers != round(integers)) ||
      abs(SEED) > .Machine$integer.max || MIN_PATIENTS < 2L || N_SYN_FACTOR <= 0 ||
      !PROPER %in% c(0L, 1L) || !PARAM_DRAW %in% c(0L, 1L) || !CALIBRATE %in% c(0L, 1L) ||
      !RESYNTH_BY_COPD %in% c(0L, 1L) || !COUNT_SHRINK %in% c(0L, 1L) ||
      !RESYNTH_CATS %in% c(0L, 1L) || NCORES < 1L || NCORES > .Machine$integer.max ||
      CALIBRATE_ITER < 1L || CALIBRATE_ITER > .Machine$integer.max || PAIR_CANDIDATES < 1 ||
      any(c(COUNT_BW_SCALE, LEVEL_BW_SCALE, VALUE_JITTER_SD, GAP_JITTER_LOGSD, LAB_COUNT_LOGSD, JITTER_FLOOR) < 0) ||
      VALUE_JITTER_SD > 1 || PAIR_WEIGHT < 0 || PAIR_WEIGHT >= 1 ||
      PAIR_JITTER_SD < 0 || PAIR_JITTER_SD > 0.5 || REVERSE_PROB < 0 || REVERSE_PROB > 1) stop("Invalid settings")
  set.seed(SEED)
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  message("Reading inputs")
  pt <- read_csv(PATIENT_FILE, col_types = cols(.default = col_character()), progress = FALSE,
    col_select = c(public_patient_id, gender_public, age_group_k5, race_group_k5,
      insurance_public_coarse, copd_public, deceased_public, n_encounters, n_labs)) %>%
    rename(insurance_group = insurance_public_coarse) %>% distinct(public_patient_id, .keep_all = TRUE)
  for (v in CATEGORICAL) pt[[v]] <- if (v %in% c("copd_public", "deceased_public")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
  for (v in COUNTS) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
  if (nrow(pt) < 2L || anyNA(pt$public_patient_id) || any(!nzchar(trimws(pt$public_patient_id))) ||
      any(!is.finite(as.matrix(pt[COUNTS])))) stop("Invalid patient summary")
  N <- N_SYN_FACTOR * nrow(pt)
  if (!is.finite(N) || N < 1 || N != round(N) || N > .Machine$integer.max) stop("Invalid settings")
  all_ev <- read_csv(EVENT_FILE, col_types = cols(.default = col_character()), progress = FALSE,
    col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum,
      ref_range_lower, ref_range_upper, flag, category, any_of(c("fluid", "priority", "valueuom"))))
  for (v in setdiff(c("fluid", "priority", "valueuom"), names(all_ev))) all_ev[[v]] <- NA_character_
  all_ev <- all_ev %>%
    mutate(itemid = as.character(itemid), valuenum = as.numeric(valuenum),
      t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600,
      category = clean_chr(category)) %>% filter(public_patient_id %in% pt$public_patient_id)
  num_ev <- all_ev %>% filter(is.finite(valuenum), is.finite(t))
  ded_ev <- num_ev %>% distinct(public_patient_id, itemid, charttime_parsed, valuenum, .keep_all = TRUE) %>%
    arrange(public_patient_id, itemid, t, labevent_id) %>% group_by(public_patient_id, itemid) %>%
    mutate(hours = t - min(t)) %>% ungroup()
  items <- num_ev %>% group_by(itemid) %>% summarise(mu = mean(valuenum), sd = sd(valuenum),
    n_patients = n_distinct(public_patient_id), category = names(which.max(table(category))),
    decimals = reporting_decimals(valuenum), .groups = "drop") %>%
    mutate(eligible = n_patients >= MIN_PATIENTS & is.finite(sd) & sd > 0)
  eligible <- which(items$eligible)
  if (!length(eligible)) stop("No numeric labs")
  message("Preparing lab marginals")
  ded_by_lab <- split(seq_len(nrow(ded_ev)), ded_ev$itemid)
  marginals <- lapply(items$itemid[eligible], function(id) lab_marginal(ded_ev$valuenum[ded_by_lab[[id]]]))
  fields <- c("transform", "lambda", "tmu", "tsd", "is_integer", "q005", "q995")
  for (name in fields) {
    items[[name]] <- if (name == "transform") rep(NA_character_, nrow(items)) else if (name == "is_integer") rep(NA, nrow(items)) else rep(NA_real_, nrow(items))
    items[[name]][eligible] <- vapply(marginals, function(m) m[[name]], marginals[[1L]][[name]])
  }
  laws <- all_ev %>% filter(is.finite(valuenum)) %>% group_by(itemid) %>%
    summarise(mu = mean(valuenum), sd = sd(valuenum), q005 = quantile(valuenum, .005, type = 7),
      q995 = quantile(valuenum, .995, type = 7), .groups = "drop")
  laws$sd[!is.finite(laws$sd)] <- 0
  matched <- match(laws$itemid, items$itemid)
  laws$decimals <- items$decimals[matched]
  available <- which(!is.na(matched))
  laws$mu[available] <- items$mu[matched[available]]
  laws$sd[available] <- items$sd[matched[available]]
  laws$sd[!is.finite(laws$sd)] <- 0

  message("Fitting bootstrap mean models")
  inst <- tibble::tibble(instance = paste0("i", seq_len(nrow(pt))),
    orig_pid = if (PROPER == 1L) pt$public_patient_id[sample.int(nrow(pt), nrow(pt), replace = TRUE)] else pt$public_patient_id)
  inst_pt <- inst %>% left_join(pt, by = c("orig_pid" = "public_patient_id"))
  inst_ev <- inst %>% inner_join(ded_ev %>% filter(itemid %in% items$itemid[eligible]) %>%
    select(public_patient_id, itemid, t, hours, valuenum), by = c("orig_pid" = "public_patient_id"))
  inst_ev$category <- items$category[match(inst_ev$itemid, items$itemid)]
  inst_ev <- inst_ev %>% left_join(inst_pt %>% select(instance, all_of(COV)), by = "instance")
  k <- match(inst_ev$itemid, items$itemid)
  inst_ev$z <- (inst_ev$valuenum - items$mu[k]) / items$sd[k]
  inst_ev$yrs <- inst_ev$hours / 8766
  fit_rows <- split(seq_len(nrow(inst_ev)), inst_ev$itemid)
  fits <- parallel::mclapply(fit_rows, function(ix) fit_mean(as.data.frame(inst_ev[ix, ])), mc.cores = NCORES)
  inst_ev$e <- numeric(nrow(inst_ev))
  for (id in names(fits)) inst_ev$e[fit_rows[[id]]] <- fits[[id]]$e
  models <- lapply(fits, function(fit) draw_mean(fit$model, fit$covariance))
  mixed <- vapply(fits, `[[`, logical(1), "mixed")
  rm(fits)
  series <- inst_ev %>% group_by(instance, orig_pid, itemid, category) %>%
    summarise(level = mean(e), dev = list(e - mean(e)), gaps = list(pmax(diff(t), MIN_GAP_HOURS)), .groups = "drop") %>%
    mutate(size = lengths(dev), sd_dev = vapply(dev, function(v) if (length(v) >= 2L) sd(v) else 0, numeric(1)))
  sd_lab <- vapply(split(series$dev, series$itemid), function(dev) {
    s <- sd(unlist(dev, use.names = FALSE)); if (is.finite(s)) s else 0
  }, numeric(1))
  timing <- ded_ev %>% filter(itemid %in% items$itemid[eligible]) %>% group_by(itemid, public_patient_id) %>%
    summarise(gaps = list(pmax(diff(t), MIN_GAP_HOURS)), .groups = "drop")
  source_gaps <- lapply(split(timing, timing$itemid), function(dat) setNames(dat$gaps, dat$public_patient_id))
  rm(timing)
  gm <- gap_quantiles(inst_ev %>% transmute(key = itemid,
    series = vctrs::vec_group_id(across(c(instance, itemid))), t))
  rm(inst_ev)

  message("Generating synthetic patients and skeletons")
  donors <- sample.int(nrow(inst), N, replace = TRUE)
  syn_pat <- inst_pt[donors, PROFILE]
  syn_pat$synthetic_patient_id <- sprintf("E_%06d", seq_len(N))
  count_draw <- draw_patient_counts(inst_pt, donors)
  syn_pat$n_encounters <- count_draw$encounters
  syn_pat <- syn_pat[, PATIENT_COLS]
  skeleton_orig <- inst$orig_pid[donors]
  count_scale <- count_draw$scale
  all_ev <- all_ev %>% mutate(numeric_value = is.finite(valuenum)) %>%
    arrange(public_patient_id, itemid, numeric_value, t, labevent_id)
  groups <- all_ev %>% group_by(public_patient_id, itemid, numeric_value) %>%
    summarise(size = n(), .groups = "drop")
  # Contiguous donor/status groups let rep expand millions of rows without row loops.
  groups$start <- cumsum(c(1L, head(groups$size, -1L)))
  skeleton <- make_skeleton(seq_len(N), skeleton_orig, inst_pt$n_labs[donors] > 0, groups, count_scale)
  targets <- c("race_group_k5", "insurance_group", "deceased_public")
  profile_models <- if (RESYNTH_CATS == 1L) setNames(lapply(targets, function(target)
    fit_profile_tree(inst_pt, target)), targets) else list()
  resynth_needed <- seq_len(N)
  replicated_profiles <- function(rows = seq_len(N)) {
    keys <- profile_keys(syn_pat[rows, PROFILE])
    rows[keys == profile_keys(inst_pt[donors[rows], PROFILE])]
  }
  repeat {
    syn_pat$n_labs <- patient_lab_counts(skeleton, N)
    syn_pat <- resynthesize_rows(syn_pat, resynth_needed, profile_models)
    by_patient <- split(seq_len(nrow(skeleton)), skeleton$pidx)
    for (attempt in seq_len(20L)) {
      repeated <- replicated_profiles()
      if (!length(repeated)) break
      changed <- repeated
      positive <- repeated[inst_pt$n_encounters[donors[repeated]] > 0]
      syn_pat$n_encounters[positive] <- smooth_count(inst_pt$n_encounters, donors[positive])
      repeated <- repeated[inst_pt$n_encounters[donors[repeated]] == 0]
      count_scale[repeated] <- exp(rnorm(length(repeated), 0, LAB_COUNT_LOGSD))
      rows <- unlist(by_patient[as.character(repeated)], use.names = FALSE)
      skeleton$count[rows] <- draw_skeleton_counts(skeleton[rows, ], count_scale)
      skeleton$extra[rows] <- 0L
      totals <- patient_lab_counts(skeleton[rows, ], N)
      syn_pat$n_labs[repeated] <- totals[repeated]
      syn_pat <- resynthesize_rows(syn_pat, changed, profile_models)
    }
    repeated <- replicated_profiles()
    positive <- repeated[inst_pt$n_encounters[donors[repeated]] > 0]
    while (length(positive)) {
      delta <- sample(c(-1L, 1L), length(positive), replace = TRUE)
      delta[syn_pat$n_encounters[positive] <= 1L] <- 1L
      delta[syn_pat$n_encounters[positive] >= .Machine$integer.max] <- -1L
      syn_pat$n_encounters[positive] <- syn_pat$n_encounters[positive] + delta
      syn_pat <- resynthesize_rows(syn_pat, positive, profile_models)
      positive <- replicated_profiles(positive)
    }
    repeated <- repeated[inst_pt$n_encounters[donors[repeated]] == 0]
    repick <- integer()
    for (i in repeated) {
      rows <- by_patient[[as.character(i)]]
      numeric <- rows[skeleton$numeric_value[rows] & skeleton$count[rows] > 0]
      if (!length(numeric)) { repick <- c(repick, i); next }
      extra <- numeric[which.max(skeleton$count[numeric])]
      repeat {
        if (syn_pat$n_labs[i] >= .Machine$integer.max) stop("Invalid generated counts")
        skeleton$count[extra] <- skeleton$count[extra] + 1L
        skeleton$extra[extra] <- skeleton$extra[extra] + 1L
        syn_pat$n_labs[i] <- syn_pat$n_labs[i] + 1L
        syn_pat <- resynthesize_rows(syn_pat, i, profile_models)
        if (!length(replicated_profiles(i))) break
      }
    }
    syn_pat$n_labs <- patient_lab_counts(skeleton, N)
    if (!length(repick)) break
    # A zero-encounter skeleton without numeric rows cannot use the extra-row fallback.
    for (i in repick) {
      donors[i] <- one(which(inst$orig_pid != skeleton_orig[i]))
      skeleton_orig[i] <- inst$orig_pid[donors[i]]
      syn_pat[i, PROFILE] <- inst_pt[donors[i], PROFILE]
      redraw <- draw_patient_counts(inst_pt, donors[i])
      syn_pat$n_encounters[i] <- redraw$encounters
      count_scale[i] <- redraw$scale
    }
    replacement <- make_skeleton(repick, skeleton_orig, inst_pt$n_labs[donors] > 0, groups, count_scale)
    skeleton <- bind_rows(skeleton[!skeleton$pidx %in% repick, ], replacement)
    resynth_needed <- repick
  }
  syn_pat$n_labs <- patient_lab_counts(skeleton, N)
  skeleton <- skeleton[skeleton$count > 0, ]
  if (sum(skeleton$count) > .Machine$integer.max) stop("Invalid generated counts")
  gidx <- rep(seq_len(nrow(skeleton)), skeleton$count)
  pidx <- skeleton$pidx[gidx]
  within <- sequence(skeleton$count)
  metadata <- skeleton$start[gidx] + (within - 1L) %% skeleton$size[gidx]
  extra_rows <- which(within > skeleton$count[gidx] - skeleton$extra[gidx])
  extra_groups <- gidx[extra_rows]
  metadata[extra_rows] <- skeleton$start[extra_groups] +
    (skeleton$count[extra_groups] - skeleton$extra[extra_groups] - 1L) %% skeleton$size[extra_groups]
  syn <- all_ev[metadata, c("itemid", "category", "fluid", "priority", "flag", "valueuom", "valuenum",
    "ref_range_lower", "ref_range_upper", "numeric_value")]
  keys <- syn$itemid
  modeled <- logical(nrow(syn)); residual <- numeric(nrow(syn)); hrs <- rep(NA_real_, nrow(syn))
  val <- rep(NA_real_, nrow(syn))
  donor_flags <- syn$flag
  numeric_rows <- which(syn$numeric_value)
  n_series <- 0L; n_primary <- 0L; n_stitched <- 0L; n_reused <- 0L
  n_blocks <- 0L; n_global <- 0L
  n_segments <- 0L; n_pair_fallbacks <- 0L
  instance_orig <- setNames(inst$orig_pid, inst$instance)
  covariates <- bind_rows(inst_pt[, COV], syn_pat[, COV])
  cells <- vctrs::vec_group_id(covariates)
  age_cells <- vctrs::vec_group_id(covariates[, c("copd_public", "age_group_k5")])
  instance_cell <- setNames(head(cells, nrow(inst)), inst$instance)
  instance_age_cell <- setNames(head(age_cells, nrow(inst)), inst$instance)
  instance_copd <- setNames(inst_pt$copd_public, inst$instance)
  recipient_cell <- tail(cells, N)
  recipient_age_cell <- tail(age_cells, N)

  message("Generating residual-window trajectories")
  for (cat in unique(series$category)) {
    s <- series[series$category == cat, ]
    s_pid <- s$instance; s_level <- s$level; s_dev <- s$dev; s_gaps <- s$gaps; s_size <- s$size
    s_sd <- pmax(s$sd_dev, JITTER_FLOOR * unname(sd_lab[s$itemid]))
    pair_info <- s[, c("orig_pid", "sd_dev")]
    by_lab <- split(seq_len(nrow(s)), s$itemid)
    idx_by_lab <- lapply(by_lab, function(ix) setNames(ix, s_pid[ix]))
    gap_index <- setNames(match(names(by_lab), gm$keys), names(by_lab))
    category_instances <- unique(s_pid)
    exact_pools <- split(category_instances, instance_cell[category_instances])
    age_pools <- split(category_instances, instance_age_cell[category_instances])
    copd_pools <- split(category_instances, instance_copd[category_instances])
    ix <- which(syn$numeric_value & keys %in% names(by_lab))
    if (!length(ix)) next
    syn_blocks <- split(ix, pidx[ix])
    recipients <- as.integer(names(syn_blocks))
    cache <- new.env(hash = TRUE, parent = emptyenv())
    for (b in seq_along(syn_blocks)) {
      recipient <- recipients[b]
      excluded <- skeleton_orig[recipient]
      cache_key <- paste(recipient_cell[recipient], excluded, sep = "\r")
      if (!exists(cache_key, cache, inherits = FALSE)) {
        pools <- list(exact_pools[[as.character(recipient_cell[recipient])]],
          age_pools[[as.character(recipient_age_cell[recipient])]],
          copd_pools[[syn_pat$copd_public[recipient]]], category_instances)
        pools <- lapply(pools, function(pool) pool[instance_orig[pool] != excluded])
        assign(cache_key, list(pools = pools, labs = new.env(hash = TRUE, parent = emptyenv())), cache)
      }
      cached_block <- get(cache_key, cache, inherits = FALSE)
      pools <- cached_block$pools
      n_blocks <- n_blocks + 1L
      first_pool <- which(lengths(pools) > 0L)[1L]
      if (is.na(first_pool)) { n_global <- n_global + 1L; next }
      pool <- pools[[first_pool]]
      lab_rows <- split(syn_blocks[[b]], keys[syn_blocks[[b]]])
      match_score <- numeric(length(pool))
      for (id in names(lab_rows)) {
        sizes <- s_size[idx_by_lab[[id]][pool]]; sizes[is.na(sizes)] <- 0L
        match_score <- match_score + abs(sizes - (length(lab_rows[[id]]) + PRIMARY_LENGTH_MARGIN))
      }
      primary <- one(pool[match_score == min(match_score)])
      fell_back <- first_pool > 1L
      for (id in names(lab_rows)) {
        if (!exists(id, cached_block$labs, inherits = FALSE)) {
          lab_pools <- lapply(pools, function(pool) {
            indices <- unname(idx_by_lab[[id]][pool]); indices[!is.na(indices)]
          })
          smoothing <- lapply(lab_pools, function(local) {
            levels <- s_level[local]
            if (length(levels) < 3L) levels <- s_level[lab_pools[[4L]]]
            bw <- if (length(levels) >= 3L) stats::bw.nrd0(levels) * LEVEL_BW_SCALE else 0
            if (!is.finite(bw) || bw < 0) bw <- 0
            variance <- var(levels)
            if (!is.finite(variance)) variance <- 0
            list(mean = if (length(levels)) mean(levels) else 0, variance = variance, bw = bw)
          })
          assign(id, list(pools = lab_pools, smoothing = smoothing), cached_block$labs)
        }
        cached <- get(id, cached_block$labs, inherits = FALSE)
        rows <- lab_rows[[id]]
        required <- length(rows)
        tier <- NA_integer_; candidates <- integer()
        for (j in seq_along(cached$pools)) {
          candidates <- cached$pools[[j]][s_size[cached$pools[[j]]] >= required]
          if (length(candidates)) { tier <- j; break }
        }
        if (is.na(tier)) {
          tier <- which(lengths(cached$pools) > 0L)[1L]
          if (is.na(tier)) { fell_back <- TRUE; next }
          candidates <- cached$pools[[tier]]
          candidates <- candidates[s_size[candidates] == max(s_size[candidates])]
        } else candidates <- candidates[s_size[candidates] == min(s_size[candidates])]
        preferred <- unname(idx_by_lab[[id]][primary])
        first <- if (!is.na(preferred) && preferred %in% candidates) preferred else one(candidates)
        fell_back <- fell_back || tier > 1L
        own_gaps <- source_gaps[[id]][[excluded]]
        draw <- transplant(first, cached$pools[[tier]], length(rows), gap_index[[id]], gm,
          s_level, s_dev, s_gaps, s_size, s_sd, cached$smoothing[[tier]], own_gaps, pair_info, excluded)
        residual[rows] <- draw$e; hrs[rows] <- draw$hours; modeled[rows] <- TRUE
        n_series <- n_series + 1L
        n_primary <- n_primary + as.integer(s_pid[first] == primary)
        n_stitched <- n_stitched + as.integer(draw$stitched)
        n_reused <- n_reused + as.integer(any(s$orig_pid[draw$used] == excluded))
        n_segments <- n_segments + draw$segments
        n_pair_fallbacks <- n_pair_fallbacks + draw$pair_fallbacks
      }
      n_global <- n_global + as.integer(fell_back)
    }
  }
  # Fit and calibrate one lab per worker, keeping only its analysis columns in memory.
  modeled_by_lab <- split(which(modeled), keys[modeled])
  generated <- parallel::mclapply(names(modeled_by_lab), function(id) {
    rows <- modeled_by_lab[[id]]; model <- models[[id]]; it <- items[match(id, items$itemid), ]
    nd <- as.data.frame(syn_pat[pidx[rows], COV])
    nd$pid <- as.character(pidx[rows]); nd$yrs <- hrs[rows] / 8766
    nd$z <- drop(mean_matrix(model, nd) %*% model$beta) + residual[rows]
    calibrated <- FALSE
    for (iteration in seq_len(if (CALIBRATE == 1L) CALIBRATE_ITER else 1L)) {
      result <- calibrate_mean(model, nd)
      calibrated <- calibrated || result$calibrated
      raw <- it$mu + it$sd * result$z
      if (!is.na(it$decimals)) raw <- round(raw, it$decimals)
      raw <- clamp(raw, it$q005, it$q995)
      nd$z <- (raw - it$mu) / it$sd
    }
    list(value = raw, calibrated = calibrated)
  }, mc.cores = NCORES)
  for (j in seq_along(generated)) val[modeled_by_lab[[j]]] <- generated[[j]]$value
  n_calibrated <- sum(vapply(generated, `[[`, logical(1), "calibrated"))
  rm(generated)
  fallback <- split(which(syn$numeric_value & !modeled), keys[syn$numeric_value & !modeled])
  for (id in names(fallback)) {
    rows <- fallback[[id]]; law <- laws[match(id, laws$itemid), ]
    raw <- rnorm(length(rows), law$mu, law$sd)
    if (!is.na(law$decimals)) raw <- round(raw, law$decimals)
    val[rows] <- clamp(raw, law$q005, law$q995)
  }
  if (any(!is.finite(val[numeric_rows])) || n_reused != 0L) stop("Generation self-check failed")
  syn$valuenum <- val; syn$hours_since_series_start <- hrs
  syn$flag <- recompute_flags(syn, donor_flags, which(is.finite(val)))
  syn$synthetic_patient_id <- syn_pat$synthetic_patient_id[pidx]
  for (v in c(CATEGORICAL, "n_encounters")) syn[[v]] <- syn_pat[[v]][pidx]
  syn <- syn %>% arrange(synthetic_patient_id, hours_since_series_start, itemid) %>%
    group_by(synthetic_patient_id) %>% mutate(synthetic_lab_index = row_number()) %>% ungroup()
  syn$synthetic_labevent_id <- sprintf("ESYN_%010d", seq_len(nrow(syn)))
  syn <- syn[, EVENT_COLS]
  write_csv(syn_pat, file.path(OUTPUT_DIR, "synthetic_E_patients.csv"))
  write_csv(syn, file.path(OUTPUT_DIR, "synthetic_E_labevents.csv"))
  message("synthetic_E_patients.csv"); message("synthetic_E_labevents.csv")

  message("Validating noncopying")
  real_rows <- ded_ev %>% filter(itemid %in% items$itemid[eligible]) %>%
    transmute(pid = as.character(public_patient_id), itemid, ord = t, value = valuenum)
  synthetic_rows <- syn %>% filter(itemid %in% items$itemid[eligible], is.finite(valuenum)) %>%
    transmute(pid = synthetic_patient_id, itemid, ord = synthetic_lab_index, value = valuenum)
  patients <- unique(as.character(ded_ev$public_patient_id))
  traj <- privacy_metrics(trajectories(real_rows, items), trajectories(synthetic_rows, items), patients, SEED)
  diffs <- privacy_metrics(diff_trajectories(real_rows, items), diff_trajectories(synthetic_rows, items), patients, SEED)
  set.seed(SEED)
  h1 <- sample.int(nrow(pt), floor(nrow(pt) / 2))
  h2 <- setdiff(seq_len(nrow(pt)), h1)
  if (length(h2) > 2000L) h2 <- h2[sample.int(length(h2), 2000L)]
  n_compared <- min(2000L, N, length(h1))
  syn_index <- sample.int(N, n_compared)
  h1 <- h1[sample.int(length(h1), n_compared)]
  scale <- vapply(pt[COUNTS], function(x) sd(log1p(x)), numeric(1))
  scale[!is.finite(scale) | scale <= 0] <- 1
  ps <- profile_privacy_compare(syn_pat[syn_index, PROFILE], pt[h2, ], scale)
  ph <- profile_privacy_compare(pt[h1, ], pt[h2, ], scale)
  panel_labs <- items %>% filter(eligible) %>% arrange(desc(n_patients), itemid) %>% slice_head(n = 20L)
  real_panel <- panel_counts(num_ev$public_patient_id, num_ev$itemid, pt$public_patient_id, panel_labs$itemid)
  keep <- is.finite(syn$valuenum)
  syn_panel <- panel_counts(syn$synthetic_patient_id[keep], syn$itemid[keep], syn_pat$synthetic_patient_id, panel_labs$itemid)
  panels <- panel_privacy_compare(syn_panel[syn_index, , drop = FALSE], real_panel[h2, , drop = FALSE])
  panelh <- panel_privacy_compare(real_panel[h1, , drop = FALSE], real_panel[h2, , drop = FALSE])
  privacy_names <- c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn",
    "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn", "diff_exact_match_share_holdout",
    "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared", "profile_exact_match_share_syn",
    "profile_exact_match_share_holdout", "profile_nn_median_syn", "profile_nn_median_holdout", "n_profiles_compared",
    "panel_exact_match_share_syn", "panel_exact_match_share_holdout", "panel_nn_median_syn", "panel_nn_median_holdout", "n_panels_compared")
  write_csv(tibble::tibble(metric = privacy_names, value = unname(c(traj, diffs,
    ps[["exact"]], ph[["exact"]], ps[["nn"]], ph[["nn"]], ps[["n"]],
    panels[["exact"]], panelh[["exact"]], panels[["nn"]], panelh[["nn"]], panels[["n"]]))),
    file.path(OUTPUT_DIR, "validation_E_privacy_noncopying.csv"))
  denom <- sum(is.finite(syn$valuenum) & syn$itemid %in% items$itemid[eligible])
  summary_names <- c("n_labs_eligible", "n_categories", "share_numeric_rows_modelled", "share_series_primary_donor",
    "share_series_stitched", "share_blocks_global_pool", "share_series_value_donor_is_skeleton_donor",
    "share_labs_mixed_model", "proper_bootstrap", "share_labs_calibrated", "share_segments_pair_fallback")
  write_csv(tibble::tibble(metric = summary_names, value = c(length(eligible), n_distinct(items$category[eligible]),
    if (denom) sum(modeled) / denom else NA_real_, if (n_series) n_primary / n_series else NA_real_,
    if (n_series) n_stitched / n_series else NA_real_, if (n_blocks) n_global / n_blocks else NA_real_,
    if (n_series) n_reused / n_series else 0, sum(mixed) / length(eligible), PROPER,
    n_calibrated / length(eligible), if (n_segments) n_pair_fallbacks / n_segments else 0)),
    file.path(OUTPUT_DIR, "validation_E_summary.csv"))
  message("validation_E_privacy_noncopying.csv"); message("validation_E_summary.csv")
  message("Arm E complete: yes")
}

# Suppress library diagnostics that can include restricted rows, levels or estimates.
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { message("Arm E complete: no"); quit(save = "no", status = 1L) })
