################################################################################
# ARM C-COPULA: PATIENT-LEVEL GAUSSIAN COPULA
# Categorical margins use latent-normal thresholds; age bands are naturally ordered.
# Modeling choice: nominal levels are ordered by decreasing frequency (ties lexical).
# Count margins use MASS negative-binomial MLE, with Poisson fallback on fit failure.
# Pairwise bivariate-normal rectangle likelihood estimates latent dependence.
# Eigenvalues are floored at 1e-3 and correlation rescaled before Gaussian draws.
# PRIVACY: no real patient rows, latent intervals or fitted patient effects are saved.
# Noncopying compares synthetic and patient-holdout queries to the same H2 reference.
# NN distance is Arm A's L1 mixed distance, with counts on source-SD-scaled log1p.
# Inputs: 02_patient_summary_baseline.csv, OUTPUT_DIR; restricted data stay on server.
# Env: SEED (20260507), N_SYN (default: ten times the source patient count).
# Outputs: synthetic_Ccop_patients.csv, validation_Ccop_privacy_noncopying.csv.
# Console: stage names, file names and yes/no only; numbers go to files.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, env, default) if (length(args) >= i && nzchar(args[[i]])) args[[i]] else Sys.getenv(env, default)
PATIENT_FILE <- arg(1, "PATIENT_FILE", "02_patient_summary_baseline.csv")
OUTPUT_DIR <- arg(2, "OUTPUT_DIR", "synthetic_arm_Ccop_outputs")
suppressPackageStartupMessages(library(readr))

clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t"), "Yes", ifelse(x %in% c("no", "n", "0", "false", "f"), "No", "Unknown")) }
CATEGORICAL <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
COUNTS <- c("n_encounters", "n_labs")
PROFILE <- c(CATEGORICAL, COUNTS)
unit_prob <- function(p) pmin(1 - .Machine$double.eps, pmax(.Machine$double.eps, p))
latent_bound <- function(p) {
  z <- qnorm(p); finite <- is.finite(z)
  z[finite] <- pmax(-8, pmin(8, z[finite]))
  z
}

fit_categorical <- function(x, natural = FALSE) {
  freq <- table(x)
  levels <- names(freq)[order(-as.numeric(freq), names(freq))]
  if (natural) {
    # The first numeric bound orders bands such as 18-29, 30-39 and 90+.
    lower <- suppressWarnings(as.numeric(sub("^[^0-9]*([0-9]+).*$", "\\1", names(freq))))
    levels <- names(freq)[order(lower, names(freq), na.last = TRUE)]
  }
  cumulative <- c(0, cumsum(as.numeric(freq[levels])) / sum(freq))
  cumulative[length(cumulative)] <- 1
  index <- match(x, levels)
  list(levels = levels, thresholds = qnorm(cumulative),
       lo = latent_bound(cumulative[index]), hi = latent_bound(cumulative[index + 1L]))
}

fit_count <- function(x) {
  fit <- tryCatch(MASS::fitdistr(x, "negative binomial"), error = function(e) NULL)
  estimate <- if (is.null(fit)) NULL else fit$estimate
  nb <- !is.null(estimate) && all(c("size", "mu") %in% names(estimate)) &&
    all(is.finite(estimate[c("size", "mu")])) && estimate[["size"]] > 0 && estimate[["mu"]] >= 0
  model <- if (nb) list(kind = "nb", size = unname(estimate[["size"]]), mu = unname(estimate[["mu"]])) else list(kind = "poisson", mu = mean(x))
  lo <- if (nb) pnbinom(x - 1, size = model$size, mu = model$mu) else ppois(x - 1, lambda = model$mu)
  hi <- if (nb) pnbinom(x, size = model$size, mu = model$mu) else ppois(x, lambda = model$mu)
  model$lo <- latent_bound(lo)
  model$hi <- latent_bound(hi)
  model
}

fit_pair <- function(a, b) {
  # A constant categorical or zero-count margin carries no dependence information.
  if (all(a$lo == -Inf & a$hi == Inf) || all(b$lo == -Inf & b$hi == Inf)) return(0)
  rectangles <- aggregate(list(weight = rep(1L, length(a$lo))),
    by = data.frame(lo1 = a$lo, hi1 = a$hi, lo2 = b$lo, hi2 = b$hi), FUN = sum)
  likelihood <- function(rho) {
    R <- matrix(c(1, rho, rho, 1), 2)
    # TVPACK accepts semi-infinite regions only; form rectangles by CDF differences.
    cdf <- function(x, y) {
      if (x == -Inf || y == -Inf) return(0)
      if (x == Inf) return(pnorm(y))
      if (y == Inf) return(pnorm(x))
      as.numeric(mvtnorm::pmvnorm(lower = c(-Inf, -Inf), upper = c(x, y),
        corr = R, algorithm = mvtnorm::TVPACK()))
    }
    probability <- vapply(seq_len(nrow(rectangles)), function(i) {
      cdf(rectangles$hi1[i], rectangles$hi2[i]) -
        cdf(rectangles$lo1[i], rectangles$hi2[i]) -
        cdf(rectangles$hi1[i], rectangles$lo2[i]) +
        cdf(rectangles$lo1[i], rectangles$lo2[i])
    }, numeric(1))
    sum(rectangles$weight * log(pmax(probability, 1e-300)))
  }
  optimize(likelihood, interval = c(-0.99, 0.99), maximum = TRUE)$maximum
}

privacy_compare <- function(query, reference, scale) {
  qnum <- sweep(log1p(as.matrix(query[COUNTS])), 2, scale, `/`)
  rnum <- sweep(log1p(as.matrix(reference[COUNTS])), 2, scale, `/`)
  exact <- logical(nrow(query)); nearest <- numeric(nrow(query))
  # ponytail: bounded query/reference loops; block matrix distances if caps grow.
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

main <- function() {
  message("Reading patient summary")
  seed <- suppressWarnings(as.integer(Sys.getenv("SEED", "20260507")))
  if (is.na(seed)) stop("Invalid seed")
  set.seed(seed)
  source <- as.data.frame(read_csv(PATIENT_FILE, col_types = cols(.default = col_character()), progress = FALSE))
  required <- c("public_patient_id", setdiff(PROFILE, "insurance_group"), "insurance_public_coarse")
  if (!all(required %in% names(source)) || nrow(source) < 2L) stop("Invalid patient summary")
  pid <- source$public_patient_id
  if (anyNA(pid) || any(!nzchar(trimws(pid))) || anyDuplicated(pid)) stop("Invalid patient identifiers")
  source$insurance_group <- source$insurance_public_coarse
  source <- source[PROFILE]
  for (v in CATEGORICAL) source[[v]] <- if (v %in% c("copd_public", "deceased_public")) yes_no(source[[v]]) else clean_chr(source[[v]])
  for (v in COUNTS) {
    source[[v]] <- suppressWarnings(as.numeric(source[[v]]))
    x <- source[[v]]
    if (any(!is.finite(x) | x < 0 | x != round(x))) stop("Invalid patient counts")
  }
  n_syn <- suppressWarnings(as.numeric(Sys.getenv("N_SYN", as.character(10 * nrow(source)))))
  if (!is.finite(n_syn) || n_syn < 1 || n_syn != round(n_syn) || n_syn > .Machine$integer.max) stop("Invalid synthetic patient count")
  n_syn <- as.integer(n_syn)
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  message("Fitting copula margins and dependence")
  margins <- setNames(lapply(PROFILE, function(v) {
    if (v %in% CATEGORICAL) fit_categorical(source[[v]], natural = v == "age_group_k5") else fit_count(source[[v]])
  }), PROFILE)
  R <- diag(length(PROFILE))
  for (j in seq_len(length(PROFILE) - 1L)) for (k in seq.int(j + 1L, length(PROFILE))) {
    R[j, k] <- R[k, j] <- fit_pair(margins[[j]], margins[[k]])
  }
  if (any(!is.finite(R))) stop("Invalid latent correlation")
  eig <- eigen(R, symmetric = TRUE)
  R <- tcrossprod(sweep(eig$vectors, 2, sqrt(pmax(eig$values, 1e-3)), `*`))
  R <- cov2cor(R)

  message("Generating synthetic patients")
  z <- matrix(rnorm(n_syn * length(PROFILE)), ncol = length(PROFILE)) %*% chol(R)
  synthetic <- data.frame(synthetic_patient_id = sprintf("Ccop_%06d", seq_len(n_syn)), stringsAsFactors = FALSE)
  for (j in seq_along(PROFILE)) {
    v <- PROFILE[j]; m <- margins[[v]]
    if (v %in% CATEGORICAL) {
      synthetic[[v]] <- m$levels[findInterval(z[, j], m$thresholds, all.inside = TRUE)]
    } else {
      p <- unit_prob(pnorm(z[, j]))
      synthetic[[v]] <- if (m$kind == "nb") qnbinom(p, size = m$size, mu = m$mu) else qpois(p, lambda = m$mu)
      if (any(!is.finite(synthetic[[v]]))) stop("Invalid generated counts")
    }
  }
  write_csv(synthetic, file.path(OUTPUT_DIR, "synthetic_Ccop_patients.csv"))
  message("synthetic_Ccop_patients.csv")

  message("Validating noncopying")
  set.seed(seed)
  h1 <- sample.int(nrow(source), floor(nrow(source) / 2))
  h2 <- setdiff(seq_len(nrow(source)), h1)
  # One sampled H2 reference and equal query caps avoid asymmetric comparisons.
  if (length(h2) > 2000L) h2 <- h2[sample.int(length(h2), 2000L)]
  n_compared <- min(2000L, n_syn, length(h1))
  syn_index <- sample.int(n_syn, n_compared)
  h1 <- h1[sample.int(length(h1), n_compared)]
  scale <- vapply(source[COUNTS], function(x) sd(log1p(x)), numeric(1))
  scale[!is.finite(scale) | scale <= 0] <- 1
  ps <- privacy_compare(synthetic[syn_index, PROFILE], source[h2, ], scale)
  ph <- privacy_compare(source[h1, ], source[h2, ], scale)
  privacy <- data.frame(metric = c("profile_exact_match_share_syn", "profile_exact_match_share_holdout", "nn_median_syn", "nn_median_holdout", "n_compared"),
                        value = c(ps[["exact"]], ph[["exact"]], ps[["nn"]], ph[["nn"]], ps[["n"]]))
  write_csv(privacy, file.path(OUTPUT_DIR, "validation_Ccop_privacy_noncopying.csv"))
  message("validation_Ccop_privacy_noncopying.csv")
  message("C-copula complete: yes")
}

# Never leak restricted rows, levels or estimates through library diagnostics.
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
         error = function(e) { message("C-copula complete: no"); quit(save = "no", status = 1L) })
