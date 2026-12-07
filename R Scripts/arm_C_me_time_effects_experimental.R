################################################################################
# Experimental fixed mean: elapsed years and COPD-by-years where estimable.
# ARM C-ME: PATIENT INTERCEPT + CONTINUOUS-TIME OU(S) + MEASUREMENT NUGGET
# Per-lab Box-Cox (positive) / Yeo-Johnson transforms and standardized responses.
# Tiers: ML two-timescale ou2 when earned, otherwise REML ou -> ri -> Arm A (a).
# Quantile gap law; correlated patient effects; one population parameter draw/run.
# PRIVACY: save population/lab parameters only, never models or real patient effects.
# Synthetic trajectories use new patient effects and times on Arm A's event skeleton.
# Privacy compares synthetic and H1 trajectories to the same sampled H2 reference,
# with identical query/reference sampling caps for both exact matches and distances.
# Inputs: 03_internal_analytic_dataset.csv, 02_patient_summary_baseline.csv,
#         ARM_A_DIR, OUTPUT_DIR. Restricted inputs remain on the server.
# Env: SEED (20260507), MIN_PATIENTS (11), FIT_ONLY (0; permits empty ARM_A_DIR),
#      FIT_FILE (empty; reuse fit_params_Cme.rds), DRAW_PARAMS (1), NCORES (4),
#      MAX_FIT_SERIES (300). No new package dependencies.
# Outputs: fit_params_Cme.rds, validation_Cme_tiers.csv, synthetic_Cme_patients.csv,
#          synthetic_Cme_labevents.csv, validation_Cme_privacy_noncopying.csv,
#          validation_Cme_summary.csv. FIT_ONLY writes only fit artifacts and tiers.
# Console: stage names, file names and yes/no flags only; numbers go to files.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, env, default) if (length(args) >= i && nzchar(args[[i]])) args[[i]] else Sys.getenv(env, default)
EVENT_FILE <- arg(1, "EVENT_FILE", "03_internal_analytic_dataset.csv")
PATIENT_FILE <- arg(2, "PATIENT_FILE", "02_patient_summary_baseline.csv")
ARM_A_DIR <- if (length(args) >= 3) args[[3]] else Sys.getenv("ARM_A_DIR", "synthetic_arm_A_outputs")
OUTPUT_DIR <- arg(4, "OUTPUT_DIR", "synthetic_arm_Cme_time_outputs")
SEED <- as.integer(Sys.getenv("SEED", "20260507"))
MIN_PATIENTS <- as.integer(Sys.getenv("MIN_PATIENTS", "11"))
FIT_ONLY <- Sys.getenv("FIT_ONLY", "0") == "1"
FIT_FILE <- Sys.getenv("FIT_FILE", "")
DRAW_PARAMS <- Sys.getenv("DRAW_PARAMS", "1") == "1"
NCORES <- as.integer(Sys.getenv("NCORES", "4"))
MAX_FIT_SERIES <- as.integer(Sys.getenv("MAX_FIT_SERIES", "300"))
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source(file.path(self_dir, "arm_C_shared.R"))

COV <- c("copd_public", "age_group_k5", "gender_public")
prep_cov <- function(df) df %>% mutate(copd_public = yes_no(copd_public), age_group_k5 = clean_chr(age_group_k5), gender_public = clean_chr(gender_public))
design <- function(df, lv, fixed_terms) {
  for (v in intersect(COV, fixed_terms)) {
    x <- as.character(df[[v]]); x[!x %in% lv[[v]]] <- lv[[v]][1]
    df[[v]] <- factor(x, levels = lv[[v]])
  }
  model.matrix(reformulate(if (length(fixed_terms)) fixed_terms else "1"), df)
}

# Keep the original categorical mean; add only identifiable time terms.
time_terms <- function(df, lv, base) {
  terms <- base
  candidates <- c("yrs", if ("copd_public" %in% base) "copd_public:yrs")
  for (term in candidates) {
    trial <- c(terms, term)
    X <- design(df, lv, trial)
    if (all(is.finite(X)) && qr(X)$rank == ncol(X)) terms <- trial
  }
  terms
}

event_mean <- function(patients, sid, hours, levels, terms, beta) {
  nd <- patients[sid, COV, drop = FALSE]
  nd$yrs <- hours / 8766
  X <- design(nd, levels, terms)
  stopifnot(identical(colnames(X), names(beta)))
  drop(X %*% beta)
}

# Match nlme's named unconstrained parameters, never assume a vector position.
apvar_map <- function(pars, tier) {
  nm <- names(pars)
  find <- function(pattern) { ix <- grep(pattern, nm, ignore.case = TRUE); if (length(ix) == 1L) ix else NA_integer_ }
  out <- c(sd_b = find("^reStruct[.]"), sigma = find("^lSigma$"))
  if (tier == "ou") out <- c(out, range = find("^corStruct[.]?range$"), nugget = find("^corStruct[.]?nugget$"))
  out
}

# Joint ML parameterization, shared by fitting and replicate-level draws.
ou2_parameters <- function(theta, beta_names) {
  nb <- length(beta_names); z <- theta[nb + seq_len(6L)]
  beta <- theta[seq_len(nb)]; names(beta) <- beta_names
  list(beta = beta, sd_b = exp(z[1L]), s2_fast = exp(2 * z[2L]), s2_slow = exp(2 * z[3L]),
       range_fast = exp(z[4L]), range_slow = exp(z[4L] + z[5L]), sd_n = exp(z[6L]))
}

fit_lab <- function(k, items, ev, pt, lv) {
  set.seed(SEED + k)
  it <- items[k, ]; d <- ev[ev$itemid == it$itemid, ]
  fields <- list(transform = NA_character_, lambda = NA_real_, tmu = NA_real_, tsd = NA_real_,
                 is_integer = all(d$valuenum == round(d$valuenum)),
                 q005 = unname(quantile(d$valuenum, .005, type = 7)), q995 = unname(quantile(d$valuenum, .995, type = 7)),
                 tier = "a", reason = if (it$n_patients < MIN_PATIENTS) "few_patients" else "no_variation",
                 ou2_reason = NA_character_, range_fast = NA_real_, range_slow = NA_real_,
                 s2_fast = NA_real_, s2_slow = NA_real_, sd_n = NA_real_, theta = NULL, theta_cov = NULL,
                 beta = NULL, vcov_beta = NULL, sd_b = NA_real_, sigma = NA_real_, range = NA_real_, nugget = NA_real_,
                 apvar_pars = NULL, apvar = NULL, param_draw = "point", fixed_terms = character(), fixed_levels = list())
  if (!it$eligible) return(list(params = fields, means = NULL))
  marginal <- lab_marginal(d$valuenum)
  fields[names(marginal)] <- marginal
  y <- forward(d$valuenum, fields$transform, fields$lambda)
  d$y <- (y - fields$tmu) / fields$tsd
  d$pid <- as.character(d$public_patient_id)
  d$yrs <- d$hours / 8766  # Same-time measurements share the same mean.
  # nlme corExp rejects zero distances; same-time replicate draws get 1-second offsets so they inform the nugget.
  d$hours <- d$hours + (ave(d$hours, d$pid, d$hours, FUN = seq_along) - 1) / 3600
  d <- d %>% left_join(pt %>% select(public_patient_id, all_of(COV)), by = "public_patient_id")
  windows <- lapply(split(seq_len(nrow(d)), d$pid), function(ix) {
    # ponytail: cap dense nlme covariance blocks at MAX_FIT_SERIES; raise for longer fits.
    if (length(ix) <= MAX_FIT_SERIES) ix else { start <- sample.int(length(ix) - MAX_FIT_SERIES + 1L, 1L); ix[seq.int(start, length.out = MAX_FIT_SERIES)] }
  })
  fd <- d[sort(unlist(windows, use.names = FALSE)), ]
  fields$fixed_terms <- COV[vapply(COV, function(v) n_distinct(fd[[v]]) >= 2L, logical(1))]
  fields$fixed_levels <- lapply(lv, function(x) x)
  for (v in COV) {
    fields$fixed_levels[[v]] <- lv[[v]][lv[[v]] %in% fd[[v]]]
    fd[[v]] <- factor(fd[[v]], levels = fields$fixed_levels[[v]])
  }
  fields$fixed_terms <- time_terms(fd, fields$fixed_levels, fields$fixed_terms)
  fixed <- reformulate(if (length(fields$fixed_terms)) fields$fixed_terms else "1", response = "y")
  ctrl <- nlme::lmeControl(maxIter = 200, msMaxIter = 200, returnObject = FALSE)
  fit <- function(ou, method = "REML") tryCatch(suppressWarnings(nlme::lme(fixed, data = fd, random = ~ 1 | pid,
    correlation = if (ou) nlme::corExp(value = c(range0, .2), form = ~ hours | pid, nugget = TRUE) else NULL,
    method = method, control = ctrl)), error = function(e) NULL)
  gaps <- unlist(lapply(split(d$hours, d$pid), diff), use.names = FALSE)
  range0 <- if (length(gaps)) max(median(pmax(gaps, MIN_GAP_HOURS)), MIN_GAP_HOURS) else MIN_GAP_HOURS
  m <- NULL; m_ou <- NULL; fields$reason <- "few_series"
  attempt_ou <- sum(lengths(windows) >= 3L) >= MIN_PATIENTS
  span <- max(vapply(split(d$hours, d$pid), function(x) diff(range(x)), numeric(1)))
  if (attempt_ou) {
    fields$ou2_reason <- "ou2_failed"
    m <- fit(TRUE); m_ou <- m; fields$reason <- "ou_failed"
    if (!is.null(m)) {
      co <- coef(m$modelStruct$corStruct, unconstrained = FALSE)
      vals <- c(nlme::fixef(m), as.numeric(nlme::VarCorr(m)[1, "StdDev"]), m$sigma, co)
      boundary <- !all(is.finite(vals)) || co[["nugget"]] < .001 || co[["nugget"]] > .999 || co[["range"]] < MIN_GAP_HOURS || co[["range"]] > 10 * span
      if (boundary) { m <- NULL; fields$reason <- "ou_boundary" } else fields$tier <- "ou"
    }
  }
  if (is.null(m)) {
    m <- fit(FALSE)
    if (is.null(m)) { fields$reason <- "ri_failed"; return(list(params = fields, means = NULL)) }
    fields$tier <- "ri"
  } else fields$reason <- "ok"
  fields$beta <- nlme::fixef(m); fields$vcov_beta <- as.matrix(vcov(m))
  fields$sd_b <- as.numeric(nlme::VarCorr(m)[1, "StdDev"]); fields$sigma <- m$sigma
  if (!all(is.finite(c(fields$beta, fields$vcov_beta, fields$sd_b, fields$sigma)))) {
    fields$tier <- "a"; fields$reason <- "ri_failed"; return(list(params = fields, means = NULL))
  }
  if (fields$tier == "ou") {
    co <- coef(m$modelStruct$corStruct, unconstrained = FALSE)
    fields$range <- unname(co[["range"]]); fields$nugget <- unname(co[["nugget"]])
  }
  av <- m$apVar
  if (is.matrix(av) && is.numeric(av)) {
    pars <- attr(av, "Pars")
    if (is.numeric(pars) && length(pars) == nrow(av) && ncol(av) == nrow(av) &&
        all(is.finite(c(av, pars))) && !anyNA(apvar_map(pars, fields$tier))) {
      fields$apvar_pars <- pars; fields$apvar <- av; fields$param_draw <- "mvn"
    }
  }
  if (attempt_ou) {
    # Keep the existing REML result intact unless the joint ML fit earns ou2.
    two <- tryCatch({
      ml1 <- fit(!is.null(m_ou), method = "ML")
      logLik_ml1 <- as.numeric(logLik(ml1))
      Xf <- design(fd, fields$fixed_levels, fields$fixed_terms)
      beta_names <- colnames(Xf); nb <- ncol(Xf)
      # Local fit-only arrays: one vector per within-series position, no dense covariance blocks.
      ord <- order(fd$pid, fd$hours)
      lens <- lengths(split(ord, fd$pid[ord]))
      sid <- rep(seq_along(lens), lens)
      pos <- sequence(lens)
      steps <- split(seq_along(ord), pos)
      times <- fd$hours[ord]
      dt <- c(0, diff(times)); dt[pos == 1L] <- 0
      yy <- fd$y[ord]; XX <- Xf[ord, , drop = FALSE]
      nll <- function(theta) {
        p <- ou2_parameters(theta, beta_names)
        vals <- unlist(p, use.names = FALSE)
        if (any(!is.finite(vals)) || any(vals[-seq_len(nb)] <= 0)) return(1e100)
        residual <- yy - drop(XX %*% p$beta)
        ns <- length(lens)
        mb <- mf <- ms <- numeric(ns)
        pbb <- rep(p$sd_b^2, ns); pff <- rep(p$s2_fast, ns); pss <- rep(p$s2_slow, ns)
        pbf <- pbs <- pfs <- numeric(ns)
        ans <- 0
        for (j in steps) {
          s <- sid[j]
          rf <- exp(-dt[j] / p$range_fast); rs <- exp(-dt[j] / p$range_slow)
          mb0 <- mb[s]; mf0 <- rf * mf[s]; ms0 <- rs * ms[s]
          bb <- pbb[s]; bf <- rf * pbf[s]; bs <- rs * pbs[s]
          ff <- rf^2 * pff[s] + p$s2_fast * (-expm1(-2 * dt[j] / p$range_fast))
          ss <- rs^2 * pss[s] + p$s2_slow * (-expm1(-2 * dt[j] / p$range_slow))
          fs <- rf * rs * pfs[s]
          vb <- bb + bf + bs; vf <- bf + ff + fs; vs <- bs + fs + ss
          S <- vb + vf + vs + p$sd_n^2
          innovation <- residual[j] - mb0 - mf0 - ms0
          if (any(!is.finite(S)) || any(S <= 0) || any(!is.finite(innovation))) return(1e100)
          ans <- ans + .5 * sum(log(2 * pi) + log(S) + innovation^2 / S)
          mb[s] <- mb0 + vb / S * innovation
          mf[s] <- mf0 + vf / S * innovation
          ms[s] <- ms0 + vs / S * innovation
          pbb[s] <- bb - vb^2 / S; pff[s] <- ff - vf^2 / S; pss[s] <- ss - vs^2 / S
          pbf[s] <- bf - vb * vf / S; pbs[s] <- bs - vb * vs / S; pfs[s] <- fs - vf * vs / S
        }
        if (is.finite(ans)) ans else 1e100
      }
      start_model <- if (!is.null(m_ou)) m_ou else m
      beta0 <- nlme::fixef(start_model)
      sd_b0 <- max(as.numeric(nlme::VarCorr(start_model)[1, "StdDev"]), 1e-6)
      if (!is.null(m_ou)) {
        co <- coef(m_ou$modelStruct$corStruct, unconstrained = FALSE)
        sou0 <- m_ou$sigma * sqrt((1 - co[["nugget"]]) / 2)
        rf0 <- co[["range"]] / 4; rs0 <- co[["range"]] * 4
        sn0 <- m_ou$sigma * sqrt(co[["nugget"]])
      } else {
        sou0 <- m$sigma * sqrt(.85 / 2); sn0 <- m$sigma * sqrt(.15)
        rf0 <- 1; rs0 <- 72
      }
      theta0 <- c(beta0[beta_names], log(sd_b0), log(sou0), log(sou0), log(rf0), log(rs0 / rf0), log(sn0))
      names(theta0) <- c(beta_names, "log_sd_b", "log_s_fast", "log_s_slow", "log_range_fast", "log_range_ratio", "log_sd_n")
      lower <- rep(-Inf, length(theta0)); lower[nb + 5L] <- 1e-8
      opt <- nlminb(theta0, nll, lower = lower, control = list(iter.max = 300, eval.max = 600))
      p <- ou2_parameters(opt$par, beta_names)
      finite <- all(is.finite(c(opt$par, opt$objective, unlist(p), logLik_ml1))) && opt$objective < 1e100
      if (opt$convergence != 0L || !finite) {
        list(reason = "ou2_failed")
      } else if (p$range_slow / p$range_fast < 3 ||
                 min(p$s2_fast, p$s2_slow) < .02 * (p$s2_fast + p$s2_slow) ||
                 p$range_fast < MIN_GAP_HOURS || p$range_slow > 10 * span ||
                 p$sd_n^2 < .001 * (p$sd_b^2 + p$s2_fast + p$s2_slow + p$sd_n^2)) {
        list(reason = "ou2_boundary")
      } else if (-opt$objective - logLik_ml1 <= 2) {
        list(reason = "ou2_no_gain")
      } else {
        H <- tryCatch(optimHess(opt$par, nll), error = function(e) NULL)
        V <- tryCatch({
          if (is.null(H) || any(!is.finite(H))) stop("Unavailable Hessian")
          chol(H)
          v <- solve(H)
          if (any(!is.finite(v))) stop("Unavailable covariance")
          chol(v)
          v
        }, error = function(e) NULL)
        vb <- if (!is.null(V)) V[seq_len(nb), seq_len(nb), drop = FALSE] else
          tryCatch(solve(H[seq_len(nb), seq_len(nb), drop = FALSE]), error = function(e) matrix(NA_real_, nb, nb))
        dimnames(vb) <- list(beta_names, beta_names)
        list(reason = "ok", p = p, theta = opt$par, theta_cov = V, vcov_beta = vb)
      }
    }, error = function(e) list(reason = "ou2_failed"))
    fields$ou2_reason <- two$reason
    if (two$reason == "ok") {
      fields$tier <- "ou2"; fields$reason <- "ok"
      for (name in names(two$p)) fields[[name]] <- two$p[[name]]
      fields$vcov_beta <- two$vcov_beta
      fields$theta <- two$theta; fields$theta_cov <- two$theta_cov
      fields$param_draw <- if (is.null(two$theta_cov)) "point" else "mvn"
      fields$sigma <- sqrt(fields$s2_fast + fields$s2_slow + fields$sd_n^2)
      fields$range <- fields$nugget <- NA_real_
      fields$apvar_pars <- fields$apvar <- NULL
    }
  }
  X <- design(d, fields$fixed_levels, fields$fixed_terms)
  d$resid_mean <- d$y - as.vector(X[, names(fields$beta), drop = FALSE] %*% fields$beta)
  means <- d %>% group_by(pid) %>% summarise(m = mean(resid_mean), .groups = "drop")
  list(params = fields, means = means)
}

category_correlations <- function(items, fits) {
  out <- list()
  for (cat in unique(items$category[items$tier %in% c("ou2", "ou", "ri")])) {
    ix <- which(items$category == cat & items$tier %in% c("ou2", "ou", "ri"))
    R <- diag(length(ix)); dimnames(R) <- list(items$itemid[ix], items$itemid[ix])
    if (length(ix) > 1L) for (a in seq_len(length(ix) - 1L)) for (b in seq.int(a + 1L, length(ix))) {
      m <- inner_join(fits[[ix[a]]]$means, fits[[ix[b]]]$means, by = "pid", suffix = c("_a", "_b"))
      den <- items$sd_b[ix[a]] * items$sd_b[ix[b]]
      rho <- if (nrow(m) >= MIN_PATIENTS && den > 0) cov(m$m_a, m$m_b) / den else 0
      R[a, b] <- R[b, a] <- if (is.finite(rho)) clamp(rho, -.95, .95) else 0
    }
    e <- eigen(R, symmetric = TRUE)
    R <- e$vectors %*% (pmax(e$values, 1e-3) * t(e$vectors))
    R <- R / sqrt(outer(diag(R), diag(R)))
    dimnames(R) <- list(items$itemid[ix], items$itemid[ix]); out[[cat]] <- R
  }
  out
}

draw_lab <- function(it) {
  if (it$tier == "ou2") {
    p <- ou2_parameters(it$theta[[1]], names(it$beta[[1]]))
    if (!DRAW_PARAMS || it$param_draw != "mvn") return(p)
    return(tryCatch({
      z <- as.numeric(MASS::mvrnorm(1, it$theta[[1]], it$theta_cov[[1]]))
      candidate <- ou2_parameters(z, names(p$beta))
      values <- unlist(candidate, use.names = FALSE)
      if (any(!is.finite(values)) || any(values[-seq_along(p$beta)] <= 0) ||
          candidate$range_slow <= candidate$range_fast) p else candidate
    }, error = function(e) p))
  }
  p <- list(beta = it$beta[[1]], sd_b = it$sd_b, sigma = it$sigma, range = it$range, nugget = it$nugget)
  if (!DRAW_PARAMS || it$param_draw != "mvn") return(p)
  tryCatch({
    b <- as.numeric(MASS::mvrnorm(1, p$beta, it$vcov_beta[[1]])); names(b) <- names(p$beta)
    pars <- it$apvar_pars[[1]]; z <- as.numeric(MASS::mvrnorm(1, pars, it$apvar[[1]]))
    map <- apvar_map(pars, it$tier)
    candidate <- p; candidate$beta <- b
    candidate$sd_b <- exp(z[map[["sd_b"]]]); candidate$sigma <- exp(z[map[["sigma"]]])
    if (it$tier == "ou") { candidate$range <- exp(z[map[["range"]]]); candidate$nugget <- plogis(z[map[["nugget"]]]) }
    if (!all(is.finite(c(candidate$beta, candidate$sd_b, candidate$sigma))) ||
        (it$tier == "ou" && (!is.finite(candidate$range) || candidate$range <= 0 || !is.finite(candidate$nugget)))) p else candidate
  }, error = function(e) p)
}

main <- function() {
  if (any(!is.finite(c(SEED, MIN_PATIENTS, NCORES, MAX_FIT_SERIES))) || MIN_PATIENTS < 2 || NCORES < 1 || MAX_FIT_SERIES < 3) stop("Invalid settings")
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  set.seed(SEED)
  message("Reading inputs")
  pt <- read_csv(PATIENT_FILE, show_col_types = FALSE, progress = FALSE, col_select = c(public_patient_id, all_of(COV))) %>% prep_cov()
  pt <- pt %>% distinct(public_patient_id, .keep_all = TRUE)
  lv <- lapply(setNames(COV, COV), function(v) sort(unique(pt[[v]])))
  ev <- read_csv(EVENT_FILE, show_col_types = FALSE, progress = FALSE,
                 col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum, category)) %>%
    mutate(itemid = as.character(itemid), valuenum = suppressWarnings(as.numeric(valuenum)),
           t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600, category = clean_chr(category)) %>%
    filter(is.finite(valuenum), is.finite(t), public_patient_id %in% pt$public_patient_id) %>%
    distinct(public_patient_id, itemid, charttime_parsed, valuenum, .keep_all = TRUE) %>%
    arrange(public_patient_id, itemid, t, labevent_id) %>% group_by(public_patient_id, itemid) %>%
    mutate(hours = t - min(t)) %>% ungroup()
  if (!nrow(ev)) stop("No numeric labs")
  if (nzchar(FIT_FILE)) {
    message("Loading fit parameters")
    saved <- readRDS(FIT_FILE)
    if (!identical(saved$version, "Cme-2-time-1")) stop("Incompatible fit")
    items <- saved$items; lv <- saved$levels; COV <<- saved$covariates
  } else {
    message("Fitting lab models")
    items <- ev %>% group_by(itemid) %>% summarise(n_patients = n_distinct(public_patient_id), n_rows = n(),
      sd = sd(valuenum), category = names(which.max(table(category))), .groups = "drop") %>%
      mutate(eligible = n_patients >= MIN_PATIENTS & is.finite(sd) & sd > 0)
    gaps <- ev %>% transmute(key = itemid, series = vctrs::vec_group_id(across(c(public_patient_id, itemid))), t)
    gm <- gap_quantiles(gaps)
    fits <- parallel::mclapply(seq_len(nrow(items)), function(k) {
      tryCatch(fit_lab(k, items, ev, pt, lv), error = function(e) {
        # An unexpected lab error must not leak the lab's values to the console.
        d <- ev[ev$itemid == items$itemid[k], ]
        list(params = list(transform = NA_character_, lambda = NA_real_, tmu = NA_real_, tsd = NA_real_,
          is_integer = all(d$valuenum == round(d$valuenum)), q005 = unname(quantile(d$valuenum, .005)), q995 = unname(quantile(d$valuenum, .995)),
          tier = "a", reason = "ri_failed", ou2_reason = "ou2_failed",
          range_fast = NA_real_, range_slow = NA_real_, s2_fast = NA_real_, s2_slow = NA_real_, sd_n = NA_real_, theta = NULL, theta_cov = NULL,
          beta = NULL, vcov_beta = NULL, sd_b = NA_real_, sigma = NA_real_, range = NA_real_, nugget = NA_real_,
          apvar_pars = NULL, apvar = NULL, param_draw = "point", fixed_terms = character(), fixed_levels = list()), means = NULL)
      })
    }, mc.cores = NCORES, mc.set.seed = FALSE)
    scalar <- c("transform", "lambda", "tmu", "tsd", "is_integer", "q005", "q995", "tier", "reason", "ou2_reason",
                "sd_b", "sigma", "range", "nugget", "range_fast", "range_slow", "s2_fast", "s2_slow", "sd_n", "param_draw")
    for (name in scalar) items[[name]] <- vapply(fits, function(x) x$params[[name]], fits[[1]]$params[[name]])
    for (name in c("beta", "vcov_beta", "apvar_pars", "apvar", "theta", "theta_cov", "fixed_terms", "fixed_levels")) items[[name]] <- lapply(fits, function(x) x$params[[name]])
    items$gq <- lapply(match(items$itemid, gm$keys), function(q) if (is.na(q)) NULL else gm$Q[q, ])
    corr <- category_correlations(items, fits)
    saved <- list(items = items, cat_corr = corr, levels = lv, covariates = COV, gap_pooled = gm$pooled, version = "Cme-2-time-1")
    saveRDS(saved, file.path(OUTPUT_DIR, "fit_params_Cme.rds"))
    message("fit_params_Cme.rds")
  }
  write_csv(items %>% select(itemid, tier, reason, param_draw, ou2_reason), file.path(OUTPUT_DIR, "validation_Cme_tiers.csv"))
  message("validation_Cme_tiers.csv")
  if (FIT_ONLY) { message("Fit complete: yes"); return(invisible(NULL)) }

  message("Generating synthetic trajectories")
  set.seed(SEED)
  A_PAT <- file.path(ARM_A_DIR, "synthetic_A_parametric_patients.csv")
  A_EV <- file.path(ARM_A_DIR, "synthetic_A_parametric_labevents.csv")
  syn_pat <- read_csv(A_PAT, show_col_types = FALSE, progress = FALSE) %>% prep_cov()
  a_ev <- read_csv(A_EV, show_col_types = FALSE, progress = FALSE)
  syn <- a_ev; syn$hours_since_series_start <- NA_real_
  keys <- as.character(a_ev$itemid)
  pidx <- match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id)
  modeled <- which(items$tier %in% c("ou2", "ou", "ri"))
  draws <- lapply(modeled, function(k) draw_lab(items[k, ])); names(draws) <- items$itemid[modeled]
  # Draw all category effects, including patients without events in that category.
  effects <- list()
  for (cat in names(saved$cat_corr)) {
    R <- saved$cat_corr[[cat]]; ids <- rownames(R)
    sd_b <- vapply(ids, function(id) draws[[id]]$sd_b, numeric(1))
    # Factor the (PD) correlation, then scale columns: a boundary sd_b of 0 just gives a zero column.
    B <- sweep(matrix(rnorm(nrow(syn_pat) * length(ids)), ncol = length(ids)) %*% chol(R), 2, sd_b, `*`)
    colnames(B) <- ids; effects[[cat]] <- B
  }
  modeled_rows <- integer()
  for (k in modeled) {
    it <- items[k, ]; par <- draws[[it$itemid]]
    ix <- which(keys == it$itemid & !is.na(pidx))
    if (!length(ix)) next
    ix <- ix[order(pidx[ix], a_ev$synthetic_lab_index[ix])]
    sid <- pidx[ix]; first <- !duplicated(sid)
    Q <- if (is.null(it$gq[[1]])) matrix(numeric(), nrow = 0L, ncol = length(GAP_PROBS)) else matrix(it$gq[[1]], nrow = 1L)
    hours <- draw_hours(sid, rep(if (nrow(Q)) 1L else NA_integer_, length(sid)), Q, saved$gap_pooled)
    gap <- c(0, diff(hours)); gap[first] <- 0
    mu <- event_mean(syn_pat, sid, hours, it$fixed_levels[[1]], it$fixed_terms[[1]], par$beta)
    b <- effects[[it$category]][sid, it$itemid]
    u <- numeric(length(ix))
    if (it$tier == "ou2") {
      uf <- rnorm(length(ix), sd = sqrt(par$s2_fast)); us <- rnorm(length(ix), sd = sqrt(par$s2_slow))
      pos <- sequence(as.integer(table(factor(sid, levels = unique(sid)))))
      if (max(pos) >= 2L) for (step in seq.int(2L, max(pos))) {
        j <- which(pos == step)
        rf <- exp(-gap[j] / par$range_fast); rs <- exp(-gap[j] / par$range_slow)
        uf[j] <- rf * uf[j - 1L] + sqrt(-expm1(-2 * gap[j] / par$range_fast)) * uf[j]
        us[j] <- rs * us[j - 1L] + sqrt(-expm1(-2 * gap[j] / par$range_slow)) * us[j]
      }
      u <- uf + us
      eps <- rnorm(length(ix), sd = par$sd_n)
    } else if (it$tier == "ou") {
      sou <- par$sigma * sqrt(1 - par$nugget)
      u <- rnorm(length(ix), sd = sou)
      pos <- sequence(as.integer(table(factor(sid, levels = unique(sid)))))
      if (max(pos) >= 2L) for (step in seq.int(2L, max(pos))) {
        j <- which(pos == step); rho <- exp(-gap[j] / par$range)
        u[j] <- rho * u[j - 1L] + sqrt(-expm1(-2 * gap[j] / par$range)) * u[j]
      }
      eps <- rnorm(length(ix), sd = par$sigma * sqrt(par$nugget))
    } else eps <- rnorm(length(ix), sd = par$sigma)
    syn$valuenum[ix] <- to_raw(mu + b + u + eps, it)
    syn$hours_since_series_start[ix] <- hours
    modeled_rows <- c(modeled_rows, ix)
  }
  syn$flag <- recompute_flags(syn, a_ev$flag, modeled_rows)
  write_csv(syn, file.path(OUTPUT_DIR, "synthetic_Cme_labevents.csv"))
  if (!file.copy(A_PAT, file.path(OUTPUT_DIR, "synthetic_Cme_patients.csv"), overwrite = TRUE)) stop("Patient copy failed")
  message("synthetic_Cme_labevents.csv"); message("synthetic_Cme_patients.csv")

  message("Validating noncopying")
  ids <- items$itemid[modeled]
  real <- trajectories(ev %>% filter(itemid %in% ids) %>% transmute(pid = as.character(public_patient_id), itemid, ord = t, value = valuenum), items)
  synthetic <- trajectories(tibble::tibble(pid = as.character(syn$synthetic_patient_id), itemid = keys,
    ord = syn$synthetic_lab_index, value = syn$valuenum) %>% filter(itemid %in% ids), items)
  patients <- unique(as.character(ev$public_patient_id))
  privacy <- privacy_metrics(real, synthetic, patients, SEED)
  write_csv(tibble::tibble(metric = c("traj_exact_match_share_syn", "traj_exact_match_share_holdout", "traj_nn_median_syn", "traj_nn_median_holdout", "n_series_compared"),
    value = unname(privacy)), file.path(OUTPUT_DIR, "validation_Cme_privacy_noncopying.csv"))
  denom <- sum(keys %in% unique(ev$itemid) & !is.na(pidx))
  write_csv(tibble::tibble(metric = c("n_labs_eligible", "n_tier_ou2", "n_tier_ou", "n_tier_ri", "n_tier_a", "share_numeric_rows_modelled"),
    value = c(sum(items$eligible), sum(items$tier == "ou2"), sum(items$tier == "ou"), sum(items$tier == "ri"), sum(items$tier == "a"),
              if (denom) length(modeled_rows) / denom else NA_real_)), file.path(OUTPUT_DIR, "validation_Cme_summary.csv"))
  message("validation_Cme_privacy_noncopying.csv"); message("validation_Cme_summary.csv")
  message("C-ME complete: yes")
}

# Suppress library warnings that can include restricted rows, values or estimates.
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
         error = function(e) { message("C-ME complete: no"); quit(save = "no", status = 1L) })
