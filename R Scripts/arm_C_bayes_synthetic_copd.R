################################################################################
# ARM C (HIERARCHICAL BAYESIAN): PARAMETRIC + REPEATED MEASURES
#
# Same design as the moment-based prototype (arm_C_mixed_effects_synthetic_copd.R): Arm C is Arm A with
# only the lab values (valuenum) regenerated, so A vs C differs only in within-patient structure.
# Model (arm_C_bayes.stan), fitted per lab type with partial pooling across lab types:
#   - covariate effects: COPD status, age group and gender shift each lab type's mean
#   - patient effects per lab CATEGORY, correlated across categories (cross-lab correlation)
#   - a patient effect specific to each lab type
#   - Ornstein-Uhlenbeck residual: correlation between consecutive labs decays with the real hours between
#     them (continuous-time AR(1)); each series starts with an explicit stationary residual draw.
#     Independent measurement error is marginalized with a scalar Kalman filter during fitting.
#     Synthetic labs get synthetic time gaps from a per-lab-type log-normal mixture, plus observation noise.
#     Length scales have an inverse-gamma prior with 1% below ELL_LO and 1% above ELL_HI.
#
# SCALE: values stay on the RAW scale, like Arm A (Gaussian; out-of-range draws clamped to the source range).
# The model is fitted on z = (valuenum - mu_k) / sd_k, but that is a linear map back to the raw scale, not a
# transform: skewed or strictly positive lab types are mis-modelled exactly as in Arm A. This is deliberate,
# so A vs C stays a clean comparison of dependence structure. A log scale would help skewed labs but must be
# applied to Arm A at the same time.
#
# SCOPE: lab types with >= MIN_PATIENTS (11) patients are modelled. Rows of rarer lab types keep Arm A's
# independent values.
#
# PRIVACY: only lab-type-level and population-level parameters are saved (fit_params.rds). Per-patient
# effects of real patients are never written; synthetic patients get freshly drawn effects.
#
# Inputs:  1. 03_internal_analytic_dataset.csv (needs charttime_parsed; restricted file, stays on the server)
#          2. 02_patient_summary_baseline.csv
#          3. Arm A output directory
#          4. output directory
# Env:     MCMC only. (Variational vb was tried and dropped: auto step-size tuning fails on this model, a fixed
#          step crashes in rstan's own diagnostic, and on fake data it shrank sd_e to ~0.)
#          CHAINS (4), THREADS_PER_CHAIN (3; chains x threads should not exceed the 12 cores), GRAINSIZE (patients
#          per work chunk, 0 = auto), ITER (1000), WARMUP (500), SEED, MIN_PATIENTS (11), STAN_FILE
#          REUSE_FIT (0), ALLOW_UNCONVERGED (0; 1 = permit generation from an unconverged fit)
#          ELL_LO (0.25 hours), ELL_HI (2000 hours): inverse-gamma prior tail bounds
# Console output names stages, files and pass/fail convergence flags only; no data-derived values.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, env, default) if (length(args) >= i && nzchar(args[[i]])) args[[i]] else Sys.getenv(env, default)
EVENT_FILE   <- arg(1, "EVENT_FILE", "03_internal_analytic_dataset.csv")
PATIENT_FILE <- arg(2, "PATIENT_FILE", "02_patient_summary_baseline.csv")
ARM_A_DIR    <- arg(3, "ARM_A_DIR", "synthetic_arm_A_outputs")
OUTPUT_DIR   <- arg(4, "OUTPUT_DIR", "synthetic_arm_C_bayes_outputs")
CHAINS       <- as.integer(Sys.getenv("CHAINS", "4"))
ITER         <- as.integer(Sys.getenv("ITER", "1000"))
WARMUP       <- as.integer(Sys.getenv("WARMUP", "500"))
SEED         <- as.integer(Sys.getenv("SEED", "20260507"))
ADAPT_DELTA  <- as.numeric(Sys.getenv("ADAPT_DELTA", "0.95"))   # fake-data test showed a few divergences at 0.8
THREADS_PER_CHAIN <- as.integer(Sys.getenv("THREADS_PER_CHAIN", "3"))
GRAINSIZE    <- as.integer(Sys.getenv("GRAINSIZE", "0"))
MIN_PATIENTS <- as.integer(Sys.getenv("MIN_PATIENTS", "11"))
ELL_LO       <- as.numeric(Sys.getenv("ELL_LO", "0.25"))
ELL_HI       <- as.numeric(Sys.getenv("ELL_HI", "2000"))
if (!is.finite(ELL_LO) || !is.finite(ELL_HI) || ELL_LO <= 0 || ELL_HI <= ELL_LO)
  stop("ELL_LO and ELL_HI must be finite, positive and increasing")
# If ell = b / G with G ~ Gamma(a, 1), the lower 1% quantile gives b = ELL_LO * qgamma(.99, a).
# Solve the upper-tail probability on log(a), without taking logs of tiny gamma quantiles.
ell_a <- exp(uniroot(function(log_a) {
  a <- exp(log_a)
  b <- ELL_LO * qgamma(.99, shape = a)
  pgamma(b / ELL_HI, shape = a) - .01
}, interval = c(-10, 20), extendInt = "downX", tol = 1e-10)$root)
ell_b <- ELL_LO * qgamma(.99, shape = ell_a)
MIN_GAP_HOURS <- 1 / 60   # ponytail: same-timestamp labs get a 1-minute gap; rho = 1 would make the OU variance 0
# Fit-only cleaning (generation is unchanged). Without it the real-data fit didn't converge (Oct 20): re-runs a
# few minutes apart with different values make the OU likelihood extremely sharp, and >20 SD outliers dominate it.
DEDUP_MINUTES <- as.numeric(Sys.getenv("DEDUP_MINUTES", "5"))   # same patient+lab type within this many minutes: average
WINSOR_Z      <- as.numeric(Sys.getenv("WINSOR_Z", "5"))        # standardized values clamped to +/- this for the fit
TOP_ITEMS     <- as.integer(Sys.getenv("TOP_ITEMS", "0"))        # >0: fit only the N lab types with most rows (scale ladder)
REUSE_FIT     <- Sys.getenv("REUSE_FIT", "0") == "1"           # 1: reuse OUTPUT_DIR/fit_params.rds, only regenerate + validate
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
STAN_FILE <- Sys.getenv("STAN_FILE", file.path(self_dir, "arm_C_bayes.stan"))

A_PAT <- file.path(ARM_A_DIR, "synthetic_A_parametric_patients.csv")
A_EV  <- file.path(ARM_A_DIR, "synthetic_A_parametric_labevents.csv")
for (f in c(EVENT_FILE, PATIENT_FILE, A_PAT, A_EV, STAN_FILE)) if (!file.exists(f)) stop("Input not found: ", f)
# v2 model (arm_C_bayes_v2.stan) samples log_kappa = log(sd_r^2/ell) and log_ell instead of lr_raw and ell.
OU_REPARAM <- any(grepl("log_kappa", readLines(STAN_FILE, warn = FALSE), fixed = TRUE))
# v3 model (arm_C_bayes_v3.stan) fixes ell for sparsely measured lab types and samples ell_free for the rest.
ELL_FIX_MODEL <- any(grepl("ell_fix_val", readLines(STAN_FILE, warn = FALSE), fixed = TRUE))
if (OU_REPARAM && ELL_FIX_MODEL) stop("A Stan file can't be both the v2 (log_kappa) and v3 (fixed ell) variant")
ITEM_IDS <- trimws(strsplit(Sys.getenv("ITEM_IDS", ""), ",")[[1]])   # optional: fit only these lab types (test runs)
ITEM_IDS <- ITEM_IDS[nzchar(ITEM_IDS)]
# v3 only. Lab types get a fixed ell if listed in FIX_ELL_ITEMS, or if their share of short-component gaps
# (from the two-component gap mixture) is below FIX_ELL_SHORT_SHARE. Set FIX_ELL_SHORT_SHARE=0 to use the list only.
FIX_ELL_ITEMS <- trimws(strsplit(Sys.getenv("FIX_ELL_ITEMS", ""), ",")[[1]])
FIX_ELL_ITEMS <- FIX_ELL_ITEMS[nzchar(FIX_ELL_ITEMS)]
FIX_ELL_SHORT_SHARE <- as.numeric(Sys.getenv("FIX_ELL_SHORT_SHARE", "0.3"))

suppressPackageStartupMessages({ library(dplyr); library(readr); library(rstan) })
rstan_options(auto_write = TRUE, threads_per_chain = THREADS_PER_CHAIN)
set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t"), "Yes", ifelse(x %in% c("no", "n", "0", "false", "f"), "No", "Unknown")) }
clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

# Patient covariates; reference level = first sorted level, unseen synthetic levels map to it.
COV <- c("copd_public", "age_group_k5", "gender_public")
prep_cov <- function(df) df %>% mutate(copd_public = yes_no(copd_public), age_group_k5 = clean_chr(age_group_k5),
                                       gender_public = clean_chr(gender_public))
design <- function(df, lv) {
  for (v in COV) { x <- df[[v]]; x[!x %in% lv[[v]]] <- lv[[v]][1]; df[[v]] <- factor(x, levels = lv[[v]]) }
  X <- model.matrix(~ copd_public + age_group_k5 + gender_public, df)
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}

# ---------------------------- READ + PREPARE --------------------------------- #

message("Reading inputs")
pt <- read_csv(PATIENT_FILE, show_col_types = FALSE, col_select = c(public_patient_id, all_of(COV))) %>% prep_cov()
lv <- lapply(setNames(COV, COV), function(v) sort(unique(pt[[v]])))
ev <- read_csv(EVENT_FILE, show_col_types = FALSE,
               col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum, category)) %>%
  mutate(itemid = as.character(itemid), valuenum = suppressWarnings(as.numeric(valuenum)),
         t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600, category = clean_chr(category)) %>%
  filter(is.finite(valuenum), is.finite(t), public_patient_id %in% pt$public_patient_id)

items <- ev %>% group_by(itemid) %>%
  summarise(n_patients = n_distinct(public_patient_id), n_rows = n(), mu = mean(valuenum), sd = sd(valuenum),
            category = names(which.max(table(category))), .groups = "drop") %>%
  filter(n_patients >= MIN_PATIENTS, is.finite(sd), sd > 0) %>%
  { if (TOP_ITEMS > 0) slice_max(., n_rows, n = TOP_ITEMS, with_ties = FALSE) else . } %>%
  { if (length(ITEM_IDS) > 0) filter(., itemid %in% ITEM_IDS) else . } %>%
  mutate(k = row_number(), c = as.integer(factor(category)))
cats <- levels(factor(items$category))

d <- ev %>% inner_join(items %>% select(itemid, k, mu, sd), by = "itemid") %>%
  mutate(z = (valuenum - mu) / sd, i = match(public_patient_id, pt$public_patient_id)) %>%
  arrange(i, k, t, labevent_id) %>%
  group_by(i, k) %>% mutate(burst = cumsum(c(TRUE, diff(t) * 60 > DEDUP_MINUTES))) %>%
  group_by(i, k, burst) %>% summarise(t = first(t), labevent_id = first(labevent_id), z = mean(z), .groups = "drop") %>%
  mutate(z = clamp(z, -WINSOR_Z, WINSOR_Z)) %>%
  arrange(i, k, t, labevent_id) %>%
  mutate(s = vctrs::vec_group_id(across(c(i, k))))
d$prev_same <- c(FALSE, d$s[-1] == d$s[-nrow(d)])
d$dt <- c(NA, diff(d$t)); d$dt[!d$prev_same] <- NA
d$dt <- pmax(d$dt, MIN_GAP_HOURS)

# Diagnostic (aggregates per lab type only): how long series last, to compare with the fitted length scale ell.
# If ell is much longer than a lab type's series span, the OU residual is ~constant within a series and is
# hard to tell apart from the per-series patient effect e.
span_by_item <- d %>% group_by(k, s) %>% summarise(span_h = max(t) - min(t), n = n(), .groups = "drop") %>%
  group_by(k) %>% summarise(n_series = n(), share_single_value = mean(n == 1),
                            median_span_h = median(span_h[n > 1]), p90_span_h = quantile(span_h[n > 1], .9, names = FALSE),
                            .groups = "drop") %>%
  left_join(items %>% select(k, itemid), by = "k")
write_csv(span_by_item, file.path(OUTPUT_DIR, "series_span_by_item.csv"))

# Synthetic gap model per lab type: two-component log-normal mixture fitted to the real gaps (EM on log hours).
# Real gaps mix hours apart (within a stay) and weeks apart (between stays); one log-normal put its median between
# the two, so synthetic gaps came out >2x too long and the serial correlation too weak (top50 run, Oct 21).
mix2 <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 20 || sd(x) == 0) return(c(w = 1, m1 = mean(x), s1 = max(sd(x), 0.1), m2 = mean(x), s2 = max(sd(x), 0.1)))
  hi <- x > median(x); p <- c(w = .5, m1 = mean(x[!hi]), s1 = max(sd(x[!hi]), .1), m2 = mean(x[hi]), s2 = max(sd(x[hi]), .1))
  for (it in 1:100) {
    a <- p[["w"]] * dnorm(x, p[["m1"]], p[["s1"]]); b <- (1 - p[["w"]]) * dnorm(x, p[["m2"]], p[["s2"]])
    r <- a / pmax(a + b, 1e-300)
    p <- c(w = clamp(mean(r), .01, .99), m1 = sum(r * x) / sum(r), s1 = max(sqrt(sum(r * (x - sum(r * x) / sum(r))^2) / sum(r)), .1),
           m2 = sum((1 - r) * x) / sum(1 - r), s2 = max(sqrt(sum((1 - r) * (x - sum((1 - r) * x) / sum(1 - r))^2) / sum(1 - r)), .1))
  }
  p
}
gap_x <- d %>% filter(prev_same) %>% transmute(k, lx = log(dt))
pooled_gap <- mix2(gap_x$lx)
gaps <- gap_x %>% group_by(k) %>% summarise(p = list(mix2(lx)), .groups = "drop") %>%
  mutate(gw = sapply(p, `[[`, "w"), gm1 = sapply(p, `[[`, "m1"), gs1 = sapply(p, `[[`, "s1"),
         gm2 = sapply(p, `[[`, "m2"), gs2 = sapply(p, `[[`, "s2")) %>% select(-p)
items <- items %>% left_join(gaps, by = "k") %>%
  mutate(gw = coalesce(gw, pooled_gap[["w"]]), gm1 = coalesce(gm1, pooled_gap[["m1"]]), gs1 = coalesce(gs1, pooled_gap[["s1"]]),
         gm2 = coalesce(gm2, pooled_gap[["m2"]]), gs2 = coalesce(gs2, pooled_gap[["s2"]]))

X <- design(pt, lv)
ser_item <- d %>% distinct(s, k) %>% arrange(s) %>% pull(k)
stan_data <- list(
  N = nrow(d), I = nrow(pt), K = nrow(items), C = length(cats), S = max(d$s), P = ncol(X),
  z = d$z, pat = d$i, item = d$k, ser = d$s, cat = items$c, X = X, ser_item = ser_item,
  dt = ifelse(d$prev_same, d$dt, 1), first = as.numeric(!d$prev_same),
  ell_a = ell_a, ell_b = ell_b,
  Ip = n_distinct(d$i), pstart = which(!duplicated(d$i)), pend = c(which(!duplicated(d$i))[-1] - 1L, nrow(d)),
  grainsize = if (GRAINSIZE > 0) GRAINSIZE else max(1L, n_distinct(d$i) %/% (4L * THREADS_PER_CHAIN))
)

# Starting values from simple moment estimates on the same cleaned data (successive differences per lab type),
# so warmup starts near the answer instead of at rstan's random inits. Three full runs from random inits never
# finished warming up at this model size (Oct 20).
safe_cor <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3) NA_real_ else suppressWarnings(cor(a[ok], b[ok]))
}
mom <- d %>% group_by(s) %>% mutate(dv = z - lag(z), dvp = lag(dv)) %>% ungroup() %>%
  group_by(k) %>% summarise(phi = clamp(1 + 2 * safe_cor(dv, dvp), 0.05, 0.95),
                            vd = var(dv, na.rm = TRUE), gap = median(dt, na.rm = TRUE), v = var(z), .groups = "drop") %>%
  right_join(tibble::tibble(k = seq_len(nrow(items))), by = "k") %>% arrange(k) %>%
  mutate(phi = coalesce(phi, 0.5), gap = coalesce(gap, 24), v = coalesce(v, 1),
         s2 = clamp(coalesce(vd / (2 * (1 - phi)), 0.5 * v), 0.05 * v, 0.95 * v),
         sd_r = sqrt(s2), sd_e = sqrt(clamp(0.5 * (v - s2), 0.01, 1)), ell = pmax(-gap / log(phi), 1))
std <- function(x) { m <- mean(log(x)); t <- max(sd(log(x)), 0.1); list(m = m, t = t, raw = (log(x) - m) / t) }
ie <- std(mom$sd_e); ir <- std(mom$sd_r)
init_v1 <- function() list(
  alpha = rnorm(nrow(items), 0, 0.05), beta_mu = rep(0, ncol(X)), beta_tau = rep(0.1, ncol(X)),
  beta_raw = matrix(0, ncol(X), nrow(items)), sd_a = rep(0.4, length(cats)), L_a = diag(length(cats)),
  a_raw = matrix(0, length(cats), nrow(pt)), e_raw = rep(0, max(d$s)),
  mu_le = ie$m, tau_le = ie$t, le_raw = ie$raw + rnorm(nrow(items), 0, 0.05),
  mu_lr = ir$m, tau_lr = ir$t, lr_raw = ir$raw + rnorm(nrow(items), 0, 0.05),
  mu_ln = ie$m, tau_ln = ie$t, ln_raw = ie$raw + rnorm(nrow(items), 0, 0.05),
  ell = clamp(mom$ell, ELL_LO * 2, ELL_HI / 2))
# v2: same moment-based starting point, expressed in the v2 parameters (same sd_r and ell as v1 would start at).
init_fun <- if (!OU_REPARAM) init_v1 else function() {
  init <- init_v1()
  init$log_ell <- log(init$ell)
  init$log_kappa <- 2 * (ir$m + ir$t * init$lr_raw) - init$log_ell
  init$lr_raw <- NULL
  init$ell <- NULL
  init
}

# v3: fixed length scale for sparsely measured lab types (see arm_C_bayes_v3.stan).
if (ELL_FIX_MODEL) {
  w_short <- ifelse(items$gm1 <= items$gm2, items$gw, 1 - items$gw)   # share of gaps in the short component
  fix <- items$itemid %in% FIX_ELL_ITEMS | w_short < FIX_ELL_SHORT_SHARE
  fix[is.na(fix)] <- FALSE
  stan_data$K_fix       <- sum(fix)
  stan_data$fix_idx     <- as.array(as.integer(which(fix)))
  stan_data$ell_fix_val <- as.array(mom$ell[fix])
  stan_data$free_idx    <- as.array(as.integer(which(!fix)))
  # Lab-type-level aggregates only: which lab types were fixed, at what length scale, and why.
  write_csv(tibble::tibble(itemid = items$itemid, k = items$k, share_short_gaps = w_short, median_gap_h = mom$gap,
                           carryover_phi = mom$phi, ell_fixed = fix, ell_value = ifelse(fix, mom$ell, NA_real_)),
            file.path(OUTPUT_DIR, "ell_fixed_by_item.csv"))
  message("Length scale fixed for ", sum(fix), " of ", length(fix), " lab types")
  init_v3_base <- init_fun
  init_fun <- function() {
    init <- init_v3_base()
    init$ell_free <- as.array(init$ell[!fix])
    init$ell <- NULL
    init
  }
}

# ---------------------------- FIT -------------------------------------------- #

HYPER <- c("alpha", "beta", "beta_mu", "beta_tau", "sd_a", "L_a", "sd_e", "sd_r", "sd_n", "ell",
           "mu_le", "tau_le", "mu_lr", "tau_lr", "mu_ln", "tau_ln")
if (OU_REPARAM) HYPER <- c(HYPER, "log_kappa")   # report mixing of the well-identified OU combination too
if (REUSE_FIT) {
  saved <- readRDS(file.path(OUTPUT_DIR, "fit_params.rds"))
  if (!identical(as.character(saved$items$itemid), as.character(items$itemid))) stop("REUSE_FIT: lab types differ from the saved fit")
  draws <- saved$draws
  converged <- saved$converged
  message("Reusing saved fit (no sampling)")
} else {
message("Compiling Stan model")
model <- stan_model(STAN_FILE)
message("Fitting (MCMC)")
t0 <- Sys.time()
fit <- sampling(model, data = stan_data, chains = CHAINS, iter = ITER, warmup = WARMUP, cores = CHAINS,
                seed = SEED, refresh = 0, pars = HYPER,   # pars: per-patient effects are not stored at all
                init = init_fun, control = list(adapt_delta = ADAPT_DELTA))
fit_minutes <- as.numeric(Sys.time() - t0, units = "mins")
draws <- rstan::extract(fit, pars = HYPER)

sm <- summary(fit, pars = HYPER)$summary
# Constants (fixed ell in v3, fixed entries of the Cholesky factor L_a) have no meaningful R-hat or ESS;
# rstan reports NA or a tiny ESS for them, which would fail the convergence check below on its own.
sm <- sm[is.finite(sm[, "sd"]) & sm[, "sd"] > 0, , drop = FALSE]
sp <- get_sampler_params(fit, inc_warmup = FALSE)
diag <- tibble::tibble(fit_minutes = fit_minutes, max_rhat = max(sm[, "Rhat"], na.rm = TRUE),
                       min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
                       n_divergent = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
                       max_treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 10))))
write_csv(diag, file.path(OUTPUT_DIR, "fit_diagnostics.csv"))
# Per parameter group: which part of the model mixes badly. Parameter-level only (no patient effects).
grp <- sub("\\[.*", "", rownames(sm))
by_group <- tibble::tibble(group = grp, rhat = sm[, "Rhat"], n_eff = sm[, "n_eff"]) %>% group_by(group) %>%
  summarise(n_params = n(), max_rhat = max(rhat, na.rm = TRUE), share_rhat_over_1.05 = mean(rhat > 1.05, na.rm = TRUE),
            min_n_eff = min(n_eff, na.rm = TRUE), .groups = "drop")
write_csv(by_group, file.path(OUTPUT_DIR, "fit_diagnostics_by_group.csv"))
converged <- isTRUE(all(by_group$max_rhat < 1.05 & by_group$min_n_eff > 100))
saveRDS(list(draws = draws, items = items, categories = cats, levels = lv, covariates = colnames(X),
             method = "mcmc", converged = converged), file.path(OUTPUT_DIR, "fit_params.rds"))
marker <- file.path(OUTPUT_DIR, "converged")
if (converged) invisible(file.create(marker)) else if (file.exists(marker)) invisible(file.remove(marker))
message("Converged (all groups Rhat < 1.05 and n_eff > 100): ", if (converged) "yes" else "no")
saveRDS(fit, file.path(OUTPUT_DIR, "fit_hyper.rds"))   # per-chain draws of HYPER only, for later diagnosis
}

if (!isTRUE(converged) && Sys.getenv("ALLOW_UNCONVERGED") != "1")
  stop("Fit not converged; set ALLOW_UNCONVERGED=1 to generate anyway")

# ---------------------------- GENERATE --------------------------------------- #

message("Generating Arm C lab values on Arm A's synthetic events")
g <- sample.int(length(draws$sd_a[, 1]), 1)          # one posterior draw per synthetic dataset
th <- lapply(draws, function(x) if (length(dim(x)) == 1) x[g] else if (length(dim(x)) == 2) x[g, ] else x[g, , ])
beta <- matrix(th$beta, nrow = ncol(X))               # P x K
Lsig <- diag(th$sd_a, length(cats)) %*% matrix(th$L_a, length(cats))

syn_pat <- read_csv(A_PAT, show_col_types = FALSE) %>% prep_cov()
a_ev <- read_csv(A_EV, show_col_types = FALSE) %>% mutate(itemid = as.character(itemid))
Xs <- design(syn_pat, lv)
A_syn <- matrix(rnorm(nrow(syn_pat) * length(cats)), ncol = length(cats)) %*% t(Lsig)   # patients x categories

syn <- a_ev %>% mutate(.row = row_number(), i = match(synthetic_patient_id, syn_pat$synthetic_patient_id)) %>%
  left_join(items %>% select(itemid, k, mu, sd, c, gw, gm1, gs1, gm2, gs2), by = "itemid")
m_rows <- syn %>% filter(!is.na(k), !is.na(i)) %>% arrange(i, k, synthetic_lab_index)
s_id <- vctrs::vec_group_id(m_rows[c("i", "k")])
pos <- sequence(tabulate(s_id))
comp1 <- runif(nrow(m_rows)) < m_rows$gw
gap <- ifelse(pos == 1, 0, exp(ifelse(comp1, rnorm(nrow(m_rows), m_rows$gm1, m_rows$gs1), rnorm(nrow(m_rows), m_rows$gm2, m_rows$gs2))))
hours <- ave(gap, s_id, FUN = cumsum)
e <- rnorm(max(s_id))[s_id] * th$sd_e[m_rows$k]
sr <- th$sd_r[m_rows$k]
r <- rnorm(nrow(m_rows)) * sr
for (tt in seq_len(max(pos))[-1]) {       # vectorised over all series, one step at a time
  ix <- which(pos == tt)
  rho <- exp(-gap[ix] / th$ell[m_rows$k[ix]])
  r[ix] <- rho * r[ix - 1] + sr[ix] * sqrt(-expm1(-2 * gap[ix] / th$ell[m_rows$k[ix]])) * (r[ix] / sr[ix])
}
zs <- th$alpha[m_rows$k] + rowSums(Xs[m_rows$i, , drop = FALSE] * t(beta[, m_rows$k, drop = FALSE])) +
  A_syn[cbind(m_rows$i, m_rows$c)] + e + r + rnorm(nrow(m_rows)) * th$sd_n[m_rows$k]
lo <- min(ev$valuenum); hi <- max(ev$valuenum)
syn$valuenum[m_rows$.row] <- clamp(m_rows$mu + m_rows$sd * zs, lo, hi)   # same global clamp as Arm A
syn$hours_since_series_start <- NA_real_
syn$hours_since_series_start[m_rows$.row] <- hours
syn_out <- syn %>% select(all_of(names(a_ev)), hours_since_series_start)
write_csv(syn_out, file.path(OUTPUT_DIR, "synthetic_C_bayes_labevents.csv"))
invisible(file.copy(A_PAT, file.path(OUTPUT_DIR, "synthetic_C_bayes_patients.csv"), overwrite = TRUE))

# ---------------------------- VALIDATE --------------------------------------- #
# All tables: modelled lab types only (>= MIN_PATIENTS patients), aggregates only.

message("Validating")
real <- d %>% transmute(pid = i, k, ord = t, z, cov_i = i)
mk <- function(val, ord) syn %>% mutate(v = val, ord = ord) %>% filter(!is.na(k), !is.na(i)) %>%
  transmute(pid = i, k, ord, z = (v - mu) / sd, cov_i = i)
cdat <- mk(syn$valuenum, syn$hours_since_series_start)
adat <- mk(a_ev$valuenum, syn$synthetic_lab_index)   # Arm A's original values (syn rows align with a_ev rows)

# 1. Marginals per lab type (z scale: real is mean 0, SD 1 by construction).
marg <- function(x, tag) x %>% group_by(k) %>%
  summarise(!!paste0("mean_", tag) := mean(z), !!paste0("sd_", tag) := sd(z), .groups = "drop")
write_csv(items %>% select(itemid, k) %>% left_join(marg(real, "real"), by = "k") %>%
            left_join(marg(adat, "A"), by = "k") %>% left_join(marg(cdat, "C"), by = "k"),
          file.path(OUTPUT_DIR, "validation_Cb_marginals.csv"))

# 2. Serial structure: successive-difference phi per step and patient share (same estimator as the prototype).
serial <- function(x, tag) x %>% arrange(pid, k, ord) %>% group_by(pid, k) %>%
  mutate(dv = z - lag(z), dvp = lag(dv)) %>% ungroup() %>% filter(!is.na(dvp)) %>% group_by(k) %>%
  summarise(n_pairs = n(), phi = 1 + 2 * suppressWarnings(cor(dv, dvp)), vd = var(dv), .groups = "drop") %>%
  left_join(x %>% group_by(k) %>% summarise(v = var(z), .groups = "drop"), by = "k") %>%
  transmute(k, n_pairs, !!paste0("phi_", tag) := phi,
            !!paste0("patient_share_", tag) := clamp(1 - vd / (2 * (1 - clamp(phi, 0, 0.99))) / v, 0, 1))
ser <- items %>% select(itemid, k) %>% inner_join(serial(real, "real"), by = "k") %>%
  left_join(serial(adat, "A") %>% select(-n_pairs), by = "k") %>% left_join(serial(cdat, "C") %>% select(-n_pairs), by = "k")
write_csv(ser %>% select(-n_pairs), file.path(OUTPUT_DIR, "validation_Cb_serial_by_item.csv"))
wm <- function(x) { ok <- is.finite(x); sum(x[ok] * ser$n_pairs[ok]) / sum(ser$n_pairs[ok]) }

# 3. Cross-lab correlation: correlation across patients of their mean z per lab category.
catcor <- function(x) {
  w <- x %>% mutate(c = items$c[k]) %>% group_by(pid, c) %>% summarise(mz = mean(z), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = c, values_from = mz)
  m <- suppressWarnings(cor(as.matrix(w[, -1]), use = "pairwise.complete.obs"))
  full <- matrix(NA_real_, length(cats), length(cats), dimnames = list(seq_along(cats), seq_along(cats)))
  full[rownames(m), colnames(m)] <- m
  dimnames(full) <- list(cats, cats)
  full
}
cr <- catcor(real); ca <- catcor(adat); cc <- catcor(cdat)
write_csv(as.data.frame(cr) %>% mutate(category = cats, .before = 1), file.path(OUTPUT_DIR, "validation_Cb_category_corr_real.csv"))
write_csv(as.data.frame(cc) %>% mutate(category = cats, .before = 1), file.path(OUTPUT_DIR, "validation_Cb_category_corr_C.csv"))
off <- function(m) m[upper.tri(m)]

# 4. Covariate effects: per lab type, regress each patient's mean z on the patient covariates.
coefs <- function(x, Xmat) x %>% group_by(k, cov_i) %>% summarise(mz = mean(z), .groups = "drop") %>%
  group_by(k) %>% group_modify(function(g, key) {
    Xi <- Xmat[g$cov_i, , drop = FALSE]; keep <- colSums(Xi != 0) > 0
    if (nrow(g) < MIN_PATIENTS || !any(keep)) return(tibble::tibble(term = character(), est = numeric()))
    b <- tryCatch(lm.fit(cbind(1, Xi[, keep, drop = FALSE]), g$mz)$coefficients[-1], error = function(e) NULL)
    if (is.null(b)) tibble::tibble(term = character(), est = numeric()) else tibble::tibble(term = colnames(Xi)[keep], est = unname(b))
  }) %>% ungroup()
cf <- coefs(real, X) %>% rename(est_real = est) %>%
  left_join(coefs(adat, Xs) %>% rename(est_A = est), by = c("k", "term")) %>%
  left_join(coefs(cdat, Xs) %>% rename(est_C = est), by = c("k", "term"))
write_csv(items %>% select(itemid, k) %>% inner_join(cf, by = "k"), file.path(OUTPUT_DIR, "validation_Cb_covariate_effects_by_item.csv"))
cf_sum <- cf %>% filter(is.finite(est_real)) %>% group_by(term) %>%
  summarise(median_real = median(est_real), median_A = median(est_A, na.rm = TRUE), median_C = median(est_C, na.rm = TRUE),
            cor_real_C_across_items = suppressWarnings(cor(est_real, est_C, use = "complete.obs")), .groups = "drop")
write_csv(cf_sum, file.path(OUTPUT_DIR, "validation_Cb_covariate_effects_summary.csv"))

# 5. Time gaps: median hours between consecutive labs of a type.
gap_real <- d %>% filter(prev_same) %>% group_by(k) %>% summarise(median_gap_real = median(dt), .groups = "drop")
gap_c <- tibble::tibble(k = m_rows$k, g = gap) %>% filter(g > 0) %>% group_by(k) %>% summarise(median_gap_C = median(g), .groups = "drop")
gp <- gap_real %>% left_join(gap_c, by = "k")

write_csv(tibble::tibble(
  metric = c("pooled_phi_per_step", "pooled_patient_share", "category_corr_mean_abs_diff",
             "covariate_effect_median_abs_diff", "gap_median_log_ratio", "share_numeric_rows_modelled"),
  real = c(wm(ser$phi_real), wm(ser$patient_share_real), 0, 0, 0, NA),
  A = c(wm(ser$phi_A), wm(ser$patient_share_A), mean(abs(off(ca) - off(cr)), na.rm = TRUE),
        median(abs(cf$est_A - cf$est_real), na.rm = TRUE), NA, NA),
  C = c(wm(ser$phi_C), wm(ser$patient_share_C), mean(abs(off(cc) - off(cr)), na.rm = TRUE),
        median(abs(cf$est_C - cf$est_real), na.rm = TRUE),
        median(log(gp$median_gap_C / gp$median_gap_real), na.rm = TRUE),
        # denominator: synthetic rows whose lab type has numeric values in the source (text-only lab types can't be modelled)
        nrow(m_rows) / sum(syn$itemid %in% unique(ev$itemid) & !is.na(syn$i)))),
  file.path(OUTPUT_DIR, "validation_Cb_summary.csv"))

message("Arm C (Bayesian) complete. Outputs in: ", OUTPUT_DIR)
message(paste(" -", list.files(OUTPUT_DIR), collapse = "\n"))
