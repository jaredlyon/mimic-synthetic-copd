################################################################################
# ARM C (IMPROVED PROTOTYPE, NOT REALLY): PARAMETRIC + REPEATED MEASURES (patient random effect + AR(1))
#
# Design: Arm C is Arm A with one change. Patients, lab types, units, flags and
# reference ranges are taken unchanged from Arm A's synthetic output; only the lab
# values (valuenum) are regenerated. So A vs C differs ONLY in within-patient
# dependence, which is the comparison the project's 2x2 design asks for.
#
# Model, per lab type k (same Gaussian, raw scale, as Arm A lines 562-624):
#   Arm A:  y_it = mu_k + e_it                 e ~ N(0, sd_k^2)          independent
#   Arm C:  y_it = mu_k + b_ik + u_it          b ~ N(0, icc_k sd_k^2)     shared by all of
#                                              patient i's lab-k values;
#           u_it = phi_k u_i,t-1 + innovation, stationary var (1-icc_k) sd_k^2
# Total variance per lab type is unchanged, so the marginal distribution matches
# Arm A in expectation; only the dependence between a patient's repeated labs of
# the same type changes. t is the order of a patient's lab-k values: Arm A's
# synthetic_lab_index (synthetic labs have no timestamps).
#
# Estimation (method of moments; a hierarchical Bayesian fit is the planned upgrade):
#   phi_k and s2_k = var_diff_k / (2 (1 - phi_k)) come from arm_C_serial_diagnostic.sql
#   (successive differences in time order, run on the database), and
#   icc_k = 1 - s2_k / sd_k^2. Lab types without a serial estimate (< 11 patients)
#   use the pooled phi and the one-way ANOVA icc (or the pooled icc if sparse).
#   Without the serial file, phi = 0 and the model reduces to a random intercept.
#
# Not modelled (measured in validation):
#   - encounter-level effects: measured below from public_encounter_id
#   - which lab types a patient gets (panel structure): inherited from Arm A,
#     compared below in validation_C_item_panel.csv
#   - irregular time gaps: AR(1) is per step, not per hour
#   - dependence in flag/priority/unit: inherited from Arm A
#
# Inputs:
#   1. 04_baseline_deidentified_release.csv  (source events)
#   2. Arm A output directory (synthetic_A_parametric_patients.csv, _labevents.csv)
#   3. output directory
#   4. serial_by_item.csv from arm_C_serial_diagnostic.sql (optional; serial_pooled.csv read from same folder)
#
# Console output names stages and files only; no data-derived values are printed.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
get_arg_or_env <- function(i, env_name, default = NA_character_) {
  if (length(args) >= i && nzchar(args[[i]])) return(args[[i]])
  Sys.getenv(env_name, unset = default)
}

SOURCE_EVENT_FILE <- get_arg_or_env(1, "SOURCE_EVENT_FILE", "/srv/project/runs/inputs/deid/04_baseline_deidentified_release.csv")
ARM_A_DIR         <- get_arg_or_env(2, "ARM_A_DIR", "/srv/project/runs/inputs/armA_skeleton")
#OUTPUT_DIR        <- get_arg_or_env(3, "OUTPUT_DIR", "/srv/project/runs/arm_C0/20261114_baseline_hah2k")
OUTPUT_DIR        <- get_arg_or_env(3, "OUTPUT_DIR", "/srv/project/runs/arm_C0/20261115_improved_hah2k")

SEED       <- as.integer(Sys.getenv("SEED", unset = "20260507"))
MIN_GROUPS <- as.integer(Sys.getenv("MIN_GROUPS", unset = "11"))  # also the small-cell rule for per-item tables
ICC_MAX    <- 0.999
PHI_MAX    <- as.numeric(Sys.getenv("PHI_MAX", unset = "0.99"))  # ponytail: clamp; near 1, s2 = var_diff / (2 (1 - phi)) explodes
# Experimental regularization strength for AR(1) estimates
PHI_SHRINK_LAMBDA <- 100
SERIAL_FILE <- get_arg_or_env(4, "SERIAL_FILE", "/srv/project/runs/arm_C0/serial_diagnostic/serial_by_item.csv")

A_PATIENT_FILE <- file.path(ARM_A_DIR, "synthetic_A_parametric_patients.csv")
A_EVENT_FILE   <- file.path(ARM_A_DIR, "synthetic_A_parametric_labevents.csv")
for (f in c(SOURCE_EVENT_FILE, A_PATIENT_FILE, A_EVENT_FILE)) if (!file.exists(f)) stop("Input not found: ", f)

suppressPackageStartupMessages({ library(dplyr); library(readr) })
set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------- HELPERS ---------------------------------------- #

# One-way random-effects variance components of valuenum within each lab type,
# grouping by `group_col` (patient or encounter). Unbalanced ANOVA estimator:
#   var_within  = MSW
#   var_between = max(0, (MSB - MSW) / n0),  n0 = (N - sum(n_g^2)/N) / (G - 1)
# info_discarded_bits: total correlation of each group's measurements under a
# Gaussian compound-symmetry model, -0.5 log2[(1-icc)^(n-1) (1+(n-1)icc)], summed
# over groups. It is the information an independence model (Arm A) throws away.
dependence_by_item <- function(df, group_col) {
  groups <- df %>%
    filter(is.finite(valuenum)) %>%
    group_by(itemid, g = .data[[group_col]]) %>%
    summarise(n = n(), m = mean(valuenum), ss = sum((valuenum - m)^2), .groups = "drop")

  items <- groups %>%
    group_by(itemid) %>%
    summarise(
      n_obs = sum(n), n_groups = n(), n_groups_repeated = sum(n >= 2),
      ssw = sum(ss), ssb = sum(n * (m - sum(n * m) / sum(n))^2), sum_n2 = sum(n^2),
      .groups = "drop"
    ) %>%
    mutate(
      msw = ifelse(n_obs > n_groups, ssw / (n_obs - n_groups), NA_real_),
      msb = ifelse(n_groups > 1, ssb / (n_groups - 1), NA_real_),
      n0 = ifelse(n_groups > 1, (n_obs - sum_n2 / n_obs) / (n_groups - 1), NA_real_),
      var_between = pmax(0, (msb - msw) / n0),
      var_within = msw,
      icc = pmin(ICC_MAX, var_between / (var_between + var_within))
    ) %>%
    select(itemid, n_obs, n_groups, n_groups_repeated, var_between, var_within, icc)

  info <- groups %>%
    inner_join(items %>% select(itemid, icc), by = "itemid") %>%
    filter(is.finite(icc), n >= 2) %>%
    mutate(bits = -0.5 * ((n - 1) * log2(1 - icc) + log2(1 + (n - 1) * icc))) %>%
    group_by(itemid) %>%
    summarise(info_discarded_bits = sum(bits), .groups = "drop")

  items %>% left_join(info, by = "itemid")
}

summarise_dependence <- function(dep, dataset, level) {
  ok <- dep %>% filter(is.finite(icc), n_groups_repeated >= MIN_GROUPS)
  tibble::tibble(
    dataset = dataset, level = level,
    n_items_estimated = nrow(ok),
    pooled_icc = sum(ok$icc * ok$n_obs) / sum(ok$n_obs),
    median_item_icc = median(ok$icc),
    info_discarded_bits_total = sum(ok$info_discarded_bits, na.rm = TRUE),
    info_discarded_bits_per_lab = sum(ok$info_discarded_bits, na.rm = TRUE) / sum(ok$n_obs)
  )
}

js_divergence_numeric <- function(x, y, bins = 30) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 5 || length(y) < 5) return(NA_real_)
  rng <- range(c(x, y)); if (rng[1] == rng[2]) return(0)
  brks <- seq(rng[1], rng[2], length.out = bins + 1)
  px <- hist(x, brks, plot = FALSE)$counts; px <- px / sum(px)
  py <- hist(y, brks, plot = FALSE)$counts; py <- py / sum(py)
  m <- 0.5 * (px + py)
  kl <- function(p, q) { i <- p > 0 & q > 0; sum(p[i] * log2(p[i] / q[i])) }
  0.5 * kl(px, m) + 0.5 * kl(py, m)
}

# ---------------------------- READ ------------------------------------------- #

message("Arm C prototype: reading inputs")
src <- read_csv(SOURCE_EVENT_FILE, show_col_types = FALSE,
                col_select = c(public_patient_id, public_encounter_id, itemid, valuenum)) %>%
  mutate(itemid = as.character(itemid), valuenum = suppressWarnings(as.numeric(valuenum)))
a_events <- read_csv(A_EVENT_FILE, show_col_types = FALSE) %>%
  mutate(itemid = as.character(itemid), valuenum = as.numeric(valuenum))

# ---------------------------- FIT -------------------------------------------- #

message("Estimating within-patient dependence per lab type")
dep_src_patient   <- dependence_by_item(src, "public_patient_id")
dep_src_encounter <- dependence_by_item(src, "public_encounter_id")
pooled_icc <- summarise_dependence(dep_src_patient, "source", "patient")$pooled_icc
if (!is.finite(pooled_icc)) pooled_icc <- 0

# Item mean/SD exactly as Arm A computes them (lines 562-591), incl. its global fallbacks.
global_mu <- mean(src$valuenum, na.rm = TRUE)
global_sd <- sd(src$valuenum, na.rm = TRUE)
params <- src %>%
  group_by(itemid) %>%
  summarise(mu = mean(valuenum, na.rm = TRUE), sd = sd(valuenum, na.rm = TRUE), .groups = "drop") %>%
  mutate(mu = ifelse(is.finite(mu), mu, global_mu),
         sd = ifelse(is.finite(sd) & sd > 0, sd, global_sd)) %>%
  left_join(dep_src_patient %>% select(itemid, icc, n_groups_repeated), by = "itemid") %>%
  mutate(icc_anova = ifelse(is.finite(icc) & n_groups_repeated >= MIN_GROUPS, icc, pooled_icc))

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)
if (file.exists(SERIAL_FILE)) {
  serial <- read_csv(SERIAL_FILE, show_col_types = FALSE) %>%
    mutate(itemid = as.character(itemid), phi = clamp(phi_ar1, 0, PHI_MAX)) %>%
    filter(is.finite(phi), is.finite(var_diff))
  pooled_phi <- clamp(sum(serial$phi * serial$n_pairs) / sum(serial$n_pairs), 0, PHI_MAX)
  message("Using serial estimates from ", SERIAL_FILE)
} else {
  #serial <- tibble::tibble(itemid = character(), phi = numeric(), var_diff = numeric())
  serial <- tibble::tibble(itemid = character(), phi = numeric(), var_diff = numeric(), n_pairs = numeric())
  pooled_phi <- 0
  message("No serial file; generating random intercept only (phi = 0)")
}
if (!is.finite(pooled_phi)) pooled_phi <- 0

# Preserve the original AR(1) estimate and ICC calculation.
# Apply sample-size-aware shrinkage only to the AR(1)
# parameter used during synthetic generation.
params <- params %>%
  left_join(
    serial %>%
      select(itemid, phi_item = phi, var_diff, n_pairs),
    by = "itemid"
  ) %>%
  mutate(
    # Original ICC calculation (unchanged from baseline)
    icc_used = ifelse(
      is.finite(phi_item),
      clamp(
        1 - var_diff / (2 * (1 - phi_item)) / sd^2,
        0,
        ICC_MAX
      ),
      icc_anova
    ),

    # Weight based on the number of observation pairs
    phi_weight = ifelse(
      is.finite(n_pairs) & n_pairs > 0,
      n_pairs / (n_pairs + PHI_SHRINK_LAMBDA),
      0
    ),

    # Regularized AR(1) parameter
    phi = clamp(
      phi_weight * coalesce(phi_item, pooled_phi) +
        (1 - phi_weight) * pooled_phi,
      0,
      PHI_MAX
    )
  )

# ---------------------------- SYNTHESIZE ------------------------------------- #

message("Generating Arm C lab values on Arm A's synthetic events")
syn <- a_events %>%
  left_join(params %>% select(itemid, mu, sd, icc_used, phi), by = "itemid") %>%
  mutate(mu = coalesce(mu, global_mu), sd = coalesce(sd, global_sd),
         icc_used = coalesce(icc_used, pooled_icc), phi = coalesce(phi, pooled_phi)) %>%
  arrange(synthetic_patient_id, itemid, synthetic_lab_index)
gid <- vctrs::vec_group_id(syn[c("synthetic_patient_id", "itemid")])
pos <- sequence(tabulate(gid))            # position within each (patient, lab type) series; rows are sorted
b <- rnorm(max(gid))[gid]
u <- rnorm(nrow(syn))                     # stationary AR(1), unit variance: u_1 ~ N(0,1)
for (t in seq_len(max(pos))[-1]) {        # vectorised over all series at once, one step at a time
  i <- which(pos == t)
  u[i] <- syn$phi[i] * u[i - 1] + sqrt(1 - syn$phi[i]^2) * u[i]
}
syn$valuenum <- syn$mu + sqrt(syn$icc_used) * syn$sd * b + sqrt(1 - syn$icc_used) * syn$sd * u
lo <- min(src$valuenum, na.rm = TRUE); hi <- max(src$valuenum, na.rm = TRUE)
syn$valuenum <- pmin(pmax(syn$valuenum, lo), hi)  # same global clamp as Arm A
syn <- syn %>% arrange(synthetic_labevent_id)
syn <- syn %>% select(all_of(names(a_events)))

write_csv(syn, file.path(OUTPUT_DIR, "synthetic_C_mixed_labevents.csv"))
invisible(file.copy(A_PATIENT_FILE, file.path(OUTPUT_DIR, "synthetic_C_mixed_patients.csv"), overwrite = TRUE))

# ---------------------------- VALIDATE --------------------------------------- #

message("Validating dependence, marginals and lab panels")
dep_a <- dependence_by_item(a_events, "synthetic_patient_id")
dep_c <- dependence_by_item(syn, "synthetic_patient_id")

write_csv(bind_rows(
  summarise_dependence(dep_src_patient, "source", "patient"),
  summarise_dependence(dep_src_encounter, "source", "encounter"),
  summarise_dependence(dep_a, "synthetic_A", "patient"),
  summarise_dependence(dep_c, "synthetic_C", "patient")
) %>% mutate(js_valuenum_vs_source = c(NA, NA,
                                       js_divergence_numeric(src$valuenum, a_events$valuenum),
                                       js_divergence_numeric(src$valuenum, syn$valuenum))),
file.path(OUTPUT_DIR, "validation_C_dependence_summary.csv"))

# Per lab type, only where the source has >= MIN_GROUPS patients with repeats (small-cell rule).
keep <- dep_src_patient %>% filter(n_groups_repeated >= MIN_GROUPS) %>% pull(itemid)
pick <- function(d, prefix) d %>% filter(itemid %in% keep) %>% select(itemid, icc) %>% rename_with(~ prefix, icc)
write_csv(
  dep_src_patient %>% filter(itemid %in% keep) %>%
    select(itemid, n_patients_with_repeats = n_groups_repeated, icc_source_patient = icc) %>%
    left_join(pick(dep_src_encounter, "icc_source_encounter"), by = "itemid") %>%
    left_join(pick(dep_a, "icc_synthetic_A"), by = "itemid") %>%
    left_join(pick(dep_c, "icc_synthetic_C"), by = "itemid"),
  file.path(OUTPUT_DIR, "validation_C_dependence_by_item.csv"))

moments <- function(d, prefix) d %>% filter(itemid %in% keep) %>% group_by(itemid) %>%
  summarise(mean = mean(valuenum, na.rm = TRUE), sd = sd(valuenum, na.rm = TRUE), .groups = "drop") %>%
  rename_with(~ paste0(.x, "_", prefix), c(mean, sd))
write_csv(moments(src, "source") %>% left_join(moments(a_events, "A"), by = "itemid") %>%
            left_join(moments(syn, "C"), by = "itemid"),
          file.path(OUTPUT_DIR, "validation_C_item_marginals.csv"))

# Serial dependence beyond the patient level, same successive-difference estimator as the SQL diagnostic,
# ordered by synthetic_lab_index. Only lab types the diagnostic reported (>= 11 patients).
diffs <- function(d) d %>% filter(itemid %in% serial$itemid, is.finite(valuenum)) %>%
  arrange(synthetic_patient_id, itemid, synthetic_lab_index) %>%
  group_by(synthetic_patient_id, itemid) %>%
  mutate(dv = valuenum - lag(valuenum), dv_prev = lag(dv)) %>% ungroup() %>%
  filter(!is.na(dv_prev))
phi_of <- function(dd) 1 + 2 * suppressWarnings(cor(dd$dv, dd$dv_prev))
d_a <- diffs(a_events); d_c <- diffs(syn)
# patient_share: fraction of a lab type's variance at the patient level, from the same differences
# (1 - var_diff / (2 (1 - phi)) / sd^2). Unlike the ANOVA ICC above it doesn't depend on series length, and
# Arm A's synthetic series are shorter than the real ones, so THIS is the fair A/C-vs-source comparison.
# For the source it is icc_used, the value Arm C generated from.
by_item <- function(dd, sdtab, tag) dd %>% group_by(itemid) %>%
  summarise(phi = 1 + 2 * suppressWarnings(cor(dv, dv_prev)), var_diff = var(dv), .groups = "drop") %>%
  left_join(sdtab, by = "itemid") %>%
  transmute(itemid, !!paste0("phi_", tag) := phi,
            !!paste0("patient_share_", tag) := clamp(1 - var_diff / (2 * (1 - clamp(phi, 0, PHI_MAX))) / sd^2, 0, 1))
sd_of <- function(d) d %>% group_by(itemid) %>% summarise(sd = sd(valuenum, na.rm = TRUE), .groups = "drop")
serial_tab <- serial %>% select(itemid, n_pairs, phi_source = phi) %>%
  left_join(params %>% select(itemid, patient_share_source = icc_used), by = "itemid") %>%
  left_join(by_item(d_a, sd_of(a_events), "A"), by = "itemid") %>%
  left_join(by_item(d_c, sd_of(syn), "C"), by = "itemid")
write_csv(serial_tab %>% select(-n_pairs), file.path(OUTPUT_DIR, "validation_C_serial_by_item.csv"))
wmean <- function(x) { ok <- is.finite(x); if (any(ok)) sum(x[ok] * serial_tab$n_pairs[ok]) / sum(serial_tab$n_pairs[ok]) else NA_real_ }
pooled_file <- file.path(dirname(SERIAL_FILE), "serial_pooled.csv")
write_csv(tibble::tibble(
  dataset = c("source", "synthetic_A", "synthetic_C"),
  pooled_phi_ar1 = c(if (file.exists(pooled_file)) read_csv(pooled_file, show_col_types = FALSE)$pooled_phi_ar1 else NA,
                     if (nrow(d_a)) phi_of(d_a) else NA, if (nrow(d_c)) phi_of(d_c) else NA),
  pooled_patient_share = c(wmean(serial_tab$patient_share_source), wmean(serial_tab$patient_share_A),
                           wmean(serial_tab$patient_share_C))),
  file.path(OUTPUT_DIR, "validation_C_serial_summary.csv"))

# Panel structure: how concentrated each patient's labs are on a few lab types.
panel <- function(d, id, dataset) d %>% group_by(.data[[id]]) %>%
  summarise(n = n(), k = n_distinct(itemid), .groups = "drop") %>%
  summarise(dataset = dataset, mean_labs_per_patient = mean(n),
            mean_distinct_lab_types_per_patient = mean(k), mean_repeats_per_lab_type = mean(n / k))
write_csv(bind_rows(panel(src, "public_patient_id", "source"),
                    panel(a_events, "synthetic_patient_id", "synthetic_A_and_C")),
          file.path(OUTPUT_DIR, "validation_C_item_panel.csv"))

message("Arm C prototype complete. Outputs in: ", OUTPUT_DIR)
message(paste(" -", list.files(OUTPUT_DIR), collapse = "\n"))
