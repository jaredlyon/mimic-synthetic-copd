################################################################################
# ARM D: CART BLOCK-TRAJECTORY TRANSPLANT
# Per-lab Box-Cox / Yeo-Johnson marginals match C-ME. CART selects patient blocks
# within category; donor deviations and gaps preserve within-series dependence.
# Arm A supplies the patient/event skeleton and all unmodeled values.
# PRIVACY: donor pools, trees and real trajectories stay in memory only.
# Inputs: 03_internal_analytic_dataset.csv, 02_patient_summary_baseline.csv,
#         ARM_A_DIR, OUTPUT_DIR. Restricted inputs remain on the server.
# Env: SEED (20260507), MIN_PATIENTS (11), MIN_DONOR_NODE (5),
#      TREE_CP_REG (1e-5), TREE_MAXDEPTH (12), SMOOTH_BW_SCALE (1.0),
#      VALUE_JITTER_SD (0.15; smallest tested value passing the difference privacy check on real data),
#      GAP_JITTER_LOGSD (0.1).
# Outputs: synthetic_D_patients.csv, synthetic_D_labevents.csv,
#          validation_D_privacy_noncopying.csv, validation_D_donor_nodes.csv,
#          validation_D_summary.csv. No fitted objects are persisted.
# Console: stage names, file names and yes/no flags only; numbers go to files.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, env, default) if (length(args) >= i && nzchar(args[[i]])) args[[i]] else Sys.getenv(env, default)
EVENT_FILE <- arg(1, "EVENT_FILE", "03_internal_analytic_dataset.csv")
PATIENT_FILE <- arg(2, "PATIENT_FILE", "02_patient_summary_baseline.csv")
ARM_A_DIR <- arg(3, "ARM_A_DIR", "synthetic_arm_A_outputs")
OUTPUT_DIR <- arg(4, "OUTPUT_DIR", "synthetic_arm_D_outputs")
SEED <- as.integer(Sys.getenv("SEED", "20260507"))
MIN_PATIENTS <- as.integer(Sys.getenv("MIN_PATIENTS", "11"))
MIN_DONOR_NODE <- as.integer(Sys.getenv("MIN_DONOR_NODE", "5"))
TREE_CP_REG <- as.numeric(Sys.getenv("TREE_CP_REG", "1e-5"))
TREE_MAXDEPTH <- as.integer(Sys.getenv("TREE_MAXDEPTH", "12"))
SMOOTH_BW_SCALE <- as.numeric(Sys.getenv("SMOOTH_BW_SCALE", "1.0"))
VALUE_JITTER_SD <- as.numeric(Sys.getenv("VALUE_JITTER_SD", "0.15"))
GAP_JITTER_LOGSD <- as.numeric(Sys.getenv("GAP_JITTER_LOGSD", "0.1"))
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source(file.path(self_dir, "arm_C_shared.R"))

COV <- c("copd_public", "age_group_k5", "gender_public")
prep_cov <- function(df) df %>% mutate(copd_public = yes_no(copd_public), age_group_k5 = clean_chr(age_group_k5), gender_public = clean_chr(gender_public))
# sample(x, 1) treats a lone numeric index as a range; always sample positions.
one <- function(x) x[sample.int(length(x), 1L)]

fit_category <- function(dat, category) {
  global <- as.character(dat$public_patient_id)
  levels <- lapply(setNames(COV, COV), function(v) sort(unique(dat[[v]])))
  for (v in COV) dat[[v]] <- factor(dat[[v]], levels = levels[[v]])
  fit <- NULL; pools <- list()
  if (nrow(dat) >= 2 * MIN_DONOR_NODE && length(unique(dat$block_level)) > 1L) {
    fit <- rpart::rpart(block_level ~ copd_public + age_group_k5 + gender_public + log_block_rows,
      data = dat, method = "anova", control = rpart::rpart.control(
        minbucket = MIN_DONOR_NODE, minsplit = max(2 * MIN_DONOR_NODE, 20),
        cp = TREE_CP_REG, maxdepth = TREE_MAXDEPTH, xval = 0,
        maxsurrogate = 3, usesurrogate = 2))
    # Match Arm B's non-partykit prediction rule. Equal fitted-value leaves merge.
    leaf <- as.character(round(fit$frame$yval[fit$where], 10))
    pools <- split(global, leaf)
  }
  sizes <- tibble::tibble(category = category, node = "__GLOBAL__", n_donor_patients = length(global))
  if (length(pools)) sizes <- bind_rows(sizes, tibble::tibble(category = category,
    node = names(pools), n_donor_patients = lengths(pools)))
  pools <- pools[lengths(pools) >= MIN_DONOR_NODE]
  list(fit = fit, levels = levels, pools = pools, global = global, sizes = sizes)
}

predict_leaf <- function(model, nd) {
  if (is.null(model$fit)) return(rep("__GLOBAL__", nrow(nd)))
  for (v in COV) {
    x <- as.character(nd[[v]]); x[!x %in% model$levels[[v]]] <- model$levels[[v]][1L]
    nd[[v]] <- factor(x, levels = model$levels[[v]])
  }
  leaf <- as.character(round(predict(model$fit, newdata = nd), 10))
  leaf[is.na(leaf) | !leaf %in% names(model$pools)] <- "__GLOBAL__"
  leaf
}

window <- function(index, n, s_dev, s_gaps, s_size) {
  m <- s_size[index]
  take <- min(m, n)
  start <- if (m >= n) sample.int(m - n + 1L, 1L) else 1L
  ix <- seq.int(start, length.out = take)
  list(dev = s_dev[[index]][ix],
    gaps = if (take > 1L) s_gaps[[index]][ix[-length(ix)]] else numeric())
}

transplant <- function(first, pool, global, n, q, gm, s_level, s_dev, s_gaps, s_size, bw) {
  draw <- window(first, n, s_dev, s_gaps, s_size)
  filled <- length(draw$dev)
  stitched <- filled < n
  dev <- numeric(n); gaps <- numeric(n - 1L)
  dev[seq_len(filled)] <- draw$dev
  if (filled > 1L) gaps[seq_len(filled - 1L)] <- draw$gaps
  used <- integer(n); used[1L] <- first; n_used <- 1L
  while (filled < n) {
    candidates <- setdiff(pool, used[seq_len(n_used)])
    if (!length(candidates)) candidates <- setdiff(global, used[seq_len(n_used)])
    if (!length(candidates)) candidates <- if (length(pool)) pool else global
    donor <- one(candidates)
    next_draw <- window(donor, n - filled, s_dev, s_gaps, s_size)
    take <- length(next_draw$dev)
    gaps[filled] <- draw_hours(c(1L, 1L), c(q, q), gm$Q, gm$pooled)[2L]
    dev[filled + seq_len(take)] <- next_draw$dev
    if (take > 1L) gaps[filled + seq_len(take - 1L)] <- next_draw$gaps
    filled <- filled + take
    n_used <- n_used + 1L; used[n_used] <- donor
  }
  level <- s_level[first] + rnorm(1L, 0, bw)
  gaps <- pmax(gaps * exp(rnorm(n - 1L, 0, GAP_JITTER_LOGSD)), MIN_GAP_HOURS)
  list(x = level + dev + rnorm(n, 0, VALUE_JITTER_SD),
    hours = cumsum(c(0, gaps)), stitched = stitched)
}

main <- function() {
  settings <- c(SEED, MIN_PATIENTS, MIN_DONOR_NODE, TREE_CP_REG, TREE_MAXDEPTH,
    SMOOTH_BW_SCALE, VALUE_JITTER_SD, GAP_JITTER_LOGSD)
  if (any(!is.finite(settings)) || MIN_PATIENTS < 2L || MIN_DONOR_NODE < 1L ||
      TREE_CP_REG < 0 || TREE_MAXDEPTH < 1L || TREE_MAXDEPTH > 30L ||
      any(c(SMOOTH_BW_SCALE, VALUE_JITTER_SD, GAP_JITTER_LOGSD) < 0)) stop("Invalid settings")
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  set.seed(SEED)
  message("Reading inputs")
  pt <- read_csv(PATIENT_FILE, show_col_types = FALSE, progress = FALSE,
    col_select = c(public_patient_id, all_of(COV))) %>% prep_cov()
  pt <- pt %>% distinct(public_patient_id, .keep_all = TRUE)
  ev <- read_csv(EVENT_FILE, show_col_types = FALSE, progress = FALSE,
    col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum, category)) %>%
    mutate(itemid = as.character(itemid), valuenum = suppressWarnings(as.numeric(valuenum)),
      t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600, category = clean_chr(category)) %>%
    filter(is.finite(valuenum), is.finite(t), public_patient_id %in% pt$public_patient_id) %>%
    distinct(public_patient_id, itemid, charttime_parsed, valuenum, .keep_all = TRUE) %>%
    arrange(public_patient_id, itemid, t, labevent_id) %>% group_by(public_patient_id, itemid) %>%
    mutate(hours = t - min(t)) %>% ungroup()
  if (!nrow(ev)) stop("No numeric labs")
  items <- ev %>% group_by(itemid) %>% summarise(n_patients = n_distinct(public_patient_id), n_rows = n(),
    sd = sd(valuenum), category = names(which.max(table(category))), .groups = "drop") %>%
    mutate(eligible = n_patients >= MIN_PATIENTS & is.finite(sd) & sd > 0)
  eligible <- which(items$eligible)
  message("Preparing lab marginals")
  marginals <- lapply(items$itemid[eligible], function(id) lab_marginal(ev$valuenum[ev$itemid == id]))
  fields <- c("transform", "lambda", "tmu", "tsd", "is_integer", "q005", "q995")
  for (name in fields) {
    items[[name]] <- if (name == "transform") rep(NA_character_, nrow(items)) else if (name == "is_integer") rep(NA, nrow(items)) else rep(NA_real_, nrow(items))
    if (length(eligible)) items[[name]][eligible] <- vapply(marginals, function(m) m[[name]], marginals[[1L]][[name]])
  }
  marg <- setNames(marginals, items$itemid[eligible])
  modeled_ev <- ev %>% filter(itemid %in% items$itemid[eligible])
  modeled_ev$category <- items$category[match(modeled_ev$itemid, items$itemid)]
  modeled_ev$y <- NA_real_
  for (k in eligible) {
    ix <- which(modeled_ev$itemid == items$itemid[k]); it <- items[k, ]
    modeled_ev$y[ix] <- (forward(modeled_ev$valuenum[ix], it$transform, it$lambda) - it$tmu) / it$tsd
  }
  gm <- gap_quantiles(modeled_ev %>% transmute(key = itemid,
    series = vctrs::vec_group_id(across(c(public_patient_id, itemid))), t))
  series <- modeled_ev %>% group_by(public_patient_id, itemid, category) %>%
    summarise(level = mean(y), dev = list(y - mean(y)), gaps = list(pmax(diff(t), MIN_GAP_HOURS)), .groups = "drop") %>%
    mutate(pid = as.character(public_patient_id), size = lengths(dev))
  blocks <- modeled_ev %>% group_by(public_patient_id, category) %>%
    summarise(block_level = mean(y), log_block_rows = log(n()), .groups = "drop") %>%
    left_join(pt, by = "public_patient_id")
  A_PAT <- file.path(ARM_A_DIR, "synthetic_A_parametric_patients.csv")
  A_EV <- file.path(ARM_A_DIR, "synthetic_A_parametric_labevents.csv")
  syn_pat <- read_csv(A_PAT, show_col_types = FALSE, progress = FALSE) %>% prep_cov()
  a_ev <- read_csv(A_EV, show_col_types = FALSE, progress = FALSE)
  syn <- a_ev
  val <- as.numeric(syn$valuenum)
  hrs <- rep(NA_real_, nrow(syn))
  modeled <- logical(nrow(syn))
  keys <- as.character(a_ev$itemid)
  lab_index <- a_ev$synthetic_lab_index
  pidx <- match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id)
  n_series <- 0L; n_primary <- 0L; n_stitched <- 0L
  n_blocks <- 0L; n_global <- 0L
  node_sizes <- list(tibble::tibble(category = character(), node = character(), n_donor_patients = integer()))
  message("Fitting category trees and generating trajectories")
  for (cat in unique(items$category[eligible])) {
    model <- fit_category(blocks[blocks$category == cat, ], cat)
    node_sizes[[length(node_sizes) + 1L]] <- model$sizes
    s <- series[series$category == cat, ]
    s_pid <- s$pid; s_level <- s$level
    s_dev <- s$dev; s_gaps <- s$gaps; s_size <- s$size
    by_lab <- split(seq_len(nrow(s)), s$itemid)
    idx_by_lab <- lapply(by_lab, function(ix) setNames(ix, s_pid[ix]))
    gap_index <- setNames(match(names(by_lab), gm$keys), names(by_lab))
    cache <- new.env(hash = TRUE, parent = emptyenv())
    ix <- which(keys %in% names(by_lab) & !is.na(pidx))
    if (!length(ix)) next
    syn_blocks <- split(ix, pidx[ix])
    nd <- as.data.frame(syn_pat[as.integer(names(syn_blocks)), ])
    nd$log_block_rows <- log(lengths(syn_blocks))
    leaves <- predict_leaf(model, nd)
    for (b in seq_along(syn_blocks)) {
      global_pool <- leaves[b] == "__GLOBAL__"
      pool <- if (global_pool) model$global else model$pools[[leaves[b]]]
      if (!exists(leaves[b], cache, inherits = FALSE)) {
        assign(leaves[b], new.env(hash = TRUE, parent = emptyenv()), cache)
      }
      leaf_cache <- get(leaves[b], cache, inherits = FALSE)
      n_blocks <- n_blocks + 1L; n_global <- n_global + as.integer(global_pool)
      lab_rows <- split(syn_blocks[[b]], keys[syn_blocks[[b]]])
      coverage <- numeric(length(pool))
      for (id in names(lab_rows)) {
        m <- s_size[idx_by_lab[[id]][pool]]; m[is.na(m)] <- 0L
        coverage <- coverage + pmin(m, length(lab_rows[[id]]))
      }
      primary <- one(pool[coverage == max(coverage)])
      for (id in names(lab_rows)) {
        global <- by_lab[[id]]
        if (!length(global)) next
        if (!exists(id, leaf_cache, inherits = FALSE)) {
          local <- unname(idx_by_lab[[id]][pool])
          local <- local[!is.na(local)]
          levels <- s_level[local]
          if (length(levels) < 3L) levels <- s_level[global]
          bw <- if (length(levels) >= 3L) stats::bw.nrd0(levels) * SMOOTH_BW_SCALE else 0
          if (!is.finite(bw) || bw < 0) bw <- 0
          assign(id, list(local = local, bw = bw), leaf_cache)
        }
        cached <- get(id, leaf_cache, inherits = FALSE)
        local <- cached$local
        first <- unname(idx_by_lab[[id]][primary])
        if (is.na(first)) first <- one(if (length(local)) local else global)
        rows <- lab_rows[[id]]; rows <- rows[order(lab_index[rows])]
        draw <- transplant(first, local, global, length(rows), gap_index[[id]], gm,
          s_level, s_dev, s_gaps, s_size, cached$bw)
        val[rows] <- to_raw(draw$x, marg[[id]])
        hrs[rows] <- draw$hours
        modeled[rows] <- TRUE
        n_series <- n_series + 1L
        n_primary <- n_primary + as.integer(s_pid[first] == primary)
        n_stitched <- n_stitched + as.integer(draw$stitched)
      }
    }
  }
  syn$valuenum <- val
  syn$hours_since_series_start <- hrs
  modeled_rows <- which(modeled)
  syn$flag <- recompute_flags(syn, a_ev$flag, modeled_rows)
  write_csv(syn, file.path(OUTPUT_DIR, "synthetic_D_labevents.csv"))
  if (!file.copy(A_PAT, file.path(OUTPUT_DIR, "synthetic_D_patients.csv"), overwrite = TRUE)) stop("Patient copy failed")
  write_csv(bind_rows(node_sizes), file.path(OUTPUT_DIR, "validation_D_donor_nodes.csv"))
  message("synthetic_D_labevents.csv"); message("synthetic_D_patients.csv"); message("validation_D_donor_nodes.csv")
  message("Validating noncopying")
  real_rows <- ev %>% filter(itemid %in% items$itemid[eligible]) %>%
    transmute(pid = as.character(public_patient_id), itemid, ord = t, value = valuenum)
  synthetic_rows <- tibble::tibble(pid = as.character(syn$synthetic_patient_id), itemid = keys,
    ord = syn$synthetic_lab_index, value = syn$valuenum) %>% filter(itemid %in% items$itemid[eligible])
  patients <- unique(as.character(ev$public_patient_id))
  traj <- privacy_metrics(trajectories(real_rows, items), trajectories(synthetic_rows, items), patients, SEED)
  diffs <- privacy_metrics(diff_trajectories(real_rows, items), diff_trajectories(synthetic_rows, items), patients, SEED)
  write_csv(tibble::tibble(metric = c("traj_exact_match_share_syn", "traj_exact_match_share_holdout",
    "traj_nn_median_syn", "traj_nn_median_holdout", "n_series_compared", "diff_exact_match_share_syn",
    "diff_exact_match_share_holdout", "diff_nn_median_syn", "diff_nn_median_holdout", "n_diff_series_compared"),
    value = unname(c(traj, diffs))), file.path(OUTPUT_DIR, "validation_D_privacy_noncopying.csv"))
  denom <- sum(keys %in% unique(ev$itemid) & !is.na(pidx))
  write_csv(tibble::tibble(metric = c("n_labs_eligible", "n_categories", "share_numeric_rows_modelled",
    "share_series_primary_donor", "share_series_stitched", "share_blocks_global_pool"),
    value = c(length(eligible), n_distinct(items$category[eligible]),
      if (denom) length(modeled_rows) / denom else NA_real_,
      if (n_series) n_primary / n_series else NA_real_, if (n_series) n_stitched / n_series else NA_real_,
      if (n_blocks) n_global / n_blocks else NA_real_)), file.path(OUTPUT_DIR, "validation_D_summary.csv"))
  message("validation_D_privacy_noncopying.csv"); message("validation_D_summary.csv")
  message("Arm D complete: yes")
}

# Suppress library warnings that can include restricted rows, values or estimates.
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { message("Arm D complete: no"); quit(save = "no", status = 1L) })
