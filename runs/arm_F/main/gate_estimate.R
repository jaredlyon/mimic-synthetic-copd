# Rscript gate_estimate.R <U> <REP> <ARM>...; read-only, bucketed gate estimates.
bk <- function(x, cuts, labs) if (length(x) != 1 || !is.finite(x)) "NA" else labs[findInterval(x, cuts) + 1L]
E5 <- function(x) bk(x, c(.02, .05, .1, .15, .2, .3), c("<0.02", "0.02-0.05", "0.05-0.1", "0.1-0.15", "0.15-0.2", "0.2-0.3", ">0.3"))
SB <- function(x) bk(x, c(1, 2, 4, 8), c("<1", "1-2", "2-4", "4-8", ">8"))
RB <- function(x) bk(x, c(1.1, 1.25, 1.5, 2, 3), c("<1.1", "1.1-1.25", "1.25-1.5", "1.5-2", "2-3", ">3"))

# Forked errors must never become printable data-quoting condition strings.
parallel_values <- function(x, fun) {
  result <- parallel::mclapply(x, fun, mc.cores = 3)
  if (any(vapply(result, function(v) is.null(v) || inherits(v, "try-error"), logical(1)))) stop("Worker failed")
  result
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 3L || any(!nzchar(args)) || !grepl("^[1-9][0-9]*$", args[2L]) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9]*$", args[-c(1L, 2L)]))) stop("Invalid arguments")
  U <- sub("/+$", "", args[1L]); REP <- args[2L]; arms <- args[-c(1L, 2L)]
  suppressPackageStartupMessages({library(data.table); library(dplyr); library(readr); library(tidyr)})
  S <- "/srv/project/R Scripts"
  source(file.path(S, "arm_C_shared.R"))
  for (e in parse(file.path(S, "utility_measures.R")))
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && !identical(e[[2L]], as.name("self_dir"))) eval(e, globalenv())
  stopifnot(identical(E5(.02), "0.02-0.05"), identical(SB(2), "2-4"),
    identical(RB(1.5), "1.5-2"), identical(SB(NA_real_), "NA"))

  source_files <- c(file.path(U, "source", c("source.rds", "serial_acf.csv")),
    file.path(dirname(U), "fits/privacy_ref.rds"), "/srv/project/runs/utility/summary/serial_acf_summary.csv")
  if (any(!file.exists(source_files))) stop("Missing source file")
  src <- readRDS(source_files[1L]); ref <- readRDS(source_files[3L])
  src_acf <- fread(source_files[2L], colClasses = list(character = "itemid"), showProgress = FALSE)[
    n_patients >= 11 & is.finite(acf), .(itemid, bin, acf_src = acf, weight = n_pairs)]
  sa <- fread(source_files[4L], showProgress = FALSE)[arm %in% c("C0", "D")]
  thr <- if (all(c("C0", "D") %in% sa$arm) && all(is.finite(sa$acf_abs_error_median))) min(sa$acf_abs_error_median) else NA_real_
  feat <- function(d) as.data.table(d)[order(pid, itemid, hours),
    .(m = mean(z), s = if (.N < 2) 0 else sd(z), mad = if (.N < 2) 0 else mean(abs(diff(z)))), by = .(pid, itemid)]
  real_features <- feat(src$labs)
  features <- c("m", "s", "mad")
  real_mean <- real_features[, lapply(.SD, mean), by = itemid, .SDcols = features]
  real_sd <- real_features[, lapply(.SD, sd), by = itemid, .SDcols = features]
  lines <- character(); complete <- TRUE
  for (ARM in arms) {
    file <- file.path(U, "gen", REP, ARM, paste0("synthetic_", ARM, "_labevents.csv"))
    if (!file.exists(file)) {
      lines <- c(lines, paste0(ARM, ": missing ", basename(file)))
      complete <- FALSE
      next
    }
    raw <- read_csv(file, show_col_types = FALSE, progress = FALSE,
      col_select = c(synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index, itemid, valuenum, flag,
        all_of(LAB_COVS), any_of("hours_since_series_start")))
    if (!"hours_since_series_start" %in% names(raw)) raw$hours_since_series_start <- NA_real_
    all <- raw %>% transmute(pid = synthetic_patient_id, synthetic_lab_index, synthetic_labevent_id, itemid = clean_chr(itemid),
      valuenum = suppressWarnings(as.numeric(valuenum)), flag, copd_public = yes_no(copd_public), age_group_k5 = clean_chr(age_group_k5),
      gender_public = clean_chr(gender_public), hours_since_series_start = suppressWarnings(as.numeric(hours_since_series_start))) %>%
      filter(is.finite(valuenum))
    sl <- all %>% filter(itemid %in% src$items$itemid)
    L <- prep_labs(sl, src$items, c("synthetic_lab_index", "synthetic_labevent_id"), src$gaps)
    cov <- sl %>% select(pid, all_of(LAB_COVS)) %>% distinct(pid, .keep_all = TRUE)
    err <- merge(as.data.table(serial_acf(L, L %>% group_by(itemid) %>% summarise(var_z = var(z), .groups = "drop"))),
      src_acf, by = c("itemid", "bin"))[is.finite(acf), weighted.mean(abs(acf - acf_src), weight)]
    below <- if (!is.finite(err) || !is.finite(thr)) "NA" else if (err < thr) "yes" else "no"

    pids <- unique(L$pid); N_PERM <<- 10L
    tp <- vapply(parallel_values(1:9, function(k) {
      set.seed(100 + k); keep <- sample(pids, min(1600, length(pids)))
      t <- traj_pmse(src$labs, L[L$pid %in% keep, ], src$patients, cov[cov$pid %in% keep, ])
      (t$pmse - t$null_mean) / t$null_sd
    }), identity, numeric(1))
    lab <- vapply(parallel_values(21:26, function(s) {
      N_PERM <<- 5L; set.seed(s)
      lp <- pmse_models(lab_stack(src$labs, L, src$levels), LAB_LOGIT, LAB_CART, "lab")
      xp <- lab_xperm(src$labs, L, src$levels, lp$pmse); k <- xp$model == "cart_xperm"
      c((xp$pmse[k] - xp$null_mean[k]) / xp$null_sd[k], xp$pmse[k] / xp$null_mean[k],
        (xp$pmse[!k] - xp$null_mean[!k]) / xp$null_sd[!k], xp$pmse[!k] / xp$null_mean[!k])
    }), identity, numeric(4))

    syn_mean <- feat(L)[, lapply(.SD, mean), by = itemid, .SDcols = features]
    common <- intersect(real_mean$itemid, syn_mean$itemid); K <- length(common)
    a <- real_mean[match(common, itemid), ..features]
    b <- syn_mean[match(common, itemid), ..features]
    s <- real_sd[match(common, itemid), ..features]
    delta <- abs(as.matrix(b) - as.matrix(a)); gap <- delta / as.matrix(s)
    # Equal constant features have no discrepancy; unequal constants remain infinite.
    gap[is.nan(gap) & delta == 0] <- 0
    off05 <- colSums(gap > .05, na.rm = TRUE); off10 <- colSums(gap > .1, na.rm = TRUE)

    sr <- all %>% filter(itemid %in% ref$items$itemid) %>%
      transmute(pid, itemid, ord = as.integer(synthetic_lab_index), value = valuenum)
    st <- trajectories(sr, ref$items); sd4 <- diff_trajectories(sr, ref$items)
    r <- do.call(rbind, parallel_values(30000L + 1:24, function(s) {
      a <- privacy_metrics(ref$real_traj, st, ref$patients, s)
      b <- privacy_metrics(ref$real_diff, sd4, ref$patients, s)
      c(a[["exact_syn"]] > a[["exact_holdout"]], a[["nn_syn"]] < .9 * a[["nn_holdout"]],
        b[["exact_syn"]] > b[["exact_holdout"]], b[["nn_syn"]] < .9 * b[["nn_holdout"]])
    }))
    fails <- colSums(r)
    lines <- c(lines,
      sprintf("== %s (replicate %s)", ARM, REP),
      sprintf("acf error %s | below min(C0,D) of the shared 50-replicate run: %s", E5(err), below),
      sprintf("trajectory pMSE std | median %s | below 2 in %d/9", SB(median(tp)), sum(tp < 2)),
      sprintf("lab cart_xperm | median std %s | median ratio %s | std<2 in %d/6 | ratio<1.5 in %d/6",
        SB(median(lab[1L, ])), RB(median(lab[2L, ])), sum(lab[1L, ] < 2), sum(lab[2L, ] < 1.5)),
      sprintf("lab logistic_xperm | median std %s | median ratio %s", SB(median(lab[3L, ])), RB(median(lab[4L, ]))),
      sprintf("raw series means off by >0.05 / >0.1 real SD | level %d/%d | SD %d/%d | abs-diff %d/%d | of %d labs",
        off05[1L], off10[1L], off05[2L], off10[2L], off05[3L], off10[3L], K),
      sprintf("privacy fails over 24 real splits | traj exact %d | traj nn %d | diff exact %d | diff nn %d",
        fails[1L], fails[2L], fails[3L], fails[4L]))
  }
  c(lines, paste0("Gate estimate complete: ", if (complete) "yes" else "no"))
}

# Buffer all lines until success, so errors emit only the fixed, data-safe failure line.
status <- tryCatch(withCallingHandlers({
  lines <- main()
  cat(paste(lines, collapse = "\n"), "\n", sep = "")
  0L
}, warning = function(w) invokeRestart("muffleWarning"), message = function(m) invokeRestart("muffleMessage")),
  error = function(e) { cat("Gate estimate complete: no\n"); 1L })
quit(save = "no", status = status)
