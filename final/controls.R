# Real-vs-real controls: what two random halves of the REAL patients show, as the yardstick for bars that have no
# accepted threshold. An independent real sample is the ideal synthetic generator, so a bar it fails at chance rates
# cannot be required of synthetic data.
#   privacy_control.csv  failing splits of each non-copying gate when one real half plays "synthetic" (stage 1's code)
#   acf_control.csv      ACF error of half B against half A, computed as score.R's summary computes it
#   shape_control.csv    the nine shape features of half B against half A
# Usage: Rscript controls.R <prepared_dir> <U> [<n_splits>=50]   (score.R source must have run for <U>)
# Console: stage names, file names and counts of failing splits only.
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
source(file.path(self_dir, "stage1.R"))   # privacy helpers and the generator's cleaning (functions only)
source(file.path(self_dir, "score.R"))    # scoring analyses (functions only)

# Port of the project's priv_split.R: one real half scored with stage 1's non-copying code against the other half.
privacy_control <- function(prepared, n_splits) {
  pt <- read_csv(file.path(prepared, "patients.csv"), col_types = cols(.default = col_character())) %>%
    transmute(patient_id, gender, age_band, race_group, insurance_group, copd, deceased, n_encounters, n_labs) %>%
    distinct(patient_id, .keep_all = TRUE)
  for (v in CATEGORICAL) pt[[v]] <- if (v %in% c("copd", "deceased")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
  for (v in COUNTS) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
  ev <- read_csv(file.path(prepared, "events.csv"), col_types = cols(.default = col_character()),
    col_select = c(patient_id, event_id, itemid, charttime, valuenum)) %>%
    mutate(valuenum = as.numeric(valuenum), t = as.numeric(as.POSIXct(charttime, tz = "UTC")) / 3600) %>%
    filter(is.finite(valuenum), is.finite(t), patient_id %in% pt$patient_id)
  items <- ev %>% group_by(itemid) %>% summarise(n_patients = n_distinct(patient_id), sd = sd(valuenum), .groups = "drop") %>%
    filter(n_patients >= 11, is.finite(sd), sd > 0)
  m <- lapply(items$itemid, function(id) lab_marginal(ev$valuenum[ev$itemid == id]))
  for (nm in c("transform", "lambda", "tmu", "tsd")) items[[nm]] <- vapply(m, function(x) x[[nm]], m[[1]][[nm]])
  ev <- ev %>% filter(itemid %in% items$itemid)
  panel_labs <- items %>% arrange(desc(n_patients), itemid) %>% slice_head(n = 20L)
  one <- function(s) {
    set.seed(5000 + s)
    s2 <- sample(pt$patient_id, floor(nrow(pt) / 2))
    p1 <- pt[!pt$patient_id %in% s2, ]; p2 <- pt[pt$patient_id %in% s2, ]
    rr <- ev %>% filter(patient_id %in% p1$patient_id) %>% transmute(pid = patient_id, itemid, ord = t, value = valuenum)
    sr <- ev %>% filter(patient_id %in% p2$patient_id) %>% transmute(pid = patient_id, itemid, ord = t, value = valuenum)
    pats <- unique(rr$pid)
    traj <- privacy_metrics(trajectories(rr, items), trajectories(sr, items), pats, s)
    diffs <- privacy_metrics(diff_trajectories(rr, items), diff_trajectories(sr, items), pats, s)
    set.seed(s)
    h1 <- sample.int(nrow(p1), floor(nrow(p1) / 2)); h2 <- setdiff(seq_len(nrow(p1)), h1)
    n_c <- min(2000L, nrow(p2), length(h1)); q <- sample.int(nrow(p2), n_c); h1 <- h1[sample.int(length(h1), n_c)]
    scale <- vapply(p1[COUNTS], function(x) sd(log1p(x)), numeric(1))
    ps <- profile_privacy_compare(p2[q, PROFILE], p1[h2, ], scale); ph <- profile_privacy_compare(p1[h1, ], p1[h2, ], scale)
    rp <- panel_counts(rr$pid, rr$itemid, p1$patient_id, panel_labs$itemid)
    sp <- panel_counts(sr$pid, sr$itemid, p2$patient_id, panel_labs$itemid)
    pp <- panel_privacy_compare(sp[q, , drop = FALSE], rp[h2, , drop = FALSE]); pph <- panel_privacy_compare(rp[h1, , drop = FALSE], rp[h2, , drop = FALSE])
    data.frame(split = s, gate = rep(c("traj", "diff", "profile", "panel"), each = 2), part = rep(c("exact", "nn"), 4),
      pass = c(traj[["exact_syn"]] <= traj[["exact_holdout"]], traj[["nn_syn"]] >= .9 * traj[["nn_holdout"]],
               diffs[["exact_syn"]] <= diffs[["exact_holdout"]], diffs[["nn_syn"]] >= .9 * diffs[["nn_holdout"]],
               ps[["exact"]] <= ph[["exact"]], ps[["nn"]] >= .9 * ph[["nn"]], pp[["exact"]] <= pph[["exact"]], pp[["nn"]] >= .9 * pph[["nn"]]))
  }
  res <- bind_rows(parallel::mclapply(seq_len(n_splits), one, mc.cores = min(n_splits, 8)))
  res %>% group_by(gate, part) %>% summarise(n_splits = n(), n_fail = sum(!pass), .groups = "drop") %>%
    select(gate, part, n_splits, n_fail)
}

# Half B scored against half A exactly as a synthetic arm is scored against the source.
half_control <- function(src, s) {
  set.seed(7000 + s)
  ids <- src$patients$pid
  a <- sample(ids, floor(length(ids) / 2)); b <- setdiff(ids, a)
  la <- src$labs[src$labs$pid %in% a, ]; lb <- src$labs[src$labs$pid %in% b, ]
  pa <- src$patients[src$patients$pid %in% a, ]; pb <- src$patients[src$patients$pid %in% b, ]
  var_of <- function(l) l %>% group_by(itemid) %>% summarise(var_z = var(z), .groups = "drop")
  acf_a <- serial_acf(la, var_of(la)) %>% filter(n_patients >= MIN_PATIENTS, is.finite(acf)) %>%
    select(itemid, bin, acf_src = acf, weight = n_pairs)
  acf_b <- serial_acf(lb, var_of(lb))
  e <- acf_b %>% inner_join(acf_a, by = c("itemid", "bin")) %>% filter(is.finite(acf))
  shape <- shape_distance(shape_parts(la, pa), shape_parts(lb, pb), fit_labs(la, src$items, src$levels)$varcomp,
                          fit_labs(lb, src$items, src$levels)$varcomp, src$items$itemid)
  list(acf = tibble(split = s, error = if (nrow(e)) weighted.mean(abs(e$acf - e$acf_src), e$weight) else NA_real_),
       shape = shape %>% mutate(split = s, .before = 1))
}

controls_main <- function(args) {
  if (!length(args) %in% c(2L, 3L) || !all(nzchar(args))) stop("Usage: controls.R <prepared_dir> <U> [<n_splits>]")
  n_splits <- if (length(args) == 3L) as.integer(args[3L]) else 50L
  if (is.na(n_splits) || n_splits < 2L) stop("Invalid split count")
  C <- file.path(args[2L], "controls"); dir.create(C, recursive = TRUE, showWarnings = FALSE)
  message("Privacy control")
  control <- privacy_control(args[1L], n_splits)
  write_csv(control, file.path(C, "privacy_control.csv"))
  for (i in seq_len(nrow(control))) message(sprintf("real-vs-real %-8s %-5s failing splits: %d of %d",
    control$gate[i], control$part[i], control$n_fail[i], control$n_splits[i]))
  message("ACF and shape controls")
  src <- readRDS(file.path(args[2L], "source", "source.rds"))
  halves <- parallel::mclapply(seq_len(n_splits), function(s) half_control(src, s), mc.cores = min(n_splits, 8))
  if (any(vapply(halves, inherits, logical(1), "try-error"))) stop("Control split failed")
  write_csv(bind_rows(lapply(halves, `[[`, "acf")), file.path(C, "acf_control.csv"))
  write_csv(bind_rows(lapply(halves, `[[`, "shape")), file.path(C, "shape_control.csv"))
  message("privacy_control.csv"); message("acf_control.csv"); message("shape_control.csv")
  message("controls complete: yes")
}

if (sys.nframe() == 0L) {
  tryCatch(withCallingHandlers(controls_main(commandArgs(trailingOnly = TRUE)), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { message("controls complete: no"); quit(save = "no", status = 1L) })
}
