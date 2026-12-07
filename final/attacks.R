# Privacy with a true holdout: each fold builds the whole generator on 80% of the patients (members) and keeps 20%
# (non-members) away from it; an attacker who sees the synthetic file tries to tell the two apart.
#   membership   distance from a real patient to the nearest synthetic patient, six views (profile, panel, schedule,
#                presence, counts, trajectory); AUC of members vs non-members (0.50 = cannot tell). Schedule-family bars:
#                mean AUC <= 0.55 and members caught at 1% false alarms <= 5%, set 2026-11-27 before any result.
#                Profile and trajectory keep mean AUC <= 0.60 (project rules, no published threshold). Info: bootstrap
#                interval, 5% false alarms and AUC among patients in gender x age band x COPD combinations of fewer than 5.
#   attribute    the nearest synthetic patient on gender, age band, race, insurance and counts guesses COPD and death;
#                bar: accuracy on members at most 5 points above non-members. Info: normalised excess risk
#                (Anonymeter-style), positive-class recall gap, and whether it beats the majority guess.
#   tstr         train on synthetic, test on real: a random forest on per-patient lab summaries predicts COPD and death
#                for the non-members; bar: AUROC within 0.05 of the same forest trained on the real members.
#   calibrated   reference-calibrated profile, schedule and trajectory membership; same plain-view AUC cutoffs.
#   singling out multivariate predicates drawn until 2000 singling predicates are found (max 500,000 attempts);
#                normalised excess risk <= 0.09.
#   linkability  nearest-10 synthetic matches on separate demographic and lab-count sets; excess risk <= 0.09.
#                These cutoffs are project rules; upper-95%-bound lines and naive-baseline comparisons are information.
# Usage: Rscript attacks.R <privacy_root> <arm>   (folds <privacy_root>/<k>/{prepared,holdout,gen/<arm>}, k = 1..5)
# Writes attacks_<arm>.txt (printed), attacks_<arm>.csv (values, never printed), and attacks_<arm>_lines.csv in summary/.
# PRIVACY_SEED_BASE (default 9000): +500 bootstrap, +600+k subsampling, +700+k forests, +800+k new attacks.
# The new stream starts after TSTR: reference split, calibrated membership, singling-out, then linkability.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
options(warn = -1)
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
source(file.path(self_dir, "common.R"))
PRIVACY_SEED_BASE <- Sys.getenv("PRIVACY_SEED_BASE", "9000")
if (!grepl("^[1-9][0-9]*$", PRIVACY_SEED_BASE) || is.na(suppressWarnings(as.integer(PRIVACY_SEED_BASE))))
  stop("Invalid PRIVACY_SEED_BASE")
PRIVACY_SEED_BASE <- as.integer(PRIVACY_SEED_BASE)
FOLDS <- 1:5
CATEGORICAL <- c("gender", "age_band", "race_group", "insurance_group", "copd", "deceased")
KNOWN <- c("gender", "age_band", "race_group", "insurance_group")
COUNTS <- c("n_encounters", "n_labs")
MIN_PATIENTS <- 11
N_BOOT <- 500
EPS <- 1e-6; N_PRED <- 2000L; MIN_PRED <- 100L; MAX_TRIES <- 500000L; K_LINK <- 10L; RISK_CUT <- .09

yn <- function(x) if (isTRUE(x)) "yes" else "no"

clean_patients <- function(pt, id) {
  pt <- pt %>% transmute(pid = .data[[id]], across(all_of(CATEGORICAL)), across(all_of(COUNTS)))
  for (v in CATEGORICAL) pt[[v]] <- if (v %in% c("copd", "deceased")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
  for (v in COUNTS) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
  pt
}

read_real <- function(dir) {
  pt <- clean_patients(read_csv(file.path(dir, "patients.csv"), col_types = cols(.default = col_character()), progress = FALSE), "patient_id")
  ev <- data.table::fread(file.path(dir, "events.csv"), select = c("patient_id", "itemid", "charttime", "valuenum"),
                          colClasses = "character", na.strings = c("", "NA"), showProgress = FALSE)
  ev <- tibble(pid = ev$patient_id, itemid = ev$itemid, value = suppressWarnings(as.numeric(ev$valuenum)),
               t = as.numeric(as.POSIXct(ev$charttime, tz = "UTC")) / 3600) %>%
    filter(is.finite(value), is.finite(t), pid %in% pt$pid) %>% mutate(ord = t)
  list(pt = pt, ev = ev)
}

read_syn <- function(dir) {
  pt <- clean_patients(read_csv(file.path(dir, "synthetic_patients.csv"), col_types = cols(.default = col_character()), progress = FALSE),
                       "synthetic_patient_id")
  ev <- data.table::fread(file.path(dir, "synthetic_labevents.csv"),
                          select = c("synthetic_patient_id", "itemid", "synthetic_lab_index", "valuenum", "hours_since_series_start"),
                          colClasses = "character", na.strings = c("", "NA"), showProgress = FALSE)
  ev <- tibble(pid = ev$synthetic_patient_id, itemid = ev$itemid, value = suppressWarnings(as.numeric(ev$valuenum)),
               t = suppressWarnings(as.numeric(ev$hours_since_series_start)), ord = as.numeric(ev$synthetic_lab_index)) %>%
    filter(is.finite(value))
  list(pt = pt, ev = ev)
}

count_matrix <- function(ev, pids, labs) {
  m <- matrix(0, length(pids), length(labs))
  p <- match(ev$pid, pids); k <- match(ev$itemid, labs); keep <- !is.na(p) & !is.na(k)
  m[] <- tabulate(p[keep] + (k[keep] - 1L) * length(pids), nbins = length(m))
  m
}

longest_span <- function(ev, pids) {
  s <- ev %>% filter(is.finite(t)) %>% group_by(pid, itemid) %>% summarise(span = max(t) - min(t), .groups = "drop") %>%
    group_by(pid) %>% summarise(span = max(span), .groups = "drop")
  out <- s$span[match(pids, s$pid)]; out[is.na(out)] <- 0
  out
}

# Minimum L1 distance from every row of Q to the rows of R.
nn_l1 <- function(Q, R) {
  tR <- t(R)
  vapply(seq_len(nrow(Q)), function(i) min(colSums(abs(tR - Q[i, ]))), numeric(1))
}

# Presence compares the union; count distance only compares shared labs, not absent ones.
nn_lab_views <- function(Q, R) {
  LQ <- log1p(Q); LR <- log1p(R); PR <- R > 0
  d <- vapply(seq_len(nrow(Q)), function(i) {
    present <- Q[i, ] > 0
    shared <- sweep(PR, 2, present, `&`); nshared <- rowSums(shared)
    union <- rowSums(sweep(PR, 2, present, `|`))
    presence <- min(ifelse(union > 0, 1 - nshared / pmax(union, 1), 0))
    counts <- rowSums(abs(sweep(LR, 2, LQ[i, ], `-`)) * shared) / pmax(nshared, 1)
    counts[nshared == 0] <- Inf
    c(presence = presence, counts = if (any(present)) min(counts) else NA_real_)
  }, numeric(2))
  list(presence = d[1L, ], counts = d[2L, ])
}

# Empty unions match, absent real labs are unscored, and disjoint panels share no count distance.
local({
  d <- nn_lab_views(rbind(c(0, 0), c(1, 0), c(1, 3)), rbind(c(0, 0), c(0, 2)))
  stopifnot(isTRUE(all.equal(d$presence, c(0, 1, .5))),
            is.na(d$counts[1L]), is.infinite(d$counts[2L]),
            isTRUE(all.equal(d$counts[3L], log(4) - log(3))))
})

profile_parts <- function(pt, scale, cats) list(num = sweep(log1p(as.matrix(pt[COUNTS])), 2, scale, `/`), cats = pt[cats])

# Nearest synthetic patients on categorical mismatches plus scaled log counts (stage 1's profile distance).
profile_nearest <- function(q, r, f) {
  lapply(seq_len(nrow(q$num)), function(i) {
    d <- abs(r$num[, 1] - q$num[i, 1]) + abs(r$num[, 2] - q$num[i, 2])
    for (v in names(r$cats)) d <- d + (r$cats[[v]] != q$cats[[v]][i])
    f(d)
  })
}

# Mean distance over the patient's panel labs from each first-three-values trajectory to its nearest synthetic one.
trajectory_distance <- function(real_traj, syn_traj, labs, pids) {
  per <- bind_rows(lapply(labs, function(l) {
    q <- real_traj[real_traj$itemid == l, ]; r <- syn_traj[syn_traj$itemid == l, ]
    if (!nrow(q) || !nrow(r)) return(NULL)
    Q <- do.call(rbind, q$z); R <- do.call(rbind, r$z)
    d2 <- outer(rowSums(Q^2), rowSums(R^2), `+`) - 2 * Q %*% t(R)
    tibble(pid = q$pid, d = sqrt(pmax(apply(d2, 1L, min), 0)))
  }))
  if (!nrow(per)) return(rep(NA_real_, length(pids)))
  m <- per %>% group_by(pid) %>% summarise(d = mean(d), .groups = "drop")
  m$d[match(pids, m$pid)]
}

auc <- function(member, non) {
  member <- member[is.finite(member)]; non <- non[is.finite(non)]
  if (!length(member) || !length(non)) return(NA_real_)
  r <- rank(c(member, non))
  (sum(r[seq_along(member)]) - length(member) * (length(member) + 1) / 2) / (length(member) * length(non))
}

tpr_at <- function(member, non, fpr) {
  member <- member[is.finite(member)]; non <- non[is.finite(non)]
  if (!length(member) || !length(non)) return(NA_real_)
  mean(member > unname(quantile(non, 1 - fpr, type = 1)))
}

# Per-patient summaries of the scored labs: presence, log count, mean z, SD z, mean absolute successive change.
tstr_features <- function(ev, pt, labs, mu, sd) {
  d <- ev %>% filter(itemid %in% labs) %>% mutate(z = (value - mu[itemid]) / sd[itemid]) %>% arrange(pid, itemid, ord) %>%
    group_by(pid, itemid) %>%
    summarise(has = 1, ln_n = log1p(n()), mean_z = mean(z), sd_z = if (n() >= 2L) sd(z) else 0,
              mad = if (n() >= 2L) mean(abs(diff(z))) else 0, .groups = "drop") %>%
    tidyr::pivot_wider(id_cols = pid, names_from = itemid, values_from = c(has, ln_n, mean_z, sd_z, mad), names_glue = "{.value}_{itemid}")
  needed <- as.vector(outer(c("has", "ln_n", "mean_z", "sd_z", "mad"), labs, paste, sep = "_"))
  for (v in setdiff(needed, names(d))) d[[v]] <- 0
  x <- pt %>% select(pid, gender, age_band) %>% left_join(d, by = "pid")
  x[needed] <- lapply(x[needed], function(v) { v <- as.numeric(v); v[!is.finite(v)] <- 0; v })
  x
}

calibrated_score <- function(d_syn, d_ref) log((d_ref + EPS) / (d_syn + EPS))

# Reuse the same member subsamples for the learned predicates and the independent-value baseline.
singling_rates <- function(syn, train, control) {
  missing <- c(rate_train = NA_real_, rate_control = NA_real_, rate_naive = NA_real_)
  if (!nrow(syn) || !nrow(control) || nrow(train) < nrow(control) ||
      ncol(syn) < 3L || anyNA(syn) || anyNA(train) || anyNA(control)) return(missing)
  attrs <- names(syn)
  numeric <- attrs[vapply(syn, is.numeric, logical(1))]
  medians <- vapply(syn[numeric], median, numeric(1))
  subs <- replicate(5L, sample.int(nrow(train), nrow(control)), simplify = FALSE)
  draw <- function(naive = FALSE) {
    row <- sample.int(nrow(syn), 1L); cols <- sample(attrs, 3L)
    vals <- lapply(cols, function(v) syn[[v]][if (naive) sample.int(nrow(syn), 1L) else row])
    above <- vapply(seq_along(cols), function(j) cols[j] %in% numeric && vals[[j]] >= medians[[cols[j]]], logical(1))
    list(cols = cols, vals = vals, above = above)
  }
  matches <- function(data, p) {
    hit <- rep(TRUE, nrow(data))
    for (j in seq_along(p$cols)) {
      v <- p$cols[j]; value <- p$vals[[j]]
      hit <- hit & if (!(v %in% numeric)) data[[v]] == value else if (p$above[j]) data[[v]] >= value else data[[v]] <= value
    }
    hit
  }
  success <- function(p) {
    hit <- matches(train, p)
    c(train = mean(vapply(subs, function(ix) sum(hit[ix]) == 1L, logical(1))),
      control = as.numeric(sum(matches(control, p)) == 1L))
  }
  # Start with the smallest categorical group, not a full-table scan for every candidate.
  categories <- lapply(syn[setdiff(attrs, numeric)], unique)
  groups <- lapply(names(categories), function(v) split(seq_len(nrow(syn)), match(syn[[v]], categories[[v]])))
  names(groups) <- names(categories)
  singles <- function(p) {
    categorical <- which(!p$cols %in% numeric)
    if (length(categorical)) {
      candidates <- lapply(categorical, function(j) groups[[p$cols[j]]][[as.character(match(p$vals[[j]], categories[[p$cols[j]]]))]])
      first <- which.min(lengths(candidates))
      ix <- candidates[[first]]; remaining <- setdiff(seq_along(p$cols), categorical[first])
    } else {
      ix <- seq_len(nrow(syn)); remaining <- seq_along(p$cols)
    }
    for (j in remaining) {
      # All attributes match the sampled donor, so a singleton cannot be removed by later clauses.
      if (length(ix) == 1L) return(TRUE)
      v <- p$cols[j]; value <- p$vals[[j]]
      keep <- if (!(v %in% numeric)) syn[[v]][ix] == value else if (p$above[j]) syn[[v]][ix] >= value else syn[[v]][ix] <= value
      ix <- ix[keep]
    }
    length(ix) == 1L
  }
  predicates <- list(); tries <- 0L
  while (length(predicates) < N_PRED && tries < MAX_TRIES) {
    size <- min(5000L, MAX_TRIES - tries)
    batch <- lapply(seq_len(size), function(i) draw())
    kept <- batch[vapply(batch, singles, logical(1))]
    take <- min(length(kept), N_PRED - length(predicates))
    if (take > 0L) predicates <- c(predicates, kept[seq_len(take)])
    tries <- tries + size
  }
  if (length(predicates) < MIN_PRED) return(missing)
  rates <- rowMeans(vapply(predicates, success, numeric(2)))
  naive <- vapply(seq_len(N_PRED), function(i) success(draw(TRUE))[1L], numeric(1))
  c(rate_train = unname(rates[1L]), rate_control = unname(rates[2L]), rate_naive = mean(naive))
}

# Each real row is compared with the full synthetic table; random tie-breaking uses only the new attack stream.
linkability_rates <- function(train, control, syn, train_counts, control_counts, syn_counts, scale) {
  missing <- c(rate_train = NA_real_, rate_control = NA_real_, rate_naive = NA_real_)
  if (nrow(syn) < K_LINK || !nrow(train) || !nrow(control) ||
      anyNA(train[c(KNOWN, COUNTS)]) || anyNA(control[c(KNOWN, COUNTS)]) || anyNA(syn[c(KNOWN, COUNTS)]) ||
      anyNA(train_counts) || anyNA(control_counts) || anyNA(syn_counts)) return(missing)
  real <- bind_rows(train, control)
  a <- log1p(real$n_encounters) / scale[["n_encounters"]]
  sa <- log1p(syn$n_encounters) / scale[["n_encounters"]]
  b <- cbind(log1p(rbind(train_counts, control_counts)), log1p(real$n_labs) / scale[["n_labs"]])
  sb <- t(cbind(log1p(syn_counts), log1p(syn$n_labs) / scale[["n_labs"]]))
  nearest <- function(d) order(d, runif(length(d)))[seq_len(K_LINK)]
  linked <- vapply(seq_len(nrow(real)), function(i) {
    da <- abs(sa - a[i])
    for (v in KNOWN) da <- da + (syn[[v]] != real[[v]][i])
    db <- colSums(abs(sb - b[i, ]))
    any(nearest(da) %in% nearest(db))
  }, logical(1))
  c(rate_train = mean(linked[seq_len(nrow(train))]),
    rate_control = mean(linked[nrow(train) + seq_len(nrow(control))]),
    rate_naive = 1 - exp(lchoose(nrow(syn) - K_LINK, K_LINK) - lchoose(nrow(syn), K_LINK)))
}

# Preserve the caller's RNG state while checking leakage on deliberately disjoint toy tables.
local({
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(1L)
  toy <- as.data.frame(setNames(rep(list(paste0("member", seq_len(150L))), length(CATEGORICAL)), CATEGORICAL))
  other <- as.data.frame(setNames(rep(list(paste0("control", seq_len(150L))), length(CATEGORICAL)), CATEGORICAL))
  rates <- singling_rates(toy, toy, other)
  stopifnot(rates[["rate_train"]] == 1, rates[["rate_control"]] == 0)
  # Only the unique donor (one row in fifty) can produce a singling predicate.
  sparse <- toy[rep(1L, 50L), ]
  sparse[50L, ] <- toy[2L, ]
  sparse_rates <- singling_rates(sparse, sparse, other[seq_len(50L), ])
  stopifnot(all(is.finite(sparse_rates)), sparse_rates[["rate_train"]] == 1, sparse_rates[["rate_control"]] == 0)
  toy$n_encounters <- toy$n_labs <- seq_len(nrow(toy))
  other$n_encounters <- other$n_labs <- 1000L + seq_len(nrow(other))
  q <- profile_parts(toy[1:2, ], c(1, 1), CATEGORICAL)
  s <- profile_parts(toy[1L, ], c(1, 1), CATEGORICAL)
  r <- profile_parts(toy[2L, ], c(1, 1), CATEGORICAL)
  scores <- calibrated_score(unlist(profile_nearest(q, s, min)), unlist(profile_nearest(q, r, min)))
  stopifnot(scores[1L] > scores[2L])
  counts <- matrix(seq_len(nrow(toy)), ncol = 1L)
  rates <- linkability_rates(toy, other, toy, counts, counts + 1000L, counts, c(n_encounters = 1, n_labs = 1))
  stopifnot(rates[["rate_train"]] == 1)
  if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed, envir = .GlobalEnv)
})

fold_attack <- function(root, k, arm) {
  F <- file.path(root, k)
  mem <- read_real(file.path(F, "prepared")); hold <- read_real(file.path(F, "holdout")); syn <- read_syn(file.path(F, "gen", arm))
  real_pt <- bind_rows(mem$pt %>% mutate(member = TRUE), hold$pt %>% mutate(member = FALSE))
  real_ev <- bind_rows(mem$ev, hold$ev)
  stats <- mem$ev %>% group_by(itemid) %>% summarise(n_rows = n(), n_patients = n_distinct(pid), mu = mean(value), sd = sd(value), .groups = "drop") %>%
    filter(n_patients >= MIN_PATIENTS, is.finite(sd), sd > 0)
  eligible <- sort(stats$itemid)
  panel <- (stats %>% arrange(desc(n_patients), itemid) %>% slice_head(n = 20L))$itemid
  scored <- (stats %>% slice_max(n_rows, n = 10L, with_ties = FALSE))$itemid
  scale <- vapply(mem$pt[COUNTS], function(x) sd(log1p(x)), numeric(1)); scale[!is.finite(scale) | scale <= 0] <- 1

  # Membership: six views; the schedule family uses every eligible lab except the top-20 panel view.
  qp <- profile_parts(real_pt, scale, CATEGORICAL); rp <- profile_parts(syn$pt, scale, CATEGORICAL)
  d_profile <- unlist(profile_nearest(qp, rp, min))
  d_panel <- nn_l1(log1p(count_matrix(real_ev, real_pt$pid, panel)), log1p(count_matrix(syn$ev, syn$pt$pid, panel)))
  sched <- function(ev, pids) cbind(log1p(count_matrix(ev, pids, eligible)), log1p(longest_span(ev, pids)))
  d_schedule <- nn_l1(sched(real_ev, real_pt$pid), sched(syn$ev, syn$pt$pid))
  lab_views <- nn_lab_views(count_matrix(real_ev, real_pt$pid, eligible), count_matrix(syn$ev, syn$pt$pid, eligible))
  marg <- lapply(panel, function(l) lab_marginal(mem$ev$value[mem$ev$itemid == l]))
  items <- tibble(itemid = panel, transform = vapply(marg, `[[`, "", "transform"), lambda = vapply(marg, `[[`, 0, "lambda"),
                  tmu = vapply(marg, `[[`, 0, "tmu"), tsd = vapply(marg, `[[`, 0, "tsd"))
  real_traj <- trajectories(real_ev %>% filter(itemid %in% panel), items)
  d_traj <- trajectory_distance(real_traj, trajectories(syn$ev %>% filter(itemid %in% panel), items), panel, real_pt$pid)
  views <- list(profile = d_profile, panel = d_panel, schedule = d_schedule,
                presence = lab_views$presence, counts = lab_views$counts, trajectory = d_traj)

  # Attribute disclosure: the nearest synthetic patients on the known fields vote.
  qa <- profile_parts(real_pt, scale, KNOWN); ra <- profile_parts(syn$pt, scale, KNOWN)
  nearest <- profile_nearest(qa, ra, function(d) which(d == min(d)))
  attribute <- lapply(c(copd = "copd", deceased = "deceased"), function(secret) {
    majority <- names(which.max(table(mem$pt[[secret]])))
    guess <- vapply(nearest, function(ix) {
      tab <- table(syn$pt[[secret]][ix]); top <- names(tab)[tab == max(tab)]
      if (length(top) == 1L) top else majority
    }, "")
    truth <- real_pt[[secret]]; m <- real_pt$member
    tibble(fold = k, secret = secret, acc_seen = mean(guess[m] == truth[m]), acc_held = mean(guess[!m] == truth[!m]),
           recall_seen = mean(guess[m & truth == "Yes"] == "Yes"), recall_held = mean(guess[!m & truth == "Yes"] == "Yes"),
           majority_held = mean(truth[!m] == majority))
  })

  # Train on synthetic, test on real non-members, against the same forest trained on real members.
  mu <- setNames(stats$mu, stats$itemid); sdv <- setNames(stats$sd, stats$itemid)
  x_mem <- tstr_features(mem$ev, mem$pt, scored, mu, sdv)
  x_hold <- tstr_features(hold$ev, hold$pt, scored, mu, sdv)
  set.seed(PRIVACY_SEED_BASE + 600 + k)
  sub <- syn$pt[sort(sample.int(nrow(syn$pt), min(nrow(syn$pt), nrow(mem$pt)))), ]
  x_syn <- tstr_features(syn$ev %>% filter(pid %in% sub$pid), sub, scored, mu, sdv)
  levels_of <- function(v) sort(unique(c(x_mem[[v]], x_hold[[v]], x_syn[[v]])))
  prep_x <- function(x) { for (v in c("gender", "age_band")) x[[v]] <- factor(x[[v]], levels = levels_of(v)); x %>% select(-pid) }
  tstr <- bind_rows(lapply(c("copd", "deceased"), function(label) {
    forest <- function(x, pt) {
      y <- factor(pt[[label]][match(x$pid, pt$pid)] == "Yes", levels = c(FALSE, TRUE))
      if (length(unique(y)) < 2L) return(NULL)
      ranger::ranger(dependent.variable.name = "y", data = cbind(prep_x(x), y = y), probability = TRUE, num.trees = 500,
                     seed = PRIVACY_SEED_BASE + 700 + k, num.threads = 4)
    }
    f_syn <- forest(x_syn, sub); f_real <- forest(x_mem, mem$pt)
    pred <- function(f) if (is.null(f)) rep(NA_real_, nrow(x_hold)) else predict(f, prep_x(x_hold))$predictions[, "TRUE"]
    tibble(fold = k, label = label, truth = hold$pt[[label]][match(x_hold$pid, hold$pt$pid)] == "Yes",
           p_syn = pred(f_syn), p_real = pred(f_real))
  }))

  # Reference patients cannot also be non-member evaluation targets.
  set.seed(PRIVACY_SEED_BASE + 800 + k)
  ref <- sample(sort(hold$pt$pid), floor(nrow(hold$pt) / 2))
  ref_pt <- hold$pt[hold$pt$pid %in% ref, ]
  ref_ev <- hold$ev[hold$ev$pid %in% ref, ]
  d_ref <- if (length(ref)) list(
    profile = unlist(profile_nearest(qp, profile_parts(ref_pt, scale, CATEGORICAL), min)),
    schedule = nn_l1(sched(real_ev, real_pt$pid), sched(ref_ev, ref_pt$pid)),
    trajectory = trajectory_distance(real_traj, real_traj[real_traj$pid %in% ref, ], panel, real_pt$pid)
  ) else lapply(views[c("profile", "schedule", "trajectory")], function(d) rep(NA_real_, length(d)))
  calibrated <- lapply(names(d_ref), function(view) {
    tibble(fold = k, pid = real_pt$pid, member = real_pt$member,
           score = calibrated_score(views[[view]], d_ref[[view]])) %>% filter(!pid %in% ref)
  })
  names(calibrated) <- names(d_ref)
  attack_table <- function(data) {
    tab <- data$pt[CATEGORICAL]
    tab[COUNTS] <- data$pt[COUNTS]
    tab$n_distinct <- rowSums(count_matrix(data$ev, data$pt$pid, eligible) > 0)
    tab
  }
  singling <- singling_rates(attack_table(syn), attack_table(mem), attack_table(hold))
  linkability <- linkability_rates(mem$pt, hold$pt, syn$pt,
    count_matrix(mem$ev, mem$pt$pid, panel), count_matrix(hold$ev, hold$pt$pid, panel),
    count_matrix(syn$ev, syn$pt$pid, panel), scale)

  rare_key <- paste(real_pt$gender, real_pt$age_band, real_pt$copd)
  list(views = lapply(views, function(d) tibble(fold = k, pid = real_pt$pid, member = real_pt$member, d = d, key = rare_key)),
       attribute = bind_rows(attribute), tstr = tstr, calibrated = calibrated, singling_out = singling, linkability = linkability)
}

attacks_main <- function(args) {
  if (length(args) != 2L || !all(nzchar(args)) || grepl("_", args[2L])) stop("Usage: attacks.R <privacy_root> <arm>")
  root <- args[1L]; arm <- args[2L]
  S <- file.path(root, "summary"); dir.create(S, recursive = TRUE, showWarnings = FALSE)
  message("Attacking arm ", arm)
  folds <- lapply(FOLDS, function(k) fold_attack(root, k, arm))
  full <- bind_rows(read_csv(file.path(root, "1", "prepared", "patients.csv"), col_types = cols(.default = col_character())),
                    read_csv(file.path(root, "1", "holdout", "patients.csv"), col_types = cols(.default = col_character())))
  full <- clean_patients(full, "patient_id")
  sizes <- table(paste(full$gender, full$age_band, full$copd))
  rare <- names(sizes)[sizes < 5]
  values <- list()
  put <- function(group, metric, value) values[[length(values) + 1L]] <<- tibble(group = group, metric = metric, value = value)
  out <- character(); line_rows <- list(); plain <- list()
  line <- function(label, ok) {
    out <<- c(out, sprintf("%s %s", label, if (is.na(ok)) "-" else yn(ok)))
    line_rows[[length(line_rows) + 1L]] <<- data.frame(
      label = sub(":$", "", sub("^\\S+ ", "", label)), pass = if (is.na(ok)) NA else isTRUE(ok),
      kind = if (grepl("not a bar", label)) "info" else "bar")
  }
  set.seed(PRIVACY_SEED_BASE + 500)
  patient_ids <- sort(unique(full$pid))
  bootstrap_ids <- replicate(N_BOOT, sample(patient_ids, replace = TRUE), simplify = FALSE)
  for (view in c("profile", "panel", "schedule", "presence", "counts", "trajectory")) {
    v <- bind_rows(lapply(folds, function(f) f$views[[view]]))
    score <- function(x) -x$d  # closer = more likely a member
    per_fold <- vapply(FOLDS, function(k) { x <- v[v$fold == k, ]; auc(score(x)[x$member], score(x)[!x$member]) }, numeric(1))
    mean_auc <- mean(per_fold)
    rows <- split(seq_len(nrow(v)), v$pid)
    boot <- vapply(bootstrap_ids, function(ids) {
      x <- v[unlist(rows[ids], use.names = FALSE), ]
      mean(vapply(FOLDS, function(k) {
        f <- x[x$fold == k, ]; auc(score(f)[f$member], score(f)[!f$member])
      }, numeric(1)))
    }, numeric(1))
    ci <- unname(quantile(boot, c(.025, .975), na.rm = TRUE))
    tpr1 <- mean(vapply(FOLDS, function(k) { x <- v[v$fold == k, ]; tpr_at(score(x)[x$member], score(x)[!x$member], .01) }, numeric(1)))
    tpr5 <- mean(vapply(FOLDS, function(k) { x <- v[v$fold == k, ]; tpr_at(score(x)[x$member], score(x)[!x$member], .05) }, numeric(1)))
    r <- v[v$key %in% rare & is.finite(v$d), ]
    rare_ok <- n_distinct(r$pid[r$member]) >= MIN_PATIENTS && n_distinct(r$pid[!r$member]) >= MIN_PATIENTS
    rare_auc <- if (rare_ok) auc(score(r)[r$member], score(r)[!r$member]) else NA_real_
    put(view, c("mean_auc", "ci_low", "ci_high", "tpr_at_1pct_fpr", "tpr_at_5pct_fpr", "rare_group_auc"),
        c(mean_auc, ci, tpr1, tpr5, rare_auc))
    schedule_family <- view %in% c("panel", "schedule", "presence", "counts")
    cutoff <- if (schedule_family) .55 else .60
    plain[[view]] <- list(ci = ci, cutoff = cutoff, text = if (schedule_family) "0.55" else "0.60")
    counts <- vapply(FOLDS, function(k) {
      x <- v[v$fold == k & is.finite(v$d), ]; s <- score(x)
      caught <- if (any(!x$member)) sum(s[x$member] > unname(quantile(s[!x$member], .99, type = 1))) else NA_real_
      c(n_members = sum(x$member), n_nonmembers = sum(!x$member), members_caught_at_1pct = caught)
    }, numeric(3))
    put(view, rownames(counts), rowSums(counts))
    line(sprintf("%s membership %s mean AUC <= %s (project rule):", arm, view, if (schedule_family) "0.55" else "0.60"),
         is.finite(mean_auc) && mean_auc <= cutoff)
    line(sprintf("%s membership %s AUC interval excludes 0.50 (not a bar):", arm, view), if (all(is.finite(ci))) ci[1] > .5 || ci[2] < .5 else NA)
    if (!schedule_family)
      line(sprintf("%s membership %s mean AUC <= 0.55 (not a bar):", arm, view), if (is.finite(mean_auc)) mean_auc <= .55 else NA)
    line(sprintf("%s membership %s mean AUC <= 0.70 (not a bar):", arm, view), if (is.finite(mean_auc)) mean_auc <= .70 else NA)
    line(sprintf("%s membership %s members caught at 1%% false alarms <= 5%% (%s):", arm, view,
                 if (schedule_family) "project rule" else "not a bar"),
         if (schedule_family) is.finite(tpr1) && tpr1 <= .05 else if (is.finite(tpr1)) tpr1 <= .05 else NA)
    line(sprintf("%s membership %s members caught at 5%% false alarms <= 15%% (not a bar):", arm, view), if (is.finite(tpr5)) tpr5 <= .15 else NA)
    out <- c(out, if (rare_ok) sprintf("%s membership %s rare-group AUC <= 0.60 (not a bar): %s", arm, view, yn(rare_auc <= .60))
                  else sprintf("%s membership %s rare-group AUC <= 0.60 (not a bar): not estimable", arm, view))
  }
  at <- bind_rows(lapply(folds, `[[`, "attribute"))
  for (secret in c("copd", "deceased")) {
    a <- at[at$secret == secret, ]
    gap <- mean(a$acc_seen) - mean(a$acc_held)
    risk <- gap / (1 - mean(a$acc_held))
    rgap <- mean(a$recall_seen, na.rm = TRUE) - mean(a$recall_held, na.rm = TRUE)
    put(paste0("attribute_", secret), c("acc_seen", "acc_held", "excess_risk", "recall_gap", "majority_held"),
        c(mean(a$acc_seen), mean(a$acc_held), risk, rgap, mean(a$majority_held)))
    line(sprintf("%s attribute %s seen minus held-out accuracy <= 5 points:", arm, secret), is.finite(gap) && gap <= .05)
    line(sprintf("%s attribute %s normalised excess risk <= 0.05 (not a bar):", arm, secret), if (is.finite(risk)) risk <= .05 else NA)
    line(sprintf("%s attribute %s normalised excess risk <= 0.10 (not a bar):", arm, secret), if (is.finite(risk)) risk <= .10 else NA)
    line(sprintf("%s attribute %s positive-class recall seen minus held-out <= 5 points (not a bar):", arm, secret), if (is.finite(rgap)) rgap <= .05 else NA)
    line(sprintf("%s attribute %s beats majority guess on held-out patients (not a bar):", arm, secret), mean(a$acc_held) > mean(a$majority_held))
  }
  ts <- bind_rows(lapply(folds, `[[`, "tstr"))
  for (label in c("copd", "deceased")) {
    t <- ts[ts$label == label, ]
    a_syn <- auc(t$p_syn[t$truth], t$p_syn[!t$truth]); a_real <- auc(t$p_real[t$truth], t$p_real[!t$truth])
    put(paste0("tstr_", label), c("auroc_synthetic_trained", "auroc_real_trained"), c(a_syn, a_real))
    line(sprintf("%s tstr %s AUROC within 0.05 of real-trained:", arm, label), is.finite(a_syn) && is.finite(a_real) && abs(a_syn - a_real) <= .05)
  }
  for (view in names(plain)) {
    p <- plain[[view]]
    line(sprintf("%s membership %s AUC upper 95%% bound <= %s (not a bar):", arm, view, p$text),
         if (is.finite(p$ci[2L])) p$ci[2L] <= p$cutoff else NA)
  }
  for (view in c("profile", "schedule", "trajectory")) {
    v <- bind_rows(lapply(folds, function(f) f$calibrated[[view]]))
    mean_auc <- mean(vapply(FOLDS, function(k) {
      x <- v[v$fold == k, ]; auc(x$score[x$member], x$score[!x$member])
    }, numeric(1)))
    put(paste0("calibrated_", view), "mean_auc", mean_auc)
    line(sprintf("%s membership calibrated %s mean AUC <= %s (project rule):", arm, view, plain[[view]]$text),
         is.finite(mean_auc) && mean_auc <= plain[[view]]$cutoff)
  }
  for (attack in c("singling_out", "linkability")) {
    rates <- do.call(rbind, lapply(folds, `[[`, attack))
    means <- colMeans(rates)
    risk <- (means[["rate_train"]] - means[["rate_control"]]) / (1 - means[["rate_control"]])
    put(attack, c(names(means), "excess_risk"), c(unname(means), risk))
    label <- if (attack == "singling_out") "singling out" else "linkability"
    line(sprintf("%s %s normalised excess risk <= 0.09 (project rule):", arm, label),
         all(is.finite(rates)) && is.finite(risk) && risk <= RISK_CUT)
    line(sprintf("%s %s attack beats naive baseline (not a bar):", arm, label),
         if (all(is.finite(means[c("rate_train", "rate_naive")]))) means[["rate_train"]] > means[["rate_naive"]] else NA)
  }
  write_csv(bind_rows(line_rows), file.path(S, paste0("attacks_", arm, "_lines.csv")))
  write_csv(bind_rows(values), file.path(S, paste0("attacks_", arm, ".csv")))
  writeLines(out, file.path(S, paste0("attacks_", arm, ".txt")))
  cat(out, sep = "\n")
  message("attacks complete: yes")
}

if (sys.nframe() == 0L) {
  tryCatch(withCallingHandlers(attacks_main(commandArgs(trailingOnly = TRUE)), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { message("attacks complete: no"); quit(save = "no", status = 1L) })
}
