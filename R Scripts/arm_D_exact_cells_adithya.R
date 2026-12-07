################################################################################
# ARM D - SELF-CONTAINED REPLACEMENT
# Exact-covariate donor trajectories with coherent laboratory metadata.
# All required project helper functions are embedded below. No source() files.
# Standard R packages still required: dplyr, readr, tibble, vctrs, jsonlite, rpart.
#
# Usage:
# Rscript arm_D_cart_trajectory_synthetic_copd.R EVENT_CSV PATIENT_CSV HURDLE_A_DIR OUTPUT_DIR
#
# HURDLE_A_DIR must contain these files from the same complete Hurdle A run:
#   synthetic_A_parametric_patients.csv
#   synthetic_A_parametric_labevents.csv
#   skeleton_provenance.json with patient_generator = "hurdle" and
#     complete_patient_event_contract = true.
# This script consumes an existing Hurdle A cohort; it does not generate Arm A.
# Do not relabel Plain A output as Hurdle A or fabricate its provenance manifest.
#
# Same scientific method and defaults as the latest locally tested Arm D:
# - Exact COPD x age x gender donors; broaden a donor cell only when empty.
# - Keep the established trajectory smoothing, value jitter and time-gap jitter.
# - Restore source reporting precision and draw coherent lab metadata together.
# - Recompute abnormal flags for numeric values with valid reference ranges.
# - Preserve patient counts, event identifiers, links and test identities.
#
# Optional environment settings (tested defaults): SEED=20260507,
# MIN_PATIENTS=11, SMOOTH_BW_SCALE=1, VALUE_JITTER_SD=0.15,
# GAP_JITTER_LOGSD=0.1. ARM_D_TEST_ONLY=1 loads definitions without running;
# intended for made-up-data tests only. Normal CLI runs always check Hurdle A.
#
# Outputs: synthetic_D_patients.csv, synthetic_D_labevents.csv and validation CSVs.
# This is the Arm D generator and built-in diagnostics, not the separate multi-run
# utility evaluator. Use a fresh output directory. Utility passes alone do not
# establish release safety; remaining longitudinal checks still need improvement.
# No fitted models or donor objects are saved. Keep all source/derived data local.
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
suppressPackageStartupMessages({ library(dplyr); library(readr) })
# ----- Embedded arm_C_shared.R -----
# Shared Arm C/D transforms, post-processing, privacy and population gap quantiles.
MIN_GAP_HOURS <- 1 / 60
GAP_PROBS <- seq(0.01, 0.99, by = 0.02)
clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

gap_quantiles <- function(df) {
  df$key <- as.character(df$key)
  gaps <- df %>% dplyr::arrange(key, series, t) %>% dplyr::group_by(key, series) %>%
    dplyr::mutate(gap = pmax(t - dplyr::lag(t), MIN_GAP_HOURS)) %>% dplyr::ungroup() %>%
    dplyr::filter(is.finite(gap))
  quantiles <- function(x) unname(quantile(log(x), GAP_PROBS, type = 7))
  pooled <- if (nrow(gaps)) quantiles(gaps$gap) else rep(log(24), length(GAP_PROBS))
  keys <- unique(df$key)
  Q <- matrix(NA_real_, nrow = length(keys), ncol = length(GAP_PROBS))
  for (i in seq_along(keys)) {
    d <- gaps[gaps$key == keys[i], ]
    Q[i, ] <- if (nrow(d) >= 100L && dplyr::n_distinct(d$series) >= 11L) quantiles(d$gap) else pooled
  }
  list(keys = keys, Q = Q, pooled = pooled)
}

# All rows are already in within-series order; missing quantile indices use the pool.
draw_hours <- function(series_id, q_index, Q, pooled) {
  n <- length(series_id)
  if (!n) return(numeric())
  u <- runif(n, GAP_PROBS[1L], GAP_PROBS[length(GAP_PROBS)])
  gap <- numeric(n)
  for (q in unique(q_index)) {
    ix <- if (is.na(q)) which(is.na(q_index)) else which(q_index == q)
    quantiles <- if (is.na(q)) pooled else Q[q, ]
    gap[ix] <- pmax(exp(approx(GAP_PROBS, quantiles, xout = u[ix])$y), MIN_GAP_HOURS)
  }
  gap[!duplicated(series_id)] <- 0
  as.numeric(ave(gap, series_id, FUN = cumsum))
}

clean_chr <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"; x }
yes_no <- function(x) { x <- tolower(clean_chr(x)); ifelse(x %in% c("yes", "y", "1", "true", "t"), "Yes", ifelse(x %in% c("no", "n", "0", "false", "f"), "No", "Unknown")) }

bc <- function(y, l) if (abs(l) < 1e-8) log(y) else expm1(l * log(y)) / l
bc_inv <- function(x, l) if (abs(l) < 1e-8) exp(x) else exp(log(pmax(1 + l * x, .Machine$double.eps)) / l)
yj <- function(y, l) {
  ans <- numeric(length(y)); pos <- y >= 0
  ans[pos] <- if (abs(l) < 1e-8) log1p(y[pos]) else expm1(l * log1p(y[pos])) / l
  ans[!pos] <- if (abs(l - 2) < 1e-8) -log1p(-y[!pos]) else -expm1((2 - l) * log1p(-y[!pos])) / (2 - l)
  ans
}
yj_inv <- function(x, l) {
  ans <- numeric(length(x)); pos <- x >= 0
  ans[pos] <- if (abs(l) < 1e-8) expm1(x[pos]) else expm1(log(pmax(1 + l * x[pos], .Machine$double.eps)) / l)
  ans[!pos] <- if (abs(l - 2) < 1e-8) -expm1(-x[!pos]) else -expm1(log(pmax(1 - (2 - l) * x[!pos], .Machine$double.eps)) / (2 - l))
  ans
}
forward <- function(y, transform, lambda) if (transform == "boxcox") bc(y, lambda) else yj(y, lambda)
inverse <- function(x, transform, lambda) if (transform == "boxcox") bc_inv(x, lambda) else yj_inv(x, lambda)

# Fit the marginal on all finite, exact-deduplicated raw values for one lab.
lab_marginal <- function(v) {
  fields <- list(transform = if (all(v > 0)) "boxcox" else "yeojohnson",
                 lambda = NA_real_, tmu = NA_real_, tsd = NA_real_,
                 is_integer = all(v == round(v)),
                 q005 = unname(quantile(v, .005, type = 7)), q995 = unname(quantile(v, .995, type = 7)))
  grid <- seq(-2, 2, by = .05)
  ll <- vapply(grid, function(l) {
    y <- forward(v, fields$transform, l)
    jac <- if (fields$transform == "boxcox") (l - 1) * sum(log(v)) else (l - 1) * sum(sign(v) * log1p(abs(v)))
    -length(y) / 2 * log(mean((y - mean(y))^2)) + jac
  }, numeric(1))
  fields$lambda <- grid[which.max(ll)]
  y <- forward(v, fields$transform, fields$lambda)
  fields$tmu <- mean(y); fields$tsd <- sd(y)
  fields
}

to_raw <- function(x, m) {
  value <- inverse(m$tmu + m$tsd * x, m$transform, m$lambda)
  if (m$is_integer) value <- round(value)
  clamp(value, m$q005, m$q995)
}

recompute_flags <- function(syn, a_flag, rows) {
  normal <- a_flag[is.na(a_flag) | a_flag != "abnormal"]
  if (length(normal)) {
    counts <- table(normal, useNA = "always"); normal_label <- names(counts)[which.max(counts)]
    if (is.na(normal_label)) normal_label <- NA_character_
  } else normal_label <- NA_character_
  lo <- suppressWarnings(as.numeric(syn$ref_range_lower)); hi <- suppressWarnings(as.numeric(syn$ref_range_upper))
  ix <- rows[is.finite(lo[rows]) & is.finite(hi[rows]) & lo[rows] <= hi[rows]]
  flag <- syn$flag
  flag[ix] <- ifelse(syn$valuenum[ix] < lo[ix] | syn$valuenum[ix] > hi[ix], "abnormal", normal_label)
  flag
}

trajectories <- function(df, items) {
  empty <- tibble::tibble(pid = character(), itemid = character(), raw = list(), z = list())
  if (!nrow(df)) return(empty)
  df <- df %>% arrange(pid, itemid, ord) %>% group_by(pid, itemid) %>% filter(n() >= 3L) %>% slice_head(n = 3L) %>% ungroup()
  if (!nrow(df)) return(empty)
  df %>% group_by(pid, itemid) %>% summarise(raw = list(value), .groups = "drop") %>%
    mutate(z = lapply(seq_len(n()), function(j) {
      it <- items[match(itemid[j], items$itemid), ]
      (forward(raw[[j]], it$transform, it$lambda) - it$tmu) / it$tsd
    }))
}

diff_trajectories <- function(df, items) {
  empty <- tibble::tibble(pid = character(), itemid = character(), raw = list(), z = list())
  if (!nrow(df)) return(empty)
  df <- df %>% arrange(pid, itemid, ord) %>% group_by(pid, itemid) %>% filter(n() >= 4L) %>% slice_head(n = 4L) %>% ungroup()
  if (!nrow(df)) return(empty)
  df %>% group_by(pid, itemid) %>% summarise(raw = list(value), .groups = "drop") %>%
    mutate(z = lapply(seq_len(n()), function(j) {
      it <- items[match(itemid[j], items$itemid), ]
      diff((forward(raw[[j]], it$transform, it$lambda) - it$tmu) / it$tsd)
    }), raw = lapply(raw, diff))
}

privacy_compare <- function(query, target, limit_total = FALSE) {
  if (limit_total && nrow(query) > 2000L) query <- query[sample.int(nrow(query), 2000L), ]
  exact <- numeric(); nn <- numeric()
  for (key in intersect(query$itemid, target$itemid)) {
    q <- query[query$itemid == key, ]; r <- target[target$itemid == key, ]
    if (nrow(q) > 2000L) q <- q[sample.int(nrow(q), 2000L), ]
    if (nrow(r) > 2000L) r <- r[sample.int(nrow(r), 2000L), ]
    rz <- do.call(rbind, r$z); rr <- do.call(rbind, r$raw)
    # ponytail: cap each lab at 2000 x 2000 comparisons; no all-pairs allocation.
    for (j in seq_len(nrow(q))) {
      exact <- c(exact, any(rowSums(sweep(rr, 2, q$raw[[j]], `!=`)) == 0))
      nn <- c(nn, sqrt(min(rowSums(sweep(rz, 2, q$z[[j]], `-`)^2))))
    }
  }
  c(exact = if (length(exact)) mean(exact) else NA_real_, nn = if (length(nn)) median(nn) else NA_real_, n = length(nn))
}

# Reset and sample H2 once so both queries share the same per-lab reference.
privacy_metrics <- function(real, synthetic, patients, seed) {
  set.seed(seed)
  h1 <- if (length(patients) >= 2L) sample(patients, floor(length(patients) / 2)) else character()
  h2 <- real[!real$pid %in% h1, ]
  ref_ix <- unlist(lapply(split(seq_len(nrow(h2)), h2$itemid), function(ix) {
    if (length(ix) > 2000L) ix[sample.int(length(ix), 2000L)] else ix
  }), use.names = FALSE)
  h2 <- h2[ref_ix, ]
  ps <- privacy_compare(synthetic, h2, limit_total = TRUE)
  ph <- privacy_compare(real[real$pid %in% h1, ], h2, limit_total = TRUE)
  c(exact_syn = ps[["exact"]], exact_holdout = ph[["exact"]],
    nn_syn = ps[["nn"]], nn_holdout = ph[["nn"]], n = ps[["n"]])
}
# ----- End embedded arm_C_shared.R -----
# ----- Embedded arm_D_distribution_helpers.R -----
# Helpers for experimental Arm D. No fitting uses utility labels or pMSE scores.
reporting_decimals <- function(v, maximum=6L) {
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_integer_)
  for (k in 0:maximum) {
    scaled <- v * 10^k
    if (all(abs(scaled-round(scaled)) <= 1e-6)) return(as.integer(k))
  }
  NA_integer_
}

# Smoothing a donor level adds variance. This correction preserves the pool's
# mean and variance in expectation rather than widening every lab distribution.
smooth_level <- function(donor, levels, bw, noise=NULL) {
  if (is.null(noise)) noise <- rnorm(1L,0,bw)
  v <- if (length(levels)>1L) var(levels) else 0
  mu <- mean(levels)
  if (!is.finite(v) || v<=0 || !is.finite(mu)) return(donor)
  mu + (donor-mu+noise)/sqrt(1+bw*bw/v)
}

precision_raw <- function(x,m) {
  raw <- inverse(m$tmu+m$tsd*x,m$transform,m$lambda)
  raw <- clamp(raw,m$q005,m$q995)
  if (!is.na(m$decimals)) raw <- round(raw,m$decimals)
  raw
}

# A monotone, source-based marginal correction preserves generated ordering.
# Interpolation produces novel continuous values before reporting precision.
# Sparse cells broaden for calibration only; value donors still use exact cells.
calibrate_marginal <- function(raw,reference,decimals=NA_integer_) {
  if (!length(raw) || !length(reference) || any(!is.finite(raw)) || any(!is.finite(reference)))
    stop('Invalid marginal calibration input')
  p <- (rank(raw,ties.method='random')-0.5)/length(raw)
  value <- as.numeric(quantile(reference,p,type=8,names=FALSE))
  if (!is.na(decimals)) value <- round(value,decimals)
  value
}

calibration_cells <- function(real,recipient,min_patients=11L) {
  for (tier in D_CELL_TIERS) {
    keep <- rep(TRUE,nrow(real))
    for (v in tier) keep <- keep & real[[v]]==recipient[[v]][1L]
    ix <- which(keep)
    if (length(ix) && length(unique(real$public_patient_id[ix]))>=min_patients) return(ix)
  }
  seq_len(nrow(real))
}

# Only fill flags lacking interpretable reference limits. Existing deterministic
# abnormal flags remain tied to the generated value and its reference limits.
draw_missing_range_flags <- function(real,syn,rows) {
  if (!length(rows)) return(syn$flag)
  out <- syn$flag
  real$flag_code <- ifelse(is.na(real$flag),'__D_MISSING_FLAG__',as.character(real$flag))
  labs <- split(seq_len(nrow(real)),real$itemid)
  for(id in unique(as.character(syn$itemid[rows]))) {
    rr <- rows[as.character(syn$itemid[rows])==id]
    ix <- labs[[id]]
    if(!length(ix)) next
    d <- as.data.frame(real[ix,c('valuenum','flag_code')])
    if(length(unique(d$flag_code))==1L) {
      chosen <- rep(d$flag_code[1L],length(rr))
    } else {
      d$flag_code <- factor(d$flag_code)
      model <- tryCatch(rpart::rpart(flag_code~valuenum,data=d,method='class',
        control=rpart::rpart.control(cp=1e-4,minbucket=11L,xval=0)),error=function(e)NULL)
      if(is.null(model)) {
        chosen <- sample(as.character(d$flag_code),length(rr),replace=TRUE)
      } else {
        probs <- predict(model,newdata=data.frame(valuenum=syn$valuenum[rr]),type='prob')
        chosen <- character(length(rr))
        # Group identical leaf probability vectors; do not sample one row at a time.
        keys <- apply(probs,1,paste,collapse='|')
        for(k in unique(keys)) {
          jj <- which(keys==k);pr<-probs[jj[1L],]
          chosen[jj]<-sample(colnames(probs),length(jj),replace=TRUE,prob=pr)
        }
      }
    }
    chosen[chosen=='__D_MISSING_FLAG__']<-NA_character_
    out[rr]<-chosen
  }
  out
}
# ----- End embedded arm_D_distribution_helpers.R -----
# ----- Embedded arm_D_metadata_helpers_indexed.R -----
# Empirical conditional metadata draw; no fitting uses utility scores or labels.
# A row donates metadata only, never patient IDs, timestamps or a full record.
coherent_metadata <- function(real, syn, rows, source_patients, recipient_patients, pidx) {
 fields<-intersect(c('category','fluid','priority','flag','valueuom','ref_range_lower','ref_range_upper'),intersect(names(real),names(syn)))
 if(!length(rows)||!length(fields))return(syn)
 real<-real %>% left_join(source_patients %>% select(public_patient_id,all_of(COV)),by='public_patient_id')
 labs<-split(seq_len(nrow(real)),as.character(real$itemid))
 donor_index<-rep(NA_integer_,nrow(syn))
 synkeys<-as.character(syn$itemid[rows])
 syn_by_lab<-split(rows,synkeys)
 for(id in unique(synkeys)) {
  rr<-syn_by_lab[[id]];ri<-labs[[id]]
  if(!length(ri))next
  # At most 20 value strata. Duplicate cut points are removed for discrete tests.
  breaks<-unique(as.numeric(quantile(real$valuenum[ri],seq(0,1,length.out=21L),type=8,names=FALSE)))
  rb<-findInterval(real$valuenum[ri],breaks,all.inside=TRUE)
  sb<-findInterval(syn$valuenum[rr],breaks,all.inside=TRUE)
  covkeys<-donor_cell_key(recipient_patients[pidx[rr],],COV)
  groups<-split(seq_along(rr),paste(covkeys,sb,sep=':'))
  real_lab<-real[ri,]
  cell_cache<-new.env(hash=TRUE,parent=emptyenv())
  for(g in groups) {
   ck<-covkeys[g[1L]]
   if(!exists(ck,cell_cache,inherits=FALSE))assign(ck,calibration_cells(real_lab,recipient_patients[pidx[rr[g[1L]]],],11L),cell_cache)
   local<-get(ck,cell_cache,inherits=FALSE)
   pool<-local[rb[local]==sb[g[1L]]]
   if(!length(pool)) {
    distance<-abs(rb[local]-sb[g[1L]])
    pool<-local[distance==min(distance)]
   }
   chosen<-ri[pool[sample.int(length(pool),length(g),replace=TRUE)]]
   donor_index[rr[g]]<-chosen
  }
 }
 assigned<-rows[!is.na(donor_index[rows])]
 for(v in fields)syn[[v]][assigned]<-real[[v]][donor_index[assigned]]
 syn
}
# ----- End embedded arm_D_metadata_helpers_indexed.R -----
# Donor-cell helpers are embedded for single-file replacement.
# Matching uses only recipient covariates, never the generated outcome.
# The same fixed broadening order applies at category AND lab level.
D_CELL_TIERS <- list(
  exact = c("copd_public", "age_group_k5", "gender_public"),
  copd_age = c("copd_public", "age_group_k5"),
  copd_gender = c("copd_public", "gender_public"),
  copd = "copd_public",
  age_gender = c("age_group_k5", "gender_public"),
  all = character())
donor_cell_key <- function(df, vars) {
  if (!length(vars)) return(rep("__ALL__", nrow(df)))
  # Length-prefixed values prevent collisions even if a value contains a separator.
  fields <- lapply(vars, function(v) {
    x <- as.character(df[[v]])
    if (anyNA(x)) stop("Missing donor covariate after preparation")
    paste0(nchar(x, type = "bytes"), ":", x)
  })
  do.call(paste, c(fields, sep = "|"))
}
donor_cell_index <- function(covariates, ids) {
  if (!nrow(covariates) || length(ids) != nrow(covariates) || anyNA(ids))
    stop("Invalid or empty donor index")
  lapply(D_CELL_TIERS, function(vars) split(ids, donor_cell_key(covariates, vars)))
}
choose_donor_cell <- function(index, recipient) {
  stopifnot(nrow(recipient) == 1L)
  for (tier in names(D_CELL_TIERS)) {
    pool <- index[[tier]][[donor_cell_key(recipient, D_CELL_TIERS[[tier]])]]
    if (length(pool)) return(list(pool = unname(pool), tier = tier))
  }
  stop("No available donors")
}


COV <- c("copd_public", "age_group_k5", "gender_public")
prep_cov <- function(df) df %>% mutate(copd_public = yes_no(copd_public), age_group_k5 = clean_chr(age_group_k5), gender_public = clean_chr(gender_public))
# sample(x, 1) treats a lone numeric index as a range; always sample positions.
one <- function(x) x[sample.int(length(x), 1L)]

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
  available <- setdiff(pool,first)
  while (filled < n) {
    candidates <- available
    # A nonempty matching pool is never broadened just because its donors were used.
    if (!length(candidates)) candidates <- if (length(pool)) pool else global
    donor <- one(candidates)
    available <- available[available != donor]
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
    col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum, category, fluid, priority, flag, valueuom, ref_range_lower, ref_range_upper)) %>%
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
  for(id in names(marg))marg[[id]]$decimals<-reporting_decimals(ev$valuenum[ev$itemid==id])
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
  if (nrow(problems(a_ev))) stop("Malformed synthetic skeleton")
  if (anyDuplicated(syn_pat$synthetic_patient_id) ||
      anyNA(match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id)))
    stop("Invalid skeleton patient identifiers")
  expected <- if ("n_rows_patient" %in% names(syn_pat)) syn_pat$n_rows_patient else syn_pat$n_labs
  if (any(!is.finite(expected)) || any(expected < 0) || any(expected != floor(expected)))
    stop("Invalid skeleton row counts")
  observed <- tabulate(match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id), nbins = nrow(syn_pat))
  if (!identical(as.numeric(observed), as.numeric(expected))) stop("Incomplete synthetic skeleton")
  if (nrow(problems(a_ev))) stop("Malformed synthetic skeleton")
  if (anyDuplicated(syn_pat$synthetic_patient_id) ||
      anyNA(match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id)))
    stop("Invalid skeleton patient identifiers")
  expected <- if ("n_rows_patient" %in% names(syn_pat)) syn_pat$n_rows_patient else syn_pat$n_labs
  if (any(!is.finite(expected)) || any(expected < 0) || any(expected != floor(expected)))
    stop("Invalid skeleton row counts")
  observed <- tabulate(match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id), nbins = nrow(syn_pat))
  if (!identical(as.numeric(observed), as.numeric(expected))) stop("Incomplete synthetic skeleton")
  syn <- a_ev
  val <- as.numeric(syn$valuenum)
  hrs <- rep(NA_real_, nrow(syn))
  modeled <- logical(nrow(syn))
  keys <- as.character(a_ev$itemid)
  lab_index <- a_ev$synthetic_lab_index
  pidx <- match(a_ev$synthetic_patient_id, syn_pat$synthetic_patient_id)
  n_series <- 0L; n_primary <- 0L; n_stitched <- 0L
  n_blocks <- 0L; n_global <- 0L
  cell_audit <- list()
  record_cell <- function(scope, choice, category) {
    cell_audit[[length(cell_audit) + 1L]] <<- tibble::tibble(scope = scope, category = category,
      tier = choice$tier, pool_size = length(choice$pool))
  }
  node_sizes <- list(tibble::tibble(category = character(), node = character(), n_donor_patients = integer()))
  message("Matching covariate cells and generating trajectories")
  for (cat in unique(items$category[eligible])) {
    block_cov <- blocks[blocks$category == cat, ]
    block_cells <- donor_cell_index(block_cov, as.character(block_cov$public_patient_id))
    node_sizes[[length(node_sizes) + 1L]] <- tibble::tibble(category = cat,
      node = names(block_cells[[1L]]), n_donor_patients = lengths(block_cells[[1L]]))
    s <- series[series$category == cat, ]
    s_pid <- s$pid; s_level <- s$level
    s_dev <- s$dev; s_gaps <- s$gaps; s_size <- s$size
    by_lab <- split(seq_len(nrow(s)), s$itemid)
    idx_by_lab <- lapply(by_lab, function(ix) setNames(ix, s_pid[ix]))
    lab_cells <- lapply(by_lab, function(ix) {
      cov <- pt[match(s_pid[ix], as.character(pt$public_patient_id)), ]
      donor_cell_index(cov, ix)
    })
    gap_index <- setNames(match(names(by_lab), gm$keys), names(by_lab))
    cache <- new.env(hash = TRUE, parent = emptyenv())
    ix <- which(keys %in% names(by_lab) & !is.na(pidx))
    if (!length(ix)) next
    syn_blocks <- split(ix, pidx[ix])
    nd <- as.data.frame(syn_pat[as.integer(names(syn_blocks)), ])
    nd$log_block_rows <- log(lengths(syn_blocks))
    # Cell selection does not use a lab outcome, coverage score, or tree leaf.
    for (b in seq_along(syn_blocks)) {
      choice <- choose_donor_cell(block_cells, nd[b, ])
      record_cell("block", choice, cat)
      global_pool <- choice$tier == "all"
      pool <- choice$pool
      cache_key <- paste(choice$tier, donor_cell_key(nd[b, ], COV), sep = ":")
      if (!exists(cache_key, cache, inherits = FALSE)) {
        assign(cache_key, new.env(hash = TRUE, parent = emptyenv()), cache)
      }
      leaf_cache <- get(cache_key, cache, inherits = FALSE)
      n_blocks <- n_blocks + 1L; n_global <- n_global + as.integer(global_pool)
      lab_rows <- split(syn_blocks[[b]], keys[syn_blocks[[b]]])
      # Uniform choice prevents high-coverage patients dominating the donor law.
      primary <- one(pool)
      for (id in names(lab_rows)) {
        global <- by_lab[[id]]
        if (!length(global)) next
        if (!exists(id, leaf_cache, inherits = FALSE)) {
          lab_choice <- choose_donor_cell(lab_cells[[id]], nd[b, ])
          local <- lab_choice$pool
          levels <- s_level[local]
          if (length(levels) < 3L) levels <- s_level[global]
          bw <- if (length(levels) >= 3L) stats::bw.nrd0(levels) * SMOOTH_BW_SCALE else 0
          if (!is.finite(bw) || bw < 0) bw <- 0
          assign(id, list(local = local, bw = bw, tier = lab_choice$tier), leaf_cache)
        }
        cached <- get(id, leaf_cache, inherits = FALSE)
        local <- cached$local
        record_cell("series", list(pool = local, tier = cached$tier), cat)
        first <- unname(idx_by_lab[[id]][primary])
        # Category availability is insufficient: the primary must belong to this LAB cell.
        if (is.na(first) || !first %in% local) first <- one(local)
        rows <- lab_rows[[id]]; rows <- rows[order(lab_index[rows])]
        draw <- transplant(first, local, global, length(rows), gap_index[[id]], gm,
          s_level, s_dev, s_gaps, s_size, cached$bw)
        val[rows] <- precision_raw(draw$x, marg[[id]])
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
  syn<-coherent_metadata(ev,syn,modeled_rows,pt,syn_pat,pidx)
  syn$flag<-recompute_flags(syn,ev$flag,which(is.finite(syn$valuenum)))
  write_csv(syn, file.path(OUTPUT_DIR, "synthetic_D_labevents.csv"))
  if (!file.copy(A_PAT, file.path(OUTPUT_DIR, "synthetic_D_patients.csv"), overwrite = TRUE)) stop("Patient copy failed")
  write_csv(bind_rows(node_sizes), file.path(OUTPUT_DIR, "validation_D_donor_nodes.csv"))
  message("synthetic_D_labevents.csv"); message("synthetic_D_patients.csv"); message("validation_D_donor_nodes.csv")
  audit <- bind_rows(cell_audit)
  write_csv(audit %>% group_by(scope, category, tier) %>%
    summarise(n_draws = n(), min_pool = min(pool_size), median_pool = median(pool_size),
      n_pools_below_five = sum(pool_size < 5L), .groups = "drop"),
    file.path(OUTPUT_DIR, "validation_D_cell_matching.csv"))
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


# The shared patient/event filenames alone cannot distinguish Plain from Hurdle A.
validate_hurdle_input <- function(cli_args) {
  if (length(cli_args) != 4L || any(!nzchar(cli_args)))
    stop("Usage: EVENT_CSV PATIENT_CSV HURDLE_A_DIR OUTPUT_DIR", call. = FALSE)
  provenance_file <- file.path(cli_args[3], "skeleton_provenance.json")
  if (!file.exists(provenance_file))
    stop("Hurdle A provenance file is required; supply a verified Hurdle A run.", call. = FALSE)
  provenance <- tryCatch(jsonlite::read_json(provenance_file, simplifyVector = TRUE),
    error = function(e) NULL)
  if (!is.list(provenance) ||
      !identical(provenance$patient_generator, "hurdle") ||
      !isTRUE(provenance$complete_patient_event_contract))
    stop("The supplied directory is not a verified complete Hurdle A input.", call. = FALSE)
  required <- file.path(cli_args[3], c("synthetic_A_parametric_patients.csv",
    "synthetic_A_parametric_labevents.csv"))
  if (!all(file.exists(required)))
    stop("Both Hurdle A patient and lab-event files are required.", call. = FALSE)
  invisible(TRUE)
}

# Suppress warnings that could include source rows or data-derived estimates.
if (!identical(Sys.getenv("ARM_D_TEST_ONLY"), "1")) {
  validate_hurdle_input(args)
  tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) {
      # Print only predefined input-check messages; never arbitrary source values.
      safe_messages <- c("Invalid settings", "No numeric labs", "Malformed synthetic skeleton",
        "Invalid skeleton patient identifiers", "Invalid skeleton row counts",
        "Incomplete synthetic skeleton", "Patient copy failed")
      reason <- conditionMessage(e)
      if (reason %in% safe_messages) message("Input check: ", reason)
      if (identical(reason, "Incomplete synthetic skeleton"))
        message("Use complete Arm A patient and lab-event files from the same run.")
      message("Arm D complete: no")
      quit(save = "no", status = 1L)
    })
}
