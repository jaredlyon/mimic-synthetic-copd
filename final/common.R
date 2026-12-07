# Shared helpers: lab transforms, gap quantiles, flag recomputation and the trajectory non-copying checks.
# Sourced by stage1.R, stage2_finish.R, score.R and controls.R. Defines functions only.
MIN_GAP_HOURS <- 1 / 60
GAP_PROBS <- seq(0.01, 0.99, by = 0.02)
CROSSLAB_LABS <- 30L  # most prevalent labs whose residual patient levels are aligned across labs
clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

# Per-lab log-gap quantiles; labs with fewer than 100 gaps or 11 series use the pooled quantiles.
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

# Match residual patient levels across prevalent labs without retaining non-positive correlation eigenvalues.
crosslab_target <- function(pid, itemid, value, cell) {
  stopifnot(length(pid) == length(value), length(itemid) == length(value), length(cell) == length(value))
  levels <- tibble(pid = pid, itemid = as.character(itemid), value = value, cell = cell) %>%
    filter(is.finite(value)) %>% group_by(pid, itemid, cell) %>%
    summarise(level = mean(value), .groups = "drop") %>% group_by(itemid, cell) %>%
    mutate(residual = level - mean(level)) %>% ungroup()
  labs <- levels %>% count(itemid) %>% filter(n >= 11L) %>% arrange(desc(n), itemid) %>%
    head(CROSSLAB_LABS) %>% pull(itemid)
  K <- length(labs)
  if (K < 2L) return(list(labs = character(), R = matrix(numeric(), 0, 0)))
  levels <- levels %>% filter(itemid %in% labs)
  P <- sort(unique(levels$pid))
  residual <- matrix(NA_real_, length(P), K)
  residual[cbind(match(levels$pid, P), match(levels$itemid, labs))] <- levels$residual
  R <- diag(K)
  for (i in seq_len(K - 1L)) {
    for (j in seq.int(i + 1L, K)) {
      shared <- is.finite(residual[, i]) & is.finite(residual[, j])
      r <- if (sum(shared) >= 11L) suppressWarnings(cor(residual[shared, i], residual[shared, j], method = "spearman")) else NA_real_
      if (is.finite(r)) R[i, j] <- R[j, i] <- r
    }
  }
  eig <- eigen(R, symmetric = TRUE)
  R <- cov2cor(tcrossprod(sweep(eig$vectors, 2L, sqrt(pmax(eig$values, 1e-3)), "*")))
  dimnames(R) <- list(labs, labs)
  list(labs = labs, R = R)
}

# Reassign residual patient levels by correlated ranks within each lab x covariate cell x series-length group, so each
# stratum keeps its own levels (and the lab's row-weighted value distribution), and keep each lab inside its input range.
crosslab_align <- function(pid, itemid, value, cell, target) {
  stopifnot(length(pid) == length(value), length(itemid) == length(value), length(cell) == length(value))
  itemid <- as.character(itemid)
  levels <- tibble(pid = pid, itemid = itemid, value = value, cell = cell) %>%
    filter(itemid %in% target$labs, is.finite(value)) %>% group_by(pid, itemid, cell) %>%
    summarise(level = mean(value), n_rows = n(), .groups = "drop") %>% group_by(itemid, cell) %>%
    mutate(residual = level - mean(level)) %>% ungroup() %>%
    mutate(stratum = paste(cell, findInterval(n_rows, c(2, 4, 10, 30))))
  present <- levels %>% count(itemid) %>% filter(n >= 2L) %>% pull(itemid)
  labs <- target$labs[target$labs %in% present]
  K <- length(labs)
  if (K < 2L) return(value)
  levels <- levels %>% filter(itemid %in% labs)
  P <- sort(unique(levels$pid))
  if (length(P) <= K) return(value)
  Rs <- target$R[labs, labs, drop = FALSE]
  S <- matrix(rnorm(length(P) * K), length(P), K)
  Sstar <- S %*% solve(chol(cor(S))) %*% chol(Rs)
  result <- value
  for (l in seq_along(labs)) {
    ix <- which(levels$itemid == labs[l])
    those <- match(levels$pid[ix], P)
    new_residual <- levels$residual[ix]
    for (st in split(seq_along(ix), levels$stratum[ix])) {
      new_residual[st] <- sort(levels$residual[ix][st])[rank(Sstar[those[st], l], ties.method = "first")]
    }
    rows <- which(itemid == labs[l] & is.finite(value))
    shift <- new_residual - levels$residual[ix]
    result[rows] <- clamp(value[rows] + shift[match(pid[rows], levels$pid[ix])], min(value[rows]), max(value[rows]))
  }
  result
}

bc <- function(y, l) if (abs(l) < 1e-8) log(y) else expm1(l * log(y)) / l
yj <- function(y, l) {
  ans <- numeric(length(y)); pos <- y >= 0
  ans[pos] <- if (abs(l) < 1e-8) log1p(y[pos]) else expm1(l * log1p(y[pos])) / l
  ans[!pos] <- if (abs(l - 2) < 1e-8) -log1p(-y[!pos]) else -expm1((2 - l) * log1p(-y[!pos])) / (2 - l)
  ans
}
forward <- function(y, transform, lambda) if (transform == "boxcox") bc(y, lambda) else yj(y, lambda)

# Box-Cox (positive labs) or Yeo-Johnson marginal, lambda by profile likelihood on a 0.05 grid.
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

# Values outside a valid reference range are "abnormal"; others get the donors' most common non-abnormal flag.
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

# First three values of every series with at least three, raw and on the lab's standardised transformed scale.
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

# Three successive differences of the first four values of every series with at least four.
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
