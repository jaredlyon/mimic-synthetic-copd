# Conditional lab panels: logistic presence marginals joined by a shrunk Gaussian copula.
# Rare-key presence and count weights are pooled; no real patient's count vector is copied.
# Each key gets an independent metadata donor, never the patient's profile donor.
# Caller supplies final patient totals and seeds the global RNG; this file sources nothing.

MODEL_MIN_PATIENTS <- 11L
MODEL_MAX_KEYS <- 60L

model_check <- function(ok) {
  if (!isTRUE(ok)) stop("Panel builder self-check failed")
}

model_marginal <- function(present, real, synthetic) {
  prevalence <- mean(present)
  fallback <- list(real = rep(prevalence, nrow(real)), synthetic = rep(prevalence, nrow(synthetic)))
  if (prevalence == 0 || prevalence == 1) return(fallback)
  dat <- as.data.frame(real[, c("copd", "age_band", "gender", COUNTS)])
  nd <- as.data.frame(synthetic[, c("copd", "age_band", "gender", COUNTS)])
  for (v in c("copd", "age_band", "gender")) {
    levels <- sort(unique(as.character(dat[[v]])))
    if (length(levels) < 2L) return(fallback)
    common <- levels[which.max(tabulate(match(dat[[v]], levels), nbins = length(levels)))]
    x <- as.character(nd[[v]])
    x[!x %in% levels] <- common
    nd[[v]] <- factor(x, levels = levels)
    dat[[v]] <- factor(dat[[v]], levels = levels)
  }
  dat$present <- as.integer(present)
  fit <- suppressWarnings(tryCatch(glm(present ~ copd + age_band + gender + log1p(n_labs) +
    log1p(n_encounters), data = dat, family = binomial()), error = function(e) NULL))
  if (is.null(fit) || !isTRUE(fit$converged)) return(fallback)
  predicted <- suppressWarnings(tryCatch(predict(fit, newdata = nd, type = "response"),
    error = function(e) NULL))
  fitted <- fitted(fit)
  if (length(fitted) != nrow(real) || length(predicted) != nrow(synthetic) ||
      any(!is.finite(fitted)) || any(!is.finite(predicted))) return(fallback)
  list(real = pmin(1, pmax(0, fitted)), synthetic = pmin(1, pmax(0, predicted)))
}

model_panels <- function(syn_pat, inst_pt, groups, totals, exclude) {
  N <- nrow(syn_pat)
  model_check(all(PROFILE %in% names(syn_pat)) && all(c("orig_pid", PROFILE) %in% names(inst_pt)) &&
    all(c("patient_id", "itemid", "numeric_value", "size", "start") %in% names(groups)))
  model_check(length(totals) == N && length(exclude) == N && !anyNA(exclude) &&
    is.character(exclude) && all(is.finite(totals)) && all(totals >= 0) &&
    all(totals == floor(totals)) && all(totals <= .Machine$integer.max) &&
    all(is.finite(as.matrix(syn_pat[COUNTS]))) && all(as.matrix(syn_pat[COUNTS]) >= 0) &&
    all(is.finite(as.matrix(inst_pt[COUNTS]))) && all(as.matrix(inst_pt[COUNTS]) >= 0))
  empty <- tibble::tibble(pidx = integer(), patient_id = character(), itemid = groups$itemid[0],
    numeric_value = logical(), size = integer(), start = integer(), count = integer(), extra = integer())
  if (!any(totals > 0)) return(empty)
  real <- inst_pt[inst_pt$n_labs > 0, , drop = FALSE]
  model_check(nrow(real) > 0L && !anyNA(real$orig_pid) && !anyDuplicated(real$orig_pid))
  groups <- groups[groups$patient_id %in% real$orig_pid, , drop = FALSE]
  model_check(nrow(groups) > 0L && !anyNA(groups) && is.character(groups$patient_id) &&
    is.logical(groups$numeric_value) && all(is.finite(groups$size)) && all(groups$size >= 1) &&
    all(groups$size == floor(groups$size)) && all(groups$size <= .Machine$integer.max) &&
    all(is.finite(groups$start)) && all(groups$start >= 1) &&
    all(groups$start == floor(groups$start)) && all(groups$start <= .Machine$integer.max) &&
    !anyDuplicated(groups$start) && !anyDuplicated(groups[c("patient_id", "itemid", "numeric_value")]))
  keys <- groups %>% group_by(itemid, numeric_value) %>%
    summarise(prevalence = n_distinct(patient_id), weight = exp(mean(log(size))),
      tau = if (n() > 1L) sd(log(size)) else 0, .groups = "drop") %>%
    arrange(desc(prevalence), itemid, numeric_value)
  J <- nrow(keys)
  keys$key <- seq_len(J)
  groups <- groups %>% inner_join(keys %>% select(itemid, numeric_value, key),
    by = c("itemid", "numeric_value"))
  pools <- split(seq_len(nrow(groups)), factor(groups$key, levels = seq_len(J)))
  singleton <- vapply(pools, function(ix) if (length(ix) == 1L) groups$patient_id[ix] else NA_character_,
    character(1))
  present <- matrix(FALSE, nrow(real), J)
  present[cbind(match(groups$patient_id, real$orig_pid), groups$key)] <- TRUE
  probability <- matrix(rep(colMeans(present), each = N), N, J)
  K <- min(sum(keys$prevalence >= MODEL_MIN_PATIENTS), MODEL_MAX_KEYS)
  modelled <- seq_len(K)
  real_probability <- matrix(0, nrow(real), K)
  for (j in modelled) {
    marginal <- model_marginal(present[, j], real, syn_pat)
    real_probability[, j] <- marginal$real
    probability[, j] <- marginal$synthetic
  }

  # Tied counts stay in one tercile, rather than splitting identical totals by row order.
  cuts <- as.numeric(quantile(real$n_labs, c(1 / 3, 2 / 3), names = FALSE))
  copd <- sort(unique(as.character(real$copd)))
  real_cell <- 3L * (match(real$copd, copd) - 1L) + findInterval(real$n_labs, cuts)
  synthetic_cell <- 3L * (match(syn_pat$copd, copd) - 1L) + findInterval(syn_pat$n_labs, cuts)
  rare <- setdiff(seq_len(J), modelled)
  if (length(rare)) {
    for (cell in unique(real_cell)) {
      rows <- which(real_cell == cell)
      recipients <- which(synthetic_cell == cell)
      if (length(rows) < MODEL_MIN_PATIENTS || !length(recipients)) next
      pooled <- colMeans(present[rows, rare, drop = FALSE])
      probability[recipients, rare] <- matrix(rep(pooled, each = length(recipients)),
        length(recipients), length(rare))
    }
  }

  selected <- matrix(FALSE, N, J)
  if (K >= 2L) {
    observed <- present[, modelled, drop = FALSE]
    u <- (1 - real_probability) * observed + matrix(runif(nrow(real) * K), nrow(real), K) *
      ifelse(observed, real_probability, 1 - real_probability)
    Z <- qnorm(u)
    Z[] <- pmax(-6, pmin(6, Z))
    R <- suppressWarnings(cor(Z))
    R[!is.finite(R)] <- 0
    diag(R) <- 1
    R <- 0.5 * R + 0.5 * diag(K)
    eig <- eigen(R, symmetric = TRUE)
    R <- cov2cor(tcrossprod(sweep(eig$vectors, 2L, sqrt(pmax(eig$values, 1e-3)), "*")))
    z <- matrix(rnorm(N * K), N, K) %*% chol(R)
    selected[, modelled] <- pnorm(z) > 1 - probability[, modelled, drop = FALSE]
  } else if (K == 1L) {
    selected[, modelled] <- runif(N) < probability[, modelled]
  }
  if (length(rare)) selected[, rare] <- matrix(runif(N * length(rare)), N, length(rare)) <
    probability[, rare, drop = FALSE]

  result <- vector("list", N)
  for (i in which(totals > 0)) {
    active <- which(selected[i, ])
    if (length(active) > totals[i]) {
      active <- active[order(-probability[i, active], active)[seq_len(totals[i])]]
    }
    if (!length(active)) active <- which.max(probability[i, ])
    counts <- rep.int(1L, length(active))
    remaining <- totals[i] - length(active)
    if (remaining > 0) {
      log_weight <- log(keys$weight[active]) + rnorm(length(active), 0, keys$tau[active])
      counts <- counts + as.vector(rmultinom(1L, remaining, exp(log_weight - max(log_weight))))
    }
    assignable <- is.na(singleton[active]) | singleton[active] != exclude[i]
    if (!all(assignable)) {
      lost <- sum(counts[!assignable])
      active <- active[assignable]
      counts <- counts[assignable]
      if (length(active)) {
        largest <- which.max(counts)
        counts[largest] <- counts[largest] + lost
      } else {
        # With no surviving selected key, use the most probable key that can supply metadata.
        available <- which(is.na(singleton) | singleton != exclude[i])
        model_check(length(available) > 0L)
        active <- available[which.max(probability[i, available])]
        counts <- as.integer(totals[i])
      }
    }
    donor <- vapply(active, function(j) {
      candidates <- pools[[j]]
      candidates <- candidates[groups$patient_id[candidates] != exclude[i]]
      model_check(length(candidates) > 0L)
      candidates[sample.int(length(candidates), 1L)]
    }, integer(1))
    result[[i]] <- tibble::tibble(pidx = rep.int(as.integer(i), length(active)),
      patient_id = groups$patient_id[donor], itemid = groups$itemid[donor],
      numeric_value = groups$numeric_value[donor], size = as.integer(groups$size[donor]),
      start = as.integer(groups$start[donor]), count = as.integer(counts), extra = 0L)
  }
  result <- bind_rows(empty, result)
  summed <- numeric(N)
  if (nrow(result)) {
    by_patient <- rowsum(result$count, result$pidx, reorder = FALSE)
    summed[as.integer(rownames(by_patient))] <- by_patient[, 1L]
  }
  donor <- match(result$start, groups$start)
  model_check(identical(names(result), names(empty)) && !anyNA(result) &&
    is.integer(result$pidx) && is.character(result$patient_id) && is.logical(result$numeric_value) &&
    is.integer(result$size) && is.integer(result$start) && is.integer(result$count) &&
    is.integer(result$extra) && all(result$pidx >= 1L & result$pidx <= N) &&
    all(result$count >= 1L) && all(result$extra == 0L) && all(summed == totals) &&
    !anyDuplicated(result[c("pidx", "itemid", "numeric_value")]) && !anyNA(donor) &&
    all(result$patient_id != exclude[result$pidx]) &&
    all(result$patient_id == groups$patient_id[donor]) && all(result$itemid == groups$itemid[donor]) &&
    all(result$numeric_value == groups$numeric_value[donor]) && all(result$size == groups$size[donor]))
  result
}
