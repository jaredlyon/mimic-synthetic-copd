# Whole-panel schedule blending after the synthetic patient table is final.
# Five profile-matched real panels contribute equal shares to each patient's fixed lab total.
# Metadata comes only from those five donors; the profile donor is never eligible.
# Sourced by stage1.R after CATEGORICAL, COUNTS and PROFILE; uses the caller's RNG.

BLEND_DONORS <- 5L

blend_panels <- function(syn_pat, inst_pt, groups, totals, exclude) {
  group_cols <- c("patient_id", "itemid", "numeric_value", "size", "start")
  output_cols <- c("pidx", group_cols, "count", "extra")
  n <- nrow(syn_pat)
  if (!all(PROFILE %in% names(syn_pat)) || !all(c("orig_pid", PROFILE) %in% names(inst_pt)) ||
      !all(group_cols %in% names(groups)) || length(totals) != n || length(exclude) != n ||
      !is.numeric(totals) || anyNA(totals) || any(!is.finite(totals)) ||
      any(totals < 0 | totals > .Machine$integer.max | totals != floor(totals)) ||
      !is.character(exclude) || anyNA(exclude)) stop("Panel builder self-check failed")
  if (!is.character(inst_pt$orig_pid) || anyNA(inst_pt$orig_pid) || anyDuplicated(inst_pt$orig_pid) ||
      anyNA(syn_pat[PROFILE]) || anyNA(inst_pt[PROFILE]) ||
      !all(vapply(syn_pat[COUNTS], is.numeric, logical(1))) ||
      !all(vapply(inst_pt[COUNTS], is.numeric, logical(1))) ||
      !is.character(groups$patient_id) || !is.logical(groups$numeric_value) || anyNA(groups[group_cols]) ||
      !is.numeric(groups$size) || !is.numeric(groups$start)) stop("Panel builder self-check failed")
  if (any(!is.finite(as.matrix(syn_pat[COUNTS]))) || any(as.matrix(syn_pat[COUNTS]) < 0) ||
      any(!is.finite(as.matrix(inst_pt[COUNTS]))) || any(as.matrix(inst_pt[COUNTS]) < 0) ||
      any(syn_pat$n_labs != totals) ||
      any(!is.finite(groups$size) | groups$size < 1 | groups$size > .Machine$integer.max |
        groups$size != floor(groups$size)) ||
      any(!is.finite(groups$start) | groups$start < 1 | groups$start > .Machine$integer.max |
        groups$start != floor(groups$start)) ||
      anyDuplicated(groups[c("patient_id", "itemid", "numeric_value")])) stop("Panel builder self-check failed")

  eligible <- inst_pt[inst_pt$n_labs > 0 & inst_pt$orig_pid %in% groups$patient_id, c("orig_pid", PROFILE)]
  if (nrow(eligible) < BLEND_DONORS + 1L) stop("Panel builder self-check failed")
  keys <- dplyr::distinct(groups, itemid, numeric_value)
  keys$blend_key <- seq_len(nrow(keys))
  key_index <- dplyr::left_join(groups[c("itemid", "numeric_value")], keys,
    by = c("itemid", "numeric_value"))$blend_key
  donor_index <- match(groups$patient_id, eligible$orig_pid)
  available <- which(!is.na(donor_index))
  positions <- cbind(donor_index[available], key_index[available])
  shares <- matrix(0, nrow(eligible), nrow(keys))
  metadata <- matrix(0L, nrow(eligible), nrow(keys))
  shares[positions] <- groups$size[available]
  metadata[positions] <- available
  shares <- shares / rowSums(shares)

  scale <- vapply(eligible[COUNTS], function(x) sd(log1p(x)), numeric(1))
  scale[!is.finite(scale) | scale <= 0] <- 1
  rnum <- sweep(log1p(as.matrix(eligible[COUNTS])), 2, scale, `/`)
  qnum <- sweep(log1p(as.matrix(syn_pat[COUNTS])), 2, scale, `/`)
  categories <- lapply(eligible[CATEGORICAL], as.character)
  query_categories <- lapply(syn_pat[CATEGORICAL], as.character)
  allocated <- vector("list", n)
  chosen_groups <- vector("list", n)
  for (i in which(totals > 0)) {
    distance <- rowSums(abs(sweep(rnum, 2, qnum[i, ], `-`)))
    for (v in CATEGORICAL) distance <- distance + (categories[[v]] != query_categories[[v]][i])
    distance[eligible$orig_pid == exclude[i]] <- Inf
    boundary <- sort(distance, partial = BLEND_DONORS)[BLEND_DONORS]
    donors <- which(distance < boundary)
    tied <- which(distance == boundary)
    needed <- BLEND_DONORS - length(donors)
    donors <- c(donors, tied[sample.int(length(tied), needed)])
    if (length(donors) != BLEND_DONORS || any(!is.finite(distance[donors])) ||
        any(eligible$orig_pid[donors] == exclude[i])) stop("Panel builder self-check failed")

    # The whole-panel donor set is fixed before any lab key is allocated.
    blended <- colSums(shares[donors, , drop = FALSE]) / BLEND_DONORS
    counts <- as.integer(rmultinom(1L, totals[i], blended))
    present <- which(counts > 0L)
    rows <- integer(length(present))
    for (j in seq_along(present)) {
      candidates <- metadata[donors, present[j]]
      candidates <- candidates[candidates > 0L]
      rows[j] <- candidates[sample.int(length(candidates), 1L, prob = groups$size[candidates])]
    }
    allocated[[i]] <- counts[present]
    chosen_groups[[i]] <- rows
  }

  rows <- as.integer(unlist(chosen_groups, use.names = FALSE))
  result <- tibble::tibble(pidx = as.integer(rep.int(seq_len(n), lengths(allocated))),
    patient_id = groups$patient_id[rows], itemid = groups$itemid[rows],
    numeric_value = groups$numeric_value[rows], size = as.integer(groups$size[rows]),
    start = as.integer(groups$start[rows]), count = as.integer(unlist(allocated, use.names = FALSE)),
    extra = integer(length(rows)))
  observed <- numeric(n)
  if (nrow(result)) {
    summed <- rowsum(result$count, result$pidx, reorder = FALSE)
    observed[as.integer(rownames(summed))] <- summed[, 1L]
  }
  if (!identical(names(result), output_cols) ||
      !all(vapply(result[c("pidx", "size", "start", "count", "extra")], is.integer, logical(1))) ||
      !is.character(result$patient_id) || !is.logical(result$numeric_value) || anyNA(result) ||
      any(result$count < 1L) || any(result$extra != 0L) || any(observed != totals) ||
      any(result$patient_id == exclude[result$pidx]) ||
      anyDuplicated(result[c("pidx", "itemid", "numeric_value")]) ||
      any(result$size != groups$size[rows] | result$start != groups$start[rows]) ||
      any(result$patient_id != groups$patient_id[rows])) stop("Panel builder self-check failed")
  result
}
