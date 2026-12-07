################################################################################
# ARM B for Dr. Behseta: NONPARAMETRIC TREE-BASED (CART) SYNTHETIC COPD DATA GENERATOR
#
# Purpose:
#   Generate a larger synthetic COPD cohort from the de-identified data using
#   sequential classification and regression trees with terminal-node donor
#   sampling. This is the nonparametric counterpart to Arm A.
#
# Core idea (Reiter 2005; Nowok, Raab & Dibben 2016, synthpop):
#   Variables are synthesized one at a time in a clinically meaningful order.
#   For variable Y_j, a CART model is fit on the ALREADY SYNTHESIZED predecessors
#   Y_1..Y_{j-1} using the source data. A synthetic record is then dropped down
#   the fitted tree, and its value for Y_j is drawn at random, with replacement,
#   from the SOURCE values that landed in the same terminal node.
#
#     demographics -> insurance/context -> COPD -> utilization -> death -> labs
#
#   Relative to Arm A this buys:
#     - automatic detection of interactions and nonlinearity (no link function,
#       no distributional assumption, no manually specified interaction terms)
#     - natural handling of skew, zero inflation, multimodality and bounded
#       supports, because draws are real source values, not parametric draws
#     - conditional distributions rather than conditional means
#
#   And it costs:
#     - donor sampling reuses observed values verbatim, so replication of source
#       records must be measured, not assumed away. This script therefore
#       enforces a minimum terminal-node size (aligned with the k = 5 policy of
#       the upstream Safe Harbor pipeline), optionally smooths continuous draws,
#       and reports replication and nearest-neighbor diagnostics explicitly.
#
# Inputs (same contract as Arm A):
#   02_patient_summary_baseline.csv
#   04_baseline_deidentified_release.csv
#
# Outputs:
#   synthetic_B_cart_patients.csv
#   synthetic_B_cart_labevents.csv
#   validation_B_distribution_categorical.csv
#   validation_B_distribution_numeric.csv
#   validation_B_regression_coefficients_long.csv
#   validation_B_regression_coefficients_comparison.csv
#   validation_B_correlation_summary.csv
#   validation_B_source_correlation_matrix.csv
#   validation_B_synthetic_correlation_matrix.csv
#   validation_B_privacy_noncopying.csv
#   validation_B_tree_diagnostics.csv
#   validation_B_donor_node_sizes.csv
#   validation_B_pmse_utility.csv
#   figures_source_vs_synthetic/*.png|pdf
#
# Notes:
#   - This is Arm B only. It reads the same two input files as Arm A and writes
#     to its own output directory. It does not depend on Arm A having been run.
#   - Repeated-measures structure is preserved the same way as Arm A: patient
#     profiles are synthesized first, then a synthetic lab-event count is drawn
#     per patient, then event-level rows are synthesized conditional on the
#     synthetic patient profile.
#
# Revision (group review, Oct 2026):
#   - Multi-class targets (priority, flag, valueuom) with a many-level factor
#     predictor (itemid): rpart searches every subset of the levels for those,
#     2^(L-1) candidate splits, so the original run never finished. Such
#     predictors are now replaced, for that one tree, by a numeric score that
#     orders levels by their modal target class (then its share), so levels
#     with the same typical outcome sit next to each other and splits are
#     linear-time ranges. See MAX_EXHAUSTIVE_LEVELS. Two-class and regression
#     trees are unchanged: rpart already orders levels optimally there.
#   - empty donor pools (all-missing numeric target) no longer crash.
#   - a failed CART pMSE discriminator now reports NA instead of 0 (0 means
#     "indistinguishable", which a fit error is not).
################################################################################

# ---------------------------- USER SETTINGS ---------------------------------- #

# Usage examples:
#   Rscript arm_B_cart_tree_synthetic_copd.R \
#     /path/to/02_patient_summary_baseline.csv \
#     /path/to/04_baseline_deidentified_release.csv \
#     /path/to/synthetic_arm_B_outputs \
#     auto
#
# The fourth argument may be a number, or "auto" to generate 10 times the
# number of source patients. Environment variables with the same names below
# also work and are overridden by command-line arguments.

args <- commandArgs(trailingOnly = TRUE)

get_arg_or_env <- function(i, env_name, default = NA_character_) {
  if (length(args) >= i && nzchar(args[[i]])) return(args[[i]])
  Sys.getenv(env_name, unset = default)
}

BASE_PATH <- normalizePath(
  get_arg_or_env(5, "BASE_PATH", getwd()),
  mustWork = FALSE
)

INPUT_PATIENT_FILE <- normalizePath(
  get_arg_or_env(1, "INPUT_PATIENT_FILE", file.path(BASE_PATH, "02_patient_summary_baseline.csv")),
  mustWork = FALSE
)
INPUT_EVENT_FILE <- normalizePath(
  get_arg_or_env(2, "INPUT_EVENT_FILE", file.path(BASE_PATH, "04_baseline_deidentified_release.csv")),
  mustWork = FALSE
)

OUTPUT_DIR <- normalizePath(
  get_arg_or_env(3, "OUTPUT_DIR", file.path(dirname(INPUT_PATIENT_FILE), "synthetic_arm_B_outputs")),
  mustWork = FALSE
)

SYNTHETIC_N_PATIENTS_SETTING <- get_arg_or_env(4, "SYNTHETIC_N_PATIENTS", "auto")
SEED <- as.integer(Sys.getenv("SEED", unset = "20260507"))

# --- Tree control -----------------------------------------------------------
# MIN_DONOR_NODE is the minimum number of SOURCE records allowed in a terminal
# node. It is the privacy knob of this arm: a synthetic value is always drawn
# from a pool of at least this many source records. Set to 5 to mirror the k = 5
# threshold enforced by the upstream Safe Harbor / re-identification pipeline.
MIN_DONOR_NODE <- as.integer(Sys.getenv("MIN_DONOR_NODE", unset = "5"))

# Complexity parameters. Smaller values grow deeper trees, which improves
# conditional fidelity but shrinks donor pools and raises replication risk.
#
# IMPORTANT, and easy to get wrong. Classification and regression trees need
# DIFFERENT cp settings here, because rpart scales cp against the risk measure
# of the fitting method:
#
#   method = "anova": risk is the residual sum of squares, which strictly
#     decreases at every split, so a small positive cp behaves as expected and
#     usefully stops the tree once splits stop explaining variance.
#
#   method = "class": risk is MISCLASSIFICATION. If the modal class is the same
#     in every subgroup, no split reduces misclassification, the relative error
#     stays at exactly 1, and rpart prunes the tree back to its root for ANY
#     cp >= 0 -- including cp = 0 and cp = 1e-8. The variable is then drawn from
#     its marginal distribution and the association we are trying to preserve is
#     silently destroyed, with no error and no warning.
#
#     This is a common failure mode for a categorical outcome with a dominant
#     class, which describes most of the variables in this cohort. The fix is a
#     NEGATIVE cp, so growth is bounded by MIN_DONOR_NODE and TREE_MAXDEPTH
#     rather than by a purity gain that misclassification cannot register.
#     Tree collapse is reported per variable in validation_B_tree_diagnostics.csv.
TREE_CP_CLASS <- as.numeric(Sys.getenv("TREE_CP_CLASS", unset = "-1"))
TREE_CP_REG   <- as.numeric(Sys.getenv("TREE_CP_REG", unset = "1e-5"))
TREE_MAXDEPTH <- as.integer(Sys.getenv("TREE_MAXDEPTH", unset = "12"))
# Multi-class trees with a factor predictor of more levels than this score the
# levels instead of letting rpart search all 2^(L-1) subsets (see Revision note).
MAX_EXHAUSTIVE_LEVELS <- as.integer(Sys.getenv("MAX_EXHAUSTIVE_LEVELS", unset = "12"))

# Kernel smoothing of continuous donor draws (synthpop's "smooth" option).
# Recommended TRUE for genuinely continuous variables such as lab values, since
# it prevents verbatim reproduction of source measurements. Counts are left
# unsmoothed by default so that the integer count distribution is preserved.
SMOOTH_CONTINUOUS <- tolower(Sys.getenv("SMOOTH_CONTINUOUS", unset = "TRUE")) %in% c("true", "t", "1", "yes", "y")
SMOOTH_COUNTS     <- tolower(Sys.getenv("SMOOTH_COUNTS", unset = "FALSE")) %in% c("true", "t", "1", "yes", "y")
SMOOTH_BW_SCALE   <- as.numeric(Sys.getenv("SMOOTH_BW_SCALE", unset = "1.0"))

# --- Event-level control ----------------------------------------------------
GENERATE_EVENT_LEVEL <- tolower(Sys.getenv("GENERATE_EVENT_LEVEL", unset = "TRUE")) %in% c("true", "t", "1", "yes", "y")
MAX_SYNTHETIC_EVENT_ROWS <- suppressWarnings(as.numeric(Sys.getenv("MAX_SYNTHETIC_EVENT_ROWS", unset = "Inf")))

# Trees are fit on a subsample of the event table for tractability. Donor pools
# are drawn from that same subsample, so this also caps memory. Set to Inf to
# fit on all event rows.
EVENT_FIT_SAMPLE_N <- suppressWarnings(as.numeric(Sys.getenv("EVENT_FIT_SAMPLE_N", unset = "200000")))

# --- Reporting control ------------------------------------------------------
# Number of synthetic patients used for the nearest-neighbor distance
# computation, which is O(n_syn * n_source).
NN_EVAL_N <- as.integer(Sys.getenv("NN_EVAL_N", unset = "1000"))

# Report exact replicates rather than silently removing them. Set TRUE only if
# your governance review requires a zero-replication release; note that dropping
# replicates is itself a disclosure-relevant operation and must be logged.
DROP_EXACT_REPLICATES <- tolower(Sys.getenv("DROP_EXACT_REPLICATES", unset = "FALSE")) %in% c("true", "t", "1", "yes", "y")

MAKE_FIGURES <- tolower(Sys.getenv("MAKE_FIGURES", unset = "TRUE")) %in% c("true", "t", "1", "yes", "y")

if (!file.exists(INPUT_PATIENT_FILE)) stop("INPUT_PATIENT_FILE not found: ", INPUT_PATIENT_FILE)
if (!file.exists(INPUT_EVENT_FILE)) stop("INPUT_EVENT_FILE not found: ", INPUT_EVENT_FILE)
if (!is.finite(MIN_DONOR_NODE) || MIN_DONOR_NODE < 2) stop("MIN_DONOR_NODE must be an integer >= 2.")

# ---------------------------- PACKAGE SETUP ---------------------------------- #

required_packages <- c(
  "dplyr", "tidyr", "readr", "tibble", "stringr", "purrr",
  "rpart", "partykit", "pROC"
)

figure_packages <- c("ggplot2", "patchwork", "forcats", "scales")

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

install_if_missing(required_packages)
if (MAKE_FIGURES) install_if_missing(figure_packages)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(purrr)
  library(rpart)
  library(pROC)
})

# partykit gives exact terminal-node assignment for new data. If it is not
# available the script falls back to fitted-value signature matching, which is
# equivalent except in the rare case of two leaves sharing an identical fitted
# value, where donor pools are merged (conservative for privacy).
HAVE_PARTYKIT <- requireNamespace("partykit", quietly = TRUE)
if (!HAVE_PARTYKIT) {
  message("partykit not available. Falling back to fitted-value leaf matching.")
}

set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------- SHARED HELPERS --------------------------------- #
# These mirror Arm A so that the two arms are compared on identical
# recodings of the source data.

clean_chr <- function(x) {
  x <- as.character(x)
  x[is.na(x) | stringr::str_trim(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"
  x
}

make_age_group_k5 <- function(age_band_public) {
  x <- clean_chr(age_band_public)
  dplyr::case_when(
    x %in% c("18-44", "0-17", "30-39", "40-49") ~ "Under 50",
    x %in% c("45-64", "50-59", "60-69", "65-79", "70-79") ~ "50-79",
    x %in% c("80-89", "90+", "80+", "90") ~ "80+",
    TRUE ~ "Unknown"
  )
}

normalize_yes_no <- function(x) {
  x <- tolower(clean_chr(x))
  dplyr::case_when(
    x %in% c("yes", "y", "1", "true", "t", "positive") ~ "Yes",
    x %in% c("no", "n", "0", "false", "f", "negative") ~ "No",
    TRUE ~ "Unknown"
  )
}

safe_auc <- function(y, p) {
  y <- normalize_yes_no(y)
  if (length(unique(y[y != "Unknown"])) < 2) return(NA_real_)
  y_bin <- ifelse(y == "Yes", 1, 0)
  as.numeric(tryCatch(pROC::auc(y_bin, p, quiet = TRUE), error = function(e) NA_real_))
}

js_divergence_numeric <- function(x, y, bins = 30) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  if (length(x) < 5 || length(y) < 5) return(NA_real_)

  rng <- range(c(x, y), na.rm = TRUE)
  if (!all(is.finite(rng)) || rng[1] == rng[2]) return(0)

  brks <- seq(rng[1], rng[2], length.out = bins + 1)
  hx <- hist(x, breaks = brks, plot = FALSE)$counts
  hy <- hist(y, breaks = brks, plot = FALSE)$counts

  px <- hx / sum(hx)
  py <- hy / sum(hy)
  m <- 0.5 * (px + py)

  kld <- function(p, q) {
    idx <- p > 0 & q > 0
    sum(p[idx] * log2(p[idx] / q[idx]))
  }

  0.5 * kld(px, m) + 0.5 * kld(py, m)
}

# Mixed-type nearest-neighbor distance for non-copying evaluation.
# Categorical mismatch = 1, numeric scaled absolute difference.
mixed_distance_to_source <- function(syn_df, src_df, vars, max_syn_eval = 1000) {
  set.seed(SEED + 99)

  syn_eval <- syn_df
  if (nrow(syn_eval) > max_syn_eval) {
    syn_eval <- syn_eval[sample(seq_len(nrow(syn_eval)), max_syn_eval), , drop = FALSE]
  }

  src_eval <- src_df

  numeric_vars <- vars[vapply(src_eval[vars], is.numeric, logical(1))]
  cat_vars <- setdiff(vars, numeric_vars)

  src_scaled <- src_eval
  syn_scaled <- syn_eval

  for (v in numeric_vars) {
    s <- sd(src_eval[[v]], na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    src_scaled[[v]] <- src_eval[[v]] / s
    syn_scaled[[v]] <- syn_eval[[v]] / s
  }

  nn <- numeric(nrow(syn_scaled))

  for (i in seq_len(nrow(syn_scaled))) {
    d <- rep(0, nrow(src_scaled))
    for (v in numeric_vars) {
      d <- d + abs(src_scaled[[v]] - syn_scaled[[v]][i])
    }
    for (v in cat_vars) {
      d <- d + as.numeric(clean_chr(src_scaled[[v]]) != clean_chr(syn_scaled[[v]][i]))
    }
    nn[i] <- min(d, na.rm = TRUE)
  }

  nn
}

# ============================================================================ #
#                   ARM B ENGINE: CART WITH DONOR SAMPLING                     #
# ============================================================================ #
#
# fit_cart_synthesizer() returns a list with:
#   $sample(newdata)  function mapping a synthetic data frame with the required
#                     predictor columns to a vector of drawn values
#   $diagnostics      one-row tibble describing the fitted tree
#   $node_sizes       tibble of terminal-node donor pool sizes
#
# The sampling rule is: assign the synthetic record to a terminal node, then
# draw uniformly with replacement from the source values in that node.

# Align a synthetic predictor column to the factor levels seen in training.
# Unseen levels become NA, which routes the record to the global donor pool.
align_to_training <- function(newdata, train_levels) {
  for (v in names(train_levels)) {
    lv <- train_levels[[v]]
    if (is.null(lv)) {
      newdata[[v]] <- suppressWarnings(as.numeric(newdata[[v]]))
    } else if (is.numeric(lv)) {
      # Level score (see fit_cart_synthesizer); unseen levels become NA.
      newdata[[v]] <- unname(lv[clean_chr(newdata[[v]])])
    } else {
      x <- clean_chr(newdata[[v]])
      x[!(x %in% lv)] <- NA_character_
      newdata[[v]] <- factor(x, levels = lv)
    }
  }
  newdata
}

# Terminal-node identifier for a fitted rpart object, computed the same way for
# training and synthetic data so the two are directly comparable.
make_leaf_assigner <- function(fit, is_classification) {
  if (HAVE_PARTYKIT) {
    party_fit <- tryCatch(partykit::as.party(fit), error = function(e) NULL)
    if (!is.null(party_fit)) {
      return(function(nd) {
        out <- tryCatch(
          as.character(predict(party_fit, newdata = nd, type = "node")),
          error = function(e) rep(NA_character_, nrow(nd))
        )
        out[is.na(out)] <- "__GLOBAL__"
        out
      })
    }
  }

  # Fallback: leaves are identified by their fitted value signature.
  function(nd) {
    sig <- tryCatch({
      if (is_classification) {
        p <- predict(fit, newdata = nd, type = "prob")
        apply(round(p, 10), 1, paste, collapse = "|")
      } else {
        as.character(round(predict(fit, newdata = nd), 10))
      }
    }, error = function(e) rep(NA_character_, nrow(nd)))
    sig[is.na(sig)] <- "__GLOBAL__"
    sig
  }
}

# Gaussian kernel smoothing of donor draws, bounded to the source support.
smooth_draws <- function(x, donor_pool, lower, upper, bw_scale = 1) {
  pool <- donor_pool[is.finite(donor_pool)]
  if (length(pool) < 3) return(x)
  bw <- suppressWarnings(stats::bw.nrd0(pool)) * bw_scale
  if (!is.finite(bw) || bw <= 0) return(x)
  out <- x + stats::rnorm(length(x), mean = 0, sd = bw)
  pmin(pmax(out, lower), upper)
}

fit_cart_synthesizer <- function(train_df,
                                 target,
                                 predictors = character(0),
                                 var_type = c("categorical", "numeric"),
                                 minbucket = MIN_DONOR_NODE,
                                 cp = NULL,
                                 maxdepth = TREE_MAXDEPTH,
                                 smooth = FALSE,
                                 integer_out = FALSE,
                                 label = target) {

  var_type <- match.arg(var_type)
  is_classification <- identical(var_type, "categorical")

  # See the TREE_CP_CLASS / TREE_CP_REG note in USER SETTINGS for why these
  # differ. Passing an explicit cp overrides the defaults.
  if (is.null(cp)) cp <- if (is_classification) TREE_CP_CLASS else TREE_CP_REG

  # ---- assemble training frame --------------------------------------------
  dat <- train_df[, unique(c(target, predictors)), drop = FALSE]

  if (is_classification) {
    dat[[target]] <- clean_chr(dat[[target]])
  } else {
    dat[[target]] <- suppressWarnings(as.numeric(dat[[target]]))
  }

  n_target_classes <- if (is_classification) length(unique(dat[[target]])) else 0L
  train_levels <- list()
  for (p in predictors) {
    if (is.numeric(train_df[[p]])) {
      dat[[p]] <- suppressWarnings(as.numeric(dat[[p]]))
      train_levels[[p]] <- NULL
    } else {
      v <- clean_chr(dat[[p]])
      lv <- sort(unique(v))
      if (n_target_classes > 2 && length(lv) > MAX_EXHAUSTIVE_LEVELS) {
        tab <- table(factor(v, levels = lv), dat[[target]])
        modal <- colnames(tab)[max.col(tab, ties.method = "first")]
        share <- apply(prop.table(tab, 1), 1, max)
        score <- setNames(seq_along(lv), lv[order(modal, -share, lv)])
        dat[[p]] <- unname(score[v])
        train_levels[[p]] <- score
      } else {
        dat[[p]] <- factor(v, levels = lv)
        train_levels[[p]] <- lv
      }
    }
  }

  dat <- dat[!is.na(dat[[target]]), , drop = FALSE]
  global_pool <- dat[[target]]

  lower <- if (is_classification) NA else suppressWarnings(min(global_pool, na.rm = TRUE))
  upper <- if (is_classification) NA else suppressWarnings(max(global_pool, na.rm = TRUE))

  # ---- degenerate cases: unconditional bootstrap ---------------------------
  n_distinct_target <- length(unique(global_pool))
  can_fit <- length(predictors) > 0 &&
    nrow(dat) >= 2 * minbucket &&
    n_distinct_target > 1

  finalize_numeric <- function(v, pool) {
    if (smooth) v <- smooth_draws(v, pool, lower, upper, SMOOTH_BW_SCALE)
    if (integer_out) v <- pmax(as.integer(round(v)), 0L)
    v
  }

  if (!can_fit) {
    sample_fun <- function(nd) {
      if (length(global_pool) == 0) return(rep(if (is_classification) "Unknown" else NA_real_, nrow(nd)))
      idx <- sample.int(length(global_pool), size = nrow(nd), replace = TRUE)
      v <- global_pool[idx]
      if (!is_classification) v <- finalize_numeric(v, global_pool)
      v
    }
    return(list(
      sample = sample_fun,
      diagnostics = tibble::tibble(
        variable = label,
        predictors = paste(predictors, collapse = " + "),
        var_type = var_type,
        model = "unconditional_bootstrap",
        n_training_rows = nrow(dat),
        n_terminal_nodes = NA_integer_,
        min_node_size = NA_integer_,
        median_node_size = NA_real_,
        smoothed = smooth
      ),
      node_sizes = tibble::tibble(variable = label, node = "__GLOBAL__", n_donors = nrow(dat))
    ))
  }

  # ---- fit tree ------------------------------------------------------------
  form <- stats::as.formula(paste0("`", target, "` ~ ", paste0("`", predictors, "`", collapse = " + ")))

  fit <- tryCatch(
    rpart::rpart(
      form,
      data = dat,
      method = if (is_classification) "class" else "anova",
      control = rpart::rpart.control(
        minbucket = minbucket,
        minsplit = max(2L * minbucket, 20L),
        cp = cp,
        maxdepth = maxdepth,
        xval = 0,
        maxsurrogate = 3,
        usesurrogate = 2
      )
    ),
    error = function(e) NULL
  )

  if (is.null(fit) || nrow(fit$frame) <= 1) {
    # Tree collapsed to a root. Fall back to the unconditional pool.
    sample_fun <- function(nd) {
      idx <- sample.int(length(global_pool), size = nrow(nd), replace = TRUE)
      v <- global_pool[idx]
      if (!is_classification) v <- finalize_numeric(v, global_pool)
      v
    }
    return(list(
      sample = sample_fun,
      diagnostics = tibble::tibble(
        variable = label,
        predictors = paste(predictors, collapse = " + "),
        var_type = var_type,
        model = "root_only_bootstrap",
        n_training_rows = nrow(dat),
        n_terminal_nodes = 1L,
        min_node_size = nrow(dat),
        median_node_size = as.numeric(nrow(dat)),
        smoothed = smooth
      ),
      node_sizes = tibble::tibble(variable = label, node = "__GLOBAL__", n_donors = nrow(dat))
    ))
  }

  leaf_of <- make_leaf_assigner(fit, is_classification)

  # ---- build donor pools from the training data ----------------------------
  train_leaf <- leaf_of(dat)
  donors <- split(dat[[target]], train_leaf)

  # Safety net: any node that somehow fell below the floor is merged into the
  # global pool rather than used as a small donor set.
  too_small <- names(donors)[vapply(donors, length, integer(1)) < minbucket]
  for (nm in too_small) donors[[nm]] <- NULL

  node_sizes <- tibble::tibble(
    variable = label,
    node = names(donors),
    n_donors = vapply(donors, length, integer(1))
  )

  # ---- sampler -------------------------------------------------------------
  sample_fun <- function(nd) {
    nd <- align_to_training(nd, train_levels)
    lf <- leaf_of(nd)

    n <- length(lf)
    out <- if (is_classification) character(n) else numeric(n)

    for (node in unique(lf)) {
      idx <- which(lf == node)
      pool <- donors[[node]]
      if (is.null(pool) || length(pool) < minbucket) pool <- global_pool
      drawn <- pool[sample.int(length(pool), size = length(idx), replace = TRUE)]
      if (!is_classification) drawn <- finalize_numeric(drawn, pool)
      out[idx] <- drawn
    }

    out
  }

  list(
    sample = sample_fun,
    diagnostics = tibble::tibble(
      variable = label,
      predictors = paste(predictors, collapse = " + "),
      var_type = var_type,
      model = "cart_donor_sampling",
      n_training_rows = nrow(dat),
      n_terminal_nodes = length(donors),
      min_node_size = min(node_sizes$n_donors),
      median_node_size = median(node_sizes$n_donors),
      smoothed = smooth
    ),
    node_sizes = node_sizes
  )
}

# Convenience wrapper: fit, draw, and accumulate diagnostics in one step.
tree_registry <- list()
node_registry <- list()

synthesize_column <- function(train_df, syn_df, target, predictors, var_type,
                              smooth = FALSE, integer_out = FALSE, label = target) {
  message("  synthesizing ", label,
          if (length(predictors)) paste0(" | ", paste(predictors, collapse = ", ")) else " (marginal)")

  synth <- fit_cart_synthesizer(
    train_df = train_df,
    target = target,
    predictors = predictors,
    var_type = var_type,
    smooth = smooth,
    integer_out = integer_out,
    label = label
  )

  # A tree that collapses to its root despite having predictors means the
  # variable was drawn from its MARGINAL distribution and every association with
  # its predecessors was lost. That is a fidelity failure, and it is silent
  # unless we say so here.
  if (length(predictors) > 0 &&
      synth$diagnostics$model[1] %in% c("root_only_bootstrap", "unconditional_bootstrap")) {
    warning("Tree for '", label, "' collapsed to its root. ",
            "This variable was synthesized from its marginal distribution and is ",
            "INDEPENDENT of (", paste(predictors, collapse = ", "), ") in the synthetic file. ",
            "Check TREE_CP_CLASS / MIN_DONOR_NODE, or drop the variable from downstream ",
            "association analyses.", call. = FALSE, immediate. = TRUE)
  }

  tree_registry[[label]] <<- synth$diagnostics
  node_registry[[label]] <<- synth$node_sizes

  synth$sample(syn_df)
}

# ============================================================================ #
#                             READ INPUT FILES                                 #
# ============================================================================ #

patient_df <- readr::read_csv(INPUT_PATIENT_FILE, show_col_types = FALSE) %>%
  dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>%
  dplyr::mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public),
    race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse),
    insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown",
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    n_encounters = pmax(as.integer(round(suppressWarnings(as.numeric(n_encounters)))), 0L),
    n_labs = pmax(as.integer(round(suppressWarnings(as.numeric(n_labs)))), 0L),
    n_rows_patient = pmax(as.integer(round(suppressWarnings(as.numeric(n_rows_patient)))), 0L)
  )

if (tolower(SYNTHETIC_N_PATIENTS_SETTING) %in% c("auto", "10x", "tenx")) {
  SYNTHETIC_N_PATIENTS <- 10L * nrow(patient_df)
} else {
  SYNTHETIC_N_PATIENTS <- as.integer(SYNTHETIC_N_PATIENTS_SETTING)
}
if (!is.finite(SYNTHETIC_N_PATIENTS) || SYNTHETIC_N_PATIENTS <= 0) {
  stop("SYNTHETIC_N_PATIENTS must be a positive integer or 'auto'.")
}

event_df <- readr::read_csv(INPUT_EVENT_FILE, show_col_types = FALSE) %>%
  dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>%
  dplyr::mutate(
    gender_public = clean_chr(gender_public),
    age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public),
    race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse),
    insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown",
    copd_public = normalize_yes_no(copd_public),
    deceased_public = normalize_yes_no(deceased_public),
    itemid = clean_chr(itemid),
    fluid = if ("fluid" %in% names(.)) clean_chr(fluid) else "Unknown",
    category = if ("category" %in% names(.)) clean_chr(category) else "Unknown",
    priority = if ("priority" %in% names(.)) clean_chr(priority) else "Unknown",
    flag = if ("flag" %in% names(.)) clean_chr(flag) else "Unknown",
    valueuom = if ("valueuom" %in% names(.)) clean_chr(valueuom) else "Unknown",
    valuenum = suppressWarnings(as.numeric(valuenum)),
    ref_range_lower = if ("ref_range_lower" %in% names(.)) suppressWarnings(as.numeric(ref_range_lower)) else NA_real_,
    ref_range_upper = if ("ref_range_upper" %in% names(.)) suppressWarnings(as.numeric(ref_range_upper)) else NA_real_
  )

message("Arm B (CART) starting.")
message("Source patients: ", nrow(patient_df))
message("Source event rows: ", nrow(event_df))
message("Synthetic patients requested: ", SYNTHETIC_N_PATIENTS)
message("Minimum donor node size: ", MIN_DONOR_NODE,
        "  |  cp(class) = ", TREE_CP_CLASS,
        "  |  cp(reg) = ", TREE_CP_REG,
        "  |  maxdepth = ", TREE_MAXDEPTH)

# ============================================================================ #
#              SEQUENTIAL CART SYNTHESIS: PATIENT-LEVEL PROFILE                #
# ============================================================================ #
#
# Visit sequence, chosen to match Arm A so the arms are directly comparable:
#
#   gender -> age -> race -> insurance -> COPD -> encounters -> death -> labs
#
# Each variable is regressed on all variables already synthesized. The first
# variable has no predecessors and is drawn from its marginal distribution.

message("\n[1/3] Synthesizing patient-level profiles ...")

patient_train <- patient_df %>%
  dplyr::select(
    gender_public, age_group_k5, race_group_k5, insurance_group,
    copd_public, deceased_public, n_encounters, n_labs, n_rows_patient
  )

syn_pat <- tibble::tibble(
  synthetic_patient_id = sprintf("SYNPT_%07d", seq_len(SYNTHETIC_N_PATIENTS))
)

syn_pat$gender_public <- synthesize_column(
  patient_train, syn_pat, "gender_public",
  predictors = character(0), var_type = "categorical"
)

syn_pat$age_group_k5 <- synthesize_column(
  patient_train, syn_pat, "age_group_k5",
  predictors = c("gender_public"), var_type = "categorical"
)

syn_pat$race_group_k5 <- synthesize_column(
  patient_train, syn_pat, "race_group_k5",
  predictors = c("gender_public", "age_group_k5"), var_type = "categorical"
)

syn_pat$insurance_group <- synthesize_column(
  patient_train, syn_pat, "insurance_group",
  predictors = c("gender_public", "age_group_k5", "race_group_k5"), var_type = "categorical"
)

syn_pat$copd_public <- synthesize_column(
  patient_train, syn_pat, "copd_public",
  predictors = c("gender_public", "age_group_k5", "race_group_k5", "insurance_group"),
  var_type = "categorical"
)

# Encounters before death, matching Arm A: the death model may use utilization
# burden, so utilization must already exist in the synthetic record.
syn_pat$n_encounters <- synthesize_column(
  patient_train, syn_pat, "n_encounters",
  predictors = c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public"),
  var_type = "numeric", smooth = SMOOTH_COUNTS, integer_out = TRUE
)

syn_pat$deceased_public <- synthesize_column(
  patient_train, syn_pat, "deceased_public",
  predictors = c("gender_public", "age_group_k5", "race_group_k5", "insurance_group",
                 "copd_public", "n_encounters"),
  var_type = "categorical"
)

syn_pat$n_labs <- synthesize_column(
  patient_train, syn_pat, "n_labs",
  predictors = c("gender_public", "age_group_k5", "race_group_k5", "insurance_group",
                 "copd_public", "deceased_public", "n_encounters"),
  var_type = "numeric", smooth = SMOOTH_COUNTS, integer_out = TRUE
)

syn_pat$n_rows_patient <- synthesize_column(
  patient_train, syn_pat, "n_rows_patient",
  predictors = c("copd_public", "deceased_public", "n_encounters", "n_labs"),
  var_type = "numeric", smooth = SMOOTH_COUNTS, integer_out = TRUE
)

# n_rows_patient is a row count that cannot fall below the number of distinct
# lab events it contains. Enforce that structural constraint after synthesis.
syn_pat <- syn_pat %>%
  dplyr::mutate(n_rows_patient = pmax(n_rows_patient, n_labs))

# Banded count variables, for consistency with the Safe Harbor release and with
# the Arm A output schema.
syn_pat <- syn_pat %>%
  dplyr::mutate(
    n_encounters_band_synthetic = dplyr::case_when(
      n_encounters <= 1 ~ "0-1",
      n_encounters <= 10 ~ "2-10",
      n_encounters <= 50 ~ "11-50",
      TRUE ~ "51+"
    ),
    n_labs_band_synthetic = dplyr::case_when(
      n_labs <= 10 ~ "0-10",
      n_labs <= 100 ~ "11-100",
      n_labs <= 500 ~ "101-500",
      TRUE ~ "501+"
    )
  )

# --- optional replicate handling -------------------------------------------
profile_vars <- c(
  "gender_public", "age_group_k5", "race_group_k5", "insurance_group",
  "copd_public", "deceased_public", "n_encounters", "n_labs"
)

make_key <- function(df, vars) {
  df %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(vars), as.character)) %>%
    tidyr::unite("k", dplyr::all_of(vars), sep = "||", remove = FALSE) %>%
    dplyr::pull(k)
}

src_profile_keys <- make_key(patient_df, profile_vars)
syn_profile_keys <- make_key(syn_pat, profile_vars)
n_replicates_before <- sum(syn_profile_keys %in% src_profile_keys)

if (DROP_EXACT_REPLICATES && n_replicates_before > 0) {
  message("Dropping ", n_replicates_before, " synthetic records that exactly match a source profile.")
  syn_pat <- syn_pat[!(syn_profile_keys %in% src_profile_keys), , drop = FALSE]
}

readr::write_csv(syn_pat, file.path(OUTPUT_DIR, "synthetic_B_cart_patients.csv"))
message("Patient-level synthesis complete: ", nrow(syn_pat), " records.")

# ============================================================================ #
#            SEQUENTIAL CART SYNTHESIS: EVENT-LEVEL REPEATED MEASURES          #
# ============================================================================ #
#
# Repeated-measures structure is generated in two stages. The number of lab
# events per synthetic patient has already been drawn above (n_labs). Here we
# expand each synthetic patient into that many rows and synthesize the event
# attributes conditional on the synthetic patient profile, again by CART.
#
# Order: category -> fluid -> itemid -> priority -> flag -> valueuom ->
#        valuenum -> ref_range_lower -> ref_range_upper
#
# valuenum is drawn from the terminal node conditional on itemid, so each
# analyte keeps its own scale, shape and multimodality. This is the main
# advantage over a per-item Gaussian approximation.

if (GENERATE_EVENT_LEVEL) {

  message("\n[2/3] Synthesizing event-level repeated measures ...")

  total_events <- sum(syn_pat$n_labs, na.rm = TRUE)

  if (is.finite(MAX_SYNTHETIC_EVENT_ROWS) && total_events > MAX_SYNTHETIC_EVENT_ROWS) {
    scale_factor <- MAX_SYNTHETIC_EVENT_ROWS / total_events
    syn_pat_events <- syn_pat %>%
      dplyr::mutate(n_labs_for_events = rbinom(dplyr::n(), size = n_labs, prob = scale_factor))
  } else {
    syn_pat_events <- syn_pat %>% dplyr::mutate(n_labs_for_events = n_labs)
  }

  total_events_to_generate <- sum(syn_pat_events$n_labs_for_events, na.rm = TRUE)
  message("Synthetic event rows to generate: ", total_events_to_generate)

  # ---- training subsample for event trees ---------------------------------
  event_train <- event_df %>%
    dplyr::select(dplyr::any_of(c(
      "gender_public", "age_group_k5", "race_group_k5", "insurance_group",
      "copd_public", "deceased_public",
      "category", "fluid", "itemid", "priority", "flag", "valueuom",
      "valuenum", "ref_range_lower", "ref_range_upper"
    )))

  if (is.finite(EVENT_FIT_SAMPLE_N) && nrow(event_train) > EVENT_FIT_SAMPLE_N) {
    set.seed(SEED + 7)
    event_train <- event_train[sample(seq_len(nrow(event_train)), EVENT_FIT_SAMPLE_N), , drop = FALSE]
    message("Event trees fit on a random subsample of ", nrow(event_train), " rows.")
  }

  # ---- expand patients into event rows ------------------------------------
  event_skeleton <- syn_pat_events %>%
    dplyr::select(
      synthetic_patient_id, gender_public, age_group_k5, race_group_k5,
      insurance_group, copd_public, deceased_public, n_encounters, n_labs_for_events
    ) %>%
    dplyr::filter(n_labs_for_events > 0) %>%
    tidyr::uncount(weights = n_labs_for_events, .id = "synthetic_lab_index") %>%
    dplyr::mutate(synthetic_labevent_id = sprintf("SYNEVT_%010d", dplyr::row_number()))

  if (nrow(event_skeleton) == 0) {
    message("No synthetic event rows requested. Skipping event-level synthesis.")
    syn_events <- tibble::tibble()
  } else {

    event_skeleton$category <- synthesize_column(
      event_train, event_skeleton, "category",
      predictors = c("copd_public", "age_group_k5", "gender_public"),
      var_type = "categorical", label = "event_category"
    )

    event_skeleton$fluid <- synthesize_column(
      event_train, event_skeleton, "fluid",
      predictors = c("category", "copd_public"),
      var_type = "categorical", label = "event_fluid"
    )

    event_skeleton$itemid <- synthesize_column(
      event_train, event_skeleton, "itemid",
      predictors = c("category", "fluid", "copd_public", "age_group_k5"),
      var_type = "categorical", label = "event_itemid"
    )

    event_skeleton$priority <- synthesize_column(
      event_train, event_skeleton, "priority",
      predictors = c("itemid", "category", "copd_public"),
      var_type = "categorical", label = "event_priority"
    )

    event_skeleton$flag <- synthesize_column(
      event_train, event_skeleton, "flag",
      predictors = c("itemid", "category", "copd_public", "age_group_k5", "deceased_public"),
      var_type = "categorical", label = "event_flag"
    )

    event_skeleton$valueuom <- synthesize_column(
      event_train, event_skeleton, "valueuom",
      predictors = c("itemid", "category"),
      var_type = "categorical", label = "event_valueuom"
    )

    # Continuous lab values. Conditioning on flag as well as itemid lets the
    # tree separate in-range from out-of-range measurements, which is where the
    # clinically interesting mass of the distribution sits.
    event_skeleton$valuenum <- synthesize_column(
      event_train, event_skeleton, "valuenum",
      predictors = c("itemid", "category", "fluid", "flag", "copd_public", "age_group_k5"),
      var_type = "numeric", smooth = SMOOTH_CONTINUOUS, label = "event_valuenum"
    )

    event_skeleton$ref_range_lower <- synthesize_column(
      event_train, event_skeleton, "ref_range_lower",
      predictors = c("itemid", "valueuom"),
      var_type = "numeric", smooth = SMOOTH_CONTINUOUS, label = "event_ref_range_lower"
    )

    event_skeleton$ref_range_upper <- synthesize_column(
      event_train, event_skeleton, "ref_range_upper",
      predictors = c("itemid", "valueuom"),
      var_type = "numeric", smooth = SMOOTH_CONTINUOUS, label = "event_ref_range_upper"
    )

    # Structural repair: reference ranges must be ordered, and values must stay
    # inside the empirical support of the source variable.
    clamp_to_source <- function(x, src) {
      lo <- suppressWarnings(min(src, na.rm = TRUE))
      hi <- suppressWarnings(max(src, na.rm = TRUE))
      if (!is.finite(lo) || !is.finite(hi)) return(x)
      pmin(pmax(x, lo), hi)
    }

    syn_events <- event_skeleton %>%
      dplyr::mutate(
        valuenum = clamp_to_source(valuenum, event_df$valuenum),
        ref_range_lower = clamp_to_source(ref_range_lower, event_df$ref_range_lower),
        ref_range_upper = clamp_to_source(ref_range_upper, event_df$ref_range_upper)
      ) %>%
      dplyr::mutate(
        ref_swap = is.finite(ref_range_lower) & is.finite(ref_range_upper) & ref_range_lower > ref_range_upper,
        tmp_lower = ifelse(ref_swap, ref_range_upper, ref_range_lower),
        tmp_upper = ifelse(ref_swap, ref_range_lower, ref_range_upper),
        ref_range_lower = tmp_lower,
        ref_range_upper = tmp_upper
      ) %>%
      dplyr::select(-ref_swap, -tmp_lower, -tmp_upper) %>%
      dplyr::select(
        synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index,
        gender_public, age_group_k5, race_group_k5, insurance_group,
        copd_public, deceased_public, n_encounters,
        itemid, category, fluid, priority, flag, valueuom,
        valuenum, ref_range_lower, ref_range_upper
      )

    readr::write_csv(syn_events, file.path(OUTPUT_DIR, "synthetic_B_cart_labevents.csv"))
    message("Event-level synthesis complete: ", nrow(syn_events), " rows.")
  }

} else {
  syn_events <- tibble::tibble()
}

# ============================================================================ #
#                                 VALIDATION                                   #
# ============================================================================ #

message("\n[3/3] Running validation ...")

# ---------------------------- TREE DIAGNOSTICS ------------------------------ #
# These are Arm B specific. They document how hard each tree partitioned the
# source data and, crucially, how small the donor pools became. Small terminal
# nodes are the mechanism by which a tree-based synthesizer leaks.

tree_diagnostics <- dplyr::bind_rows(tree_registry)
donor_node_sizes <- dplyr::bind_rows(node_registry)

readr::write_csv(tree_diagnostics, file.path(OUTPUT_DIR, "validation_B_tree_diagnostics.csv"))
readr::write_csv(donor_node_sizes, file.path(OUTPUT_DIR, "validation_B_donor_node_sizes.csv"))

# ---------------------------- DISTRIBUTIONS --------------------------------- #

cat_vars <- c("gender_public", "age_group_k5", "race_group_k5", "insurance_group", "copd_public", "deceased_public")
num_vars <- c("n_encounters", "n_labs", "n_rows_patient")

dist_cat <- purrr::map_dfr(cat_vars, function(v) {
  src <- patient_df %>% dplyr::count(.data[[v]], name = "source_n") %>% dplyr::rename(level = 1)
  syn <- syn_pat %>% dplyr::count(.data[[v]], name = "synthetic_n") %>% dplyr::rename(level = 1)

  dplyr::full_join(src, syn, by = "level") %>%
    dplyr::mutate(
      variable = v,
      source_n = ifelse(is.na(source_n), 0, source_n),
      synthetic_n = ifelse(is.na(synthetic_n), 0, synthetic_n),
      source_pct = source_n / sum(source_n),
      synthetic_pct = synthetic_n / sum(synthetic_n),
      abs_pct_diff = abs(source_pct - synthetic_pct)
    ) %>%
    dplyr::select(variable, level, source_n, synthetic_n, source_pct, synthetic_pct, abs_pct_diff)
})

dist_num <- purrr::map_dfr(num_vars, function(v) {
  tibble::tibble(
    variable = v,
    source_mean = mean(patient_df[[v]], na.rm = TRUE),
    synthetic_mean = mean(syn_pat[[v]], na.rm = TRUE),
    source_sd = sd(patient_df[[v]], na.rm = TRUE),
    synthetic_sd = sd(syn_pat[[v]], na.rm = TRUE),
    source_median = median(patient_df[[v]], na.rm = TRUE),
    synthetic_median = median(syn_pat[[v]], na.rm = TRUE),
    mean_diff = synthetic_mean - source_mean,
    js_divergence = js_divergence_numeric(patient_df[[v]], syn_pat[[v]])
  )
})

readr::write_csv(dist_cat, file.path(OUTPUT_DIR, "validation_B_distribution_categorical.csv"))
readr::write_csv(dist_num, file.path(OUTPUT_DIR, "validation_B_distribution_numeric.csv"))

# ---------------------------- ANALYTIC FIDELITY ----------------------------- #
# The test that matters: does an analyst fitting the target model to the
# synthetic file reach the same substantive conclusion as one fitting it to the
# de-identified source? Identical specification to Arm A, so the two arms are
# scored on the same yardstick.

fit_copd_regression <- function(df) {
  dat <- df %>%
    dplyr::mutate(
      copd_binary = ifelse(copd_public == "Yes", 1, 0),
      gender_public = factor(gender_public),
      age_group_k5 = factor(age_group_k5),
      race_group_k5 = factor(race_group_k5),
      insurance_group = factor(insurance_group)
    )

  mod <- glm(
    copd_binary ~ gender_public + age_group_k5 + race_group_k5 + insurance_group + n_encounters + n_labs,
    data = dat,
    family = binomial()
  )

  pred <- predict(mod, type = "response")
  coefs <- as.data.frame(summary(mod)$coefficients)
  coefs$term <- rownames(coefs)
  rownames(coefs) <- NULL

  coefs %>%
    dplyr::rename(
      estimate = Estimate,
      std_error = `Std. Error`,
      statistic = `z value`,
      p_value = `Pr(>|z|)`
    ) %>%
    dplyr::mutate(
      odds_ratio = exp(estimate),
      ci_lower = exp(estimate - 1.96 * std_error),
      ci_upper = exp(estimate + 1.96 * std_error),
      auc = safe_auc(dat$copd_public, pred)
    )
}

source_reg <- fit_copd_regression(patient_df) %>% dplyr::mutate(dataset = "source_deidentified")
syn_reg <- fit_copd_regression(syn_pat) %>% dplyr::mutate(dataset = "synthetic_B_cart")

reg_out <- dplyr::bind_rows(source_reg, syn_reg) %>%
  dplyr::select(dataset, term, estimate, std_error, statistic, p_value,
                odds_ratio, ci_lower, ci_upper, auc)

# Confidence interval overlap (Karr et al. 2006) asks the question that actually
# matters for a release: would an analyst working from the synthetic file reach
# the same inference? The measure is symmetric, averaging the overlap relative
# to each interval's own width, so it is not inflated simply because the
# synthetic file is larger and its intervals correspondingly narrower.
# 1 is identical intervals, 0 is disjoint.
reg_compare <- source_reg %>%
  dplyr::select(term,
                source_estimate = estimate, source_or = odds_ratio,
                source_lo = ci_lower, source_hi = ci_upper,
                source_p = p_value) %>%
  dplyr::left_join(
    syn_reg %>% dplyr::select(term,
                              synthetic_estimate = estimate, synthetic_or = odds_ratio,
                              synthetic_lo = ci_lower, synthetic_hi = ci_upper,
                              synthetic_p = p_value),
    by = "term"
  ) %>%
  dplyr::mutate(
    estimate_difference = synthetic_estimate - source_estimate,
    or_ratio = synthetic_or / source_or,
    ci_overlap_width = pmax(0, pmin(source_hi, synthetic_hi) - pmax(source_lo, synthetic_lo)),
    ci_overlap = 0.5 * (ci_overlap_width / pmax(1e-12, source_hi - source_lo) +
                        ci_overlap_width / pmax(1e-12, synthetic_hi - synthetic_lo)),
    sign_agreement = sign(source_estimate) == sign(synthetic_estimate),
    significance_agreement = (source_p < 0.05) == (synthetic_p < 0.05)
  )

readr::write_csv(reg_out, file.path(OUTPUT_DIR, "validation_B_regression_coefficients_long.csv"))
readr::write_csv(reg_compare, file.path(OUTPUT_DIR, "validation_B_regression_coefficients_comparison.csv"))

# ---------------------------- CORRELATION ----------------------------------- #

corr_vars <- c("n_encounters", "n_labs", "n_rows_patient")
src_corr <- cor(patient_df[corr_vars], use = "pairwise.complete.obs")
syn_corr <- cor(syn_pat[corr_vars], use = "pairwise.complete.obs")
corr_diff <- syn_corr - src_corr

corr_summary <- tibble::tibble(
  metric = c("frobenius_norm_corr_difference", "max_abs_corr_difference"),
  value = c(
    sqrt(sum(corr_diff^2, na.rm = TRUE)),
    max(abs(corr_diff), na.rm = TRUE)
  )
)

readr::write_csv(as.data.frame(src_corr), file.path(OUTPUT_DIR, "validation_B_source_correlation_matrix.csv"))
readr::write_csv(as.data.frame(syn_corr), file.path(OUTPUT_DIR, "validation_B_synthetic_correlation_matrix.csv"))
readr::write_csv(corr_summary, file.path(OUTPUT_DIR, "validation_B_correlation_summary.csv"))

# ---------------------------- pMSE GENERAL UTILITY -------------------------- #
# Propensity-score mean squared error (Woo et al. 2009; Snoke et al. 2018).
# Stack the source and synthetic records, try to discriminate between them, and
# measure how far the fitted propensities depart from the mixing proportion c.
# A value near zero means the two files are hard to tell apart.
#
# Two discriminators are reported, because each fails in a different way:
#
#   logistic   main effects plus the count variables. Has a closed-form null
#              expectation, (k - 1)(1 - c)^2 c / n for k estimated parameters,
#              so the standardized ratio is available analytically. Blind to
#              interactions the model does not name.
#
#   CART       catches interactions the logistic model misses, but has no
#              closed-form null, so the null is obtained by permutation: shuffle
#              the source/synthetic labels, refit, and take the mean pMSE.
#              A ratio near 1 means the observed separability is no greater than
#              chance. This also avoids reporting a bare NA when the tree
#              refuses to split, which is itself the strongest possible result
#              rather than a missing one.
#
# The stack is balanced by design (c = 0.5). An unbalanced stack lets a
# discriminator score well by always predicting the larger file, which drives
# the tree to a root and makes the measure uninformative.

compute_pmse <- function(src, syn, vars, max_n_per_group = 5000, n_permutations = 20) {
  set.seed(SEED + 11)

  src_use <- src %>% dplyr::select(dplyr::all_of(vars))
  syn_use <- syn %>% dplyr::select(dplyr::all_of(vars))

  n_each <- min(nrow(src_use), nrow(syn_use), max_n_per_group)
  if (n_each < 20) {
    return(tibble::tibble(metric = "pmse_not_computed_insufficient_n", value = n_each))
  }

  src_use <- src_use[sample(seq_len(nrow(src_use)), n_each), , drop = FALSE]
  syn_use <- syn_use[sample(seq_len(nrow(syn_use)), n_each), , drop = FALSE]

  stacked <- dplyr::bind_rows(
    src_use %>% dplyr::mutate(is_synthetic = 0L),
    syn_use %>% dplyr::mutate(is_synthetic = 1L)
  ) %>%
    dplyr::mutate(dplyr::across(dplyr::where(is.character), ~ factor(clean_chr(.x))))

  n <- nrow(stacked)
  c_prop <- mean(stacked$is_synthetic)

  # ---- logistic discriminator ---------------------------------------------
  logit_fit <- tryCatch(
    glm(is_synthetic ~ ., data = stacked, family = binomial()),
    error = function(e) NULL
  )

  if (!is.null(logit_fit)) {
    p_logit <- as.numeric(predict(logit_fit, type = "response"))
    pmse_logit <- mean((p_logit - c_prop)^2)
    k_params <- length(stats::coef(logit_fit)[!is.na(stats::coef(logit_fit))])
    null_logit <- (k_params - 1) * (1 - c_prop)^2 * c_prop / n
    ratio_logit <- if (is.finite(null_logit) && null_logit > 0) pmse_logit / null_logit else NA_real_
  } else {
    pmse_logit <- NA_real_; null_logit <- NA_real_; ratio_logit <- NA_real_; k_params <- NA_real_
  }

  # ---- CART discriminator, permutation null --------------------------------
  fit_cart_disc <- function(dd) {
    m <- tryCatch(
      rpart::rpart(
        factor(is_synthetic) ~ .,
        data = dd,
        method = "class",
        control = rpart::rpart.control(minbucket = MIN_DONOR_NODE, cp = TREE_CP_CLASS,
                                       maxdepth = TREE_MAXDEPTH, xval = 0)
      ),
      error = function(e) NULL
    )
    if (is.null(m)) return(list(pmse = NA_real_, leaves = NA_integer_))
    if (nrow(m$frame) <= 1) return(list(pmse = 0, leaves = 1L))
    pr <- predict(m, type = "prob")
    p_hat <- if ("1" %in% colnames(pr)) pr[, "1"] else rep(c_prop, nrow(dd))
    list(pmse = mean((p_hat - c_prop)^2), leaves = sum(m$frame$var == "<leaf>"))
  }

  observed <- fit_cart_disc(stacked)

  perm_pmse <- vapply(seq_len(n_permutations), function(i) {
    dd <- stacked
    dd$is_synthetic <- sample(dd$is_synthetic)
    fit_cart_disc(dd)$pmse
  }, numeric(1))

  null_cart <- mean(perm_pmse, na.rm = TRUE)
  ratio_cart <- if (is.finite(null_cart) && null_cart > 0) observed$pmse / null_cart else NA_real_

  tibble::tibble(
    metric = c(
      "n_per_group", "n_stacked", "synthetic_proportion",
      "pmse_logistic", "pmse_logistic_null_expectation", "pmse_logistic_ratio",
      "logistic_n_parameters",
      "pmse_cart", "pmse_cart_permutation_null", "pmse_cart_ratio",
      "cart_discriminator_terminal_nodes", "n_permutations"
    ),
    value = c(
      n_each, n, c_prop,
      pmse_logit, null_logit, ratio_logit,
      k_params,
      observed$pmse, null_cart, ratio_cart,
      observed$leaves, n_permutations
    )
  )
}

pmse_summary <- compute_pmse(patient_df, syn_pat, profile_vars)
readr::write_csv(pmse_summary, file.path(OUTPUT_DIR, "validation_B_pmse_utility.csv"))

# ---------------------------- PRIVACY: NON-COPYING -------------------------- #
# Donor sampling reuses real source values, so this section is not optional for
# Arm B. Three complementary views:
#   1. exact profile replication on the quasi-identifier + outcome set
#   2. distance to the closest source record (DCR)
#   3. whether replicated profiles are themselves rare in the source, which is
#      what turns a replicate into a disclosure rather than a coincidence

syn_profile_keys_final <- make_key(syn_pat, profile_vars)
exact_profile_match_rate <- mean(syn_profile_keys_final %in% src_profile_keys)

src_key_counts <- table(src_profile_keys)
matched_keys <- syn_profile_keys_final[syn_profile_keys_final %in% src_profile_keys]
uniq_src_matches <- if (length(matched_keys) > 0) {
  sum(src_key_counts[matched_keys] == 1, na.rm = TRUE)
} else 0

nn_dist <- mixed_distance_to_source(
  syn_df = syn_pat,
  src_df = patient_df,
  vars = profile_vars,
  max_syn_eval = NN_EVAL_N
)

privacy_noncopy <- tibble::tibble(
  metric = c(
    "synthetic_n",
    "source_n",
    "min_donor_node_setting",
    "min_observed_terminal_node_size",
    "exact_profile_match_rate_on_selected_variables",
    "n_synthetic_matching_a_UNIQUE_source_profile",
    "pct_synthetic_matching_a_UNIQUE_source_profile",
    "n_exact_replicates_before_optional_drop",
    "exact_replicates_dropped",
    "nearest_neighbor_distance_median",
    "nearest_neighbor_distance_p05",
    "nearest_neighbor_distance_min",
    "pct_nearest_neighbor_distance_zero"
  ),
  value = c(
    nrow(syn_pat),
    nrow(patient_df),
    MIN_DONOR_NODE,
    suppressWarnings(min(donor_node_sizes$n_donors, na.rm = TRUE)),
    exact_profile_match_rate,
    uniq_src_matches,
    100 * uniq_src_matches / max(1, nrow(syn_pat)),
    n_replicates_before,
    as.numeric(DROP_EXACT_REPLICATES),
    median(nn_dist, na.rm = TRUE),
    unname(quantile(nn_dist, 0.05, na.rm = TRUE)),
    min(nn_dist, na.rm = TRUE),
    100 * mean(nn_dist == 0, na.rm = TRUE)
  )
)

readr::write_csv(privacy_noncopy, file.path(OUTPUT_DIR, "validation_B_privacy_noncopying.csv"))

message("Validation tables written.")

# ============================================================================ #
#                 FIGURES: SOURCE VS SYNTHETIC ARM B COMPARISON                #
# ============================================================================ #

if (MAKE_FIGURES) {

  suppressPackageStartupMessages({
    library(ggplot2)
    library(forcats)
    library(patchwork)
  })

  FIGURE_OUTPUT_DIR <- file.path(OUTPUT_DIR, "figures_source_vs_synthetic")
  dir.create(FIGURE_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

  source_patient <- patient_df %>% dplyr::mutate(dataset = "Source de-identified")
  synthetic_patient <- syn_pat %>% dplyr::mutate(dataset = "Synthetic Arm B (CART)")

  patient_combined <- dplyr::bind_rows(
    source_patient %>% dplyr::select(dplyr::any_of(c("dataset", cat_vars, num_vars))),
    synthetic_patient %>% dplyr::select(dplyr::any_of(c("dataset", cat_vars, num_vars)))
  )

  event_combined <- dplyr::bind_rows(
    event_df %>% dplyr::transmute(dataset = "Source de-identified", valuenum = as.numeric(valuenum)),
    if (nrow(syn_events) > 0) {
      syn_events %>% dplyr::transmute(dataset = "Synthetic Arm B (CART)", valuenum = as.numeric(valuenum))
    } else {
      tibble::tibble(dataset = character(0), valuenum = numeric(0))
    }
  )

  # ------------------------- PLOT HELPERS ---------------------------------- #

  safe_numeric_df <- function(df, var) {
    df %>%
      dplyr::mutate(value = suppressWarnings(as.numeric(.data[[var]]))) %>%
      dplyr::filter(!is.na(value), is.finite(value))
  }

  plot_box_numeric <- function(df, var, title, ylab = NULL, use_log = FALSE) {
    d <- safe_numeric_df(df, var)
    p <- ggplot(d, aes(x = dataset, y = value, fill = dataset)) +
      geom_boxplot(alpha = 0.65, outlier.alpha = 0.10) +
      labs(title = title, x = NULL, y = ifelse(is.null(ylab), var, ylab)) +
      theme_minimal(base_size = 13) +
      theme(legend.position = "none",
            plot.title = element_text(face = "bold"),
            axis.text.x = element_text(angle = 15, hjust = 1))
    if (use_log) p <- p + scale_y_continuous(trans = "log1p")
    p
  }

  plot_density_numeric <- function(df, var, title, xlab = NULL, use_log = FALSE) {
    d <- safe_numeric_df(df, var)
    if (use_log) d <- d %>% dplyr::filter(value >= 0)
    p <- ggplot(d, aes(x = value, color = dataset, fill = dataset)) +
      geom_density(alpha = 0.25, linewidth = 1, na.rm = TRUE) +
      labs(title = title, x = ifelse(is.null(xlab), var, xlab), y = "Density") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
    if (use_log) p <- p + scale_x_continuous(trans = "log1p")
    p
  }

  plot_categorical_prop <- function(df, var, title = NULL) {
    d <- df %>%
      dplyr::mutate(value = clean_chr(.data[[var]])) %>%
      dplyr::count(dataset, value, name = "n") %>%
      dplyr::group_by(dataset) %>%
      dplyr::mutate(prop = n / sum(n)) %>%
      dplyr::ungroup()

    ggplot(d, aes(x = fct_reorder(value, prop, .fun = max), y = prop, fill = dataset)) +
      geom_col(position = position_dodge(width = 0.75), width = 0.7) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      coord_flip() +
      labs(title = ifelse(is.null(title), paste("Distribution of", var), title),
           x = NULL, y = "Percent") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  }

  # ------------------------- NUMERIC PANELS -------------------------------- #

  numeric_boxplot_panel <- (
    plot_box_numeric(event_combined, "valuenum", "Lab Value Distribution", "Lab value (valuenum)", use_log = FALSE) |
      plot_box_numeric(patient_combined, "n_encounters", "Encounter Count Distribution", "Number of encounters", use_log = TRUE) |
      plot_box_numeric(patient_combined, "n_labs", "Lab Count Distribution", "Number of labs", use_log = TRUE)
  ) + patchwork::plot_annotation(
    title = "Side-by-Side Boxplots: Source vs Synthetic Arm B (CART)",
    subtitle = "Counts are shown on a log1p scale; lab values are shown on the original scale."
  )

  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_numeric_side_by_side_boxplots.png"),
         numeric_boxplot_panel, width = 15, height = 5, dpi = 300)
  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_numeric_side_by_side_boxplots.pdf"),
         numeric_boxplot_panel, width = 15, height = 5)

  numeric_density_panel <- (
    plot_density_numeric(event_combined, "valuenum", "Lab Value Density", "Lab value (valuenum)", use_log = FALSE) |
      plot_density_numeric(patient_combined, "n_encounters", "Encounter Count Density", "Number of encounters", use_log = TRUE) |
      plot_density_numeric(patient_combined, "n_labs", "Lab Count Density", "Number of labs", use_log = TRUE)
  ) + patchwork::plot_annotation(
    title = "Density Comparison: Source vs Synthetic Arm B (CART)",
    subtitle = "Donor sampling within terminal nodes should reproduce shape, not only center and spread."
  )

  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_numeric_density_comparisons.png"),
         numeric_density_panel, width = 15, height = 5, dpi = 300)
  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_numeric_density_comparisons.pdf"),
         numeric_density_panel, width = 15, height = 5)

  # ------------------------- CATEGORICAL PANEL ----------------------------- #

  cat_plots <- lapply(cat_vars, function(v) {
    plot_categorical_prop(patient_combined, v, title = paste("Distribution of", v))
  })

  categorical_panel <- (
    (cat_plots[[1]] | cat_plots[[2]]) /
      (cat_plots[[3]] | cat_plots[[4]]) /
      (cat_plots[[5]] | cat_plots[[6]])
  ) + patchwork::plot_annotation(
    title = "Categorical Distributions: Source vs Synthetic Arm B (CART)",
    subtitle = "Marginal proportions in the de-identified source and the tree-based synthetic file."
  )

  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_categorical_distribution_comparisons.png"),
         categorical_panel, width = 14, height = 15, dpi = 300)
  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_categorical_distribution_comparisons.pdf"),
         categorical_panel, width = 14, height = 15)

  # ------------------------- ARM B SPECIFIC DIAGNOSTIC --------------------- #
  # Donor pool sizes are the privacy-utility dial of this arm, so plot them.

  donor_plot <- ggplot(donor_node_sizes, aes(x = n_donors)) +
    geom_histogram(bins = 40, fill = "steelblue", alpha = 0.8) +
    geom_vline(xintercept = MIN_DONOR_NODE, linetype = "dashed", color = "firebrick", linewidth = 1) +
    scale_x_continuous(trans = "log1p") +
    facet_wrap(~ variable, scales = "free_y") +
    labs(
      title = "Terminal-Node Donor Pool Sizes by Synthesized Variable",
      subtitle = paste0("Dashed line marks the enforced minimum of ", MIN_DONOR_NODE,
                        " source records per node. Counts on a log1p scale."),
      x = "Number of source records in terminal node",
      y = "Number of terminal nodes"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_donor_node_sizes.png"),
         donor_plot, width = 13, height = 9, dpi = 300)
  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_donor_node_sizes.pdf"),
         donor_plot, width = 13, height = 9)

  # Nearest-neighbor distance distribution: the non-copying evidence.
  nn_plot <- ggplot(tibble::tibble(nn = nn_dist), aes(x = nn)) +
    geom_histogram(bins = 40, fill = "darkorange", alpha = 0.8) +
    labs(
      title = "Distance to Closest Source Record",
      subtitle = paste0("Sampled ", length(nn_dist),
                        " synthetic patients. Mass at zero indicates exact profile replication."),
      x = "Mixed-type distance to nearest source record",
      y = "Number of synthetic records"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_nearest_neighbor_distance.png"),
         nn_plot, width = 8, height = 5, dpi = 300)
  ggsave(file.path(FIGURE_OUTPUT_DIR, "fig_B_nearest_neighbor_distance.pdf"),
         nn_plot, width = 8, height = 5)

  # ------------------------- SUMMARY TABLES -------------------------------- #

  numeric_summary <- dplyr::bind_rows(
    patient_combined %>%
      dplyr::select(dataset, n_encounters, n_labs) %>%
      tidyr::pivot_longer(cols = c(n_encounters, n_labs), names_to = "variable", values_to = "value"),
    event_combined %>%
      dplyr::select(dataset, valuenum) %>%
      tidyr::pivot_longer(cols = valuenum, names_to = "variable", values_to = "value")
  ) %>%
    dplyr::group_by(dataset, variable) %>%
    dplyr::summarise(
      n = sum(!is.na(value)),
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      q25 = quantile(value, 0.25, na.rm = TRUE),
      q75 = quantile(value, 0.75, na.rm = TRUE),
      min = min(value, na.rm = TRUE),
      max = max(value, na.rm = TRUE),
      .groups = "drop"
    )

  categorical_summary <- patient_combined %>%
    dplyr::select(dataset, dplyr::all_of(cat_vars)) %>%
    tidyr::pivot_longer(cols = dplyr::all_of(cat_vars), names_to = "variable", values_to = "level") %>%
    dplyr::mutate(level = clean_chr(level)) %>%
    dplyr::count(dataset, variable, level, name = "n") %>%
    dplyr::group_by(dataset, variable) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()

  readr::write_csv(numeric_summary, file.path(FIGURE_OUTPUT_DIR, "summary_B_numeric_source_vs_synthetic.csv"))
  readr::write_csv(categorical_summary, file.path(FIGURE_OUTPUT_DIR, "summary_B_categorical_source_vs_synthetic.csv"))

  message("Figures and summary tables saved to: ", FIGURE_OUTPUT_DIR)
}

# ---------------------------- CONSOLE SUMMARY -------------------------------- #

message("\nArm B synthetic data generation complete.")
message("Outputs written to: ", normalizePath(OUTPUT_DIR, mustWork = FALSE))
message("Key files:")
message(" - synthetic_B_cart_patients.csv")
if (GENERATE_EVENT_LEVEL && nrow(syn_events) > 0) message(" - synthetic_B_cart_labevents.csv")
message(" - validation_B_distribution_categorical.csv")
message(" - validation_B_distribution_numeric.csv")
message(" - validation_B_regression_coefficients_comparison.csv")
message(" - validation_B_correlation_summary.csv")
message(" - validation_B_pmse_utility.csv")
message(" - validation_B_tree_diagnostics.csv")
message(" - validation_B_donor_node_sizes.csv")
message(" - validation_B_privacy_noncopying.csv")

message("\nHeadline numbers:")
message(" Smallest terminal-node donor pool: ",
        suppressWarnings(min(donor_node_sizes$n_donors, na.rm = TRUE)),
        " (floor set to ", MIN_DONOR_NODE, ")")
message(" Exact source-profile replication rate: ",
        sprintf("%.3f%%", 100 * exact_profile_match_rate))
message(" Synthetic records matching a UNIQUE source profile: ", uniq_src_matches)
message(" pMSE ratio, logistic (1 = no more separable than chance): ",
        sprintf("%.3f", pmse_summary$value[pmse_summary$metric == "pmse_logistic_ratio"]))
message(" pMSE ratio, CART vs permutation null: ",
        sprintf("%.3f", pmse_summary$value[pmse_summary$metric == "pmse_cart_ratio"]))

message("\nInterpretation note:")
message("Arm B is a nonparametric sequential CART generator with terminal-node donor sampling.")
message("It makes no distributional assumptions and recovers interactions automatically, but because")
message("it draws real source values, replication and nearest-neighbor diagnostics are the governing")
message("privacy evidence and should be reviewed before release, alongside the k/l/t results from the")
message("upstream Safe Harbor pipeline. Arm B is independent of Arms A and C and reads the same inputs.")
