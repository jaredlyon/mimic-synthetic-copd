#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr); library(tidyr) })

# Poster arms: display id -> the harness folder (relative to the project root) holding its 50-replicate results,
# the arm's label there, and (if the arm writes several lab variants) the scored variant's subfolder.
# Every reported arm uses the same 50 fresh-seed replicates (SEED_BASE=720261100), so all results are comparable.
fresh <- "runs/arm_Cme/20261120_shared_benchmark_jlyon/fresh_daniel20/utility"
arm_sources <- list(
  C = list(dir = fresh, id = "Churd", sub = "cme/Range"),
  D = list(dir = fresh, id = "Dh"),
  E = list(dir = "runs/arm_F/main/rt_fresh/utility", id = "E"),
  F = list(dir = "runs/arm_F/main/rt_fresh/utility", id = "Ftf1"),
  Fv = list(dir = "runs/arm_F/main/green_fresh/utility", id = "Fvae1"))
fig_arms <- names(arm_sources)
arms <- names(arm_sources)
done_arms <- arms[!vapply(arm_sources, is.null, logical(1))]
arm_labels <- c(A = "A · Parametric", B = "B · CART", C = "C · Mixed effects",
                D = "D · CART trajectories", E = "E · Hybrid", F = "F · ML hybrid (transformer)",
                Fv = "F · ML hybrid (VAE)")
arm_colors <- c(A = "#7A8B99", B = "#B07AA1", C = "#59A14F", D = "#F28E2B",
                E = "#0064A4", F = "#E15759", Fv = "#9C6ADE", source = "#1A1A1A")
pass_columns <- c("arm", "patient_specific", "lab_specific", "slope_specific", "patient_pmse",
                  "lab_pmse", "trajectory_pmse", "serial", "privacy")
privacy_columns <- c("arm", "synthetic_exact_share", "holdout_exact_share",
                     "synthetic_nn_median", "holdout_nn_median", "verdict")
# Daniel's 8 primary tests (runs/arm_Cme/20261119_hurdle_confirmation_dbirouty/summarize.py).
dan8_columns <- c("arm", "patient_overlap", "patient_gap", "patient_sign", "patient_cart",
                  "lab_overlap", "lab_gap", "lab_sign", "lab_cart", "score")
headers <- list(
  pmse = strsplit("arm level model pmse_median pmse_ratio_median standardized_pmse_median standardized_pmse_q95 n_stack c propensity_model n_replicates", " ")[[1]],
  acf = strsplit("arm acf_abs_error_median acf_abs_error_q95 n_replicates", " ")[[1]]
)
files <- c(pmse = "pmse_summary.csv", acf = "serial_acf_summary.csv", icc = "lab_variance_components.csv",
           dist = "source/source.rds + gen/<rep>")
fail <- function(message) stop(structure(list(message = message, call = NULL),
                                        class = c("poster_error", "error", "condition")))

read_table <- function(path, expected = NULL, numeric_columns = NULL) {
  if (!file.exists(path)) return(NULL)
  x <- tryCatch(suppressWarnings(read_csv(path, col_types = cols(.default = col_character()),
    name_repair = "minimal", show_col_types = FALSE, progress = FALSE)),
    error = function(e) fail(paste("cannot read", path)))
  if (anyDuplicated(names(x)) || (!is.null(expected) && !identical(names(x), expected)))
    fail(paste("malformed CSV header:", path))
  if (nrow(problems(x))) fail(paste("malformed CSV:", path))
  if (is.null(expected)) {
    # ICC arm columns vary with the enabled generators; each observed arm has three components.
    suffix <- sub("^(icc_median|var_patient_median|var_residual_median)_", "", names(x)[-1])
    valid <- names(x)[1] == "itemid" && "icc_median_source" %in% names(x) &&
      all(grepl("^(icc_median|var_patient_median|var_residual_median)_[A-Za-z0-9]+$", names(x)[-1]))
    complete <- all(vapply(unique(suffix), function(a) all(paste0(
      c("icc_median_", "var_patient_median_", "var_residual_median_"), a) %in% names(x)), logical(1)))
    if (!valid || !complete) fail(paste("malformed CSV header:", path))
    numeric_columns <- names(x)[-1]
  }
  for (column in numeric_columns) {
    values <- suppressWarnings(as.numeric(x[[column]]))
    if (any(!is.na(x[[column]]) & !x[[column]] %in% c("NaN", "Inf", "-Inf") & is.na(values)))
      fail(paste("invalid numeric column in", path))
    x[[column]] <- values
  }
  x
}

# Group verdicts for the arm labels in `keep`, read from one harness's original-bar report. The report's general
# blocks cover every arm; a "<ARM> UNDER ORIGINAL BARS" section adds that arm's own bars.
parse_bars <- function(lines, path = "bars_original.txt", keep = arms) {
  result <- as.data.frame(matrix("NA", nrow = length(keep), ncol = length(pass_columns)),
                          stringsAsFactors = FALSE)
  names(result) <- pass_columns
  result$arm <- keep
  checks <- list()
  add <- function(arm, group, label, line) {
    if (!arm %in% keep) return(invisible(NULL))
    values <- regmatches(line, gregexpr("\\b(yes|no)\\b", line, perl = TRUE))[[1]]
    if (!length(values)) fail(paste("malformed check in", path))
    ok <- values == "yes"
    # These two original-bar lines report adverse findings, unlike the favorable target restatement.
    if (grepl("^>.*(above band|below band)", label)) ok <- !ok
    key <- paste(arm, group, sep = "/")
    checks[[key]] <<- c(checks[[key]], ok)
  }
  section <- ""; arm <- ""; level <- ""; target <- ""
  for (line in lines) {
    text <- trimws(line)
    if (!nzchar(text)) next
    block <- regmatches(text, regexec("^([A-Za-z0-9]+) (patient|lab|slope)$", text))[[1]]
    if (length(block)) {
      section <- "specific"; arm <- block[2]; level <- block[3]; next
    }
    if (grepl("^pMSE ", text)) { section <- "pmse"; next }
    if (text == "SERIAL") { section <- "serial"; next }
    head <- regmatches(text, regexec("^([A-Za-z0-9]+) UNDER ORIGINAL BARS$", text))[[1]]
    if (length(head)) { section <- "target"; target <- head[2]; next }
    if (grepl("^comparators present", text)) next
    if (grepl("^(C-ME criteria|D criteria|C vs D)", text)) { section <- "other"; next }
    if (section == "specific" && grepl("^\\s+.*:", line)) {
      label <- sub(":.*$", "", text)
      if (!grepl("^(IO |max d |>|sign\\+significance)", label))
        fail(paste("unrecognized specific check in", path))
      add(arm, paste0(level, "_specific"), label, sub("^[^:]*:", "", text))
    } else if (section == "pmse") {
      row <- regmatches(text, regexec("^(\\S+)\\s+(patient|lab|trajectory)\\s+(\\S+)\\s+std .*:", text))[[1]]
      if (length(row)) add(row[2], paste0(row[3], "_pmse"), "pMSE", sub("^.*?std ", "", text))
    } else if (section == "serial") {
      row <- regmatches(text, regexec("^(\\S+) acf error .*:", text))[[1]]
      if (length(row)) add(row[2], "serial", "acf", sub("^[^:]*:", "", text))
    } else if (section == "target" && startsWith(text, paste0(target, " "))) {
      rest <- substring(text, nchar(target) + 2L)
      row <- regmatches(rest, regexec("^(patient|lab|slope|trajectory) (.*):", rest))[[1]]
      if (grepl("not a bar|passes every", rest)) next
      if (length(row)) {
        group <- if (grepl("pMSE", row[3], fixed = TRUE)) paste0(row[2], "_pmse") else paste0(row[2], "_specific")
        add(target, group, row[3], sub("^[^:]*:", "", text))
      } else if (grepl("^acf error .*:", rest)) {
        add(target, "serial", "acf", sub("^[^:]*:", "", text))
      } else if (grepl("privacy.*:|^coverage.*:", rest)) {
        add(target, "privacy", "privacy", sub("^[^:]*:", "", text))
      }
    }
  }
  for (key in names(checks)) {
    parts <- strsplit(key, "/", fixed = TRUE)[[1]]
    result[match(parts[1], keep), parts[2]] <- if (all(checks[[key]])) "PASS" else "FAIL"
  }
  result
}

# One row per poster arm; `bars` maps display ids to the one-row parse of that arm's source report.
passfail_table <- function(bars) {
  rows <- lapply(arms, function(a) {
    row <- c(arm_labels[[a]], rep(if (is.null(arm_sources[[a]])) "WIP" else "NA", length(pass_columns) - 1L))
    r <- bars[[a]]
    if (!is.null(r) && nrow(r) == 1L) row[-1] <- unlist(r[1, -1])
    setNames(row, pass_columns)
  })
  as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE, row.names = NULL)
}

dan8_table <- function(specific, pmse) {
  verdict <- function(x) if (length(x) != 1L || is.na(x)) "NA" else if (x) "PASS" else "FAIL"
  rows <- lapply(arms, function(a) {
    if (is.null(arm_sources[[a]])) return(setNames(c(arm_labels[[a]], rep("WIP", 9)), dan8_columns))
    tests <- character()
    for (lv in c("patient", "lab")) {
      r <- specific[specific$arm == a & specific$level == lv, , drop = FALSE]
      cm <- pmse[pmse$arm == a & pmse$level == lv & pmse$model == if (lv == "lab") "cart_xperm" else "cart", , drop = FALSE]
      one <- nrow(r) == 1L
      tests <- c(tests,
        verdict(if (one) r$IO_combined > .5 else NA),
        verdict(if (one) r$max_d_combined < 1.96 * sqrt(1.1) else NA),
        verdict(if (one) r$sign_significance_agreement_combined >= .8 else NA),
        verdict(if (nrow(cm) == 1L) cm$standardized_pmse_median < 2 else NA))
    }
    setNames(c(arm_labels[[a]], tests, sprintf("%d/8", sum(tests == "PASS"))), dan8_columns)
  })
  as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE, row.names = NULL)
}

privacy_metrics <- function(prefixes) unlist(lapply(prefixes, function(p) c(
  paste0(p, c("_exact_match_share_syn", "_exact_match_share_holdout", "_nn_median_syn", "_nn_median_holdout")),
  switch(p, traj = "n_series_compared", diff = "n_diff_series_compared",
         profile = "n_profiles_compared", panel = "n_panels_compared"))), use.names = FALSE)
privacy_prefixes <- list(C = c("traj", "diff", "profile", "panel"), E = c("traj", "diff", "profile", "panel"),
                         F = c("traj", "diff", "profile", "panel"))

read_plain <- function(path) if (file.exists(path)) tryCatch(suppressWarnings(read_csv(path,
  show_col_types = FALSE, progress = FALSE)), error = function(e) fail(paste("cannot read", path))) else NULL

# Collects each poster arm's rows from its own harness folder and relabels them with the display id.
load_real <- function(root) {
  data <- list(bars = list(), privacy = list())
  relabel <- function(x, s, a) { if (is.null(x)) return(NULL); x <- x[x$arm == s$id, , drop = FALSE]; x$arm <- rep(a, nrow(x)); x }
  for (a in done_arms) {
    s <- arm_sources[[a]]; U <- file.path(root, s$dir); S <- file.path(U, "summary")
    for (id in c("pmse", "acf")) {
      numeric_columns <- setdiff(headers[[id]], c("arm", "level", "model", "propensity_model"))
      data[[id]] <- rbind(data[[id]], relabel(read_table(file.path(S, files[[id]]), headers[[id]], numeric_columns), s, a))
    }
    data$specific <- rbind(data$specific, relabel(read_plain(file.path(S, "specific_measures_summary.csv")), s, a))
    icc <- read_table(file.path(S, files[["icc"]]))
    if (!is.null(icc)) {
      own <- paste0(c("icc_median_", "var_patient_median_", "var_residual_median_"), s$id)
      if (all(own %in% names(icc))) {
        part <- icc[c("itemid", own)]
        names(part) <- c("itemid", paste0(c("icc_median_", "var_patient_median_", "var_residual_median_"), a))
        if (is.null(data$icc)) {
          base <- paste0(c("icc_median_", "var_patient_median_", "var_residual_median_"), "source")
          data$icc <- icc[c("itemid", base)]
        }
        data$icc <- merge(data$icc, part, by = "itemid", all.x = TRUE)
      }
    }
    bars_path <- file.path(S, paste0("bars_original_", s$id, ".txt"))
    if (!file.exists(bars_path)) bars_path <- file.path(S, "bars_original.txt")
    if (file.exists(bars_path))
      data$bars[[a]] <- parse_bars(readLines(bars_path, warn = FALSE, encoding = "UTF-8"), bars_path, keep = s$id)
    reps <- list.dirs(file.path(U, "reps"), recursive = FALSE, full.names = FALSE)
    data$privacy[[a]] <- if (!a %in% names(privacy_prefixes)) list() else lapply(reps, function(rep) {
      path <- file.path(U, "gen", rep, s$id, paste0("validation_", s$id, "_privacy_noncopying.csv"))
      record <- read_table(path, c("metric", "value"), "value")
      if (is.null(record)) return(NULL)
      if (!identical(record$metric, privacy_metrics(privacy_prefixes[[a]])))
        fail(paste("malformed privacy metrics:", path))
      setNames(record$value, record$metric)
    })
  }
  data$dist <- load_dist_real(root)
  data
}

load_placeholder <- function() {
  set.seed(21112026)
  make_frame <- function(columns, n) {
    x <- as.data.frame(setNames(lapply(columns, function(column) runif(n)), columns))
    x
  }
  pmse <- expand_grid(arm = done_arms, level = c("patient", "lab", "trajectory"),
                      model = c("logistic", "cart", "logistic_xperm", "cart_xperm", "logistic_cv")) %>%
    filter((level == "trajectory" & model == "logistic_cv") |
             (level != "trajectory" & model != "logistic_cv"))
  p <- make_frame(headers$pmse, nrow(pmse))
  p[c("arm", "level", "model")] <- pmse
  p$propensity_model <- ifelse(grepl("cart", p$model), "cart", "logistic")
  p$pmse_ratio_median <- runif(nrow(p), .8, 5)
  p$standardized_pmse_median <- runif(nrow(p), 0, 4)
  p$n_replicates <- 50L
  spec <- expand_grid(arm = done_arms, level = c("patient", "lab", "slope"))
  specific <- data.frame(spec, IO_combined = runif(nrow(spec), .3, 1), max_d_combined = runif(nrow(spec), 0, 3),
                         sign_significance_agreement_combined = runif(nrow(spec), .6, 1))
  acf <- data.frame(arm = done_arms, acf_abs_error_median = runif(length(done_arms), .03, .15),
                    acf_abs_error_q95 = runif(length(done_arms), .16, .23), n_replicates = 50L)
  icc <- data.frame(itemid = as.character(seq_len(12)))
  for (arm in c(done_arms, "source")) {
    icc[[paste0("icc_median_", arm)]] <- runif(12, .02, .8)
    icc[[paste0("var_patient_median_", arm)]] <- runif(12)
    icc[[paste0("var_residual_median_", arm)]] <- runif(12)
  }
  bars <- character()
  for (i in seq_len(nrow(spec))) {
    answers <- sample(c("yes", "no"), 7, replace = TRUE)
    bars <- c(bars, paste(spec$arm[i], spec$level[i]),
      paste("  IO combined > 0.5 / > 0.7:", answers[1], "/", answers[2]),
      paste("  IO single (optimistic) > 0.5:", answers[3]),
      paste("  max d (combined) inside closed-form q95 band:", answers[4]),
      paste("  >10% of coefficients above band (distorted):", answers[5]),
      paste("  >50% of coefficients below band (copying):", answers[6]),
      paste("  sign+significance agreement >= 80% (combined):", answers[7]))
  }
  bars <- c(bars, "pMSE (standardized median: < 2 = indistinguishable by this model)")
  for (i in seq_len(nrow(p))) {
    if (p$model[i] %in% c("logistic", "cart", "logistic_cv")) bars <- c(bars,
      paste(" ", p$arm[i], p$level[i], p$model[i], "std < 2:", sample(c("yes", "no"), 1),
            "| ratio < 1.5:", sample(c("yes", "no"), 1)))
  }
  bars <- c(bars, "SERIAL", paste(done_arms, "acf error < A:", sample(c("yes", "no"), length(done_arms), TRUE)))
  for (a in names(privacy_prefixes)) bars <- c(bars, paste(a, "UNDER ORIGINAL BARS"),
    paste(a, "strict privacy gates hold in all replicates:", sample(c("yes", "no"), 1)))
  privacy <- setNames(lapply(done_arms, function(arm) {
    if (!arm %in% names(privacy_prefixes)) return(list())
    lapply(seq_len(8), function(rep) {
      values <- unlist(lapply(privacy_prefixes[[arm]], function(prefix)
        c(runif(1, 0, .04), runif(1, .02, .05), runif(1, .8, 1.2), 1, 100)))
      setNames(values, privacy_metrics(privacy_prefixes[[arm]]))
    })
  }), done_arms)
  parsed <- setNames(lapply(done_arms, function(a) parse_bars(bars, "placeholder bars", keep = a)), done_arms)
  list(pmse = p, acf = acf, icc = icc, specific = specific, bars = parsed, privacy = privacy,
       dist = placeholder_dist())
}

privacy_table <- function(records) {
  rows <- lapply(arms, function(arm) {
    reps <- records[[arm]]
    row <- c(arm = arm_labels[[arm]], synthetic_exact_share = "—", holdout_exact_share = "—",
             synthetic_nn_median = "—", holdout_nn_median = "—",
             verdict = if (is.null(arm_sources[[arm]])) "WIP" else "not evaluated")
    if (!length(reps) || any(vapply(reps, is.null, logical(1)))) return(row)
    valid <- vapply(reps, function(x) all(is.finite(x)) && all(x[grepl("^n_", names(x))] > 0), logical(1))
    if (!all(valid)) return(row)
    metrics <- paste0("traj", c("_exact_match_share_syn", "_exact_match_share_holdout", "_nn_median_syn", "_nn_median_holdout"))
    medians <- vapply(metrics, function(metric) median(vapply(reps, `[[`, numeric(1), metric)), numeric(1))
    row[2:5] <- sprintf("%.3g", medians)
    passed <- vapply(reps, function(x) all(vapply(privacy_prefixes[[arm]], function(prefix)
      x[[paste0(prefix, "_exact_match_share_syn")]] <= x[[paste0(prefix, "_exact_match_share_holdout")]] &&
        x[[paste0(prefix, "_nn_median_syn")]] >= .9 * x[[paste0(prefix, "_nn_median_holdout")]], logical(1))), logical(1))
    row[["verdict"]] <- if (all(passed)) "PASS" else "FAIL"
    row
  })
  as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE, row.names = NULL)
}

dist_columns <- c("Labs per\npatient", "Encounters\nper patient", "Hours\nbetween labs")

# Within-series gaps: consecutive measurements of one lab for one patient.
series_gaps <- function(pid, itemid, hours) {
  o <- order(pid, itemid, hours)
  key <- paste(pid, itemid)[o]
  gap <- diff(hours[o])
  gap[key[-1L] == key[-length(key)]]
}

lab_rows <- function(dataset, itemid, value, labels) {
  keep <- itemid %in% names(labels)
  data.frame(dataset = rep(dataset, sum(keep)), variable = unname(labels[itemid[keep]]), value = value[keep])
}

lab_labels <- function(ids, db) {
  out <- setNames(paste("Lab", ids), ids)
  found <- tryCatch({
    con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db, read_only = TRUE)
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
    DBI::dbGetQuery(con, "SELECT CAST(itemid AS VARCHAR) AS itemid, label FROM lab_items")
  }, error = function(e) NULL)
  if (!is.null(found)) {
    m <- match(ids, trimws(found$itemid))
    hit <- !is.na(m) & !is.na(found$label[m]) & nzchar(found$label[m])
    out[hit] <- found$label[m][hit]
  }
  setNames(make.unique(unname(out), sep = " "), ids)  # two items sharing a label keep separate facets
}

# One density per dataset and variable, on the real data's support; counts and gaps use log(1 + x).
dist_densities <- function(samples, lab_vars) {
  vars <- c(lab_vars, dist_columns)
  out <- list()
  for (v in vars) {
    logged <- v %in% dist_columns
    tr <- function(x) { x <- x[is.finite(x) & (!logged | x >= 0)]; if (logged) log1p(x) else x }
    real <- tr(samples$value[samples$dataset == "source" & samples$variable == v])
    if (length(real) < 2L) next
    lim <- if (logged) c(0, quantile(real, .995, names = FALSE)) else quantile(real, c(.005, .995), names = FALSE)
    if (!(diff(lim) > 0)) next
    for (d in c("source", arms)) {
      x <- tr(samples$value[samples$dataset == d & samples$variable == v])
      if (length(x) < 2L || !(stats::sd(x) > 0)) next
      k <- stats::density(x, from = lim[1], to = lim[2], n = 200)
      out[[length(out) + 1L]] <- data.frame(dataset = d, variable = v, x = k$x, y = k$y / max(k$y))
    }
  }
  if (!length(out)) return(NULL)
  res <- do.call(rbind, out)
  res$variable <- factor(res$variable, levels = vars)
  res
}

# Real vs synthetic distributions: the shared harness source, and replicate 1 of each poster arm from its own folder.
load_dist_real <- function(root) {
  src_path <- file.path(root, "runs", "utility", "source", "source.rds")
  if (!file.exists(src_path)) return(NULL)
  src <- readRDS(src_path)
  top <- src$items %>% slice_max(n_rows, n = 4, with_ties = FALSE)
  labels <- lab_labels(as.character(top$itemid), file.path(root, "db", "mimic.duckdb"))
  labs <- src$labs %>% inner_join(src$items %>% select(itemid, mu, sd), by = "itemid")
  samples <- list(
    lab_rows("source", labs$itemid, labs$z * labs$sd + labs$mu, labels),
    data.frame(dataset = "source", variable = dist_columns[1], value = as.numeric(src$patients$n_labs)),
    data.frame(dataset = "source", variable = dist_columns[2], value = as.numeric(src$patients$n_encounters)),
    data.frame(dataset = "source", variable = dist_columns[3], value = series_gaps(labs$pid, labs$itemid, labs$hours)))
  for (arm in fig_arms) {
    s <- arm_sources[[arm]]
    arm_dir <- file.path(root, s$dir, "gen", "1", s$id, if (is.null(s$sub)) "" else s$sub)  # replicate 1 keeps its lab file in every harness
    pfile <- list.files(arm_dir, "^synthetic_.*_patients\\.csv$", full.names = TRUE, recursive = TRUE)
    lfile <- list.files(arm_dir, "^synthetic_.*_labevents\\.csv$", full.names = TRUE, recursive = TRUE)
    if (length(pfile) == 1L) {
      p <- read_csv(pfile, show_col_types = FALSE, col_select = c(n_encounters, n_labs))
      samples <- c(samples, list(
        data.frame(dataset = arm, variable = dist_columns[1], value = suppressWarnings(as.numeric(p$n_labs))),
        data.frame(dataset = arm, variable = dist_columns[2], value = suppressWarnings(as.numeric(p$n_encounters)))))
    }
    if (length(lfile) == 1L) {
      l <- read_csv(lfile, show_col_types = FALSE,
                    col_select = c(synthetic_patient_id, itemid, valuenum, any_of("hours_since_series_start")))
      itemid <- trimws(as.character(l$itemid))
      samples <- c(samples, list(lab_rows(arm, itemid, suppressWarnings(as.numeric(l$valuenum)), labels)))
      # Arms without generated timestamps get no gap curve rather than the harness's source-model draw.
      if ("hours_since_series_start" %in% names(l)) {
        keep <- itemid %in% src$items$itemid
        samples <- c(samples, list(data.frame(dataset = arm, variable = dist_columns[3], value = series_gaps(
          l$synthetic_patient_id[keep], itemid[keep], suppressWarnings(as.numeric(l$hours_since_series_start[keep]))))))
      }
    }
  }
  dist_densities(do.call(rbind, samples), unname(labels))
}

placeholder_dist <- function() {
  labels <- paste("Lab", 1:4)
  rows <- list()
  for (d in c("source", fig_arms)) {
    s <- if (d == "source") 0 else runif(1, -.3, .3)
    for (i in 1:4) rows[[length(rows) + 1L]] <- data.frame(dataset = d, variable = labels[i],
                                                            value = rnorm(800, 10 * i * (1 + s / 5), 2 + i / 2))
    rows <- c(rows, list(
      data.frame(dataset = d, variable = dist_columns[1], value = rnbinom(800, mu = 300 * exp(s), size = 1.5)),
      data.frame(dataset = d, variable = dist_columns[2], value = rnbinom(800, mu = 4 * exp(s), size = 1))))
    if (!d %in% c("A", "B")) rows <- c(rows, list(
      data.frame(dataset = d, variable = dist_columns[3], value = rexp(3000, 1 / (30 * exp(s))))))
  }
  dist_densities(do.call(rbind, rows), labels)
}

dist_plot <- function(x, subtitle) {
  arm_strip <- as_labeller(setNames(gsub(" · ", "\n", arm_labels[fig_arms], fixed = TRUE), fig_arms))
  real <- merge(x[x$dataset == "source", c("variable", "x", "y")], data.frame(arm = fig_arms), by = NULL)
  syn <- x[x$dataset %in% fig_arms, ]
  syn$arm <- syn$dataset
  cells <- merge(data.frame(variable = levels(x$variable)), data.frame(arm = fig_arms), by = NULL)
  missing <- cells[!paste(cells$arm, cells$variable) %in% paste(syn$arm, syn$variable), ]
  for (f in c("real", "syn", "missing")) {
    d <- get(f)
    d$arm <- factor(d$arm, levels = fig_arms)
    d$variable <- factor(d$variable, levels = levels(x$variable))
    assign(f, d)
  }
  ggplot(mapping = aes(x = x, y = y)) +
    # Ribbon, not geom_area: geom_area's stat_align/stacking drops chunks of the real curve on the real data.
    geom_ribbon(data = real, aes(ymin = 0, ymax = y), fill = "#C9CED4", color = NA) +
    geom_line(data = syn, color = "#0064A4", linewidth = .7) +
    (if (nrow(missing)) geom_text(data = missing, aes(x = -Inf, y = Inf), label = "no timestamps", hjust = -.05, vjust = 1.4,
              family = "Lato", size = 3.6, color = "#555555", inherit.aes = FALSE)) +
    facet_grid(arm ~ variable, scales = "free_x", switch = "y",
               labeller = labeller(arm = arm_strip, variable = label_wrap_gen(11))) +
    scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Real (grey) vs synthetic (blue) distributions", subtitle = subtitle) +
    plot_theme() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          panel.border = element_rect(color = "#D5DAE0", fill = NA, linewidth = .4),
          strip.text.x = element_text(size = 13, face = "bold"), strip.clip = "off",
          strip.text.y.left = element_text(size = 17, angle = 0, hjust = 1),
          strip.placement = "outside", panel.spacing = grid::unit(.06, "in"))
}

plot_theme <- function() theme_minimal(base_size = 22, base_family = "Lato") +
  theme(plot.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "#1A1A1A"), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 22),
        plot.subtitle = element_text(color = "#0064A4", size = 18),
        axis.text = element_text(size = 16), legend.title = element_blank(),
        legend.text = element_text(size = 16), legend.position = "bottom",
        plot.margin = margin(8, 12, 8, 8))
wrap_arm <- function(x) gsub(" · ", " ·\n", unname(arm_labels[x]), fixed = TRUE)
empty_panel <- function(file, subtitle) ggplot() +
  annotate("text", x = 0, y = 0, label = paste("data not available:", file),
           family = "Lato", size = 5.5) + labs(subtitle = subtitle) + plot_theme() +
  theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank())

make_plot <- function(id, x, placeholder) {
  subtitle <- if (placeholder) "PLACEHOLDER DATA" else NULL
  if (is.null(x)) return(empty_panel(files[[id]], subtitle))
  if (id == "dist") return(dist_plot(x, subtitle))
  if (id == "icc") {
    columns <- intersect(paste0("icc_median_", fig_arms), names(x))
    if (!length(columns)) return(empty_panel(files[[id]], subtitle))
    x <- x %>% select(itemid, icc_median_source, all_of(columns)) %>%
      pivot_longer(all_of(columns), names_to = "arm", values_to = "synthetic_icc") %>%
      mutate(arm = sub("^icc_median_", "", arm)) %>%
      filter(is.finite(icc_median_source), is.finite(synthetic_icc))
  } else {
    x <- x %>% filter(arm %in% fig_arms)
    if (id == "pmse") x <- x %>% filter((level %in% c("patient", "lab") & model == "logistic") |
      (level == "trajectory" & model == "logistic_cv"), is.finite(pmse_ratio_median))
    if (id == "acf") x <- x %>% filter(is.finite(acf_abs_error_median), is.finite(acf_abs_error_q95))
  }
  if (!nrow(x)) return(empty_panel(files[[id]], subtitle))
  x$arm <- factor(x$arm, levels = fig_arms)
  if (id == "pmse") {
    levels <- c("patient", "lab", "trajectory")
    x$level <- factor(x$level, levels = levels)
    plot <- ggplot(x, aes(x = arm, y = pmse_ratio_median, fill = level)) +
      geom_col(position = position_dodge(width = .8), width = .72) +
      scale_x_discrete(labels = wrap_arm) +
      scale_fill_manual(values = setNames(c("#7A8B99", "#0064A4", "#FFD200"), levels),
                        labels = tools::toTitleCase(levels), drop = TRUE) +
      labs(x = NULL, y = "pMSE ratio", title = "General utility", subtitle = subtitle) +
      geom_hline(yintercept = 1.5, linetype = "dashed", linewidth = .6) +
      annotate("label", x = Inf, y = 1.5, label = "bar < 1.5", hjust = 1, vjust = -.2,
               family = "Lato", size = 5, label.size = NA, fill = "white")
  } else if (id == "acf") {
    plot <- ggplot(x, aes(x = arm, y = acf_abs_error_median, fill = arm)) +
      geom_col(width = .65) + geom_errorbar(aes(ymin = acf_abs_error_median, ymax = acf_abs_error_q95), width = .2) +
      scale_fill_manual(values = arm_colors, labels = arm_labels, guide = "none") +
      scale_x_discrete(labels = wrap_arm, limits = rev) + scale_y_continuous(n.breaks = 4) + coord_flip() +
      labs(x = NULL, y = "Absolute ACF error", title = "Serial dependence", subtitle = subtitle)
  } else {
    plot <- ggplot(x, aes(x = icc_median_source, y = synthetic_icc, color = arm)) +
      geom_abline(slope = 1, intercept = 0, color = "#1A1A1A", linetype = "dashed", linewidth = .6) +
      geom_point(size = 2.7, alpha = .85) +
      scale_color_manual(values = arm_colors, labels = arm_labels) +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1)) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, 1)) +
      labs(x = "Real-data ICC", y = "Synthetic ICC", title = "Patient-level variation", subtitle = subtitle) +
      guides(color = guide_legend(ncol = 2, byrow = TRUE))
  }
  plot <- plot + plot_theme()
  if (id == "icc") plot <- plot + theme(legend.text = element_text(size = 12),
    legend.key.height = grid::unit(.18, "in"), legend.spacing.y = grid::unit(0, "in"),
    axis.title = element_text(size = 17), axis.text = element_text(size = 14))
  if (id == "acf") plot <- plot + theme(axis.text.y = element_text(size = 12), axis.text.x = element_text(size = 13),
    axis.title.x = element_text(size = 17))
  plot
}

main <- function() {
  args <- commandArgs(TRUE); out <- NULL; placeholder <- FALSE; i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--placeholder") { placeholder <- TRUE; i <- i + 1L
    } else if (args[i] == "--out" && i < length(args) && !startsWith(args[i + 1L], "--")) {
      out <- args[i + 1L]; i <- i + 2L
    } else fail("usage: Rscript figures.R --out DIR [--placeholder]")
  }
  if (is.null(out) || !nzchar(out)) fail("usage: Rscript figures.R --out DIR [--placeholder]")
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(script) != 1L) fail("cannot locate figures.R")
  self <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", script), fixed = TRUE), mustWork = TRUE))
  root <- Sys.getenv("POSTER_ROOT", dirname(self))
  data <- if (placeholder) load_placeholder() else load_real(root)
  passfail <- passfail_table(data$bars)
  privacy <- privacy_table(data$privacy)
  dan8 <- dan8_table(data$specific, data$pmse)
  verdicts <- privacy$verdict[match(passfail$arm, privacy$arm)]
  fill_privacy <- passfail$privacy == "NA" & verdicts %in% c("PASS", "FAIL")
  passfail$privacy[fill_privacy] <- verdicts[fill_privacy]
  stopifnot(identical(names(passfail), pass_columns), identical(names(privacy), privacy_columns),
            identical(names(dan8), dan8_columns))
  # A small executable parser check guards the two diagnostic lines' reversed polarity and the target section.
  favorable <- c("A patient", "  IO combined > 0.5 / > 0.7: yes / yes",
                "  >10% of coefficients above band (distorted): no",
                "  >50% of coefficients below band (copying): no")
  stopifnot(parse_bars(favorable, keep = "A")$patient_specific[1] == "PASS",
            parse_bars(c(favorable, "  IO single (optimistic) > 0.5: no"), keep = "A")$patient_specific[1] == "FAIL",
            parse_bars(c(favorable, "  >10% of coefficients above band (distorted): yes"), keep = "A")$patient_specific[1] == "FAIL",
            parse_bars(c("E UNDER ORIGINAL BARS", "E strict privacy gates hold in all replicates: yes",
                         "E coverage + skeleton-donor exclusion gates hold in all replicates: no"), keep = "E")$privacy[1] == "FAIL",
            parse_bars(c("Ftf1 UNDER ORIGINAL BARS", "Ftf1 lab IO single > 0.5: no", "Ftf1 passes every original bar: no"),
                       keep = "Ftf1")$lab_specific[1] == "FAIL")
  for (dir in c("figures", "tables")) {
    path <- file.path(out, dir)
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) fail(paste("cannot create", path))
  }
  sizes <- list(pmse = c(10.5, 3.2), dist = c(10.5, 6.0), acf = c(5.1, 3.6), icc = c(5.1, 3.6))
  for (id in names(sizes)) {
    path <- file.path(out, "figures", paste0(id, ".png"))
    ggsave(path, plot = make_plot(id, data[[id]], placeholder), device = ragg::agg_png,
           width = sizes[[id]][1], height = sizes[[id]][2], units = "in", dpi = 200, bg = "white")
    cat("wrote", path, "\n")
  }
  for (id in c("passfail", "privacy", "primary")) {
    path <- file.path(out, "tables", paste0(id, ".csv"))
    write_csv(switch(id, passfail = passfail, privacy = privacy, primary = dan8), path, na = "NA")
    cat("wrote", path, "\n")
  }
}

tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage")), error = function(e) {
    # Never relay a parser/graphics error containing a data value into the build log.
    text <- if (inherits(e, "poster_error")) conditionMessage(e) else "figures.R failed (data values withheld)"
    cat(text, "\n", file = stderr())
    quit(save = "no", status = 1L)
  })
