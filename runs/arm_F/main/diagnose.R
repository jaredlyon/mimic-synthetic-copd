# Rscript diagnose.R <U> <REP> <ARM>...; read-only, bucketed diagnostics.
bk <- function(x, cuts, labs) if (length(x) != 1 || !is.finite(x)) "NA" else labs[findInterval(x, cuts) + 1L]
D  <- function(x) bk(x, c(.25, .5, 1, 2, 4), c("<0.25", "0.25-0.5", "0.5-1", "1-2", "2-4", ">4"))
SH <- function(x) bk(x, c(1e-9, .1, .3, .6), c("0", "(0,10%]", "(10,30%]", "(30,60%]", ">60%"))
E5 <- function(x) bk(x, c(.02, .05, .1, .15, .2, .3), c("<0.02", "0.02-0.05", "0.05-0.1", "0.1-0.15", "0.15-0.2", "0.2-0.3", ">0.3"))
RF <- function(x) bk(x, c(.9, 1.1, 1.25, 1.5, 2, 3), c("<0.9", "0.9-1.1", "1.1-1.25", "1.25-1.5", "1.5-2", "2-3", ">3"))
NEAR <- function(x) bk(x, c(.5, .8, .9), c("<50%", "50-80%", "80-90%", ">=90%"))

main <- function() {
  suppressPackageStartupMessages(library(data.table))
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 3L || any(!nzchar(args)) || !grepl("^[1-9][0-9]*$", args[2L]) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9]*$", args[-c(1L, 2L)]))) stop("Invalid arguments")
  U <- args[1L]; REP <- args[2L]; arms <- args[-c(1L, 2L)]
  source_dir <- file.path(U, "source")
  rep_dir <- file.path(U, "reps", REP)
  source_files <- file.path(source_dir, c("source.rds", "lab_coefs.csv", "slope_coefs.csv", "serial_acf.csv"))
  missing <- source_files[!file.exists(source_files)]
  if (length(missing)) {
    for (ARM in arms) cat(ARM, ": missing ", basename(missing[1L]), "\n", sep = "")
    cat("Arm F diagnose complete: no\n")
    return(1L)
  }
  src <- readRDS(source_files[1L])
  items <- as.data.table(src$items)[, .(itemid = as.character(itemid), mu, sd)]
  real <- as.data.table(src$labs)[, .(pid = as.character(pid), itemid = as.character(itemid), z, hours)][is.finite(z) & is.finite(hours)]
  maps <- lapply(split(real$z, real$itemid), function(v) {
    u <- sort(unique(v)); cnt <- as.numeric(table(v)); cum <- cumsum(cnt)
    list(u = u, p = (cum - cnt / 2) / cum[length(cum)])
  })
  score <- function(d) {
    d[, y := {
      m <- maps[[itemid[1L]]]
      qnorm(pmin(pmax(approx(m$u, m$p, z, rule = 2, ties = "ordered")$y, 1e-6), 1 - 1e-6))
    }, by = itemid]
    d
  }
  real <- score(real)
  prep <- function(file) {
    columns <- c("synthetic_patient_id", "synthetic_lab_index", "itemid", "valuenum", "hours_since_series_start")
    d <- fread(file, select = columns, colClasses = list(character = c("synthetic_patient_id", "itemid")), showProgress = FALSE)
    setnames(d, columns, c("pid", "idx", "itemid", "valuenum", "hours"))
    d <- d[is.finite(valuenum) & is.finite(hours) & itemid %in% items$itemid]
    d <- merge(d, items, by = "itemid"); d[, z := (valuenum - mu) / sd]
    setorder(d, pid, itemid, idx)
    score(d[, .(pid, itemid, z, hours)])
  }
  LB <- c("1", "2-3", "4-9", "10-29", "30+")
  stats <- function(d) {
    s <- d[, .(n = .N, lvl = mean(y), sdv = if (.N < 2) NA_real_ else sd(y),
      wv = if (.N < 2) NA_real_ else var(y), first2 = if (.N < 2) NA_real_ else (y[2] - y[1])^2), by = .(pid, itemid)]
    s[, len := as.character(cut(n, c(1, 2, 4, 10, 30, Inf), right = FALSE, labels = LB))]
    s
  }
  dz <- function(d) d[, .(dy = y - shift(y)), by = .(pid, itemid)][is.finite(dy), mean(dy^2)]
  cell <- function(s, col) s[is.finite(get(col)), .(k = .N, q25 = quantile(get(col), .25),
    med = median(get(col)), q75 = quantile(get(col), .75)), by = .(itemid, len)]
  rho <- function(s) s[, .(lvl = cor(log(n), lvl, method = "spearman"),
    sdv = if (sum(n >= 2) < 2L) NA_real_ else cor(log(n[n >= 2]), sdv[n >= 2], method = "spearman")), by = itemid]
  coefs <- function(dir, prefix) rbindlist(lapply(c("lab", "slope"), function(k)
    fread(file.path(dir, paste0(prefix, k, "_coefs.csv")), showProgress = FALSE)[, level := k]))
  s <- coefs(source_dir, "")
  src_acf <- fread(source_files[4L], colClasses = list(character = "itemid"), showProgress = FALSE)[
    n_patients >= 11 & is.finite(acf), .(itemid, bin, acf_src = acf, weight = n_pairs)]
  e_files <- file.path(rep_dir, paste0("E_", c("lab", "slope"), "_coefs.csv"))
  e <- if (all(file.exists(e_files))) coefs(rep_dir, "E_") else NULL
  rs <- stats(real)
  K <- nrow(items)
  complete <- TRUE
  for (ARM in arms) {
    file <- file.path(U, "gen", REP, ARM, paste0("synthetic_", ARM, "_labevents.csv"))
    required <- c(file.path(rep_dir, paste0(ARM, c("_lab_coefs.csv", "_slope_coefs.csv", "_serial_acf.csv"))), e_files, file)
    missing <- required[!file.exists(required)]
    if (length(missing)) {
      cat(ARM, ": missing ", basename(missing[1L]), "\n", sep = "")
      complete <- FALSE
      next
    }
    a <- coefs(rep_dir, paste0(ARM, "_"))
    m <- merge(a, s, by = c("analysis", "term", "level"), suffixes = c("", "_src"))[
      term != "(Intercept)" & is.finite(std_error_src) & std_error_src <= 10]
    m <- merge(m, e[, .(analysis, term, level, estimate_E = estimate)], by = c("analysis", "term", "level"))
    m[, d := abs(estimate - estimate_src) / std_error_src]
    cat("== ", ARM, " (replicate ", REP, ")\n", sep = "")
    for (kind in c("lab", "slope")) {
      k <- m[level == kind]
      near <- if (ARM == "E") "-" else NEAR(k[, mean(abs(estimate - estimate_E) / std_error_src < .25)])
      cat("coef ", if (kind == "lab") "lab  " else "slope", " | median d ", D(median(k$d)),
        " | outside band ", SH(mean(k$d > 1.96 * sqrt(1.1))),
        " | source-null now significant ", SH(k[, mean(p_value[p_value_src >= .05] < .05)]),
        " | within 0.25 source-SE of E ", near, "\n", sep = "")
    }
    x <- merge(fread(file.path(rep_dir, paste0(ARM, "_serial_acf.csv")),
      colClasses = list(character = "itemid"), showProgress = FALSE), src_acf, by = c("itemid", "bin"))[is.finite(acf)]
    cat("acf error ", E5(x[, weighted.mean(abs(acf - acf_src), weight)]), sep = "")
    bins <- c("0-1", "1-6", "6-24", "24-72", "72-336", "336+")
    for (bin_name in bins) {
      b <- x[bin == bin_name]
      direction <- "NA"
      error <- "NA"
      if (nrow(b)) {
        error <- E5(b[, weighted.mean(abs(acf - acf_src), weight)])
        bias <- b[, weighted.mean(acf - acf_src, weight)]
        if (is.finite(bias)) direction <- if (bias < -.01) "under" else if (bias > .01) "over" else "~0"
      }
      cat(" | ", bin_name, "h ", error, " ", direction, sep = "")
    }
    cat("\n")
    syn <- prep(file); ss <- stats(syn)
    cat("series variance syn/real | median ", RF(ss[n >= 4, median(wv, na.rm = TRUE)] / rs[n >= 4, median(wv, na.rm = TRUE)]),
      " | event-weighted ", RF(ss[n >= 2, weighted.mean(wv, n)] / rs[n >= 2, weighted.mean(wv, n)]),
      " | first pair ", RF(mean(ss$first2, na.rm = TRUE) / mean(rs$first2, na.rm = TRUE)),
      " | consecutive ", RF(dz(syn) / dz(real)), " | levels ", RF(var(ss$lvl) / var(rs$lvl)), "\n", sep = "")
    per_lab <- function(col) rbindlist(lapply(items$itemid, function(it) {
      r <- rs[itemid == it][[col]]; v <- ss[itemid == it][[col]]
      r <- r[is.finite(r)]; v <- v[is.finite(v)]
      q <- quantile(r, c(.25, .5, .75))
      data.table(shift = (median(v) - q[2]) / (q[3] - q[1]))
    }))
    cell_counts <- function(col) {
      cm <- merge(cell(rs, col), cell(ss, col), by = c("itemid", "len"), suffixes = c("_r", "_s"))[k_r >= 11 & k_s >= 11]
      cm[, shift := (med_s - med_r) / (q75_r - q25_r)]
      cm[is.finite(shift), .(ok = sum(abs(shift) < .1), total = .N)]
    }
    sd_shift <- per_lab("sdv")$shift; level_shift <- per_lab("lvl")$shift
    level_cells <- cell_counts("lvl"); sd_cells <- cell_counts("sdv")
    cat("series medians | SD ok ", sum(abs(sd_shift) < .1, na.rm = TRUE), "/", K,
      " labs (high ", sum(sd_shift >= .1, na.rm = TRUE), ", low ", sum(sd_shift <= -.1, na.rm = TRUE),
      ") | level ok ", sum(abs(level_shift) < .1, na.rm = TRUE), "/", K,
      " labs (high ", sum(level_shift >= .1, na.rm = TRUE), ", low ", sum(level_shift <= -.1, na.rm = TRUE),
      ") | cells: level ", level_cells$ok, "/", level_cells$total, ", SD ", sd_cells$ok, "/", sd_cells$total, "\n", sep = "")
    r <- merge(rho(rs), rho(ss), by = "itemid", suffixes = c("_r", "_s"))
    cat("series length | level rho ok ", sum(abs(r$lvl_s - r$lvl_r) < .1, na.rm = TRUE), "/", K,
      " | SD rho ok ", sum(abs(r$sdv_s - r$sdv_r) < .1, na.rm = TRUE), "/", K, "\n", sep = "")
  }
  cat("Arm F diagnose complete: ", if (complete) "yes" else "no", "\n", sep = "")
  0L
}
status <- tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage")), error = function(e) {
    cat("Arm F diagnose complete: no\n")
    1L
  })
quit(save = "no", status = status)
