# Targeted in/out disclosure attack, stage 1 only: patient profiles and schedules are inherited by every arm.
# Lab values are not covered. Targets use base + 900; in builds base + 1000 + b; out builds base + 2000 + 100*t + b.
# Usage: Rscript outlier.R targets|drop|score|report <mode arguments>; values go only to CSV files.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
self_dir <- dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))
source(file.path(self_dir, "attacks.R"))

outlier_integer <- function(x) {
  if (length(x) != 1L || is.na(x) || !grepl("^[1-9][0-9]*$", x)) stop("Invalid outlier index")
  n <- suppressWarnings(as.integer(x))
  if (is.na(n)) stop("Invalid outlier index")
  n
}

outlier_read <- function(path) {
  read_csv(path, col_types = cols(.default = col_character()), na = character(), progress = FALSE)
}

outlier_summary <- function(scores) {
  scores %>% group_by(target, kind) %>% summarise(
    profile_auc = auc(-d_profile[world == "in"], -d_profile[world == "out"]),
    schedule_auc = auc(-d_schedule[world == "in"], -d_schedule[world == "out"]),
    cell_only_in = all(cell_present[world == "in"]) && !any(cell_present[world == "out"]),
    .groups = "drop") %>%
    mutate(profile_distinguishable = profile_auc >= .90, schedule_distinguishable = schedule_auc >= .90)
}

local({
  toy <- tibble(world = rep(c("in", "out"), each = 2L), t = c(0L, 0L, 1L, 1L), target = 1L, kind = "rare",
                d_profile = c(0, 0, 10, 10), d_schedule = c(0, 0, 10, 10),
                cell_present = c(TRUE, TRUE, FALSE, FALSE))
  r <- outlier_summary(toy)
  stopifnot(r$profile_auc == 1, r$schedule_auc == 1, r$profile_distinguishable,
            r$schedule_distinguishable, r$cell_only_in)
})

outlier_main <- function(args) {
  if (!length(args)) stop("Missing outlier mode")
  mode <- args[1]
  if (mode == "targets") {
    if (length(args) != 3L) stop("Invalid targets arguments")
    n <- outlier_integer(Sys.getenv("OUTLIER_TARGETS_EACH", "5"))
    pt <- clean_patients(outlier_read(file.path(args[2], "patients.csv")), "patient_id")
    if (anyDuplicated(pt$pid) || n > floor(nrow(pt) / 2)) stop("Insufficient outlier targets")
    ranked <- pt %>% group_by(gender, age_band, copd) %>% mutate(cell_size = n()) %>%
      ungroup() %>% arrange(cell_size, pid)
    rare <- head(ranked$pid, n)
    set.seed(PRIVACY_SEED_BASE + 900L)
    pool <- sort(setdiff(pt$pid, rare))
    random <- pool[sample.int(length(pool), n)]
    targets <- tibble(t = seq_len(2L * n), patient_id = c(rare, random), kind = rep(c("rare", "random"), each = n))
    dir.create(dirname(args[3]), recursive = TRUE, showWarnings = FALSE)
    write_csv(targets, args[3])
    cat("targets.csv\n")
  } else if (mode == "drop") {
    if (length(args) != 5L) stop("Invalid drop arguments")
    targets <- outlier_read(args[3])
    t <- outlier_integer(args[4])
    id <- targets$patient_id[targets$t == as.character(t)]
    if (length(id) != 1L) stop("Unknown outlier target")
    pt <- outlier_read(file.path(args[2], "patients.csv"))
    ev <- outlier_read(file.path(args[2], "events.csv"))
    if (sum(pt$patient_id == id) != 1L) stop("Unknown outlier patient")
    dir.create(args[5], recursive = TRUE, showWarnings = FALSE)
    write_csv(pt %>% filter(patient_id != id), file.path(args[5], "patients.csv"))
    write_csv(ev %>% filter(patient_id != id), file.path(args[5], "events.csv"))
  } else if (mode == "score") {
    if (length(args) != 8L || !args[5] %in% c("in", "out")) stop("Invalid score arguments")
    real <- read_real(args[2]); targets <- outlier_read(args[3]); syn <- read_syn(args[4])
    world <- args[5]; b <- outlier_integer(args[7])
    t <- if (world == "in") 0L else outlier_integer(args[6])
    if (world == "in" && args[6] != "0") stop("Invalid in-world target")
    if (world == "out") targets <- targets[targets$t == as.character(outlier_integer(args[6])), , drop = FALSE]
    if (!nrow(targets) || !nrow(syn$pt)) stop("Missing outlier patients")
    query <- real$pt[match(targets$patient_id, real$pt$pid), , drop = FALSE]
    if (anyNA(query$pid)) stop("Unknown outlier patient")
    stats <- real$ev %>% group_by(itemid) %>% summarise(n_patients = n_distinct(pid), sd = sd(value), .groups = "drop") %>%
      filter(n_patients >= MIN_PATIENTS, is.finite(sd), sd > 0)
    eligible <- sort(stats$itemid)
    scale <- vapply(real$pt[COUNTS], function(x) sd(log1p(x)), numeric(1)); scale[!is.finite(scale) | scale <= 0] <- 1
    d_profile <- unlist(profile_nearest(profile_parts(query, scale, CATEGORICAL),
                                        profile_parts(syn$pt, scale, CATEGORICAL), min))
    sched <- function(ev, pids) cbind(log1p(count_matrix(ev, pids, eligible)), log1p(longest_span(ev, pids)))
    d_schedule <- nn_l1(sched(real$ev, query$pid), sched(syn$ev, syn$pt$pid))
    cell_present <- vapply(seq_len(nrow(query)), function(i) {
      any(syn$pt$gender == query$gender[i] & syn$pt$age_band == query$age_band[i] & syn$pt$copd == query$copd[i])
    }, logical(1))
    if (any(!is.finite(d_profile)) || any(!is.finite(d_schedule)) || anyNA(cell_present)) stop("Outlier score unavailable")
    scores <- tibble(world = world, t = t, b = b, target = as.integer(targets$t),
                     d_profile = d_profile, d_schedule = d_schedule, cell_present = cell_present, kind = targets$kind)
    dir.create(dirname(args[8]), recursive = TRUE, showWarnings = FALSE)
    write_csv(scores, args[8])
  } else if (mode == "report") {
    if (length(args) != 3L) stop("Invalid report arguments")
    files <- list.files(args[2], pattern = "\\.csv$", full.names = TRUE)
    if (!length(files)) stop("Missing outlier scores")
    scores <- bind_rows(lapply(files, outlier_read)) %>%
      mutate(t = as.integer(t), b = as.integer(b), target = as.integer(target), d_profile = as.numeric(d_profile),
             d_schedule = as.numeric(d_schedule), cell_present = as.logical(cell_present))
    if (!all(scores$world %in% c("in", "out")) || !all(scores$kind %in% c("rare", "random")) ||
        anyNA(scores) || any(!is.finite(scores$d_profile)) || any(!is.finite(scores$d_schedule)) ||
        any(scores$target < 1L | scores$b < 1L) ||
        any(scores$t[scores$world == "in"] != 0L) ||
        any(scores$t[scores$world == "out"] != scores$target[scores$world == "out"]) ||
        anyDuplicated(scores[c("world", "t", "b", "target")])) stop("Invalid outlier scores")
    complete <- scores %>% group_by(target, kind) %>%
      summarise(in_world = any(world == "in"), out_world = any(world == "out"),
                same_builds = setequal(b[world == "in"], b[world == "out"]), .groups = "drop")
    if (!all(complete$in_world & complete$out_world & complete$same_builds) || anyDuplicated(complete$target) ||
        !all(c("rare", "random") %in% complete$kind)) stop("Incomplete outlier scores")
    summary <- outlier_summary(scores)
    lines <- character()
    for (kind in c("rare", "random")) {
      for (view in c("profile", "schedule")) {
        ok <- any(summary[[paste0(view, "_distinguishable")]][summary$kind == kind])
        lines <- c(lines, sprintf("outlier attack %s targets: any distinguishable on %s (in/out AUC >= 0.90) (not a bar): %s", kind, view, yn(ok)))
      }
    }
    for (kind in c("rare", "random")) {
      ok <- any(summary$cell_only_in[summary$kind == kind])
      lines <- c(lines, sprintf("outlier attack %s targets: any whose gender x age band x COPD cell appears only when the patient is in the data (not a bar): %s", kind, yn(ok)))
    }
    dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
    write_csv(summary, file.path(args[3], "outlier_attack.csv"))
    writeLines(lines, file.path(args[3], "outlier_attack.txt"))
    cat(paste0(lines, collapse = "\n"), "\n", sep = "")
  } else stop("Unknown outlier mode")
}

if (sys.nframe() == 0L) {
  tryCatch(withCallingHandlers(outlier_main(commandArgs(trailingOnly = TRUE)), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { message("outlier complete: no"); quit(save = "no", status = 1L) })
}
