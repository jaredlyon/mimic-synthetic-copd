suppressPackageStartupMessages({library(dplyr); library(readr)})

pair_cor <- function(means, a, b) {
  x <- means[means$itemid == a, c("pid", "z")]
  y <- means[means$itemid == b, c("pid", "z")]
  both <- inner_join(x, y, by = "pid", suffix = c("_a", "_b")) %>% filter(is.finite(z_a), is.finite(z_b))
  if (nrow(both) < 11L) NA_real_ else cor(both$z_a, both$z_b)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L || !args[1L] %in% c("rep", "summary") ||
      (args[1L] == "rep" && length(args) != 5L) ||
      (args[1L] == "summary" && length(args) < 3L) || any(!nzchar(args))) {
    message("Usage: crosslab.R rep <U> <ARM> <REP> <labevents.csv> | summary <U> <ARM>...")
    stop("Invalid arguments")
  }
  U <- args[2L]
  if (args[1L] == "rep") {
    message("Computing cross-lab diagnostic")
    ARM <- args[3L]; REP <- args[4L]
    src <- readRDS(file.path(U, "source", "source.rds"))
    real <- src$labs %>% filter(is.finite(z)) %>% mutate(pid = as.character(pid), itemid = as.character(itemid)) %>%
      group_by(pid, itemid) %>% summarise(z = mean(z), .groups = "drop")
    items <- src$items %>% mutate(itemid = as.character(itemid))
    syn <- read_csv(args[5L], col_types = cols(.default = col_character()), progress = FALSE,
      col_select = c(synthetic_patient_id, itemid, valuenum)) %>%
      transmute(pid = synthetic_patient_id, itemid, valuenum = as.numeric(valuenum)) %>%
      filter(is.finite(valuenum), itemid %in% items$itemid) %>%
      inner_join(items %>% select(itemid, mu, sd), by = "itemid") %>%
      mutate(z = (valuenum - mu) / sd) %>% group_by(pid, itemid) %>% summarise(z = mean(z), .groups = "drop")
    ids <- sort(items$itemid)
    pairs <- if (length(ids) >= 2L) combn(ids, 2L, simplify = FALSE) else list()
    out <- bind_rows(tibble(lab_a = character(), lab_b = character(), r_real = double(), r_syn = double()),
      lapply(pairs, function(pair) tibble(lab_a = pair[1L], lab_b = pair[2L],
        r_real = pair_cor(real, pair[1L], pair[2L]), r_syn = pair_cor(syn, pair[1L], pair[2L]))))
    dir.create(file.path(U, "crosslab"), recursive = TRUE, showWarnings = FALSE)
    path <- file.path(U, "crosslab", paste0(REP, "_", ARM, ".csv"))
    write_csv(out, path)
    message(basename(path))
  } else {
    arms <- args[-c(1L, 2L)]
    errors <- setNames(vapply(arms, function(arm) {
      files <- list.files(file.path(U, "crosslab"), full.names = TRUE)
      files <- files[endsWith(basename(files), paste0("_", arm, ".csv"))]
      reps <- vapply(files, function(path) {
        d <- read_csv(path, show_col_types = FALSE, progress = FALSE)
        keep <- is.finite(d$r_real) & is.finite(d$r_syn)
        if (any(keep)) mean(abs(d$r_syn[keep] - d$r_real[keep])) else NA_real_
      }, numeric(1))
      if (any(is.finite(reps))) median(reps[is.finite(reps)]) else NA_real_
    }, numeric(1)), arms)
    dir.create(file.path(U, "summary"), recursive = TRUE, showWarnings = FALSE)
    con <- file(file.path(U, "summary", "crosslab.txt"), open = "wt")
    sink(con, split = TRUE)
    on.exit({ sink(); close(con) }, add = TRUE)
    yn <- function(x) if (isTRUE(x)) "yes" else "no"
    for (arm in arms) {
      cat(sprintf("%s cross-lab error < 0.1: %s\n", arm, yn(is.finite(errors[[arm]]) && errors[[arm]] < .1)))
      if (arm != "E" && "E" %in% arms) {
        cat(sprintf("%s cross-lab error <= E: %s\n", arm,
          yn(is.finite(errors[[arm]]) && is.finite(errors[["E"]]) && errors[[arm]] <= errors[["E"]])))
      }
    }
  }
  message("Arm F crosslab complete: yes")
}
tryCatch(withCallingHandlers(main(), warning = function(w) invokeRestart("muffleWarning")),
  error = function(e) { message("Arm F crosslab complete: no"); quit(save = "no", status = 1L) })
