# Gate v1: validity and disclosure-risk vetoes cannot be offset by utility (see GATE.md).
# Usage: Rscript gate.R <U> <privacy_root> <arm> [<control_privacy_root>]
# Reads machine-readable bar reports; writes <U>/summary/gate_<arm>.txt and prints only the verdict.
GATE_VERSION <- "1"
VALIDITY <- c("no impossible records in any replicate", "every real patient category present in every replicate")
PRIVACY <- c(
  "membership profile mean AUC <= 0.60 (project rule)",
  paste0("membership ", c("panel", "schedule", "presence", "counts"), " mean AUC <= 0.55 (project rule)"),
  "membership trajectory mean AUC <= 0.60 (project rule)",
  paste0("membership ", c("panel", "schedule", "presence", "counts"),
    " members caught at 1% false alarms <= 5% (project rule)"),
  paste0("attribute ", c("copd", "deceased"), " seen minus held-out accuracy <= 5 points"),
  "membership calibrated profile mean AUC <= 0.60 (project rule)",
  "membership calibrated schedule mean AUC <= 0.55 (project rule)",
  "membership calibrated trajectory mean AUC <= 0.60 (project rule)",
  "singling out normalised excess risk <= 0.09 (project rule)",
  "linkability normalised excess risk <= 0.09 (project rule)")
UTILITY <- c(unlist(lapply(c("patient", "lab"), function(level) paste("primary", level,
  c("CI overlap > 0.5", "max gap inside band", "sign+significance agreement >= 80%", "CART standardized pMSE < 2"))),
  use.names = FALSE), paste0("tstr ", c("copd", "deceased"), " AUROC within 0.05 of real-trained"))
HELD <- c("death", "labcount", "abnormal", "variability", "crosslab", "next10lab", "next10slope")
LEVEL2 <- unlist(lapply(c("slope", HELD), function(family) paste("level2", family,
  c("CI overlap > 0.5", "at least 95% of coefficients inside band", "sign+significance agreement >= 80%"))),
  use.names = FALSE)
PRIMARY_TWINS <- c(unlist(lapply(c("patient", "lab"), function(level) paste(level,
  c("IO combined > 0.5", "max d combined inside band", "sign+significance agreement >= 80%"))),
  use.names = FALSE), "patient cart standardized pMSE < 2", "lab cart_xperm standardized pMSE < 2")
LEVEL2_TWINS <- c("slope IO combined > 0.5", "slope sign+significance agreement >= 80%",
  unlist(lapply(HELD, function(family) paste("held", family,
    c("CI overlap > 0.5", "sign+significance agreement >= 80%"))), use.names = FALSE))
stopifnot(length(VALIDITY) == 2L, length(PRIVACY) == 17L, length(UTILITY) == 10L, length(LEVEL2) == 24L)

yn <- function(x) if (isTRUE(x)) "yes" else "no"
bar_rows <- function(d) d[d$kind %in% "bar", c("label", "pass"), drop = FALSE]
label_pass <- function(d, label) {
  rows <- d[d$label %in% label, , drop = FALSE]
  nrow(rows) > 0L && all(rows$pass %in% TRUE)
}
label_results <- function(d, labels) setNames(vapply(labels, function(label) label_pass(d, label), logical(1)), labels)

# Missing, unknown and conflicting duplicate results must never silently pass.
local({
  d <- data.frame(label = c("yes", "duplicate", "duplicate", "unknown"), pass = c(TRUE, TRUE, FALSE, NA))
  stopifnot(label_pass(d, "yes"), !label_pass(d, "duplicate"), !label_pass(d, "unknown"), !label_pass(d, "missing"))
})

read_lines <- function(path, columns) {
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) stop(paste("gate inputs invalid:", path), call. = FALSE))
  if (!all(columns %in% names(d)) || anyNA(d$label) || anyNA(d$kind) ||
      !all(d$kind %in% c("bar", "info"))) stop(paste("gate inputs invalid:", path), call. = FALSE)
  d
}

gate_main <- function(args) {
  if (!length(args) %in% c(3L, 4L))
    stop("Usage: gate.R <U> <privacy_root> <arm> [<control_privacy_root>]", call. = FALSE)
  U <- args[1L]; privacy_root <- args[2L]; ARM <- args[3L]
  if (!nzchar(ARM) || grepl("_", ARM)) stop("Invalid arguments", call. = FALSE)
  paths <- c(file.path(U, "summary", paste0("bars_", ARM, ".csv")),
    file.path(privacy_root, "summary", paste0("attacks_", ARM, "_lines.csv")))
  if (length(args) == 4L) paths <- c(paths, file.path(args[4L], "summary", paste0("attacks_", ARM, "_lines.csv")))
  for (path in paths) if (!file.exists(path)) {
    message(paste("gate inputs missing:", path))
    return(2L)
  }
  bars <- read_lines(paths[1L], c("section", "label", "pass", "kind"))
  attacks <- read_lines(paths[2L], c("label", "pass", "kind"))
  control <- if (length(paths) == 3L) bar_rows(read_lines(paths[3L], c("label", "pass", "kind"))) else NULL
  all_bars <- rbind(bar_rows(bars), bar_rows(attacks))
  diag <- unique(bars$label[bars$kind %in% "bar" & bars$section %in% c("CALIBRATED", "ORIGINAL", "HELD-OUT", "SHAPE", "TABLES")])
  diag <- diag[!grepl("(IO single > 0.5|share above band <= 10%|share below band <= 50%)$", diag)]
  diag <- setdiff(diag, c(PRIMARY_TWINS, LEVEL2_TWINS))
  if (length(diag) != 46L) stop("gate diagnostics must contain 46 distinct labels", call. = FALSE)
  stopifnot(length(diag) == 46L)
  validity <- label_results(all_bars, VALIDITY)
  privacy <- label_results(all_bars, PRIVACY)
  utility <- label_results(all_bars, UTILITY)
  level2 <- label_results(all_bars, LEVEL2)
  diagnostics <- label_results(bar_rows(bars), diag)
  level1 <- c(validity, privacy, utility)
  pass1 <- all(level1); pass2 <- pass1 && all(level2)
  failures <- function(prefix, results) {
    labels <- names(results)[!results]
    if (!length(labels)) return(character())
    paste0(prefix, ": ", ifelse(labels %in% all_bars$label, "", "missing: "), labels)
  }
  flags <- function(label) {
    if (is.null(control)) return("-")
    rows <- control[control$label %in% label, , drop = FALSE]
    yn(nrow(rows) > 0L && all(rows$pass %in% FALSE))
  }
  lines <- c(
    sprintf("GATE v%s %s", GATE_VERSION, ARM),
    "== LEVEL 1 (required for any release)",
    sprintf("%s validity: %d/2", ARM, sum(validity)),
    sprintf("%s privacy veto: %d/17", ARM, sum(privacy)),
    sprintf("%s utility (Daniel's 8 + train-on-synthetic): %d/10", ARM, sum(utility)),
    sprintf("%s level 1 passes: %s", ARM, yn(pass1)),
    "== LEVEL 2 (broad research use)",
    sprintf("%s held-out and slope checks: %d/24", ARM, sum(level2)),
    sprintf("%s level 2 passes: %s", ARM, yn(pass2)),
    "== DIAGNOSTICS (reported, never gating)",
    sprintf("%s distinct diagnostics passed: %d/46", ARM, sum(diagnostics)),
    "== NOT PASSED",
    failures("level 1", level1), failures("level 2", level2), failures("diagnostic", diagnostics),
    "== POSITIVE CONTROL (not a bar)",
    sprintf("%s plain schedule membership flags the pre-fix generator: %s", ARM,
      flags("membership schedule mean AUC <= 0.55 (project rule)")),
    sprintf("%s calibrated schedule membership flags the pre-fix generator: %s", ARM,
      flags("membership calibrated schedule mean AUC <= 0.55 (project rule)")),
    sprintf("%s linkability flags the pre-fix generator: %s", ARM,
      flags("linkability normalised excess risk <= 0.09 (project rule)")),
    sprintf("%s gate level reached: %d", ARM, if (pass2) 2L else if (pass1) 1L else 0L))
  writeLines(lines, file.path(U, "summary", paste0("gate_", ARM, ".txt")))
  cat(paste0(lines, "\n"), sep = "")
  0L
}

if (sys.nframe() == 0L) {
  status <- tryCatch(gate_main(commandArgs(trailingOnly = TRUE)),
    error = function(e) { message(conditionMessage(e)); 1L })
  quit(save = "no", status = status)
}
