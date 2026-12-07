################################################################################
# Arm C (Bayesian) convergence diagnosis: is the OU block a ridge, and is it confounded with e?
#
# Reads only fit_hyper.rds / fit_params.rds (lab-type- and population-level draws; no patient effects),
# plus series_span_by_item.csv if the run produced it. Works for v1 and v2 fits.
#
# Usage:  Rscript diag_ou_ridge.R /path/to/run_dir
# Output: run_dir/ou_ridge_diagnosis.csv and a short console summary (aggregates only).
#
# Reading it:
#   ridge confirmed if rhat_log_kappa is near 1 while rhat_log_sd_r / rhat_log_ell are high,
#     and cor_log_sdr_log_ell is strongly positive (sd_r and ell move together along kappa = sd_r^2/ell).
#   e-vs-OU confounding if cor_sdr_sde is strongly negative and ell_median >> median_span_h.
################################################################################
suppressPackageStartupMessages({ library(rstan); library(dplyr); library(readr) })
run_dir <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(run_dir)) stop("Usage: Rscript diag_ou_ridge.R /path/to/run_dir")
fit   <- readRDS(file.path(run_dir, "fit_hyper.rds"))
items <- readRDS(file.path(run_dir, "fit_params.rds"))$items
arr   <- as.array(fit)                         # iterations x chains x parameters
pn    <- dimnames(arr)[[3]]
K     <- nrow(items)
get <- function(name, k) { j <- match(sprintf("%s[%d]", name, k), pn); if (is.na(j)) NULL else arr[, , j] }
groups <- unique(sub("\\[.*", "", pn))
cat("Parameter groups in this fit:", paste(groups, collapse = ", "), "\n")
if (!all(c("sd_r", "ell") %in% groups)) stop("This fit has no sd_r/ell draws, so the OU block can't be diagnosed")
# Older fits may lack some groups (e.g. sd_n or sd_e); those columns come out NA instead of failing.
lg <- function(x) if (is.null(x)) NULL else log(x)
R  <- function(x) if (is.null(x)) NA_real_ else Rhat(x)
E  <- function(x) if (is.null(x)) NA_real_ else ess_bulk(x)
Cr <- function(a, b) if (is.null(a) || is.null(b)) NA_real_ else cor(as.vector(a), as.vector(b))
M  <- function(x) if (is.null(x)) NA_real_ else median(x)

rows <- lapply(seq_len(K), function(k) {
  sr <- get("sd_r", k); el <- get("ell", k); se <- get("sd_e", k); sn <- get("sd_n", k)
  lsr <- log(sr); lel <- log(el); lka <- 2 * lsr - lel
  tibble(k = k,
         rhat_log_sd_r = R(lsr), rhat_log_ell = R(lel), rhat_log_kappa = R(lka),
         ess_log_sd_r = E(lsr), ess_log_ell = E(lel), ess_log_kappa = E(lka),
         rhat_log_sd_e = R(lg(se)), rhat_log_sd_n = R(lg(sn)),
         cor_log_sdr_log_ell = Cr(lsr, lel),
         cor_sdr_sde = Cr(sr, se),
         cor_sdr_sdn = Cr(sr, sn),
         ell_median = M(el), sd_r_median = M(sr), sd_e_median = M(se))
})
out <- bind_rows(rows) %>% left_join(items %>% select(k, itemid), by = "k")
span_file <- file.path(run_dir, "series_span_by_item.csv")
if (file.exists(span_file)) {
  span <- read_csv(span_file, show_col_types = FALSE) %>% select(k, median_span_h, share_single_value)
  out <- out %>% left_join(span, by = "k") %>% mutate(ell_over_span = ell_median / median_span_h)
}
write_csv(out, file.path(run_dir, "ou_ridge_diagnosis.csv"))

sp <- get_sampler_params(fit, inc_warmup = FALSE)
cat("Lab types:", K, "\n")
cat("Divergences:", sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
    "| max-treedepth hits:", sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 10))), "\n")
sh <- function(x) mean(x > 1.05, na.rm = TRUE)   # NaN if that group is missing; fixed-ell (v3) lab types are skipped
cat(sprintf("Share with Rhat > 1.05:  log sd_r %.2f | log ell %.2f | log kappa %.2f | log sd_e %.2f | log sd_n %.2f\n",
            sh(out$rhat_log_sd_r), sh(out$rhat_log_ell), sh(out$rhat_log_kappa),
            sh(out$rhat_log_sd_e), sh(out$rhat_log_sd_n)))
cat(sprintf("Median Rhat:             log sd_r %.3f | log ell %.3f | log kappa %.3f\n",
            median(out$rhat_log_sd_r, na.rm = TRUE), median(out$rhat_log_ell, na.rm = TRUE), median(out$rhat_log_kappa, na.rm = TRUE)))
cat(sprintf("Median cor(log sd_r, log ell): %.2f  (strongly positive = ridge)\n", median(out$cor_log_sdr_log_ell, na.rm = TRUE)))
cat(sprintf("Median cor(sd_r, sd_e):        %.2f  (strongly negative = OU absorbing the patient effect)\n", median(out$cor_sdr_sde, na.rm = TRUE)))
if ("ell_over_span" %in% names(out))
  cat(sprintf("Median ell / series span:      %.2f  (>> 1 = OU ~constant within a series)\n", median(out$ell_over_span, na.rm = TRUE)))
cat("Wrote", file.path(run_dir, "ou_ridge_diagnosis.csv"), "\n")
