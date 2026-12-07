# Yes/no checks on the Bayesian Arm C outputs. Prints only yes/no against thresholds written here.
d <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "/srv/project/runs/arm_Cb/main/mcmc"
yn <- function(x) ifelse(isTRUE(x), "yes", "no")
g <- read.csv(file.path(d, "fit_diagnostics.csv"))
cat("FIT\n")
cat("  converged (max Rhat < 1.05):                          ", yn(g$max_rhat < 1.05), "\n")
cat("  enough effective draws (min n_eff > 100):             ", yn(g$min_n_eff > 100), "\n")
cat("  no divergences / fewer than 1% divergent:             ", yn(g$n_divergent == 0), "/", yn(g$n_divergent < 20), "\n")
cat("  no max-treedepth hits:                                ", yn(g$max_treedepth_hits == 0), "\n")
cat("  finished in under 2 h / under 6 h:                    ", yn(g$fit_minutes < 120), "/", yn(g$fit_minutes < 360), "\n")
gg <- read.csv(file.path(d, "fit_diagnostics_by_group.csv"))
cat("FIT BY PARAMETER GROUP (converged = max Rhat < 1.05; mostly = <10% of its params over 1.05)\n")
for (j in seq_len(nrow(gg))) cat(sprintf("  %-10s converged: %-3s  mostly: %-3s  min n_eff > 100: %s\n", gg$group[j],
  yn(gg$max_rhat[j] < 1.05), yn(gg$share_rhat_over_1.05[j] < .1), yn(gg$min_n_eff[j] > 100)))
if (!file.exists(file.path(d, "validation_Cb_summary.csv"))) {
  cat("generation: not run (gate)\n")
  quit(save = "no", status = 0)
}
s <- read.csv(file.path(d, "validation_Cb_summary.csv"))
v <- function(m, col) s[[col]][s$metric == m]
cs <- read.csv(file.path(d, "validation_Cb_covariate_effects_summary.csv"))
cat("COVERAGE\n")
cat("  >90% of synthetic rows with numeric lab types modelled:", yn(v("share_numeric_rows_modelled", "C") > .9), "\n")
cat("SERIAL (vs real)\n")
cat("  per-step phi within 0.10:                             ", yn(abs(v("pooled_phi_per_step", "C") - v("pooled_phi_per_step", "real")) < .10), "\n")
cat("  patient share within 0.05 / 0.10:                     ", yn(abs(v("pooled_patient_share", "C") - v("pooled_patient_share", "real")) < .05), "/",
    yn(abs(v("pooled_patient_share", "C") - v("pooled_patient_share", "real")) < .10), "\n")
cat("  time gaps: median within 25% of real:                 ", yn(abs(v("gap_median_log_ratio", "C")) < log(1.25)), "\n")
cat("CROSS-LAB CORRELATION\n")
cat("  C closer to real than A:                              ", yn(v("category_corr_mean_abs_diff", "C") < v("category_corr_mean_abs_diff", "A")), "\n")
cat("  C mean abs diff < 0.10:                               ", yn(v("category_corr_mean_abs_diff", "C") < .10), "\n")
cat("COVARIATE EFFECTS\n")
cat("  C closer to real than A (median abs diff):            ", yn(v("covariate_effect_median_abs_diff", "C") < v("covariate_effect_median_abs_diff", "A")), "\n")
copd <- cs[grepl("copd", cs$term), ]
cat("  COPD effect: C's median has the real median's sign:   ", yn(all(sign(copd$median_C) == sign(copd$median_real))), "\n")
cat("  COPD effect: across lab types C tracks real (cor>.5): ", yn(all(copd$cor_real_C_across_items > .5)), "\n")
