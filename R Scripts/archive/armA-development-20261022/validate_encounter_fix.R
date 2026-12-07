# Server-only experiment. Numerical output stays in RUN_DIR; never print input values.
root <- '/srv/project/R Scripts'
out <- Sys.getenv('RUN_DIR'); stopifnot(nzchar(out),dir.exists(out))
p <- '/srv/project/runs/armB_baseline/p'
base <- file.path(root,'arm_A_parametric_multivariate_synthetic_copd_revised_dplyrfix.R')
fixed <- file.path(root,'arm_A_parametric_multivariate_synthetic_copd_encounterfix.R')
seeds <- 20260507:20260516
suppressPackageStartupMessages(library(readr))
n_source <- nrow(read_csv(file.path(p,'02_patient_summary_baseline.csv'),show_col_types=FALSE))
get_reg <- function(path,e) {
 xs <- as.list(parse(path)); x <- Filter(function(x) is.call(x) && identical(x[[1]],as.name('<-')) && identical(x[[2]],as.name('fit_copd_regression')),xs)
 eval(x[[1]],e)
}
rows <- list(); checks <- list(); margins <- list()
for (seed in seeds) for (arm in c('baseline','fixed')) {
 path <- if(arm=='baseline') base else fixed
 dir <- file.path(out,paste0(arm,'_',seed)); dir.create(dir)
 Sys.setenv(INPUT_PATIENT_FILE=file.path(p,'02_patient_summary_baseline.csv'),INPUT_EVENT_FILE=file.path(p,'04_baseline_deidentified_release.csv'),OUTPUT_DIR=dir,SYNTHETIC_N_PATIENTS=as.character(n_source),SEED=as.character(seed),GENERATE_EVENT_LEVEL='FALSE')
 code <- readLines(path)
 cut <- grep('^# ------------------------ FIT EVENT-LEVEL CONDITIONAL SAMPLERS',code)
 stopifnot(length(cut)==1)
 e <- new.env(parent=globalenv())
 eval(parse(text=code[seq_len(cut-1)]),e)
 # Direct prediction bypasses fallback, revealing whether the intended model is usable.
 direct <- tryCatch(predict(e$enc_model,newdata=e$pred_pat[,setdiff(names(e$pred_pat),'death_binary'),drop=FALSE],type='response'),error=function(err) NULL)
 get_reg(path,e)
 s <- e$fit_copd_regression(e$patient_df); y <- e$fit_copd_regression(e$syn_pat)
 d <- merge(s,y,by='term',suffixes=c('_source','_synthetic'),all=TRUE)
 d <- d[d$term!='(Intercept)',]
 d$standardized_difference <- abs(d$estimate_synthetic-d$estimate_source)/d$std_error_source
 lo_s <- d$estimate_source-1.96*d$std_error_source; hi_s <- d$estimate_source+1.96*d$std_error_source
 lo_y <- d$estimate_synthetic-1.96*d$std_error_synthetic; hi_y <- d$estimate_synthetic+1.96*d$std_error_synthetic
 w <- pmax(0,pmin(hi_s,hi_y)-pmax(lo_s,lo_y))
 d$interval_overlap <- .5*(w/(hi_s-lo_s)+w/(hi_y-lo_y))
 d$sign_agreement <- sign(d$estimate_source)==sign(d$estimate_synthetic)
 d$significance_agreement <- (d$p_value_source<.05)==(d$p_value_synthetic<.05)
 d$seed <- seed; d$arm <- arm; rows[[length(rows)+1]] <- d
 # Fit convergence explicitly, rather than inferring it from finite coefficients.
 check_glm <- function(df) {
  df$copd_binary <- as.integer(df$copd_public=='Yes')
  m <- glm(copd_binary~factor(gender_public)+factor(age_group_k5)+factor(race_group_k5)+factor(insurance_group)+n_encounters+n_labs,data=df,family=binomial())
  isTRUE(m$converged)
 }
 checks[[length(checks)+1]] <- data.frame(seed,arm,encounter_converged=isTRUE(e$enc_model$converged),direct_prediction_ok=!is.null(direct)&&all(is.finite(direct)),means_vary=!is.null(direct)&&diff(range(direct))>1e-8,regression_ok=check_glm(e$patient_df)&&check_glm(e$syn_pat)&&all(is.finite(d$standardized_difference))&&all(is.finite(d$interval_overlap)))
 margins[[length(margins)+1]] <- data.frame(seed,arm,encounter_mean_relative_error=abs(mean(e$syn_pat$n_encounters)-mean(e$patient_df$n_encounters))/max(1e-12,abs(mean(e$patient_df$n_encounters))),mortality_prevalence_error=abs(mean(e$syn_pat$deceased_public=='Yes')-mean(e$patient_df$deceased_public=='Yes')))
 rm(e); gc()
}
r <- do.call(rbind,rows); cks <- do.call(rbind,checks); m <- do.call(rbind,margins)
write_csv(r,file.path(out,'coefficient_comparison.csv')); write_csv(cks,file.path(out,'execution_checks.csv')); write_csv(m,file.path(out,'marginal_checks.csv'))
b <- r[r$arm=='baseline' & r$term=='n_encounters',]; f <- r[r$arm=='fixed' & r$term=='n_encounters',]
stopifnot(identical(b$seed,f$seed),nrow(b)==10)
oth <- function(arm) median(r$standardized_difference[r$arm==arm & r$term!='n_encounters'])
med <- function(arm,col) median(m[m$arm==arm,col])
flags <- c(
 all_fixed_encounter_models_converged=all(cks$encounter_converged[cks$arm=='fixed']),
 all_fixed_direct_predictions_succeeded=all(cks$direct_prediction_ok[cks$arm=='fixed']),
 all_fixed_encounter_means_vary=all(cks$means_vary[cks$arm=='fixed']),
 all_regressions_converged_and_terms_finite=all(cks$regression_ok),
 median_encounter_standardized_difference_improved=median(f$standardized_difference)<median(b$standardized_difference),
 median_encounter_interval_overlap_improved=median(f$interval_overlap)>median(b$interval_overlap),
 encounter_difference_improved_in_at_least_8_of_10_pairs=sum(f$standardized_difference<b$standardized_difference)>=8,
 nonencounter_median_difference_increase_at_most_0_25=oth('fixed')-oth('baseline')<=.25,
 encounter_mean_relative_error_no_worse=med('fixed','encounter_mean_relative_error')<=med('baseline','encounter_mean_relative_error'),
 mortality_prevalence_error_increase_at_most_0_01=med('fixed','mortality_prevalence_error')-med('baseline','mortality_prevalence_error')<=.01)
# Only predeclared boolean verdicts are suitable for viewing outside the server.
writeLines(paste(names(flags),ifelse(!is.na(flags)&flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
