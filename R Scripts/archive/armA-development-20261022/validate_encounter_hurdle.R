# All project-derived output stays on server. Run with stdout/stderr redirected.
root<-'/srv/project/R Scripts'
source(file.path(root,'diagnose_encounter_relationship.R'))
assert_complete_cohort<-function(d,prepared) {
 counts<-c('n_encounters','n_labs','n_rows_patient')
 ok<-all(vapply(d[counts],function(x)all(is.finite(x)&x>=0&x==floor(x)),logical(1)))
 if(!ok || nrow(prepared$model)!=nrow(d))stop('Cohort integrity failed: invalid count fields or excluded regression rows; utility comparison aborted.',call.=FALSE)
 invisible(TRUE)
}
main_hurdle<-function(){
 out<-Sys.getenv('RUN_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 p<-'/srv/project/runs/armB_baseline/p';old<-'/srv/project/runs/armA_encounterfix_20261022'
 path<-file.path(root,'arm_A_parametric_multivariate_synthetic_copd_hurdle.R')
 raw<-read.csv(file.path(p,'02_patient_summary_baseline.csv'));src<-prepare(raw);assert_complete_cohort(raw,src)
 sf<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(src$model,s))
 groups<-list(transform(group_summary(src$all),arm='source',seed=NA_integer_));regs<-list();allterms<-list();margins<-list();fits<-list();warns<-data.frame(seed=integer(),stage=character(),message=character())
 record_fit<-function(f,arm,seed,spec)data.frame(arm,seed,spec,valid=f$valid,converged=f$converged,full_rank=f$full_rank,warnings=f$warnings)
 for(s in names(sf))fits[[length(fits)+1]]<-record_fit(sf[[s]],'source',NA_integer_,s)
 code<-readLines(path);cut<-grep('^# ------------------------ FIT EVENT-LEVEL CONDITIONAL SAMPLERS',code);stopifnot(length(cut)==1)
 xs<-as.list(parse(path));reg_fn<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('fit_copd_regression')),xs)[[1]]
 for(seed in 20260507:20260516){
  od<-file.path(out,paste0('hurdle_',seed));dir.create(od)
  Sys.setenv(INPUT_PATIENT_FILE=file.path(p,'02_patient_summary_baseline.csv'),INPUT_EVENT_FILE=file.path(p,'04_baseline_deidentified_release.csv'),OUTPUT_DIR=od,SYNTHETIC_N_PATIENTS=as.character(nrow(raw)),SEED=as.character(seed),GENERATE_EVENT_LEVEL='FALSE')
  e<-new.env(parent=globalenv())
  withCallingHandlers(eval(parse(text=code[seq_len(cut-1)]),e),warning=function(w){warns<<-rbind(warns,data.frame(seed,stage='generation',message=conditionMessage(w)));invokeRestart('muffleWarning')})
  pars<-e$hurdle_parameters(e$enc_model,e$pred_pat);stopifnot(isTRUE(e$enc_model$converged),all(is.finite(pars$mu)))
  eval(reg_fn,e);ss<-e$fit_copd_regression(e$patient_df)
  for(arm in c('fixed','hurdle')){
   d<-if(arm=='hurdle')as.data.frame(e$syn_pat) else read.csv(file.path(old,paste0('fixed_',seed),'synthetic_A_parametric_patients.csv'))
   dd<-prepare(d,src$levels);assert_complete_cohort(d,dd);groups[[length(groups)+1]]<-transform(group_summary(dd$all),arm=arm,seed=seed)
   ff<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(dd$model,s))
   stopifnot(identical(ff$full$rows,ff$reduced$rows))
   for(s in names(ff)){
    regs[[length(regs)+1]]<-cbind(data.frame(arm,seed,spec=s),compare(sf[[s]],ff[[s]]))
    fits[[length(fits)+1]]<-record_fit(ff[[s]],arm,seed,s)
   }
   yy<-e$fit_copd_regression(d);tt<-merge(ss,yy,by='term',suffixes=c('_source','_synthetic'),all=TRUE);tt<-tt[tt$term!='(Intercept)',]
   tt$standardized_difference<-abs(tt$estimate_synthetic-tt$estimate_source)/tt$std_error_source;tt$arm<-arm;tt$seed<-seed;allterms[[length(allterms)+1]]<-tt
   margins[[length(margins)+1]]<-data.frame(arm,seed,mean_relative_error=abs(mean(d$n_encounters)-mean(e$patient_df$n_encounters))/max(mean(e$patient_df$n_encounters),1e-12),mortality_error=abs(mean(d$deceased_public=='Yes')-mean(e$patient_df$deceased_public=='Yes')))
  }
  rm(e);gc()
 }
 g<-do.call(rbind,groups);r<-do.call(rbind,regs);f<-do.call(rbind,fits);t<-do.call(rbind,allterms);m<-do.call(rbind,margins)
 er<-do.call(rbind,lapply(c('mean','sd','median','zero_fraction','p90','p95','p99'),function(metric){
  a<-g[g$arm=='source',c('copd',metric)];names(a)[2]<-'source_value'
  b<-g[g$arm!='source',c('arm','seed','copd',metric)];names(b)[4]<-'synthetic_value'
  z<-merge(b,a,by='copd');z$metric<-metric;z$absolute_error<-abs(z$synthetic_value-z$source_value);z
 }))
 valid<-all(f$valid)&&all(r$valid)&&all(is.finite(t$standardized_difference))
 flags<-c(all_hurdle_fits_and_predictions_valid=TRUE,all_regressions_valid_and_terms_finite=valid,all_groups_at_least_11=!any(g$suppressed),no_regression_warnings=all(f$warnings==0),no_generation_warnings=nrow(warns)==0)
 for(spec in c('full','reduced')){
  a<-r[r$arm=='fixed'&r$spec==spec,];b<-r[r$arm=='hurdle'&r$spec==spec,];stopifnot(identical(a$seed,b$seed))
  flags[paste0(spec,'_median_encounter_standardized_error_improved')]<-valid&&median(b$absolute_standardized_gap)<median(a$absolute_standardized_gap)
  flags[paste0(spec,'_median_interval_overlap_improved')]<-valid&&median(b$interval_overlap)>median(a$interval_overlap)
  if(spec=='full')flags['full_encounter_error_improved_in_at_least_8_of_10_pairs']<-valid&&sum(b$absolute_standardized_gap<a$absolute_standardized_gap)>=8
 }
 for(metric in c('mean','sd','zero_fraction','p95','p99')){
  imp<-vapply(c('No','Yes'),function(gr){z<-er[er$copd==gr&er$metric==metric,];all(is.finite(z$absolute_error))&&median(z$absolute_error[z$arm=='hurdle'])<median(z$absolute_error[z$arm=='fixed'])},logical(1))
  flags[paste0('both_groups_median_',metric,'_error_improved')]<-all(imp)
  for(i in 1:2)flags[paste0(c('No','Yes')[i],'_median_',metric,'_error_improved')]<-imp[i]
 }
 oth<-function(arm)median(t$standardized_difference[t$arm==arm&t$term!='n_encounters'])
 flags['nonencounter_error_increase_at_most_0_25']<-valid&&oth('hurdle')-oth('fixed')<=.25
 flags['mortality_error_increase_at_most_0_01']<-median(m$mortality_error[m$arm=='hurdle'])-median(m$mortality_error[m$arm=='fixed'])<=.01
 flags['encounter_mean_relative_error_no_worse']<-median(m$mean_relative_error[m$arm=='hurdle'])<=median(m$mean_relative_error[m$arm=='fixed'])
 for(nm in c('encounter_by_copd','group_errors','regression_comparisons','all_term_comparisons','fit_diagnostics','marginal_checks','generation_warnings')){
  obj<-switch(nm,encounter_by_copd=g,group_errors=er,regression_comparisons=r,all_term_comparisons=t,fit_diagnostics=f,marginal_checks=m,generation_warnings=warns)
  write.csv(obj,file.path(out,paste0(nm,'.csv')),row.names=FALSE)
 }
 writeLines(paste(names(flags),ifelse(is.na(flags),'unavailable',ifelse(flags,'yes','no')),sep=': '),file.path(out,'boolean_checks.txt'))
 writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
}
if(sys.nframe()==0)main_hurdle()
