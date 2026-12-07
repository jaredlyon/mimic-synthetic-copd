root<-'/srv/project/R Scripts'
source(file.path(root,'validate_encounter_hurdle.R'))
source(file.path(root,'diagnose_lab_shape.R'))
lab_summary<-function(d){z<-d;z$n_encounters<-d$n_labs;group_summary(z)}
main_interaction<-function(){
 out<-Sys.getenv('INTERACTION_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 p<-'/srv/project/runs/armB_baseline/p';raw<-read.csv(file.path(p,'02_patient_summary_baseline.csv'));src<-prepare(raw);assert_complete_cohort(raw,src)
 sf<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(src$model,s))
 groups<-list();regs<-list();terms<-list();fits<-list();margins<-list();preds<-list();source_pred<-NULL;source_shape<-NULL;upstream<-logical()
 warns<-data.frame(arm=character(),seed=integer(),stage=character(),message=character())
 capture<-function(expr,arm,seed,stage)withCallingHandlers(expr,warning=function(w){warns<<-rbind(warns,data.frame(arm,seed,stage,message=conditionMessage(w)));invokeRestart('muffleWarning')})
 for(v in c('encounters','labs'))groups[[length(groups)+1]]<-transform(if(v=='labs')lab_summary(src$all) else group_summary(src$all),variable=v,arm='source',seed=NA_integer_)
 record<-function(f,arm,seed,spec)data.frame(arm,seed,spec,valid=f$valid,warnings=f$warnings)
 for(s in names(sf))fits[[length(fits)+1]]<-record(sf[[s]],'source',NA_integer_,s)
 for(seed in 20260507:20260516){
  for(arm in c('fixed_interaction','hurdle_interaction')){
   basename<-if(arm=='fixed_interaction')'encounterfix' else 'hurdle'
   path<-file.path(root,paste0('arm_A_parametric_multivariate_synthetic_copd_',basename,'_loglab_interaction.R'))
   od<-file.path(out,paste0(arm,'_',seed));dir.create(od)
   Sys.setenv(INPUT_PATIENT_FILE=file.path(p,'02_patient_summary_baseline.csv'),INPUT_EVENT_FILE=file.path(p,'04_baseline_deidentified_release.csv'),OUTPUT_DIR=od,SYNTHETIC_N_PATIENTS=as.character(nrow(raw)),SEED=as.character(seed),GENERATE_EVENT_LEVEL='FALSE')
   code<-readLines(path);cut<-grep('^# ------------------------ FIT EVENT-LEVEL CONDITIONAL SAMPLERS',code);stopifnot(length(cut)==1)
   e<-new.env(parent=globalenv());capture(eval(parse(text=code[seq_len(cut-1)]),e),arm,seed,'generation')
   lm<-e$lab_model;stopifnot(!is.null(lm),isTRUE(lm$converged),all(is.finite(coef(lm))),lm$theta>0,is.finite(lm$theta))
   mu<-as.numeric(predict(lm,e$pred_pat,type='response'));sm<-as.numeric(predict(lm,e$patient_model_df,type='response'))
   stopifnot(all(is.finite(c(mu,sm))),all(c(mu,sm)>0))
   mu<-pmax(mu,.01);sm<-pmax(sm,.01);stopifnot(isTRUE(all.equal(mu,e$predict_count_mu(lm,e$pred_pat,mean(e$patient_df$n_labs)))))
   preds[[length(preds)+1]]<-data.frame(arm,seed,source_max=max(sm),generated_max=max(mu),observed_max=max(e$patient_df$n_labs))
   if(is.null(source_pred))source_pred<-do.call(rbind,lapply(c('No','Yes'),function(gr){
    ix<-which(e$patient_df$copd_public==gr);stopifnot(length(ix)>=11);x<-e$patient_df$n_labs[ix];u<-sm[ix];theta<-lm$theta
    data.frame(copd=gr,mean_relative_error=abs(mean(u)-mean(x))/max(mean(x),1e-12),zero_error=abs(mean(exp(-theta*log1p(u/theta)))-mean(x==0)),sd_relative_error=abs(sqrt(mean(u+u^2/theta)+mean((u-mean(u))^2))-sqrt(mean((x-mean(x))^2)))/max(sqrt(mean((x-mean(x))^2)),1e-12))
   }))
   xs<-as.list(parse(path));fn<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('fit_copd_regression')),xs)[[1]];eval(fn,e)
   ss<-capture(e$fit_copd_regression(e$patient_df),arm,seed,'source_regression')
   baseline<-if(arm=='fixed_interaction')'fixed_loglab' else 'hurdle_loglab'
   arms<-c(baseline,arm)
   saved<-read.csv(file.path('/srv/project/runs/armA_loglab_20261022',paste0(baseline,'_',seed),'synthetic_A_parametric_patients.csv'))
   upstream<-c(upstream,isTRUE(all.equal(saved[c('n_encounters','copd_public','deceased_public')],as.data.frame(e$syn_pat)[c('n_encounters','copd_public','deceased_public')],check.attributes=FALSE)))
   if(is.null(source_shape)){thresholds<-setNames(lapply(c('No','Yes'),function(gr)unname(quantile(e$patient_df$n_encounters[e$patient_df$copd_public==gr],.75))),c('No','Yes'));source_shape<-shape_groups(e$patient_df,sm,lm$theta,thresholds)}
   for(label in arms){
    d<-if(label==baseline)saved else as.data.frame(e$syn_pat)
    dd<-prepare(d,src$levels);assert_complete_cohort(d,dd)
    for(v in c('encounters','labs'))groups[[length(groups)+1]]<-transform(if(v=='labs')lab_summary(dd$all) else group_summary(dd$all),variable=v,arm=label,seed=seed)
    ff<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(dd$model,s));stopifnot(identical(ff$full$rows,ff$reduced$rows))
    for(s in names(ff)){regs[[length(regs)+1]]<-cbind(data.frame(arm=label,seed,spec=s),compare(sf[[s]],ff[[s]]));fits[[length(fits)+1]]<-record(ff[[s]],label,seed,s)}
    yy<-capture(e$fit_copd_regression(d),label,seed,'synthetic_regression');tt<-merge(ss,yy,by='term',suffixes=c('_source','_synthetic'),all=TRUE);tt<-tt[tt$term!='(Intercept)',];tt$standardized_difference<-abs(tt$estimate_synthetic-tt$estimate_source)/tt$std_error_source;tt$arm<-label;tt$seed<-seed;terms[[length(terms)+1]]<-tt
    margins[[length(margins)+1]]<-data.frame(arm=label,seed,mortality_error=abs(mean(d$deceased_public=='Yes')-mean(e$patient_df$deceased_public=='Yes')))
   }
   rm(e);gc()
  }
 }
 g<-do.call(rbind,groups);r<-do.call(rbind,regs);t<-do.call(rbind,terms);f<-do.call(rbind,fits);m<-do.call(rbind,margins);pr<-do.call(rbind,preds)
 er<-do.call(rbind,lapply(c('mean','sd','zero_fraction','p95','p99'),function(metric){
  a<-g[g$arm=='source',c('variable','copd',metric)];names(a)[3]<-'source_value';b<-g[g$arm!='source',c('variable','copd','arm','seed',metric)];names(b)[5]<-'synthetic_value';z<-merge(b,a,by=c('variable','copd'));z$metric<-metric;z$absolute_error<-abs(z$synthetic_value-z$source_value);z
 }))
 valid<-all(f$valid)&&all(r$valid)&&all(is.finite(t$standardized_difference))
 flags<-c(all_cohorts_complete=TRUE,all_lab_fits_direct_predictions_valid=TRUE,all_regressions_valid=valid,all_groups_at_least_11=!any(g$suppressed),no_integer_range_warnings=!any(warns$message=='NAs introduced by coercion to integer range'),no_generation_warnings=!any(warns$stage=='generation'),no_regression_warnings=all(f$warnings==0),source_lab_means_within_integer_limit=all(pr$source_max<=.Machine$integer.max),generated_lab_means_within_integer_limit=all(pr$generated_max<=.Machine$integer.max),source_lab_means_within_10x_observed_max=all(pr$source_max<=10*pr$observed_max),generated_lab_means_within_10x_observed_max=all(pr$generated_max<=10*pr$observed_max))
 for(i in seq_len(nrow(source_pred))){a<-source_pred[i,];flags[paste0(a$copd,'_source_lab_mean_error_le_0_10')]<-a$mean_relative_error<=.1;flags[paste0(a$copd,'_source_lab_zero_error_le_0_05')]<-a$zero_error<=.05;flags[paste0(a$copd,'_source_lab_sd_error_le_0_25')]<-a$sd_relative_error<=.25}
 for(pair in list(c('fixed_loglab','fixed_interaction'),c('hurdle_loglab','hurdle_interaction'),c('fixed_interaction','hurdle_interaction'))){
  old<-pair[1];new<-pair[2];prefix<-paste0(new,'_vs_',old,'_')
  for(s in c('full','reduced')){a<-r[r$arm==old&r$spec==s,];b<-r[r$arm==new&r$spec==s,];stopifnot(identical(a$seed,b$seed));flags[paste0(prefix,s,'_encounter_error_improved')]<-valid&&median(b$absolute_standardized_gap)<median(a$absolute_standardized_gap);flags[paste0(prefix,s,'_interval_overlap_improved')]<-valid&&median(b$interval_overlap)>median(a$interval_overlap);if(s=='full')flags[paste0(prefix,'full_encounter_improved_8_of_10')]<-valid&&sum(b$absolute_standardized_gap<a$absolute_standardized_gap)>=8}
  medterm<-function(arm,lab=FALSE)median(t$standardized_difference[t$arm==arm & if(lab)t$term=='n_labs' else t$term!='n_encounters'])
  flags[paste0(prefix,'lab_coefficient_error_improved')]<-valid&&medterm(new,TRUE)<medterm(old,TRUE)
  flags[paste0(prefix,'nonencounter_error_increase_le_0_25')]<-valid&&medterm(new)-medterm(old)<=.25
  flags[paste0(prefix,'mortality_error_increase_le_0_01')]<-median(m$mortality_error[m$arm==new])-median(m$mortality_error[m$arm==old])<=.01
  for(v in c('labs','encounters'))for(metric in c('mean','sd','zero_fraction','p95','p99')){
   flags[paste0(prefix,v,'_',metric,'_error_improved_both_groups')]<-all(vapply(c('No','Yes'),function(gr){z<-er[er$variable==v&er$metric==metric&er$copd==gr,];all(is.finite(z$absolute_error))&&median(z$absolute_error[z$arm==new])<median(z$absolute_error[z$arm==old])},logical(1)))
  }
 }

 flags['all_upstream_encounters_COPD_death_unchanged']<-all(upstream)
 oldshape<-read.csv('/srv/project/runs/armA_lab_shape_20261022/lab_shape_by_encounters.csv');oldshape<-oldshape[oldshape$arm=='source',]
 sh<-merge(source_shape,oldshape,by=c('copd','stratum'),suffixes=c('_new','_old'))
 eligible<-all(sh$eligible_new)&all(sh$eligible_old);flags['all_source_shape_cells_eligible']<-eligible
 for(metric in c('mean','sd')){
  obs<-sh[[paste0('observed_',metric,'_new')]];stopifnot(isTRUE(all.equal(obs,sh[[paste0('observed_',metric,'_old')]])))
  sh[[paste0(metric,'_error_new')]]<-abs(sh[[paste0('expected_',metric,'_new')]]-obs)/pmax(obs,1e-12)
  sh[[paste0(metric,'_error_old')]]<-abs(sh[[paste0('expected_',metric,'_old')]]-obs)/pmax(obs,1e-12)
 }
 high<-sh[sh$copd=='Yes'&sh$stratum=='high',]
 flags['COPD_high_mean_error_improved']<-eligible&&high$mean_error_new<high$mean_error_old
 flags['COPD_high_mean_error_le_0_10']<-eligible&&high$mean_error_new<=.1
 flags['all_source_stratum_mean_errors_le_0_10']<-eligible&&all(sh$mean_error_new<=.1)
 flags['any_source_stratum_mean_error_increase_gt_0_05']<-eligible&&any(sh$mean_error_new-sh$mean_error_old>.05)
 flags['all_source_stratum_sd_errors_le_0_25']<-eligible&&all(sh$sd_error_new<=.25)
 flags['any_source_stratum_sd_error_increase_gt_0_10']<-eligible&&any(sh$sd_error_new-sh$sd_error_old>.1)
 flags['all_source_stratum_zero_errors_le_0_05']<-eligible&&all(abs(sh$expected_zero_new-sh$observed_zero_new)<=.05)
 write.csv(sh,file.path(out,'source_shape_comparison.csv'),row.names=FALSE)
 for(nm in c('group_summaries','group_errors','regression_comparisons','all_term_comparisons','fit_diagnostics','marginal_checks','prediction_checks','source_prediction_errors','warnings'))write.csv(switch(nm,group_summaries=g,group_errors=er,regression_comparisons=r,all_term_comparisons=t,fit_diagnostics=f,marginal_checks=m,prediction_checks=pr,source_prediction_errors=source_pred,warnings=warns),file.path(out,paste0(nm,'.csv')),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(is.na(flags),'unavailable',ifelse(flags,'yes','no')),sep=': '),file.path(out,'boolean_checks.txt'))
 writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
}
if(sys.nframe()==0)main_interaction()
