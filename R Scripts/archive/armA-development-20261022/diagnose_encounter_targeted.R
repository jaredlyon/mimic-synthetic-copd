# Run with all output redirected. Project-derived tables remain server-only.
root <- '/srv/project/R Scripts'
source(file.path(root,'diagnose_encounter_relationship.R'))
classify_warning <- function(x) {
 ifelse(x=='glm.fit: fitted probabilities numerically 0 or 1 occurred','boundary_probability',
 ifelse(x=='glm.fit: algorithm did not converge','nonconvergence','other'))
}
nb_moments <- function(mu,theta) {
 stopifnot(length(mu)>0,all(is.finite(mu)),all(mu>=0),is.finite(theta),theta>0)
 mu<-pmax(mu,.01)
 c(mean=mean(mu),sd=sqrt(mean(mu+mu^2/theta)+mean((mu-mean(mu))^2)),zero_fraction=mean(exp(-theta*log1p(mu/theta))))
}
profile <- function(d,mu,theta) {
 do.call(rbind,lapply(c('No','Yes'),function(g){
  ix<-which(d$copd_public==g); suppressed<-length(ix)<11
  observed<-expected<-setNames(rep(NA_real_,3),c('mean','sd','zero_fraction'))
  if(!suppressed){x<-d$n_encounters[ix];stopifnot(all(is.finite(x))); observed<-c(mean=mean(x),sd=sqrt(mean((x-mean(x))^2)),zero_fraction=mean(x==0));expected<-nb_moments(mu[ix],theta)}
  data.frame(copd=g,suppressed,metric=names(observed),observed=unname(observed),expected=unname(expected))
 }))
}
extract_assignment <- function(path,name,e) {
 all_xs<-as.list(parse(path))
 boundary<-if(name%in%c('patient_model_df','enc_model'))'lab_model' else 'event_df'
 stop_at<-which(vapply(all_xs,function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(boundary)),logical(1)))[1]
 stopifnot(is.finite(stop_at));all_xs<-all_xs[seq_len(stop_at-1)]
 xs<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(name)),all_xs)
 stopifnot(length(xs)==1);eval(xs[[1]],e)
}
main_targeted <- function() {
 out<-Sys.getenv('TARGETED_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 warnings_table<-data.frame(arm=character(),seed=integer(),spec=character(),category=character(),message=character())
 capture_fit<-function(d,arm,seed,spec){
  f<-copd_binary~gender_public+age_group_k5+race_group_k5+insurance_group+n_encounters
  if(spec=='full')f<-update(f,.~.+n_labs)
  m<-withCallingHandlers(glm(f,data=d,family=binomial()),warning=function(w){
   msg<-conditionMessage(w);warnings_table<<-rbind(warnings_table,data.frame(arm,seed,spec,category=classify_warning(msg),message=msg));invokeRestart('muffleWarning')})
  stopifnot(isTRUE(m$converged),m$rank==ncol(model.matrix(m)),all(is.finite(coef(m))))
 }
 input<-'/srv/project/runs/armA_encounterfix_20261022'
 srcpath<-'/srv/project/runs/armB_baseline/p/02_patient_summary_baseline.csv'
 s<-prepare(read.csv(srcpath))
 for(spec in c('full','reduced'))capture_fit(s$model,'source',NA_integer_,spec)
 for(seed in 20260507:20260516)for(arm in c('baseline','fixed')){
  d<-prepare(read.csv(file.path(input,paste0(arm,'_',seed),'synthetic_A_parametric_patients.csv')),s$levels)
  for(spec in c('full','reduced'))capture_fit(d$model,arm,seed,spec)
 }
 # Extract actual generator expressions without running event processing or generation.
 suppressPackageStartupMessages(library(dplyr))
 path<-file.path(root,'arm_A_parametric_multivariate_synthetic_copd_encounterfix.R')
 e<-new.env(parent=environment());e$INPUT_PATIENT_FILE<-srcpath
 for(nm in c('clean_chr','make_age_group_k5','normalize_yes_no','safe_nb_model','predict_count_mu','patient_df','patient_model_df','enc_model'))extract_assignment(path,nm,e)
 m<-e$enc_model;stopifnot(!is.null(m),isTRUE(m$converged),is.finite(m$theta),m$theta>0,all(is.finite(coef(m))),m$rank==ncol(model.matrix(m)))
 predict_checked<-function(d){
  raw<-as.numeric(predict(m,newdata=d,type='response'));stopifnot(all(is.finite(raw)),all(raw>=0))
  mu<-e$predict_count_mu(m,d,mean(e$patient_model_df$n_encounters))
  stopifnot(isTRUE(all.equal(mu,pmax(raw,.01))));mu
 }
 rows<-list(transform(profile(e$patient_df,predict_checked(e$patient_model_df),m$theta),arm='source_profile',seed=NA_integer_))
 for(seed in 20260507:20260516){
  d<-read.csv(file.path(input,paste0('fixed_',seed),'synthetic_A_parametric_patients.csv'))
  d$copd_binary<-ifelse(d$copd_public=='Yes',1,0)
  for(v in cats)d[[v]]<-factor(d[[v]],levels=levels(e$patient_model_df[[v]]))
  rows[[length(rows)+1]]<-transform(profile(d,predict_checked(d),m$theta),arm='synthetic_profile',seed=seed)
 }
 r<-do.call(rbind,rows);r$signed_error<-r$expected-r$observed
 flags<-c(all_fits_and_direct_predictions_valid=TRUE,all_groups_at_least_11=!any(r$suppressed),any_boundary_probability_warnings=any(warnings_table$category=='boundary_probability'),any_nonconvergence_warnings=any(warnings_table$category=='nonconvergence'),any_other_glm_warnings=any(warnings_table$category=='other'))
 for(g in c('No','Yes')){
  a<-r[r$arm=='source_profile'&r$copd==g,];b<-r[r$arm=='synthetic_profile'&r$copd==g,]
  for(metric in c('mean','sd','zero_fraction')){
   aa<-a[a$metric==metric,];bb<-b[b$metric==metric,]
   den<-if(metric=='zero_fraction')1 else max(abs(aa$observed),1e-12)
   cutoff<-switch(metric,mean=.10,sd=.25,zero_fraction=.05)
   flags[paste0(g,'_source_profile_',metric,'_error_exceeds_tolerance')]<-abs(aa$signed_error)/den>cutoff
   shiftden<-if(metric=='zero_fraction')1 else max(abs(aa$expected),1e-12)
   flags[paste0(g,'_median_profile_',metric,'_shift_exceeds_tolerance')]<-median(abs(bb$expected-aa$expected))/shiftden>if(metric=='zero_fraction').05 else .25
  }
  bb<-b[b$metric=='zero_fraction',]
  flags[paste0(g,'_median_realized_zero_error_exceeds_0_05')]<-median(abs(bb$signed_error))>.05
 }
 write.csv(warnings_table,file.path(out,'warning_messages.csv'),row.names=FALSE)
 write.csv(r,file.path(out,'distribution_profiles.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(is.na(flags),'unavailable',ifelse(flags,'yes','no')),sep=': '),file.path(out,'boolean_checks.txt'))
}
if(sys.nframe()==0)main_targeted()
