# Numerical output is server-only. Console output must remain redirected.
cats <- c('gender_public','age_group_k5','race_group_k5','insurance_group')
clean <- function(x) { x<-as.character(x); x[is.na(x)|trimws(x)==''|tolower(x)%in%c('na','nan','null')]<-'Unknown'; x }
prepare <- function(d, levels_ref=NULL) {
 if (!'insurance_group'%in%names(d)) d$insurance_group <- if('insurance_public_coarse'%in%names(d)) d$insurance_public_coarse else 'Unknown'
 for(v in cats) d[[v]]<-clean(d[[v]])
 d$copd_public<-clean(d$copd_public)
 d$copd_binary<-as.integer(d$copd_public=='Yes')
 for(v in c('n_encounters','n_labs')) d[[v]]<-suppressWarnings(as.numeric(d[[v]]))
 if(is.null(levels_ref)) levels_ref<-lapply(d[cats],function(x)sort(unique(x)))
 for(v in cats) d[[v]]<-factor(d[[v]],levels=levels_ref[[v]])
 # One common row set for both full and reduced regressions.
 ok<-complete.cases(d[c(cats,'n_encounters','n_labs','copd_binary')]) & is.finite(d$n_encounters) & is.finite(d$n_labs)
 list(all=d,model=d[ok,,drop=FALSE],levels=levels_ref,row_ids=which(ok))
}
group_summary <- function(d) {
 do.call(rbind,lapply(c('No','Yes'),function(g) {
  x<-d$n_encounters[d$copd_public==g]; x<-x[is.finite(x)]; suppressed<-length(x)<11
  if(suppressed) return(data.frame(copd=g,suppressed=TRUE,n=NA_integer_,mean=NA_real_,sd=NA_real_,zero_fraction=NA_real_,median=NA_real_,p90=NA_real_,p95=NA_real_,p99=NA_real_))
  q<-quantile(x,c(.5,.9,.95,.99),names=FALSE)
  data.frame(copd=g,suppressed=FALSE,n=length(x),mean=mean(x),sd=sd(x),zero_fraction=mean(x==0),median=q[1],p90=q[2],p95=q[3],p99=q[4])
 }))
}
fit_one <- function(d,spec) {
 f<-copd_binary~gender_public+age_group_k5+race_group_k5+insurance_group+n_encounters
 if(spec=='full') f<-update(f,.~.+n_labs)
 warns<-character()
 m<-tryCatch(withCallingHandlers(glm(f,data=d,family=binomial()),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)NULL)
 if(is.null(m)) return(list(estimate=NA_real_,se=NA_real_,p=NA_real_,valid=FALSE,converged=FALSE,full_rank=FALSE,warnings=length(warns),n=NA_integer_,terms=character(),rows=character()))
 b<-summary(m)$coefficients; t<-'n_encounters'; est<-se<-pv<-NA_real_
 if(t%in%rownames(b)){est<-b[t,1];se<-b[t,2];pv<-b[t,4]}
 full_rank<-m$rank==ncol(model.matrix(m))
 valid<-isTRUE(m$converged)&&full_rank&&all(is.finite(coef(m)))&&is.finite(est)&&is.finite(se)&&se>0
 list(estimate=est,se=se,p=pv,valid=valid,converged=isTRUE(m$converged),full_rank=full_rank,warnings=length(warns),n=nobs(m),terms=names(coef(m)),rows=rownames(model.frame(m)))
}
compare <- function(s,y) {
 valid<-s$valid&&y$valid&&identical(s$terms,y$terms)
 gap<-y$estimate-s$estimate
 sl<-s$estimate-1.96*s$se; sh<-s$estimate+1.96*s$se
 yl<-y$estimate-1.96*y$se; yh<-y$estimate+1.96*y$se
 w<-max(0,min(sh,yh)-max(sl,yl))
 data.frame(valid=valid,source_estimate=s$estimate,source_se=s$se,synthetic_estimate=y$estimate,synthetic_se=y$se,source_p=s$p,synthetic_p=y$p,source_lower=sl,source_upper=sh,synthetic_lower=yl,synthetic_upper=yh,signed_gap=gap,absolute_gap=abs(gap),signed_standardized_gap=gap/s$se,absolute_standardized_gap=abs(gap)/s$se,interval_overlap=.5*(w/(sh-sl)+w/(yh-yl)))
}
main <- function() {
 out<-Sys.getenv('DIAGNOSTIC_DIR'); stopifnot(nzchar(out),!file.exists(out)); dir.create(out,recursive=TRUE)
 input<-'/srv/project/runs/armA_encounterfix_20261022'
 src<-prepare(read.csv('/srv/project/runs/armB_baseline/p/02_patient_summary_baseline.csv'))
 source_fits<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(src$model,s))
 groups<-list(transform(group_summary(src$all),arm='source',seed=NA_integer_)); comparisons<-list(); diagnostics<-list(); same_rows<-logical(); labels_ok<-all(src$all$copd_public%in%c('Yes','No'))
 record_fit<-function(m,arm,seed,spec) data.frame(arm,seed,spec,valid=m$valid,converged=m$converged,full_rank=m$full_rank,warnings=m$warnings,n=m$n,terms=paste(m$terms,collapse=' | '))
 for(s in names(source_fits)) diagnostics[[length(diagnostics)+1]]<-record_fit(source_fits[[s]],'source',NA_integer_,s)
 same_rows<-c(same_rows,identical(source_fits$full$rows,source_fits$reduced$rows))
 for(seed in 20260507:20260516) for(arm in c('baseline','fixed')) {
  d<-prepare(read.csv(file.path(input,paste0(arm,'_',seed),'synthetic_A_parametric_patients.csv')),src$levels)
  labels_ok<-labels_ok&&all(d$all$copd_public%in%c('Yes','No'))
  groups[[length(groups)+1]]<-transform(group_summary(d$all),arm=arm,seed=seed)
  ff<-lapply(setNames(c('full','reduced'),c('full','reduced')),function(s)fit_one(d$model,s))
  same_rows<-c(same_rows,identical(ff$full$rows,ff$reduced$rows))
  for(s in names(ff)) {
   diagnostics[[length(diagnostics)+1]]<-record_fit(ff[[s]],arm,seed,s)
   comparisons[[length(comparisons)+1]]<-cbind(data.frame(arm,seed,spec=s),compare(source_fits[[s]],ff[[s]]))
  }
 }
 g<-do.call(rbind,groups); r<-do.call(rbind,comparisons); fits<-do.call(rbind,diagnostics)
 errors<-list()
 for(metric in c('mean','sd','zero_fraction','median','p90','p95','p99')) {
  s<-g[g$arm=='source',c('copd',metric)]; names(s)[2]<-'source_value'
  y<-g[g$arm!='source',c('arm','seed','copd',metric)]; names(y)[4]<-'synthetic_value'
  z<-merge(y,s,by='copd');z$metric<-metric;z$absolute_error<-abs(z$synthetic_value-z$source_value);errors[[metric]]<-z
 }
 er<-do.call(rbind,errors)
 validity<-all(r$valid)&&all(fits$valid)
 flags<-c(all_inputs_loaded=TRUE,outcomes_only_yes_no=labels_ok,all_groups_at_least_11=!any(g$suppressed),same_rows_in_both_models=all(same_rows),all_fits_valid=all(fits$valid),all_terms_align_with_source=all(r$valid),no_glm_warnings=all(fits$warnings==0))
 for(s in c('full','reduced')) {
  f<-r[r$arm=='fixed'&r$spec==s,]; b<-r[r$arm=='baseline'&r$spec==s,]
  flags[paste0(s,'_fixed_median_signed_gap_positive')]<-validity&&median(f$signed_gap)>0
  flags[paste0(s,'_fixed_positive_gap_in_at_least_8_of_10')]<-validity&&sum(f$signed_gap>0)>=8
  flags[paste0(s,'_fixed_median_standardized_error_better_than_baseline')]<-validity&&median(f$absolute_standardized_gap)<median(b$absolute_standardized_gap)
 }
 full_gap<-median(r$absolute_gap[r$arm=='fixed'&r$spec=='full']); reduced_gap<-median(r$absolute_gap[r$arm=='fixed'&r$spec=='reduced'])
 flags['lab_adjustment_increases_fixed_median_absolute_gap_by_at_least_25pct']<-validity&&full_gap>0&&full_gap>=1.25*reduced_gap
 for(metric in c('mean','sd','zero_fraction','p95')) {
  improved<-vapply(c('No','Yes'),function(gr){x<-er[er$metric==metric&er$copd==gr,];all(is.finite(x$absolute_error))&&median(x$absolute_error[x$arm=='fixed'])<median(x$absolute_error[x$arm=='baseline'])},logical(1))
  flags[paste0('conditional_',metric,'_error_improved_in_both_groups')]<-all(improved)
 }
 # Cross-specification differences are diagnostics, not equivalent estimands.
 cross<-merge(r[r$spec=='full',c('arm','seed','signed_gap','absolute_gap')],r[r$spec=='reduced',c('arm','seed','signed_gap','absolute_gap')],by=c('arm','seed'),suffixes=c('_full','_reduced'))
 cross$absolute_gap_change_with_labs<-cross$absolute_gap_full-cross$absolute_gap_reduced
 for(nm in c('encounter_by_copd','encounter_group_errors','encounter_regressions','encounter_model_comparisons','fit_diagnostics')) {
  obj<-switch(nm,encounter_by_copd=g,encounter_group_errors=er,encounter_regressions=r,encounter_model_comparisons=cross,fit_diagnostics=fits)
  write.csv(obj,file.path(out,paste0(nm,'.csv')),row.names=FALSE)
 }
 writeLines(paste(names(flags),ifelse(!is.na(flags)&flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
}
if(sys.nframe()==0) main()
