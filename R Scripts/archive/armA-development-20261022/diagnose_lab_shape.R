root<-'/srv/project/R Scripts'
shape_stats<-function(y,mu,theta){
 if(length(y)<11)return(data.frame(eligible=FALSE,observed_mean=NA_real_,expected_mean=NA_real_,observed_sd=NA_real_,expected_sd=NA_real_,observed_zero=NA_real_,expected_zero=NA_real_,mae=NA_real_,sse=NA_real_))
 stopifnot(length(y)==length(mu),all(is.finite(c(y,mu))),all(mu>0),theta>0)
 data.frame(eligible=TRUE,observed_mean=mean(y),expected_mean=mean(mu),observed_sd=sqrt(mean((y-mean(y))^2)),expected_sd=sqrt(mean(mu+mu^2/theta)+mean((mu-mean(mu))^2)),observed_zero=mean(y==0),expected_zero=mean(exp(-theta*log1p(mu/theta))),mae=mean(abs(y-mu)),sse=sum((y-mu)^2))
}
shape_groups<-function(d,mu,theta,thresholds){
 do.call(rbind,lapply(c('No','Yes'),function(gr){
 ix<-which(d$copd_public==gr);hi<-d$n_encounters[ix]>=thresholds[[gr]]
 do.call(rbind,lapply(c('all','lower','high'),function(st){j<-if(st=='all')ix else ix[if(st=='high')hi else !hi];cbind(data.frame(copd=gr,stratum=st),shape_stats(d$n_labs[j],mu[j],theta))}))
 }))
}
directions<-function(a){
 if(!a$eligible)return(c(eligible=FALSE,mean_high=FALSE,mean_low=FALSE,sd_high=FALSE,sd_low=FALSE,zero_high=FALSE,zero_low=FALSE))
 mg<-(a$expected_mean-a$observed_mean)/max(a$observed_mean,1e-12);sg<-(a$expected_sd-a$observed_sd)/max(a$observed_sd,1e-12);zg<-a$expected_zero-a$observed_zero
 c(eligible=TRUE,mean_high=mg>.1,mean_low=mg< -.1,sd_high=sg>.25,sd_low=sg< -.25,zero_high=zg>.05,zero_low=zg< -.05)
}
main_shape<-function(){
 out<-Sys.getenv('SHAPE_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 suppressPackageStartupMessages(library(dplyr))
 path<-file.path(root,'arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R')
 allxs<-as.list(parse(path));cut<-which(vapply(allxs,function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('syn_pat')),logical(1)))[1];xs<-allxs[seq_len(cut-1)]
 e<-new.env(parent=environment());e$INPUT_PATIENT_FILE<-'/srv/project/runs/armB_baseline/p/02_patient_summary_baseline.csv'
 for(nm in c('clean_chr','make_age_group_k5','normalize_yes_no','safe_nb_model','predict_count_mu','patient_df','patient_model_df','lab_model')){
  x<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(nm)),xs);stopifnot(length(x)==1);eval(x[[1]],e)
 }
 m<-e$lab_model;stopifnot(!is.null(m),isTRUE(m$converged),all(is.finite(coef(m))),is.finite(m$theta),m$theta>0)
 predict_mu<-function(d){u<-as.numeric(predict(m,d,type='response'));stopifnot(all(is.finite(u)),all(u>0));pmax(u,.01)}
 thresholds<-setNames(lapply(c('No','Yes'),function(gr)unname(quantile(e$patient_df$n_encounters[e$patient_df$copd_public==gr],.75))),c('No','Yes'))
 src<-shape_groups(e$patient_df,predict_mu(e$patient_model_df),m$theta,thresholds)
 rows<-list(transform(src,arm='source',seed=NA_integer_))
 for(arm in c('fixed_loglab','hurdle_loglab'))for(seed in 20260507:20260516){
  d<-read.csv(file.path('/srv/project/runs/armA_loglab_20261022',paste0(arm,'_',seed),'synthetic_A_parametric_patients.csv'));stopifnot(all(is.finite(d$n_labs)))
  d$copd_binary<-as.integer(d$copd_public=='Yes');d$death_binary<-as.integer(d$deceased_public=='Yes')
  for(v in c('gender_public','age_group_k5','race_group_k5','insurance_group'))d[[v]]<-factor(d[[v]],levels=levels(e$patient_model_df[[v]]))
  rows[[length(rows)+1]]<-transform(shape_groups(d,predict_mu(d),m$theta,thresholds),arm=arm,seed=seed)
 }
 r<-do.call(rbind,rows);flags<-c(lab_fit_and_direct_predictions_valid=TRUE)
 for(i in seq_len(nrow(src))){a<-src[i,];dd<-directions(a);names(dd)<-paste('source',a$copd,a$stratum,names(dd),sep='_');flags<-c(flags,dd)}
 for(gr in c('No','Yes')){
  low<-src[src$copd==gr&src$stratum=='lower',];high<-src[src$copd==gr&src$stratum=='high',];ok<-low$eligible&&high$eligible
  flags[paste0(gr,'_high_encounter_MAE_gt_2x_lower')]<-ok&&high$mae>2*low$mae
  flags[paste0(gr,'_high_encounter_share_SSE_gt_0_50')]<-ok&&high$sse>.5*(high$sse+low$sse)
  ld<-directions(low);hd<-directions(high)
  flags[paste0(gr,'_both_strata_mean_tolerance_fail')]<-ok&&any(ld[c('mean_high','mean_low')])&&any(hd[c('mean_high','mean_low')])
  flags[paste0(gr,'_both_strata_sd_tolerance_fail')]<-ok&&any(ld[c('sd_high','sd_low')])&&any(hd[c('sd_high','sd_low')])
  a<-src[src$copd==gr&src$stratum=='all',]
  for(arm in c('fixed_loglab','hurdle_loglab')){
   b<-r[r$arm==arm&r$copd==gr&r$stratum=='all',];ok<-a$eligible&&all(b$eligible)
   prefix<-paste(arm,gr,sep='_');flags[paste0(prefix,'_eligible')]<-ok
   for(metric in c('mean','sd')){
    tol<-if(metric=='mean').1 else .25;obs<-paste0('observed_',metric);ex<-paste0('expected_',metric)
    err<-median((b[[obs]]-a[[obs]])/max(a[[obs]],1e-12));shift<-median(abs(b[[ex]]-a[[ex]])/max(a[[ex]],1e-12))
    flags[paste0(prefix,'_observed_',metric,'_high')]<-ok&&err>tol;flags[paste0(prefix,'_observed_',metric,'_low')]<-ok&&err< -tol
    flags[paste0(prefix,'_expected_profile_',metric,'_shift_exceeds_tolerance')]<-ok&&shift>tol
   }
  }
 }
 write.csv(r,file.path(out,'lab_shape_by_encounters.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(is.na(flags),'unavailable',ifelse(flags,'yes','no')),sep=': '),file.path(out,'boolean_checks.txt'))
}
if(sys.nframe()==0)main_shape()
