root<-'/srv/project/R Scripts'
curve_formulas<-function(){
 common<-'death_binary + gender_public + age_group_k5 + race_group_k5 + insurance_group'
 list(additive=as.formula(paste('n_labs ~ copd_binary + log1p(n_encounters) +',common)),interaction=as.formula(paste('n_labs ~ copd_binary * log1p(n_encounters) +',common)),spline=as.formula(paste('n_labs ~ copd_binary + splines::ns(log1p(n_encounters), df=2) +',common)))
}
fold_ids<-function(group,seed,k=5){set.seed(seed);f<-integer(length(group));for(g in unique(group)){ix<-which(group==g);stopifnot(length(ix)>=k);f[ix]<-sample(rep(seq_len(k),length.out=length(ix)))};stopifnot(all(f%in%seq_len(k)));f}
fit_curve<-function(formula,train,test){
 warnings<-character();error<-''
 m<-tryCatch(withCallingHandlers(MASS::glm.nb(formula,data=train,na.action=na.fail),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){error<<-conditionMessage(e);NULL})
 good<-!is.null(m)
 if(good)good<-isTRUE(m$converged)&&all(is.finite(coef(m)))&&m$rank==ncol(model.matrix(m))&&is.finite(m$theta)&&m$theta>0&&nobs(m)==nrow(train)&&all(is.finite(vcov(m)))&&all(diag(vcov(m))>0)&&!any(grepl('iteration limit|alternation limit|did not converge|non.?converg',warnings,ignore.case=TRUE))
 mu<-rep(NA_real_,nrow(test));theta<-NA_real_
 if(good){mu<-tryCatch(withCallingHandlers(as.numeric(predict(m,test,type='response')),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){error<<-conditionMessage(e);rep(NA_real_,nrow(test))});theta<-m$theta;good<-length(mu)==nrow(test)&&all(is.finite(mu))&&all(mu>0)}
 list(valid=good,mu=mu,theta=theta,warnings=warnings,error=error)
}
shape_cv<-function(d,mu,theta,thresholds){
 do.call(rbind,lapply(c('No','Yes'),function(gr){ix<-which(d$copd_public==gr);hi<-d$n_encounters[ix]>=thresholds[[gr]]
 do.call(rbind,lapply(c('all','lower','high'),function(st){j<-if(st=='all')ix else ix[if(st=='high')hi else !hi];eligible<-length(j)>=11;me<-se<-ze<-NA_real_
 if(eligible&&all(is.finite(mu[j]))&&all(is.finite(theta[j]))){x<-d$n_labs[j];u<-mu[j];th<-theta[j];me<-abs(mean(u)-mean(x))/max(mean(x),1e-12);se<-abs(sqrt(mean(u+u^2/th)+mean((u-mean(u))^2))-sqrt(mean((x-mean(x))^2)))/max(sqrt(mean((x-mean(x))^2)),1e-12);ze<-abs(mean(exp(-th*log1p(u/th)))-mean(x==0))}
 data.frame(copd=gr,stratum=st,eligible,mean_error=me,sd_error=se,zero_error=ze)
 }))}))
}
score_cv<-function(y,mu,theta){stopifnot(all(is.finite(c(y,mu,theta))),all(mu>0),all(theta>0));c(nll=mean(-dnbinom(y,mu=mu,size=theta,log=TRUE)),mae=mean(abs(y-mu)),log_mae=mean(abs(log1p(y)-log1p(mu))))}
main_curves<-function(){
 out<-Sys.getenv('CURVE_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 suppressPackageStartupMessages(library(dplyr))
 path<-file.path(root,'arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R');xs<-as.list(parse(path));e<-new.env(parent=environment());e$INPUT_PATIENT_FILE<-'/srv/project/runs/armB_baseline/p/02_patient_summary_baseline.csv'
 for(nm in c('clean_chr','make_age_group_k5','normalize_yes_no','patient_df','patient_model_df')){z<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(nm)),xs);eval(z[[1]],e)}
 d<-e$patient_model_df;stopifnot('public_patient_id'%in%names(d),!anyNA(d$public_patient_id),!anyDuplicated(d$public_patient_id),all(d$copd_public%in%c('No','Yes')))
 vars<-unique(unlist(lapply(curve_formulas(),all.vars)));stopifnot(all(complete.cases(d[vars])),all(is.finite(d$n_labs)),all(d$n_labs>=0&d$n_labs==floor(d$n_labs)),all(is.finite(d$n_encounters)),all(d$n_encounters>=0))
 thresholds<-setNames(lapply(c('No','Yes'),function(g)unname(quantile(d$n_encounters[d$copd_public==g],.75))),c('No','Yes'))
 diagnostics<-list();shapes<-list();scores<-list();predictions<-list()
 record<-function(z,model,repeat_seed,fold,stage)data.frame(model,repeat_seed,fold,stage,valid=z$valid,warnings=paste(z$warnings,collapse=' | '),error=z$error)
 for(model in names(curve_formulas())){
  z<-fit_curve(curve_formulas()[[model]],d,d);diagnostics[[length(diagnostics)+1]]<-record(z,model,NA_integer_,NA_integer_,'full')
  shapes[[length(shapes)+1]]<-transform(shape_cv(d,z$mu,rep(z$theta,nrow(d)),thresholds),model=model,repeat_seed=NA_integer_,stage='full')
 }
 coverage<-TRUE
 for(seed in 20261023:20261025){
  fold<-fold_ids(d$copd_public,seed)
  for(model in names(curve_formulas())){
   mu<-theta<-rep(NA_real_,nrow(d));seen<-integer(nrow(d))
   for(k in 1:5){tr<-which(fold!=k);te<-which(fold==k);stopifnot(!length(intersect(d$public_patient_id[tr],d$public_patient_id[te])))
    z<-fit_curve(curve_formulas()[[model]],d[tr,,drop=FALSE],d[te,,drop=FALSE]);diagnostics[[length(diagnostics)+1]]<-record(z,model,seed,k,'CV');if(z$valid){mu[te]<-z$mu;theta[te]<-z$theta};seen[te]<-seen[te]+1L
   }
   coverage<-coverage&&all(seen==1L);valid<-all(is.finite(mu))&&all(is.finite(theta))
   sc<-if(valid)score_cv(d$n_labs,mu,theta) else c(nll=NA_real_,mae=NA_real_,log_mae=NA_real_)
   scores[[length(scores)+1]]<-data.frame(model,repeat_seed=seed,valid,nll=sc['nll'],mae=sc['mae'],log_mae=sc['log_mae'])
   shapes[[length(shapes)+1]]<-transform(shape_cv(d,mu,theta,thresholds),model=model,repeat_seed=seed,stage='CV')
   predictions[[length(predictions)+1]]<-data.frame(model,repeat_seed=seed,row_index=seq_len(nrow(d)),fold,mu,theta)
  }
 }
 dg<-do.call(rbind,diagnostics);sc<-do.call(rbind,scores);sh<-do.call(rbind,shapes)
 valid<-all(dg$valid)&&all(sc$valid)&&all(is.finite(as.matrix(sc[c('nll','mae','log_mae')])));eligible<-all(sh$eligible)
 flags<-c(all_fits_and_predictions_valid=valid,all_patients_held_out_once_per_repeat=coverage,all_reported_cells_eligible=eligible,no_fit_or_prediction_warnings=all(dg$warnings==''))
 for(model in c('interaction','spline')){
  pass<-rep(FALSE,6);names(pass)<-c('nll_improves_2pct','raw_MAE_increase_le_5pct','log_MAE_increase_le_5pct','nll_improves_2_of_3','no_stratum_mean_error_increase_gt_0_05','target_mean_error_improved')
  target_ok<-spread_ok<-full_improved<-full_ok<-FALSE
  if(valid&&eligible){a<-sc[sc$model=='additive',];b<-sc[sc$model==model,];stopifnot(identical(a$repeat_seed,b$repeat_seed))
   pass[1]<-median(b$nll)<=.98*median(a$nll);pass[2]<-median(b$mae)<=1.05*median(a$mae);pass[3]<-median(b$log_mae)<=1.05*median(a$log_mae);pass[4]<-sum(b$nll<a$nll)>=2
   med<-aggregate(cbind(mean_error,sd_error)~model+copd+stratum,sh[sh$stage=='CV',],median)
   mm<-merge(med[med$model=='additive',],med[med$model==model,],by=c('copd','stratum'),suffixes=c('_old','_new'));pass[5]<-all(mm$mean_error_new-mm$mean_error_old<=.05)
   h<-mm[mm$copd=='Yes'&mm$stratum=='high',];pass[6]<-h$mean_error_new<h$mean_error_old;target_ok<-h$mean_error_new<=.1;spread_ok<-all(mm$sd_error_new<=.25)
   a<-sh[sh$stage=='full'&sh$model=='additive'&sh$copd=='Yes'&sh$stratum=='high',];b<-sh[sh$stage=='full'&sh$model==model&sh$copd=='Yes'&sh$stratum=='high',];full_improved<-b$mean_error<a$mean_error;full_ok<-b$mean_error<=.1
  }
  for(nm in names(pass))flags[paste0(model,'_',nm)]<-pass[nm]
  flags[paste0(model,'_target_OOF_mean_error_le_0_10')]<-target_ok;flags[paste0(model,'_all_OOF_sd_errors_le_0_25')]<-spread_ok;flags[paste0(model,'_full_target_mean_error_improved')]<-full_improved;flags[paste0(model,'_full_target_mean_error_le_0_10')]<-full_ok
  flags[paste0(model,'_passes_development_screen')]<-valid&&eligible&&coverage&&all(pass[1:5])
 }
 write.csv(dg,file.path(out,'fit_diagnostics.csv'),row.names=FALSE);write.csv(sc,file.path(out,'cv_scores.csv'),row.names=FALSE);write.csv(sh,file.path(out,'stratum_errors.csv'),row.names=FALSE);write.csv(do.call(rbind,predictions),file.path(out,'OOF_predictions_SERVER_ONLY.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
}
if(sys.nframe()==0)main_curves()
