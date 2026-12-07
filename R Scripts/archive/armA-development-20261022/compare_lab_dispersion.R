root<-'/srv/project/R Scripts'
source(file.path(root,'compare_lab_curves.R'))
disp_formulas<-function()list(constant=~1,variable=~log1p(n_encounters))
fit_disp<-function(formula,train,test){
 warnings<-character();error<-''
 capture<-function(expr)withCallingHandlers(expr,warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 m<-tryCatch(capture(glmmTMB::glmmTMB(curve_formulas()$additive,dispformula=formula,data=train,family=glmmTMB::nbinom2(link='log'),na.action=na.fail)),error=function(e){error<<-conditionMessage(e);NULL})
 good<-!is.null(m);mu<-theta<-rep(NA_real_,nrow(test))
 if(good)good<-tryCatch({
  V<-as.matrix(vcov(m,full=TRUE));X<-model.matrix(m,component='cond');D<-model.matrix(m,component='disp')
  isTRUE(m$fit$convergence==0)&&isTRUE(m$sdr$pdHess)&&all(is.finite(unlist(glmmTMB::fixef(m))))&&all(is.finite(V))&&all(diag(V)>0)&&qr(X)$rank==ncol(X)&&qr(D)$rank==ncol(D)&&nobs(m)==nrow(train)
 },error=function(e){error<<-conditionMessage(e);FALSE})
 if(good){
  z<-tryCatch(capture(list(mu=as.numeric(predict(m,test,type='response')),theta=as.numeric(predict(m,test,type='disp')))),error=function(e){error<<-conditionMessage(e);NULL})
  if(is.null(z))good<-FALSE else {mu<-z$mu;theta<-z$theta;good<-length(mu)==nrow(test)&&length(theta)==nrow(test)&&all(is.finite(c(mu,theta)))&&all(mu>0)&&all(theta>0)}
 }
 good<-good&&!any(grepl('convergence|non.positive.definite|iteration limit|rank.deficient',warnings,ignore.case=TRUE))
 list(valid=good,mu=mu,theta=theta,warnings=warnings,error=error)
}
main_dispersion<-function(){
 out<-Sys.getenv('DISP_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 suppressPackageStartupMessages(library(dplyr))
 path<-file.path(root,'arm_A_parametric_multivariate_synthetic_copd_encounterfix_loglab.R');xs<-as.list(parse(path));e<-new.env(parent=environment());e$INPUT_PATIENT_FILE<-'/srv/project/runs/armB_baseline/p/02_patient_summary_baseline.csv'
 for(nm in c('clean_chr','make_age_group_k5','normalize_yes_no','patient_df','patient_model_df')){z<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(nm)),xs);eval(z[[1]],e)}
 d<-e$patient_model_df;stopifnot('public_patient_id'%in%names(d),!anyNA(d$public_patient_id),!anyDuplicated(d$public_patient_id),all(d$copd_public%in%c('No','Yes')))
 vars<-unique(c(all.vars(curve_formulas()$additive),unlist(lapply(disp_formulas(),all.vars))));stopifnot(all(complete.cases(d[vars])),all(is.finite(d$n_labs)),all(d$n_labs>=0&d$n_labs==floor(d$n_labs)),all(is.finite(d$n_encounters)),all(d$n_encounters>=0))
 thresholds<-setNames(lapply(c('No','Yes'),function(g)unname(quantile(d$n_encounters[d$copd_public==g],.75))),c('No','Yes'))
 full_bound<-TRUE;diagnostics<-list();shapes<-list();scores<-list();predictions<-list()
 record<-function(z,model,repeat_seed,fold,stage)data.frame(model,repeat_seed,fold,stage,valid=z$valid,warnings=paste(z$warnings,collapse=' | '),error=z$error)
 for(model in names(disp_formulas())){
  z<-fit_disp(disp_formulas()[[model]],d,d);full_bound<-full_bound&&all(is.finite(z$mu)&z$mu<=.Machine$integer.max);diagnostics[[length(diagnostics)+1]]<-record(z,model,NA_integer_,NA_integer_,'full')
  shapes[[length(shapes)+1]]<-transform(shape_cv(d,z$mu,z$theta,thresholds),model=model,repeat_seed=NA_integer_,stage='full')
 }
 coverage<-TRUE
 for(seed in 20261023:20261025){
  fold<-fold_ids(d$copd_public,seed)
  for(model in names(disp_formulas())){
   mu<-theta<-rep(NA_real_,nrow(d));seen<-integer(nrow(d))
   for(k in 1:5){tr<-which(fold!=k);te<-which(fold==k);stopifnot(!length(intersect(d$public_patient_id[tr],d$public_patient_id[te])))
    z<-fit_disp(disp_formulas()[[model]],d[tr,,drop=FALSE],d[te,,drop=FALSE]);diagnostics[[length(diagnostics)+1]]<-record(z,model,seed,k,'CV');if(z$valid){mu[te]<-z$mu;theta[te]<-z$theta};seen[te]<-seen[te]+1L
   }
   coverage<-coverage&&all(seen==1L);valid<-all(is.finite(mu))&&all(is.finite(theta))
   sc<-if(valid)score_cv(d$n_labs,mu,theta) else c(nll=NA_real_,mae=NA_real_,log_mae=NA_real_)
   scores[[length(scores)+1]]<-data.frame(model,repeat_seed=seed,valid,nll=sc['nll'],mae=sc['mae'],log_mae=sc['log_mae'])
   shapes[[length(shapes)+1]]<-transform(shape_cv(d,mu,theta,thresholds),model=model,repeat_seed=seed,stage='CV')
   predictions[[length(predictions)+1]]<-data.frame(model,repeat_seed=seed,row_index=seq_len(nrow(d)),fold,mu,theta)
  }
 }
 constant<-fit_disp(~1,d,d);reference<-fit_curve(curve_formulas()$additive,d,d)
 parity_mu<-parity_score<-FALSE
 if(constant$valid&&reference$valid){parity_mu<-all(abs(constant$mu-reference$mu)/pmax(reference$mu,1e-12)<=.01);parity_score<-abs(score_cv(d$n_labs,constant$mu,constant$theta)['nll']-score_cv(d$n_labs,reference$mu,rep(reference$theta,nrow(d)))['nll'])<=.001}
 dg<-do.call(rbind,diagnostics);sc<-do.call(rbind,scores);sh<-do.call(rbind,shapes)
 valid<-all(dg$valid)&&all(sc$valid)&&all(is.finite(as.matrix(sc[c('nll','mae','log_mae')])));eligible<-all(sh$eligible)
 flags<-c(all_source_means_within_integer_range=full_bound,constant_software_mean_parity=parity_mu,constant_software_score_parity=parity_score,all_OOF_means_within_integer_range=all(vapply(predictions,function(x)all(is.finite(x$mu)&x$mu<=.Machine$integer.max),logical(1))),all_fits_and_predictions_valid=valid,all_patients_held_out_once_per_repeat=coverage,all_reported_cells_eligible=eligible,no_fit_or_prediction_warnings=all(dg$warnings==''))
 for(model in 'variable'){
  pass<-rep(FALSE,6);names(pass)<-c('nll_improves_2pct','raw_MAE_increase_le_5pct','log_MAE_increase_le_5pct','nll_improves_2_of_3','no_stratum_mean_error_increase_gt_0_05','target_mean_error_improved')
  target_ok<-spread_ok<-full_improved<-full_ok<-FALSE;sd_gain<-sd_guard<-all_mean_ok<-zero_ok<-FALSE
  if(valid&&eligible){a<-sc[sc$model=='constant',];b<-sc[sc$model==model,];stopifnot(identical(a$repeat_seed,b$repeat_seed))
   pass[1]<-median(b$nll)<=.98*median(a$nll);pass[2]<-median(b$mae)<=1.05*median(a$mae);pass[3]<-median(b$log_mae)<=1.05*median(a$log_mae);pass[4]<-sum(b$nll<a$nll)>=2
   med<-aggregate(cbind(mean_error,sd_error)~model+copd+stratum,sh[sh$stage=='CV',],median)
   mm<-merge(med[med$model=='constant',],med[med$model==model,],by=c('copd','stratum'),suffixes=c('_old','_new'));pass[5]<-all(mm$mean_error_new-mm$mean_error_old<=.05)
   sd_gain<-median(mm$sd_error_new)<=.8*median(mm$sd_error_old);sd_guard<-all(mm$sd_error_new-mm$sd_error_old<=.1);all_mean_ok<-all(mm$mean_error_new<=.1)
   zm<-aggregate(zero_error~copd+stratum,sh[sh$stage=='CV'&sh$model==model,],median);zero_ok<-all(zm$zero_error<=.05)
   h<-mm[mm$copd=='Yes'&mm$stratum=='high',];pass[6]<-h$mean_error_new<h$mean_error_old;target_ok<-h$mean_error_new<=.1;spread_ok<-all(mm$sd_error_new<=.25)
   a<-sh[sh$stage=='full'&sh$model=='constant'&sh$copd=='Yes'&sh$stratum=='high',];b<-sh[sh$stage=='full'&sh$model==model&sh$copd=='Yes'&sh$stratum=='high',];full_improved<-b$mean_error<a$mean_error;full_ok<-b$mean_error<=.1
  }
  for(nm in names(pass))flags[paste0(model,'_',nm)]<-pass[nm]
  flags[paste0(model,'_target_OOF_mean_error_le_0_10')]<-target_ok;flags[paste0(model,'_all_OOF_sd_errors_le_0_25')]<-spread_ok;flags[paste0(model,'_full_target_mean_error_improved')]<-full_improved;flags[paste0(model,'_full_target_mean_error_le_0_10')]<-full_ok
  flags[paste0(model,'_median_stratum_SD_error_improves_20pct')]<-sd_gain;flags[paste0(model,'_no_stratum_SD_error_increase_gt_0_10')]<-sd_guard;flags[paste0(model,'_all_OOF_mean_errors_le_0_10')]<-all_mean_ok;flags[paste0(model,'_all_OOF_zero_errors_le_0_05')]<-zero_ok
  flags[paste0(model,'_passes_development_screen')]<-valid&&eligible&&coverage&&full_bound&&flags["all_OOF_means_within_integer_range"]&&parity_mu&&parity_score&&all(pass[1:5])&&sd_gain&&sd_guard
 }
 write.csv(dg,file.path(out,'fit_diagnostics.csv'),row.names=FALSE);write.csv(sc,file.path(out,'cv_scores.csv'),row.names=FALSE);write.csv(sh,file.path(out,'stratum_errors.csv'),row.names=FALSE);write.csv(do.call(rbind,predictions),file.path(out,'OOF_predictions_SERVER_ONLY.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
}
if(sys.nframe()==0)main_dispersion()
