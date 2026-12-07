root<-'/srv/project/R Scripts'
check_link<-function(model,d,limit){
 cf<-d;cf$n_encounters<-pmin(cf$n_encounters,limit)
 a<-as.numeric(predict(model,d,type='link'));b<-as.numeric(predict(model,cf,type='link'))
 stopifnot(all(is.finite(a)),all(is.finite(b)))
 delta<-as.numeric(coef(model)['n_encounters'])*(d$n_encounters-cf$n_encounters)
 list(cf_mu=pmax(exp(b),.01),identity=all(abs((a-b)-delta)<1e-7))
}
main_lab<-function(){
 out<-Sys.getenv('LAB_DIAG_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 p<-'/srv/project/runs/armB_baseline/p';n<-nrow(read.csv(file.path(p,'02_patient_summary_baseline.csv')))
 rows<-list();details<-list();summaries<-list();coeffs<-NULL
 for(arm in c('fixed','hurdle'))for(seed in 20260507:20260516){
  path<-file.path(root,if(arm=='fixed')'arm_A_parametric_multivariate_synthetic_copd_encounterfix.R' else 'arm_A_parametric_multivariate_synthetic_copd_hurdle.R')
  od<-file.path(out,paste0(arm,'_',seed));dir.create(od)
  Sys.setenv(INPUT_PATIENT_FILE=file.path(p,'02_patient_summary_baseline.csv'),INPUT_EVENT_FILE=file.path(p,'04_baseline_deidentified_release.csv'),OUTPUT_DIR=od,SYNTHETIC_N_PATIENTS=as.character(n),SEED=as.character(seed),GENERATE_EVENT_LEVEL='FALSE')
  code<-readLines(path);cut<-grep('^syn_pat\\$n_labs <- simulate_nb_from_model',code);stopifnot(length(cut)==1)
  e<-new.env(parent=globalenv());eval(parse(text=code[seq_len(cut-1)]),e)
  m<-e$lab_model;stopifnot(!is.null(m),isTRUE(m$converged),all(is.finite(coef(m))),is.finite(m$theta),m$theta>0)
  mu<-as.numeric(predict(m,e$pred_pat,type='response'));sm<-as.numeric(predict(m,e$patient_model_df,type='response'))
  stopifnot(all(is.finite(mu)),all(mu>0),all(is.finite(sm)),all(sm>0))
  mu<-pmax(mu,.01);sm<-pmax(sm,.01)
  stopifnot(isTRUE(all.equal(mu,e$predict_count_mu(m,e$pred_pat,mean(e$patient_model_df$n_labs)))))
  rng<-get('.Random.seed',envir=.GlobalEnv);draw<-rnbinom(length(mu),mu=mu,size=m$theta)
  assign('.Random.seed',rng,envir=.GlobalEnv)
  actual<-suppressWarnings(e$simulate_nb_from_model(m,e$pred_pat,e$patient_model_df$n_labs))
  original<-file.path(if(arm=='fixed')'/srv/project/runs/armA_encounterfix_20261022' else '/srv/project/runs/armA_encounter_hurdle_20261022',paste0(arm,'_',seed),'synthetic_A_parametric_patients.csv')
  saved<-read.csv(original)$n_labs;bad<-is.na(saved);lim<-.Machine$integer.max
  high<-!is.finite(draw)|round(draw)>lim;max_enc<-max(e$patient_model_df$n_encounters)
  cf<-check_link(m,e$pred_pat,max_enc)
  rows[[length(rows)+1]]<-data.frame(arm,seed,replay_matches=isTRUE(all.equal(as.numeric(actual),as.numeric(saved))),raw_conversion_matches=isTRUE(all.equal(actual,pmax(suppressWarnings(as.integer(round(draw))),0L))),source_mean_over_limit=any(sm>lim),mean_over_limit=any(mu>lim),draw_over_limit=any(high),has_missing=any(bad),missing_matches_overflow=identical(bad,high),any_affected_encounter_outside_source=any(e$pred_pat$n_encounters[bad]>max_enc),all_affected_encounter_outside_source=all(e$pred_pat$n_encounters[bad]>max_enc),all_affected_means_over_limit=all(mu[bad]>lim),all_affected_cf_means_within_limit=all(cf$cf_mu[bad]<=lim),link_identity=cf$identity)
  if(any(bad))details[[length(details)+1]]<-data.frame(arm,seed,row=which(bad),encounters=e$pred_pat$n_encounters[bad],mu=mu[bad],draw=draw[bad],counterfactual_mu=cf$cf_mu[bad],overflow_probability=pnbinom(lim+.5,mu=mu[bad],size=m$theta,lower.tail=FALSE))
  for(profile in c('source','generated')){
   z<-if(profile=='source')sm else mu
   summaries[[length(summaries)+1]]<-data.frame(arm,seed,profile,mean=mean(z),median=median(z),p99=unname(quantile(z,.99)),max=max(z),theta=m$theta)
  }
  coeffs<-data.frame(term=names(coef(m)),estimate=as.numeric(coef(m)))
 }
 r<-do.call(rbind,rows);flags<-c(all_lab_fits_direct_predictions_valid=TRUE)
 for(arm in c('fixed','hurdle')){
  a<-r[r$arm==arm,];affected<-a[a$has_missing,]
  for(v in c('replay_matches','raw_conversion_matches','missing_matches_overflow','link_identity'))flags[paste0(arm,'_all_',v)]<-all(a[[v]])
  for(v in c('source_mean_over_limit','mean_over_limit','draw_over_limit','any_affected_encounter_outside_source'))flags[paste0(arm,'_any_',v)]<-any(a[[v]])
  for(v in c('all_affected_encounter_outside_source','all_affected_means_over_limit','all_affected_cf_means_within_limit'))flags[paste0(arm,'_',v)]<-nrow(affected)>0&&all(affected[[v]])
 }
 write.csv(r,file.path(out,'attribution_checks.csv'),row.names=FALSE)
 if(length(details))write.csv(do.call(rbind,details),file.path(out,'affected_rows_SERVER_ONLY.csv'),row.names=FALSE)
 write.csv(do.call(rbind,summaries),file.path(out,'prediction_summaries.csv'),row.names=FALSE);write.csv(coeffs,file.path(out,'lab_coefficients.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
}
if(sys.nframe()==0)main_lab()
