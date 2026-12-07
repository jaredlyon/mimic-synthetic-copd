root<-'/srv/project/R Scripts'
source(file.path(root,'diagnose_encounter_relationship.R'))
trace_eval<-function(code,e){
 xs<-parse(text=code,keep.source=TRUE);w<-list()
 for(i in seq_along(xs)){
  withCallingHandlers(eval(xs[[i]],e),warning=function(cnd){
   w[[length(w)+1]]<<-data.frame(expression_index=i,expression=paste(deparse(xs[[i]]),collapse=' '),message=conditionMessage(cnd),call=paste(deparse(conditionCall(cnd)),collapse=' '),stack=paste(vapply(sys.calls(),function(z)paste(deparse(z),collapse=' '),character(1)),collapse=' | '));invokeRestart('muffleWarning')
  })
 }
 if(length(w))do.call(rbind,w) else data.frame(expression_index=integer(),expression=character(),message=character(),call=character(),stack=character())
}
count_ok<-function(d)all(vapply(d[c('n_encounters','n_labs','n_rows_patient')],function(x)all(is.finite(x)&x>=0&x==floor(x)),logical(1)))
main_trace<-function(){
 out<-Sys.getenv('TRACE_DIR');stopifnot(nzchar(out),!file.exists(out));dir.create(out,recursive=TRUE)
 p<-'/srv/project/runs/armB_baseline/p';raw<-read.csv(file.path(p,'02_patient_summary_baseline.csv'))
 flags<-c(source_count_fields_complete_and_valid=count_ok(raw));ww<-list();rows<-list()
 for(arm in c('fixed','hurdle'))for(seed in 20260507:20260516){
  path<-file.path(root,if(arm=='fixed')'arm_A_parametric_multivariate_synthetic_copd_encounterfix.R' else 'arm_A_parametric_multivariate_synthetic_copd_hurdle.R')
  original<-file.path(if(arm=='fixed')'/srv/project/runs/armA_encounterfix_20261022' else '/srv/project/runs/armA_encounter_hurdle_20261022',paste0(arm,'_',seed),'synthetic_A_parametric_patients.csv')
  od<-file.path(out,paste0(arm,'_',seed));dir.create(od)
  Sys.setenv(INPUT_PATIENT_FILE=file.path(p,'02_patient_summary_baseline.csv'),INPUT_EVENT_FILE=file.path(p,'04_baseline_deidentified_release.csv'),OUTPUT_DIR=od,SYNTHETIC_N_PATIENTS=as.character(nrow(raw)),SEED=as.character(seed),GENERATE_EVENT_LEVEL='FALSE')
  code<-readLines(path);cut<-grep('^# ------------------------ FIT EVENT-LEVEL CONDITIONAL SAMPLERS',code);stopifnot(length(cut)==1)
  e<-new.env(parent=globalenv());w<-trace_eval(code[seq_len(cut-1)],e)
  if(nrow(w)){w$arm<-arm;w$seed<-seed;ww[[length(ww)+1]]<-w}
  a<-read.csv(original);b<-read.csv(file.path(od,'synthetic_A_parametric_patients.csv'))
  z<-prepare(a)
  rows[[length(rows)+1]]<-data.frame(arm,seed,replay_matches_original=isTRUE(all.equal(a,b)),counts_valid=count_ok(a),encounters_valid=all(is.finite(a$n_encounters)&a$n_encounters>=0),labs_valid=all(is.finite(a$n_labs)&a$n_labs>=0),rows_valid=all(is.finite(a$n_rows_patient)&a$n_rows_patient>=0),regression_retains_all_rows=nrow(z$model)==nrow(a),regression_retains_all_without_labs=all(complete.cases(z$all[c(cats,'n_encounters','copd_binary')])&is.finite(z$all$n_encounters)))
 }
 w<-if(length(ww))do.call(rbind,ww) else data.frame(message=character(),expression=character(),arm=character())
 r<-do.call(rbind,rows)
 for(arm in c('fixed','hurdle')){
  rr<-r[r$arm==arm,];z<-w[w$arm==arm&w$message=='NAs introduced by coercion to integer range',]
  flags[paste0(arm,'_any_integer_range_warning')]<-nrow(z)>0
  flags[paste0(arm,'_all_integer_warnings_at_lab_assignment')]<-nrow(z)>0&&all(grepl('^syn_pat\\$n_labs <- simulate_nb_from_model',z$expression))
  for(nm in setdiff(names(r),c('arm','seed')))flags[paste0(arm,'_all_',nm)]<-all(rr[[nm]])
 }
 write.csv(w,file.path(out,'warning_trace.csv'),row.names=FALSE);write.csv(r,file.path(out,'integrity_checks.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
}
if(sys.nframe()==0)main_trace()
