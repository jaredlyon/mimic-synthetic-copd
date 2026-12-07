term_metrics<-function(x){
 cols<-c('estimate_source','estimate_synthetic','std_error_source','std_error_synthetic','p_value_source','p_value_synthetic')
 stopifnot(all(cols%in%names(x)),!anyDuplicated(x$term),!anyNA(x$term),all(x$term!='(Intercept)'),all(vapply(x[cols],function(z)all(is.finite(z)),logical(1))),all(x$std_error_source>0),all(x$std_error_synthetic>0),all(x$p_value_source>=0&x$p_value_source<=1),all(x$p_value_synthetic>=0&x$p_value_synthetic<=1))
 x$standardized_error<-abs(x$estimate_synthetic-x$estimate_source)/x$std_error_source
 sl<-x$estimate_source-1.96*x$std_error_source;su<-x$estimate_source+1.96*x$std_error_source
 yl<-x$estimate_synthetic-1.96*x$std_error_synthetic;yu<-x$estimate_synthetic+1.96*x$std_error_synthetic
 width<-pmax(0,pmin(su,yu)-pmax(sl,yl))
 x$overlap<-.5*(width/(su-sl)+width/(yu-yl))
 x$joint_agreement<-sign(x$estimate_source)==sign(x$estimate_synthetic)&(x$p_value_source<.05)==(x$p_value_synthetic<.05)
 x
}
validate_terms<-function(x){
 stopifnot(!anyDuplicated(x[c('arm','seed','term')]))
 groups<-split(x,interaction(x$arm,x$seed,drop=TRUE));ref<-groups[[1]][order(groups[[1]]$term),c('term','estimate_source','std_error_source','p_value_source')]
 for(g in groups){z<-g[order(g$term),names(ref)];stopifnot(isTRUE(all.equal(ref,z,check.attributes=FALSE)))}
 invisible(TRUE)
}
main_decision<-function(){
 input<-'/srv/project/runs/armA_lab_interaction_20261022';out<-paste0(input,'_decision');stopifnot(!file.exists(out));dir.create(out)
 x<-read.csv(file.path(input,'all_term_comparisons.csv'));r<-read.csv(file.path(input,'regression_comparisons.csv'));sh<-read.csv(file.path(input,'source_shape_comparison.csv'))
 arms<-c('fixed_loglab','fixed_interaction','hurdle_loglab','hurdle_interaction')
 stopifnot(setequal(unique(x$arm),arms),all(sh$eligible_new),all(sh$eligible_old))
 for(a in arms)stopifnot(setequal(unique(x$seed[x$arm==a]),20260507:20260516))
 validate_terms(x)
 tt<-do.call(rbind,lapply(split(x,interaction(x$arm,x$seed,drop=TRUE)),term_metrics))
 summary<-do.call(rbind,lapply(split(tt,interaction(tt$arm,tt$seed,drop=TRUE)),function(z)data.frame(arm=z$arm[1],seed=z$seed[1],maximum_standardized_error=max(z$standardized_error),mean_interval_overlap=mean(z$overlap),joint_agreement_fraction=mean(z$joint_agreement))))
 med<-aggregate(cbind(maximum_standardized_error,mean_interval_overlap,joint_agreement_fraction)~arm,summary,median)
 flags<-c(all_term_sets_aligned_and_valid=TRUE)
 delta<-list()
 for(kind in c('fixed','hurdle')){
  old<-paste0(kind,'_loglab');new<-paste0(kind,'_interaction');a<-med[med$arm==old,];b<-med[med$arm==new,]
  rr<-r[r$spec=='full',];stopifnot(all(rr$valid),all(is.finite(rr$absolute_standardized_gap)),all(is.finite(rr$interval_overlap)))
  eg<-median(rr$absolute_standardized_gap[rr$arm==new])-median(rr$absolute_standardized_gap[rr$arm==old]);io<-median(rr$interval_overlap[rr$arm==new])-median(rr$interval_overlap[rr$arm==old])
  mg<-b$maximum_standardized_error-a$maximum_standardized_error;og<-b$mean_interval_overlap-a$mean_interval_overlap;jg<-b$joint_agreement_fraction-a$joint_agreement_fraction
  flags[paste0(kind,'_encounter_error_increase_le_0_25')]<-eg<=.25
  flags[paste0(kind,'_encounter_overlap_decrease_le_0_05')]<-io>= -.05
  flags[paste0(kind,'_maximum_term_error_increase_le_0_25')]<-mg<=.25
  flags[paste0(kind,'_mean_term_overlap_decrease_le_0_05')]<-og>= -.05
  flags[paste0(kind,'_joint_agreement_decrease_le_0_10')]<-jg>= -.10
  flags[paste0(kind,'_maximum_term_error_strictly_improved')]<-mg<0
  flags[paste0(kind,'_joint_agreement_strictly_improved')]<-jg>0
  delta[[kind]]<-data.frame(kind,encounter_error_change=eg,encounter_overlap_change=io,maximum_term_error_change=mg,mean_term_overlap_change=og,joint_agreement_change=jg)
 }
 high<-sh[sh$copd=='Yes'&sh$stratum=='high',];stopifnot(nrow(high)==1)
 flags['target_mean_error_reduction_ge_0_02']<-high$mean_error_old-high$mean_error_new>=.02
 flags['target_mean_error_le_0_20']<-high$mean_error_new<=.20
 flags['worst_source_stratum_mean_error_le_0_20']<-max(sh$mean_error_new)<=.20
 flags['worst_source_stratum_sd_error_le_0_50']<-max(sh$sd_error_new)<=.50
 changes<-do.call(rbind,delta)
 write.csv(tt,file.path(out,'per_term_metrics.csv'),row.names=FALSE);write.csv(summary,file.path(out,'per_seed_metrics.csv'),row.names=FALSE);write.csv(med,file.path(out,'median_scorecard.csv'),row.names=FALSE);write.csv(changes,file.path(out,'interaction_changes.csv'),row.names=FALSE)
 writeLines(paste(names(flags),ifelse(flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
 capture.output({cat('ALL-TERM UTILITY: medians over ten development seeds\n');print(med,row.names=FALSE);cat('\nINTERACTION MINUS ADDITIVE: lower errors / higher overlap and agreement are better\n');print(changes,row.names=FALSE);cat('\nSOURCE SHAPE ERRORS: absolute relative errors\n');print(sh[c('copd','stratum','mean_error_old','mean_error_new','sd_error_old','sd_error_new')],row.names=FALSE)},file=file.path(out,'human_review.txt'))
}
if(sys.nframe()==0)main_decision()
