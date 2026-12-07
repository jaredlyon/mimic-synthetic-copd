# All numerical/text output is server-only; externally view only flags.
review_means<-function(g,m,w){
 stopifnot(!any(g$suppressed),all(is.finite(g$mean)),all(is.finite(m$mean_relative_error)))
 a<-m[m$arm=='fixed',];b<-m[m$arm=='hurdle',]
 pairs<-merge(a,b,by='seed',suffixes=c('_fixed','_hurdle'));stopifnot(nrow(pairs)==10,!anyDuplicated(pairs$seed))
 flags<-c(overall_median_relative_mean_error_increase_gt_0_05=median(b$mean_relative_error)-median(a$mean_relative_error)>.05,hurdle_median_relative_mean_error_gt_0_10=median(b$mean_relative_error)>.10)
 rows<-list()
 for(gr in c('No','Yes')){
  s<-g$mean[g$arm=='source'&g$copd==gr];stopifnot(length(s)==1,is.finite(s),s>0)
  z<-g[g$arm!='source'&g$copd==gr,c('arm','seed','mean')]
  z$copd<-gr;z$source_mean<-s;z$signed_relative_error<-(z$mean-s)/s;z$absolute_relative_error<-abs(z$signed_relative_error)
  aa<-z$absolute_relative_error[z$arm=='fixed'];bb<-z$absolute_relative_error[z$arm=='hurdle'];stopifnot(length(aa)==10,length(bb)==10)
  flags[paste0(gr,'_median_relative_mean_error_increase_gt_0_05')]<-median(bb)-median(aa)>.05
  flags[paste0(gr,'_hurdle_median_signed_mean_error_positive')]<-median(z$signed_relative_error[z$arm=='hurdle'])>0
  rows[[gr]]<-z
 }
 dep<-grepl('deprecat|tidyselect',w,ignore.case=TRUE)
 flags['all_generation_warnings_match_deprecation_patterns']<-length(w)>0&&all(dep)
 flags['any_generation_warning_matches_numerical_failure_patterns']<-any(grepl('did not converge|non.?converg|iteration limit|alternation limit|NaN|singular',w,ignore.case=TRUE))
 list(flags=flags,groups=do.call(rbind,rows),pairs=pairs)
}
main<-function(){
 d<-'/srv/project/runs/armA_encounter_hurdle_20261022';out<-paste0(d,'_review');stopifnot(!file.exists(out));dir.create(out)
 g<-read.csv(file.path(d,'encounter_by_copd.csv'));m<-read.csv(file.path(d,'marginal_checks.csv'));w<-read.csv(file.path(d,'generation_warnings.csv'))
 r<-review_means(g,m,w$message)
 writeLines(paste(names(r$flags),ifelse(r$flags,'yes','no'),sep=': '),file.path(out,'boolean_checks.txt'))
 write.csv(r$groups,file.path(out,'group_mean_review.csv'),row.names=FALSE)
 write.csv(r$pairs,file.path(out,'paired_mean_review.csv'),row.names=FALSE)
 capture.output({cat('GENERATION WARNINGS: inspect wording before declaring harmless\n');print(unique(w[c('stage','message')]),row.names=FALSE);cat('\nMEDIAN RELATIVE MEAN ERRORS BY GROUP\n');print(aggregate(cbind(signed_relative_error,absolute_relative_error)~arm+copd,r$groups,median),row.names=FALSE);cat('\nOVERALL MEDIAN RELATIVE MEAN ERRORS\n');print(aggregate(mean_relative_error~arm,m,median),row.names=FALSE);cat('\nPAIRED OVERALL MEAN ERRORS\n');print(r$pairs[c('seed','mean_relative_error_fixed','mean_relative_error_hurdle')],row.names=FALSE)},file=file.path(out,'human_review.txt'))
}
if(sys.nframe()==0)main()
