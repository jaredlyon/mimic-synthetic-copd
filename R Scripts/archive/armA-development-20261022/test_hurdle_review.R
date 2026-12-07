source('/srv/project/R Scripts/review_hurdle_tradeoff.R')
g<-expand.grid(arm=c('fixed','hurdle'),seed=1:10,copd=c('No','Yes'));g$mean<-ifelse(g$arm=='fixed',2,2.4);g$suppressed<-FALSE
g<-rbind(g,data.frame(arm='source',seed=NA,copd=c('No','Yes'),mean=2,suppressed=FALSE))
m<-expand.grid(arm=c('fixed','hurdle'),seed=1:10);m$mean_relative_error<-ifelse(m$arm=='fixed',0,.2)
r<-review_means(g,m,'This function is deprecated')
stopifnot(all(r$flags[1:7]),!r$flags[8])
cat('PASS: invented mean tradeoff and warning classification.\n')
