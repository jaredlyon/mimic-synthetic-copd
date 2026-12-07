# Entirely invented data; no clinical data read.
source('/srv/project/R Scripts/diagnose_encounter_relationship.R')
set.seed(721)
n<-2000
d<-data.frame(gender_public=sample(c('F','M'),n,TRUE),age_group_k5=sample(c('young','old'),n,TRUE),race_group_k5=sample(c('A','B'),n,TRUE),insurance_public_coarse=sample(c('A','B'),n,TRUE),n_encounters=rpois(n,3),n_labs=rpois(n,10))
d$copd_public<-ifelse(rbinom(n,1,plogis(-1+.2*d$n_encounters-.05*d$n_labs)),'Yes','No')
d$n_labs[1]<-NA
p<-prepare(d); f<-fit_one(p$model,'full'); r<-fit_one(p$model,'reduced')
stopifnot(f$valid,r$valid,identical(f$rows,r$rows),f$n==n-1,'n_labs'%in%f$terms,!('n_labs'%in%r$terms))
x<-compare(f,f); stopifnot(x$valid,x$absolute_gap==0,x$absolute_standardized_gap==0,abs(x$interval_overlap-1)<1e-12)
s<-group_summary(data.frame(copd_public=rep(c('No','Yes'),each=12),n_encounters=rep(0:11,2)))
stopifnot(all(s$mean==5.5),all(s$zero_fraction==1/12),all(s$p95==10.45))
small<-group_summary(data.frame(copd_public=rep('Yes',5),n_encounters=1:5))
stopifnot(all(small$suppressed),all(is.na(small$n)),all(is.na(small$mean)))
cat('PASS: common analysis rows, full/reduced specifications, identical-fit metrics, known group summaries, and small-group suppression.\n')
