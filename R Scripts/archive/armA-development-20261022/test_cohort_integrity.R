source('/srv/project/R Scripts/validate_encounter_hurdle.R')
d<-data.frame(n_encounters=0:2,n_labs=1:3,n_rows_patient=1:3);p<-list(model=d)
stopifnot(isTRUE(assert_complete_cohort(d,p)))
for(v in c(NA,Inf,-1,.5)){
 bad<-d;bad$n_labs[1]<-v
 stopifnot(inherits(try(assert_complete_cohort(bad,p),silent=TRUE),'try-error'))
}
stopifnot(inherits(try(assert_complete_cohort(d,list(model=d[1:2,])),silent=TRUE),'try-error'))
cat('PASS: complete cohorts accepted; missing, infinite, negative, fractional counts and omitted rows rejected.\n')
