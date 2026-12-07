source('/srv/project/R Scripts/compare_lab_curves.R')
set.seed(35);n<-1500;d<-data.frame(copd_public=rep(c('No','Yes'),each=n/2),n_encounters=rpois(n,3),death_binary=rbinom(n,1,.1),gender_public=factor(sample(c('F','M'),n,TRUE)),age_group_k5=factor(sample(c('A','B'),n,TRUE)),race_group_k5=factor(sample(c('A','B'),n,TRUE)),insurance_group=factor(sample(c('A','B'),n,TRUE)));d$copd_binary<-as.integer(d$copd_public=='Yes');d$n_labs<-rnbinom(n,mu=exp(1+.7*log1p(d$n_encounters)),size=3)
f<-fold_ids(d$copd_public,55);stopifnot(identical(f,fold_ids(d$copd_public,55)),all(tabulate(f,5)==300))
for(nm in names(curve_formulas())){tr<-d[f!=1,];te<-d[f==1,];z<-fit_curve(curve_formulas()[[nm]],tr,te);stopifnot(z$valid);m<-MASS::glm.nb(curve_formulas()[[nm]],data=tr);stopifnot(isTRUE(all.equal(z$mu,as.numeric(predict(m,te,type='response')))));te$n_encounters<-te$n_encounters+100;zz<-fit_curve(curve_formulas()[[nm]],tr,te);stopifnot(zz$valid)}
bad<-d;bad$n_labs[1]<-NA;stopifnot(!fit_curve(curve_formulas()$additive,bad,d)$valid)
s<-score_cv(rep(2,20),rep(2,20),rep(3,20));stopifnot(s['mae']==0,s['log_mae']==0,abs(s['nll']+dnbinom(2,mu=2,size=3,log=TRUE))<1e-12)
a<-shape_cv(d[1:5,],rep(2,5),rep(3,5),list(No=2,Yes=2));stopifnot(!any(a$eligible),all(is.na(a$mean_error)))
cat('PASS: folds, exact fitted CV prediction, spline extrapolation, missing-data rejection, scores and suppression.\n')
