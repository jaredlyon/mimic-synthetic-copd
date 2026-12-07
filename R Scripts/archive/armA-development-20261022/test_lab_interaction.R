root<-'/srv/project/R Scripts'
source(file.path(root,'validate_encounter_hurdle.R'))
set.seed(501);n<-5000
d<-data.frame(copd_binary=rbinom(n,1,.3),death_binary=rbinom(n,1,.2),n_encounters=rpois(n,3),gender_public=factor(sample(c('F','M'),n,TRUE)),age_group_k5=factor(sample(c('A','B'),n,TRUE)),race_group_k5=factor(sample(c('A','B'),n,TRUE)),insurance_group=factor(sample(c('A','B'),n,TRUE)))
d$n_labs<-rnbinom(n,mu=exp(1+.8*log1p(d$n_encounters)+.2*d$copd_binary+.6*d$copd_binary*log1p(d$n_encounters)),size=3)
for(name in c('encounterfix','hurdle')){
 path<-file.path(root,paste0('arm_A_parametric_multivariate_synthetic_copd_',name,'_loglab_interaction.R'));xs<-as.list(parse(path));e<-new.env();e$patient_model_df<-d
 for(nm in c('safe_nb_model','predict_count_mu','simulate_nb_from_model','lab_model')){
  x<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(nm)),xs);stopifnot(length(x)==1);eval(x[[1]],e)
 }
 m<-e$lab_model;stopifnot(isTRUE(m$converged),all(is.finite(coef(m))),m$theta>0,'log1p(n_encounters)'%in%names(coef(m)),!('n_encounters'%in%names(coef(m))))
 nd<-d[rep(1,2),];nd$n_encounters<-c(0,100);nd$copd_binary<-0
 lp<-as.numeric(predict(m,nd,type='link'));stopifnot(abs(diff(lp)-coef(m)['log1p(n_encounters)']*log1p(100))<1e-8)
 nd$copd_binary<-1;lp1<-as.numeric(predict(m,nd,type='link'));stopifnot('copd_binary:log1p(n_encounters)'%in%names(coef(m)),abs(diff(lp1)-(coef(m)['log1p(n_encounters)']+coef(m)['copd_binary:log1p(n_encounters)'])*log1p(100))<1e-8)
 y<-e$simulate_nb_from_model(m,d,d$n_labs);stopifnot(all(is.finite(y)&y>=0&y==floor(y)))
}
source(file.path(root,'test_cohort_integrity.R'))
cat('PASS: both actual interaction fits and COPD-specific slopes, transformed-link identity, finite counts and cohort gates.\n')
