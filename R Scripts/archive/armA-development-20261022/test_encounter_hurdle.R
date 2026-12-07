root <- '/srv/project/R Scripts'
path <- file.path(root,'arm_A_parametric_multivariate_synthetic_copd_hurdle.R')
xs<-as.list(parse(path));e<-new.env()
for(nm in c('fit_encounter_hurdle','hurdle_parameters','draw_hurdle_counts','simulate_encounter_hurdle')){
 z<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(nm)),xs);stopifnot(length(z)==1);eval(z[[1]],e)
}
set.seed(42)
n<-300000;mu<-rep(c(.1,2,15),length.out=n);pp<-rep(c(.2,.6,.95),length.out=n);theta<-2
x<-e$draw_hurdle_counts(mu,pp,theta)
surv<- -expm1(-theta*log1p(mu/theta));ey<-pp*mu/surv;ey2<-pp*(mu+mu^2/theta+mu^2)/surv
stopifnot(all(x>=0 & x==floor(x)),abs(mean(x)-mean(ey))<.08,abs(var(x)-(mean(ey2)-mean(ey)^2))<2,abs(mean(x==0)-mean(1-pp))<.004)
stopifnot(all(e$draw_hurdle_counts(rep(1e-10,1000),rep(1,1000),2)>=1),all(e$draw_hurdle_counts(rep(1,1000),rep(0,1000),2)==0))
set.seed(9);a<-e$draw_hurdle_counts(mu,pp,theta);set.seed(9);b<-e$draw_hurdle_counts(mu,pp,theta);stopifnot(identical(a,b))
set.seed(18);d<-data.frame(copd_binary=rbinom(6000,1,.3),gender_public=factor(sample(c('F','M'),6000,TRUE)),age_group_k5=factor(sample(c('A','B'),6000,TRUE)),race_group_k5=factor(sample(c('A','B'),6000,TRUE)),insurance_group=factor(sample(c('A','B'),6000,TRUE)))
d$n_encounters<-e$draw_hurdle_counts(exp(.5+.7*d$copd_binary),plogis(.3+d$copd_binary),2)
e$patient_model_df<-d
z<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('enc_model')),xs);stopifnot(length(z)==1);eval(z[[1]],e)
p<-e$hurdle_parameters(e$enc_model,d);surv<- -expm1(-p$theta*log1p(p$mu/p$theta))
stopifnot(max(abs(p$p_positive*p$mu/surv-as.numeric(predict(e$enc_model,d,type='response'))))<1e-7)
stopifnot(all(e$simulate_encounter_hurdle(e$enc_model,d)>=0))
cat('PASS: hurdle support, zeros, moments, extreme means, reproducibility, extracted fit and package mean agreement.\n')
