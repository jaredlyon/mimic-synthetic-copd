# Entirely made-up data; no project data files are read.
base <- '/srv/project/R Scripts/arm_A_parametric_multivariate_synthetic_copd_revised_dplyrfix.R'
fixed <- '/srv/project/R Scripts/arm_A_parametric_multivariate_synthetic_copd_encounterfix.R'
extract <- function(path, name, env) {
  xs <- parse(path)
  found <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) && identical(x[[2]], as.name(name)), as.list(xs))
  stopifnot(length(found) == 1)
  eval(found[[1]], env)
}
set.seed(101)
n <- 3000
fake <- data.frame(copd_binary = rbinom(n,1,.4), death_binary = rbinom(n,1,.2),
 gender_public=factor(sample(c('F','M'),n,TRUE)), age_group_k5=factor(sample(c('young','old'),n,TRUE)),
 race_group_k5=factor(sample(c('A','B'),n,TRUE)), insurance_group=factor(sample(c('A','B'),n,TRUE)))
fake$n_encounters <- rnbinom(n, mu=exp(1+.8*fake$copd_binary+.3*fake$death_binary),size=4)
envs <- lapply(c(base,fixed), function(path) {
 e <- new.env(parent=globalenv()); e$patient_model_df <- fake
 for (nm in c('safe_nb_model','predict_count_mu','enc_model')) extract(path,nm,e)
 e
})
nd <- fake[1:2,]; nd$copd_binary <- c(0,1); nd$death_binary <- NULL
for (v in c('gender_public','age_group_k5','race_group_k5','insurance_group')) nd[[v]][2] <- nd[[v]][1]
b <- envs[[1]]; f <- envs[[2]]
stopifnot(!is.null(b$enc_model),!is.null(f$enc_model))
stopifnot(inherits(try(predict(b$enc_model,nd,type='response'),silent=TRUE),'try-error'))
stopifnot(all(b$predict_count_mu(b$enc_model,nd,7)==7))
mu <- predict(f$enc_model,nd,type='response')
stopifnot(all(is.finite(mu)), mu[2]>mu[1], isTRUE(all.equal(unname(mu),f$predict_count_mu(f$enc_model,nd,7))))
stopifnot(!('death_binary' %in% all.vars(delete.response(terms(f$enc_model)))))
cat('PASS: baseline missing-predictor failure and constant fallback reproduced.\n')
cat('PASS: revised model predicts directly and responds to COPD on invented data.\n')
cat('PASS: both complete generator scripts parse.\n')
