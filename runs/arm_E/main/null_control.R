# Re-score the split-half control (split_control.R output) with exchangeability nulls:
# patient-level label permutations (lab rows stay with their patient) refitting the same
# propensity models. Compares against the harness nulls. Prints yes/no only.
# Usage: Rscript null_control.R <SPLIT_BASE> <N_SPLITS> <N_PERM>
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
args <- commandArgs(TRUE); BASE <- args[1]; S <- as.integer(args[2]); K <- as.integer(args[3])
U <- "/srv/project/R Scripts/utility_measures.R"
# Define the harness functions without running its mode dispatch (trailing if-chain) or its relative source().
source(file.path(dirname(U), "arm_C_shared.R"))
for (e in parse(U)) if (!(is.call(e) && deparse(e[[1]]) %in% c("if", "source"))) eval(e, globalenv())
one <- function(s) {
  d <- file.path(BASE, s); set.seed(7000 + s)
  src <- readRDS(file.path(d, "source", "source.rds"))
  sp <- read_csv(file.path(d, "pt.csv"), show_col_types = FALSE) %>%
    transmute(pid = synthetic_patient_id, gender_public = clean_chr(gender_public), age_group_k5 = clean_chr(age_group_k5),
              race_group_k5 = clean_chr(race_group_k5), insurance_group = clean_chr(insurance_group),
              copd_public = yes_no(copd_public), deceased_public = yes_no(deceased_public),
              n_encounters = as.integer(n_encounters), n_labs = as.integer(n_labs))
  sl <- read_csv(file.path(d, "labs.csv"), show_col_types = FALSE) %>%
    transmute(pid = synthetic_patient_id, synthetic_lab_index, synthetic_labevent_id, itemid = clean_chr(itemid),
              valuenum = suppressWarnings(as.numeric(valuenum)), flag, copd_public = yes_no(copd_public),
              age_group_k5 = clean_chr(age_group_k5), gender_public = clean_chr(gender_public),
              hours_since_series_start = as.numeric(hours_since_series_start)) %>%
    filter(is.finite(valuenum), itemid %in% src$items$itemid)
  labs <- prep_labs(sl, src$items, c("synthetic_lab_index", "synthetic_labevent_id"), src$gaps)
  pl <- function(stack) { m <- suppressWarnings(glm(PATIENT_LOGIT, data = stack, family = binomial())); mean((fitted(m) - mean(stack$is_syn))^2) }
  ll <- function(a, b) { st <- lab_stack(a, b, src$levels); m <- suppressWarnings(glm(LAB_LOGIT, data = st, family = binomial()))
    lc <- rpart::rpart(LAB_CART, data = st, method = "anova", control = rpart::rpart.control(cp = CART_CP, minbucket = 5, xval = 0))
    cc <- mean(st$is_syn); c(logistic = mean((fitted(m) - cc)^2), cart = mean((predict(lc) - cc)^2)) }
  ps <- patient_stack(src$patients, sp, src$levels)
  p_obs <- pl(ps); p_null <- replicate(K, { ps$is_syn <- sample(ps$is_syn); pl(ps) })
  # Patient-level permutation of lab rows: pool both groups' patients, reassign group membership by patient.
  a <- src$labs %>% mutate(pid = paste0("s", pid)); b <- labs %>% mutate(pid = paste0("y", pid))
  pool <- bind_rows(a, b); ids <- unique(pool$pid); na <- n_distinct(a$pid)
  l_obs <- ll(a, b)
  l_null <- replicate(K, { g <- sample(ids, na); ll(pool[pool$pid %in% g, ], pool[!pool$pid %in% g, ]) })
  tibble(split = s, level = c("patient", "lab", "lab"), model = c("logistic", "logistic", "cart"),
         std = c((p_obs - mean(p_null)) / sd(p_null), (l_obs - rowMeans(l_null)) / apply(l_null, 1, sd)))
}
res <- bind_rows(parallel::mclapply(seq_len(S), one, mc.cores = S))
write_csv(res, file.path(BASE, "exchangeable_null_std_pmse.csv"))
for (g in split(res, paste(res$level, res$model))) {
  m <- median(g$std)
  cat(sprintf("%-14s exchangeable-null median std pMSE < 2: %s | < 5: %s | < 20: %s\n", paste(g$level[1], g$model[1]),
              ifelse(m < 2, "yes", "no"), ifelse(m < 5, "yes", "no"), ifelse(m < 20, "yes", "no")))
}
