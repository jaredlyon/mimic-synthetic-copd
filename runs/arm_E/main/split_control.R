# Gate-feasibility control: score one REAL patient half as if it were a synthetic arm against
# the other half as source. A perfect honest generator behaves like an independent real sample,
# so a pMSE gate that this control fails cannot be passed without copying the source.
# Usage: Rscript split_control.R <P_DIR> <OUT_BASE> <N_SPLITS>. Prints yes/no only.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
args <- commandArgs(TRUE)
P <- args[1]; OUT <- args[2]; S <- as.integer(args[3])
U <- "/srv/project/R Scripts/utility_measures.R"
pt <- read_csv(file.path(P, "02_patient_summary_baseline.csv"), show_col_types = FALSE)
ev <- read_csv(file.path(P, "03_internal_analytic_dataset.csv"), show_col_types = FALSE)
one <- function(s) {
  set.seed(9000 + s)
  h1 <- sample(pt$public_patient_id, floor(0.45 * nrow(pt)))  # "synthetic" half must cover the trajectory sample
  d <- file.path(OUT, s); src <- file.path(d, "p"); dir.create(src, recursive = TRUE, showWarnings = FALSE)
  write_csv(pt %>% filter(public_patient_id %in% h1), file.path(src, "02_patient_summary_baseline.csv"))
  write_csv(ev %>% filter(public_patient_id %in% h1), file.path(src, "03_internal_analytic_dataset.csv"))
  p2 <- pt %>% filter(!public_patient_id %in% h1)
  sp <- p2 %>% transmute(synthetic_patient_id = public_patient_id, gender_public, age_group_k5, race_group_k5,
                         insurance_group = insurance_public_coarse, copd_public, deceased_public, n_encounters, n_labs)
  sl <- ev %>% filter(public_patient_id %in% p2$public_patient_id) %>%
    transmute(synthetic_patient_id = public_patient_id, synthetic_labevent_id = labevent_id, itemid, valuenum, flag,
              t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600) %>%
    filter(!is.na(t)) %>% arrange(synthetic_patient_id, t, synthetic_labevent_id) %>%
    group_by(synthetic_patient_id) %>% mutate(synthetic_lab_index = row_number()) %>%
    group_by(synthetic_patient_id, itemid) %>% mutate(hours_since_series_start = t - min(t)) %>% ungroup() %>% select(-t) %>%
    inner_join(sp %>% select(synthetic_patient_id, copd_public, age_group_k5, gender_public), by = "synthetic_patient_id")
  write_csv(sp, file.path(d, "pt.csv")); write_csv(sl, file.path(d, "labs.csv"))
  rc1 <- system2("Rscript", c(shQuote(U), "source", src, d), stdout = file.path(d, "source.log"), stderr = file.path(d, "source.log"))
  rc2 <- system2("Rscript", c(shQuote(U), "arm", d, "B", "1", file.path(d, "pt.csv"), file.path(d, "labs.csv")),
                 stdout = file.path(d, "arm.log"), stderr = file.path(d, "arm.log"))
  if (rc1 != 0 || rc2 != 0) return(tibble(split = s, ok = FALSE))
  pm <- read_csv(file.path(d, "reps/1/B_pmse.csv"), show_col_types = FALSE)
  pr <- read_csv(file.path(d, "reps/1/B_pmse_perm.csv"), show_col_types = FALSE) %>%
    group_by(level) %>% summarise(pm = mean(perm_pmse), ps = sd(perm_pmse), .groups = "drop")
  pm %>% left_join(pr, by = "level") %>%
    mutate(null_mean = ifelse(model == "cart", pm, null_mean), null_sd = ifelse(model == "cart", ps, null_sd),
           std = (pmse - null_mean) / null_sd, split = s, ok = TRUE) %>% select(split, ok, level, model, std)
}
res <- bind_rows(parallel::mclapply(seq_len(S), one, mc.cores = S))
write_csv(res, file.path(OUT, "split_std_pmse.csv"))
cat("all splits scored:", ifelse(all(res$ok), "yes", "no"), "\n")
for (g in split(res[res$ok, ], paste(res$level[res$ok], res$model[res$ok]))) {
  m <- median(g$std)
  cat(sprintf("%-22s median std pMSE < 2: %s | < 5: %s | < 20: %s | < 100: %s\n", paste(g$level[1], g$model[1]),
              ifelse(m < 2, "yes", "no"), ifelse(m < 5, "yes", "no"), ifelse(m < 20, "yes", "no"), ifelse(m < 100, "yes", "no")))
}
