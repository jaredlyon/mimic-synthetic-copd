# Privacy-gate feasibility control: score one REAL patient half as the "synthetic" arm against the other half,
# with Arm E's exact privacy code (traj/diff/profile/panel). An independent real sample is the ideal non-copying
# generator; gates it fails at chance rates cannot be required in every replicate. Prints counts of failing splits only.
# Usage: Rscript priv_split.R <N_SPLITS>
suppressPackageStartupMessages({ library(dplyr); library(readr) })
S <- as.integer(commandArgs(TRUE)[1])
E <- "/srv/project/R Scripts/arm_E_hybrid_synthetic_copd.R"
source(file.path(dirname(E), "arm_C_shared.R"))
ex <- parse(E); for (e in ex[-length(ex)]) if (!(is.call(e) && deparse(e[[1]])[1] == "source")) eval(e, globalenv())
P <- "/srv/project/runs/inputs/deid"
pt <- read_csv(file.path(P, "02_patient_summary_baseline.csv"), col_types = cols(.default = col_character())) %>%
  transmute(public_patient_id, gender_public, age_group_k5, race_group_k5, insurance_group = insurance_public_coarse,
            copd_public, deceased_public, n_encounters, n_labs) %>% distinct(public_patient_id, .keep_all = TRUE)
for (v in CATEGORICAL) pt[[v]] <- if (v %in% c("copd_public", "deceased_public")) yes_no(pt[[v]]) else clean_chr(pt[[v]])
for (v in COUNTS) pt[[v]] <- pmax(round(as.numeric(pt[[v]])), 0)
ev <- read_csv(file.path(P, "03_internal_analytic_dataset.csv"), col_types = cols(.default = col_character()),
  col_select = c(public_patient_id, labevent_id, itemid, charttime_parsed, valuenum)) %>%
  mutate(valuenum = as.numeric(valuenum), t = as.numeric(as.POSIXct(charttime_parsed, tz = "UTC")) / 3600) %>%
  filter(is.finite(valuenum), is.finite(t), public_patient_id %in% pt$public_patient_id)
items <- ev %>% group_by(itemid) %>% summarise(n_patients = n_distinct(public_patient_id), sd = sd(valuenum), .groups = "drop") %>%
  filter(n_patients >= 11, is.finite(sd), sd > 0)
m <- lapply(items$itemid, function(id) lab_marginal(ev$valuenum[ev$itemid == id]))
for (nm in c("transform", "lambda", "tmu", "tsd")) items[[nm]] <- vapply(m, function(x) x[[nm]], m[[1]][[nm]])
ev <- ev %>% filter(itemid %in% items$itemid)
panel_labs <- items %>% arrange(desc(n_patients), itemid) %>% slice_head(n = 20L)
one <- function(s) {
  set.seed(5000 + s)
  s2 <- sample(pt$public_patient_id, floor(nrow(pt) / 2))
  p1 <- pt[!pt$public_patient_id %in% s2, ]; p2 <- pt[pt$public_patient_id %in% s2, ]
  rr <- ev %>% filter(public_patient_id %in% p1$public_patient_id) %>% transmute(pid = public_patient_id, itemid, ord = t, value = valuenum)
  sr <- ev %>% filter(public_patient_id %in% p2$public_patient_id) %>% transmute(pid = public_patient_id, itemid, ord = t, value = valuenum)
  pats <- unique(rr$pid)
  traj <- privacy_metrics(trajectories(rr, items), trajectories(sr, items), pats, s)
  diffs <- privacy_metrics(diff_trajectories(rr, items), diff_trajectories(sr, items), pats, s)
  set.seed(s)
  h1 <- sample.int(nrow(p1), floor(nrow(p1) / 2)); h2 <- setdiff(seq_len(nrow(p1)), h1)
  n_c <- min(2000L, nrow(p2), length(h1)); q <- sample.int(nrow(p2), n_c); h1 <- h1[sample.int(length(h1), n_c)]
  scale <- vapply(p1[COUNTS], function(x) sd(log1p(x)), numeric(1))
  ps <- profile_privacy_compare(p2[q, PROFILE], p1[h2, ], scale); ph <- profile_privacy_compare(p1[h1, ], p1[h2, ], scale)
  rp <- panel_counts(rr$pid, rr$itemid, p1$public_patient_id, panel_labs$itemid)
  sp <- panel_counts(sr$pid, sr$itemid, p2$public_patient_id, panel_labs$itemid)
  pp <- panel_privacy_compare(sp[q, , drop = FALSE], rp[h2, , drop = FALSE]); pph <- panel_privacy_compare(rp[h1, , drop = FALSE], rp[h2, , drop = FALSE])
  data.frame(split = s, gate = rep(c("traj", "diff", "profile", "panel"), each = 2), part = rep(c("exact", "nn"), 4),
    pass = c(traj[["exact_syn"]] <= traj[["exact_holdout"]], traj[["nn_syn"]] >= .9 * traj[["nn_holdout"]],
             diffs[["exact_syn"]] <= diffs[["exact_holdout"]], diffs[["nn_syn"]] >= .9 * diffs[["nn_holdout"]],
             ps[["exact"]] <= ph[["exact"]], ps[["nn"]] >= .9 * ph[["nn"]], pp[["exact"]] <= pph[["exact"]], pp[["nn"]] >= .9 * pph[["nn"]]))
}
res <- bind_rows(parallel::mclapply(seq_len(S), one, mc.cores = min(S, 8)))
control <- res %>% group_by(gate, part) %>%
  summarise(n_splits = n(), n_fail = sum(!pass), .groups = "drop") %>%
  select(gate, part, n_splits, n_fail)
write_csv(control, "/srv/project/runs/arm_E/main/privacy_control.csv")
for (g in split(res, paste(res$gate, res$part))) cat(sprintf("real-vs-real %-8s %-5s failing splits: %d of %d\n", g$gate[1], g$part[1], sum(!g$pass), nrow(g)))
