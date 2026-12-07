args <- commandArgs(trailingOnly = TRUE)
get_arg_or_env <- function(i, env_name, default = NA_character_) {
    if (length(args) >= i && nzchar(args[[i]])) 
        return(args[[i]])
    val <- Sys.getenv(env_name, unset = default)
    val
}
BASE_PATH <- normalizePath(get_arg_or_env(5, "BASE_PATH", getwd()), mustWork = FALSE)
INPUT_PATIENT_FILE <- normalizePath(get_arg_or_env(1, "INPUT_PATIENT_FILE", file.path(BASE_PATH, "02_patient_summary_baseline.csv")), mustWork = FALSE)
INPUT_EVENT_FILE <- normalizePath(get_arg_or_env(2, "INPUT_EVENT_FILE", file.path(BASE_PATH, "04_baseline_deidentified_release.csv")), mustWork = FALSE)
OUTPUT_DIR <- normalizePath(get_arg_or_env(3, "OUTPUT_DIR", file.path(dirname(INPUT_PATIENT_FILE), "synthetic_arm_A_outputs")), mustWork = FALSE)
SYNTHETIC_N_PATIENTS_SETTING <- get_arg_or_env(4, "SYNTHETIC_N_PATIENTS", "auto")
SEED <- as.integer(Sys.getenv("SEED", unset = "20260507"))
GENERATE_EVENT_LEVEL <- tolower(Sys.getenv("GENERATE_EVENT_LEVEL", unset = "TRUE")) %in% c("true", "t", "1", "yes", "y")
MAX_SYNTHETIC_EVENT_ROWS <- suppressWarnings(as.numeric(Sys.getenv("MAX_SYNTHETIC_EVENT_ROWS", unset = "Inf")))
LAPLACE_ALPHA <- as.numeric(Sys.getenv("LAPLACE_ALPHA", unset = "0.5"))
if (!file.exists(INPUT_PATIENT_FILE)) stop("INPUT_PATIENT_FILE not found: ", INPUT_PATIENT_FILE)
if (!file.exists(INPUT_EVENT_FILE)) stop("INPUT_EVENT_FILE not found: ", INPUT_EVENT_FILE)
required_packages <- c("dplyr", "tidyr", "readr", "tibble", "stringr", "purrr", "MASS", "nnet", "pROC")
install_if_missing <- function(pkgs) {
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing) > 0) {
        install.packages(missing, repos = "https://cloud.r-project.org")
    }
}
install_if_missing(required_packages)
suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(readr)
    library(tibble)
    library(stringr)
    library(purrr)
    library(MASS)
    library(nnet)
    library(pROC)
})
set.seed(SEED)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
clean_chr <- function(x) {
    x <- as.character(x)
    x[is.na(x) | stringr::str_trim(x) == "" | tolower(x) %in% c("na", "nan", "null")] <- "Unknown"
    x
}
make_age_group_k5 <- function(age_band_public) {
    x <- clean_chr(age_band_public)
    dplyr::case_when(x %in% c("18-44", "0-17", "30-39", "40-49") ~ "Under 50", x %in% c("45-64", "50-59", "60-69", "65-79", "70-79") ~ "50-79", x %in% c("80-89", "90+", "80+", "90") ~ "80+", TRUE ~ "Unknown")
}
normalize_yes_no <- function(x) {
    x <- tolower(clean_chr(x))
    dplyr::case_when(x %in% c("yes", "y", "1", "true", "t", "positive") ~ "Yes", x %in% c("no", "n", "0", "false", "f", "negative") ~ "No", TRUE ~ "Unknown")
}
safe_factor <- function(x) {
    factor(clean_chr(x))
}
sample_categorical <- function(probs, n = 1) {
    probs <- probs[is.finite(probs) & !is.na(probs)]
    if (length(probs) == 0 || sum(probs) <= 0) {
        stop("No valid probabilities supplied.")
    }
    probs <- probs/sum(probs)
    sample(names(probs), size = n, replace = TRUE, prob = probs)
}
fit_conditional_sampler <- function(df, target, predictors = character(0), alpha = 0.5) {
    dat <- df %>% dplyr::mutate(dplyr::across(dplyr::all_of(c(target, predictors)), clean_chr))
    target_levels <- sort(unique(dat[[target]]))
    global_counts <- table(dat[[target]])
    global_probs <- (global_counts + alpha)/sum(global_counts + alpha)
    if (length(predictors) == 0) {
        return(function(newdata) {
            sample_categorical(global_probs, nrow(newdata))
        })
    }
    group_counts <- dat %>% dplyr::count(dplyr::across(dplyr::all_of(c(predictors, target))), name = "n")
    keys <- unique(group_counts[predictors])
    gid <- vctrs::vec_match(group_counts[predictors], keys)
    groups <- split(seq_len(nrow(group_counts)), factor(gid, levels = seq_len(nrow(keys))))
    probs <- lapply(groups, function(ix) {
        counts <- setNames(rep(0, length(target_levels)), target_levels)
        counts[as.character(group_counts[[target]][ix])] <- group_counts$n[ix]
        (counts + alpha)/sum(counts + alpha)
    })
    probs[[length(probs) + 1L]] <- global_probs
    probs <- lapply(probs, function(p) {
        p <- p[is.finite(p) & !is.na(p)]
        stopifnot(length(p) > 0, sum(p) > 0)
        p/sum(p)
    })
    labels <- lapply(probs, names)
    return(function(newdata) {
        newdata <- newdata %>% dplyr::mutate(dplyr::across(dplyr::all_of(predictors), clean_chr))
        g <- vctrs::vec_match(newdata[predictors], keys)
        g[is.na(g)] <- length(probs)
        out <- character(length(g))
        for (i in seq_along(g)) {
            k <- g[i]
            out[i] <- sample(labels[[k]], size = 1, replace = TRUE, prob = probs[[k]])
        }
        out
    })
}
safe_binary_glm <- function(formula, data) {
    out <- tryCatch(glm(formula, data = data, family = binomial()), error = function(e) NULL)
    out
}
predict_binary_prob <- function(model, newdata, fallback_prob) {
    if (is.null(model)) {
        return(rep(fallback_prob, nrow(newdata)))
    }
    p <- suppressWarnings(tryCatch(predict(model, newdata = newdata, type = "response"), error = function(e) rep(fallback_prob, nrow(newdata))))
    p <- pmin(pmax(as.numeric(p), 0.001), 0.999)
    p
}
safe_nb_model <- function(formula, data) {
    out <- tryCatch(MASS::glm.nb(formula, data = data), error = function(e) NULL, warning = function(w) {
        suppressWarnings(tryCatch(MASS::glm.nb(formula, data = data), error = function(e) NULL))
    })
    out
}
predict_count_mu <- function(model, newdata, fallback_mu) {
    if (is.null(model)) {
        return(rep(fallback_mu, nrow(newdata)))
    }
    mu <- suppressWarnings(tryCatch(predict(model, newdata = newdata, type = "response"), error = function(e) rep(fallback_mu, nrow(newdata))))
    mu <- pmax(as.numeric(mu), 0.01)
    mu
}
simulate_nb_from_model <- function(model, newdata, fallback_values) {
    fallback_values <- as.numeric(fallback_values)
    fallback_mu <- mean(fallback_values, na.rm = TRUE)
    if (!is.finite(fallback_mu)) 
        fallback_mu <- 1
    mu <- predict_count_mu(model, newdata, fallback_mu)
    if (!is.null(model) && !is.null(model$theta) && is.finite(model$theta)) {
        out <- rnbinom(length(mu), mu = mu, size = model$theta)
    }
    else {
        m <- mean(fallback_values, na.rm = TRUE)
        v <- var(fallback_values, na.rm = TRUE)
        if (is.finite(v) && v > m && m > 0) {
            size <- m^2/(v - m)
            out <- rnbinom(length(mu), mu = mu, size = size)
        }
        else {
            out <- rpois(length(mu), lambda = mu)
        }
    }
    pmax(as.integer(round(out)), 0L)
}
winsorize <- function(x, probs = c(0.005, 0.995)) {
    x_num <- suppressWarnings(as.numeric(x))
    q <- quantile(x_num, probs = probs, na.rm = TRUE, names = FALSE)
    pmin(pmax(x_num, q[1]), q[2])
}
safe_auc <- function(y, p) {
    y <- normalize_yes_no(y)
    if (length(unique(y[y != "Unknown"])) < 2) 
        return(NA_real_)
    y_bin <- ifelse(y == "Yes", 1, 0)
    as.numeric(tryCatch(pROC::auc(y_bin, p), error = function(e) NA_real_))
}
js_divergence_numeric <- function(x, y, bins = 30) {
    x <- suppressWarnings(as.numeric(x))
    y <- suppressWarnings(as.numeric(y))
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    if (length(x) < 5 || length(y) < 5) 
        return(NA_real_)
    rng <- range(c(x, y), na.rm = TRUE)
    if (!all(is.finite(rng)) || rng[1] == rng[2]) 
        return(0)
    brks <- seq(rng[1], rng[2], length.out = bins + 1)
    hx <- hist(x, breaks = brks, plot = FALSE)$counts
    hy <- hist(y, breaks = brks, plot = FALSE)$counts
    px <- hx/sum(hx)
    py <- hy/sum(hy)
    m <- 0.5 * (px + py)
    kld <- function(p, q) {
        idx <- p > 0 & q > 0
        sum(p[idx] * log2(p[idx]/q[idx]))
    }
    0.5 * kld(px, m) + 0.5 * kld(py, m)
}
mixed_distance_to_source <- function(syn_df, src_df, vars, max_syn_eval = 1000) {
    set.seed(SEED + 99)
    syn_eval <- syn_df
    if (nrow(syn_eval) > max_syn_eval) {
        syn_eval <- syn_eval[sample(seq_len(nrow(syn_eval)), max_syn_eval), , drop = FALSE]
    }
    src_eval <- src_df
    numeric_vars <- vars[vapply(src_eval[vars], is.numeric, logical(1))]
    cat_vars <- setdiff(vars, numeric_vars)
    src_scaled <- src_eval
    syn_scaled <- syn_eval
    for (v in numeric_vars) {
        s <- sd(src_eval[[v]], na.rm = TRUE)
        if (!is.finite(s) || s == 0) 
            s <- 1
        src_scaled[[v]] <- src_eval[[v]]/s
        syn_scaled[[v]] <- syn_eval[[v]]/s
    }
    nn <- numeric(nrow(syn_scaled))
    for (i in seq_len(nrow(syn_scaled))) {
        d <- rep(0, nrow(src_scaled))
        for (v in numeric_vars) {
            d <- d + abs(src_scaled[[v]] - syn_scaled[[v]][i])
        }
        for (v in cat_vars) {
            d <- d + as.numeric(clean_chr(src_scaled[[v]]) != clean_chr(syn_scaled[[v]][i]))
        }
        nn[i] <- min(d, na.rm = TRUE)
    }
    nn
}
patient_df <- readr::read_csv(INPUT_PATIENT_FILE, show_col_types = FALSE) %>% dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>% dplyr::mutate(gender_public = clean_chr(gender_public), age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public), race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse), insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown", 
    copd_public = normalize_yes_no(copd_public), deceased_public = normalize_yes_no(deceased_public), n_encounters = pmax(as.integer(round(suppressWarnings(as.numeric(n_encounters)))), 0L), n_labs = pmax(as.integer(round(suppressWarnings(as.numeric(n_labs)))), 0L), n_rows_patient = pmax(as.integer(round(suppressWarnings(as.numeric(n_rows_patient)))), 0L))
if (tolower(SYNTHETIC_N_PATIENTS_SETTING) %in% c("auto", "10x", "tenx")) {
    SYNTHETIC_N_PATIENTS <- 10L * nrow(patient_df)
} else {
    SYNTHETIC_N_PATIENTS <- as.integer(SYNTHETIC_N_PATIENTS_SETTING)
}
if (!is.finite(SYNTHETIC_N_PATIENTS) || SYNTHETIC_N_PATIENTS <= 0) {
    stop("SYNTHETIC_N_PATIENTS must be a positive integer or 'auto'.")
}
event_df <- readr::read_csv(INPUT_EVENT_FILE, show_col_types = FALSE) %>% dplyr::select(-dplyr::matches("^\\.\\.\\.[0-9]+$")) %>% dplyr::mutate(gender_public = clean_chr(gender_public), age_group_k5 = if ("age_group_k5" %in% names(.)) clean_chr(age_group_k5) else make_age_group_k5(age_band_public), race_group_k5 = if ("race_group_k5" %in% names(.)) clean_chr(race_group_k5) else clean_chr(race_public_coarse), insurance_group = if ("insurance_public_coarse" %in% names(.)) clean_chr(insurance_public_coarse) else "Unknown", 
    copd_public = normalize_yes_no(copd_public), deceased_public = normalize_yes_no(deceased_public), itemid = clean_chr(itemid), fluid = clean_chr(fluid), category = clean_chr(category), priority = clean_chr(priority), flag = clean_chr(flag), valueuom = clean_chr(valueuom), valuenum = suppressWarnings(as.numeric(valuenum)), ref_range_lower = suppressWarnings(as.numeric(ref_range_lower)), ref_range_upper = suppressWarnings(as.numeric(ref_range_upper)))
message("Source patients: ", nrow(patient_df))
message("Source event rows: ", nrow(event_df))
message("Synthetic patients requested: ", SYNTHETIC_N_PATIENTS)
gender_sampler <- fit_conditional_sampler(patient_df, "gender_public", predictors = character(0), alpha = LAPLACE_ALPHA)
age_sampler <- fit_conditional_sampler(patient_df, "age_group_k5", predictors = "gender_public", alpha = LAPLACE_ALPHA)
race_sampler <- fit_conditional_sampler(patient_df, "race_group_k5", predictors = c("gender_public", "age_group_k5"), alpha = LAPLACE_ALPHA)
insurance_sampler <- fit_conditional_sampler(patient_df, "insurance_group", predictors = c("gender_public", "age_group_k5", "race_group_k5"), alpha = LAPLACE_ALPHA)
patient_model_df <- patient_df %>% dplyr::mutate(copd_binary = ifelse(copd_public == "Yes", 1, 0), death_binary = ifelse(deceased_public == "Yes", 1, 0), gender_public = factor(gender_public), age_group_k5 = factor(age_group_k5), race_group_k5 = factor(race_group_k5), insurance_group = factor(insurance_group))
copd_model <- safe_binary_glm(copd_binary ~ gender_public + age_group_k5 + race_group_k5 + insurance_group, patient_model_df)
death_model <- safe_binary_glm(death_binary ~ copd_binary + gender_public + age_group_k5 + race_group_k5 + n_encounters, patient_model_df)
enc_model <- safe_nb_model(n_encounters ~ copd_binary + gender_public + age_group_k5 + race_group_k5 + insurance_group, patient_model_df)
lab_model <- safe_nb_model(n_labs ~ copd_binary + death_binary + log1p(n_encounters) + gender_public + age_group_k5 + race_group_k5 + insurance_group, patient_model_df)
syn_pat <- tibble::tibble(synthetic_patient_id = sprintf("SYNPT_%07d", seq_len(SYNTHETIC_N_PATIENTS)))
syn_pat$gender_public <- gender_sampler(syn_pat)
syn_pat$age_group_k5 <- age_sampler(syn_pat)
syn_pat$race_group_k5 <- race_sampler(syn_pat)
syn_pat$insurance_group <- insurance_sampler(syn_pat)
pred_pat <- syn_pat %>% dplyr::mutate(gender_public = factor(gender_public, levels = levels(patient_model_df$gender_public)), age_group_k5 = factor(age_group_k5, levels = levels(patient_model_df$age_group_k5)), race_group_k5 = factor(race_group_k5, levels = levels(patient_model_df$race_group_k5)), insurance_group = factor(insurance_group, levels = levels(patient_model_df$insurance_group)))
fallback_copd <- mean(patient_model_df$copd_binary, na.rm = TRUE)
p_copd <- predict_binary_prob(copd_model, pred_pat, fallback_copd)
syn_pat$copd_public <- ifelse(rbinom(SYNTHETIC_N_PATIENTS, 1, p_copd) == 1, "Yes", "No")
syn_pat$copd_prob_armA <- p_copd
pred_pat$copd_binary <- ifelse(syn_pat$copd_public == "Yes", 1, 0)
syn_pat$n_encounters <- simulate_nb_from_model(enc_model, pred_pat, patient_model_df$n_encounters)
pred_pat$n_encounters <- syn_pat$n_encounters
fallback_death <- mean(patient_model_df$death_binary, na.rm = TRUE)
p_death <- predict_binary_prob(death_model, pred_pat, fallback_death)
syn_pat$deceased_public <- ifelse(rbinom(SYNTHETIC_N_PATIENTS, 1, p_death) == 1, "Yes", "No")
syn_pat$death_prob_armA <- p_death
pred_pat$death_binary <- ifelse(syn_pat$deceased_public == "Yes", 1, 0)
syn_pat$n_labs <- simulate_nb_from_model(lab_model, pred_pat, patient_model_df$n_labs)
syn_pat$n_rows_patient <- syn_pat$n_labs
syn_pat <- syn_pat %>% dplyr::mutate(n_encounters_band_synthetic = dplyr::case_when(n_encounters <= 1 ~ "0-1", n_encounters <= 10 ~ "2-10", n_encounters <= 50 ~ "11-50", TRUE ~ "51+"), n_labs_band_synthetic = dplyr::case_when(n_labs <= 10 ~ "0-10", n_labs <= 100 ~ "11-100", n_labs <= 500 ~ "101-500", TRUE ~ "501+"))
readr::write_csv(syn_pat, file.path(OUTPUT_DIR, "synthetic_A_parametric_patients.csv"))
if (GENERATE_EVENT_LEVEL) {
    total_events <- sum(syn_pat$n_labs, na.rm = TRUE)
    if (is.finite(MAX_SYNTHETIC_EVENT_ROWS)) {
        total_events_to_generate <- min(total_events, MAX_SYNTHETIC_EVENT_ROWS)
        scale_factor <- total_events_to_generate/total_events
        syn_pat <- syn_pat %>% dplyr::mutate(n_labs_for_events = rbinom(dplyr::n(), size = n_labs, prob = scale_factor))
    }
    else {
        syn_pat <- syn_pat %>% dplyr::mutate(n_labs_for_events = n_labs)
        total_events_to_generate <- total_events
    }
    message("Synthetic event rows to generate: ", total_events_to_generate)
    event_category_sampler <- fit_conditional_sampler(event_df, "category", predictors = c("copd_public", "age_group_k5"), alpha = LAPLACE_ALPHA)
    event_fluid_sampler <- fit_conditional_sampler(event_df, "fluid", predictors = c("category"), alpha = LAPLACE_ALPHA)
    event_item_sampler <- fit_conditional_sampler(event_df, "itemid", predictors = c("category", "fluid"), alpha = LAPLACE_ALPHA)
    event_priority_sampler <- fit_conditional_sampler(event_df, "priority", predictors = c("itemid", "copd_public"), alpha = LAPLACE_ALPHA)
    event_flag_sampler <- fit_conditional_sampler(event_df, "flag", predictors = c("itemid", "copd_public"), alpha = LAPLACE_ALPHA)
    event_uom_sampler <- fit_conditional_sampler(event_df, "valueuom", predictors = c("itemid"), alpha = LAPLACE_ALPHA)
    global_cont <- event_df %>% dplyr::summarise(valuenum_mean = mean(valuenum, na.rm = TRUE), valuenum_sd = sd(valuenum, na.rm = TRUE), lower_mean = mean(ref_range_lower, na.rm = TRUE), lower_sd = sd(ref_range_lower, na.rm = TRUE), upper_mean = mean(ref_range_upper, na.rm = TRUE), upper_sd = sd(ref_range_upper, na.rm = TRUE))
    item_cont <- event_df %>% dplyr::group_by(itemid) %>% dplyr::summarise(valuenum_mean = mean(valuenum, na.rm = TRUE), valuenum_sd = sd(valuenum, na.rm = TRUE), lower_mean = mean(ref_range_lower, na.rm = TRUE), lower_sd = sd(ref_range_lower, na.rm = TRUE), upper_mean = mean(ref_range_upper, na.rm = TRUE), upper_sd = sd(ref_range_upper, na.rm = TRUE), n_item = dplyr::n(), .groups = "drop") %>% dplyr::mutate(valuenum_sd = ifelse(!is.finite(valuenum_sd) | valuenum_sd == 0, global_cont$valuenum_sd, 
        valuenum_sd), lower_sd = ifelse(!is.finite(lower_sd) | lower_sd == 0, global_cont$lower_sd, lower_sd), upper_sd = ifelse(!is.finite(upper_sd) | upper_sd == 0, global_cont$upper_sd, upper_sd), valuenum_mean = ifelse(!is.finite(valuenum_mean), global_cont$valuenum_mean, valuenum_mean), lower_mean = ifelse(!is.finite(lower_mean), global_cont$lower_mean, lower_mean), upper_mean = ifelse(!is.finite(upper_mean), global_cont$upper_mean, upper_mean))
    event_skeleton <- syn_pat %>% dplyr::select(synthetic_patient_id, gender_public, age_group_k5, race_group_k5, insurance_group, copd_public, deceased_public, n_encounters, n_labs_for_events) %>% tidyr::uncount(weights = n_labs_for_events, .id = "synthetic_lab_index") %>% dplyr::mutate(synthetic_labevent_id = sprintf("SYNEVT_%010d", dplyr::row_number()))
    event_skeleton$category <- event_category_sampler(event_skeleton)
    event_skeleton$fluid <- event_fluid_sampler(event_skeleton)
    event_skeleton$itemid <- event_item_sampler(event_skeleton)
    event_skeleton$priority <- event_priority_sampler(event_skeleton)
    event_skeleton$flag <- event_flag_sampler(event_skeleton)
    event_skeleton$valueuom <- event_uom_sampler(event_skeleton)
    syn_events <- event_skeleton %>% dplyr::left_join(item_cont, by = "itemid") %>% dplyr::mutate(valuenum = rnorm(dplyr::n(), mean = valuenum_mean, sd = pmax(valuenum_sd, 1e-06)), ref_range_lower = rnorm(dplyr::n(), mean = lower_mean, sd = pmax(lower_sd, 1e-06)), ref_range_upper = rnorm(dplyr::n(), mean = upper_mean, sd = pmax(upper_sd, 1e-06)))
    syn_events$valuenum <- pmin(pmax(syn_events$valuenum, min(event_df$valuenum, na.rm = TRUE)), max(event_df$valuenum, na.rm = TRUE))
    syn_events$ref_range_lower <- pmin(pmax(syn_events$ref_range_lower, min(event_df$ref_range_lower, na.rm = TRUE)), max(event_df$ref_range_lower, na.rm = TRUE))
    syn_events$ref_range_upper <- pmin(pmax(syn_events$ref_range_upper, min(event_df$ref_range_upper, na.rm = TRUE)), max(event_df$ref_range_upper, na.rm = TRUE))
    syn_events <- syn_events %>% dplyr::select(synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index, gender_public, age_group_k5, race_group_k5, insurance_group, copd_public, deceased_public, n_encounters, itemid, category, fluid, priority, flag, valueuom, valuenum, ref_range_lower, ref_range_upper)
    readr::write_csv(syn_events, file.path(OUTPUT_DIR, "synthetic_A_parametric_labevents.csv"))
} else {
    syn_events <- tibble::tibble()
}
