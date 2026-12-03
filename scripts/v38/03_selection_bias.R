#!/usr/bin/env Rscript
# V38 script 03: selection from the definitive two-assessment classification step.
#  A. Exclusion reasons in the 62,928-person exposure frame (disposition audit frame).
#  B. Classifiable (analytic) vs non-classifiable participants within the landmark-eligible,
#     CVD-free frame with follow-up (enriched frame, n = 37,309): characteristics, SMDs,
#     component missingness at T-4 and T0, crude outcome.
#  C. Inverse-probability-of-classification weighting (demographic/lifestyle model) and
#     weighted Cox Models A/B over the 30 imputations.
# Writes aggregate CSVs only.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v38_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages(library(splines))
session_stamp("03_selection_bias")
log_message("===== V38 script 03 start =====")

disp <- read_csv(disposition_path, show_col_types = FALSE, guess_max = 70000)
enr <- read_csv(enriched_path, show_col_types = FALSE, guess_max = 50000)
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
sw <- read_csv(file.path(v35_data, "V35_post_landmark_selection_weights.csv"), show_col_types = FALSE) %>%
  transmute(cohort = as.character(cohort), id = as.character(id), post_landmark_weight = selection_weight)
imputations <- readRDS(mice_path)

# ---------------- A. exclusion reasons ----------------
x <- disp %>% mutate(
  excluded = !definitive_two_assessments,
  reason = case_when(
    !excluded ~ "Classified at both assessments",
    is.na(age) & is.na(sex) ~ "No usable interview data at one assessment (age and sex unavailable)",
    (cm_ambiguous_tminus4 | cm_ambiguous_t0) & (vulnerability_ambiguous_tminus4 | vulnerability_ambiguous_t0) ~ "Both domains not classifiable",
    (vulnerability_ambiguous_tminus4 | vulnerability_ambiguous_t0) ~ "Vulnerability domain not classifiable only",
    (cm_ambiguous_tminus4 | cm_ambiguous_t0) ~ "Cardiometabolic domain not classifiable only",
    TRUE ~ "Other"),
  timing = case_when(
    !excluded ~ NA_character_,
    is.na(joint_tminus4) & is.na(joint_t0) ~ "Both assessments",
    is.na(joint_tminus4) ~ "T-4 only", is.na(joint_t0) ~ "T0 only", TRUE ~ "Unclear"))
reasons <- x %>% count(cohort, reason) %>% group_by(cohort) %>%
  mutate(pct_of_frame = 100 * n / sum(n), pct_of_excluded = ifelse(reason == "Classified at both assessments", NA, 100 * n / sum(n[reason != "Classified at both assessments"]))) %>% ungroup()
timing <- x %>% filter(excluded) %>% count(cohort, timing) %>% group_by(cohort) %>% mutate(pct_of_excluded = 100 * n / sum(n)) %>% ungroup()
dom_time <- x %>% filter(excluded) %>% group_by(cohort) %>% summarise(
  excluded_n = n(),
  n_cm_ambiguous_tminus4 = sum(cm_ambiguous_tminus4, na.rm = TRUE), n_cm_ambiguous_t0 = sum(cm_ambiguous_t0, na.rm = TRUE),
  n_vuln_ambiguous_tminus4 = sum(vulnerability_ambiguous_tminus4, na.rm = TRUE), n_vuln_ambiguous_t0 = sum(vulnerability_ambiguous_t0, na.rm = TRUE),
  age_sex_missing = sum(is.na(age) & is.na(sex)), .groups = "drop")
write_aggregate_csv(reasons, file.path(results_dir, "V38_03_exclusion_reasons_exposure_frame.csv"))
write_aggregate_csv(timing, file.path(results_dir, "V38_03_exclusion_timing_exposure_frame.csv"))
write_aggregate_csv(dom_time, file.path(results_dir, "V38_03_exclusion_domain_flags_exposure_frame.csv"))

# ---------------- B. classifiable vs non-classifiable (enriched frame) ----------------
enr <- enr %>% mutate(cohort = as.character(cohort), id = as.character(id),
                      classifiable = !is.na(joint_t0) & !is.na(joint_tminus4))
comp <- c(high_bp_domain = "Hypertension", adiposity = "Adiposity", diabetes = "Diabetes", dyslipidemia = "Dyslipidaemia",
          functional_limitation = "ADL/IADL limitation", depressive_symptoms = "Depressive symptoms",
          cognitive_impairment = "Low word recall", mobility_limitation = "Mobility limitation")
domain_of <- c(rep("Cardiometabolic", 4), rep("Vulnerability", 4)); names(domain_of) <- names(comp)
miss_rows <- list()
for (v in names(comp)) for (tp in c("tminus4", "t0")) {
  col <- paste0(v, "_", tp)
  if (!col %in% names(enr)) next
  miss_rows[[paste(v, tp)]] <- enr %>% group_by(cohort, classifiable) %>%
    summarise(n = n(), missing_n = sum(is.na(.data[[col]])), observed_positive_pct = 100 * mean(.data[[col]][!is.na(.data[[col]])] == 1), .groups = "drop") %>%
    mutate(component = comp[[v]], domain = domain_of[[v]], assessment = ifelse(tp == "t0", "T0", "T-4"), missing_pct = 100 * missing_n / n)
}
missing_tab <- bind_rows(miss_rows) %>% mutate(group = ifelse(classifiable, "Classifiable (analytic)", "Not classifiable")) %>%
  select(cohort, group, domain, component, assessment, n, missing_n, missing_pct, observed_positive_pct)
write_aggregate_csv(missing_tab, file.path(results_dir, "V38_03_component_missingness.csv"))
domain_missing <- missing_tab %>% group_by(cohort, group, domain, assessment) %>%
  summarise(mean_missing_pct_per_component = mean(missing_pct), .groups = "drop")
write_aggregate_csv(domain_missing, file.path(results_dir, "V38_03_domain_missingness_summary.csv"))
amb_pattern <- enr %>% filter(!classifiable) %>% group_by(cohort) %>% summarise(
  not_classifiable_n = n(),
  n_cm_ambiguous_tminus4 = sum(cm_ambiguous_tminus4), n_cm_ambiguous_t0 = sum(cm_ambiguous_t0),
  n_vuln_ambiguous_tminus4 = sum(vulnerability_ambiguous_tminus4), n_vuln_ambiguous_t0 = sum(vulnerability_ambiguous_t0),
  n_vuln_only = sum(!(cm_ambiguous_tminus4 | cm_ambiguous_t0)), n_cm_only = sum(!(vulnerability_ambiguous_tminus4 | vulnerability_ambiguous_t0)),
  n_both_domains = sum((cm_ambiguous_tminus4 | cm_ambiguous_t0) & (vulnerability_ambiguous_tminus4 | vulnerability_ambiguous_t0)), .groups = "drop")
write_aggregate_csv(amb_pattern, file.path(results_dir, "V38_03_nonclassifiable_domain_pattern.csv"))

lvl <- function(x) { z <- as.character(x); z[is.na(z) | z %in% c("", "Unknown", "Missing", "NA")] <- "Missing"; z }
enr <- enr %>% mutate(sex_c = lvl(sex), marital_c = lvl(marital_status), education_c = lvl(education),
                      smoking_c = lvl(smoking), drinking_c = lvl(drinking), pa_c = lvl(physical_activity),
                      age_tminus4 = age - 4)
smd_cont <- function(a, b, wa = NULL) {
  if (is.null(wa)) wa <- rep(1, length(a))
  ma <- weighted.mean(a, wa, na.rm = TRUE); mb <- mean(b, na.rm = TRUE)
  va <- sum(wa * (a - ma)^2, na.rm = TRUE) / sum(wa[!is.na(a)]); vb <- var(b, na.rm = TRUE)
  (ma - mb) / sqrt((va + vb) / 2)
}
smd_bin <- function(pa, pb) (pa - pb) / sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)
char_rows <- list()
for (cc in cohorts) {
  e <- enr %>% filter(cohort == cc); a <- e %>% filter(classifiable); b <- e %>% filter(!classifiable)
  char_rows[[paste(cc, "age")]] <- tibble(cohort = cc, variable = "Age at T0, mean (SD)", level = "",
    classifiable = sprintf("%.1f (%.1f)", mean(a$age), sd(a$age)), not_classifiable = sprintf("%.1f (%.1f)", mean(b$age), sd(b$age)),
    classifiable_n = nrow(a), not_classifiable_n = nrow(b), smd = smd_cont(a$age, b$age))
  for (v in c("sex_c", "marital_c", "education_c", "smoking_c", "drinking_c", "pa_c")) {
    for (l in sort(unique(e[[v]]))) {
      pa <- mean(a[[v]] == l); pb <- mean(b[[v]] == l)
      char_rows[[paste(cc, v, l)]] <- tibble(cohort = cc, variable = v, level = l,
        classifiable = sprintf("%.1f%%", 100 * pa), not_classifiable = sprintf("%.1f%%", 100 * pb),
        classifiable_n = nrow(a), not_classifiable_n = nrow(b), smd = smd_bin(pa, pb))
    }
  }
  # observed component prevalence at T0 (among observed)
  for (v in names(comp)) {
    col <- paste0(v, "_t0"); pa <- mean(a[[col]] == 1, na.rm = TRUE); pb <- mean(b[[col]] == 1, na.rm = TRUE)
    char_rows[[paste(cc, col)]] <- tibble(cohort = cc, variable = paste0(comp[[v]], " at T0 (among observed)"), level = "",
      classifiable = sprintf("%.1f%%", 100 * pa), not_classifiable = sprintf("%.1f%%", 100 * pb),
      classifiable_n = nrow(a), not_classifiable_n = nrow(b), smd = smd_bin(pa, pb))
  }
  ia <- sum(a$incident_cvd) / sum(a$followup_years) * 1000; ib <- sum(b$incident_cvd) / sum(b$followup_years) * 1000
  char_rows[[paste(cc, "cvd")]] <- tibble(cohort = cc, variable = "Incident self-reported CVD", level = "events; crude rate per 1000 person-years",
    classifiable = sprintf("%d; %.1f", sum(a$incident_cvd), ia), not_classifiable = sprintf("%d; %.1f", sum(b$incident_cvd), ib),
    classifiable_n = nrow(a), not_classifiable_n = nrow(b), smd = smd_bin(mean(a$incident_cvd), mean(b$incident_cvd)))
}
chars <- bind_rows(char_rows)
write_aggregate_csv(chars, file.path(results_dir, "V38_03_classifiable_vs_not_characteristics.csv"))

# ---------------- C. inverse probability of classification weights ----------------
wt_rows <- list(); bal_rows <- list(); ipcw <- list()
for (cc in cohorts) {
  e <- enr %>% filter(cohort == cc)
  f <- classifiable ~ ns(age_tminus4, df = 4) + sex_c + marital_c + education_c + smoking_c + drinking_c + pa_c
  # drop single-level factors
  keep <- c("sex_c", "marital_c", "education_c", "smoking_c", "drinking_c", "pa_c")[sapply(c("sex_c", "marital_c", "education_c", "smoking_c", "drinking_c", "pa_c"), function(v) length(unique(e[[v]])) > 1)]
  f <- as.formula(paste("classifiable ~ ns(age_tminus4, df = 4) +", paste(keep, collapse = " + ")))
  g <- glm(f, data = e, family = binomial())
  ps <- predict(g, type = "response")
  marg <- mean(e$classifiable)
  w <- marg / ps
  lo <- quantile(w[e$classifiable], 0.01); hi <- quantile(w[e$classifiable], 0.99)
  wt <- pmin(pmax(w, lo), hi)
  auc <- { r <- rank(ps); n1 <- sum(e$classifiable); n0 <- sum(!e$classifiable); (sum(r[e$classifiable]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
  wt_rows[[cc]] <- tibble(cohort = cc, frame_n = nrow(e), classifiable_n = sum(e$classifiable), marginal_p = marg,
    model_c_statistic = auc, weight_mean = mean(wt[e$classifiable]), weight_sd = sd(wt[e$classifiable]),
    weight_min = min(wt[e$classifiable]), weight_max = max(wt[e$classifiable]), trunc_p01 = lo, trunc_p99 = hi,
    model_terms = paste(c("ns(age_tminus4,4)", keep), collapse = "; "))
  ipcw[[cc]] <- tibble(cohort = cc, id = e$id[e$classifiable], classification_weight = wt[e$classifiable])
  # balance: weighted classifiable vs whole frame
  a <- e[e$classifiable, ]; wa <- wt[e$classifiable]
  bal_rows[[paste(cc, "age")]] <- tibble(cohort = cc, variable = "age_tminus4", level = "",
    smd_unweighted = smd_cont(a$age_tminus4, e$age_tminus4), smd_weighted = smd_cont(a$age_tminus4, e$age_tminus4, wa))
  for (v in keep) for (l in sort(unique(e[[v]]))) {
    pa <- mean(a[[v]] == l); pw <- weighted.mean(a[[v]] == l, wa); pe <- mean(e[[v]] == l)
    bal_rows[[paste(cc, v, l)]] <- tibble(cohort = cc, variable = v, level = l, smd_unweighted = smd_bin(pa, pe), smd_weighted = smd_bin(pw, pe))
  }
}
write_aggregate_csv(bind_rows(wt_rows), file.path(results_dir, "V38_03_classification_weight_summary.csv"))
write_aggregate_csv(bind_rows(bal_rows), file.path(results_dir, "V38_03_classification_weight_balance.csv"))
ipcw <- bind_rows(ipcw)

fa <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
fb <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
coef_rows <- list(); glob_rows <- list(); audit <- list()
for (cc in cohorts) {
  dl <- lapply(seq_len(imputations[[cc]]$m), function(i) {
    prepare_factors(mice::complete(imputations[[cc]], i)) %>% mutate(cohort = as.character(cohort)) %>%
      left_join(ipcw, by = c("cohort", "id")) %>% left_join(sw, by = c("cohort", "id")) %>%
      mutate(w_combined = classification_weight * post_landmark_weight)
  })
  audit[[cc]] <- tibble(cohort = cc, n = nrow(dl[[1]]), missing_classification_weight = sum(is.na(dl[[1]]$classification_weight)),
                        missing_post_landmark_weight = sum(is.na(dl[[1]]$post_landmark_weight)))
  for (wv in c("classification_weight", "w_combined")) {
    lab <- ifelse(wv == "classification_weight", "Classification IPW", "Classification IPW x post-landmark selection weight")
    dd <- lapply(dl, function(z) { z$w_use <- z[[wv]]; z[!is.na(z$w_use), ] })
    fits_a <- lapply(dd, function(z) coxph(fa, data = z, weights = w_use, robust = TRUE, ties = "efron"))
    fits_b <- lapply(dd, function(z) coxph(fb, data = z, weights = w_use, robust = TRUE, ties = "efron"))
    coef_rows[[paste(cc, wv)]] <- bind_rows(pool_coefficients(fits_a, cc, "Model A"), pool_coefficients(fits_b, cc, "Model B")) %>%
      mutate(weighting = lab, n = nrow(dd[[1]]), .before = 1)
    glob_rows[[paste(cc, wv)]] <- d1_result(fits_b, fits_a, "Historical T-4 state conditional on current T0 state (robust variance)") %>%
      mutate(cohort = cc, weighting = lab, .before = 1)
  }
  log_message("weighted models done: ", cc)
}
write_aggregate_csv(bind_rows(audit), file.path(results_dir, "V38_03_weight_merge_audit.csv"))
coefs <- bind_rows(coef_rows); globs <- bind_rows(glob_rows)
write_aggregate_csv(coefs, file.path(results_dir, "V38_03_ipw_all_coefficients.csv"))
write_aggregate_csv(globs, file.path(results_dir, "V38_03_ipw_global_tests.csv"))
key <- coefs %>% filter(grepl("^joint_", term)) %>%
  mutate(assessment = ifelse(grepl("^joint_t0", term), "Current T0", "Historical T-4"), state = sub("^joint_t0|^joint_tminus4", "", term)) %>%
  select(weighting, cohort, n, model, assessment, state, adjusted_hr_95ci, hr, hr_lower, hr_upper, p_value) %>%
  left_join(globs %>% select(cohort, weighting, history_p = p_value), by = c("cohort", "weighting"))
write_aggregate_csv(key, file.path(results_dir, "V38_03_ipw_key_HRs.csv"))
log_message("===== V38 script 03 finished =====")
