#!/usr/bin/env Rscript
# V36 script 01:
#  - Reproduce V35 primary Model A/B HRs (pipeline confirmation)
#  - Averaged and cumulative two-assessment exposure models (measurement-error check)
#  - Refit CHARLS BMI >=28 and first-follow-up event exclusion with full HRs
#  - Copy existing discrete-time cloglog aggregate results (no refit needed)
# Writes aggregate CSVs only. Does not modify the V35 folder.

source("scripts/00_paths_and_helpers.R")
session_stamp("01_reproduce_measurement_error_and_existing_sensitivities")
log_message("===== Script 01 start =====")

need_file(primary_path)
need_file(mice_path)
need_file(alternative_path)

primary <- read_csv(primary_path, show_col_types = FALSE) %>% prepare_factors()
stopifnot(nrow(primary) == 22270L, sum(primary$incident_cvd) == 4125L)

imputations <- readRDS(mice_path)
stopifnot(identical(names(imputations), cohorts))
stopifnot(all(vapply(imputations, function(x) x$m, numeric(1)) == 30))
stopifnot(all(vapply(imputations, function(x) x$iteration, numeric(1)) == 20))

completed <- lapply(imputations, function(imp) {
  lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))
})

# ---------------------------------------------------------------------------
# 1. Reproduce primary Cox models
# ---------------------------------------------------------------------------
log_message("Fitting primary Models A/B/C for pipeline confirmation")
formula_a <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
formula_b <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
formula_c <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 * joint_tminus4 + ", covariate_rhs))

coef_rows <- list()
global_rows <- list()
fit_stat_rows <- list()
audit_rows <- list()
fits_a_all <- list()
fits_b_all <- list()

for (cc in cohorts) {
  log_message("  primary fits: ", cc, " n=", nrow(completed[[cc]][[1]]),
              " events=", sum(completed[[cc]][[1]]$incident_cvd))
  fits_a <- lapply(completed[[cc]], function(z) fit_cox(formula_a, z))
  fits_b <- lapply(completed[[cc]], function(z) fit_cox(formula_b, z))
  fits_c <- lapply(completed[[cc]], function(z) fit_cox(formula_c, z))
  fits_a_all[[cc]] <- fits_a
  fits_b_all[[cc]] <- fits_b
  coef_rows[[cc]] <- bind_rows(
    pool_coefficients(fits_a, cc, "Model A: current T0 state"),
    pool_coefficients(fits_b, cc, "Model B: current plus historical state"),
    pool_coefficients(fits_c, cc, "Model C: current-by-history interaction")
  )
  global_rows[[cc]] <- bind_rows(
    d1_result(fits_b, fits_a, "Historical T−4 state conditional on current T0 state"),
    d1_result(fits_c, fits_b, "Current T0-by-historical T−4 interaction")
  ) %>% mutate(cohort = cc, .before = 1)
  fit_stat_rows[[cc]] <- bind_rows(
    mean_fit_stats(fits_a, "Model A: current T0 state"),
    mean_fit_stats(fits_b, "Model B: current plus historical state"),
    mean_fit_stats(fits_c, "Model C: current-by-history interaction")
  ) %>% mutate(cohort = cc, analysis = "Primary Cox", .before = 1)
  audit_rows[[cc]] <- tibble(
    cohort = cc,
    n = nrow(completed[[cc]][[1]]),
    events = sum(completed[[cc]][[1]]$incident_cvd),
    n_imputations = length(completed[[cc]]),
    model_a_converged = all(vapply(fits_a, function(x) is.null(x$fail), logical(1))),
    model_b_converged = all(vapply(fits_b, function(x) is.null(x$fail), logical(1))),
    model_c_converged = all(vapply(fits_c, function(x) is.null(x$fail), logical(1)))
  )
}

primary_coefs <- bind_rows(coef_rows)
primary_global <- bind_rows(global_rows)
primary_fitstats <- bind_rows(fit_stat_rows)

publication <- primary_coefs %>%
  filter(
    model %in% c("Model A: current T0 state", "Model B: current plus historical state"),
    grepl("^joint_t0|^joint_tminus4", term)
  ) %>%
  mutate(
    assessment = if_else(grepl("^joint_t0", term), "Current T0 state", "Historical T−4 state conditional on T0"),
    state = sub("^joint_t0|^joint_tminus4", "", term)
  )

reproduced_dual <- publication %>%
  filter(model == "Model B: current plus historical state", assessment == "Current T0 state", state == "Dual high") %>%
  transmute(
    cohort, reproduced_hr_95ci = adjusted_hr_95ci, hr, hr_lower, hr_upper, p_value,
    v35_target = unname(v35_target_dual_high[as.character(cohort)]),
    matches_published_2dp = adjusted_hr_95ci == unname(v35_target_dual_high[as.character(cohort)])
  )

write_aggregate_csv(publication, file.path(results_dir, "V36_01_primary_model_B_coefficients.csv"))
write_aggregate_csv(primary_coefs, file.path(results_dir, "V36_01_primary_all_coefficients.csv"))
write_aggregate_csv(primary_global, file.path(results_dir, "V36_01_primary_global_tests.csv"))
write_aggregate_csv(primary_fitstats, file.path(results_dir, "V36_01_primary_fit_statistics.csv"))
write_aggregate_csv(reproduced_dual, file.path(results_dir, "V36_01_primary_reproduction_check.csv"))
write_aggregate_csv(bind_rows(audit_rows), file.path(results_dir, "V36_01_primary_audit.csv"))
log_message("Reproduction check:\n", paste(capture.output(print(reproduced_dual)), collapse = "\n"))

# ---------------------------------------------------------------------------
# 2. Measurement-error check: average / cumulative component counts
# ---------------------------------------------------------------------------
# Component counts are on the MICE objects (not imputed). Joint states can be
# classifiable even when a component is missing (bounds rule). Average/cumulative
# models are therefore fitted in the full primary sample (using recorded counts,
# which treat missing components as 0 in the original count construction) and
# again in the complete-component subsample.

add_count_exposures <- function(z) {
  z %>%
    mutate(
      cm_t0 = as.numeric(cardiometabolic_components_t0),
      vuln_t0 = as.numeric(ageing_components_t0),
      cm_tm4 = as.numeric(cardiometabolic_components_tminus4),
      vuln_tm4 = as.numeric(ageing_components_tminus4),
      cm_mean = (cm_t0 + cm_tm4) / 2,
      vuln_mean = (vuln_t0 + vuln_tm4) / 2,
      cm_sum = cm_t0 + cm_tm4,
      vuln_sum = vuln_t0 + vuln_tm4,
      total_mean = cm_mean + vuln_mean,
      total_sum = cm_sum + vuln_sum
    )
}

form_t0_counts <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ cm_t0 + vuln_t0 + ", covariate_rhs))
form_avg <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ cm_mean + vuln_mean + ", covariate_rhs))
form_sum <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ cm_sum + vuln_sum + ", covariate_rhs))
form_both_counts <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ cm_t0 + vuln_t0 + cm_tm4 + vuln_tm4 + ", covariate_rhs))
form_total_mean <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ total_mean + ", covariate_rhs))

count_coef_rows <- list()
count_fit_rows <- list()
count_d1_rows <- list()

for (sample_label in c("Primary sample", "Complete-component subsample")) {
  for (cc in cohorts) {
    log_message("  count models: ", cc, " / ", sample_label)
    dat_list <- lapply(completed[[cc]], function(z) {
      z <- add_count_exposures(z)
      if (identical(sample_label, "Complete-component subsample")) {
        z <- z %>% filter(component_complete_4of4 %in% c(TRUE, 1L, "TRUE"))
      }
      z
    })
    fits_t0 <- lapply(dat_list, function(z) fit_cox(form_t0_counts, z))
    fits_avg <- lapply(dat_list, function(z) fit_cox(form_avg, z))
    fits_sum <- lapply(dat_list, function(z) fit_cox(form_sum, z))
    fits_both <- lapply(dat_list, function(z) fit_cox(form_both_counts, z))
    fits_tot <- lapply(dat_list, function(z) fit_cox(form_total_mean, z))
    # categorical models on the same sample (complete-component may drop rows)
    if (identical(sample_label, "Primary sample")) {
      fits_cat_a <- fits_a_all[[cc]]
      fits_cat_b <- fits_b_all[[cc]]
    } else {
      fits_cat_a <- lapply(dat_list, function(z) fit_cox(formula_a, z))
      fits_cat_b <- lapply(dat_list, function(z) fit_cox(formula_b, z))
    }
    count_coef_rows[[length(count_coef_rows) + 1]] <- bind_rows(
      pool_coefficients(fits_t0, cc, "T0 component counts"),
      pool_coefficients(fits_avg, cc, "Average of two assessments' component counts"),
      pool_coefficients(fits_sum, cc, "Cumulative (sum) of two assessments' component counts"),
      pool_coefficients(fits_both, cc, "Current and historical component counts"),
      pool_coefficients(fits_tot, cc, "Average total burden (CM + vulnerability)")
    ) %>% mutate(sample = sample_label, .before = 1)
    count_fit_rows[[length(count_fit_rows) + 1]] <- bind_rows(
      mean_fit_stats(fits_cat_a, "Model A: current T0 state"),
      mean_fit_stats(fits_cat_b, "Model B: current plus historical state"),
      mean_fit_stats(fits_t0, "T0 component counts"),
      mean_fit_stats(fits_avg, "Average of two assessments' component counts"),
      mean_fit_stats(fits_sum, "Cumulative (sum) of two assessments' component counts"),
      mean_fit_stats(fits_both, "Current and historical component counts"),
      mean_fit_stats(fits_tot, "Average total burden (CM + vulnerability)")
    ) %>% mutate(cohort = cc, sample = sample_label, analysis = "Measurement-error count models", .before = 1)
    count_d1_rows[[length(count_d1_rows) + 1]] <- bind_rows(
      d1_result(fits_both, fits_t0, "Add historical counts to current counts"),
      d1_result(fits_avg, fits_t0, "Average-count model vs T0-count model (non-nested; D1 informal)")
    ) %>% mutate(cohort = cc, sample = sample_label, .before = 1)
  }
}

write_aggregate_csv(bind_rows(count_coef_rows), file.path(results_dir, "V36_02_count_model_coefficients.csv"))
write_aggregate_csv(bind_rows(count_fit_rows), file.path(results_dir, "V36_02_count_model_fit_statistics.csv"))
write_aggregate_csv(bind_rows(count_d1_rows), file.path(results_dir, "V36_02_count_model_global_tests.csv"))

# ---------------------------------------------------------------------------
# 3. Refit existing V35 sensitivities that lacked published current dual-high HRs
# ---------------------------------------------------------------------------
log_message("Refitting Asian BMI and first-follow-up exclusion models for full HRs")
alternatives <- read_csv(alternative_path, show_col_types = FALSE) %>%
  mutate(cohort = as.character(cohort), id = as.character(id), key = paste(cohort, id))

fit_alt_full <- function(completed_cc, alt, analysis_name, cc) {
  current_fits <- history_fits <- list()
  kept_n <- kept_events <- NA_integer_
  for (i in seq_along(completed_cc)) {
    z <- prepare_factors(completed_cc[[i]]) %>%
      mutate(key = paste(as.character(cohort), as.character(id))) %>%
      select(-joint_t0, -joint_tminus4) %>%
      inner_join(alt %>% select(key, joint_tminus4_alt, joint_t0_alt), by = "key") %>%
      mutate(
        joint_tminus4 = factor(joint_tminus4_alt, levels = joint_levels),
        joint_t0 = factor(joint_t0_alt, levels = joint_levels)
      ) %>%
      filter(!is.na(joint_tminus4), !is.na(joint_t0)) %>%
      select(-key)
    current_fits[[i]] <- fit_cox(formula_a, z)
    history_fits[[i]] <- fit_cox(formula_b, z)
    if (i == 1) {
      kept_n <- nrow(z)
      kept_events <- sum(z$incident_cvd)
    }
  }
  bind_rows(
    pool_coefficients(current_fits, cc, "Model A: current T0 state"),
    pool_coefficients(history_fits, cc, "Model B: current plus historical state")
  ) %>%
    mutate(
      analysis = analysis_name, n = kept_n, events = kept_events, .before = 1
    ) %>%
    bind_cols(
      d1_result(history_fits, current_fits, "Historical T−4 state conditional on current T0 state") %>%
        select(history_statistic = statistic, history_df1 = df1, history_df2 = df2, history_p_value = p_value)
    )
}

sens_rows <- list()
# Asian BMI threshold (pre-built in V35 alternatives)
for (cc in cohorts) {
  alt <- alternatives %>% filter(analysis == "Asian BMI threshold in CHARLS", cohort == cc, classifiable)
  if (nrow(alt) < 500) {
    log_message("  skip Asian BMI for ", cc, " (n=", nrow(alt), ")")
    next
  }
  log_message("  Asian BMI: ", cc)
  sens_rows[[length(sens_rows) + 1]] <- fit_alt_full(completed[[cc]], alt, "Asian BMI threshold in CHARLS (BMI >=28 in CHARLS)", cc)
}

# Exclude events first reported at the initial post-T0 interview
for (cc in cohorts) {
  log_message("  exclude first-interview events: ", cc)
  current_fits <- history_fits <- list()
  kept_n <- kept_events <- NA_integer_
  for (i in seq_along(completed[[cc]])) {
    z <- completed[[cc]][[i]] %>%
      filter(!(incident_cvd == 1 & first_event_year == first_positive_year[[cc]]))
    current_fits[[i]] <- fit_cox(formula_a, z)
    history_fits[[i]] <- fit_cox(formula_b, z)
    if (i == 1) {
      kept_n <- nrow(z)
      kept_events <- sum(z$incident_cvd)
    }
  }
  sens_rows[[length(sens_rows) + 1]] <- bind_rows(
    pool_coefficients(current_fits, cc, "Model A: current T0 state"),
    pool_coefficients(history_fits, cc, "Model B: current plus historical state")
  ) %>%
    mutate(
      analysis = "Exclude events first reported at initial post-T0 assessment",
      n = kept_n, events = kept_events, .before = 1
    ) %>%
    bind_cols(
      d1_result(history_fits, current_fits, "Historical T−4 state conditional on current T0 state") %>%
        select(history_statistic = statistic, history_df1 = df1, history_df2 = df2, history_p_value = p_value)
    )
}

sens_all <- bind_rows(sens_rows)
sens_key <- sens_all %>%
  filter(
    model == "Model B: current plus historical state",
    grepl("^joint_t0|^joint_tminus4", term)
  ) %>%
  mutate(
    assessment = if_else(grepl("^joint_t0", term), "Current T0 state", "Historical T−4 state conditional on T0"),
    state = sub("^joint_t0|^joint_tminus4", "", term)
  )

write_aggregate_csv(sens_all, file.path(results_dir, "V36_03_bmi28_and_early_event_all_coefficients.csv"))
write_aggregate_csv(sens_key, file.path(results_dir, "V36_03_bmi28_and_early_event_key_HRs.csv"))

# ---------------------------------------------------------------------------
# 4. Existing discrete-time cloglog results (copy aggregate tables only)
# ---------------------------------------------------------------------------
clog_coef_src <- file.path(v35_tables_supp, "Supplementary_Table_10_V35_interval_censoring_coefficients.csv")
clog_glob_src <- file.path(v35_tables_supp, "Supplementary_Table_11_V35_interval_censoring_global_tests.csv")
clog_cmp_src <- file.path(v35_data, "V35_Cox_cloglog_comparison_data.csv")
if (file.exists(clog_coef_src)) {
  write_aggregate_csv(read_csv(clog_coef_src, show_col_types = FALSE) %>%
                        mutate(source = "V35 Supplementary Table 10, not refitted"),
                      file.path(results_dir, "V36_06_cloglog_coefficients_from_V35.csv"))
}
if (file.exists(clog_glob_src)) {
  write_aggregate_csv(read_csv(clog_glob_src, show_col_types = FALSE) %>%
                        mutate(source = "V35 Supplementary Table 11, not refitted"),
                      file.path(results_dir, "V36_06_cloglog_global_tests_from_V35.csv"))
}
if (file.exists(clog_cmp_src)) {
  write_aggregate_csv(read_csv(clog_cmp_src, show_col_types = FALSE) %>%
                        mutate(source = "V35 Cox vs cloglog comparison data, not refitted"),
                      file.path(results_dir, "V36_06_cox_cloglog_comparison_from_V35.csv"))
}

log_message("===== Script 01 finished =====")
