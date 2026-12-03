#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(mice)
  library(readr)
  library(sandwich)
  library(splines)
  library(survival)
  library(tidyr)
})

set.seed(20260713)

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
primary_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")
imputation_file <- file.path(root, "data/V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
alternative_file <- file.path(root, "data/V35_alternative_joint_state_definitions_long.csv")
selection_frame_file <- file.path(root, "data/V35_landmark_eligible_selection_frame.csv")

cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)
covariates <- c("age", "sex", "marital_status", "education", "smoking", "drinking", "physical_activity")
covariate_rhs <- paste(covariates, collapse = " + ")

prepare_factors <- function(d) {
  d %>%
    mutate(
      cohort = as.character(cohort),
      id = as.character(id),
      key = paste(cohort, id),
      joint_t0 = factor(as.character(joint_t0), levels = joint_levels),
      joint_tminus4 = factor(as.character(joint_tminus4), levels = joint_levels),
      sex = factor(sex), marital_status = factor(marital_status),
      education = factor(education), smoking = factor(smoking),
      drinking = factor(drinking), physical_activity = factor(physical_activity)
    )
}

d1_row <- function(full_fits, reduced_fits) {
  result <- tryCatch(
    mice::D1(mice::as.mira(full_fits), mice::as.mira(reduced_fits)),
    error = function(e) NULL
  )
  if (is.null(result)) {
    return(tibble(statistic = NA_real_, df1 = NA_real_, df2 = NA_real_, p_value = NA_real_, riv = NA_real_))
  }
  values <- result$result[1, ]
  tibble(
    statistic = unname(values[["F.value"]]),
    df1 = unname(values[["df1"]]),
    df2 = unname(values[["df2"]]),
    p_value = unname(values[["P(>F)"]]),
    riv = unname(values[["RIV"]])
  )
}

pooled_term <- function(fits, pattern) {
  pooled <- tryCatch(mice::pool(mice::as.mira(fits)), error = function(e) NULL)
  if (is.null(pooled)) return(tibble())
  summary(pooled, conf.int = TRUE, exponentiate = TRUE) %>%
    as_tibble() %>%
    filter(grepl(pattern, term)) %>%
    transmute(
      term, hr = estimate, hr_lower = `2.5 %`, hr_upper = `97.5 %`, p_value = p.value,
      adjusted_hr_95ci = sprintf("%.2f (%.2f–%.2f)", hr, hr_lower, hr_upper)
    )
}

fit_alt_definition <- function(completed, alt, weighted = FALSE, weight_table = NULL) {
  current_fits <- history_fits <- interaction_fits <- persistence_fits <- persistence_null <- list()
  for (i in seq_along(completed)) {
    z <- prepare_factors(completed[[i]]) %>%
      select(-joint_t0, -joint_tminus4) %>%
      inner_join(
        alt %>% select(key, joint_tminus4_alt, joint_t0_alt), by = "key"
      ) %>%
      mutate(
        joint_tminus4 = factor(joint_tminus4_alt, levels = joint_levels),
        joint_t0 = factor(joint_t0_alt, levels = joint_levels)
      ) %>%
      filter(!is.na(joint_tminus4), !is.na(joint_t0))

    if (weighted) {
      z <- z %>% left_join(weight_table %>% select(key, selection_weight), by = "key")
    }
    weight_arg <- if (weighted) z$selection_weight else rep(1, nrow(z))

    current_fits[[i]] <- coxph(
      as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs)),
      data = z, weights = weight_arg, robust = weighted, ties = "efron"
    )
    history_fits[[i]] <- coxph(
      as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs)),
      data = z, weights = weight_arg, robust = weighted, ties = "efron"
    )
    interaction_fits[[i]] <- coxph(
      as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 * joint_tminus4 + ", covariate_rhs)),
      data = z, weights = weight_arg, robust = weighted, ties = "efron", singular.ok = TRUE
    )

    dual_high <- z %>%
      filter(joint_t0 == "Dual high") %>%
      mutate(joint_tminus4 = relevel(droplevels(joint_tminus4), ref = "Dual low"))
    dual_weight <- if (weighted) dual_high$selection_weight else rep(1, nrow(dual_high))
    if (nlevels(dual_high$joint_tminus4) >= 2 && sum(dual_high$incident_cvd) >= 20) {
      persistence_fits[[i]] <- coxph(
        as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_tminus4 + ", covariate_rhs)),
        data = dual_high, weights = dual_weight, robust = weighted, ties = "efron"
      )
      persistence_null[[i]] <- coxph(
        as.formula(paste0("Surv(followup_years, incident_cvd) ~ ", covariate_rhs)),
        data = dual_high, weights = dual_weight, robust = weighted, ties = "efron"
      )
    }
  }

  z0 <- prepare_factors(completed[[1]]) %>%
    select(-joint_t0, -joint_tminus4) %>%
    inner_join(alt %>% select(key, joint_tminus4_alt, joint_t0_alt), by = "key") %>%
    mutate(
      joint_tminus4 = factor(joint_tminus4_alt, levels = joint_levels),
      joint_t0 = factor(joint_t0_alt, levels = joint_levels)
    ) %>%
    filter(!is.na(joint_tminus4), !is.na(joint_t0))

  history_test <- d1_row(history_fits, current_fits)
  interaction_test <- d1_row(interaction_fits, history_fits)
  dual_test <- if (length(persistence_fits) == length(completed)) d1_row(persistence_fits, persistence_null) else tibble(p_value = NA_real_)
  persistence <- pooled_term(persistence_fits, "^joint_tminus4Dual high$")
  if (nrow(persistence) == 0) {
    persistence <- tibble(term = "joint_tminus4Dual high", hr = NA_real_, hr_lower = NA_real_, hr_upper = NA_real_, p_value = NA_real_, adjusted_hr_95ci = NA_character_)
  }

  tibble(
    n = nrow(z0), events = sum(z0$incident_cvd),
    history_F = history_test$statistic, history_df1 = history_test$df1,
    history_df2 = history_test$df2, history_p_value = history_test$p_value,
    interaction_F = interaction_test$statistic, interaction_df1 = interaction_test$df1,
    interaction_df2 = interaction_test$df2, interaction_p_value = interaction_test$p_value,
    dual_high_history_global_p = dual_test$p_value,
    persistent_vs_new_dual_high_hr = persistence$hr[[1]],
    persistent_vs_new_dual_high_lower = persistence$hr_lower[[1]],
    persistent_vs_new_dual_high_upper = persistence$hr_upper[[1]],
    persistent_vs_new_dual_high_p = persistence$p_value[[1]],
    persistent_vs_new_dual_high_hr_95ci = persistence$adjusted_hr_95ci[[1]]
  )
}

primary <- read_csv(primary_file, show_col_types = FALSE) %>% prepare_factors()
imputations <- readRDS(imputation_file)
completed <- lapply(imputations, function(imp) lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i))))
alternatives <- read_csv(alternative_file, show_col_types = FALSE) %>%
  mutate(cohort = as.character(cohort), id = as.character(id), key = paste(cohort, id))

# Post-landmark selection weights without arbitrary probability truncation.
selection_frame <- read_csv(selection_frame_file, show_col_types = FALSE) %>%
  mutate(
    cohort = as.character(cohort), id = as.character(id), key = paste(cohort, id),
    selected_v35 = as.integer(key %in% paste(primary$cohort, primary$id)),
    sex = fct_na_value_to_level(factor(sex), "Missing"),
    education = fct_na_value_to_level(factor(education), "Missing"),
    smoking = fct_na_value_to_level(factor(smoking), "Missing"),
    drinking = fct_na_value_to_level(factor(drinking), "Missing"),
    physical_activity = fct_na_value_to_level(factor(physical_activity), "Missing"),
    joint_tminus4 = fct_na_value_to_level(factor(joint_tminus4), "Missing"),
    joint_t0 = fct_na_value_to_level(factor(joint_t0), "Missing")
  )

weight_rows <- list()
weight_diagnostics <- list()
for (cc in cohorts) {
  z <- selection_frame %>% filter(cohort == cc)
  fit <- glm(
    selected_v35 ~ age + sex + education + smoking + drinking + physical_activity + joint_tminus4 + joint_t0,
    data = z, family = binomial()
  )
  z$selection_probability <- pmax(predict(fit, type = "response"), 1e-6)
  numerator <- mean(z$selected_v35)
  z$weight_untrimmed <- numerator / z$selection_probability
  limits <- quantile(z$weight_untrimmed[z$selected_v35 == 1], c(0.01, 0.99), na.rm = TRUE)
  z$selection_weight <- pmin(pmax(z$weight_untrimmed, limits[[1]]), limits[[2]])
  weight_rows[[cc]] <- z %>% filter(selected_v35 == 1) %>% select(cohort, id, key, selection_probability, weight_untrimmed, selection_weight)
  weight_diagnostics[[cc]] <- tibble(
    cohort = cc, eligible_n = nrow(z), selected_n = sum(z$selected_v35),
    probability_min = min(z$selection_probability), probability_median = median(z$selection_probability),
    probability_max = max(z$selection_probability),
    weight_p1 = quantile(z$selection_weight[z$selected_v35 == 1], 0.01),
    weight_median = median(z$selection_weight[z$selected_v35 == 1]),
    weight_p99 = quantile(z$selection_weight[z$selected_v35 == 1], 0.99)
  )
}
weights <- bind_rows(weight_rows)

definition_rows <- list()
analysis_order <- unique(alternatives$analysis)
for (analysis_name in analysis_order) {
  for (cc in cohorts) {
    alt <- alternatives %>% filter(analysis == analysis_name, cohort == cc, classifiable)
    if (nrow(alt) < 500) next
    result <- fit_alt_definition(completed[[cc]], alt)
    definition_rows[[length(definition_rows) + 1]] <- result %>%
      mutate(analysis = analysis_name, cohort = cc, .before = 1)
  }
}

# Selection-weighted version of the primary definition.
for (cc in cohorts) {
  alt <- alternatives %>% filter(analysis == "Primary definition", cohort == cc, classifiable)
  result <- fit_alt_definition(completed[[cc]], alt, weighted = TRUE, weight_table = weights %>% filter(cohort == cc))
  definition_rows[[length(definition_rows) + 1]] <- result %>%
    mutate(analysis = "Post-landmark inverse-probability weighted", cohort = cc, .before = 1)
}

definition_results <- bind_rows(definition_rows)

# Additional time-scale and outcome models retain the primary definition and
# test the same added-history block.
fit_time_model <- function(cc, analysis, formula_current, formula_history, transform = NULL) {
  current <- history <- list()
  for (i in seq_along(completed[[cc]])) {
    z <- completed[[cc]][[i]]
    if (!is.null(transform)) z <- transform(z)
    current[[i]] <- coxph(formula_current, data = z, ties = "efron")
    history[[i]] <- coxph(formula_history, data = z, ties = "efron")
  }
  test <- d1_row(history, current)
  audit_data <- if (is.null(transform)) completed[[cc]][[1]] else transform(completed[[cc]][[1]])
  audit_survival <- model.response(model.frame(formula_current, data = audit_data))
  tibble(
    analysis, cohort = cc, n = nrow(audit_data),
    events = sum(audit_survival[, ncol(audit_survival)]),
    history_F = test$statistic, history_df1 = test$df1, history_df2 = test$df2,
    history_p_value = test$p_value
  )
}

time_rows <- list()
first_positive_year <- c(CHARLS = 2018L, ELSA = 2014L, HRS = 2012L)
for (cc in cohorts) {
  current_linear <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
  history_linear <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
  current_spline <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ns(age, 3) + ", paste(covariates[-1], collapse = " + ")))
  history_spline <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ns(age, 3) + ", paste(covariates[-1], collapse = " + ")))
  current_age <- as.formula(paste0("Surv(age, age + followup_years, incident_cvd) ~ joint_t0 + ", paste(covariates[-1], collapse = " + ")))
  history_age <- as.formula(paste0("Surv(age, age + followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", paste(covariates[-1], collapse = " + ")))

  time_rows[[length(time_rows) + 1]] <- fit_time_model(cc, "Primary elapsed-time Cox model", current_linear, history_linear)
  time_rows[[length(time_rows) + 1]] <- fit_time_model(cc, "Age modelled with a natural cubic spline", current_spline, history_spline)
  time_rows[[length(time_rows) + 1]] <- fit_time_model(cc, "Age as the analysis time scale", current_age, history_age)
  time_rows[[length(time_rows) + 1]] <- fit_time_model(
    cc, "Common 5-year horizon", current_linear, history_linear,
    transform = function(z) z %>% mutate(
      incident_cvd = as.integer(incident_cvd == 1 & (first_event_year - t0_year) <= 5),
      followup_years = pmin(followup_years, 5)
    )
  )
  time_rows[[length(time_rows) + 1]] <- fit_time_model(
    cc, "Exclude events first reported at initial post-T0 assessment", current_linear, history_linear,
    transform = function(z) z %>% filter(!(incident_cvd == 1 & first_event_year == first_positive_year[[cc]]))
  )

  current_heart <- as.formula(paste0("Surv(followup_heart_years, incident_heart) ~ joint_t0 + ", covariate_rhs))
  history_heart <- as.formula(paste0("Surv(followup_heart_years, incident_heart) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
  current_stroke <- as.formula(paste0("Surv(followup_stroke_years, incident_stroke) ~ joint_t0 + ", covariate_rhs))
  history_stroke <- as.formula(paste0("Surv(followup_stroke_years, incident_stroke) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
  time_rows[[length(time_rows) + 1]] <- fit_time_model(cc, "Incident heart disease", current_heart, history_heart)
  time_rows[[length(time_rows) + 1]] <- fit_time_model(cc, "Incident stroke", current_stroke, history_stroke)
}
time_results <- bind_rows(time_rows)

# Continuous component-count history model in the complete-component sample.
continuous_rows <- list()
for (cc in cohorts) {
  current <- history <- list()
  for (i in seq_along(completed[[cc]])) {
    z <- completed[[cc]][[i]] %>% filter(component_complete_4of4)
    current[[i]] <- coxph(
      as.formula(paste0("Surv(followup_years, incident_cvd) ~ cardiometabolic_components_t0 + ageing_components_t0 + ", covariate_rhs)),
      data = z, ties = "efron"
    )
    history[[i]] <- coxph(
      as.formula(paste0("Surv(followup_years, incident_cvd) ~ cardiometabolic_components_t0 + ageing_components_t0 + cardiometabolic_components_tminus4 + ageing_components_tminus4 + ", covariate_rhs)),
      data = z, ties = "efron"
    )
  }
  test <- d1_row(history, current)
  terms <- bind_rows(
    pooled_term(history, "^cardiometabolic_components_tminus4$"),
    pooled_term(history, "^ageing_components_tminus4$")
  )
  continuous_rows[[cc]] <- terms %>%
    mutate(
      cohort = cc, n = sum(completed[[cc]][[1]]$component_complete_4of4),
      events = sum(completed[[cc]][[1]]$incident_cvd[completed[[cc]][[1]]$component_complete_4of4]),
      history_global_F = test$statistic, history_global_df1 = test$df1,
      history_global_df2 = test$df2, history_global_p_value = test$p_value,
      .before = 1
    )
}
continuous_results <- bind_rows(continuous_rows)

write_csv(definition_results, file.path(root, "tables/supplementary/Supplementary_Table_20_V35_core_history_definition_sensitivities.csv"), na = "")
write_csv(time_results, file.path(root, "tables/supplementary/Supplementary_Table_21_V35_core_history_time_outcome_sensitivities.csv"), na = "")
write_csv(continuous_results, file.path(root, "tables/supplementary/Supplementary_Table_22_V35_continuous_component_history.csv"), na = "")
write_csv(weights, file.path(root, "data/V35_post_landmark_selection_weights_definition_sensitivity.csv"), na = "")
write_csv(bind_rows(weight_diagnostics), file.path(root, "tables/supplementary/Supplementary_Table_23_V35_selection_weight_diagnostics_definition_sensitivity.csv"), na = "")

stopifnot(all(definition_results$n > 500))
stopifnot(all(is.finite(definition_results$history_p_value)))
stopifnot(all(bind_rows(weight_diagnostics)$probability_min > 0))
stopifnot(nrow(primary) == 22270L)
message("V35 corrected core-history sensitivity analyses completed successfully.")
