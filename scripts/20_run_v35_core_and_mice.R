#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(mice)
  library(readr)
  library(survival)
  library(tidyr)
})

set.seed(20260713)

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
input_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")
cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)
imputed_covariates <- c(
  "marital_status", "education", "smoking", "drinking", "physical_activity"
)
all_covariates <- c("age", "sex", imputed_covariates)
covariate_rhs <- paste(all_covariates, collapse = " + ")

for (path in file.path(root, c("data", "tables/main", "tables/supplementary", "figures/supplementary", "logs"))) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

as_missing_unknown <- function(x) {
  z <- as.character(x)
  z[z %in% c("", "Unknown", "Missing", "NA")] <- NA_character_
  z
}

prepare_factors <- function(d) {
  d %>%
    mutate(
      cohort = factor(as.character(cohort), levels = cohorts),
      id = as.character(id),
      sex = factor(as_missing_unknown(sex), levels = c("Female", "Male")),
      marital_status = factor(as_missing_unknown(marital_status), levels = c("Married or partnered", "Other marital status")),
      education = factor(as_missing_unknown(education), levels = c("Below high school", "High school", "College or above")),
      smoking = factor(as_missing_unknown(smoking), levels = c("Never smokers", "Ever smokers")),
      drinking = factor(as_missing_unknown(drinking), levels = c("Never drinkers", "Ever drinkers")),
      physical_activity = factor(as_missing_unknown(physical_activity), levels = c("Light", "Moderate", "Vigorous")),
      joint_tminus4 = factor(as.character(joint_tminus4), levels = joint_levels),
      joint_t0 = factor(as.character(joint_t0), levels = joint_levels),
      incident_cvd = as.integer(incident_cvd),
      incident_heart = as.integer(incident_heart),
      incident_stroke = as.integer(incident_stroke)
    )
}

make_imputation <- function(d, cohort_name, m = 30L, maxit = 20L) {
  d0 <- d %>%
    filter(cohort == cohort_name) %>%
    select(
      id, cohort, incident_cvd, incident_heart, incident_stroke,
      followup_years, followup_heart_years, followup_stroke_years,
      first_event_year, first_heart_year, first_stroke_year,
      last_observed_year, t0_year,
      age, sex, all_of(imputed_covariates),
      joint_tminus4, joint_t0,
      cm_definite_tminus4, cm_definite_t0,
      vulnerability_definite_tminus4, vulnerability_definite_t0,
      cardiometabolic_components_tminus4, cardiometabolic_components_t0,
      ageing_components_tminus4, ageing_components_t0,
      component_complete_4of4
    ) %>%
    mutate(across(where(is.factor), droplevels))

  d0$nelson_aalen <- mice::nelsonaalen(as.data.frame(d0), "followup_years", "incident_cvd")
  initial <- mice(d0, maxit = 0, printFlag = FALSE)
  method <- initial$method
  predictor <- initial$predictorMatrix
  method[] <- ""
  predictor[,] <- 0

  for (variable in imputed_covariates) {
    if (sum(is.na(d0[[variable]])) > 0) {
      method[[variable]] <- ifelse(nlevels(droplevels(d0[[variable]])) <= 2, "logreg", "polyreg")
    }
  }

  predictor_variables <- intersect(
    c(
      "incident_cvd", "incident_heart", "incident_stroke", "nelson_aalen",
      "age", "sex", imputed_covariates, "joint_tminus4", "joint_t0",
      "cardiometabolic_components_tminus4", "cardiometabolic_components_t0",
      "ageing_components_tminus4", "ageing_components_t0"
    ),
    names(d0)
  )
  for (variable in imputed_covariates) {
    if (method[[variable]] != "") {
      predictor[variable, predictor_variables] <- 1
      predictor[variable, variable] <- 0
      predictor[variable, "id"] <- 0
      predictor[variable, "cohort"] <- 0
    }
  }

  mice(
    d0, m = m, maxit = maxit, method = method,
    predictorMatrix = predictor, printFlag = FALSE,
    seed = 20260713 + match(cohort_name, cohorts)
  )
}

d1_result <- function(full_fits, reduced_fits, label) {
  out <- mice::D1(mice::as.mira(full_fits), mice::as.mira(reduced_fits))
  result <- out$result[1, ]
  tibble(
    test = label,
    statistic = unname(result[["F.value"]]),
    df1 = unname(result[["df1"]]),
    df2 = unname(result[["df2"]]),
    complete_data_df = out$dfcom,
    p_value = unname(result[["P(>F)"]]),
    relative_increase_variance = unname(result[["RIV"]])
  )
}

pool_coefficients <- function(fits, cohort, model) {
  pooled <- mice::pool(mice::as.mira(fits))
  display <- summary(pooled, conf.int = TRUE, exponentiate = TRUE) %>% as_tibble()
  diagnostics <- pooled$pooled %>%
    as_tibble() %>%
    select(term, riv, lambda, fmi)
  display %>%
    left_join(diagnostics, by = "term") %>%
    transmute(
      cohort, model, term,
      hr = estimate,
      hr_lower = `2.5 %`,
      hr_upper = `97.5 %`,
      p_value = p.value,
      df, riv, lambda, fmi,
      adjusted_hr_95ci = sprintf("%.2f (%.2f–%.2f)", hr, hr_lower, hr_upper)
    )
}

primary <- read_csv(input_file, show_col_types = FALSE) %>% prepare_factors()
imputation_file <- file.path(root, "data/V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
if (file.exists(imputation_file)) {
  candidate_imputations <- readRDS(imputation_file)
  reusable <- identical(names(candidate_imputations), cohorts) &&
    all(vapply(candidate_imputations, function(x) x$m, numeric(1)) == 30) &&
    all(vapply(candidate_imputations, function(x) x$iteration, numeric(1)) == 20)
} else {
  reusable <- FALSE
}
if (reusable) {
  imputations <- candidate_imputations
} else {
  imputations <- setNames(lapply(cohorts, function(cc) make_imputation(primary, cc)), cohorts)
  saveRDS(imputations, imputation_file)
}

completed <- lapply(imputations, function(imp) {
  lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))
})

logged_events <- bind_rows(lapply(cohorts, function(cc) {
  events <- imputations[[cc]]$loggedEvents
  if (is.null(events) || nrow(events) == 0) {
    tibble(
      cohort = cc, iteration = NA_integer_, imputation = NA_integer_,
      dependent = NA_character_, method = NA_character_, message = NA_character_
    )
  } else {
    as_tibble(events) %>% mutate(cohort = cc, .before = 1)
  }
}))
write_csv(logged_events, file.path(root, "logs/V35_MICE_logged_events.csv"), na = "")

missingness <- primary %>%
  group_by(cohort) %>%
  summarise(
    across(all_of(imputed_covariates), list(n = ~sum(is.na(.x)), percent = ~100 * mean(is.na(.x)))),
    .groups = "drop"
  ) %>%
  pivot_longer(-cohort, names_to = c("variable", ".value"), names_pattern = "(.+)_(n|percent)$")
write_csv(missingness, file.path(root, "tables/supplementary/Supplementary_Table_2_V35_covariate_missingness.csv"), na = "")

trace_long <- bind_rows(lapply(cohorts, function(cc) {
  imp <- imputations[[cc]]
  arr <- imp$chainMean
  variables <- intersect(names(imp$method[imp$method != ""]), dimnames(arr)[[1]])
  bind_rows(lapply(variables, function(v) {
    index <- match(v, dimnames(arr)[[1]])
    z <- arr[index, , , drop = FALSE]
    tibble(
      cohort = cc,
      variable = v,
      iteration = rep(seq_len(dim(arr)[2]), times = dim(arr)[3]),
      chain = rep(seq_len(dim(arr)[3]), each = dim(arr)[2]),
      chain_mean = as.vector(z)
    )
  }))
}))
write_csv(trace_long, file.path(root, "data/V35_MICE_chain_mean_trace_data.csv"), na = "")

trace_summary <- trace_long %>%
  filter(is.finite(chain_mean)) %>%
  filter(iteration == max(iteration)) %>%
  group_by(cohort, variable) %>%
  summarise(
    chains = n_distinct(chain),
    final_chain_mean = mean(chain_mean, na.rm = TRUE),
    final_chain_sd = sd(chain_mean, na.rm = TRUE),
    final_chain_min = min(chain_mean, na.rm = TRUE),
    final_chain_max = max(chain_mean, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(trace_summary, file.path(root, "tables/supplementary/Supplementary_Table_3_V35_MICE_chain_diagnostics.csv"), na = "")

p_trace <- ggplot(trace_long, aes(iteration, chain_mean, group = chain)) +
  geom_line(alpha = 0.25, linewidth = 0.25, colour = "#0072B2") +
  facet_grid(cohort ~ variable, scales = "free_y") +
  labs(
    x = "MICE iteration", y = "Mean imputed category code",
    title = "Multiple-imputation chain diagnostics",
    subtitle = "Thirty chains over 20 iterations within each cohort"
  ) +
  theme_classic(base_size = 8) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
ggsave(file.path(root, "figures/supplementary/Supplementary_Figure_4_V35_MICE_trace.png"), p_trace, width = 11, height = 6.5, dpi = 600, bg = "white")
ggsave(file.path(root, "figures/supplementary/Supplementary_Figure_4_V35_MICE_trace.pdf"), p_trace, width = 11, height = 6.5, bg = "white")

formula_a <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
formula_b <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
formula_c <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 * joint_tminus4 + ", covariate_rhs))

coefficient_rows <- list()
global_rows <- list()
ph_all_rows <- list()
audit_rows <- list()

for (cc in cohorts) {
  fits_a <- lapply(completed[[cc]], function(z) coxph(formula_a, data = z, ties = "efron", x = TRUE, y = TRUE))
  fits_b <- lapply(completed[[cc]], function(z) coxph(formula_b, data = z, ties = "efron", x = TRUE, y = TRUE))
  fits_c <- lapply(completed[[cc]], function(z) coxph(formula_c, data = z, ties = "efron", x = TRUE, y = TRUE))

  coefficient_rows[[cc]] <- bind_rows(
    pool_coefficients(fits_a, cc, "Model A: current T0 state"),
    pool_coefficients(fits_b, cc, "Model B: current plus historical state"),
    pool_coefficients(fits_c, cc, "Model C: current-by-history interaction")
  )
  global_rows[[cc]] <- bind_rows(
    d1_result(fits_b, fits_a, "Historical T−4 state conditional on current T0 state"),
    d1_result(fits_c, fits_b, "Current T0-by-historical T−4 interaction")
  ) %>% mutate(cohort = cc, .before = 1)

  ph_all_rows[[cc]] <- bind_rows(lapply(seq_along(fits_b), function(i) {
    tab <- cox.zph(fits_b[[i]], transform = "km")$table %>%
      as.data.frame() %>%
      tibble::rownames_to_column("term") %>%
      as_tibble()
    tab %>% transmute(cohort = cc, imputation = i, term, chisq, df, p_value = p)
  }))

  audit_rows[[cc]] <- tibble(
    cohort = cc,
    n = nrow(completed[[cc]][[1]]),
    events = sum(completed[[cc]][[1]]$incident_cvd),
    n_imputations = length(completed[[cc]]),
    mice_iterations = .env$imputations[[cc]]$iteration,
    model_a_converged = all(vapply(fits_a, function(x) is.null(x$fail), logical(1))),
    model_b_converged = all(vapply(fits_b, function(x) is.null(x$fail), logical(1))),
    model_c_converged = all(vapply(fits_c, function(x) is.null(x$fail), logical(1)))
  )
}

coefficients <- bind_rows(coefficient_rows)
global_tests <- bind_rows(global_rows)
ph_all <- bind_rows(ph_all_rows)
ph_summary <- ph_all %>%
  group_by(cohort, term) %>%
  summarise(
    imputations = n(),
    median_p = median(p_value, na.rm = TRUE),
    minimum_p = min(p_value, na.rm = TRUE),
    maximum_p = max(p_value, na.rm = TRUE),
    proportion_p_below_0_05 = mean(p_value < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

publication_coefficients <- coefficients %>%
  filter(
    model %in% c("Model A: current T0 state", "Model B: current plus historical state"),
    grepl("^joint_t0|^joint_tminus4", term)
  ) %>%
  mutate(
    assessment = if_else(grepl("^joint_t0", term), "Current T0 state", "Historical T−4 state conditional on T0"),
    state = sub("^joint_t0|^joint_tminus4", "", term)
  ) %>%
  select(cohort, model, assessment, state, adjusted_hr_95ci, p_value, hr, hr_lower, hr_upper, riv, lambda, fmi)

write_csv(publication_coefficients, file.path(root, "tables/main/Table_2_V35_current_and_historical_states.csv"), na = "")
write_csv(global_tests, file.path(root, "tables/main/Table_3_V35_global_history_and_interaction_tests.csv"), na = "")
write_csv(coefficients, file.path(root, "data/V35_core_model_coefficients.csv"), na = "")
write_csv(ph_all, file.path(root, "data/V35_PH_diagnostics_all_imputations.csv"), na = "")
write_csv(ph_summary, file.path(root, "tables/supplementary/Supplementary_Table_9_V35_PH_diagnostics_all_imputations.csv"), na = "")
write_csv(bind_rows(audit_rows), file.path(root, "logs/V35_core_model_audit.csv"), na = "")

stopifnot(nrow(primary) == 22270L, sum(primary$incident_cvd) == 4125L)
stopifnot(all(vapply(imputations, function(x) x$m, numeric(1)) == 30))
stopifnot(all(vapply(imputations, function(x) x$iteration, numeric(1)) == 20))
stopifnot(all(bind_rows(audit_rows)$model_b_converged))
stopifnot(nrow(global_tests) == 6L)

message("V35 core models and 30-dataset, 20-iteration MICE completed successfully.")
