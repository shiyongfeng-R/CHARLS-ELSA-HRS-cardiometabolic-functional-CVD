#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(mice)
  library(mitml)
  library(readr)
  library(sandwich)
  library(stringr)
  library(tidyr)
})

set.seed(20260713)

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
primary_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")
imputation_file <- file.path(root, "data/V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)
covariates <- c("age", "sex", "marital_status", "education", "smoking", "drinking", "physical_activity")

for (path in file.path(root, c("data", "tables/supplementary", "figures/supplementary", "logs"))) {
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
      joint_t0 = factor(as.character(joint_t0), levels = joint_levels)
    )
}

schedules <- list(
  CHARLS = tibble(interval = 1:2, lower = c(0, 3), upper = c(3, 5)),
  ELSA = tibble(interval = 1:3, lower = c(0, 2, 4), upper = c(2, 4, 6)),
  HRS = tibble(interval = 1:5, lower = c(0, 2, 4, 6, 8), upper = c(2, 4, 6, 8, 10))
)

expand_person_period <- function(d, cohort_name) {
  schedule <- schedules[[cohort_name]] %>% mutate(interval_length = upper - lower)
  d %>%
    crossing(schedule) %>%
    filter(upper <= followup_years + 1e-8) %>%
    mutate(
      interval_event = as.integer(
        incident_cvd == 1 &
          abs((first_event_year - t0_year) - upper) < 1e-8
      ),
      interval_factor = factor(interval)
    )
}

fit_cloglog <- function(person_period, formula) {
  fit <- glm(
    formula,
    data = person_period,
    family = binomial(link = "cloglog")
  )
  beta <- coef(fit)
  robust <- sandwich::vcovCL(fit, cluster = person_period$id, type = "HC0")
  safe_names <- make.names(names(beta), unique = TRUE)
  names(beta) <- safe_names
  dimnames(robust) <- list(safe_names, safe_names)
  list(beta = beta, vcov = robust, fit = fit)
}

pool_beta_vcov <- function(objects, cohort_name, model_name) {
  beta_list <- lapply(objects, `[[`, "beta")
  vcov_list <- lapply(objects, `[[`, "vcov")
  common <- Reduce(intersect, lapply(beta_list, names))
  q <- do.call(rbind, lapply(beta_list, function(x) x[common]))
  u <- lapply(vcov_list, function(x) x[common, common, drop = FALSE])
  m <- nrow(q)
  qbar <- colMeans(q)
  ubar <- Reduce("+", u) / m
  between <- stats::cov(q)
  if (length(common) == 1) {
    between <- matrix(between, 1, 1, dimnames = list(common, common))
  }
  total <- ubar + (1 + 1 / m) * between
  se <- sqrt(diag(total))
  riv <- (1 + 1 / m) * diag(between) / pmax(diag(ubar), .Machine$double.eps)
  df <- ifelse(riv <= 1e-12, Inf, (m - 1) * (1 + 1 / riv)^2)
  critical <- ifelse(is.finite(df), qt(0.975, df), qnorm(0.975))
  p_value <- ifelse(
    is.finite(df),
    2 * pt(-abs(qbar / se), df),
    2 * pnorm(-abs(qbar / se))
  )
  tibble(
    cohort = cohort_name,
    model = model_name,
    term = common,
    estimate = qbar,
    robust_se = se,
    df = df,
    p_value = p_value,
    riv = riv,
    rate_ratio = exp(qbar),
    rate_ratio_lower = exp(qbar - critical * se),
    rate_ratio_upper = exp(qbar + critical * se),
    adjusted_rate_ratio_95ci = sprintf(
      "%.2f (%.2f–%.2f)",
      exp(qbar), exp(qbar - critical * se), exp(qbar + critical * se)
    )
  )
}

global_d1 <- function(objects, term_pattern, label, cohort_name, model_name, df_complete) {
  qhat <- lapply(objects, `[[`, "beta")
  uhat <- lapply(objects, `[[`, "vcov")
  selected <- grep(term_pattern, names(qhat[[1]]), value = TRUE)
  if (length(selected) == 0) stop("No coefficients matched global-test pattern: ", term_pattern)
  test_result <- mitml::testConstraints(
    qhat = qhat,
    uhat = uhat,
    constraints = selected,
    method = "D1",
    df.com = df_complete
  )$test
  tibble(
    cohort = cohort_name,
    model = model_name,
    test = label,
    statistic = unname(.env$test_result[1, "F.value"]),
    df1 = unname(.env$test_result[1, "df1"]),
    df2 = unname(.env$test_result[1, "df2"]),
    p_value = unname(.env$test_result[1, "P(>F)"]),
    relative_increase_variance = unname(.env$test_result[1, "RIV"]),
    complete_data_df = df_complete,
    covariance = "Participant-clustered HC0; Rubin pooled"
  )
}

primary <- read_csv(primary_file, show_col_types = FALSE) %>% prepare_factors()
imputations <- readRDS(imputation_file)
completed <- setNames(lapply(cohorts, function(cc) {
  lapply(seq_len(imputations[[cc]]$m), function(i) {
    prepare_factors(mice::complete(imputations[[cc]], i))
  })
}), cohorts)

rhs_covariates <- paste(covariates, collapse = " + ")
formula_a <- as.formula(paste0(
  "interval_event ~ interval_factor + joint_t0 + ", rhs_covariates,
  " + offset(log(interval_length))"
))
formula_b <- as.formula(paste0(
  "interval_event ~ interval_factor + joint_t0 + joint_tminus4 + ", rhs_covariates,
  " + offset(log(interval_length))"
))
formula_c <- as.formula(paste0(
  "interval_event ~ interval_factor + joint_t0 * joint_tminus4 + ", rhs_covariates,
  " + offset(log(interval_length))"
))

coefficient_rows <- list()
global_rows <- list()
audit_rows <- list()

for (cc in cohorts) {
  person_periods <- lapply(completed[[cc]], expand_person_period, cohort_name = cc)
  fits_a <- lapply(person_periods, fit_cloglog, formula = formula_a)
  fits_b <- lapply(person_periods, fit_cloglog, formula = formula_b)
  fits_c <- lapply(person_periods, fit_cloglog, formula = formula_c)

  coefficient_rows[[cc]] <- bind_rows(
    pool_beta_vcov(fits_a, cc, "Model A: current T0 state"),
    pool_beta_vcov(fits_b, cc, "Model B: current plus historical state"),
    pool_beta_vcov(fits_c, cc, "Model C: current-by-history interaction")
  )

  df_a <- n_distinct(person_periods[[1]]$id) - length(fits_a[[1]]$beta)
  df_b <- n_distinct(person_periods[[1]]$id) - length(fits_b[[1]]$beta)
  df_c <- n_distinct(person_periods[[1]]$id) - length(fits_c[[1]]$beta)
  global_rows[[cc]] <- bind_rows(
    global_d1(
      fits_a, "^joint_t0", "Current T0 state", cc,
      "Model A: current T0 state", df_a
    ),
    global_d1(
      fits_b, "^joint_tminus4", "Historical T−4 state conditional on current T0 state", cc,
      "Model B: current plus historical state", df_b
    ),
    global_d1(
      fits_c, "^joint_t0.*joint_tminus4", "Current T0-by-historical T−4 interaction", cc,
      "Model C: current-by-history interaction", df_c
    )
  )

  pp0 <- person_periods[[1]]
  audit_rows[[cc]] <- tibble(
    cohort = cc,
    participants = n_distinct(pp0$id),
    person_intervals = nrow(pp0),
    reconstructed_events = sum(pp0$interval_event),
    original_events = sum(completed[[cc]][[1]]$incident_cvd),
    all_events_reconstructed = reconstructed_events == original_events,
    model_a_converged_all_30 = all(vapply(fits_a, function(x) x$fit$converged, logical(1))),
    model_b_converged_all_30 = all(vapply(fits_b, function(x) x$fit$converged, logical(1))),
    model_c_converged_all_30 = all(vapply(fits_c, function(x) x$fit$converged, logical(1)))
  )
}

coefficients <- bind_rows(coefficient_rows)
global_tests <- bind_rows(global_rows)
audit <- bind_rows(audit_rows)

publication_coefficients <- coefficients %>%
  filter(
    model %in% c("Model A: current T0 state", "Model B: current plus historical state"),
    str_detect(term, "^joint_t0|^joint_tminus4")
  ) %>%
  mutate(
    assessment = if_else(str_detect(term, "^joint_t0"), "Current T0 state", "Historical T−4 state conditional on T0"),
    state = term %>%
      str_remove("^joint_t0|^joint_tminus4") %>%
      str_replace_all("\\.", " ")
  ) %>%
  select(
    cohort, model, assessment, state, adjusted_rate_ratio_95ci,
    p_value, rate_ratio, rate_ratio_lower, rate_ratio_upper, robust_se, df, riv
  )

write_csv(
  publication_coefficients,
  file.path(root, "tables/supplementary/Supplementary_Table_10_V35_interval_censoring_coefficients.csv"),
  na = ""
)
write_csv(
  global_tests,
  file.path(root, "tables/supplementary/Supplementary_Table_11_V35_interval_censoring_global_tests.csv"),
  na = ""
)
write_csv(
  coefficients,
  file.path(root, "data/V35_interval_censoring_all_coefficients.csv"),
  na = ""
)
write_csv(
  audit,
  file.path(root, "logs/V35_interval_censoring_event_reconstruction_audit.csv"),
  na = ""
)

cox <- read_csv(file.path(root, "data/V35_core_model_coefficients.csv"), show_col_types = FALSE) %>%
  filter(
    model == "Model B: current plus historical state",
    term %in% c("joint_t0Dual high", "joint_tminus4Dual high")
  ) %>%
  transmute(
    cohort,
    assessment = if_else(str_detect(term, "joint_t0"), "Current T0 dual high", "Historical T−4 dual high"),
    analysis = "Cox model",
    estimate = hr,
    lower = hr_lower,
    upper = hr_upper
  )

cloglog_comparison <- coefficients %>%
  filter(
    model == "Model B: current plus historical state",
    term %in% c("joint_t0Dual.high", "joint_tminus4Dual.high")
  ) %>%
  transmute(
    cohort,
    assessment = if_else(str_detect(term, "joint_t0"), "Current T0 dual high", "Historical T−4 dual high"),
    analysis = "Discrete-time complementary log-log model",
    estimate = rate_ratio,
    lower = rate_ratio_lower,
    upper = rate_ratio_upper
  )

comparison <- bind_rows(cox, cloglog_comparison) %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    assessment = factor(assessment, levels = c("Historical T−4 dual high", "Current T0 dual high")),
    analysis = factor(analysis, levels = c("Cox model", "Discrete-time complementary log-log model"))
  )
write_csv(comparison, file.path(root, "data/V35_Cox_cloglog_comparison_data.csv"), na = "")

p <- ggplot(comparison, aes(estimate, assessment, colour = analysis, shape = analysis)) +
  geom_vline(xintercept = 1, colour = "grey65", linewidth = 0.35) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper), orientation = "y", width = 0,
    linewidth = 0.5, position = position_dodge(width = 0.5)
  ) +
  geom_point(size = 1.9, position = position_dodge(width = 0.5)) +
  facet_wrap(~cohort) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4)) +
  scale_colour_manual(values = c("Cox model" = "black", "Discrete-time complementary log-log model" = "#0072B2")) +
  labs(
    x = "Adjusted relative association (log scale)", y = NULL,
    colour = NULL, shape = NULL,
    title = "Sensitivity to interval-censored outcome ascertainment",
    subtitle = "Dual-high estimates from the additive current-plus-history model"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(root, "figures/supplementary/Supplementary_Figure_5_V35_Cox_cloglog_comparison.png"),
  p, width = 8.8, height = 4.6, dpi = 600, bg = "white"
)
ggsave(
  file.path(root, "figures/supplementary/Supplementary_Figure_5_V35_Cox_cloglog_comparison.pdf"),
  p, width = 8.8, height = 4.6, bg = "white"
)

stopifnot(nrow(global_tests) == 9L)
stopifnot(all(audit$all_events_reconstructed))
stopifnot(all(audit$model_a_converged_all_30))
stopifnot(all(audit$model_b_converged_all_30))
stopifnot(all(audit$model_c_converged_all_30))

message("V35 interval-censoring Model A/B/C analyses completed successfully.")
