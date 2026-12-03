#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(mice)
  library(parallel)
  library(patchwork)
  library(readr)
  library(scales)
  library(survival)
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
bootstrap_replicates <- 500L
time_horizon <- 5

for (path in file.path(root, c("data", "tables/main", "tables/supplementary", "figures/main", "logs"))) {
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

baseline_hazard_at <- function(fit, time) {
  cumulative <- basehaz(fit, centered = FALSE)
  eligible <- cumulative$time <= time
  if (!any(eligible)) return(0)
  max(cumulative$hazard[eligible])
}

standardized_probabilities <- function(fit, standard_population, time = 5) {
  h0 <- baseline_hazard_at(fit, time)
  current <- bind_rows(lapply(joint_levels, function(state) {
    newdata <- standard_population
    newdata$joint_t0 <- factor(state, levels = joint_levels)
    lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
    tibble(
      assessment = "Current T0 state",
      state = state,
      probability = mean(1 - exp(-h0 * exp(lp)))
    )
  }))
  historical <- bind_rows(lapply(joint_levels, function(state) {
    newdata <- standard_population
    newdata$joint_tminus4 <- factor(state, levels = joint_levels)
    lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
    tibble(
      assessment = "Historical T−4 state",
      state = state,
      probability = mean(1 - exp(-h0 * exp(lp)))
    )
  }))
  bind_rows(current, historical) %>%
    group_by(assessment) %>%
    mutate(
      reference_probability = probability[state == "Dual low"],
      risk_difference = probability - reference_probability,
      risk_ratio = probability / reference_probability
    ) %>%
    ungroup()
}

formula_history <- as.formula(paste0(
  "Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ",
  paste(covariates, collapse = " + ")
))

imputations <- readRDS(imputation_file)
primary <- read_csv(primary_file, show_col_types = FALSE) %>% prepare_factors()

analyse_cohort <- function(cohort_name) {
  imp <- imputations[[cohort_name]]
  completed <- lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))

  imputation_results <- bind_rows(lapply(seq_along(completed), function(i) {
    d <- completed[[i]]
    fit <- coxph(formula_history, data = d, ties = "efron", x = TRUE, y = TRUE)
    standardized_probabilities(fit, d, time_horizon) %>% mutate(imputation = i)
  }))

  point <- imputation_results %>%
    group_by(assessment, state) %>%
    summarise(
      probability = mean(probability),
      risk_difference = mean(risk_difference),
      risk_ratio = mean(risk_ratio),
      between_imputation_sd_probability = sd(probability),
      contributing_imputations = n_distinct(imputation),
      .groups = "drop"
    )

  bootstrap <- bind_rows(lapply(seq_len(bootstrap_replicates), function(b) {
    imputation_index <- ((b - 1L) %% imp$m) + 1L
    d <- completed[[imputation_index]]
    sampled <- sample.int(nrow(d), nrow(d), replace = TRUE)
    boot_data <- d[sampled, , drop = FALSE]
    fit <- tryCatch(
      coxph(formula_history, data = boot_data, ties = "efron", x = TRUE, y = TRUE),
      error = function(e) NULL
    )
    if (is.null(fit)) return(tibble())
    standardized_probabilities(fit, boot_data, time_horizon) %>%
      mutate(replicate = b, imputation = imputation_index)
  }))

  intervals <- bootstrap %>%
    group_by(assessment, state) %>%
    summarise(
      probability_lower = quantile(probability, 0.025, na.rm = TRUE),
      probability_upper = quantile(probability, 0.975, na.rm = TRUE),
      risk_difference_lower = quantile(risk_difference, 0.025, na.rm = TRUE),
      risk_difference_upper = quantile(risk_difference, 0.975, na.rm = TRUE),
      risk_ratio_lower = quantile(risk_ratio, 0.025, na.rm = TRUE),
      risk_ratio_upper = quantile(risk_ratio, 0.975, na.rm = TRUE),
      successful_bootstrap_replicates = n_distinct(replicate),
      represented_imputations = n_distinct(imputation),
      .groups = "drop"
    )

  result <- point %>%
    left_join(intervals, by = c("assessment", "state")) %>%
    mutate(
      cohort = cohort_name,
      standardized_probability_percent = 100 * probability,
      probability_lower_percent = 100 * probability_lower,
      probability_upper_percent = 100 * probability_upper,
      risk_difference_percentage_points = 100 * risk_difference,
      risk_difference_lower_percentage_points = 100 * risk_difference_lower,
      risk_difference_upper_percentage_points = 100 * risk_difference_upper,
      probability_95ci = sprintf(
        "%.1f%% (%.1f–%.1f)",
        standardized_probability_percent, probability_lower_percent, probability_upper_percent
      ),
      risk_difference_95ci = if_else(
        state == "Dual low",
        "Reference",
        sprintf(
          "%.1f (%.1f–%.1f) percentage points",
          risk_difference_percentage_points,
          risk_difference_lower_percentage_points,
          risk_difference_upper_percentage_points
        )
      ),
      risk_ratio_95ci = if_else(
        state == "Dual low",
        "Reference",
        sprintf("%.2f (%.2f–%.2f)", risk_ratio, risk_ratio_lower, risk_ratio_upper)
      ),
      .before = 1
    )

  list(
    result = result,
    imputation_results = imputation_results %>% mutate(cohort = cohort_name, .before = 1),
    bootstrap = bootstrap %>% mutate(cohort = cohort_name, .before = 1)
  )
}

analysis_results <- parallel::mclapply(
  cohorts,
  analyse_cohort,
  mc.cores = min(length(cohorts), parallel::detectCores(logical = FALSE)),
  mc.set.seed = TRUE
)
names(analysis_results) <- cohorts

risk_table <- bind_rows(lapply(analysis_results, `[[`, "result"))
imputation_data <- bind_rows(lapply(analysis_results, `[[`, "imputation_results"))
bootstrap_data <- bind_rows(lapply(analysis_results, `[[`, "bootstrap"))

publication_table <- risk_table %>%
  select(
    cohort, assessment, state,
    probability_95ci, risk_difference_95ci, risk_ratio_95ci,
    standardized_probability_percent, probability_lower_percent, probability_upper_percent,
    risk_difference_percentage_points, risk_difference_lower_percentage_points,
    risk_difference_upper_percentage_points, risk_ratio, risk_ratio_lower, risk_ratio_upper,
    successful_bootstrap_replicates, represented_imputations
  )

write_csv(
  publication_table,
  file.path(root, "tables/main/Table_4_V35_standardized_five_year_probability_contrasts.csv"),
  na = ""
)
write_csv(
  risk_table,
  file.path(root, "data/Figure_3_V35_standardized_probability_data.csv"),
  na = ""
)
write_csv(
  imputation_data,
  file.path(root, "data/V35_standardized_probability_all_imputations.csv"),
  na = ""
)
write_csv(
  bootstrap_data,
  file.path(root, "data/V35_standardized_probability_500_bootstrap_replicates.csv"),
  na = ""
)

state_palette <- c(
  "Dual low" = "#666666",
  "Cardiometabolic high only" = "#E69F00",
  "Multidomain vulnerability high only" = "#0072B2",
  "Dual high" = "#D55E00"
)

plot_data <- risk_table %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    state = factor(state, levels = joint_levels),
    assessment = factor(assessment, levels = c("Current T0 state", "Historical T−4 state"))
  )

p_a <- plot_data %>%
  filter(assessment == "Current T0 state") %>%
  ggplot(aes(standardized_probability_percent, state, colour = state)) +
  geom_errorbar(
    aes(xmin = probability_lower_percent, xmax = probability_upper_percent),
    orientation = "y", width = 0, linewidth = 0.55
  ) +
  geom_point(size = 2.2) +
  facet_wrap(~cohort, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = state_palette) +
  scale_x_continuous(labels = label_number(suffix = "%", accuracy = 1), expand = expansion(mult = c(0.02, 0.10))) +
  labs(
    x = "Cox-derived standardized 5-year CVD event probability",
    y = NULL,
    title = "A. Current cardiometabolic–ageing state"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p_b <- plot_data %>%
  filter(state != "Dual low") %>%
  ggplot(aes(risk_difference_percentage_points, state, colour = assessment, shape = assessment)) +
  geom_vline(xintercept = 0, colour = "grey65", linewidth = 0.35) +
  geom_errorbar(
    aes(
      xmin = risk_difference_lower_percentage_points,
      xmax = risk_difference_upper_percentage_points
    ),
    orientation = "y", width = 0, linewidth = 0.5,
    position = position_dodge(width = 0.55)
  ) +
  geom_point(size = 2, position = position_dodge(width = 0.55)) +
  facet_wrap(~cohort, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c("Current T0 state" = "#D55E00", "Historical T−4 state" = "#0072B2")) +
  labs(
    x = "Difference from dual low (percentage points)",
    y = NULL,
    colour = NULL,
    shape = NULL,
    title = "B. Standardized probability differences"
  ) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

combined <- p_a / p_b +
  plot_annotation(
    title = "Current state dominates five-year cardiovascular risk; history adds cohort-specific context",
    subtitle = "Model B marginal standardization; 95% intervals from 500 resamples distributed across all 30 imputations",
    theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9))
  )

ggsave(
  file.path(root, "figures/main/Figure_3_V35_standardized_five_year_probabilities.png"),
  combined, width = 11.5, height = 8.2, dpi = 600, bg = "white"
)
ggsave(
  file.path(root, "figures/main/Figure_3_V35_standardized_five_year_probabilities.pdf"),
  combined, width = 11.5, height = 8.2, bg = "white"
)

audit <- risk_table %>%
  group_by(cohort) %>%
  summarise(
    rows = n(),
    minimum_successful_bootstrap_replicates = min(successful_bootstrap_replicates),
    minimum_represented_imputations = min(represented_imputations),
    all_probabilities_valid = all(probability >= 0 & probability <= 1),
    all_probability_intervals_valid = all(probability_lower >= 0 & probability_upper <= 1),
    .groups = "drop"
  )
write_csv(audit, file.path(root, "logs/V35_standardized_probability_bootstrap_audit.csv"), na = "")

stopifnot(nrow(risk_table) == length(cohorts) * length(joint_levels) * 2L)
stopifnot(all(audit$minimum_successful_bootstrap_replicates >= 475L))
stopifnot(all(audit$minimum_represented_imputations == 30L))
stopifnot(all(audit$all_probabilities_valid), all(audit$all_probability_intervals_valid))

message("V35 standardized five-year probability contrasts completed successfully.")
