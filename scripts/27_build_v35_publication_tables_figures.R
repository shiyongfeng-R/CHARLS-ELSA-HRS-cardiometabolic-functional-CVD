#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(readr)
  library(scales)
  library(stringr)
  library(tidyr)
  library(writexl)
})

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)
cohort_colours <- c(CHARLS = "#0072B2", ELSA = "#009E73", HRS = "#CC79A7")
state_colours <- c(
  "Dual low" = "#666666",
  "Cardiometabolic high only" = "#E69F00",
  "Multidomain vulnerability high only" = "#0072B2",
  "Dual high" = "#D55E00"
)

dir.create(file.path(root, "figures/main"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "figures/supplementary"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "tables/main"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "tables/supplementary"), recursive = TRUE, showWarnings = FALSE)

save_both <- function(plot, stem, width, height) {
  ggsave(file.path(root, paste0(stem, ".png")), plot, width = width, height = height,
         dpi = 600, bg = "white")
  ggsave(file.path(root, paste0(stem, ".pdf")), plot, width = width, height = height,
         device = grDevices::pdf, bg = "white", useDingbats = FALSE)
}

fmt_mean <- function(x) {
  if (!any(!is.na(x))) return("")
  sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

fmt_median <- function(x) {
  if (!any(!is.na(x))) return("")
  q <- quantile(x, c(.25, .5, .75), na.rm = TRUE)
  sprintf("%.1f (%.1f-%.1f)", q[[2]], q[[1]], q[[3]])
}

fmt_level <- function(x, level) {
  denominator <- sum(!is.na(x))
  if (denominator == 0) return("")
  numerator <- sum(as.character(x) == level, na.rm = TRUE)
  sprintf("%s (%.1f)", comma(numerator), 100 * numerator / denominator)
}

fmt_binary <- function(x) {
  denominator <- sum(!is.na(x))
  if (denominator == 0) return("")
  numerator <- sum(x == 1, na.rm = TRUE)
  sprintf("%s (%.1f)", comma(numerator), 100 * numerator / denominator)
}

fmt_p <- function(x) {
  ifelse(is.na(x), "", ifelse(x < .001, "<0.001", sprintf("%.3f", x)))
}

primary <- read_csv(
  file.path(root, "data/V35_primary_definitive_classification_dataset.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    joint_t0 = factor(joint_t0, levels = joint_levels),
    joint_tminus4 = factor(joint_tminus4, levels = joint_levels)
  )

coefficients <- read_csv(
  file.path(root, "tables/main/Table_2_V35_current_and_historical_states.csv"),
  show_col_types = FALSE
)
tests <- read_csv(
  file.path(root, "tables/main/Table_3_V35_global_history_and_interaction_tests.csv"),
  show_col_types = FALSE
)
risk <- read_csv(
  file.path(root, "tables/main/Table_4_V35_standardized_five_year_probability_contrasts.csv"),
  show_col_types = FALSE
)
disposition <- read_csv(
  file.path(root, "data/V35_participant_disposition_audit_frame.csv"),
  show_col_types = FALSE
)

stopifnot(nrow(primary) == 22270L)
stopifnot(sum(primary$incident_cvd) == 4125L)
stopifnot(all(table(primary$cohort) == c(8218L, 5224L, 8828L)))

# Main Table 1: observed T0 characteristics in the corrected primary sample.
table1_rows <- list(
  c("Participants, n", sapply(cohorts, function(cc) comma(sum(primary$cohort == cc)))),
  c("Age, years, mean (SD)", sapply(cohorts, function(cc) fmt_mean(primary$age[primary$cohort == cc]))),
  c("Male sex, n (%)", sapply(cohorts, function(cc) fmt_level(primary$sex[primary$cohort == cc], "Male"))),
  c("Married or partnered, n (%)", sapply(cohorts, function(cc) fmt_level(primary$marital_status[primary$cohort == cc], "Married or partnered"))),
  c("Education: below high school, n (%)", sapply(cohorts, function(cc) fmt_level(primary$education[primary$cohort == cc], "Below high school"))),
  c("Education: high school, n (%)", sapply(cohorts, function(cc) fmt_level(primary$education[primary$cohort == cc], "High school"))),
  c("Education: college or above, n (%)", sapply(cohorts, function(cc) fmt_level(primary$education[primary$cohort == cc], "College or above"))),
  c("Ever smoker, n (%)", sapply(cohorts, function(cc) fmt_level(primary$smoking[primary$cohort == cc], "Ever smokers"))),
  c("Ever drinker, n (%)", sapply(cohorts, function(cc) fmt_level(primary$drinking[primary$cohort == cc], "Ever drinkers"))),
  c("Physical activity: light, n (%)", sapply(cohorts, function(cc) fmt_level(primary$physical_activity[primary$cohort == cc], "Light"))),
  c("Physical activity: moderate, n (%)", sapply(cohorts, function(cc) fmt_level(primary$physical_activity[primary$cohort == cc], "Moderate"))),
  c("Physical activity: vigorous, n (%)", sapply(cohorts, function(cc) fmt_level(primary$physical_activity[primary$cohort == cc], "Vigorous"))),
  c("Systolic blood pressure, mmHg, mean (SD)", sapply(cohorts, function(cc) fmt_mean(primary$sbp[primary$cohort == cc]))),
  c("Body mass index, kg/m2, mean (SD)", sapply(cohorts, function(cc) fmt_mean(primary$bmi[primary$cohort == cc]))),
  c("High blood pressure domain, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$high_bp_domain_t0[primary$cohort == cc]))),
  c("Adiposity domain, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$adiposity_t0[primary$cohort == cc]))),
  c("Diabetes domain, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$diabetes_t0[primary$cohort == cc]))),
  c("Dyslipidaemia domain, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$dyslipidemia_t0[primary$cohort == cc]))),
  c("Functional limitation, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$functional_limitation_t0[primary$cohort == cc]))),
  c("Depressive symptoms, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$depressive_symptoms_t0[primary$cohort == cc]))),
  c("Low word-recall performance, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$cognitive_impairment_t0[primary$cohort == cc]))),
  c("Mobility limitation, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$mobility_limitation_t0[primary$cohort == cc]))),
  c("Current dual-low state, n (%)", sapply(cohorts, function(cc) fmt_level(primary$joint_t0[primary$cohort == cc], "Dual low"))),
  c("Current dual-high state, n (%)", sapply(cohorts, function(cc) fmt_level(primary$joint_t0[primary$cohort == cc], "Dual high"))),
  c("Follow-up, years, median (IQR)", sapply(cohorts, function(cc) fmt_median(primary$followup_years[primary$cohort == cc]))),
  c("Incident composite CVD, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$incident_cvd[primary$cohort == cc]))),
  c("Incident heart disease, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$incident_heart[primary$cohort == cc]))),
  c("Incident stroke, n (%)", sapply(cohorts, function(cc) fmt_binary(primary$incident_stroke[primary$cohort == cc])))
)
table1 <- as_tibble(do.call(rbind, table1_rows), .name_repair = "minimal")
names(table1) <- c("Characteristic", cohorts)
write_csv(table1, file.path(root, "tables/main/Table_1_V35_cohort_characteristics.csv"), na = "")

# Main Table 2: Model B estimates and prespecified global tests.
table2_est <- coefficients %>%
  filter(str_detect(model, "Model B")) %>%
  transmute(
    section = if_else(str_detect(assessment, "Current"),
                      "Current T0 state", "Historical T-4 state, conditional on T0"),
    parameter = state,
    cohort,
    result = adjusted_hr_95ci
  ) %>%
  pivot_wider(names_from = cohort, values_from = result)

table2_tests <- tests %>%
  mutate(
    section = "Global tests",
    parameter = if_else(
      str_detect(test, "Historical"),
      "Historical T-4 state conditional on T0 (3 df)",
      "Current T0 by historical T-4 interaction (9 df)"
    ),
    result = paste0("P", if_else(p_value < .001, "<0.001", paste0("=", sprintf("%.3f", p_value))))
  ) %>%
  select(section, parameter, cohort, result) %>%
  pivot_wider(names_from = cohort, values_from = result)

table2 <- bind_rows(table2_est, table2_tests) %>%
  mutate(
    section = factor(
      section,
      levels = c("Current T0 state", "Historical T-4 state, conditional on T0", "Global tests")
    )
  ) %>%
  arrange(section) %>%
  mutate(section = as.character(section))
write_csv(table2, file.path(root, "tables/main/Table_2_V35_publication_model_results.csv"), na = "")

# Main Table 3: standardized five-year probabilities and contrasts.
table3 <- risk %>%
  transmute(
    Cohort = cohort,
    Assessment = assessment,
    State = state,
    `Standardized 5-year CVD probability, % (95% CI)` = probability_95ci,
    `Risk difference vs dual low, percentage points (95% CI)` = risk_difference_95ci,
    `Risk ratio vs dual low (95% CI)` = risk_ratio_95ci
  )
write_csv(table3, file.path(root, "tables/main/Table_3_V35_standardized_five_year_risk.csv"), na = "")

# Participant disposition ledger.
flow_ledger <- disposition %>%
  group_by(cohort) %>%
  summarise(
    `Exposure frame` = n(),
    `Definitive states at T-4 and T0` = sum(definitive_two_assessments),
    `Age 45 years or older at T0` = sum(age_eligible),
    `CVD-free through T0` = sum(cvd_free_through_t0),
    `Post-T0 outcome record and positive follow-up` = sum(positive_followup),
    `Final corrected V35 sample` = sum(final_primary),
    .groups = "drop"
  ) %>%
  pivot_longer(-cohort, names_to = "stage", values_to = "n") %>%
  group_by(cohort) %>%
  mutate(stage_order = row_number(), excluded_from_previous = lag(n) - n) %>%
  ungroup()
write_csv(
  flow_ledger,
  file.path(root, "tables/supplementary/Supplementary_Table_24_V35_participant_disposition_ledger.csv"),
  na = ""
)

# Exact 16-state counts and crude incidence rates.
counts16 <- primary %>%
  group_by(cohort, joint_tminus4, joint_t0) %>%
  summarise(
    n = n(), events = sum(incident_cvd), person_years = sum(followup_years),
    event_rate_per_1000_py = 1000 * events / person_years,
    sparse = n < 100 | events < 20,
    .groups = "drop"
  )
write_csv(
  counts16,
  file.path(root, "tables/supplementary/Supplementary_Table_25_V35_exact_16_state_counts_events.csv"),
  na = ""
)

# Main Figure 1: landmark design and participant selection.
timeline <- tribble(
  ~cohort, ~phase, ~start, ~end,
  "CHARLS", "Historical assessment", 2011, 2011,
  "CHARLS", "Landmark assessment", 2015, 2015,
  "CHARLS", "Outcome follow-up", 2018, 2020,
  "ELSA", "Historical assessment", 2008, 2008,
  "ELSA", "Landmark assessment", 2012, 2012,
  "ELSA", "Outcome follow-up", 2014, 2018,
  "HRS", "Historical assessment", 2006, 2006,
  "HRS", "Landmark assessment", 2010, 2010,
  "HRS", "Outcome follow-up", 2012, 2020
)

p1a <- ggplot(timeline, aes(y = factor(cohort, levels = rev(cohorts)))) +
  geom_segment(
    data = timeline %>% group_by(cohort) %>% summarise(start = min(start), end = max(end), .groups = "drop"),
    aes(x = start, xend = end, yend = factor(cohort, levels = rev(cohorts))),
    colour = "grey70", linewidth = .65
  ) +
  geom_segment(
    data = filter(timeline, phase == "Outcome follow-up"),
    aes(x = start, xend = end, yend = factor(cohort, levels = rev(cohorts))),
    colour = "#56B4E9", linewidth = 4, alpha = .65
  ) +
  geom_point(
    data = filter(timeline, phase != "Outcome follow-up"),
    aes(x = start, shape = phase, fill = phase), size = 3.4, colour = "black"
  ) +
  scale_shape_manual(values = c("Historical assessment" = 21, "Landmark assessment" = 22)) +
  scale_fill_manual(values = c("Historical assessment" = "white", "Landmark assessment" = "#D55E00")) +
  scale_x_continuous(breaks = seq(2006, 2020, 2)) +
  labs(x = "Calendar year", y = NULL, title = "A. Landmark design", shape = NULL, fill = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

flow_plot <- flow_ledger %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    y = 7 - stage_order,
    stage_short = recode(
      stage,
      `Exposure frame` = "Exposure frame",
      `Definitive states at T-4 and T0` = "Definitive joint states at both assessments",
      `Age 45 years or older at T0` = "Age >=45 years at T0",
      `CVD-free through T0` = "CVD-free at the landmark",
      `Post-T0 outcome record and positive follow-up` = "Post-T0 outcome and positive follow-up",
      `Final corrected V35 sample` = "Final corrected analytic sample"
    ),
    label = paste0(
      stage_short, "\nn = ", comma(n),
      if_else(
        is.na(excluded_from_previous) | excluded_from_previous == 0,
        "", paste0("\nExcluded: ", comma(excluded_from_previous))
      )
    )
  )

p1b <- ggplot(flow_plot, aes(x = cohort, y = y)) +
  geom_tile(width = .86, height = .72, fill = "white", colour = "#174A7E", linewidth = .55) +
  geom_text(aes(label = label), size = 2.45, lineheight = .93) +
  geom_segment(
    data = filter(flow_plot, stage_order < 6),
    aes(xend = cohort, yend = y - .63),
    arrow = arrow(length = unit(1.7, "mm")), linewidth = .35, colour = "grey35"
  ) +
  geom_text(
    data = tibble(cohort = factor(cohorts, levels = cohorts), y = 6.58),
    aes(label = cohort), fontface = "bold", size = 3.2
  ) +
  scale_y_continuous(limits = c(.45, 6.7), breaks = NULL) +
  labs(x = NULL, y = NULL, title = "B. Participant selection") +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

figure1 <- p1a / p1b + plot_layout(heights = c(.72, 2.55))
save_both(figure1, "figures/main/Figure_1_V35_landmark_design_and_selection", 11, 9.2)

# Main Figure 2: Model B cohort-specific current and historical estimates.
forest <- coefficients %>%
  filter(str_detect(model, "Model B")) %>%
  mutate(
    assessment_short = if_else(
      str_detect(assessment, "Current"),
      "Current T0 state", "Historical T-4 state conditional on T0"
    ),
    state = factor(state, levels = rev(joint_levels[-1])),
    cohort = factor(cohort, levels = cohorts)
  )

history_p <- tests %>%
  filter(str_detect(test, "Historical")) %>%
  transmute(
    cohort = factor(cohort, levels = cohorts),
    label = paste0("Global P", if_else(p_value < .001, "<0.001", paste0("=", sprintf("%.3f", p_value))))
  )

figure2 <- ggplot(forest, aes(x = hr, y = state, colour = assessment_short)) +
  geom_vline(xintercept = 1, colour = "grey55", linewidth = .4) +
  geom_errorbar(aes(xmin = hr_lower, xmax = hr_upper), orientation = "y", width = 0, linewidth = .6) +
  geom_point(size = 2.4) +
  facet_grid(assessment_short ~ cohort, scales = "free_y", space = "free_y") +
  geom_text(
    data = history_p %>% mutate(
      assessment_short = "Historical T-4 state conditional on T0",
      state = factor("Dual high", levels = levels(forest$state)), hr = 3.78
    ),
    aes(x = hr, y = state, label = label), inherit.aes = FALSE,
    hjust = 1, vjust = -1.65, size = 2.6
  ) +
  scale_x_log10(breaks = c(.75, 1, 1.5, 2, 3, 4), limits = c(.7, 4)) +
  scale_colour_manual(
    values = c("Current T0 state" = "#D55E00", "Historical T-4 state conditional on T0" = "#0072B2"),
    guide = "none"
  ) +
  labs(
    x = "Adjusted hazard ratio (log scale)", y = NULL,
    title = "Current state identifies risk; historical state contributes cohort-specific information",
    subtitle = "Additive Model B estimates; dual low is the reference within each assessment"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    strip.text = element_text(face = "bold", size = 8.5),
    plot.title = element_text(face = "bold"),
    panel.spacing.y = unit(1.1, "lines")
  )
save_both(figure2, "figures/main/Figure_2_V35_current_and_historical_states", 11, 7.2)

# Supplementary Figure 1: exact 16-cell crude event-rate matrix.
heatmap_data <- counts16 %>%
  mutate(
    joint_tminus4 = factor(joint_tminus4, levels = rev(joint_levels)),
    joint_t0 = factor(joint_t0, levels = joint_levels),
    label = paste0(sprintf("%.1f", event_rate_per_1000_py), "\n", events, "/", n, if_else(sparse, "*", ""))
  )
figure_s1 <- ggplot(heatmap_data, aes(x = joint_t0, y = joint_tminus4, fill = event_rate_per_1000_py)) +
  geom_tile(colour = "white", linewidth = .6) +
  geom_text(aes(label = label), size = 2.5, lineheight = .9) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C", name = "Events per\n1,000 person-years") +
  labs(
    x = "Current T0 state", y = "Historical T-4 state",
    title = "Observed cardiovascular incidence across exact joint-state histories",
    subtitle = "Cells show events per 1,000 person-years and events/participants; * indicates <20 events or <100 participants"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(), strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 32, hjust = 1)
  )
save_both(figure_s1, "figures/supplementary/Supplementary_Figure_1_V35_16_state_event_rate_heatmap", 12, 5.8)

# Supplementary Figure 2: alternative definitions.
definition_tests <- read_csv(
  file.path(root, "tables/supplementary/Supplementary_Table_20_V35_core_history_definition_sensitivities.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    analysis = str_replace_all(analysis, fixed("≥"), ">="),
    definition = fct_rev(factor(analysis, levels = unique(analysis))),
    evidence = -log10(pmax(history_p_value, 1e-12)),
    cohort = factor(cohort, levels = cohorts)
  )
figure_s2 <- ggplot(definition_tests, aes(x = evidence, y = definition, colour = cohort)) +
  geom_vline(xintercept = -log10(.05), linetype = 2, colour = "grey45") +
  geom_point(size = 2, position = position_dodge(width = .55)) +
  scale_colour_manual(values = cohort_colours) +
  labs(
    x = "Evidence for added historical state (-log10 P)", y = NULL, colour = NULL,
    title = "Robustness of the historical-state test across exposure definitions"
  ) +
  theme_classic(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_both(figure_s2, "figures/supplementary/Supplementary_Figure_2_V35_definition_sensitivity", 9.5, 7.2)

# Supplementary Figure 3: time-scale and outcome analyses.
time_tests <- read_csv(
  file.path(root, "tables/supplementary/Supplementary_Table_21_V35_core_history_time_outcome_sensitivities.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    analysis = fct_rev(factor(analysis, levels = unique(analysis))),
    evidence = -log10(pmax(history_p_value, 1e-12)),
    cohort = factor(cohort, levels = cohorts)
  )
figure_s3 <- ggplot(time_tests, aes(x = evidence, y = analysis, colour = cohort)) +
  geom_vline(xintercept = -log10(.05), linetype = 2, colour = "grey45") +
  geom_point(size = 2, position = position_dodge(width = .55)) +
  scale_colour_manual(values = cohort_colours) +
  labs(
    x = "Evidence for added historical state (-log10 P)", y = NULL, colour = NULL,
    title = "Historical-state tests across time scales, horizons, and outcomes"
  ) +
  theme_classic(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
save_both(figure_s3, "figures/supplementary/Supplementary_Figure_3_V35_time_outcome_sensitivity", 9.5, 5.8)

# Supplementary Figure 7: proportional-hazards sensitivity.
ph_stratified <- read_csv(
  file.path(root, "tables/supplementary/Supplementary_Table_16_V35_PH_stratified_sensitivity.csv"),
  show_col_types = FALSE
) %>%
  filter(state == "Dual high") %>%
  transmute(cohort, assessment, analysis = "Stratified baseline hazards", hr, lower, upper)
ph_primary <- coefficients %>%
  filter(str_detect(model, "Model B"), state == "Dual high") %>%
  transmute(cohort, assessment, analysis = "Primary Cox model", hr, lower = hr_lower, upper = hr_upper)
ph_compare <- bind_rows(ph_primary, ph_stratified) %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    assessment = if_else(str_detect(assessment, "Current"), "Current T0 dual high", "Historical T-4 dual high"),
    analysis = factor(analysis, levels = c("Primary Cox model", "Stratified baseline hazards"))
  )
write_csv(ph_compare, file.path(root, "data/Supplementary_Figure_7_V35_PH_sensitivity_data.csv"), na = "")
figure_s7 <- ggplot(ph_compare, aes(x = hr, y = cohort, colour = analysis, shape = analysis)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = .4) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0,
                position = position_dodge(width = .45)) +
  geom_point(size = 2.2, position = position_dodge(width = .45)) +
  facet_wrap(~ assessment, nrow = 1) +
  scale_colour_manual(values = c("Primary Cox model" = "#D55E00", "Stratified baseline hazards" = "#0072B2")) +
  labs(x = "Adjusted hazard ratio", y = NULL, colour = NULL, shape = NULL,
       title = "Sensitivity to sex- and smoking-stratified baseline hazards") +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
save_both(figure_s7, "figures/supplementary/Supplementary_Figure_7_V35_PH_stratified_sensitivity", 9.5, 4.7)

# Supplementary Figure 8: sex- and age-specific current dual-high estimates.
subgroups <- read_csv(
  file.path(root, "tables/supplementary/Supplementary_Table_8_V35_age_sex_subgroup_estimates.csv"),
  show_col_types = FALSE
) %>%
  filter(state == "Dual high") %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    subgroup = factor(subgroup, levels = c("Female", "Male", "45–64 years", "≥65 years")),
    analysis = recode(analysis, `Sex-specific` = "Sex", `Age-specific` = "Age")
  )
write_csv(subgroups, file.path(root, "data/Supplementary_Figure_8_V35_age_sex_subgroup_data.csv"), na = "")
figure_s8 <- ggplot(subgroups, aes(x = hr, y = subgroup, colour = cohort)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = .4) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0,
                position = position_dodge(width = .5)) +
  geom_point(size = 2.2, position = position_dodge(width = .5)) +
  facet_wrap(~ analysis, scales = "free_y") +
  scale_colour_manual(values = cohort_colours) +
  labs(x = "Adjusted hazard ratio for current dual high vs dual low", y = NULL, colour = NULL,
       title = "Exploratory sex- and age-specific associations") +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
save_both(figure_s8, "figures/supplementary/Supplementary_Figure_8_V35_age_sex_subgroups", 9.5, 5.2)

# Supplementary Figure 9: post-landmark selection weighting.
weighted <- read_csv(
  file.path(root, "tables/supplementary/Supplementary_Table_7_V35_selection_weighted_coefficients.csv"),
  show_col_types = FALSE
) %>%
  filter(state == "Dual high") %>%
  transmute(cohort, assessment, analysis = "Selection weighted", hr, lower, upper)
selection_compare <- bind_rows(
  ph_primary %>% transmute(cohort, assessment, analysis = "Primary Cox model", hr, lower, upper),
  weighted
) %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    assessment = if_else(str_detect(assessment, "Current"), "Current T0 dual high", "Historical T-4 dual high"),
    analysis = factor(analysis, levels = c("Primary Cox model", "Selection weighted"))
  )
write_csv(selection_compare, file.path(root, "data/Supplementary_Figure_9_V35_selection_weight_data.csv"), na = "")
figure_s9 <- ggplot(selection_compare, aes(x = hr, y = cohort, colour = analysis, shape = analysis)) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = .4) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0,
                position = position_dodge(width = .45)) +
  geom_point(size = 2.2, position = position_dodge(width = .45)) +
  facet_wrap(~ assessment, nrow = 1) +
  scale_colour_manual(values = c("Primary Cox model" = "#D55E00", "Selection weighted" = "#009E73")) +
  labs(x = "Adjusted hazard ratio", y = NULL, colour = NULL, shape = NULL,
       title = "Post-landmark inverse-probability weighting sensitivity") +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
save_both(figure_s9, "figures/supplementary/Supplementary_Figure_9_V35_selection_weighted_sensitivity", 9.5, 4.7)

write_xlsx(
  list(
    Table_1 = table1,
    Table_2 = table2,
    Table_3 = table3,
    Participant_disposition = flow_ledger,
    Exact_16_state_counts = counts16
  ),
  file.path(root, "tables/V35_main_tables_and_core_supporting_data.xlsx")
)

supplementary_csv <- list.files(
  file.path(root, "tables/supplementary"), pattern = "\\.csv$", full.names = TRUE
)
supplementary_sheets <- setNames(
  lapply(supplementary_csv, function(f) read_csv(f, show_col_types = FALSE)),
  make.unique(substr(tools::file_path_sans_ext(basename(supplementary_csv)), 1, 31))
)
write_xlsx(supplementary_sheets, file.path(root, "tables/V35_all_supplementary_tables.xlsx"))

message("V35 publication tables and figures completed successfully.")
