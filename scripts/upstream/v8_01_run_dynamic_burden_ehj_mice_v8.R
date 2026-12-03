#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(readr)
  library(writexl)
  library(ggplot2)
  library(survival)
  library(broom)
  library(mice)
  library(officer)
  library(flextable)
  library(scales)
})

in_data <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v6/data/analysis_dataset_dynamic_burden_v6_simplified_covariates_no_kidney.csv"
in_flow <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v6/tables/Supplementary_Table_1_sample_flow.csv"
out_dir <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v8_ehj_mice"
dirs <- file.path(out_dir, c("scripts", "data", "tables", "figures", "logs", "word", "render_check"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

set.seed(20260623)

fmt_n_pct <- function(x) {
  n <- sum(x == 1, na.rm = TRUE)
  den <- sum(!is.na(x))
  if (den == 0) return("")
  sprintf("%s/%s (%.1f)", comma(n), comma(den), 100 * n / den)
}

fmt_mean_sd <- function(x) {
  if (all(is.na(x))) return("")
  sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

fmt_hr <- function(hr, lo, hi) {
  ifelse(is.na(hr), "", sprintf("%.2f (%.2f-%.2f)", hr, lo, hi))
}

fmt_p <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "<0.001",
    TRUE ~ sprintf("%.3f", p)
  )
}

as_missing_unknown <- function(x) {
  x <- as.character(x)
  x[x %in% c("Unknown", "", "NA", "Missing")] <- NA_character_
  x
}

baseline_joint_fun <- function(cm, ageing) {
  case_when(
    cm == 0 & ageing == 0 ~ "Dual low",
    cm == 1 & ageing == 0 ~ "Cardiometabolic high only",
    cm == 0 & ageing == 1 ~ "Ageing-related high only",
    cm == 1 & ageing == 1 ~ "Dual high",
    TRUE ~ NA_character_
  )
}

pick_by_cohort <- function(cohort, charls, elsa, hrs) {
  case_when(cohort == "CHARLS" ~ charls, cohort == "ELSA" ~ elsa, cohort == "HRS" ~ hrs, TRUE ~ NA_real_)
}

raw <- read_csv(in_data, show_col_types = FALSE)

dat <- raw %>%
  mutate(
    baseline_joint = baseline_joint_fun(cm_high_first, ageing_high_first),
    second_joint = baseline_joint_fun(cm_high_second, ageing_high_second),
    baseline_joint = factor(baseline_joint, levels = c("Dual low", "Cardiometabolic high only", "Ageing-related high only", "Dual high")),
    second_joint = factor(second_joint, levels = levels(baseline_joint)),
    total_score_first = pick_by_cohort(
      cohort,
      cardiometabolic_components_w1 + ageing_components_w1,
      cardiometabolic_components_w4 + ageing_components_w4,
      cardiometabolic_components_w8 + ageing_components_w8
    ),
    total_score_second = pick_by_cohort(
      cohort,
      cardiometabolic_components_w3 + ageing_components_w3,
      cardiometabolic_components_w6 + ageing_components_w6,
      cardiometabolic_components_w10 + ageing_components_w10
    ),
    total_score_sum = total_score_first + total_score_second,
    total_score_change = total_score_second - total_score_first,
    joint_change_group = case_when(
      baseline_joint == "Dual low" & second_joint == "Dual low" ~ "Stable dual low",
      baseline_joint == "Dual low" & second_joint != "Dual low" ~ "Progression from dual low",
      baseline_joint != "Dual low" & second_joint == "Dual low" ~ "Reversal to dual low",
      baseline_joint == "Dual high" & second_joint == "Dual high" ~ "Persistent dual high",
      TRUE ~ "Other persistent or switching high"
    ),
    joint_change_group = factor(
      joint_change_group,
      levels = c("Stable dual low", "Progression from dual low", "Reversal to dual low", "Other persistent or switching high", "Persistent dual high")
    ),
    sex = factor(as_missing_unknown(sex), levels = c("Female", "Male")),
    marital_status = factor(as_missing_unknown(marital_status), levels = c("Married or partnered", "Other marital status")),
    education = factor(as_missing_unknown(education), levels = c("Below high school", "High school", "College or above")),
    smoking = factor(as_missing_unknown(smoking), levels = c("Never smokers", "Ever smokers")),
    drinking = factor(as_missing_unknown(drinking), levels = c("Never drinkers", "Ever drinkers")),
    physical_activity = factor(as_missing_unknown(physical_activity), levels = c("Light", "Moderate", "Vigorous")),
    incident_cvd = as.integer(incident_cvd)
  ) %>%
  filter(
    !is.na(baseline_joint),
    !is.na(second_joint),
    !is.na(joint_change_group),
    !is.na(total_score_first),
    !is.na(total_score_second),
    !is.na(incident_cvd),
    !is.na(followup_years),
    followup_years > 0,
    !is.na(age),
    !is.na(sex)
  ) %>%
  group_by(cohort) %>%
  mutate(
    cumulative_burden_tertile = factor(
      ntile(total_score_sum, 3),
      levels = 1:3,
      labels = c("T1 (lowest cumulative burden)", "T2", "T3 (highest cumulative burden)")
    ),
    change_burden_tertile = factor(
      ntile(total_score_change, 3),
      levels = 1:3,
      labels = c("T1 (largest decrease or lowest change)", "T2", "T3 (largest increase)")
    )
  ) %>%
  ungroup()

write_csv(dat, file.path(out_dir, "data", "analysis_dataset_v8_ehj_mice_input.csv"), na = "")

covar_vars <- c("marital_status", "education", "smoking", "drinking", "physical_activity")
missingness <- dat %>%
  summarise(across(all_of(c("age", "sex", covar_vars)), ~sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "missing_n") %>%
  mutate(total_n = nrow(dat), missing_percent = 100 * missing_n / total_n)
write_csv(missingness, file.path(out_dir, "tables", "Supplementary_Table_1_covariate_missingness.csv"), na = "")

flow <- read_csv(in_flow, show_col_types = FALSE) %>%
  mutate(version = "v8 EHJ-style MICE analysis") %>%
  select(version, everything())
write_csv(flow, file.path(out_dir, "tables", "Supplementary_Table_2_sample_flow.csv"), na = "")
write_xlsx(list(Sample_flow = flow, Covariate_missingness = missingness), file.path(out_dir, "tables", "Supplementary_Tables_flow_missingness_v8.xlsx"))

make_mids_by_cohort <- function(d, cohort_name, m = 10, maxit = 10) {
  d0 <- d %>%
    filter(cohort == cohort_name) %>%
    select(
      id, cohort, incident_cvd, followup_years, age, sex,
      marital_status, education, smoking, drinking, physical_activity,
      baseline_joint, second_joint, joint_change_group,
      cumulative_burden_tertile, change_burden_tertile,
      total_score_first, total_score_second, total_score_sum, total_score_change
    )
  imp_vars <- c("marital_status", "education", "smoking", "drinking", "physical_activity")
  init <- mice(d0, maxit = 0, printFlag = FALSE)
  meth <- init$method
  pred <- init$predictorMatrix
  meth[] <- ""
  for (v in imp_vars) {
    if (sum(is.na(d0[[v]])) > 0) {
      nlev <- nlevels(droplevels(d0[[v]]))
      meth[[v]] <- ifelse(nlev <= 2, "logreg", "polyreg")
    }
  }
  pred[,] <- 0
  predictor_vars <- c(
    "incident_cvd", "followup_years", "age", "sex",
    "baseline_joint", "second_joint", "joint_change_group",
    "cumulative_burden_tertile", "change_burden_tertile",
    "total_score_first", "total_score_second", "total_score_sum", "total_score_change",
    imp_vars
  )
  for (v in imp_vars) {
    if (meth[[v]] != "") {
      pred[v, predictor_vars] <- 1
      pred[v, v] <- 0
      pred[v, "id"] <- 0
      pred[v, "cohort"] <- 0
    }
  }
  mice(d0, m = m, maxit = maxit, method = meth, predictorMatrix = pred, printFlag = FALSE, seed = 20260623 + match(cohort_name, c("CHARLS", "ELSA", "HRS")))
}

cohorts <- c("CHARLS", "ELSA", "HRS")
imp_list <- setNames(lapply(cohorts, function(cc) make_mids_by_cohort(dat, cc)), cohorts)
logged_events <- bind_rows(lapply(cohorts, function(cc) {
  le <- imp_list[[cc]]$loggedEvents
  if (is.null(le) || nrow(le) == 0) {
    tibble(cohort = cc, it = NA_integer_, im = NA_integer_, dep = NA_character_, meth = NA_character_, out = NA_character_)
  } else {
    as_tibble(le) %>% mutate(cohort = cc, .before = 1)
  }
}))
write_csv(logged_events, file.path(out_dir, "logs", "MICE_logged_events.csv"), na = "")

completed_first <- bind_rows(lapply(cohorts, function(cc) complete(imp_list[[cc]], 1)))
write_csv(completed_first, file.path(out_dir, "data", "analysis_dataset_v8_first_imputed_set.csv"), na = "")

fit_pooled_cox <- function(imp, exposure, adjusted = FALSE) {
  covars <- c("age", "sex", "marital_status", "education", "smoking", "drinking", "physical_activity")
  rhs <- if (adjusted) paste(c(exposure, covars), collapse = " + ") else exposure
  form <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ ", rhs))
  fits <- lapply(seq_len(imp$m), function(i) {
    dd <- complete(imp, i)
    survival::coxph(form, data = dd, ties = "efron")
  })
  pooled <- mice::pool(mice::as.mira(fits))
  summary(pooled, conf.int = TRUE, exponentiate = TRUE)
}

term_label <- function(term, exposure) {
  str_remove(term, paste0("^", exposure)) %>%
    str_replace_all("`", "") %>%
    str_trim()
}

assoc_table <- function(exposure, exposure_label) {
  out <- lapply(cohorts, function(cc) {
    dcc <- dat %>% filter(cohort == cc)
    counts <- dcc %>%
      group_by(.data[[exposure]]) %>%
      summarise(events = sum(incident_cvd == 1), n = n(), .groups = "drop") %>%
      rename(level = 1) %>%
      mutate(level = as.character(level), events_n = paste0(comma(events), "/", comma(n)))
    ref <- levels(droplevels(dcc[[exposure]]))[1]
    res1 <- fit_pooled_cox(imp_list[[cc]], exposure, adjusted = FALSE) %>%
      filter(str_starts(term, exposure)) %>%
      transmute(level = term_label(term, exposure), HR1 = fmt_hr(estimate, `2.5 %`, `97.5 %`), P1 = fmt_p(p.value))
    res2 <- fit_pooled_cox(imp_list[[cc]], exposure, adjusted = TRUE) %>%
      filter(str_starts(term, exposure)) %>%
      transmute(level = term_label(term, exposure), HR2 = fmt_hr(estimate, `2.5 %`, `97.5 %`), P2 = fmt_p(p.value))
    tibble(level = levels(droplevels(dcc[[exposure]]))) %>%
      left_join(counts, by = "level") %>%
      left_join(res1, by = "level") %>%
      left_join(res2, by = "level") %>%
      mutate(
        HR1 = if_else(level == ref, "1 (reference)", coalesce(HR1, "")),
        HR2 = if_else(level == ref, "1 (reference)", coalesce(HR2, "")),
        P1 = if_else(level == ref, "", coalesce(P1, "")),
        P2 = if_else(level == ref, "", coalesce(P2, "")),
        cohort = cc
      ) %>%
      select(cohort, level, events_n, HR1, P1, HR2, P2)
  }) %>%
    bind_rows() %>%
    mutate(exposure = exposure_label)
  out
}

main_joint_assoc <- assoc_table("joint_change_group", "Joint phenotype change")
cumulative_assoc <- assoc_table("cumulative_burden_tertile", "Cumulative burden")
change_assoc <- assoc_table("change_burden_tertile", "Change in burden score")

write_csv(main_joint_assoc, file.path(out_dir, "data", "Table_3_joint_change_pooled_mice_long.csv"), na = "")
write_csv(cumulative_assoc, file.path(out_dir, "data", "Table_4_cumulative_burden_pooled_mice_long.csv"), na = "")
write_csv(change_assoc, file.path(out_dir, "data", "Table_5_change_burden_pooled_mice_long.csv"), na = "")

wide_assoc <- function(x) {
  x %>%
    select(level, cohort, events_n, HR1, P1, HR2, P2) %>%
    pivot_wider(
      names_from = cohort,
      values_from = c(events_n, HR1, P1, HR2, P2),
      names_glue = "{cohort}_{.value}"
    )
}

table3 <- wide_assoc(main_joint_assoc) %>% rename(`Joint phenotype change` = level)
table4 <- wide_assoc(cumulative_assoc) %>% rename(`Cumulative burden` = level)
table5 <- wide_assoc(change_assoc) %>% rename(`Change in burden score` = level)

write_csv(table3, file.path(out_dir, "tables", "Table_3_joint_phenotype_change_CVD_HRs_MICE.csv"), na = "")
write_csv(table4, file.path(out_dir, "tables", "Table_4_cumulative_burden_CVD_HRs_MICE.csv"), na = "")
write_csv(table5, file.path(out_dir, "tables", "Table_5_change_burden_score_CVD_HRs_MICE.csv"), na = "")

cat_summary <- function(df, var) {
  df %>%
    group_by(cohort, baseline_joint, .data[[var]]) %>%
    summarise(n = n(), .groups = "drop_last") %>%
    mutate(den = sum(n), value = sprintf("%s/%s (%.1f)", comma(n), comma(den), 100 * n / den)) %>%
    ungroup() %>%
    transmute(cohort, baseline_joint, row = paste0(var, ": ", .data[[var]]), value)
}

cont_summary <- function(df, var, label) {
  df %>%
    group_by(cohort, baseline_joint) %>%
    summarise(value = fmt_mean_sd(.data[[var]]), .groups = "drop") %>%
    mutate(row = label)
}

n_summary <- completed_first %>%
  group_by(cohort, baseline_joint) %>%
  summarise(value = paste0(comma(n()), " (100.0)"), .groups = "drop") %>%
  mutate(row = "Number (%)")

table1_long <- bind_rows(
  n_summary,
  cont_summary(completed_first, "age", "Age, mean (SD), years"),
  cat_summary(completed_first, "sex") %>% filter(str_detect(row, "Male")),
  cat_summary(completed_first, "marital_status"),
  cat_summary(completed_first, "education"),
  cat_summary(completed_first, "smoking"),
  cat_summary(completed_first, "drinking"),
  cat_summary(completed_first, "physical_activity")
) %>%
  mutate(
    baseline_joint = as.character(baseline_joint),
    col = paste(cohort, baseline_joint, sep = " | ")
  ) %>%
  select(row, col, value)

table1 <- table1_long %>%
  pivot_wider(names_from = col, values_from = value) %>%
  arrange(match(row, c(
    "Number (%)", "Age, mean (SD), years", "sex: Male",
    "marital_status: Married or partnered", "marital_status: Other marital status",
    "education: Below high school", "education: High school", "education: College or above",
    "smoking: Never smokers", "smoking: Ever smokers",
    "drinking: Never drinkers", "drinking: Ever drinkers",
    "physical_activity: Light", "physical_activity: Moderate", "physical_activity: Vigorous"
  ))) %>%
  mutate(row = recode(row,
    "sex: Male" = "Male sex",
    "marital_status: Married or partnered" = "Married or partnered",
    "marital_status: Other marital status" = "Other marital status",
    "education: Below high school" = "Below high school education",
    "education: High school" = "High school education",
    "education: College or above" = "College or above education",
    "smoking: Never smokers" = "Never smokers",
    "smoking: Ever smokers" = "Ever smokers",
    "drinking: Never drinkers" = "Never drinkers",
    "drinking: Ever drinkers" = "Ever drinkers",
    "physical_activity: Light" = "Light physical activity",
    "physical_activity: Moderate" = "Moderate physical activity",
    "physical_activity: Vigorous" = "Vigorous physical activity"
  ))
write_csv(table1, file.path(out_dir, "tables", "Table_1_baseline_characteristics_by_cohort_and_joint_phenotype_MICE.csv"), na = "")

table2 <- dat %>%
  group_by(cohort, baseline_joint, second_joint) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(den = sum(n), value = sprintf("%s (%.1f)", comma(n), 100 * n / den)) %>%
  ungroup() %>%
  select(cohort, baseline_joint, second_joint, value) %>%
  pivot_wider(names_from = cohort, values_from = value) %>%
  arrange(baseline_joint, second_joint)
write_csv(table2, file.path(out_dir, "tables", "Table_2_joint_phenotype_change_distribution.csv"), na = "")

all_tables <- list(
  Table_1_baseline = table1,
  Table_2_change_distribution = table2,
  Table_3_joint_change_HRs = table3,
  Table_4_cumulative_burden_HRs = table4,
  Table_5_change_burden_HRs = table5,
  Supplementary_missingness = missingness,
  Supplementary_flow = flow
)
write_xlsx(all_tables, file.path(out_dir, "tables", "Dynamic_burden_EHJ_MICE_results_v8.xlsx"))

flow_plot_dat <- flow %>%
  pivot_longer(-c(version, cohort), names_to = "step", values_to = "n") %>%
  mutate(
    step = factor(step, levels = c(
      "unique_people_with_exposure_frame", "complete_cardiometabolic_transition", "complete_ageing_transition",
      "complete_both_dynamic_transitions", "age_45_or_older_at_time_zero", "cvd_free_through_time_zero",
      "followup_outcome_available", "analytic_sample"
    )),
    step_label = recode(as.character(step),
      unique_people_with_exposure_frame = "Exposure frame",
      complete_cardiometabolic_transition = "Complete cardiometabolic transition",
      complete_ageing_transition = "Complete ageing transition",
      complete_both_dynamic_transitions = "Complete dynamic burden",
      age_45_or_older_at_time_zero = "Age >=45 years",
      cvd_free_through_time_zero = "CVD-free through time zero",
      followup_outcome_available = "Follow-up outcome available",
      analytic_sample = "Analytic sample"
    )
  )
write_csv(flow_plot_dat, file.path(out_dir, "data", "Figure_1_flowchart_data.csv"), na = "")

fig1 <- flow_plot_dat %>%
  ggplot(aes(x = step, y = n, group = cohort, color = cohort)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_text(aes(label = comma(n)), vjust = -0.7, size = 2.5, show.legend = FALSE) +
  facet_wrap(~cohort, ncol = 1, scales = "free_y") +
  scale_x_discrete(labels = function(x) str_wrap(flow_plot_dat$step_label[match(x, as.character(flow_plot_dat$step))], width = 18)) +
  scale_y_continuous(labels = comma) +
  labs(x = NULL, y = "Participants, n", title = "Figure 1. Selection process of the study population") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none", strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "figures", "Figure_1_selection_process.png"), fig1, width = 9.5, height = 8, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figures", "Figure_1_selection_process.pdf"), fig1, width = 9.5, height = 8, bg = "white")

plot_forest_dat <- function(long_dat, exposure_label) {
  long_dat %>%
    filter(!str_detect(HR2, "reference"), HR2 != "") %>%
    mutate(
      hr = as.numeric(str_match(HR2, "^([0-9.]+)")[, 2]),
      lo = as.numeric(str_match(HR2, "\\(([0-9.]+)-")[, 2]),
      hi = as.numeric(str_match(HR2, "-([0-9.]+)\\)")[, 2]),
      level = factor(level, levels = rev(unique(level)))
    )
}

fig2_dat <- plot_forest_dat(main_joint_assoc, "Joint phenotype change")
write_csv(fig2_dat, file.path(out_dir, "data", "Figure_2_joint_change_forest_data.csv"), na = "")
fig2 <- fig2_dat %>%
  ggplot(aes(hr, level, xmin = lo, xmax = hi, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55") +
  geom_errorbar(orientation = "y", position = position_dodge(width = 0.45), width = 0.15) +
  geom_point(position = position_dodge(width = 0.45), size = 2) +
  scale_x_log10() +
  labs(x = "Hazard ratio for incident CVD", y = NULL, color = NULL, title = "Figure 2. Joint cardiometabolic-ageing phenotype change and incident CVD") +
  theme_classic(base_size = 9) +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "figures", "Figure_2_joint_change_CVD_forest.png"), fig2, width = 8.5, height = 5.2, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figures", "Figure_2_joint_change_CVD_forest.pdf"), fig2, width = 8.5, height = 5.2, bg = "white")

fig3_dat <- bind_rows(
  plot_forest_dat(cumulative_assoc, "Cumulative burden") %>% mutate(panel = "Cumulative burden"),
  plot_forest_dat(change_assoc, "Change in burden score") %>% mutate(panel = "Change in burden score")
)
write_csv(fig3_dat, file.path(out_dir, "data", "Figure_3_score_forest_data.csv"), na = "")
fig3 <- fig3_dat %>%
  ggplot(aes(hr, level, xmin = lo, xmax = hi, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55") +
  geom_errorbar(orientation = "y", position = position_dodge(width = 0.45), width = 0.15) +
  geom_point(position = position_dodge(width = 0.45), size = 2) +
  facet_wrap(~panel, scales = "free_y", ncol = 1) +
  scale_x_log10() +
  labs(x = "Hazard ratio for incident CVD", y = NULL, color = NULL, title = "Figure 3. Cumulative and changing burden scores and incident CVD") +
  theme_classic(base_size = 9) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "figures", "Figure_3_cumulative_change_score_CVD_forest.png"), fig3, width = 8.5, height = 6.6, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "figures", "Figure_3_cumulative_change_score_CVD_forest.pdf"), fig3, width = 8.5, height = 6.6, bg = "white")

make_ft <- function(x, font_size = 6) {
  flextable(x) %>%
    theme_booktabs() %>%
    fontsize(size = font_size, part = "all") %>%
    font(fontname = "Times New Roman", part = "all") %>%
    align(align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    autofit() %>%
    fit_to_width(max_width = 10)
}

doc <- read_docx()
doc <- body_set_default_section(
  doc,
  prop_section(page_size = page_size(orient = "landscape"), page_margins = page_mar(top = 0.5, bottom = 0.5, left = 0.5, right = 0.5))
)
doc <- body_add_par(doc, "Dynamic cardiometabolic-ageing risk burden and incident cardiovascular disease", style = "heading 1")
doc <- body_add_par(doc, "EHJ-style results package with MICE covariate imputation", style = "heading 2")
doc <- body_add_par(doc, "Primary exposure, incident CVD, follow-up time, and sufficient dynamic burden information were required for inclusion. Missing covariates were imputed within each cohort using multiple imputation by chained equations with 10 imputed datasets; Cox estimates were pooled using Rubin's rules. Kidney disease was not included in the harmonized burden definition.", style = "Normal")
doc <- body_add_par(doc, "Figure 1. Selection process of the study population", style = "heading 2")
doc <- body_add_img(doc, src = file.path(out_dir, "figures", "Figure_1_selection_process.png"), width = 7.6, height = 6.3)
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Table 1. Baseline characteristics by cohort and baseline joint phenotype", style = "heading 2")
for (cc in cohorts) {
  table1_cc <- table1 %>%
    select(row, starts_with(paste0(cc, " | "))) %>%
    rename_with(~str_remove(.x, paste0("^", cc, " \\| ")), starts_with(paste0(cc, " | "))) %>%
    rename(Variable = row)
  doc <- body_add_par(doc, paste0("Table 1", LETTERS[match(cc, cohorts)], ". ", cc), style = "heading 3")
  doc <- body_add_flextable(doc, make_ft(table1_cc, 7))
}
doc <- body_add_par(doc, "The complete 12-column Table 1 is saved in the CSV and XLSX outputs.", style = "Normal")
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Table 2. Number and percentage of changes in joint phenotype", style = "heading 2")
doc <- body_add_flextable(doc, make_ft(table2, 7))
doc <- body_add_par(doc, "Percentages are calculated within each baseline joint phenotype and cohort.", style = "Normal")
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Table 3. Association of joint phenotype changes with incident CVD", style = "heading 2")
doc <- body_add_flextable(doc, make_ft(table3, 6))
doc <- body_add_par(doc, "HR1 is unadjusted. HR2 is adjusted for age, sex, marital status, education, smoking, drinking, and physical activity after cohort-specific MICE imputation.", style = "Normal")
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Figure 2. Joint phenotype change and incident CVD", style = "heading 2")
doc <- body_add_img(doc, src = file.path(out_dir, "figures", "Figure_2_joint_change_CVD_forest.png"), width = 8.3, height = 5.1)
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Table 4. Association of cumulative burden with incident CVD", style = "heading 2")
doc <- body_add_flextable(doc, make_ft(table4, 6))
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Table 5. Association of change in burden score with incident CVD", style = "heading 2")
doc <- body_add_flextable(doc, make_ft(table5, 6))
doc <- body_add_par(doc, "Cumulative burden was defined as first-wave total score plus second-wave total score. Change in burden score was defined as second-wave total score minus first-wave total score. Tertiles were cohort-specific.", style = "Normal")
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Figure 3. Score-based sensitivity analyses", style = "heading 2")
doc <- body_add_img(doc, src = file.path(out_dir, "figures", "Figure_3_cumulative_change_score_CVD_forest.png"), width = 8.2, height = 6.3)
doc <- body_add_break(doc)
doc <- body_add_par(doc, "Supplementary Table. Covariate missingness before MICE", style = "heading 2")
doc <- body_add_flextable(doc, make_ft(missingness, 8))
print(doc, target = file.path(out_dir, "word", "Dynamic_burden_CHARLS_ELSA_HRS_V8_EHJ_MICE_results.docx"))

writeLines(c(
  "Dynamic burden v8 EHJ-style MICE results",
  paste0("Generated: ", Sys.time()),
  paste0("Analytic sample: ", comma(nrow(dat))),
  "Primary exposure/outcome/follow-up were not imputed.",
  "Covariates with missing values were imputed within cohort using MICE, m=10, maxit=10.",
  "Adjusted models included age, sex, marital status, education, smoking, drinking, and physical activity.",
  "Burden components were not adjusted for as covariates to avoid overadjustment."
), file.path(out_dir, "logs", "v8_ehj_mice_run_summary.txt"))

message("Created v8 EHJ-style MICE results at: ", out_dir)
