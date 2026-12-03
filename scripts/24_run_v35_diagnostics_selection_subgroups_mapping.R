#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(mice)
  library(readr)
  library(splines)
  library(stringr)
  library(survival)
  library(tidyr)
})

set.seed(20260713)

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
primary_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")
imputation_file <- file.path(root, "data/V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
selection_file <- file.path(root, "data/V35_landmark_eligible_selection_frame.csv")
cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)
covariates <- c("age", "sex", "marital_status", "education", "smoking", "drinking", "physical_activity")

for (path in file.path(root, c("data", "tables/supplementary", "logs"))) {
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
      key = paste(as.character(cohort), id),
      sex = factor(as_missing_unknown(sex), levels = c("Female", "Male")),
      marital_status = factor(as_missing_unknown(marital_status), levels = c("Married or partnered", "Other marital status")),
      education = factor(as_missing_unknown(education), levels = c("Below high school", "High school", "College or above")),
      smoking = factor(as_missing_unknown(smoking), levels = c("Never smokers", "Ever smokers")),
      drinking = factor(as_missing_unknown(drinking), levels = c("Never drinkers", "Ever drinkers")),
      physical_activity = factor(as_missing_unknown(physical_activity), levels = c("Light", "Moderate", "Vigorous")),
      joint_tminus4 = factor(as.character(joint_tminus4), levels = joint_levels),
      joint_t0 = factor(as.character(joint_t0), levels = joint_levels),
      age_group = factor(if_else(age < 65, "45–64 years", "≥65 years"), levels = c("45–64 years", "≥65 years")),
      incident_cvd = as.integer(incident_cvd)
    )
}

pool_terms <- function(fits, cohort, analysis, subgroup = "Overall") {
  pooled <- mice::pool(mice::as.mira(fits))
  summary(pooled, conf.int = TRUE, exponentiate = TRUE) %>%
    as_tibble() %>%
    filter(str_detect(term, "^joint_t0|^joint_tminus4")) %>%
    transmute(
      cohort, analysis, subgroup, term,
      assessment = if_else(str_detect(term, "^joint_t0"), "Current T0 state", "Historical T−4 state"),
      state = str_remove(term, "^joint_t0|^joint_tminus4"),
      hr = estimate,
      lower = `2.5 %`,
      upper = `97.5 %`,
      p_value = p.value,
      adjusted_hr_95ci = sprintf("%.2f (%.2f–%.2f)", hr, lower, upper)
    )
}

d1_test <- function(full_fits, reduced_fits, cohort, test) {
  z <- mice::D1(mice::as.mira(full_fits), mice::as.mira(reduced_fits))
  values <- z$result[1, ]
  tibble(
    cohort, test,
    statistic = unname(values[["F.value"]]),
    df1 = unname(values[["df1"]]),
    df2 = unname(values[["df2"]]),
    p_value = unname(values[["P(>F)"]]),
    relative_increase_variance = unname(values[["RIV"]])
  )
}

primary <- read_csv(primary_file, show_col_types = FALSE) %>% prepare_factors()
imputations <- readRDS(imputation_file)
completed <- lapply(imputations, function(imp) {
  lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))
})

rhs_model_b <- paste(c("joint_t0", "joint_tminus4", covariates), collapse = " + ")
formula_model_b <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ ", rhs_model_b))

# Proportional-hazards sensitivity: the CHARLS Schoenfeld signal arose from
# sex and smoking, not from either joint exposure block. Stratified baseline
# hazards remove proportionality assumptions for those covariates.
ph_stratified_formula <- as.formula(paste0(
  "Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + age + ",
  "marital_status + education + drinking + physical_activity + strata(sex, smoking)"
))

ph_rows <- list()
ph_diagnostic_rows <- list()
for (cc in cohorts) {
  fits <- lapply(completed[[cc]], function(z) {
    coxph(ph_stratified_formula, data = z, ties = "efron", x = TRUE, y = TRUE)
  })
  ph_rows[[cc]] <- pool_terms(fits, cc, "Sex- and smoking-stratified baseline hazards")
  ph_diagnostic_rows[[cc]] <- bind_rows(lapply(seq_along(fits), function(i) {
    table <- cox.zph(fits[[i]], transform = "km")$table %>%
      as.data.frame() %>%
      tibble::rownames_to_column("term") %>%
      as_tibble()
    table %>% transmute(cohort = cc, imputation = i, term, chisq, df, p_value = p)
  }))
}
ph_results <- bind_rows(ph_rows)
ph_diagnostics <- bind_rows(ph_diagnostic_rows) %>%
  group_by(cohort, term) %>%
  summarise(
    imputations = n(),
    median_p = median(p_value, na.rm = TRUE),
    minimum_p = min(p_value, na.rm = TRUE),
    maximum_p = max(p_value, na.rm = TRUE),
    proportion_p_below_0_05 = mean(p_value < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  ph_results,
  file.path(root, "tables/supplementary/Supplementary_Table_16_V35_PH_stratified_sensitivity.csv"),
  na = ""
)
write_csv(
  ph_diagnostics,
  file.path(root, "tables/supplementary/Supplementary_Table_17_V35_PH_stratified_diagnostics.csv"),
  na = ""
)

# Sex- and age-specific estimates plus formal pooled interaction tests.
subgroup_rows <- list()
interaction_rows <- list()
for (cc in cohorts) {
  cohort_data <- completed[[cc]]
  reduced_sex <- lapply(cohort_data, function(z) coxph(formula_model_b, data = z, ties = "efron"))
  full_sex <- lapply(cohort_data, function(z) coxph(
    Surv(followup_years, incident_cvd) ~ joint_t0 * sex + joint_tminus4 +
      age + marital_status + education + smoking + drinking + physical_activity,
    data = z, ties = "efron"
  ))
  interaction_rows[[paste(cc, "sex")]] <- d1_test(
    full_sex, reduced_sex, cc, "Current T0 state-by-sex interaction"
  )

  for (level in c("Female", "Male")) {
    fits <- lapply(cohort_data, function(z) coxph(
      Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + age +
        marital_status + education + smoking + drinking + physical_activity,
      data = filter(z, sex == level), ties = "efron"
    ))
    subgroup_rows[[paste(cc, "sex", level)]] <- pool_terms(
      fits, cc, "Sex-specific", level
    )
  }

  reduced_age <- lapply(cohort_data, function(z) coxph(
    Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + age_group +
      age + sex + marital_status + education + smoking + drinking + physical_activity,
    data = z, ties = "efron"
  ))
  full_age <- lapply(cohort_data, function(z) coxph(
    Surv(followup_years, incident_cvd) ~ joint_t0 * age_group + joint_tminus4 +
      age + sex + marital_status + education + smoking + drinking + physical_activity,
    data = z, ties = "efron"
  ))
  interaction_rows[[paste(cc, "age")]] <- d1_test(
    full_age, reduced_age, cc, "Current T0 state-by-age-group interaction"
  )

  for (level in c("45–64 years", "≥65 years")) {
    fits <- lapply(cohort_data, function(z) coxph(
      Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + age +
        sex + marital_status + education + smoking + drinking + physical_activity,
      data = filter(z, age_group == level), ties = "efron"
    ))
    subgroup_rows[[paste(cc, "age", level)]] <- pool_terms(
      fits, cc, "Age-specific", level
    )
  }
}

subgroup_results <- bind_rows(subgroup_rows)
interaction_results <- bind_rows(interaction_rows)
subgroup_counts <- bind_rows(lapply(cohorts, function(cc) {
  z <- completed[[cc]][[1]]
  bind_rows(
    z %>% count(subgroup = as.character(sex), name = "n") %>%
      mutate(events = sapply(subgroup, function(g) sum(z$incident_cvd[z$sex == g])), analysis = "Sex-specific"),
    z %>% count(subgroup = as.character(age_group), name = "n") %>%
      mutate(events = sapply(subgroup, function(g) sum(z$incident_cvd[z$age_group == g])), analysis = "Age-specific")
  ) %>% mutate(cohort = cc, .before = 1)
}))
subgroup_publication <- subgroup_results %>%
  filter(assessment == "Current T0 state") %>%
  left_join(subgroup_counts, by = c("cohort", "analysis", "subgroup")) %>%
  select(cohort, analysis, subgroup, n, events, state, adjusted_hr_95ci, p_value, hr, lower, upper)

write_csv(
  subgroup_publication,
  file.path(root, "tables/supplementary/Supplementary_Table_8_V35_age_sex_subgroup_estimates.csv"),
  na = ""
)
write_csv(
  interaction_results,
  file.path(root, "tables/supplementary/Supplementary_Table_8B_V35_age_sex_interaction_tests.csv"),
  na = ""
)
write_csv(subgroup_results, file.path(root, "data/V35_age_sex_subgroup_all_coefficients.csv"), na = "")

# Post-landmark selection model and inverse-probability weighting.
missing_level <- function(x, levels = NULL) {
  z <- as.character(x)
  z[is.na(z) | z == "" | z == "Unknown"] <- "Missing"
  if (is.null(levels)) factor(z) else factor(z, levels = c(levels, "Missing"))
}

selection <- read_csv(selection_file, show_col_types = FALSE) %>%
  mutate(
    cohort = as.character(cohort),
    id = as.character(id),
    key = paste(cohort, id),
    selected_v35 = as.integer(key %in% primary$key),
    sex = missing_level(sex, c("Female", "Male")),
    marital_status = missing_level(marital_status, c("Married or partnered", "Other marital status")),
    education = missing_level(education, c("Below high school", "High school", "College or above")),
    smoking = missing_level(smoking, c("Never smokers", "Ever smokers")),
    drinking = missing_level(drinking, c("Never drinkers", "Ever drinkers")),
    physical_activity = missing_level(physical_activity, c("Light", "Moderate", "Vigorous")),
    joint_tminus4 = missing_level(joint_tminus4, joint_levels),
    joint_t0 = missing_level(joint_t0, joint_levels)
  )

weight_rows <- list()
weight_diagnostics <- list()
for (cc in cohorts) {
  z <- selection %>% filter(cohort == cc)
  fit <- glm(
    selected_v35 ~ ns(age, 3) + sex + marital_status + education + smoking +
      drinking + physical_activity + joint_tminus4 + joint_t0,
    data = z, family = binomial()
  )
  z$selection_probability <- pmax(pmin(predict(fit, type = "response"), 1 - 1e-6), 1e-6)
  numerator <- mean(z$selected_v35)
  z$weight_untrimmed <- numerator / z$selection_probability
  trim <- quantile(z$weight_untrimmed[z$selected_v35 == 1], c(0.01, 0.99), na.rm = TRUE)
  z$selection_weight <- pmin(pmax(z$weight_untrimmed, trim[[1]]), trim[[2]])
  selected <- z %>% filter(selected_v35 == 1)
  weight_rows[[cc]] <- selected %>%
    select(cohort, id, key, selection_probability, weight_untrimmed, selection_weight)
  weight_diagnostics[[cc]] <- tibble(
    cohort = cc,
    landmark_eligible_n = nrow(z),
    selected_n = nrow(selected),
    selected_percent = 100 * nrow(selected) / nrow(z),
    probability_min = min(selected$selection_probability),
    probability_median = median(selected$selection_probability),
    probability_max = max(selected$selection_probability),
    weight_p1 = quantile(selected$selection_weight, 0.01),
    weight_median = median(selected$selection_weight),
    weight_p99 = quantile(selected$selection_weight, 0.99),
    weight_max = max(selected$selection_weight),
    effective_sample_size = sum(selected$selection_weight)^2 / sum(selected$selection_weight^2)
  )
}
weights <- bind_rows(weight_rows)
weight_diagnostics <- bind_rows(weight_diagnostics)

weighted_rows <- list()
weighted_global_rows <- list()
formula_model_a <- as.formula(paste0(
  "Surv(followup_years, incident_cvd) ~ joint_t0 + ",
  paste(covariates, collapse = " + ")
))
for (cc in cohorts) {
  weighted_completed <- lapply(completed[[cc]], function(z) {
    z %>% left_join(weights %>% filter(cohort == cc), by = c("id", "key"))
  })
  fits_a <- lapply(weighted_completed, function(z) coxph(
    formula_model_a, data = z, weights = selection_weight,
    robust = TRUE, ties = "efron"
  ))
  fits_b <- lapply(weighted_completed, function(z) coxph(
    formula_model_b, data = z, weights = selection_weight,
    robust = TRUE, ties = "efron"
  ))
  weighted_rows[[cc]] <- pool_terms(
    fits_b, cc, "Post-landmark inverse-probability weighted"
  )
  weighted_global_rows[[cc]] <- d1_test(
    fits_b, fits_a, cc, "Historical T−4 state conditional on current T0 state, weighted"
  )
}
weighted_results <- bind_rows(weighted_rows)
weighted_global <- bind_rows(weighted_global_rows)

# Standardised differences compare selected participants with the full
# landmark-eligible target, before and after weighting.
weighted_mean <- function(x, w) sum(x * w, na.rm = TRUE) / sum(w[!is.na(x)])
weighted_var <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  mu <- sum(w[ok] * x[ok]) / sum(w[ok])
  sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok])
}

balance_rows <- list()
balance_variables <- c(
  "sex", "marital_status", "education", "smoking", "drinking",
  "physical_activity", "joint_tminus4", "joint_t0"
)
for (cc in cohorts) {
  z <- selection %>% filter(cohort == cc) %>%
    left_join(weights %>% filter(cohort == cc) %>% select(key, selection_weight), by = "key")
  target_age_mean <- mean(z$age, na.rm = TRUE)
  target_age_var <- var(z$age, na.rm = TRUE)
  selected <- z %>% filter(selected_v35 == 1)
  selected_age_mean <- mean(selected$age, na.rm = TRUE)
  selected_age_var <- var(selected$age, na.rm = TRUE)
  weighted_age_mean <- weighted_mean(selected$age, selected$selection_weight)
  weighted_age_var <- weighted_var(selected$age, selected$selection_weight)
  balance_rows[[length(balance_rows) + 1]] <- tibble(
    cohort = cc, variable = "Age", level = "Continuous",
    target_value = target_age_mean,
    selected_unweighted_value = selected_age_mean,
    selected_weighted_value = weighted_age_mean,
    smd_before_weighting = (selected_age_mean - target_age_mean) /
      sqrt((selected_age_var + target_age_var) / 2),
    smd_after_weighting = (weighted_age_mean - target_age_mean) /
      sqrt((weighted_age_var + target_age_var) / 2)
  )
  for (variable in balance_variables) {
    for (level in levels(z[[variable]])) {
      target_p <- mean(z[[variable]] == level, na.rm = TRUE)
      selected_p <- mean(selected[[variable]] == level, na.rm = TRUE)
      weighted_p <- sum(selected$selection_weight * (selected[[variable]] == level)) /
        sum(selected$selection_weight)
      denom_before <- sqrt((selected_p * (1 - selected_p) + target_p * (1 - target_p)) / 2)
      denom_after <- sqrt((weighted_p * (1 - weighted_p) + target_p * (1 - target_p)) / 2)
      balance_rows[[length(balance_rows) + 1]] <- tibble(
        cohort = cc, variable, level,
        target_value = target_p,
        selected_unweighted_value = selected_p,
        selected_weighted_value = weighted_p,
        smd_before_weighting = if_else(denom_before > 0, (selected_p - target_p) / denom_before, 0),
        smd_after_weighting = if_else(denom_after > 0, (weighted_p - target_p) / denom_after, 0)
      )
    }
  }
}
balance <- bind_rows(balance_rows)

write_csv(weights, file.path(root, "data/V35_post_landmark_selection_weights.csv"), na = "")
write_csv(
  weight_diagnostics,
  file.path(root, "tables/supplementary/Supplementary_Table_6_V35_selection_weight_diagnostics.csv"),
  na = ""
)
write_csv(
  balance,
  file.path(root, "tables/supplementary/Supplementary_Table_5_V35_included_vs_eligible_balance.csv"),
  na = ""
)
write_csv(
  weighted_results,
  file.path(root, "tables/supplementary/Supplementary_Table_7_V35_selection_weighted_coefficients.csv"),
  na = ""
)
write_csv(
  weighted_global,
  file.path(root, "tables/supplementary/Supplementary_Table_7B_V35_selection_weighted_global_tests.csv"),
  na = ""
)

# Raw-variable mapping is deliberately explicit. In particular, HRS cholst
# is documented as a test-receipt item and excluded from dyslipidaemia.
mapping <- tribble(
  ~section, ~domain_or_variable, ~operational_definition, ~CHARLS_raw_fields, ~ELSA_raw_fields, ~HRS_raw_fields, ~threshold_or_recoding, ~missing_and_QC,
  "Study design", "Participant identifier", "Unique respondent identifier", "ID", "idauniqc", "hhidpn", "Character identifier", "Duplicate cohort-wave records collapsed to the first non-missing harmonised value",
  "Study design", "Exposure assessments", "Two assessments approximately four years apart", "waves 1 and 3 (2011, 2015)", "waves 4 and 6 (2008, 2012)", "waves 8 and 10 (2006, 2010)", "Second assessment defined T0", "Both joint states had to be definitively classifiable",
  "Cardiometabolic", "High blood pressure", "Measured high BP or reported diagnosis/treatment", "systo, diasto, hibpe, rxhibp", "systo, diasto, hibpe, rxhibp", "systo/bpsys, diasto/bpdia, hibpe, rxhibp", "SBP ≥130 mmHg, DBP ≥80 mmHg, diagnosis, or antihypertensive use", "SBP outside 70–250 and DBP outside 40–150 mmHg set missing",
  "Cardiometabolic", "Adiposity", "Cleaned or recalculated body mass index", "mheight, mweight, bmi", "mheight, mweight, mbmi", "mheight/height, mweight/weight, mbmi/pmbmi/bmi", "BMI ≥30 kg/m² in the primary analysis; BMI ≥28 kg/m² in CHARLS sensitivity", "Height interpreted as m/cm/inches; weight as kg/lb; BMI outside 10–80 kg/m² set missing",
  "Cardiometabolic", "Diabetes", "Reported physician diagnosis; treatment history used in absorbing-history sensitivity", "diabe; rxdiab/rxdiabi", "diabe/radiagdiab; rxdiab/rxdiabi/rxdiabo", "diabe/radiagdiab; rxdiab/rxdiabi/rxdiabo", "Binary ever-diagnosed status at each assessment", "Not replaced by non-harmonised glucose or HbA1c biomarkers",
  "Cardiometabolic", "Dyslipidaemia", "Reported dyslipidaemia/high cholesterol or lipid-lowering treatment", "dyslipe, rxdyslip", "hchole, rxhchol", "hchole, rxhchol", "Binary diagnosis/treatment status", "HRS cholst (receipt of cholesterol testing) explicitly excluded after source-label audit",
  "Vulnerability", "Functional limitation", "Any ADL or IADL limitation", "adlab_c, iadl", "adltot6, iadltot2_e", "adl6a, iadl5a", "Any count >0", "Unknown if both ADL and IADL summaries missing",
  "Vulnerability", "Depressive symptoms", "Harmonised depressive indicator or cohort CESD threshold", "cesd10", "depressive, cesd", "depressive, cesd", "CESD-10 ≥10 in CHARLS; harmonised binary/CESD ≥4 where applicable", "No cross-cohort score standardisation beyond prespecified thresholds",
  "Vulnerability", "Low recall performance", "Total immediate plus delayed word recall", "tr20", "tr20", "tr20", "Fixed T−4 cohort 25th percentile: CHARLS ≤5, ELSA ≤8, HRS ≤7", "Threshold derived in full exposure frame and carried unchanged to T0",
  "Vulnerability", "Mobility limitation", "Any reported difficulty in cohort-available walking/running/chair-rise item", "walk100a, walk1kma, chaira", "walk100a, walkra, chaira", "walkra, walk1a, walksa, chaira", "Any available item positive", "Unknown only when all harmonised items missing",
  "Composite", "Burden classification", "Four domains in each construct; high if ≥2", "Derived", "Derived", "Derived", "0–1 low; ≥2 high", "Bounds classification: missing components could not change the assigned low/high category",
  "Composite", "Joint state", "Cross-classification of cardiometabolic and multidomain vulnerability burden", "Derived", "Derived", "Derived", "Dual low; cardiometabolic high only; vulnerability high only; dual high", "Exposure states were not imputed",
  "Outcome", "Incident cardiovascular disease", "First post-T0 report of physician-diagnosed heart disease or stroke", "hearte, stroke", "hearte, stroke", "hearte, stroke", "Composite primary outcome; components secondary", "Participants with either diagnosis through T0 excluded; onset interval-censored between interviews",
  "Covariate", "Age and sex", "T0 age and sex", "age, ragender", "agey, ragender", "ragey_e/ragey_m/ragey_b, ragender", "Age continuous; sex female/male", "Age and sex not imputed",
  "Covariate", "Marital status", "Married/partnered versus other", "marry", "mstath", "mstath", "Codes 1–3 versus 4–8 in harmonised source", "Missing imputed within cohort",
  "Covariate", "Education", "Three-level educational attainment", "raeducl", "raeducl/raeduc_e", "raeducl", "Below high school; high school; college or above", "Missing imputed within cohort",
  "Covariate", "Smoking", "Never versus ever smoking", "smokev, smoken", "smokev, smoken", "smokev, smoken", "Ever if former or current smoking reported", "Missing imputed within cohort",
  "Covariate", "Drinking", "Never versus ever drinking", "drinkev, drinkl", "drink, drinkd_e/drinkwn_e/drinkn_e", "drink, drinkd", "Ever if current, previous, or positive-frequency drinking reported", "Missing imputed within cohort",
  "Covariate", "Physical activity", "Highest reported intensity", "vgactx_c/mdactx_c/ltactx_c; binary activity items", "vgactx_e/mdactx_e/ltactx_e", "vgactx/mdactx/ltactx", "Light, moderate, or vigorous", "Missing imputed within cohort"
)

cleaning_rules <- tribble(
  ~variable_or_stage, ~rule, ~reason, ~analysis_consequence,
  "Height", "Values 1.20–2.20 interpreted as metres; 120–220 as centimetres; 47–87 as inches", "Resolve cohort-specific unit scales", "Converted to metres; other values set missing",
  "Weight", "Values 25–250 interpreted as kilograms; 55–550 as pounds when not already plausible kg", "Resolve unit scales", "Converted to kilograms; other values set missing",
  "BMI", "Recalculate from cleaned height and weight where possible; accept raw BMI only within 10–80 kg/m²", "Prevent implausible unit-driven BMI", "Primary adiposity threshold 30 kg/m²; CHARLS sensitivity 28 kg/m²",
  "Blood pressure", "SBP outside 70–250 or DBP outside 40–150 mmHg set missing", "Remove physiologically implausible measurements", "Diagnosis/treatment could still establish the BP domain",
  "HRS cholesterol testing", "cholst excluded because its source label denotes receipt of cholesterol testing", "Testing is not a diagnosis", "One HRS participant became exposure-ambiguous and was excluded; joint states were rebuilt",
  "Exposure components", "No imputation; lower/upper bounds used to assign low/high only when missing components could not change classification", "Avoid model-based exposure reconstruction", "Ambiguous joint states excluded from primary analysis",
  "Outcome and follow-up", "No imputation; positive follow-up and a post-T0 outcome record required", "Preserve observed endpoint chronology", "Landmark estimand conditional on post-T0 observation",
  "Adjustment covariates", "30 cohort-specific MICE datasets, 20 iterations, including outcome and Nelson–Aalen hazard", "Reduce complete-case selection and retain outcome associations", "Rubin-pooled coefficients and multivariable D1 tests"
)

write_csv(
  mapping,
  file.path(root, "tables/supplementary/Supplementary_Table_1_V35_variable_mapping.csv"),
  na = ""
)
write_csv(
  cleaning_rules,
  file.path(root, "tables/supplementary/Supplementary_Table_4_V35_data_cleaning_rules.csv"),
  na = ""
)

audit <- tibble(
  check = c(
    "Primary rows", "Primary CVD events", "MICE datasets per cohort",
    "MICE iterations", "Selection-frame rows", "Selected rows from selection frame",
    "Maximum absolute SMD before weighting", "Maximum absolute SMD after weighting",
    "All stratified PH fits represented", "All subgroup interaction tests represented"
  ),
  value = c(
    nrow(primary), sum(primary$incident_cvd),
    min(vapply(imputations, function(x) x$m, numeric(1))),
    min(vapply(imputations, function(x) x$iteration, numeric(1))),
    nrow(selection), sum(selection$selected_v35),
    max(abs(balance$smd_before_weighting), na.rm = TRUE),
    max(abs(balance$smd_after_weighting), na.rm = TRUE),
    nrow(ph_results), nrow(interaction_results)
  )
)
write_csv(audit, file.path(root, "logs/V35_diagnostics_selection_mapping_audit.csv"), na = "")

stopifnot(nrow(primary) == 22270L, sum(primary$incident_cvd) == 4125L)
stopifnot(sum(selection$selected_v35) == 22270L)
stopifnot(nrow(interaction_results) == 6L)
stopifnot(all(weight_diagnostics$effective_sample_size > 0.8 * weight_diagnostics$selected_n))
stopifnot(all(is.finite(weighted_results$hr)))

message("V35 PH, subgroup, selection-bias, harmonisation, and cleaning analyses completed successfully.")
