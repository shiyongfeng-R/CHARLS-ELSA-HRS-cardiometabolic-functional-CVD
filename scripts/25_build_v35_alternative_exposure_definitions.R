#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
primary_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")
enriched_file <- file.path(root, "data/V35_enriched_classification_sensitivity_dataset.csv")
asian_bmi_file <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v31_major_revision/asian_bmi_rebuild/data/analysis_dataset_dynamic_burden.csv"
raw_bp_file <- "<LOCAL_ROOT>/charls_2/three_cohort_results_v3/data/analysis_dataset_before_exclusion.csv"

joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)

definite_burden <- function(positive, observed, total, threshold) {
  case_when(
    is.na(positive) | is.na(observed) ~ NA_integer_,
    positive >= threshold ~ 1L,
    positive + (total - observed) < threshold ~ 0L,
    TRUE ~ NA_integer_
  )
}

make_joint <- function(cm, vulnerability) {
  factor(
    case_when(
      cm == 0 & vulnerability == 0 ~ "Dual low",
      cm == 1 & vulnerability == 0 ~ "Cardiometabolic high only",
      cm == 0 & vulnerability == 1 ~ "Multidomain vulnerability high only",
      cm == 1 & vulnerability == 1 ~ "Dual high",
      TRUE ~ NA_character_
    ),
    levels = joint_levels
  )
}

case_when_any <- function(...) {
  values <- do.call(cbind, lapply(list(...), as.numeric))
  out <- rep(NA_integer_, nrow(values))
  out[rowSums(values == 1, na.rm = TRUE) > 0] <- 1L
  out[rowSums(!is.na(values)) > 0 & is.na(out)] <- 0L
  out
}

build_definition <- function(d, analysis, cm_tminus4, cm_t0, vul_tminus4, vul_t0) {
  tibble(
    analysis,
    cohort = as.character(d$cohort),
    id = as.character(d$id),
    joint_tminus4_alt = as.character(make_joint(cm_tminus4, vul_tminus4)),
    joint_t0_alt = as.character(make_joint(cm_t0, vul_t0))
  )
}

primary <- read_csv(primary_file, show_col_types = FALSE) %>%
  mutate(cohort = as.character(cohort), id = as.character(id), key = paste(cohort, id))
enriched <- read_csv(enriched_file, show_col_types = FALSE) %>%
  mutate(cohort = as.character(cohort), id = as.character(id), key = paste(cohort, id)) %>%
  filter(key %in% primary$key)

definitions <- list()

definitions[["Primary definition"]] <- tibble(
  analysis = "Primary definition",
  cohort = primary$cohort,
  id = primary$id,
  joint_tminus4_alt = as.character(primary$joint_tminus4),
  joint_t0_alt = as.character(primary$joint_t0)
)

complete <- primary %>% filter(component_complete_4of4)
definitions[["All components observed"]] <- tibble(
  analysis = "All components observed",
  cohort = complete$cohort,
  id = complete$id,
  joint_tminus4_alt = as.character(complete$joint_tminus4),
  joint_t0_alt = as.character(complete$joint_t0)
)

definitions[["Wave-specific cognitive threshold"]] <- tibble(
  analysis = "Wave-specific cognitive threshold",
  cohort = enriched$cohort,
  id = enriched$id,
  joint_tminus4_alt = as.character(enriched$wave_specific_joint_tminus4),
  joint_t0_alt = as.character(enriched$wave_specific_joint_t0)
)

definitions[["Absorbing chronic diagnosis history"]] <- tibble(
  analysis = "Absorbing chronic diagnosis history",
  cohort = enriched$cohort,
  id = enriched$id,
  joint_tminus4_alt = as.character(enriched$absorbing_joint_tminus4),
  joint_t0_alt = as.character(enriched$absorbing_joint_t0)
)

# Measured-BP-only definition, restricted to participants with all four
# cardiometabolic components observed at both assessments.
measured_cm_tminus4 <- definite_burden(
  rowSums(cbind(
    enriched$measured_high_bp_raw_tminus4, enriched$adiposity_tminus4,
    enriched$diabetes_tminus4, enriched$dyslipidemia_tminus4
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    enriched$measured_high_bp_raw_tminus4, enriched$adiposity_tminus4,
    enriched$diabetes_tminus4, enriched$dyslipidemia_tminus4
  ))), 4, 2
)
measured_cm_t0 <- definite_burden(
  rowSums(cbind(
    enriched$measured_high_bp_raw_t0, enriched$adiposity_t0,
    enriched$diabetes_t0, enriched$dyslipidemia_t0
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    enriched$measured_high_bp_raw_t0, enriched$adiposity_t0,
    enriched$diabetes_t0, enriched$dyslipidemia_t0
  ))), 4, 2
)
definitions[["Measured-BP-only cardiometabolic definition"]] <- build_definition(
  enriched, "Measured-BP-only cardiometabolic definition",
  measured_cm_tminus4, measured_cm_t0,
  enriched$vulnerability_definite_tminus4, enriched$vulnerability_definite_t0
)

# Remove one potentially overlapping physical-function component at a time.
vul_no_function_tminus4 <- definite_burden(
  rowSums(cbind(
    primary$depressive_symptoms_tminus4, primary$cognitive_impairment_tminus4,
    primary$mobility_limitation_tminus4
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    primary$depressive_symptoms_tminus4, primary$cognitive_impairment_tminus4,
    primary$mobility_limitation_tminus4
  ))), 3, 2
)
vul_no_function_t0 <- definite_burden(
  rowSums(cbind(
    primary$depressive_symptoms_t0, primary$cognitive_impairment_t0,
    primary$mobility_limitation_t0
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    primary$depressive_symptoms_t0, primary$cognitive_impairment_t0,
    primary$mobility_limitation_t0
  ))), 3, 2
)
definitions[["Vulnerability excluding functional limitation"]] <- build_definition(
  primary, "Vulnerability excluding functional limitation",
  primary$cm_definite_tminus4, primary$cm_definite_t0,
  vul_no_function_tminus4, vul_no_function_t0
)

vul_no_mobility_tminus4 <- definite_burden(
  rowSums(cbind(
    primary$functional_limitation_tminus4, primary$depressive_symptoms_tminus4,
    primary$cognitive_impairment_tminus4
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    primary$functional_limitation_tminus4, primary$depressive_symptoms_tminus4,
    primary$cognitive_impairment_tminus4
  ))), 3, 2
)
vul_no_mobility_t0 <- definite_burden(
  rowSums(cbind(
    primary$functional_limitation_t0, primary$depressive_symptoms_t0,
    primary$cognitive_impairment_t0
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    primary$functional_limitation_t0, primary$depressive_symptoms_t0,
    primary$cognitive_impairment_t0
  ))), 3, 2
)
definitions[["Vulnerability excluding mobility limitation"]] <- build_definition(
  primary, "Vulnerability excluding mobility limitation",
  primary$cm_definite_tminus4, primary$cm_definite_t0,
  vul_no_mobility_tminus4, vul_no_mobility_t0
)

# Chinese BMI >=28 kg/m2 in CHARLS; the common BMI >=30 definition is retained
# in ELSA and HRS. The alternative adiposity indicators are imported from the
# independently reconstructed anthropometric sensitivity dataset.
asian <- read_csv(asian_bmi_file, show_col_types = FALSE) %>%
  transmute(
    cohort = as.character(cohort), id = as.character(id),
    adiposity_asian_tminus4 = case_when(
      cohort == "CHARLS" ~ adiposity_w1,
      cohort == "ELSA" ~ adiposity_w4,
      cohort == "HRS" ~ adiposity_w8
    ),
    adiposity_asian_t0 = case_when(
      cohort == "CHARLS" ~ adiposity_w3,
      cohort == "ELSA" ~ adiposity_w6,
      cohort == "HRS" ~ adiposity_w10
    )
  ) %>% distinct(cohort, id, .keep_all = TRUE)
asian_joined <- primary %>% left_join(asian, by = c("cohort", "id"))
asian_cm_tminus4 <- definite_burden(
  rowSums(cbind(
    asian_joined$high_bp_domain_tminus4, asian_joined$adiposity_asian_tminus4,
    asian_joined$diabetes_tminus4, asian_joined$dyslipidemia_tminus4
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    asian_joined$high_bp_domain_tminus4, asian_joined$adiposity_asian_tminus4,
    asian_joined$diabetes_tminus4, asian_joined$dyslipidemia_tminus4
  ))), 4, 2
)
asian_cm_t0 <- definite_burden(
  rowSums(cbind(
    asian_joined$high_bp_domain_t0, asian_joined$adiposity_asian_t0,
    asian_joined$diabetes_t0, asian_joined$dyslipidemia_t0
  ), na.rm = TRUE),
  rowSums(!is.na(cbind(
    asian_joined$high_bp_domain_t0, asian_joined$adiposity_asian_t0,
    asian_joined$diabetes_t0, asian_joined$dyslipidemia_t0
  ))), 4, 2
)
definitions[["Asian BMI threshold in CHARLS"]] <- build_definition(
  asian_joined, "Asian BMI threshold in CHARLS",
  asian_cm_tminus4, asian_cm_t0,
  asian_joined$vulnerability_definite_tminus4, asian_joined$vulnerability_definite_t0
)

# Office BP >=140/90 mmHg, while retaining same-wave diagnosis/treatment data.
raw_bp <- read_csv(raw_bp_file, show_col_types = FALSE) %>%
  transmute(
    cohort = as.character(cohort), id = as.character(id),
    sbp_tminus4 = case_when(cohort == "CHARLS" ~ sbp_w1, cohort == "ELSA" ~ sbp_w4, cohort == "HRS" ~ sbp_w8),
    dbp_tminus4 = case_when(cohort == "CHARLS" ~ dbp_w1, cohort == "ELSA" ~ dbp_w4, cohort == "HRS" ~ dbp_w8),
    sbp_t0 = case_when(cohort == "CHARLS" ~ sbp_w3, cohort == "ELSA" ~ sbp_w6, cohort == "HRS" ~ sbp_w10),
    dbp_t0 = case_when(cohort == "CHARLS" ~ dbp_w3, cohort == "ELSA" ~ dbp_w6, cohort == "HRS" ~ dbp_w10)
  ) %>% distinct(cohort, id, .keep_all = TRUE)
bp140 <- enriched %>% left_join(raw_bp, by = c("cohort", "id"))
measured_140_tminus4 <- case_when(
  !is.na(bp140$sbp_tminus4) & bp140$sbp_tminus4 >= 140 ~ 1L,
  !is.na(bp140$dbp_tminus4) & bp140$dbp_tminus4 >= 90 ~ 1L,
  !is.na(bp140$sbp_tminus4) | !is.na(bp140$dbp_tminus4) ~ 0L,
  TRUE ~ NA_integer_
)
measured_140_t0 <- case_when(
  !is.na(bp140$sbp_t0) & bp140$sbp_t0 >= 140 ~ 1L,
  !is.na(bp140$dbp_t0) & bp140$dbp_t0 >= 90 ~ 1L,
  !is.na(bp140$sbp_t0) | !is.na(bp140$dbp_t0) ~ 0L,
  TRUE ~ NA_integer_
)
high_bp_140_tminus4 <- case_when_any(measured_140_tminus4, bp140$high_bp_history_raw_tminus4)
high_bp_140_t0 <- case_when_any(measured_140_t0, bp140$high_bp_history_raw_t0)
cm_140_tminus4 <- definite_burden(
  rowSums(cbind(high_bp_140_tminus4, bp140$adiposity_tminus4, bp140$diabetes_tminus4, bp140$dyslipidemia_tminus4), na.rm = TRUE),
  rowSums(!is.na(cbind(high_bp_140_tminus4, bp140$adiposity_tminus4, bp140$diabetes_tminus4, bp140$dyslipidemia_tminus4))), 4, 2
)
cm_140_t0 <- definite_burden(
  rowSums(cbind(high_bp_140_t0, bp140$adiposity_t0, bp140$diabetes_t0, bp140$dyslipidemia_t0), na.rm = TRUE),
  rowSums(!is.na(cbind(high_bp_140_t0, bp140$adiposity_t0, bp140$diabetes_t0, bp140$dyslipidemia_t0))), 4, 2
)
definitions[["Office BP threshold 140/90 mmHg"]] <- build_definition(
  bp140, "Office BP threshold 140/90 mmHg",
  cm_140_tminus4, cm_140_t0,
  bp140$vulnerability_definite_tminus4, bp140$vulnerability_definite_t0
)

for (threshold in c(1L, 3L)) {
  cm1 <- definite_burden(primary$cardiometabolic_components_tminus4, primary$cardiometabolic_observed_tminus4, 4, threshold)
  cm0 <- definite_burden(primary$cardiometabolic_components_t0, primary$cardiometabolic_observed_t0, 4, threshold)
  vul1 <- definite_burden(primary$ageing_components_tminus4, primary$ageing_observed_tminus4, 4, threshold)
  vul0 <- definite_burden(primary$ageing_components_t0, primary$ageing_observed_t0, 4, threshold)
  label <- paste0("High-burden threshold ≥", threshold, " component", ifelse(threshold > 1, "s", ""))
  definitions[[label]] <- build_definition(primary, label, cm1, cm0, vul1, vul0)
}

# Remove dyslipidaemia from the cardiometabolic construct and retain a two-of-
# three high-burden threshold.
cm_no_lipid_tminus4 <- definite_burden(
  rowSums(cbind(primary$high_bp_domain_tminus4, primary$adiposity_tminus4, primary$diabetes_tminus4), na.rm = TRUE),
  rowSums(!is.na(cbind(primary$high_bp_domain_tminus4, primary$adiposity_tminus4, primary$diabetes_tminus4))), 3, 2
)
cm_no_lipid_t0 <- definite_burden(
  rowSums(cbind(primary$high_bp_domain_t0, primary$adiposity_t0, primary$diabetes_t0), na.rm = TRUE),
  rowSums(!is.na(cbind(primary$high_bp_domain_t0, primary$adiposity_t0, primary$diabetes_t0))), 3, 2
)
definitions[["Cardiometabolic construct excluding dyslipidaemia"]] <- build_definition(
  primary, "Cardiometabolic construct excluding dyslipidaemia",
  cm_no_lipid_tminus4, cm_no_lipid_t0,
  primary$vulnerability_definite_tminus4, primary$vulnerability_definite_t0
)

alternative_long <- bind_rows(definitions) %>%
  mutate(
    classifiable = !is.na(joint_tminus4_alt) & !is.na(joint_t0_alt),
    key = paste(cohort, id)
  )

definition_audit <- alternative_long %>%
  group_by(analysis, cohort) %>%
  summarise(
    source_n = n(),
    classifiable_n = sum(classifiable),
    classifiable_percent = 100 * mean(classifiable),
    .groups = "drop"
  )

agreement <- alternative_long %>%
  filter(analysis != "Primary definition") %>%
  left_join(
    definitions[["Primary definition"]] %>%
      select(cohort, id, primary_tminus4 = joint_tminus4_alt, primary_t0 = joint_t0_alt),
    by = c("cohort", "id")
  ) %>%
  group_by(analysis, cohort) %>%
  summarise(
    jointly_classifiable_n = sum(classifiable & !is.na(primary_tminus4) & !is.na(primary_t0)),
    same_tminus4_n = sum(joint_tminus4_alt == primary_tminus4, na.rm = TRUE),
    same_t0_n = sum(joint_t0_alt == primary_t0, na.rm = TRUE),
    same_both_n = sum(joint_tminus4_alt == primary_tminus4 & joint_t0_alt == primary_t0, na.rm = TRUE),
    same_both_percent = 100 * same_both_n / jointly_classifiable_n,
    .groups = "drop"
  )

write_csv(alternative_long, file.path(root, "data/V35_alternative_joint_state_definitions_long.csv"), na = "")
write_csv(definition_audit, file.path(root, "tables/supplementary/Supplementary_Table_18_V35_alternative_definition_sample_counts.csv"), na = "")
write_csv(agreement, file.path(root, "tables/supplementary/Supplementary_Table_19_V35_alternative_definition_agreement.csv"), na = "")

stopifnot(n_distinct(alternative_long$analysis) == 12L)
stopifnot(all(definition_audit$classifiable_n > 1000))
stopifnot(nrow(primary) == 22270L)
stopifnot(!any(grepl("cholst", names(primary), ignore.case = TRUE)))
message("V35 corrected alternative exposure definitions completed successfully.")
