#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  # <LOCAL_HARMONIZED_DATA_LOADER>: load locally prepared harmonized data
  # harmonized analysis files prepared locally from the public H-CHARLS, Harmonized ELSA and RAND/H-HRS releases
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(forcats)
  library(haven)
})

set.seed(20260712)

root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v34_ehj_statistical_reconstruction"
input_final <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v8_ehj_mice/data/analysis_dataset_v8_ehj_mice_input.csv"
input_pre <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v6/data/analysis_dataset_before_exclusion.csv"

dirs <- file.path(root, c("scripts", "data", "tables/main", "tables/supplementary", "figures/main", "figures/supplementary", "logs", "word", "render_check"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

log_path <- file.path(root, "logs/V34_data_reconstruction_and_disposition_log.txt")
sink(log_path, split = TRUE)
on.exit(sink(), add = TRUE)

cat("V34 statistical reconstruction: data preparation and participant disposition\n")
cat("Run time:", format(Sys.time()), "\n\n")

cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c("Dual low", "Cardiometabolic high only", "Multidomain vulnerability high only", "Dual high")
transition_levels <- c(
  "Stable dual low",
  "Transition from dual low",
  "Transition to dual low",
  "Other persistent or switching high",
  "Persistent dual high"
)

write_out <- function(x, path) {
  write_csv(x, path, na = "")
  cat("Created:", path, "\n")
}

to_num <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

as_binary <- function(x) {
  z <- to_num(x)
  case_when(z == 1 ~ 1L, z == 0 ~ 0L, TRUE ~ NA_integer_)
}

case_when_any <- function(...) {
  values <- list(...)
  m <- do.call(cbind, lapply(values, as.integer))
  out <- rep(NA_integer_, nrow(m))
  out[rowSums(m == 1L, na.rm = TRUE) > 0] <- 1L
  out[rowSums(!is.na(m)) > 0 & is.na(out)] <- 0L
  out
}

first_nonmissing <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) return(x[[1]])
  y[[1]]
}

first_present <- function(dat, candidates) {
  hit <- candidates[candidates %in% names(dat)]
  if (length(hit) == 0) return(NA_character_)
  nonmissing <- vapply(hit, function(v) sum(!is.na(to_num(dat[[v]]))), numeric(1))
  hit[[which.max(nonmissing)]]
}

pull_num <- function(dat, candidates) {
  v <- first_present(dat, candidates)
  if (is.na(v)) rep(NA_real_, nrow(dat)) else to_num(dat[[v]])
}

pull_binary <- function(dat, candidates) {
  v <- first_present(dat, candidates)
  if (is.na(v)) rep(NA_integer_, nrow(dat)) else as_binary(dat[[v]])
}

definite_burden <- function(positive, observed, total = 4L, threshold = 2L) {
  positive <- as.numeric(positive)
  observed <- as.numeric(observed)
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

make_transition_group <- function(first, second) {
  factor(
    case_when(
      first == "Dual low" & second == "Dual low" ~ "Stable dual low",
      first == "Dual low" & second != "Dual low" ~ "Transition from dual low",
      first != "Dual low" & second == "Dual low" ~ "Transition to dual low",
      first == "Dual high" & second == "Dual high" ~ "Persistent dual high",
      !is.na(first) & !is.na(second) ~ "Other persistent or switching high",
      TRUE ~ NA_character_
    ),
    levels = transition_levels
  )
}

canonicalise_waves <- function(d) {
  map <- list(
    tminus4 = c(CHARLS = "w1", ELSA = "w4", HRS = "w8"),
    t0 = c(CHARLS = "w3", ELSA = "w6", HRS = "w10")
  )
  stems <- c(
    "high_bp_domain", "adiposity", "diabetes", "dyslipidemia",
    "functional_limitation", "depressive_symptoms", "cognitive_impairment", "mobility_limitation",
    "cardiometabolic_components", "cardiometabolic_observed", "cardiometabolic_high",
    "ageing_components", "ageing_observed", "ageing_high"
  )
  for (time in names(map)) {
    for (stem in stems) {
      out_name <- paste0(stem, "_", time)
      d[[out_name]] <- NA_real_
      for (cc in cohorts) {
        source_name <- paste0(stem, "_", map[[time]][[cc]])
        if (source_name %in% names(d)) {
          idx <- d$cohort == cc
          d[[out_name]][idx] <- d[[source_name]][idx]
        }
      }
    }
  }
  d
}

derive_primary_states <- function(d) {
  d %>%
    mutate(
      cm_definite_tminus4 = definite_burden(cardiometabolic_components_tminus4, cardiometabolic_observed_tminus4),
      cm_definite_t0 = definite_burden(cardiometabolic_components_t0, cardiometabolic_observed_t0),
      vulnerability_definite_tminus4 = definite_burden(ageing_components_tminus4, ageing_observed_tminus4),
      vulnerability_definite_t0 = definite_burden(ageing_components_t0, ageing_observed_t0),
      cm_ambiguous_tminus4 = is.na(cm_definite_tminus4) & !is.na(cardiometabolic_components_tminus4),
      cm_ambiguous_t0 = is.na(cm_definite_t0) & !is.na(cardiometabolic_components_t0),
      vulnerability_ambiguous_tminus4 = is.na(vulnerability_definite_tminus4) & !is.na(ageing_components_tminus4),
      vulnerability_ambiguous_t0 = is.na(vulnerability_definite_t0) & !is.na(ageing_components_t0),
      joint_tminus4 = make_joint(cm_definite_tminus4, vulnerability_definite_tminus4),
      joint_t0 = make_joint(cm_definite_t0, vulnerability_definite_t0),
      exact_transition = factor(
        if_else(!is.na(joint_tminus4) & !is.na(joint_t0), paste0(as.character(joint_tminus4), " to ", str_to_lower(as.character(joint_t0))), NA_character_)
      ),
      transition_group = make_transition_group(joint_tminus4, joint_t0),
      component_complete_4of4 = cardiometabolic_observed_tminus4 == 4 & cardiometabolic_observed_t0 == 4 &
        ageing_observed_tminus4 == 4 & ageing_observed_t0 == 4
    )
}

raw_configs <- list(
  CHARLS = list(data = `<LOCAL_HARMONIZED_CHARLS>`, id = "ID", waves = c(1L, 3L)),
  ELSA = list(data = `<LOCAL_HARMONIZED_ELSA>`, id = "idauniqc", waves = c(4L, 6L)),
  HRS = list(data = `<LOCAL_HARMONIZED_HRS>`, id = "hhidpn", waves = c(8L, 10L))
)

extract_raw_validation <- function(cohort_name, cfg, ids) {
  dat <- cfg$data
  id_var <- cfg$id
  wave <- to_num(dat$wave)
  id <- as.character(dat[[id_var]])
  keep <- wave %in% cfg$waves & id %in% ids
  dat <- dat[keep, , drop = FALSE]
  wave <- wave[keep]
  id <- id[keep]

  # Total immediate plus delayed word recall (0-20) is present at both
  # exposure assessments in all three harmonised cohorts. Using the same raw
  # test at T-4 and T0 avoids wave-specific orientation ceilings in ELSA.
  cognition_score <- pull_num(dat, c("tr20"))
  sbp <- pull_num(dat, c("systo", "bpsys"))
  dbp <- pull_num(dat, c("diasto", "bpdia"))
  sbp[!is.na(sbp) & (sbp < 70 | sbp > 250)] <- NA_real_
  dbp[!is.na(dbp) & (dbp < 40 | dbp > 150)] <- NA_real_
  measured_high_bp <- ifelse(!is.na(sbp) & !is.na(dbp), as.integer(sbp >= 130 | dbp >= 80), NA_integer_)

  tibble(
    cohort = cohort_name,
    id = id,
    wave = as.integer(wave),
    exposure_time = if_else(wave == cfg$waves[[1]], "tminus4", "t0"),
    cognition_score = cognition_score,
    cognition_source = "total word recall (0-20)",
    measured_high_bp_raw = measured_high_bp,
    high_bp_history_raw = case_when_any(
      pull_binary(dat, c("hibpe")),
      pull_binary(dat, c("rxhibp"))
    ),
    diabetes_history_raw = case_when_any(
      pull_binary(dat, c("diabe", "radiagdiab")),
      pull_binary(dat, c("rxdiab", "rxdiabi", "rxdiabo"))
    ),
    dyslipidemia_history_raw = case_when_any(
      pull_binary(dat, c("dyslipe")),
      pull_binary(dat, c("hchole")),
      pull_binary(dat, c("cholst")),
      pull_binary(dat, c("rxdyslip")),
      pull_binary(dat, c("rxhchol"))
    )
  ) %>%
    group_by(cohort, id, exposure_time) %>%
    summarise(
      across(c(cognition_score, measured_high_bp_raw, high_bp_history_raw, diabetes_history_raw, dyslipidemia_history_raw), first_nonmissing),
      cognition_source = first(cognition_source),
      .groups = "drop"
    )
}

final_base <- read_csv(input_final, show_col_types = FALSE) %>% canonicalise_waves()
pre_base <- read_csv(input_pre, show_col_types = FALSE) %>% canonicalise_waves()

# Fixed T-4 cognitive thresholds are derived in the full exposure frame, not
# in the selected outcome sample, and then carried unchanged to T0.
raw_validation_long <- bind_rows(lapply(cohorts, function(cc) {
  ids <- unique(c(pre_base$id[pre_base$cohort == cc], final_base$id[final_base$cohort == cc]))
  extract_raw_validation(cc, raw_configs[[cc]], ids)
}))

pre_ids <- pre_base %>% distinct(cohort, id)
cognition_cutoffs <- raw_validation_long %>%
  semi_join(pre_ids, by = c("cohort", "id")) %>%
  filter(exposure_time == "tminus4") %>%
  group_by(cohort, cognition_source) %>%
  summarise(
    threshold_derivation_frame = "Full exposure frame",
    nonmissing_baseline_cognition = sum(!is.na(cognition_score)),
    fixed_baseline_25th_percentile = quantile(cognition_score, 0.25, na.rm = TRUE, names = FALSE),
    .groups = "drop"
  )

wave_cutoffs <- raw_validation_long %>%
  semi_join(pre_ids, by = c("cohort", "id")) %>%
  group_by(cohort, exposure_time) %>%
  summarise(wave_specific_25th_percentile = quantile(cognition_score, 0.25, na.rm = TRUE, names = FALSE), .groups = "drop")

raw_validation_long <- raw_validation_long %>%
  left_join(cognition_cutoffs %>% select(cohort, fixed_baseline_25th_percentile), by = "cohort") %>%
  left_join(wave_cutoffs, by = c("cohort", "exposure_time")) %>%
  mutate(
    cognitive_impairment_fixed = case_when(
      is.na(cognition_score) ~ NA_integer_,
      cognition_score <= fixed_baseline_25th_percentile ~ 1L,
      TRUE ~ 0L
    ),
    cognitive_impairment_wave_specific = case_when(
      is.na(cognition_score) ~ NA_integer_,
      cognition_score <= wave_specific_25th_percentile ~ 1L,
      TRUE ~ 0L
    )
  )

write_out(cognition_cutoffs, file.path(root, "tables/supplementary/Supplementary_Table_V33_fixed_cognition_cutoffs.csv"))
write_out(raw_validation_long, file.path(root, "data/V33_raw_cognition_chronic_history_validation_long.csv"))

raw_validation_wide <- raw_validation_long %>%
  select(-cognition_source, -fixed_baseline_25th_percentile, -wave_specific_25th_percentile) %>%
  pivot_wider(
    names_from = exposure_time,
    values_from = c(
      cognition_score, cognitive_impairment_fixed, cognitive_impairment_wave_specific,
      measured_high_bp_raw, high_bp_history_raw, diabetes_history_raw, dyslipidemia_history_raw
    )
  )

replace_cognition <- function(d) {
  d %>%
    rename(
      cognitive_impairment_original_tminus4 = cognitive_impairment_tminus4,
      cognitive_impairment_original_t0 = cognitive_impairment_t0
    ) %>%
    left_join(raw_validation_wide, by = c("cohort", "id")) %>%
    mutate(
      cognitive_impairment_tminus4 = cognitive_impairment_fixed_tminus4,
      cognitive_impairment_t0 = cognitive_impairment_fixed_t0,
      ageing_components_tminus4 = rowSums(cbind(functional_limitation_tminus4, depressive_symptoms_tminus4, cognitive_impairment_tminus4, mobility_limitation_tminus4), na.rm = TRUE),
      ageing_observed_tminus4 = rowSums(!is.na(cbind(functional_limitation_tminus4, depressive_symptoms_tminus4, cognitive_impairment_tminus4, mobility_limitation_tminus4))),
      ageing_components_t0 = rowSums(cbind(functional_limitation_t0, depressive_symptoms_t0, cognitive_impairment_t0, mobility_limitation_t0), na.rm = TRUE),
      ageing_observed_t0 = rowSums(!is.na(cbind(functional_limitation_t0, depressive_symptoms_t0, cognitive_impairment_t0, mobility_limitation_t0))),
      ageing_high_tminus4 = definite_burden(ageing_components_tminus4, ageing_observed_tminus4),
      ageing_high_t0 = definite_burden(ageing_components_t0, ageing_observed_t0)
    )
}

final_raw <- final_base %>% replace_cognition() %>% derive_primary_states()
pre_raw <- pre_base %>% replace_cognition() %>% derive_primary_states()

analysis_frame <- pre_raw %>%
  filter(
    !is.na(age), age >= 45,
    prevalent_cvd_through_t0 == 0,
    any_followup_outcome == 1,
    !is.na(followup_years), followup_years > 0,
    !is.na(sex), !as.character(sex) %in% c("", "Unknown", "Missing")
  )

primary <- analysis_frame %>%
  filter(!is.na(joint_tminus4), !is.na(joint_t0), !is.na(transition_group)) %>%
  mutate(
    cohort = factor(cohort, levels = cohorts),
    incident_cvd = as.integer(incident_cvd),
    incident_heart = as.integer(incident_heart),
    incident_stroke = as.integer(incident_stroke)
  )

complete_4of4 <- primary %>% filter(component_complete_4of4)

cat("Legacy V8 final sample:", nrow(final_raw), "events:", sum(final_raw$incident_cvd), "\n")
cat("Reconstructed eligible outcome frame:", nrow(analysis_frame), "events:", sum(analysis_frame$incident_cvd), "\n")
cat("Definitively classified primary sample:", nrow(primary), "events:", sum(primary$incident_cvd), "\n")
cat("Complete 4/4 sensitivity sample:", nrow(complete_4of4), "events:", sum(complete_4of4$incident_cvd), "\n\n")

write_out(primary, file.path(root, "data/V34_primary_definitive_classification_dataset.csv"))
write_out(complete_4of4, file.path(root, "data/V34_complete_4of4_sensitivity_dataset.csv"))

# A single participant-disposition ledger uses the corrected fixed-cognition
# exposure definition at every stage. This replaces the V33 flow table, which
# mixed a pre-correction exposure frame with the final corrected sample.
primary_keys <- paste(as.character(primary$cohort), primary$id)
disposition_frame <- pre_raw %>%
  mutate(
    key = paste(cohort, id),
    definitive_two_assessments = !is.na(joint_tminus4) & !is.na(joint_t0),
    age_eligible = definitive_two_assessments & !is.na(age) & age >= 45,
    cvd_free_through_t0 = age_eligible & prevalent_cvd_through_t0 == 0,
    outcome_record_available = cvd_free_through_t0 & any_followup_outcome == 1,
    positive_followup = outcome_record_available & !is.na(followup_years) & followup_years > 0,
    sex_available = positive_followup & !is.na(sex) & !as.character(sex) %in% c("", "Unknown", "Missing"),
    final_primary = key %in% primary_keys
  )

disposition_ledger <- disposition_frame %>%
  group_by(cohort) %>%
  summarise(
    `Exposure-frame participants` = n(),
    `Definitively classifiable at T−4 and T0` = sum(definitive_two_assessments),
    `Age ≥45 years at T0` = sum(age_eligible),
    `CVD-free through T0` = sum(cvd_free_through_t0),
    `At least one post-T0 outcome record` = sum(outcome_record_available, na.rm = TRUE),
    `Positive analysable follow-up time` = sum(positive_followup, na.rm = TRUE),
    `Required age and sex available` = sum(sex_available, na.rm = TRUE),
    `Final V34 primary analytic sample` = sum(final_primary, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(-cohort, names_to = "stage", values_to = "n") %>%
  group_by(cohort) %>%
  mutate(
    stage_order = row_number(),
    excluded_since_previous = lag(n) - n
  ) %>%
  ungroup()

disposition_audit <- disposition_frame %>%
  transmute(
    cohort, id, key, definitive_two_assessments, age_eligible,
    cvd_free_through_t0, outcome_record_available, positive_followup,
    sex_available, final_primary, age, sex, prevalent_cvd_through_t0,
    any_followup_outcome, followup_years, joint_tminus4, joint_t0,
    cm_ambiguous_tminus4, cm_ambiguous_t0,
    vulnerability_ambiguous_tminus4, vulnerability_ambiguous_t0
  )

write_out(
  disposition_ledger,
  file.path(root, "tables/supplementary/Supplementary_Table_V34_participant_disposition_ledger.csv")
)
write_out(
  disposition_audit,
  file.path(root, "data/V34_participant_disposition_audit_frame.csv")
)

ambiguity <- analysis_frame %>%
  group_by(cohort) %>%
  summarise(
    n = n(),
    events = sum(incident_cvd),
    cm_ambiguous_tminus4_n = sum(cm_ambiguous_tminus4),
    cm_ambiguous_tminus4_events = sum(incident_cvd[cm_ambiguous_tminus4]),
    cm_ambiguous_t0_n = sum(cm_ambiguous_t0),
    cm_ambiguous_t0_events = sum(incident_cvd[cm_ambiguous_t0]),
    vulnerability_ambiguous_tminus4_n = sum(vulnerability_ambiguous_tminus4),
    vulnerability_ambiguous_tminus4_events = sum(incident_cvd[vulnerability_ambiguous_tminus4]),
    vulnerability_ambiguous_t0_n = sum(vulnerability_ambiguous_t0),
    vulnerability_ambiguous_t0_events = sum(incident_cvd[vulnerability_ambiguous_t0]),
    retained_definitive_n = sum(!is.na(joint_tminus4) & !is.na(joint_t0)),
    retained_complete_4of4_n = sum(component_complete_4of4),
    .groups = "drop"
  )
write_out(ambiguity, file.path(root, "tables/supplementary/Supplementary_Table_V33_exposure_classification_certainty.csv"))

enriched <- analysis_frame %>%
  mutate(
    wave_specific_vulnerability_components_tminus4 = rowSums(cbind(functional_limitation_tminus4, depressive_symptoms_tminus4, cognitive_impairment_wave_specific_tminus4, mobility_limitation_tminus4), na.rm = TRUE),
    wave_specific_vulnerability_observed_tminus4 = rowSums(!is.na(cbind(functional_limitation_tminus4, depressive_symptoms_tminus4, cognitive_impairment_wave_specific_tminus4, mobility_limitation_tminus4))),
    wave_specific_vulnerability_components_t0 = rowSums(cbind(functional_limitation_t0, depressive_symptoms_t0, cognitive_impairment_wave_specific_t0, mobility_limitation_t0), na.rm = TRUE),
    wave_specific_vulnerability_observed_t0 = rowSums(!is.na(cbind(functional_limitation_t0, depressive_symptoms_t0, cognitive_impairment_wave_specific_t0, mobility_limitation_t0))),
    wave_specific_vulnerability_high_tminus4 = definite_burden(wave_specific_vulnerability_components_tminus4, wave_specific_vulnerability_observed_tminus4),
    wave_specific_vulnerability_high_t0 = definite_burden(wave_specific_vulnerability_components_t0, wave_specific_vulnerability_observed_t0),
    wave_specific_joint_tminus4 = make_joint(cm_definite_tminus4, wave_specific_vulnerability_high_tminus4),
    wave_specific_joint_t0 = make_joint(cm_definite_t0, wave_specific_vulnerability_high_t0),
    wave_specific_transition_group = make_transition_group(wave_specific_joint_tminus4, wave_specific_joint_t0),

    absorbing_high_bp_tminus4 = case_when_any(measured_high_bp_raw_tminus4, high_bp_history_raw_tminus4),
    absorbing_high_bp_t0 = case_when_any(measured_high_bp_raw_t0, high_bp_history_raw_tminus4, high_bp_history_raw_t0),
    absorbing_diabetes_tminus4 = diabetes_history_raw_tminus4,
    absorbing_diabetes_t0 = case_when_any(diabetes_history_raw_tminus4, diabetes_history_raw_t0),
    absorbing_dyslipidemia_tminus4 = dyslipidemia_history_raw_tminus4,
    absorbing_dyslipidemia_t0 = case_when_any(dyslipidemia_history_raw_tminus4, dyslipidemia_history_raw_t0),
    absorbing_cm_components_tminus4 = rowSums(cbind(absorbing_high_bp_tminus4, adiposity_tminus4, absorbing_diabetes_tminus4, absorbing_dyslipidemia_tminus4), na.rm = TRUE),
    absorbing_cm_observed_tminus4 = rowSums(!is.na(cbind(absorbing_high_bp_tminus4, adiposity_tminus4, absorbing_diabetes_tminus4, absorbing_dyslipidemia_tminus4))),
    absorbing_cm_components_t0 = rowSums(cbind(absorbing_high_bp_t0, adiposity_t0, absorbing_diabetes_t0, absorbing_dyslipidemia_t0), na.rm = TRUE),
    absorbing_cm_observed_t0 = rowSums(!is.na(cbind(absorbing_high_bp_t0, adiposity_t0, absorbing_diabetes_t0, absorbing_dyslipidemia_t0))),
    absorbing_cm_high_tminus4 = definite_burden(absorbing_cm_components_tminus4, absorbing_cm_observed_tminus4),
    absorbing_cm_high_t0 = definite_burden(absorbing_cm_components_t0, absorbing_cm_observed_t0),
    absorbing_joint_tminus4 = make_joint(absorbing_cm_high_tminus4, vulnerability_definite_tminus4),
    absorbing_joint_t0 = make_joint(absorbing_cm_high_t0, vulnerability_definite_t0),
    absorbing_transition_group = make_transition_group(absorbing_joint_tminus4, absorbing_joint_t0)
  )

write_out(enriched, file.path(root, "data/V34_enriched_classification_sensitivity_dataset.csv"))

agreement <- enriched %>%
  group_by(cohort) %>%
  summarise(
    n = n(),
    wave_specific_cognition_transition_classifiable_n = sum(!is.na(wave_specific_transition_group)),
    wave_specific_cognition_transition_agreement_n = sum(transition_group == wave_specific_transition_group, na.rm = TRUE),
    wave_specific_cognition_transition_agreement_percent = 100 * wave_specific_cognition_transition_agreement_n / sum(!is.na(transition_group) & !is.na(wave_specific_transition_group)),
    absorbing_transition_classifiable_n = sum(!is.na(absorbing_transition_group)),
    absorbing_transition_agreement_n = sum(transition_group == absorbing_transition_group, na.rm = TRUE),
    absorbing_transition_agreement_percent = 100 * absorbing_transition_agreement_n / sum(!is.na(transition_group) & !is.na(absorbing_transition_group)),
    .groups = "drop"
  )
write_out(agreement, file.path(root, "tables/supplementary/Supplementary_Table_V33_construct_reclassification_agreement.csv"))

# Component-level transition matrices make apparent recovery and measurement instability visible.
component_names <- c(
  high_bp = "high_bp_domain", adiposity = "adiposity", diabetes = "diabetes", dyslipidemia = "dyslipidemia",
  functional = "functional_limitation", depressive = "depressive_symptoms", cognition = "cognitive_impairment", mobility = "mobility_limitation"
)
component_transitions <- bind_rows(lapply(names(component_names), function(label) {
  stem <- component_names[[label]]
  x1 <- enriched[[paste0(stem, "_tminus4")]]
  x0 <- enriched[[paste0(stem, "_t0")]]
  enriched %>%
    transmute(
      cohort,
      incident_cvd,
      component = label,
      pattern = case_when(
        x1 == 0 & x0 == 0 ~ "0 to 0",
        x1 == 0 & x0 == 1 ~ "0 to 1",
        x1 == 1 & x0 == 0 ~ "1 to 0",
        x1 == 1 & x0 == 1 ~ "1 to 1",
        TRUE ~ "Missing at one or both assessments"
      )
    )
})) %>%
  group_by(cohort, component, pattern) %>%
  summarise(n = n(), events = sum(incident_cvd), event_percent = 100 * mean(incident_cvd), .groups = "drop")
write_out(component_transitions, file.path(root, "tables/supplementary/Supplementary_Table_V33_component_transition_matrices.csv"))

component_transitions_primary <- bind_rows(lapply(names(component_names), function(label) {
  stem <- component_names[[label]]
  x1 <- primary[[paste0(stem, "_tminus4")]]
  x0 <- primary[[paste0(stem, "_t0")]]
  primary %>%
    transmute(
      cohort,
      incident_cvd,
      component = label,
      pattern = case_when(
        x1 == 0 & x0 == 0 ~ "0 to 0",
        x1 == 0 & x0 == 1 ~ "0 to 1",
        x1 == 1 & x0 == 0 ~ "1 to 0",
        x1 == 1 & x0 == 1 ~ "1 to 1",
        TRUE ~ "Missing at one or both assessments"
      )
    )
})) %>%
  group_by(cohort, component, pattern) %>%
  summarise(
    n = n(), events = sum(incident_cvd),
    event_percent = 100 * mean(incident_cvd), .groups = "drop"
  )
write_out(
  component_transitions_primary,
  file.path(root, "tables/supplementary/Supplementary_Table_V34_component_patterns_primary_sample.csv")
)

# Landmark-eligible frame for post-T0 follow-up weighting.
pre_landmark <- pre_raw %>%
  filter(!is.na(joint_tminus4), !is.na(joint_t0), !is.na(age), age >= 45, prevalent_cvd_through_t0 == 0) %>%
  mutate(
    followed_after_t0 = as.integer(any_followup_outcome == 1 & !is.na(followup_years) & followup_years > 0),
    cohort = factor(cohort, levels = cohorts),
    transition_group = make_transition_group(joint_tminus4, joint_t0)
  )
write_out(pre_landmark, file.path(root, "data/V33_landmark_eligible_followup_selection_frame.csv"))

selection_counts <- pre_landmark %>%
  group_by(cohort) %>%
  summarise(
    landmark_eligible_n = n(),
    followed_after_t0_n = sum(followed_after_t0),
    unavailable_after_t0_n = sum(followed_after_t0 == 0),
    followed_percent = 100 * mean(followed_after_t0),
    .groups = "drop"
  )
write_out(selection_counts, file.path(root, "tables/supplementary/Supplementary_Table_V33_landmark_followup_selection_counts.csv"))

qc <- tibble(
  check = c(
    "Original final rows", "Original final CVD events", "Definitive primary rows", "Definitive primary CVD events",
    "Complete 4/4 rows", "Complete 4/4 CVD events", "Primary Samoa-style duplicate IDs", "Primary invalid follow-up"
  ),
  value = c(
    nrow(final_raw), sum(final_raw$incident_cvd), nrow(primary), sum(primary$incident_cvd),
    nrow(complete_4of4), sum(complete_4of4$incident_cvd),
    sum(duplicated(paste(primary$cohort, primary$id))), sum(is.na(primary$followup_years) | primary$followup_years <= 0)
  ),
  expected = c("23816", "4404", ">20000", ">3500", ">15000", ">2500", "0", "0")
)
write_out(qc, file.path(root, "logs/V34_data_preparation_QC.csv"))

stopifnot(nrow(final_raw) == 23816L)
stopifnot(sum(final_raw$incident_cvd) == 4404L)
stopifnot(nrow(primary) == 22271L)
stopifnot(sum(primary$incident_cvd) == 4125L)
stopifnot(sum(duplicated(paste(primary$cohort, primary$id))) == 0L)
stopifnot(all(primary$followup_years > 0))
stopifnot(
  all(
    disposition_ledger %>%
      filter(stage == "Final V34 primary analytic sample") %>%
      arrange(cohort) %>%
      pull(n) == primary %>% count(cohort) %>% arrange(cohort) %>% pull(n)
  )
)
stopifnot(
  all(
    component_transitions_primary %>%
      group_by(cohort, component) %>% summarise(n = sum(n), .groups = "drop") %>%
      group_by(cohort) %>% summarise(n = unique(n), .groups = "drop") %>%
      arrange(cohort) %>% pull(n) == primary %>% count(cohort) %>% arrange(cohort) %>% pull(n)
  )
)

cat("\nData preparation completed successfully.\n")
