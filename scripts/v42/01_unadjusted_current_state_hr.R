#!/usr/bin/env Rscript
# V42 script 01: unadjusted hazard ratios for the current (T0) four-level joint state.
#
# Same primary analytic sample as Models A-C (n = 22,270; 4,125 events), same time
# scale (elapsed follow-up in years, Efron ties), same event indicator and the same
# reference category (Dual low). The model contains the current T0 joint state only:
# no historical T-4 state and no covariates. Exposure, outcome and follow-up are not
# imputed, and this model has no imputed covariates, so it is fitted once per cohort
# on the observed primary data (no multiple imputation / Rubin pooling is needed).
#
# Only aggregate estimates are written. No participant-level data are printed or saved.
#
# Usage: Rscript 01_unadjusted_current_state_hr.R
#   V35_ROOT   (optional env var) folder containing data/V35_primary_definitive_classification_dataset.csv
#   OUTPUT_DIR (optional env var) folder for the aggregate csv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
})

root <- Sys.getenv(
  "V35_ROOT",
  "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
)
out_dir <- Sys.getenv("OUTPUT_DIR", file.path(root, "tables/supplementary"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
input_file <- file.path(root, "data/V35_primary_definitive_classification_dataset.csv")

cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c(
  "Dual low", "Cardiometabolic high only",
  "Multidomain vulnerability high only", "Dual high"
)

primary <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    cohort = factor(as.character(cohort), levels = cohorts),
    joint_t0 = factor(as.character(joint_t0), levels = joint_levels),
    incident_cvd = as.integer(incident_cvd)
  )

# Sample checks (same primary sample as the adjusted models)
stopifnot(nrow(primary) == 22270L, sum(primary$incident_cvd) == 4125L)
stopifnot(!anyNA(primary$joint_t0), !anyNA(primary$followup_years), !anyNA(primary$incident_cvd))

rows <- lapply(cohorts, function(cc) {
  d <- primary %>% filter(cohort == cc)
  fit <- coxph(Surv(followup_years, incident_cvd) ~ joint_t0, data = d, ties = "efron")
  ci <- exp(confint(fit))
  est <- exp(coef(fit))
  p <- summary(fit)$coefficients[, "Pr(>|z|)"]
  tibble(
    cohort = cc,
    model = "Unadjusted: current T0 state only",
    state = sub("^joint_t0", "", names(est)),
    n = nrow(d),
    events = sum(d$incident_cvd),
    hr = unname(est),
    hr_lower = ci[, 1],
    hr_upper = ci[, 2],
    p_value = unname(p),
    unadjusted_hr_95ci = sprintf("%.2f (%.2f\u2013%.2f)", hr, hr_lower, hr_upper)
  )
})
result <- bind_rows(rows)

write_csv(result, file.path(out_dir, "V42_unadjusted_current_state_hr.csv"), na = "")
print(as.data.frame(result[, c("cohort", "state", "n", "events", "unadjusted_hr_95ci", "p_value")]), row.names = FALSE)
message("V42 unadjusted current-state hazard ratios completed successfully.")
