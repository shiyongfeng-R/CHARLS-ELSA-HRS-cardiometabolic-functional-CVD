#!/usr/bin/env Rscript
# Shared paths and helpers for V36 supplementary analyses.
# Run from the V36 project root. Do not modify the V35 folder.
# Never write participant-level rows or identifiers to results/.

Sys.setenv(LANG = "C.UTF-8", LC_ALL = "C.UTF-8")
options(warn = 1, stringsAsFactors = FALSE)
set.seed(20260713)

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(mice)
  library(readr)
  library(survival)
  library(tidyr)
})

v36_root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v36_supplementary_analyses"
v35_root <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade"
charls2 <- "<LOCAL_ROOT>/charls_2"

scripts_dir <- file.path(v36_root, "scripts")
results_dir <- file.path(v36_root, "results")
logs_dir <- file.path(v36_root, "logs")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

v35_data <- file.path(v35_root, "data")
v35_tables_main <- file.path(v35_root, "tables/main")
v35_tables_supp <- file.path(v35_root, "tables/supplementary")

primary_path <- file.path(v35_data, "V35_primary_definitive_classification_dataset.csv")
mice_path <- file.path(v35_data, "V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
selection_path <- file.path(v35_data, "V35_landmark_eligible_selection_frame.csv")
disposition_path <- file.path(v35_data, "V35_participant_disposition_audit_frame.csv")
enriched_path <- file.path(v35_data, "V35_enriched_classification_sensitivity_dataset.csv")
alternative_path <- file.path(v35_data, "V35_alternative_joint_state_definitions_long.csv")

charls_blood_2011 <- "<LOCAL_ROOT>/CHARLS数据库详解、变量表与R代码/2011/Blood_20140429.dta"
charls_blood_2015 <- "<LOCAL_ROOT>/CHARLS数据库详解、变量表与R代码/2015/Blood.dta"
charls_harmonized <- "<LOCAL_ROOT>/CHARLS数据库详解、变量表与R代码/Harmonized CHARLS/H_CHARLS_D_Data.dta"
elsa_harmonized <- "<LOCAL_ROOT>/elsa/database/elsa/harm/h_elsa_g3.dta"
elsa_nurse_w4 <- "<LOCAL_ROOT>/elsa/database/elsa/w4/nurse_4.dta"
elsa_nurse_w6 <- "<LOCAL_ROOT>/elsa/database/elsa/w6/nurse_6.dta"
hrs_biomk_2006 <- file.path(charls2, "three_cohort_feasibility/hrs_biomarker_extract/BIOMK06BL_R.dta")
hrs_biomk_2010 <- file.path(charls2, "three_cohort_feasibility/hrs_biomarker_extract/BIOMK10BL_R.dta")
harmonized_zip <- "<LOCAL_ROOT>/中心数据仓/CoredataCenter/Harmonized.zip"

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
first_positive_year <- c(CHARLS = 2018L, ELSA = 2014L, HRS = 2012L)

# Published V35 Model B current dual-high HRs used for pipeline confirmation
v35_target_dual_high <- c(
  CHARLS = "2.90 (2.38–3.53)",
  ELSA = "1.94 (1.47–2.55)",
  HRS = "1.48 (1.26–1.75)"
)

need_file <- function(path, hint = "") {
  if (!file.exists(path)) {
    stop("Required file not found: ", path, "\n", hint, call. = FALSE)
  }
  path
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

d1_result <- function(full_fits, reduced_fits, label) {
  out <- tryCatch(
    mice::D1(mice::as.mira(full_fits), mice::as.mira(reduced_fits)),
    error = function(e) e
  )
  if (inherits(out, "error")) {
    return(tibble(
      test = label, statistic = NA_real_, df1 = NA_real_, df2 = NA_real_,
      complete_data_df = NA_real_, p_value = NA_real_,
      relative_increase_variance = NA_real_, note = conditionMessage(out)
    ))
  }
  result <- out$result[1, ]
  tibble(
    test = label,
    statistic = unname(result[["F.value"]]),
    df1 = unname(result[["df1"]]),
    df2 = unname(result[["df2"]]),
    complete_data_df = out$dfcom,
    p_value = unname(result[["P(>F)"]]),
    relative_increase_variance = unname(result[["RIV"]]),
    note = NA_character_
  )
}

pool_coefficients <- function(fits, cohort, model) {
  pooled <- mice::pool(mice::as.mira(fits))
  display <- summary(pooled, conf.int = TRUE, exponentiate = TRUE) %>% as_tibble()
  diagnostics <- pooled$pooled %>% as_tibble() %>% select(term, riv, lambda, fmi)
  display %>%
    left_join(diagnostics, by = "term") %>%
    transmute(
      cohort = cohort, model = model, term = term,
      hr = estimate,
      hr_lower = `2.5 %`,
      hr_upper = `97.5 %`,
      p_value = p.value,
      df = df, riv = riv, lambda = lambda, fmi = fmi,
      adjusted_hr_95ci = sprintf("%.2f (%.2f–%.2f)", hr, hr_lower, hr_upper)
    )
}

fit_cox <- function(formula, data) {
  coxph(formula, data = data, ties = "efron", x = TRUE, y = TRUE, model = TRUE)
}

concordance_value <- function(fit) {
  out <- tryCatch(survival::concordance(fit), error = function(e) NULL)
  if (is.null(out)) return(NA_real_)
  unname(out$concordance)
}

mean_fit_stats <- function(fits, label) {
  aics <- vapply(fits, function(f) tryCatch(AIC(f), error = function(e) NA_real_), numeric(1))
  lls <- vapply(fits, function(f) tryCatch(as.numeric(logLik(f)), error = function(e) NA_real_), numeric(1))
  cs <- vapply(fits, concordance_value, numeric(1))
  tibble(
    model = label,
    n_imputations = length(fits),
    mean_aic = mean(aics, na.rm = TRUE),
    sd_aic = sd(aics, na.rm = TRUE),
    mean_loglik = mean(lls, na.rm = TRUE),
    mean_cindex = mean(cs, na.rm = TRUE),
    sd_cindex = sd(cs, na.rm = TRUE),
    min_cindex = suppressWarnings(min(cs, na.rm = TRUE)),
    max_cindex = suppressWarnings(max(cs, na.rm = TRUE))
  )
}

write_aggregate_csv <- function(d, path) {
  id_like <- grepl("(?:^id$|_id$|^key$|hhidpn|idauniq)", names(d), ignore.case = TRUE)
  if (any(id_like) && nrow(d) > 50) {
    stop("Refusing to write a large file that looks like it contains identifiers: ", path)
  }
  write_csv(d, path, na = "")
  message("Wrote ", path, " (", nrow(d), " rows, ", ncol(d), " cols)")
}

format_p <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.0001, format(p, digits = 2, scientific = TRUE), sprintf("%.3f", p)))
}

log_message <- function(...) {
  msg <- paste0(...)
  message(msg)
  cat(msg, "\n", file = file.path(logs_dir, "run_messages.log"), append = TRUE)
}

session_stamp <- function(script_name) {
  path <- file.path(logs_dir, paste0(script_name, "_sessionInfo.txt"))
  sink(path)
  cat("script:", script_name, "\n")
  cat("time:", format(Sys.time(), tz = "Pacific/Apia"), "Pacific/Apia\n")
  cat("seed: 20260713\n")
  print(sessionInfo())
  sink()
  path
}
