#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(cmprsk)
  library(dplyr)
  library(forcats)
  library(ggplot2)
  # <LOCAL_HARMONIZED_DATA_LOADER>: load locally prepared harmonized data
  # harmonized analysis files prepared locally from the public H-CHARLS, Harmonized ELSA and RAND/H-HRS releases
  library(haven)
  library(mice)
  library(mitml)
  library(readr)
  library(stringr)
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

for (path in file.path(root, c("data", "tables/supplementary", "figures/supplementary", "logs"))) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

numeric_unlabelled <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

minimum_or_na <- function(x) {
  z <- suppressWarnings(as.numeric(x))
  z <- z[is.finite(z)]
  if (length(z) == 0) NA_real_ else min(z)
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

pool_beta_vcov <- function(objects, cohort_name, scenario, model_name, analysis_name) {
  objects <- objects[!vapply(objects, is.null, logical(1))]
  beta_list <- lapply(objects, `[[`, "beta")
  vcov_list <- lapply(objects, `[[`, "vcov")
  common <- Reduce(intersect, lapply(beta_list, names))
  q <- do.call(rbind, lapply(beta_list, function(x) x[common]))
  u <- lapply(vcov_list, function(x) x[common, common, drop = FALSE])
  m <- nrow(q)
  qbar <- colMeans(q)
  ubar <- Reduce("+", u) / m
  between <- stats::cov(q)
  if (length(common) == 1) between <- matrix(between, 1, 1, dimnames = list(common, common))
  total <- ubar + (1 + 1 / m) * between
  se <- sqrt(diag(total))
  riv <- (1 + 1 / m) * diag(between) / pmax(diag(ubar), .Machine$double.eps)
  df <- ifelse(riv <= 1e-12, Inf, (m - 1) * (1 + 1 / riv)^2)
  critical <- ifelse(is.finite(df), qt(0.975, df), qnorm(0.975))
  p_value <- ifelse(is.finite(df), 2 * pt(-abs(qbar / se), df), 2 * pnorm(-abs(qbar / se)))
  tibble(
    cohort = cohort_name,
    scenario = scenario,
    analysis = analysis_name,
    model = model_name,
    term = common,
    estimate = exp(qbar),
    lower = exp(qbar - critical * se),
    upper = exp(qbar + critical * se),
    p_value = p_value,
    df = df,
    riv = riv,
    estimate_95ci = sprintf("%.2f (%.2f–%.2f)", estimate, lower, upper)
  )
}

global_d1 <- function(objects, pattern, label, cohort_name, scenario, model_name, analysis_name, df_complete) {
  objects <- objects[!vapply(objects, is.null, logical(1))]
  qhat <- lapply(objects, `[[`, "beta")
  uhat <- lapply(objects, `[[`, "vcov")
  selected <- grep(pattern, names(qhat[[1]]), value = TRUE)
  if (length(selected) == 0) stop("No coefficients matched: ", pattern)
  test_result <- mitml::testConstraints(
    qhat = qhat,
    uhat = uhat,
    constraints = selected,
    method = "D1",
    df.com = df_complete
  )$test
  tibble(
    cohort = cohort_name,
    scenario = scenario,
    analysis = analysis_name,
    model = model_name,
    test = label,
    statistic = unname(.env$test_result[1, "F.value"]),
    df1 = unname(.env$test_result[1, "df1"]),
    df2 = unname(.env$test_result[1, "df2"]),
    p_value = unname(.env$test_result[1, "P(>F)"]),
    relative_increase_variance = unname(.env$test_result[1, "RIV"]),
    complete_data_df = df_complete
  )
}

fit_fine_gray <- function(d, status_variable, time_variable, formula_rhs) {
  z <- d %>%
    filter(!is.na(.data[[status_variable]]), !is.na(.data[[time_variable]]), .data[[time_variable]] > 0)
  mm <- model.matrix(as.formula(paste0("~ ", formula_rhs)), data = z)[, -1, drop = FALSE]
  fit <- cmprsk::crr(
    ftime = z[[time_variable]],
    fstatus = z[[status_variable]],
    cov1 = mm,
    failcode = 1,
    cencode = 0,
    variance = TRUE
  )
  beta <- fit$coef
  variance <- fit$var
  safe_names <- make.names(names(beta), unique = TRUE)
  names(beta) <- safe_names
  dimnames(variance) <- list(safe_names, safe_names)
  list(beta = beta, vcov = variance)
}

fit_cause_specific <- function(d, status_variable, time_variable, formula_rhs) {
  z <- d %>%
    filter(!is.na(.data[[status_variable]]), !is.na(.data[[time_variable]]), .data[[time_variable]] > 0) %>%
    mutate(cvd_event_cs = as.integer(.data[[status_variable]] == 1))
  fit <- coxph(
    as.formula(paste0("Surv(", time_variable, ", cvd_event_cs) ~ ", formula_rhs)),
    data = z,
    ties = "efron"
  )
  beta <- coef(fit)
  variance <- vcov(fit)
  safe_names <- make.names(names(beta), unique = TRUE)
  names(beta) <- safe_names
  dimnames(variance) <- list(safe_names, safe_names)
  list(beta = beta, vcov = variance)
}

primary <- read_csv(primary_file, show_col_types = FALSE) %>% prepare_factors()
imputations <- readRDS(imputation_file)
completed <- setNames(lapply(cohorts, function(cc) {
  lapply(seq_len(imputations[[cc]]$m), function(i) {
    prepare_factors(mice::complete(imputations[[cc]], i))
  })
}), cohorts)

# Rebuild mortality linkage directly against the exact V35 participant IDs.
charls_raw <- as.data.frame(`<LOCAL_HARMONIZED_CHARLS>`)
hrs_raw <- as.data.frame(`<LOCAL_HARMONIZED_HRS>`)

charls_death_long <- charls_raw %>%
  transmute(
    id = str_pad(str_remove(as.character(ID), "\\.0$"), 12, side = "left", pad = "0"),
    death_year_raw = numeric_unlabelled(radyear),
    death_month_raw = numeric_unlabelled(radmonth)
  )
charls_death <- charls_death_long %>%
  distinct(id) %>%
  left_join(
    charls_death_long %>%
      filter(!is.na(death_year_raw)) %>%
      arrange(id, death_year_raw, death_month_raw) %>%
      distinct(id, .keep_all = TRUE) %>%
      transmute(id, death_year = death_year_raw, death_month = death_month_raw),
    by = "id"
  ) %>%
  mutate(source_id_present = TRUE)

hrs_death_long <- hrs_raw %>%
  transmute(
    id = str_remove(format(numeric_unlabelled(hhidpn), scientific = FALSE, trim = TRUE), "\\.0$"),
    death_year_raw = numeric_unlabelled(radyear),
    death_month_raw = numeric_unlabelled(radmonth)
  )
hrs_death <- hrs_death_long %>%
  distinct(id) %>%
  left_join(
    hrs_death_long %>%
      filter(!is.na(death_year_raw)) %>%
      arrange(id, death_year_raw, death_month_raw) %>%
      distinct(id, .keep_all = TRUE) %>%
      transmute(id, death_year = death_year_raw, death_month = death_month_raw),
    by = "id"
  ) %>%
  mutate(source_id_present = TRUE)

death_link <- bind_rows(
  charls_death %>% mutate(cohort = "CHARLS", .before = 1),
  hrs_death %>% mutate(cohort = "HRS", .before = 1)
)

death_status <- primary %>%
  mutate(cohort_character = as.character(cohort)) %>%
  left_join(death_link, by = c("cohort_character" = "cohort", "id")) %>%
  mutate(
    mortality_source_available = cohort_character %in% c("CHARLS", "HRS"),
    id_matched_to_mortality_source = mortality_source_available & !is.na(source_id_present),
    admin_end_year = case_when(
      cohort_character == "CHARLS" ~ 2020,
      cohort_character == "HRS" ~ 2021,
      TRUE ~ NA_real_
    ),
    death_time = if_else(
      !is.na(death_year),
      death_year - t0_year + if_else(!is.na(death_month), (death_month - 0.5) / 12, 0.5),
      NA_real_
    ),
    death_after_t0 = !is.na(death_year) & death_time > 0,
    death_before_observed_cvd = death_after_t0 & incident_cvd == 1 & !is.na(first_event_year) & death_year < first_event_year,
    death_same_year_as_cvd = death_after_t0 & incident_cvd == 1 & !is.na(first_event_year) & death_year == first_event_year,
    death_after_observed_cvd = death_after_t0 & incident_cvd == 1 & !is.na(first_event_year) & death_year > first_event_year,
    death_before_or_at_censor_noncvd = death_after_t0 & incident_cvd == 0 & !is.na(last_observed_year) & death_year <= last_observed_year,
    death_after_censor_noncvd_before_admin = death_after_t0 & incident_cvd == 0 & !is.na(last_observed_year) &
      death_year > last_observed_year & death_year <= admin_end_year,
    cr_status_conservative = case_when(
      death_before_observed_cvd | death_before_or_at_censor_noncvd ~ 2L,
      incident_cvd == 1 ~ 1L,
      mortality_source_available ~ 0L,
      TRUE ~ NA_integer_
    ),
    cr_time_conservative = case_when(
      cr_status_conservative == 2L ~ pmax(death_time, 0.01),
      cr_status_conservative == 1L ~ pmax(first_event_year - t0_year, 0.01),
      cr_status_conservative == 0L ~ pmax(followup_years, 0.01),
      TRUE ~ NA_real_
    ),
    cr_status_death_extended = case_when(
      death_before_observed_cvd | death_before_or_at_censor_noncvd | death_after_censor_noncvd_before_admin ~ 2L,
      incident_cvd == 1 ~ 1L,
      mortality_source_available ~ 0L,
      TRUE ~ NA_integer_
    ),
    cr_time_death_extended = case_when(
      cr_status_death_extended == 2L ~ pmax(death_time, 0.01),
      cr_status_death_extended == 1L ~ pmax(first_event_year - t0_year, 0.01),
      cr_status_death_extended == 0L ~ pmax(followup_years, 0.01),
      TRUE ~ NA_real_
    )
  ) %>%
  select(
    cohort = cohort_character, id, death_year, death_month, death_time,
    mortality_source_available, id_matched_to_mortality_source,
    death_after_t0, death_before_observed_cvd, death_same_year_as_cvd,
    death_after_observed_cvd, death_before_or_at_censor_noncvd,
    death_after_censor_noncvd_before_admin,
    cr_status_conservative, cr_time_conservative,
    cr_status_death_extended, cr_time_death_extended
  )

write_csv(death_status, file.path(root, "data/V35_mortality_linked_competing_status.csv"), na = "")

availability <- primary %>%
  transmute(cohort = as.character(cohort), id) %>%
  left_join(death_status, by = c("cohort", "id")) %>%
  group_by(cohort) %>%
  summarise(
    primary_n = n(),
    mortality_source_available = first(mortality_source_available),
    ids_matched_to_source = sum(id_matched_to_mortality_source, na.rm = TRUE),
    linked_deaths = sum(!is.na(death_year)),
    post_t0_deaths = sum(death_after_t0, na.rm = TRUE),
    conservative_cvd_events = sum(cr_status_conservative == 1, na.rm = TRUE),
    conservative_competing_deaths = sum(cr_status_conservative == 2, na.rm = TRUE),
    death_extended_cvd_events = sum(cr_status_death_extended == 1, na.rm = TRUE),
    death_extended_competing_deaths = sum(cr_status_death_extended == 2, na.rm = TRUE),
    conservative_fine_gray_performed = mortality_source_available & conservative_competing_deaths >= 20,
    death_extended_fine_gray_performed = mortality_source_available & death_extended_competing_deaths >= 20,
    reason = case_when(
      first(cohort) == "ELSA" ~ "Available mortality files did not provide post-2012 linkage after the ELSA study time zero.",
      conservative_competing_deaths < 20 ~ "Strictly ordered competing deaths were too sparse for a stable Fine-Gray model.",
      TRUE ~ "Post-time-zero mortality linkage supported competing-risk sensitivity analysis."
    ),
    .groups = "drop"
  )

write_csv(
  availability,
  file.path(root, "tables/supplementary/Supplementary_Table_12_V35_mortality_availability_and_sync.csv"),
  na = ""
)

scenario_specifications <- tribble(
  ~scenario, ~status_variable, ~time_variable,
  "Conservative", "cr_status_conservative", "cr_time_conservative",
  "Death-extended sensitivity", "cr_status_death_extended", "cr_time_death_extended"
)

rhs_a <- paste(c("joint_t0", covariates), collapse = " + ")
rhs_b <- paste(c("joint_t0", "joint_tminus4", covariates), collapse = " + ")
rhs_c <- paste(c("joint_t0 * joint_tminus4", covariates), collapse = " + ")

coefficient_cache <- file.path(root, "data/V35_synced_competing_risk_all_coefficients.csv")
global_cache <- file.path(root, "tables/supplementary/Supplementary_Table_14_V35_synced_competing_risk_global_tests.csv")
audit_cache <- file.path(root, "logs/V35_synced_competing_risk_model_audit.csv")
# Refit by default so sample-definition corrections cannot silently reuse stale
# Fine-Gray or cause-specific estimates from an earlier analytic population.
reuse_model_results <- FALSE

if (reuse_model_results) {
  coefficients <- read_csv(coefficient_cache, show_col_types = FALSE)
  global_tests <- read_csv(global_cache, show_col_types = FALSE)
  model_audit <- read_csv(audit_cache, show_col_types = FALSE)
} else {
coefficient_rows <- list()
global_rows <- list()
model_audit_rows <- list()

for (cc in c("CHARLS", "HRS")) {
  for (ss in seq_len(nrow(scenario_specifications))) {
    scenario <- scenario_specifications$scenario[ss]
    status_variable <- scenario_specifications$status_variable[ss]
    time_variable <- scenario_specifications$time_variable[ss]
    count_column <- if (scenario == "Conservative") {
      "conservative_competing_deaths"
    } else {
      "death_extended_competing_deaths"
    }
    status_count <- availability %>% filter(cohort == cc) %>% pull(all_of(count_column))
    if (length(status_count) == 0 || status_count < 20) next

    completed_death <- lapply(completed[[cc]], function(d) {
      d %>%
        mutate(cohort_character = as.character(cohort)) %>%
        left_join(death_status %>% filter(cohort == cc), by = "id", suffix = c("", "_death"))
    })

    fg_a <- lapply(completed_death, fit_fine_gray, status_variable, time_variable, rhs_a)
    fg_b <- lapply(completed_death, fit_fine_gray, status_variable, time_variable, rhs_b)
    fg_c <- lapply(completed_death, fit_fine_gray, status_variable, time_variable, rhs_c)
    cs_a <- lapply(completed_death, fit_cause_specific, status_variable, time_variable, rhs_a)
    cs_b <- lapply(completed_death, fit_cause_specific, status_variable, time_variable, rhs_b)
    cs_c <- lapply(completed_death, fit_cause_specific, status_variable, time_variable, rhs_c)

    model_definitions <- list(
      list(name = "Model A: current T0 state", fg = fg_a, cs = cs_a),
      list(name = "Model B: current plus historical state", fg = fg_b, cs = cs_b),
      list(name = "Model C: current-by-history interaction", fg = fg_c, cs = cs_c)
    )
    for (definition in model_definitions) {
      coefficient_rows[[length(coefficient_rows) + 1]] <- bind_rows(
        pool_beta_vcov(definition$fg, cc, scenario, definition$name, "Fine-Gray subdistribution hazards"),
        pool_beta_vcov(definition$cs, cc, scenario, definition$name, "Cause-specific Cox")
      )
    }

    n_model <- sum(!is.na(completed_death[[1]][[status_variable]]))
    global_rows[[length(global_rows) + 1]] <- bind_rows(
      global_d1(fg_a, "^joint_t0", "Current T0 state", cc, scenario, "Model A: current T0 state", "Fine-Gray subdistribution hazards", n_model - length(fg_a[[1]]$beta)),
      global_d1(fg_b, "^joint_tminus4", "Historical T−4 state conditional on current T0 state", cc, scenario, "Model B: current plus historical state", "Fine-Gray subdistribution hazards", n_model - length(fg_b[[1]]$beta)),
      global_d1(fg_c, "^joint_t0.*joint_tminus4", "Current T0-by-historical T−4 interaction", cc, scenario, "Model C: current-by-history interaction", "Fine-Gray subdistribution hazards", n_model - length(fg_c[[1]]$beta)),
      global_d1(cs_a, "^joint_t0", "Current T0 state", cc, scenario, "Model A: current T0 state", "Cause-specific Cox", n_model - length(cs_a[[1]]$beta)),
      global_d1(cs_b, "^joint_tminus4", "Historical T−4 state conditional on current T0 state", cc, scenario, "Model B: current plus historical state", "Cause-specific Cox", n_model - length(cs_b[[1]]$beta)),
      global_d1(cs_c, "^joint_t0.*joint_tminus4", "Current T0-by-historical T−4 interaction", cc, scenario, "Model C: current-by-history interaction", "Cause-specific Cox", n_model - length(cs_c[[1]]$beta))
    )

    model_audit_rows[[length(model_audit_rows) + 1]] <- tibble(
      cohort = cc,
      scenario = scenario,
      n = n_model,
      cvd_events = sum(completed_death[[1]][[status_variable]] == 1, na.rm = TRUE),
      competing_deaths = sum(completed_death[[1]][[status_variable]] == 2, na.rm = TRUE),
      imputations = length(completed_death),
      exact_v35_primary_sample = n_model == sum(as.character(primary$cohort) == cc)
    )
  }
}

coefficients <- bind_rows(coefficient_rows)
global_tests <- bind_rows(global_rows)
model_audit <- bind_rows(model_audit_rows)

publication_coefficients <- coefficients %>%
  filter(
    model %in% c("Model A: current T0 state", "Model B: current plus historical state"),
    str_detect(term, "^joint_t0|^joint_tminus4")
  ) %>%
  mutate(
    assessment = if_else(str_detect(term, "^joint_t0"), "Current T0 state", "Historical T−4 state conditional on T0"),
    state = term %>% str_remove("^joint_t0|^joint_tminus4") %>% str_replace_all("\\.", " ")
  ) %>%
  select(
    cohort, scenario, analysis, model, assessment, state,
    estimate_95ci, p_value, estimate, lower, upper, df, riv
  )

write_csv(
  publication_coefficients,
  file.path(root, "tables/supplementary/Supplementary_Table_13_V35_synced_competing_risk_coefficients.csv"),
  na = ""
)
write_csv(
  global_tests,
  file.path(root, "tables/supplementary/Supplementary_Table_14_V35_synced_competing_risk_global_tests.csv"),
  na = ""
)
write_csv(coefficients, file.path(root, "data/V35_synced_competing_risk_all_coefficients.csv"), na = "")
write_csv(model_audit, file.path(root, "logs/V35_synced_competing_risk_model_audit.csv"), na = "")
}

# Unadjusted Aalen-Johansen cumulative incidence at five years by current state.
cif_rows <- list()
for (cc in c("CHARLS", "HRS")) {
  z <- primary %>%
    filter(as.character(cohort) == cc) %>%
    left_join(death_status %>% filter(cohort == cc), by = "id")
  for (scenario in c("Conservative", "Death-extended sensitivity")) {
    status_variable <- if_else(scenario == "Conservative", "cr_status_conservative", "cr_status_death_extended")
    time_variable <- if_else(scenario == "Conservative", "cr_time_conservative", "cr_time_death_extended")
    if (sum(z[[status_variable]] == 2, na.rm = TRUE) < 20) next
    for (state in joint_levels) {
      zs <- z %>% filter(joint_t0 == state, !is.na(.data[[status_variable]]), !is.na(.data[[time_variable]]))
      fit <- cmprsk::cuminc(zs[[time_variable]], zs[[status_variable]], cencode = 0)
      curve_names <- names(fit)[vapply(fit, is.list, logical(1))]
      event_name <- curve_names[vapply(strsplit(curve_names, " "), function(x) tail(x, 1) == "1", logical(1))][1]
      event_curve <- fit[[event_name]]
      eligible_indices <- which(event_curve$time <= 5)
      if (length(eligible_indices) == 0) {
        estimate <- 0
        variance_value <- 0
      } else {
        index <- max(eligible_indices)
        estimate <- as.numeric(event_curve$est[index])
        variance_value <- as.numeric(event_curve$var[index])
      }
      se <- sqrt(variance_value)
      cif_rows[[length(cif_rows) + 1]] <- tibble(
        cohort = cc,
        scenario = scenario,
        current_t0_state = state,
        n = nrow(zs),
        cvd_events = sum(zs[[status_variable]] == 1),
        competing_deaths = sum(zs[[status_variable]] == 2),
        five_year_cumulative_incidence = estimate,
        lower = pmax(0, estimate - 1.96 * se),
        upper = pmin(1, estimate + 1.96 * se)
      )
    }
  }
}
cif <- bind_rows(cif_rows) %>%
  mutate(cumulative_incidence_95ci_percent = sprintf("%.1f%% (%.1f–%.1f)", 100 * five_year_cumulative_incidence, 100 * lower, 100 * upper))
write_csv(
  cif,
  file.path(root, "tables/supplementary/Supplementary_Table_15_V35_Aalen_Johansen_five_year_CIF.csv"),
  na = ""
)

main_cox <- read_csv(file.path(root, "data/V35_core_model_coefficients.csv"), show_col_types = FALSE) %>%
  filter(model == "Model B: current plus historical state", term == "joint_t0Dual high", cohort %in% c("CHARLS", "HRS")) %>%
  transmute(cohort, scenario = "Primary analysis", analysis = "Cox model", estimate = hr, lower = hr_lower, upper = hr_upper)

fg_plot <- coefficients %>%
  filter(
    analysis == "Fine-Gray subdistribution hazards",
    model == "Model B: current plus historical state",
    term == "joint_t0Dual.high"
  ) %>%
  select(cohort, scenario, analysis, estimate, lower, upper)

comparison <- bind_rows(main_cox, fg_plot) %>%
  mutate(
    scenario_label = case_when(
      scenario == "Primary analysis" ~ "Primary Cox",
      scenario == "Conservative" ~ "Fine-Gray, conservative",
      TRUE ~ "Fine-Gray, death-extended"
    ),
    scenario_label = factor(scenario_label, levels = c("Primary Cox", "Fine-Gray, conservative", "Fine-Gray, death-extended")),
    cohort = factor(cohort, levels = c("CHARLS", "HRS"))
  )
write_csv(comparison, file.path(root, "data/V35_competing_risk_comparison_figure_data.csv"), na = "")

p <- ggplot(comparison, aes(estimate, scenario_label, colour = scenario_label)) +
  geom_vline(xintercept = 1, colour = "grey65", linewidth = 0.35) +
  geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0, linewidth = 0.5) +
  geom_point(size = 2) +
  facet_wrap(~cohort, scales = "free_y") +
  scale_x_log10(breaks = c(1, 1.5, 2, 3, 4)) +
  scale_colour_manual(values = c("Primary Cox" = "black", "Fine-Gray, conservative" = "#0072B2", "Fine-Gray, death-extended" = "#D55E00")) +
  labs(
    x = "Adjusted relative association for current dual high (log scale)",
    y = NULL, colour = NULL,
    title = "Mortality-linked competing-risk sensitivity",
    subtitle = "Exact V35 primary samples; ELSA mortality linkage unavailable after time zero"
  ) +
  theme_classic(base_size = 9) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

ggsave(
  file.path(root, "figures/supplementary/Supplementary_Figure_6_V35_synced_competing_risk.png"),
  p, width = 8.6, height = 4.5, dpi = 600, bg = "white"
)
ggsave(
  file.path(root, "figures/supplementary/Supplementary_Figure_6_V35_synced_competing_risk.pdf"),
  p, width = 8.6, height = 4.5, bg = "white"
)

stopifnot(sum(as.character(primary$cohort) == "CHARLS") == 8218L)
stopifnot(sum(as.character(primary$cohort) == "HRS") == 8828L)
stopifnot(all(model_audit$exact_v35_primary_sample))
stopifnot(all(availability$ids_matched_to_source[availability$cohort %in% c("CHARLS", "HRS")] == availability$primary_n[availability$cohort %in% c("CHARLS", "HRS")]))

message("V35 mortality linkage and sample-synchronised competing-risk analyses completed successfully.")
