#!/usr/bin/env Rscript
# V39 script 04 (post hoc): does current functional vulnerability carry information beyond conventional
# cardiometabolic factors?  Complements the prediction metrics of script 02 (K0 vs K1, KC0 vs CC, KH0 vs KH1).
#  (a) Cox models (primary wave-year time and date-based time): pooled HRs of the four vulnerability components
#      given the four cardiometabolic components + covariates; D1 tests for K1 vs K0, CC vs KC0, KH1 vs KH0.
#  (b) Direct comparison of the four-level joint state (Model A) with the current count model (CC):
#      Harrell C of each and the difference, joint variance from survival::concordance, Rubin-pooled.
#  (c) Aggregate component prevalence and missingness at T0 (counts only).
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v39_review2_analyses/scripts/00_paths_and_helpers.R")
session_stamp("04_functional_increment_association")
log_message("===== V39 script 04 start =====")
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dt <- readRDS(file.path(v39_root, "scratch/V39_date_based_times.rds"))
imputations <- readRDS(mice_path)
comp_cm <- c("high_bp_domain_t0", "adiposity_t0", "diabetes_t0", "dyslipidemia_t0")
comp_vu <- c("functional_limitation_t0", "depressive_symptoms_t0", "cognitive_impairment_t0", "mobility_limitation_t0")
comp_tab <- primary %>% select(cohort, id, all_of(comp_cm), all_of(comp_vu)) %>% mutate(cohort = as.character(cohort), id = as.character(id))
prev <- comp_tab %>% tidyr::pivot_longer(all_of(c(comp_cm, comp_vu)), names_to = "component") %>%
  mutate(v = suppressWarnings(as.numeric(as.character(value)))) %>% group_by(cohort, component) %>%
  summarise(n = n(), n_present = sum(v >= 1, na.rm = TRUE), n_missing = sum(is.na(v)), .groups = "drop") %>%
  mutate(pct_present = 100 * n_present / n, pct_missing = 100 * n_missing / n)
add <- function(z, cc) {
  z <- z %>% mutate(cohort = as.character(cohort), id = as.character(id)) %>%
    left_join(dt %>% filter(cohort == cc) %>% mutate(cohort = as.character(cohort)) %>% select(cohort, id, time_date), by = c("cohort", "id")) %>%
    left_join(comp_tab, by = c("cohort", "id"), suffix = c("", ".p"))
  for (v in c(comp_cm, comp_vu)) { x <- suppressWarnings(as.numeric(as.character(z[[v]]))); z[[paste0("f_", v)]] <- as.integer(!is.na(x) & x >= 1) }
  z %>% mutate(cm_t0 = as.numeric(cardiometabolic_components_t0), vuln_t0 = as.numeric(ageing_components_t0),
    cm_hi = as.integer(joint_t0 %in% c("Cardiometabolic high only", "Dual high")),
    vu_hi = as.integer(joint_t0 %in% c("Multidomain vulnerability high only", "Dual high")))
}
fcm <- paste(paste0("f_", comp_cm), collapse = " + "); fvu <- paste(paste0("f_", comp_vu), collapse = " + ")
rhs <- list(K0 = fcm, K1 = paste(fcm, fvu, sep = " + "), KC0 = "cm_t0", KC1 = "cm_t0 + vuln_t0",
            KH0 = "cm_hi", KH1 = "cm_hi + vu_hi", A = "joint_t0", CC = "cm_t0 + vuln_t0")
hr_rows <- list(); test_rows <- list(); c_rows <- list()
for (cc in cohorts) {
  comp <- lapply(1:30, function(i) add(prepare_factors(mice::complete(imputations[[cc]], i)), cc))
  for (tm in c("wave", "date")) {
    lhs <- if (tm == "wave") "Surv(followup_years, incident_cvd) ~ " else "Surv(time_date, incident_cvd) ~ "
    fits <- lapply(rhs, function(r) { f <- as.formula(paste0(lhs, r, " + ", covariate_rhs)); lapply(comp, function(z) coxph(f, data = z, ties = "efron")) })
    tl <- paste0(" (", tm, "-based time)")
    hr_rows[[paste(cc, tm)]] <- bind_rows(
      pool_coefficients(fits$K1, cc, paste0("Components: cardiometabolic + vulnerability", tl)) %>% filter(grepl("^f_", term)),
      pool_coefficients(fits$KC1, cc, paste0("Counts: cardiometabolic + vulnerability", tl)) %>% filter(term %in% c("cm_t0", "vuln_t0")),
      pool_coefficients(fits$KH1, cc, paste0("High: cardiometabolic + vulnerability", tl)) %>% filter(term %in% c("cm_hi", "vu_hi")))
    test_rows[[paste(cc, tm)]] <- bind_rows(
      d1_result(fits$K1, fits$K0, paste0("Vulnerability components given cardiometabolic components (4 df)", tl)),
      d1_result(fits$KC1, fits$KC0, paste0("Vulnerability count given cardiometabolic count (1 df)", tl)),
      d1_result(fits$KH1, fits$KH0, paste0("Vulnerability high given cardiometabolic high (1 df)", tl))) %>% mutate(cohort = cc, .before = 1)
    # (b) four-level state vs counts
    cc_est <- bind_rows(lapply(1:30, function(i) {
      k <- concordance(fits$A[[i]], fits$CC[[i]], timewt = "n")
      ctr <- c(-1, 1); d <- sum(ctr * k$concordance); vd <- as.numeric(t(ctr) %*% k$var %*% ctr)
      tibble(cA = k$concordance[1], cCC = k$concordance[2], vA = k$var[1, 1], vCC = k$var[2, 2], d = d, vd = vd)
    }))
    pool1 <- function(e, v) { m <- mean(e); t <- mean(v) + (1 + 1/30) * var(e); c(m, m - 1.96 * sqrt(t), m + 1.96 * sqrt(t)) }
    c_rows[[paste(cc, tm)]] <- tibble(cohort = cc, time = tm,
      quantity = c("Harrell C, Model A (four-level state)", "Harrell C, current counts", "Delta C, counts minus four-level"),
      estimate = c(pool1(cc_est$cA, cc_est$vA)[1], pool1(cc_est$cCC, cc_est$vCC)[1], pool1(cc_est$d, cc_est$vd)[1]),
      lower = c(pool1(cc_est$cA, cc_est$vA)[2], pool1(cc_est$cCC, cc_est$vCC)[2], pool1(cc_est$d, cc_est$vd)[2]),
      upper = c(pool1(cc_est$cA, cc_est$vA)[3], pool1(cc_est$cCC, cc_est$vCC)[3], pool1(cc_est$d, cc_est$vd)[3]))
  }
  log_message(cc, " done")
}
write_aggregate_csv(prev, file.path(results_dir, "V39_04_component_prevalence_t0.csv"))
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V39_04_vulnerability_HRs_given_cardiometabolic.csv"))
write_aggregate_csv(bind_rows(test_rows), file.path(results_dir, "V39_04_vulnerability_D1_tests.csv"))
write_aggregate_csv(bind_rows(c_rows), file.path(results_dir, "V39_04_fourlevel_vs_counts_C.csv"))
log_message("===== V39 script 04 finished =====")
