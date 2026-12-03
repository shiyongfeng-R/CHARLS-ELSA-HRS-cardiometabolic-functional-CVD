#!/usr/bin/env Rscript
# V45 script 01 (post hoc, reviewer-prompted): Table 5 functional-vulnerability increment
#  (a) restricted to participants with all eight current (T0) components observed (no missing coded as absent);
#  (b) all participants with missing T0 components multiply imputed (component-level MICE, 20 datasets).
# Models: K0 = covariates + 4 cardiometabolic components; K1 = K0 + 4 vulnerability components;
#         K1nc = K0 + 3 vulnerability components excluding low word recall.
# Time scale: interview-date follow-up (as Table 5). Aggregates only.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v45_jaha_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(riskRegression); library(parallel) })
session_stamp("01_complete_components_and_component_mi"); log_message("== V45 01 start ==")
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dt <- readRDS(dates_path) %>% transmute(cohort = as.character(cohort), id = as.character(id), time_eval = time_date)
imputations <- readRDS(mice_path)
base <- primary %>% mutate(cohort = as.character(cohort)) %>% left_join(dt, by = c("cohort", "id"))
stopifnot(!anyNA(base$time_eval))
for (v in c(comp_cm, comp_vu)) base[[paste0("o_", v)]] <- num01(base[[v]])   # observed 0/1/NA
fcm <- paste0("f_", comp_cm); fvu <- paste0("f_", comp_vu); fvu_nc <- setdiff(fvu, "f_cognitive_impairment_t0")
lhs <- "Surv(time_eval, incident_cvd) ~ "
forms <- lapply(list(
  K0 = paste0(lhs, paste(fcm, collapse = " + "), " + ", covariate_rhs),
  K1 = paste0(lhs, paste(c(fcm, fvu), collapse = " + "), " + ", covariate_rhs),
  K1nc = paste0(lhs, paste(c(fcm, fvu_nc), collapse = " + "), " + ", covariate_rhs)), as.formula)
contr <- list(c("K0", "K1"), c("K0", "K1nc"))
complete_cov <- function(cc, i) {
  ci <- mice::complete(imputations[[cc]], i) %>% mutate(id = as.character(id)) %>% select(id, all_of(imputed_covariates))
  b <- base %>% filter(cohort == cc) %>% select(-all_of(imputed_covariates)) %>% left_join(ci, by = "id")
  prepare_factors(b %>% mutate(cohort = cc))
}
fit_metrics <- function(z, cc, m, label) {
  fits <- lapply(forms, function(f) coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE, model = TRUE))
  bind_rows(c_with_deltas(fits, contr, cc, m), score5(fits, z, contr, cc, m)) %>% mutate(analysis = label)
}
res <- list(); hr_rows <- list(); d1_rows <- list(); n_rows <- list()
for (cc in cohorts) {
  # (a) complete-component sample
  log_message(cc, " complete-component analysis")
  dl <- lapply(1:30, function(i) { z <- complete_cov(cc, i)
    keep <- rowSums(is.na(as.data.frame(z[paste0("o_", c(comp_cm, comp_vu))]))) == 0
    z <- z[keep, ]; for (v in c(comp_cm, comp_vu)) z[[paste0("f_", v)]] <- as.integer(z[[paste0("o_", v)]] >= 1); z })
  n_rows[[paste(cc, "cc")]] <- tibble(cohort = cc, analysis = "Complete current components", n = nrow(dl[[1]]), events = sum(dl[[1]]$incident_cvd),
    n_full = sum(base$cohort == cc), n_excluded_missing_component = sum(base$cohort == cc) - nrow(dl[[1]]),
    events_excluded = sum(base$incident_cvd[base$cohort == cc]) - sum(dl[[1]]$incident_cvd))
  r <- mclapply(1:30, function(i) tryCatch(fit_metrics(dl[[i]], cc, i, "Complete current components"), error = function(e) e), mc.cores = 10)
  bad <- vapply(r, inherits, logical(1), "error"); if (any(bad)) stop(conditionMessage(r[bad][[1]]))
  res[[paste(cc, "cc")]] <- bind_rows(r)
  f1 <- lapply(dl, function(z) coxph(forms$K1, data = z, ties = "efron")); f0 <- lapply(dl, function(z) coxph(forms$K0, data = z, ties = "efron"))
  hr_rows[[paste(cc, "cc")]] <- pool_coefficients(f1, cc, "K1, complete current components") %>% filter(grepl("^f_", term))
  d1_rows[[paste(cc, "cc")]] <- d1_result(f1, f0, "Vulnerability components given cardiometabolic components (4 df), complete components") %>% mutate(cohort = cc, .before = 1)
  # (b) component-level multiple imputation
  log_message(cc, " component-level MICE")
  b <- base %>% filter(cohort == cc) %>% mutate(cohort = cc) %>% prepare_factors()
  b$na_haz <- mice::nelsonaalen(as.data.frame(b), time_eval, incident_cvd)
  idat <- b %>% transmute(age, sex, marital_status, education, smoking, drinking, physical_activity, incident_cvd, na_haz,
    sbp = as.numeric(sbp), bmi = as.numeric(bmi),
    across(all_of(paste0("o_", c(comp_cm, comp_vu))), ~ factor(.x, levels = c(0, 1))),
    vuln_hist = factor(as.character(joint_tminus4)))
  meth <- mice::make.method(idat); pred <- mice::make.predictorMatrix(idat)
  # derived adiposity <-> bmi kept as separate predictors; no passive rules (pragmatic)
  set.seed(20261204 + match(cc, cohorts))
  imp <- mice::mice(idat, m = 20, maxit = 10, method = meth, predictorMatrix = pred, printFlag = FALSE)
  miss_tab <- tibble(cohort = cc, variable = names(idat), n_missing = colSums(is.na(idat)), method = meth)
  n_rows[[paste(cc, "mi")]] <- tibble(cohort = cc, analysis = "Component-level multiple imputation", n = nrow(b), events = sum(b$incident_cvd),
    n_full = nrow(b), n_excluded_missing_component = 0L, events_excluded = 0L)
  write_aggregate_csv(miss_tab, file.path(results_dir, paste0("V45_01_component_mi_missingness_", cc, ".csv")))
  dl2 <- lapply(1:20, function(i) { ci <- mice::complete(imp, i); z <- b
    for (v in imputed_covariates) z[[v]] <- ci[[v]]
    for (v in c(comp_cm, comp_vu)) z[[paste0("f_", v)]] <- as.integer(as.character(ci[[paste0("o_", v)]]) == "1"); z })
  r <- mclapply(1:20, function(i) tryCatch(fit_metrics(dl2[[i]], cc, i, "Component-level multiple imputation"), error = function(e) e), mc.cores = 10)
  bad <- vapply(r, inherits, logical(1), "error"); if (any(bad)) stop(conditionMessage(r[bad][[1]]))
  res[[paste(cc, "mi")]] <- bind_rows(r)
  f1 <- lapply(dl2, function(z) coxph(forms$K1, data = z, ties = "efron")); f0 <- lapply(dl2, function(z) coxph(forms$K0, data = z, ties = "efron"))
  hr_rows[[paste(cc, "mi")]] <- pool_coefficients(f1, cc, "K1, component-level MI") %>% filter(grepl("^f_", term))
  d1_rows[[paste(cc, "mi")]] <- d1_result(f1, f0, "Vulnerability components given cardiometabolic components (4 df), component-level MI") %>% mutate(cohort = cc, .before = 1)
  log_message(cc, " done")
}
metrics <- bind_rows(res)
pooled <- metrics %>% group_by(analysis, cohort, metric, model) %>% group_modify(~ rubin(.x$estimate, .x$se)) %>% ungroup()
write_aggregate_csv(metrics, file.path(results_dir, "V45_01_metrics_by_imputation.csv"))
write_aggregate_csv(pooled, file.path(results_dir, "V45_01_metrics_pooled.csv"))
write_aggregate_csv(bind_rows(n_rows), file.path(results_dir, "V45_01_sample_sizes.csv"))
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V45_01_component_HRs.csv"))
write_aggregate_csv(bind_rows(d1_rows), file.path(results_dir, "V45_01_D1_tests.csv"))
log_message("== V45 01 finished ==")
