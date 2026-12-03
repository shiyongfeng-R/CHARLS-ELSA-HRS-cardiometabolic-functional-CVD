#!/usr/bin/env Rscript
# V45 (JAHA review) post hoc re-analyses: shared paths and helpers.
# Reads the V35 analytic files and V39 date-based times; writes aggregate CSVs only.
# Never writes participant-level rows or identifiers to results/.
Sys.setenv(LANG = "C.UTF-8", LC_ALL = "C.UTF-8")
options(warn = 1, stringsAsFactors = FALSE)
set.seed(20261204)
suppressPackageStartupMessages({
  library(dplyr); library(forcats); library(mice); library(readr); library(survival); library(tidyr)
})
local_root <- "<LOCAL_ROOT>"
charls2  <- file.path(local_root, "charls_2")
v45_root <- file.path(charls2, "dynamic_burden_results_v45_jaha_review_analyses")
v39_root <- file.path(charls2, "dynamic_burden_results_v39_review2_analyses")
v36_root <- file.path(charls2, "dynamic_burden_results_v36_supplementary_analyses")
v35_root <- file.path(charls2, "dynamic_burden_results_v35_ehj_methodological_upgrade")
results_dir <- file.path(v45_root, "results"); logs_dir <- file.path(v45_root, "logs")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE); dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)
v35_data <- file.path(v35_root, "data")
primary_path <- file.path(v35_data, "V35_primary_definitive_classification_dataset.csv")
mice_path <- file.path(v35_data, "V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds")
enriched_path <- file.path(v35_data, "V35_enriched_classification_sensitivity_dataset.csv")
disposition_path <- file.path(v35_data, "V35_participant_disposition_audit_frame.csv")
dates_path <- file.path(v39_root, "scratch/V39_date_based_times.rds")
charls_blood_2015 <- file.path(local_root, "CHARLS数据库详解、变量表与R代码/2015/Blood.dta")
charls_harmonized <- file.path(local_root, "CHARLS数据库详解、变量表与R代码/Harmonized CHARLS/H_CHARLS_D_Data.dta")
elsa_harmonized <- file.path(local_root, "elsa/database/elsa/harm/h_elsa_g3.dta")
elsa_nurse_w6 <- file.path(local_root, "elsa/database/elsa/w6/nurse_6.dta")
hrs_biomk_2010 <- file.path(charls2, "three_cohort_feasibility/hrs_biomarker_extract/BIOMK10BL_R.dta")
rand_hrs_file <- "<HOME>/CoredataWarehouse/parquet/harmonized/table=randhrs1992_2022v2/wave=1992-2022/data.parquet"

cohorts <- c("CHARLS", "ELSA", "HRS")
joint_levels <- c("Dual low", "Cardiometabolic high only", "Multidomain vulnerability high only", "Dual high")
imputed_covariates <- c("marital_status", "education", "smoking", "drinking", "physical_activity")
all_covariates <- c("age", "sex", imputed_covariates)
covariate_rhs <- paste(all_covariates, collapse = " + ")
comp_cm <- c("high_bp_domain_t0", "adiposity_t0", "diabetes_t0", "dyslipidemia_t0")
comp_vu <- c("functional_limitation_t0", "depressive_symptoms_t0", "cognitive_impairment_t0", "mobility_limitation_t0")
horizon <- 5

as_missing_unknown <- function(x) { z <- as.character(x); z[z %in% c("", "Unknown", "Missing", "NA")] <- NA_character_; z }
prepare_factors <- function(d) d %>% mutate(
  cohort = factor(as.character(cohort), levels = cohorts), id = as.character(id),
  sex = factor(as_missing_unknown(sex), levels = c("Female", "Male")),
  marital_status = factor(as_missing_unknown(marital_status), levels = c("Married or partnered", "Other marital status")),
  education = factor(as_missing_unknown(education), levels = c("Below high school", "High school", "College or above")),
  smoking = factor(as_missing_unknown(smoking), levels = c("Never smokers", "Ever smokers")),
  drinking = factor(as_missing_unknown(drinking), levels = c("Never drinkers", "Ever drinkers")),
  physical_activity = factor(as_missing_unknown(physical_activity), levels = c("Light", "Moderate", "Vigorous")),
  joint_tminus4 = factor(as.character(joint_tminus4), levels = joint_levels),
  joint_t0 = factor(as.character(joint_t0), levels = joint_levels),
  incident_cvd = as.integer(incident_cvd))
num01 <- function(x) suppressWarnings(as.numeric(as.character(x)))
zap <- function(x) as.vector(haven::zap_labels(x))

write_aggregate_csv <- function(d, path) {
  id_like <- grepl("(?:^id$|_id$|^key$|hhidpn|idauniq)", names(d), ignore.case = TRUE)
  if (any(id_like) && nrow(d) > 50) stop("Refusing to write identifier-like output: ", path)
  write_csv(d, path, na = ""); message("Wrote ", basename(path), " (", nrow(d), " rows)")
}
log_message <- function(...) { msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", ...); message(msg)
  cat(msg, "\n", file = file.path(logs_dir, "run_messages.log"), append = TRUE) }
session_stamp <- function(script_name) {
  sink(file.path(logs_dir, paste0(script_name, "_sessionInfo.txt"))); cat("script:", script_name, "\n")
  cat("time:", format(Sys.time(), tz = "Pacific/Apia"), "Pacific/Apia\nseed: 20261204\n"); print(sessionInfo()); sink() }
mask_n <- function(n) ifelse(is.na(n), NA_character_, ifelse(n <= 9, "<=9", as.character(as.integer(n))))

# Rubin pooling of a scalar with within-imputation SE
rubin <- function(est, se = NULL) {
  m <- length(est); qbar <- mean(est); b <- if (m > 1) var(est) else 0
  w <- if (is.null(se) || all(is.na(se))) NA_real_ else mean(se^2)
  t <- if (is.na(w)) NA_real_ else w + (1 + 1 / m) * b
  tibble(n_imputations = m, estimate = qbar, total_se = sqrt(t), lower = qbar - 1.96 * sqrt(t), upper = qbar + 1.96 * sqrt(t))
}
pool_coefficients <- function(fits, cohort, model) {
  pooled <- mice::pool(mice::as.mira(fits))
  summary(pooled, conf.int = TRUE, exponentiate = TRUE) %>% as_tibble() %>%
    transmute(cohort = cohort, model = model, term = as.character(term), hr = estimate, hr_lower = `2.5 %`, hr_upper = `97.5 %`, p_value = p.value,
              hr_95ci = sprintf("%.2f (%.2f–%.2f)", hr, hr_lower, hr_upper))
}
d1_result <- function(full_fits, reduced_fits, label) {
  out <- tryCatch(mice::D1(mice::as.mira(full_fits), mice::as.mira(reduced_fits)), error = function(e) e)
  if (inherits(out, "error")) return(tibble(test = label, statistic = NA_real_, df1 = NA_real_, p_value = NA_real_, note = conditionMessage(out)))
  r <- out$result[1, ]
  tibble(test = label, statistic = unname(r[["F.value"]]), df1 = unname(r[["df1"]]), p_value = unname(r[["P(>F)"]]), note = NA_character_)
}
# Harrell C of several Cox fits with joint covariance; returns C and pairwise deltas
c_with_deltas <- function(fits, contrasts, cc, m) {
  k <- do.call(survival::concordance, c(unname(fits), list(timewt = "n")))
  cval <- setNames(k$concordance, names(fits)); v <- k$var; dimnames(v) <- list(names(fits), names(fits))
  bind_rows(
    tibble(cohort = cc, imputation = m, metric = "Harrell C", model = names(fits), estimate = cval, se = sqrt(diag(v))),
    bind_rows(lapply(contrasts, function(p) tibble(cohort = cc, imputation = m, metric = "Delta Harrell C",
      model = paste0(p[2], " vs ", p[1]), estimate = cval[[p[2]]] - cval[[p[1]]],
      se = sqrt(v[p[1], p[1]] + v[p[2], p[2]] - 2 * v[p[1], p[2]])))))
}
# 5-year AUC/Brier (+ deltas) with riskRegression::Score (IPCW, KM censoring)
score5 <- function(fits, z, contrasts, cc, m, time_var = "time_eval") {
  f <- as.formula(paste0("Hist(", time_var, ", incident_cvd) ~ 1"))
  sc <- riskRegression::Score(fits, formula = f, data = z, times = horizon, metrics = c("auc", "brier"), summary = "ipa",
    contrasts = TRUE, null.model = TRUE, se.fit = TRUE, conf.int = TRUE, cens.model = "km", split.method = "none", progress.bar = NULL)
  auc <- as_tibble(sc$AUC$score); bri <- as_tibble(sc$Brier$score); da <- as_tibble(sc$AUC$contrasts); db <- as_tibble(sc$Brier$contrasts)
  pick <- function(d, val, nm) bind_rows(lapply(contrasts, function(pr) {
    r <- d[as.character(d$model) == pr[2] & as.character(d$reference) == pr[1], , drop = FALSE]; s <- 1
    if (nrow(r) == 0) { r <- d[as.character(d$model) == pr[1] & as.character(d$reference) == pr[2], , drop = FALSE]; s <- -1 }
    tibble(cohort = cc, imputation = m, metric = nm, model = paste0(pr[2], " vs ", pr[1]), estimate = s * r[[val]][1], se = r$se[1]) }))
  bind_rows(
    auc %>% transmute(cohort = cc, imputation = m, metric = "AUC(5y)", model = as.character(model), estimate = AUC, se = se),
    bri %>% transmute(cohort = cc, imputation = m, metric = "Brier(5y)", model = as.character(model), estimate = Brier, se = se),
    pick(da, "delta.AUC", "Delta AUC(5y)"), pick(db, "delta.Brier", "Delta Brier(5y)"))
}
risk5 <- function(fit, newdata) {
  h <- basehaz(fit, centered = FALSE); h0 <- if (any(h$time <= horizon)) max(h$hazard[h$time <= horizon]) else 0
  1 - exp(-h0 * exp(predict(fit, newdata = newdata, type = "lp", reference = "zero")))
}
km_risk <- function(time, status, t = horizon) {
  if (length(time) == 0) return(NA_real_); 1 - summary(survfit(Surv(time, status) ~ 1), times = t, extend = TRUE)$surv }
nb_fun <- function(p, time, status, thr) { obs <- km_risk(time, status)
  bind_rows(lapply(thr, function(pt) { hi <- p >= pt
    tp_fp <- if (any(hi)) { r <- km_risk(time[hi], status[hi]); c(mean(hi) * r, mean(hi) * (1 - r)) } else c(0, 0)
    tibble(threshold = pt, net_benefit = tp_fp[1] - tp_fp[2] * pt / (1 - pt), treat_all = obs - (1 - obs) * pt / (1 - pt)) })) }
# bootstrap optimism (refit in bootstrap sample, test in original) for C, slope, O/E
boot_validate <- function(forms, z, B, seed, time_var = "time_eval") {
  set.seed(seed); obs <- km_risk(z[[time_var]], z$incident_cvd)
  bind_rows(lapply(seq_len(B), function(b) {
    zb <- z[sample.int(nrow(z), replace = TRUE), , drop = FALSE]
    bind_rows(lapply(names(forms), function(mm) {
      fb <- tryCatch(coxph(forms[[mm]], data = zb, ties = "efron", x = TRUE, y = TRUE, model = TRUE), error = function(e) NULL)
      if (is.null(fb)) return(NULL)
      lp_b <- predict(fb, newdata = zb, type = "lp"); lp_o <- predict(fb, newdata = z, type = "lp")
      c_app <- survival::concordance(as.formula(paste0("Surv(", time_var, ", incident_cvd) ~ lp")), data = cbind(zb, lp = lp_b), reverse = TRUE)$concordance
      c_test <- survival::concordance(as.formula(paste0("Surv(", time_var, ", incident_cvd) ~ lp")), data = cbind(z, lp = lp_o), reverse = TRUE)$concordance
      slope <- unname(coef(coxph(as.formula(paste0("Surv(", time_var, ", incident_cvd) ~ lp")), data = cbind(z, lp = lp_o))))
      tibble(replicate = b, model = mm, c_app = c_app, c_test = c_test, slope_test = slope, oe_test = obs / mean(risk5(fb, z)))
    })) }))
}
