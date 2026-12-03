#!/usr/bin/env Rscript
# V39 script 02: incremental predictive performance with date-based follow-up time.
#  (i) history increment (Model A vs B; current counts vs current + historical counts), re-estimated;
#  (ii) post hoc: functional-vulnerability increment beyond cardiometabolic information
#       K0: covariates + 4 cardiometabolic components (T0)          K1: K0 + 4 vulnerability components (T0)
#       KC0: covariates + cardiometabolic count                       KC1: KC0 + vulnerability count
#       KH0: covariates + cardiometabolic high (>=2)                  KH1: KH0 + vulnerability high (>=2)
#  Components missing at T0 are coded as absent (lower-bound convention used for the observed component counts).
#  Internal validation: within each of 30 imputed datasets, B bootstrap samples; every model refitted
#  (coefficients and Breslow baseline hazard) in the bootstrap sample and evaluated in that sample and in
#  the original imputed dataset (Harrell optimism). Apparent metrics pooled by Rubin's rules.
args <- commandArgs(trailingOnly = TRUE)
test_mode <- length(args) > 0 && args[[1]] == "test"
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v39_review2_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(riskRegression); library(parallel) })
session_stamp("02_prediction_validation")
log_message("===== V39 script 02 start; test_mode=", test_mode, " =====")

horizon <- 5
boot_per_imp <- if (test_mode) 1L else 34L     # 34 x 30 = 1,020 replicates per cohort
n_imp_use <- if (test_mode) 2L else 30L
n_cores <- 11L
thr_main <- seq(0.05, 0.30, by = 0.05)
thr_wide <- seq(0.01, 0.40, by = 0.01)
prefix <- if (test_mode) "TEST_V39_02_" else "V39_02_"

primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
stopifnot(nrow(primary) == 22270L)
dt <- readRDS(file.path(v39_root, "scratch/V39_date_based_times.rds"))
imputations <- readRDS(mice_path)

comp_cm <- c("high_bp_domain_t0", "adiposity_t0", "diabetes_t0", "dyslipidemia_t0")
comp_vu <- c("functional_limitation_t0", "depressive_symptoms_t0", "cognitive_impairment_t0", "mobility_limitation_t0")
comp_tab <- primary %>% select(cohort, id, all_of(comp_cm), all_of(comp_vu))
fac3 <- function(x) { x <- suppressWarnings(as.numeric(as.character(x))); factor(ifelse(is.na(x), "Missing", ifelse(x >= 1, "Yes", "No")), levels = c("No", "Yes", "Missing")) }

add_eval <- function(z, cc) {
  z <- z %>% mutate(cohort = as.character(cohort), id = as.character(id)) %>%
    left_join(dt %>% filter(cohort == cc) %>% mutate(cohort = as.character(cohort)) %>% select(cohort, id, time_date), by = c("cohort", "id")) %>%
    left_join(comp_tab %>% mutate(cohort = as.character(cohort)), by = c("cohort", "id"), suffix = c("", ".p"))
  stopifnot(!anyNA(z$time_date))
  for (v in c(comp_cm, comp_vu)) {
    f <- fac3(z[[v]])
    f[f == "Missing"] <- "No"   # missing component coded as absent: same lower-bound convention as the component counts
    z[[paste0("f_", v)]] <- as.integer(f == "Yes")
  }
  z %>% mutate(
    time_eval = time_date,
    cm_t0 = as.numeric(cardiometabolic_components_t0), vuln_t0 = as.numeric(ageing_components_t0),
    cm_tm4 = as.numeric(cardiometabolic_components_tminus4), vuln_tm4 = as.numeric(ageing_components_tminus4),
    cm_hi = as.integer(joint_t0 %in% c("Cardiometabolic high only", "Dual high")),
    vu_hi = as.integer(joint_t0 %in% c("Multidomain vulnerability high only", "Dual high")))
}
completed <- setNames(lapply(cohorts, function(cc) {
  lapply(seq_len(n_imp_use), function(i) add_eval(prepare_factors(mice::complete(imputations[[cc]], i)), cc))
}), cohorts)

lhs <- "Surv(time_eval, incident_cvd) ~ "
fcm <- paste(paste0("f_", comp_cm), collapse = " + "); fvu <- paste(paste0("f_", comp_vu), collapse = " + ")
forms <- list(
  M0 = paste0(lhs, covariate_rhs),
  A  = paste0(lhs, "joint_t0 + ", covariate_rhs),
  B  = paste0(lhs, "joint_t0 + joint_tminus4 + ", covariate_rhs),
  CC = paste0(lhs, "cm_t0 + vuln_t0 + ", covariate_rhs),
  CD = paste0(lhs, "cm_t0 + vuln_t0 + cm_tm4 + vuln_tm4 + ", covariate_rhs),
  K0 = paste0(lhs, fcm, " + ", covariate_rhs),
  K1 = paste0(lhs, fcm, " + ", fvu, " + ", covariate_rhs),
  KC0 = paste0(lhs, "cm_t0 + ", covariate_rhs),
  KH0 = paste0(lhs, "cm_hi + ", covariate_rhs),
  KH1 = paste0(lhs, "cm_hi + vu_hi + ", covariate_rhs))
forms <- lapply(forms, as.formula)
# KC1 (cm count + vulnerability count) is identical to CC; contrast CC vs KC0 is reported as KC1 vs KC0.
model_labels <- c(M0 = "Covariates only", A = "Model A: current joint state", B = "Model B: current + historical joint state",
  CC = "Current counts (cardiometabolic + vulnerability)", CD = "Current + historical counts",
  K0 = "Cardiometabolic components", K1 = "Cardiometabolic + vulnerability components",
  KC0 = "Cardiometabolic count", KH0 = "Cardiometabolic high (>=2)", KH1 = "Cardiometabolic high + vulnerability high")
contrasts_def <- list(c("A", "B"), c("CC", "CD"), c("M0", "A"), c("M0", "K0"), c("K0", "K1"), c("KC0", "CC"), c("KH0", "KH1"), c("KH1", "A"))

fit_all <- function(z) lapply(forms, function(f) coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE, model = TRUE))
risk5 <- function(fit, newdata) {
  h <- basehaz(fit, centered = FALSE)
  h0 <- if (any(h$time <= horizon)) max(h$hazard[h$time <= horizon]) else 0
  lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
  1 - exp(-h0 * exp(lp))
}
km_risk <- function(time, status, t = horizon) {
  if (length(time) == 0) return(NA_real_)
  1 - summary(survfit(Surv(time, status) ~ 1), times = t, extend = TRUE)$surv
}
score_metrics <- function(fits, z, se = TRUE) {
  sc <- Score(fits, formula = Hist(time_eval, incident_cvd) ~ 1, data = z, times = horizon,
              metrics = c("auc", "brier"), summary = "ipa", contrasts = TRUE, null.model = TRUE,
              se.fit = se, conf.int = se, cens.model = "km", split.method = "none", progress.bar = NULL)
  list(auc = as_tibble(sc$AUC$score), brier = as_tibble(sc$Brier$score),
       dauc = as_tibble(sc$AUC$contrasts), dbrier = as_tibble(sc$Brier$contrasts))
}
nb_fun <- function(p, z, obs, thr) bind_rows(lapply(thr, function(pt) {
  hi <- p >= pt
  tp_fp <- if (any(hi)) { r <- km_risk(z$time_eval[hi], z$incident_cvd[hi]); c(mean(hi) * r, mean(hi) * (1 - r)) } else c(0, 0)
  tibble(threshold = pt, net_benefit = tp_fp[1] - tp_fp[2] * pt / (1 - pt), treat_all = obs - (1 - obs) * pt / (1 - pt), prop_above = mean(hi))
}))

per_imp <- function(cc, m) {
  z <- completed[[cc]][[m]]
  fits <- fit_all(z)
  cobj <- do.call(survival::concordance, unname(fits))
  cval <- setNames(cobj$concordance, names(forms)); cvar <- cobj$var; dimnames(cvar) <- list(names(forms), names(forms))
  c_rows <- tibble(cohort = cc, imputation = m, metric = "Harrell C", model = names(forms), estimate = cval, se = sqrt(diag(cvar)))
  dc_rows <- bind_rows(lapply(contrasts_def, function(p) tibble(cohort = cc, imputation = m, metric = "Delta Harrell C",
    model = paste0(p[2], " vs ", p[1]), estimate = cval[p[2]] - cval[p[1]],
    se = sqrt(cvar[p[1], p[1]] + cvar[p[2], p[2]] - 2 * cvar[p[1], p[2]]))))
  sm <- score_metrics(fits, z, se = TRUE)
  auc_rows <- sm$auc %>% transmute(cohort = cc, imputation = m, metric = "AUC(5y)", model = as.character(model), estimate = AUC, se = se)
  bri_rows <- sm$brier %>% transmute(cohort = cc, imputation = m, metric = "Brier(5y)", model = as.character(model), estimate = Brier, se = se)
  ipa_rows <- sm$brier %>% transmute(cohort = cc, imputation = m, metric = "IPA(5y)", model = as.character(model), estimate = IPA, se = NA_real_)
  pick <- function(d, val, nm) bind_rows(lapply(contrasts_def, function(pr) {
    r <- d[as.character(d$model) == pr[2] & as.character(d$reference) == pr[1], , drop = FALSE]; sgn <- 1
    if (nrow(r) == 0) { r <- d[as.character(d$model) == pr[1] & as.character(d$reference) == pr[2], , drop = FALSE]; sgn <- -1 }
    stopifnot(nrow(r) == 1)
    tibble(cohort = cc, imputation = m, metric = nm, model = paste0(pr[2], " vs ", pr[1]), estimate = sgn * r[[val]][1], se = r$se[1])
  }))
  dauc_rows <- pick(sm$dauc, "delta.AUC", "Delta AUC(5y)")
  dbri_rows <- pick(sm$dbrier, "delta.Brier", "Delta Brier(5y)")
  obs <- km_risk(z$time_eval, z$incident_cvd)
  cal_rows <- list(); nb_rows <- list(); oe_rows <- list(); rng_rows <- list()
  for (mm in names(forms)) {
    p <- risk5(fits[[mm]], z)
    rng_rows[[mm]] <- tibble(cohort = cc, imputation = m, model = mm, p_min = min(p), p_p01 = quantile(p, .01), p_median = median(p),
                             p_p99 = quantile(p, .99), p_max = max(p), n_na = sum(is.na(p)), n_outside_0_1 = sum(p < 0 | p > 1, na.rm = TRUE))
    oe_rows[[mm]] <- tibble(cohort = cc, imputation = m, metric = "Observed/expected 5y risk", model = mm, estimate = obs / mean(p), se = NA_real_)
    dec <- dplyr::ntile(p, 10)
    cal_rows[[mm]] <- bind_rows(lapply(1:10, function(k) { ix <- dec == k
      tibble(cohort = cc, imputation = m, model = mm, decile = k, n = sum(ix), mean_predicted = mean(p[ix]),
             observed_km = km_risk(z$time_eval[ix], z$incident_cvd[ix])) }))
    nb_rows[[mm]] <- nb_fun(p, z, obs, thr_wide) %>% mutate(cohort = cc, imputation = m, model = mm, .before = 1)
  }
  list(metrics = bind_rows(c_rows, dc_rows, auc_rows, bri_rows, ipa_rows, dauc_rows, dbri_rows, bind_rows(oe_rows)),
       calibration = bind_rows(cal_rows), net_benefit = bind_rows(nb_rows), prange = bind_rows(rng_rows),
       km5 = tibble(cohort = cc, imputation = m, km_5y_risk = obs, events_by_5y = sum(z$incident_cvd == 1 & z$time_eval <= horizon)))
}

boot_one <- function(cc, m, b) {
  set.seed(20261120 + 1000L * m + b + match(cc, cohorts) * 100000L)
  z <- completed[[cc]][[m]]
  zb <- z[sample.int(nrow(z), replace = TRUE), , drop = FALSE]
  fb <- tryCatch(fit_all(zb), error = function(e) NULL)
  if (is.null(fb)) return(NULL)
  obs_o <- km_risk(z$time_eval, z$incident_cvd)
  out <- list()
  for (mm in names(forms)) {
    lp_b <- predict(fb[[mm]], newdata = zb, type = "lp"); lp_o <- predict(fb[[mm]], newdata = z, type = "lp")
    c_app <- survival::concordance(Surv(time_eval, incident_cvd) ~ lp_b, data = cbind(zb, lp_b = lp_b), reverse = TRUE)$concordance
    c_test <- survival::concordance(Surv(time_eval, incident_cvd) ~ lp_o, data = cbind(z, lp_o = lp_o), reverse = TRUE)$concordance
    slope <- unname(coef(coxph(Surv(time_eval, incident_cvd) ~ lp_o, data = cbind(z, lp_o = lp_o))))
    p_o <- risk5(fb[[mm]], z)
    out[[mm]] <- tibble(model = mm, c_app = c_app, c_test = c_test, slope_test = slope, oe_test = obs_o / mean(p_o),
                        p_test_min = min(p_o), p_test_max = max(p_o), p_test_bad = sum(is.na(p_o) | p_o < 0 | p_o > 1))
  }
  sa <- score_metrics(fb, zb, se = FALSE); so <- score_metrics(fb, z, se = FALSE)
  g <- function(s, nm, val) s %>% filter(as.character(model) != "Null model") %>% transmute(model = as.character(model), !!nm := .data[[val]])
  bind_rows(out) %>%
    left_join(g(sa$auc, "auc_app", "AUC"), by = "model") %>% left_join(g(so$auc, "auc_test", "AUC"), by = "model") %>%
    left_join(g(sa$brier, "brier_app", "Brier"), by = "model") %>% left_join(g(so$brier, "brier_test", "Brier"), by = "model") %>%
    mutate(cohort = cc, imputation = m, replicate = b, .before = 1)
}

t_start <- Sys.time(); app_list <- list(); boot_list <- list()
for (cc in cohorts) {
  log_message("Apparent performance: ", cc)
  res <- mclapply(seq_len(n_imp_use), function(m) tryCatch(per_imp(cc, m), error = function(e) e), mc.cores = min(n_cores, n_imp_use))
  bad <- vapply(res, function(r) inherits(r, "error") || inherits(r, "try-error"), logical(1))
  if (any(bad)) stop("per_imp failed: ", conditionMessage(res[bad][[1]]))
  app_list[[cc]] <- res
  log_message("Bootstrap: ", cc, " (", boot_per_imp * n_imp_use, " replicates)")
  grid <- expand.grid(m = seq_len(n_imp_use), b = seq_len(boot_per_imp))
  br <- mclapply(seq_len(nrow(grid)), function(i) tryCatch(boot_one(cc, grid$m[i], grid$b[i]), error = function(e) NULL),
                 mc.cores = n_cores, mc.preschedule = FALSE)
  boot_list[[cc]] <- bind_rows(br)
  log_message("  ", cc, " done; successful replicates: ", n_distinct(paste(boot_list[[cc]]$imputation, boot_list[[cc]]$replicate)),
              "; elapsed min: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1))
}
collect <- function(k) bind_rows(lapply(app_list, function(r) bind_rows(lapply(r, `[[`, k))))
metrics <- collect("metrics"); calib <- collect("calibration"); nb <- collect("net_benefit"); prange <- collect("prange"); km5 <- collect("km5")
boots <- bind_rows(boot_list)

rubin <- function(est, se) {
  m <- length(est); qbar <- mean(est); w <- if (all(is.na(se))) NA_real_ else mean(se^2)
  b <- if (m > 1) var(est) else 0; t <- if (is.na(w)) NA_real_ else w + (1 + 1 / m) * b
  tibble(n_imputations = m, estimate = qbar, within_var = w, between_var = b, total_se = sqrt(t), lower = qbar - 1.96 * sqrt(t), upper = qbar + 1.96 * sqrt(t))
}
pooled <- metrics %>% group_by(cohort, metric, model) %>% group_modify(~ rubin(.x$estimate, .x$se)) %>% ungroup()

opt <- boots %>% group_by(cohort, model) %>% summarise(
  replicates = n(), imputations_represented = n_distinct(imputation),
  optimism_c = mean(c_app - c_test), optimism_c_p025 = quantile(c_app - c_test, .025), optimism_c_p975 = quantile(c_app - c_test, .975),
  optimism_auc = mean(auc_app - auc_test), optimism_brier = mean(brier_app - brier_test),
  calibration_slope_corrected = mean(slope_test), calibration_slope_lower = quantile(slope_test, 0.025), calibration_slope_upper = quantile(slope_test, 0.975),
  oe_test_mean = mean(oe_test), oe_test_lower = quantile(oe_test, .025), oe_test_upper = quantile(oe_test, .975),
  p_test_min = min(p_test_min), p_test_max = max(p_test_max), p_test_bad_total = sum(p_test_bad), .groups = "drop")
dopt <- bind_rows(lapply(contrasts_def, function(p) {
  boots %>% filter(model %in% p) %>% select(cohort, imputation, replicate, model, c_app, c_test, auc_app, auc_test, brier_app, brier_test) %>%
    tidyr::pivot_wider(names_from = model, values_from = c(c_app, c_test, auc_app, auc_test, brier_app, brier_test)) %>%
    transmute(cohort, contrast = paste0(p[2], " vs ", p[1]),
      d_c = (.data[[paste0("c_app_", p[2])]] - .data[[paste0("c_app_", p[1])]]) - (.data[[paste0("c_test_", p[2])]] - .data[[paste0("c_test_", p[1])]]),
      d_auc = (.data[[paste0("auc_app_", p[2])]] - .data[[paste0("auc_app_", p[1])]]) - (.data[[paste0("auc_test_", p[2])]] - .data[[paste0("auc_test_", p[1])]]),
      d_brier = (.data[[paste0("brier_app_", p[2])]] - .data[[paste0("brier_app_", p[1])]]) - (.data[[paste0("brier_test_", p[2])]] - .data[[paste0("brier_test_", p[1])]])) %>%
    group_by(cohort, contrast) %>% summarise(replicates = sum(!is.na(d_c)), optimism_delta_c = mean(d_c, na.rm = TRUE),
      optimism_delta_c_p025 = quantile(d_c, .025, na.rm = TRUE), optimism_delta_c_p975 = quantile(d_c, .975, na.rm = TRUE),
      optimism_delta_auc = mean(d_auc, na.rm = TRUE), optimism_delta_brier = mean(d_brier, na.rm = TRUE), .groups = "drop")
}))
summary_tab <- pooled %>% select(cohort, metric, model, estimate, total_se, lower, upper) %>%
  left_join(opt %>% select(cohort, model, optimism_c, optimism_auc, optimism_brier), by = c("cohort", "model")) %>%
  left_join(dopt %>% rename(model = contrast) %>% select(cohort, model, optimism_delta_c, optimism_delta_auc, optimism_delta_brier), by = c("cohort", "model")) %>%
  mutate(optimism = case_when(metric == "Harrell C" ~ optimism_c, metric == "AUC(5y)" ~ optimism_auc, metric == "Brier(5y)" ~ optimism_brier,
                              metric == "Delta Harrell C" ~ optimism_delta_c, metric == "Delta AUC(5y)" ~ optimism_delta_auc,
                              metric == "Delta Brier(5y)" ~ optimism_delta_brier, TRUE ~ NA_real_),
         optimism_corrected = estimate - optimism,
         model_label = ifelse(model %in% names(model_labels), model_labels[model], model)) %>%
  select(cohort, metric, model, model_label, estimate, lower, upper, total_se, optimism, optimism_corrected)

calib_pooled <- calib %>% group_by(cohort, model, decile) %>% summarise(n_mean = mean(n), mean_predicted = mean(mean_predicted), observed_km = mean(observed_km), .groups = "drop")
nb_pooled <- nb %>% group_by(cohort, model, threshold) %>% summarise(net_benefit = mean(net_benefit), treat_all = mean(treat_all), prop_above = mean(prop_above), .groups = "drop")
prange_pooled <- prange %>% group_by(cohort, model) %>% summarise(p_min = min(p_min), p_p01 = mean(p_p01), p_median = mean(p_median), p_p99 = mean(p_p99),
                                                                 p_max = max(p_max), n_na = sum(n_na), n_outside_0_1 = sum(n_outside_0_1), .groups = "drop")
km5_pooled <- km5 %>% group_by(cohort) %>% summarise(km_5y_risk = mean(km_5y_risk), events_by_5y = first(events_by_5y), .groups = "drop")

write_aggregate_csv(metrics, file.path(results_dir, paste0(prefix, "metrics_by_imputation.csv")))
write_aggregate_csv(pooled, file.path(results_dir, paste0(prefix, "metrics_pooled_rubin.csv")))
write_aggregate_csv(opt, file.path(results_dir, paste0(prefix, "bootstrap_optimism_by_model.csv")))
write_aggregate_csv(dopt, file.path(results_dir, paste0(prefix, "bootstrap_optimism_of_deltas.csv")))
write_aggregate_csv(summary_tab, file.path(results_dir, paste0(prefix, "prediction_summary.csv")))
write_aggregate_csv(calib_pooled, file.path(results_dir, paste0(prefix, "calibration_deciles.csv")))
write_aggregate_csv(nb_pooled, file.path(results_dir, paste0(prefix, "net_benefit.csv")))
write_aggregate_csv(prange_pooled, file.path(results_dir, paste0(prefix, "predicted_risk_range.csv")))
write_aggregate_csv(km5_pooled, file.path(results_dir, paste0(prefix, "km_5y.csv")))
log_message("===== V39 script 02 finished; total min: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " =====")
