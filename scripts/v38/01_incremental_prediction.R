#!/usr/bin/env Rscript
# V38 script 01: exploratory incremental predictive performance.
#   Model 0: covariates only; Model A: current T0 joint state + covariates;
#   Model B: Model A + historical T-4 joint state;
#   Count C: current component counts + covariates; Count D: Count C + historical counts.
# Same primary sample (n = 22,270), same 30 MICE imputations (cholst-corrected),
# same covariates and Cox specification as V35/V36. Writes aggregate CSVs only.
args <- commandArgs(trailingOnly = TRUE)
test_mode <- length(args) > 0 && args[[1]] == "test"
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v38_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(riskRegression); library(parallel) })
session_stamp("01_incremental_prediction")
log_message("===== V38 script 01 start; test_mode=", test_mode, " =====")

horizon <- 5
boot_per_imp <- if (test_mode) 1L else 7L      # 7 x 30 = 210 bootstrap replicates per cohort
n_imp_use <- if (test_mode) 2L else 30L
n_cores <- 11L
thresholds <- seq(0.05, 0.30, by = 0.05)
prefix <- if (test_mode) "TEST_V38_01_" else "V38_01_"

primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
stopifnot(nrow(primary) == 22270L, sum(primary$incident_cvd) == 4125L)
imputations <- readRDS(mice_path)
stopifnot(identical(names(imputations), cohorts), all(vapply(imputations, function(x) x$m, numeric(1)) == 30))

add_eval <- function(z) {
  z %>% mutate(
    # censored participants were seen event-free at their last interview year;
    # shifting censoring by 0.01 y keeps them in the risk set at that year (Cox fit unchanged).
    time_eval = followup_years + ifelse(incident_cvd == 1L, 0, 0.01),
    cm_t0 = as.numeric(cardiometabolic_components_t0),
    vuln_t0 = as.numeric(ageing_components_t0),
    cm_tm4 = as.numeric(cardiometabolic_components_tminus4),
    vuln_tm4 = as.numeric(ageing_components_tminus4)
  )
}

completed <- lapply(imputations, function(imp) {
  lapply(seq_len(n_imp_use), function(i) add_eval(prepare_factors(mice::complete(imp, i))))
})

lhs <- "Surv(time_eval, incident_cvd) ~ "
forms <- list(
  M0 = as.formula(paste0(lhs, covariate_rhs)),
  A  = as.formula(paste0(lhs, "joint_t0 + ", covariate_rhs)),
  B  = as.formula(paste0(lhs, "joint_t0 + joint_tminus4 + ", covariate_rhs)),
  CC = as.formula(paste0(lhs, "cm_t0 + vuln_t0 + ", covariate_rhs)),
  CD = as.formula(paste0(lhs, "cm_t0 + vuln_t0 + cm_tm4 + vuln_tm4 + ", covariate_rhs))
)
model_labels <- c(M0 = "Covariates only", A = "Model A: current joint state",
                  B = "Model B: current + historical joint state",
                  CC = "Count model: current counts", CD = "Count model: current + historical counts")
contrasts_def <- list(c("A", "B"), c("CC", "CD"), c("M0", "A"), c("M0", "CC"))

fit_all <- function(z) lapply(forms, function(f) coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE, model = TRUE))

risk5 <- function(fit, newdata) {
  h <- basehaz(fit, centered = FALSE)
  h0 <- if (any(h$time <= horizon)) max(h$hazard[h$time <= horizon]) else 0
  lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
  1 - exp(-h0 * exp(lp))
}

km_risk <- function(time, status, t = horizon) {
  if (length(time) == 0) return(NA_real_)
  s <- survfit(Surv(time, status) ~ 1)
  ss <- summary(s, times = t, extend = TRUE)$surv
  1 - ss
}

score_metrics <- function(fits, z, se = TRUE) {
  sc <- Score(fits, formula = Hist(time_eval, incident_cvd) ~ 1, data = z, times = horizon,
              metrics = c("auc", "brier"), summary = "ipa", contrasts = TRUE, null.model = TRUE,
              se.fit = se, conf.int = se, cens.model = "km", split.method = "none", progress.bar = NULL)
  list(auc = as_tibble(sc$AUC$score), brier = as_tibble(sc$Brier$score),
       dauc = as_tibble(sc$AUC$contrasts), dbrier = as_tibble(sc$Brier$contrasts))
}

# ---------------------------------------------------------------------------
# Apparent performance in each imputation
# ---------------------------------------------------------------------------
per_imp <- function(cc, m) {
  z <- completed[[cc]][[m]]
  fits <- fit_all(z)
  # Harrell C with joint covariance (survival::concordance on several fits)
  cobj <- survival::concordance(fits$M0, fits$A, fits$B, fits$CC, fits$CD)
  cval <- setNames(cobj$concordance, names(forms)); cvar <- cobj$var
  dimnames(cvar) <- list(names(forms), names(forms))
  c_rows <- tibble(cohort = cc, imputation = m, metric = "Harrell C", model = names(forms),
                   estimate = cval, se = sqrt(diag(cvar)))
  dc_rows <- bind_rows(lapply(contrasts_def, function(p) tibble(
    cohort = cc, imputation = m, metric = "Delta Harrell C", model = paste0(p[2], " vs ", p[1]),
    estimate = cval[p[2]] - cval[p[1]],
    se = sqrt(cvar[p[1], p[1]] + cvar[p[2], p[2]] - 2 * cvar[p[1], p[2]]))))
  sm <- score_metrics(fits, z, se = TRUE)
  auc_rows <- sm$auc %>% transmute(cohort = cc, imputation = m, metric = "AUC(5y)", model = as.character(model), estimate = AUC, se = se)
  bri_rows <- sm$brier %>% transmute(cohort = cc, imputation = m, metric = "Brier(5y)", model = as.character(model), estimate = Brier, se = se)
  ipa_rows <- sm$brier %>% transmute(cohort = cc, imputation = m, metric = "IPA(5y)", model = as.character(model), estimate = IPA, se = NA_real_)
  pick <- function(d, val, nm) bind_rows(lapply(contrasts_def, function(pr) {
    tgt <- pr[2]; ref <- pr[1]
    r <- d[as.character(d$model) == tgt & as.character(d$reference) == ref, , drop = FALSE]
    stopifnot(nrow(r) == 1)
    tibble(cohort = cc, imputation = m, metric = nm, model = paste0(tgt, " vs ", ref), estimate = r[[val]][1], se = r$se[1])
  }))
  dauc_rows <- pick(sm$dauc, "delta.AUC", "Delta AUC(5y)")
  dbri_rows <- pick(sm$dbrier, "delta.Brier", "Delta Brier(5y)")
  # calibration: deciles, O/E, and net benefit (apparent)
  cal_rows <- list(); nb_rows <- list(); oe_rows <- list()
  for (mm in names(forms)) {
    p <- risk5(fits[[mm]], z)
    obs <- km_risk(z$time_eval, z$incident_cvd)
    oe_rows[[mm]] <- tibble(cohort = cc, imputation = m, metric = "Observed/expected 5y risk", model = mm,
                            estimate = obs / mean(p), se = NA_real_)
    dec <- dplyr::ntile(p, 10)
    cal_rows[[mm]] <- bind_rows(lapply(1:10, function(k) {
      ix <- dec == k
      tibble(cohort = cc, imputation = m, model = mm, decile = k, n = sum(ix),
             mean_predicted = mean(p[ix]), observed_km = km_risk(z$time_eval[ix], z$incident_cvd[ix]))
    }))
    nb_rows[[mm]] <- bind_rows(lapply(thresholds, function(pt) {
      hi <- p >= pt
      tp_fp <- if (any(hi)) { r <- km_risk(z$time_eval[hi], z$incident_cvd[hi]); c(mean(hi) * r, mean(hi) * (1 - r)) } else c(0, 0)
      tibble(cohort = cc, imputation = m, model = mm, threshold = pt,
             net_benefit = tp_fp[1] - tp_fp[2] * pt / (1 - pt),
             treat_all = obs - (1 - obs) * pt / (1 - pt), prop_above = mean(hi))
    }))
  }
  list(metrics = bind_rows(c_rows, dc_rows, auc_rows, bri_rows, ipa_rows, dauc_rows, dbri_rows, bind_rows(oe_rows)),
       calibration = bind_rows(cal_rows), net_benefit = bind_rows(nb_rows),
       repro = tibble(cohort = cc, imputation = m, term = names(coef(fits$B)), coef = unname(coef(fits$B)), var = diag(vcov(fits$B))),
       fitB = { f <- fits$B; f$call$formula <- forms$B; f })
}

# ---------------------------------------------------------------------------
# Bootstrap optimism (Harrell): fit on bootstrap sample, test on original imputed data
# ---------------------------------------------------------------------------
boot_one <- function(cc, m, b) {
  set.seed(20260713 + 1000L * m + b + match(cc, cohorts) * 100000L)
  z <- completed[[cc]][[m]]
  zb <- z[sample.int(nrow(z), replace = TRUE), , drop = FALSE]
  fb <- tryCatch(fit_all(zb), error = function(e) NULL)
  if (is.null(fb)) return(NULL)
  out <- list()
  for (mm in names(forms)) {
    lp_b <- predict(fb[[mm]], newdata = zb, type = "lp")
    lp_o <- predict(fb[[mm]], newdata = z, type = "lp")
    c_app <- survival::concordance(Surv(time_eval, incident_cvd) ~ lp_b, data = cbind(zb, lp_b = lp_b), reverse = TRUE)$concordance
    c_test <- survival::concordance(Surv(time_eval, incident_cvd) ~ lp_o, data = cbind(z, lp_o = lp_o), reverse = TRUE)$concordance
    slope <- unname(coef(coxph(Surv(time_eval, incident_cvd) ~ lp_o, data = cbind(z, lp_o = lp_o))))
    out[[mm]] <- tibble(model = mm, c_app = c_app, c_test = c_test, slope_test = slope)
  }
  sa <- score_metrics(fb, zb, se = FALSE); so <- score_metrics(fb, z, se = FALSE)
  g <- function(s, nm, val) s %>% filter(as.character(model) != "Null model") %>% transmute(model = as.character(model), !!nm := .data[[val]])
  bind_rows(out) %>%
    left_join(g(sa$auc, "auc_app", "AUC"), by = "model") %>% left_join(g(so$auc, "auc_test", "AUC"), by = "model") %>%
    left_join(g(sa$brier, "brier_app", "Brier"), by = "model") %>% left_join(g(so$brier, "brier_test", "Brier"), by = "model") %>%
    mutate(cohort = cc, imputation = m, replicate = b, .before = 1)
}

t_start <- Sys.time()
app_list <- list(); boot_list <- list()
for (cc in cohorts) {
  log_message("Apparent performance: ", cc)
  res <- mclapply(seq_len(n_imp_use), function(m) per_imp(cc, m), mc.cores = min(n_cores, n_imp_use))
  bad <- vapply(res, inherits, logical(1), "try-error"); if (any(bad)) stop("per_imp failed: ", res[bad][[1]])
  app_list[[cc]] <- res
  log_message("Bootstrap optimism: ", cc, " (", boot_per_imp * n_imp_use, " replicates)")
  grid <- expand.grid(m = seq_len(n_imp_use), b = seq_len(boot_per_imp))
  br <- mclapply(seq_len(nrow(grid)), function(i) tryCatch(boot_one(cc, grid$m[i], grid$b[i]), error = function(e) NULL),
                 mc.cores = n_cores, mc.preschedule = FALSE)
  boot_list[[cc]] <- bind_rows(br)
  log_message("  ", cc, " done; elapsed min: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1))
}

metrics <- bind_rows(lapply(app_list, function(r) bind_rows(lapply(r, `[[`, "metrics"))))
calib <- bind_rows(lapply(app_list, function(r) bind_rows(lapply(r, `[[`, "calibration"))))
nb <- bind_rows(lapply(app_list, function(r) bind_rows(lapply(r, `[[`, "net_benefit"))))
repro <- bind_rows(lapply(app_list, function(r) bind_rows(lapply(r, `[[`, "repro"))))
boots <- bind_rows(boot_list)

# Pipeline check: Model B current dual-high HR pooled by Rubin's rules
rubin <- function(est, se) {
  m <- length(est); qbar <- mean(est)
  w <- if (all(is.na(se))) NA_real_ else mean(se^2)
  b <- if (m > 1) var(est) else 0
  t <- if (is.na(w)) NA_real_ else w + (1 + 1 / m) * b
  tibble(n_imputations = m, estimate = qbar, within_var = w, between_var = b, total_se = sqrt(t),
         lower = qbar - 1.96 * sqrt(t), upper = qbar + 1.96 * sqrt(t))
}
repro_pooled <- bind_rows(lapply(cohorts, function(cc) {
  fl <- lapply(app_list[[cc]], `[[`, "fitB")
  pool_coefficients(fl, cc, "Model B (V38 refit)") %>% filter(term == "joint_t0Dual high")
})) %>% mutate(hr_95ci = adjusted_hr_95ci, v35_target = unname(v35_target_dual_high[cohort]), matches = hr_95ci == v35_target)
log_message("Reproduction:\n", paste(capture.output(print(repro_pooled %>% select(cohort, hr_95ci, v35_target, matches))), collapse = "\n"))

pooled <- metrics %>% group_by(cohort, metric, model) %>%
  group_modify(~ rubin(.x$estimate, .x$se)) %>% ungroup() %>%
  mutate(model_label = ifelse(model %in% names(model_labels), model_labels[model], model))

opt <- boots %>% group_by(cohort, model) %>% summarise(
  replicates = n(), imputations_represented = n_distinct(imputation),
  optimism_c = mean(c_app - c_test), optimism_auc = mean(auc_app - auc_test),
  optimism_brier = mean(brier_app - brier_test), calibration_slope_corrected = mean(slope_test),
  calibration_slope_lower = quantile(slope_test, 0.025), calibration_slope_upper = quantile(slope_test, 0.975),
  .groups = "drop")
# optimism of the differences (B - A; CD - CC)
dopt <- bind_rows(lapply(list(c("A", "B"), c("CC", "CD"), c("M0", "A")), function(p) {
  boots %>% filter(model %in% p) %>% select(cohort, imputation, replicate, model, c_app, c_test, auc_app, auc_test, brier_app, brier_test) %>%
    tidyr::pivot_wider(names_from = model, values_from = c(c_app, c_test, auc_app, auc_test, brier_app, brier_test)) %>%
    transmute(cohort, contrast = paste0(p[2], " vs ", p[1]),
              d_c_opt = (.data[[paste0("c_app_", p[2])]] - .data[[paste0("c_app_", p[1])]]) - (.data[[paste0("c_test_", p[2])]] - .data[[paste0("c_test_", p[1])]]),
              d_auc_opt = (.data[[paste0("auc_app_", p[2])]] - .data[[paste0("auc_app_", p[1])]]) - (.data[[paste0("auc_test_", p[2])]] - .data[[paste0("auc_test_", p[1])]]),
              d_brier_opt = (.data[[paste0("brier_app_", p[2])]] - .data[[paste0("brier_app_", p[1])]]) - (.data[[paste0("brier_test_", p[2])]] - .data[[paste0("brier_test_", p[1])]])) %>%
    group_by(cohort, contrast) %>% summarise(replicates = n(), optimism_delta_c = mean(d_c_opt),
                                             optimism_delta_auc = mean(d_auc_opt), optimism_delta_brier = mean(d_brier_opt), .groups = "drop")
}))

summary_tab <- pooled %>% select(cohort, metric, model, model_label, estimate, total_se, lower, upper) %>%
  left_join(opt %>% select(cohort, model, optimism_c, optimism_auc, optimism_brier), by = c("cohort", "model")) %>%
  left_join(dopt %>% rename(model = contrast) %>% select(cohort, model, optimism_delta_c, optimism_delta_auc, optimism_delta_brier), by = c("cohort", "model")) %>%
  mutate(optimism = case_when(metric == "Harrell C" ~ optimism_c, metric == "AUC(5y)" ~ optimism_auc,
                              metric == "Brier(5y)" ~ optimism_brier, metric == "Delta Harrell C" ~ optimism_delta_c,
                              metric == "Delta AUC(5y)" ~ optimism_delta_auc, metric == "Delta Brier(5y)" ~ optimism_delta_brier,
                              TRUE ~ NA_real_),
         optimism_corrected = estimate - optimism) %>%
  select(cohort, metric, model, model_label, estimate, lower, upper, total_se, optimism, optimism_corrected)

calib_pooled <- calib %>% group_by(cohort, model, decile) %>% summarise(n_mean = mean(n), mean_predicted = mean(mean_predicted),
                                                                         observed_km = mean(observed_km), .groups = "drop")
nb_pooled <- nb %>% group_by(cohort, model, threshold) %>% summarise(net_benefit = mean(net_benefit), treat_all = mean(treat_all),
                                                                     prop_above = mean(prop_above), .groups = "drop")
events_by_horizon <- bind_rows(lapply(cohorts, function(cc) {
  z <- completed[[cc]][[1]]
  tibble(cohort = cc, n = nrow(z), events_total = sum(z$incident_cvd),
         events_by_5y = sum(z$incident_cvd == 1 & z$followup_years <= horizon),
         event_years_used = paste(sort(unique(z$followup_years[z$incident_cvd == 1 & z$followup_years <= horizon])), collapse = ";"),
         km_5y_risk = km_risk(z$time_eval, z$incident_cvd))
}))

write_aggregate_csv(repro_pooled, file.path(results_dir, paste0(prefix, "reproduction_check.csv")))
write_aggregate_csv(metrics, file.path(results_dir, paste0(prefix, "metrics_by_imputation.csv")))
write_aggregate_csv(pooled, file.path(results_dir, paste0(prefix, "metrics_pooled_rubin.csv")))
write_aggregate_csv(opt, file.path(results_dir, paste0(prefix, "bootstrap_optimism_by_model.csv")))
write_aggregate_csv(dopt, file.path(results_dir, paste0(prefix, "bootstrap_optimism_of_deltas.csv")))
write_aggregate_csv(summary_tab, file.path(results_dir, paste0(prefix, "incremental_prediction_summary.csv")))
write_aggregate_csv(calib_pooled, file.path(results_dir, paste0(prefix, "calibration_deciles.csv")))
write_aggregate_csv(nb_pooled, file.path(results_dir, paste0(prefix, "net_benefit.csv")))
write_aggregate_csv(events_by_horizon, file.path(results_dir, paste0(prefix, "events_by_horizon.csv")))
log_message("===== V38 script 01 finished; total min: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " =====")
