#!/usr/bin/env Rscript
# V45 script 02 (post hoc, reviewer-prompted): functional-vulnerability increment beyond an enhanced
# conventional-risk-factor base model.
#  Sample A (all participants with measured SBP and BMI at T0):
#    E0  = covariates (age, sex, marital, education, smoking, drinking, physical activity)
#          + natural splines (3 df) of continuous measured SBP and BMI + antihypertensive treatment
#          + diabetes + dyslipidaemia (diagnosis/treatment);  E1 = E0 + 4 vulnerability components;
#    E1nc = E0 + 3 vulnerability components (without low word recall).
#  Sample B (biomarker subsample with T0 total cholesterol, HDL cholesterol and HbA1c; eGFR where available):
#    B0 = E0 + biomarkers;  B1 = B0 + 4 vulnerability components  (same participants for every comparison).
# Metrics: Harrell C and deltas (Rubin), 5-year AUC/Brier and deltas (IPCW), O/E, bootstrap optimism-corrected
# calibration slope, net benefit 5%-30%. Interview-date follow-up. Aggregates only.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v45_jaha_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(riskRegression); library(parallel); library(splines); library(haven) })
session_stamp("02_enhanced_base_model"); log_message("== V45 02 start ==")
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dt <- readRDS(dates_path) %>% transmute(cohort = as.character(cohort), id = as.character(id), time_eval = time_date)
imputations <- readRDS(mice_path)
base <- primary %>% mutate(cohort = as.character(cohort)) %>% left_join(dt, by = c("cohort", "id"))

# ---- audit: are the unsuffixed clinical columns the T0 measurements? (aggregate agreement only)
audit <- base %>% group_by(cohort) %>% summarise(n = n(),
  agree_hbp_vs_hbp_t0 = mean(num01(high_bp_domain) == num01(high_bp_domain_t0), na.rm = TRUE),
  agree_adip_vs_adip_t0 = mean(num01(adiposity) == num01(adiposity_t0), na.rm = TRUE),
  agree_bmi30_vs_adip_t0 = mean(as.integer(as.numeric(bmi) >= 30) == num01(adiposity_t0), na.rm = TRUE),
  sbp_missing = sum(is.na(as.numeric(sbp))), sbp_mean = mean(as.numeric(sbp), na.rm = TRUE), sbp_sd = sd(as.numeric(sbp), na.rm = TRUE),
  bmi_missing = sum(is.na(as.numeric(bmi))), bmi_mean = mean(as.numeric(bmi), na.rm = TRUE), bmi_sd = sd(as.numeric(bmi), na.rm = TRUE),
  rxhibp_missing = sum(is.na(num01(rxhibp))), rxhibp_pct = 100 * mean(num01(rxhibp) == 1, na.rm = TRUE),
  measured_high_bp_pct = 100 * mean(num01(measured_high_bp) == 1, na.rm = TRUE), .groups = "drop")
write_aggregate_csv(audit, file.path(results_dir, "V45_02_clinical_variable_audit.csv"))

# ---- T0 biomarkers
id_schemes <- function(raw) { x <- trimws(as.character(raw)); xn <- suppressWarnings(as.numeric(x))
  list(raw = x, pad9 = ifelse(is.finite(xn), sprintf("%09.0f", xn), x), pad10 = ifelse(is.finite(xn), sprintf("%010.0f", xn), x),
       pad11 = ifelse(is.finite(xn), sprintf("%011.0f", xn), x), pad12 = ifelse(is.finite(xn), sprintf("%012.0f", xn), x), drop0 = sub("^0+", "", x)) }
best_ids <- function(raw, target) { s <- id_schemes(raw); r <- vapply(s, function(v) mean(target %in% v), numeric(1)); s[[which.max(r)]] }
rng <- function(x, lo, hi) { x <- as.numeric(x); x[!is.finite(x) | x < lo | x > hi] <- NA; x }
egfr_cr <- function(scr, age, female) { k <- ifelse(female, 0.7, 0.9); a <- ifelse(female, -0.241, -0.302)
  142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.200) * 0.9938^age * ifelse(female, 1.012, 1) }
egfr_cys <- function(cys, age, female) 133 * pmin(cys / 0.8, 1)^(-0.499) * pmax(cys / 0.8, 1)^(-1.328) * 0.996^age * ifelse(female, 0.932, 1)
bio <- list()
tg <- unique(base$id[base$cohort == "CHARLS"]); b15 <- read_dta(charls_blood_2015)
bio$CHARLS <- tibble(cohort = "CHARLS", id = best_ids(zap(b15$ID), tg), tc = rng(zap(b15$bl_cho), 50, 500), hdl = rng(zap(b15$bl_hdl), 5, 200),
  hba1c = rng(zap(b15$bl_hbalc), 3, 20), scr = rng(zap(b15$bl_crea), 0.2, 15), cys = NA_real_) %>% distinct(id, .keep_all = TRUE)
tg <- unique(base$id[base$cohort == "ELSA"]); n6 <- read_dta(elsa_nurse_w6, col_select = c("idauniq", "chol", "hdl", "hba1c"))
h6 <- rng(zap(n6$hba1c), 3, 200); h6 <- ifelse(!is.na(h6) & h6 > 15, h6 / 10.929 + 2.15, h6)
bio$ELSA <- tibble(cohort = "ELSA", id = best_ids(zap(n6$idauniq), tg), tc = rng(zap(n6$chol), 1, 15) * 38.67, hdl = rng(zap(n6$hdl), 0.1, 6) * 38.67,
  hba1c = rng(h6, 3, 20), scr = NA_real_, cys = NA_real_) %>% distinct(id, .keep_all = TRUE)
tg <- unique(base$id[base$cohort == "HRS"]); h10 <- read_dta(hrs_biomk_2010)
bio$HRS <- tibble(cohort = "HRS", id = best_ids(paste0(zap(h10$HHID), zap(h10$PN)), tg), tc = rng(zap(h10$MTC_ADJ), 50, 500), hdl = rng(zap(h10$MHDL_ADJ), 5, 200),
  hba1c = rng(zap(h10$MA1C_ADJ), 3, 20), scr = NA_real_, cys = rng(zap(h10$MCYSC_ADJ), 0.2, 8)) %>% distinct(id, .keep_all = TRUE)
base <- base %>% left_join(bind_rows(bio), by = c("cohort", "id")) %>%
  mutate(female = as.character(sex) == "Female",
         egfr = case_when(cohort == "CHARLS" ~ egfr_cr(scr, age, female), cohort == "HRS" ~ egfr_cys(cys, age, female), TRUE ~ NA_real_))
bio_audit <- base %>% group_by(cohort) %>% summarise(n = n(), tc_available = sum(!is.na(tc)), hdl_available = sum(!is.na(hdl)),
  hba1c_available = sum(!is.na(hba1c)), egfr_available = sum(!is.na(egfr)), tc_mean = mean(tc, na.rm = TRUE), hdl_mean = mean(hdl, na.rm = TRUE),
  hba1c_mean = mean(hba1c, na.rm = TRUE), egfr_mean = mean(egfr, na.rm = TRUE), .groups = "drop")
write_aggregate_csv(bio_audit, file.path(results_dir, "V45_02_biomarker_audit.csv"))

for (v in c(comp_cm, comp_vu)) base[[paste0("f_", v)]] <- as.integer(!is.na(num01(base[[v]])) & num01(base[[v]]) >= 1)
base <- base %>% mutate(sbp_c = as.numeric(sbp), bmi_c = as.numeric(bmi), rx_bp = as.integer(!is.na(num01(rxhibp)) & num01(rxhibp) == 1))
fvu <- paste0("f_", comp_vu); fvu_nc <- setdiff(fvu, "f_cognitive_impairment_t0")
lhs <- "Surv(time_eval, incident_cvd) ~ "
e0 <- paste0("ns(sbp_c, df = 3) + ns(bmi_c, df = 3) + rx_bp + f_diabetes_t0 + f_dyslipidemia_t0 + ", covariate_rhs)
make_forms <- function(cc, sample) {
  bm <- if (sample == "B") { x <- "ns(tc, df = 3) + ns(hdl, df = 3) + ns(hba1c, df = 3)"; if (cc != "ELSA") x <- paste0(x, " + ns(egfr, df = 3)"); x } else NULL
  b0 <- paste(c(e0, bm), collapse = " + ")
  out <- list(E0 = paste0(lhs, e0), E1 = paste0(lhs, e0, " + ", paste(fvu, collapse = " + ")), E1nc = paste0(lhs, e0, " + ", paste(fvu_nc, collapse = " + ")))
  if (sample == "B") out <- c(out, list(B0 = paste0(lhs, b0), B1 = paste0(lhs, b0, " + ", paste(fvu, collapse = " + "))))
  lapply(out, as.formula)
}
contr_A <- list(c("E0", "E1"), c("E0", "E1nc")); contr_B <- list(c("E0", "E1"), c("B0", "B1"), c("E0", "B0"))
complete_cov <- function(cc, i, keep_fun) {
  ci <- mice::complete(imputations[[cc]], i) %>% mutate(id = as.character(id)) %>% select(id, all_of(imputed_covariates))
  b <- base %>% filter(cohort == cc) %>% select(-all_of(imputed_covariates)) %>% left_join(ci, by = "id") %>% mutate(cohort = cc) %>% prepare_factors()
  b[keep_fun(b), ]
}
keepA <- function(b) !is.na(b$sbp_c) & !is.na(b$bmi_c)
keepB <- function(b) keepA(b) & !is.na(b$tc) & !is.na(b$hdl) & !is.na(b$hba1c) & (as.character(b$cohort) == "ELSA" | !is.na(b$egfr))
thr <- seq(0.05, 0.30, by = 0.05)
one_imp <- function(cc, i, sample) {
  z <- complete_cov(cc, i, if (sample == "A") keepA else keepB); forms <- make_forms(cc, sample)
  contr <- if (sample == "A") contr_A else contr_B
  fits <- lapply(forms, function(f) coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE, model = TRUE))
  met <- bind_rows(c_with_deltas(fits, contr, cc, i), score5(fits, z, contr, cc, i))
  obs <- km_risk(z$time_eval, z$incident_cvd)
  oe <- bind_rows(lapply(names(fits), function(mm) tibble(cohort = cc, imputation = i, metric = "Observed/expected 5y risk", model = mm, estimate = obs / mean(risk5(fits[[mm]], z)), se = NA_real_)))
  nb <- bind_rows(lapply(names(fits), function(mm) nb_fun(risk5(fits[[mm]], z), z$time_eval, z$incident_cvd, thr) %>% mutate(cohort = cc, imputation = i, model = mm)))
  list(metrics = bind_rows(met, oe) %>% mutate(sample = sample), nb = nb %>% mutate(sample = sample),
       n = tibble(cohort = cc, sample = sample, n = nrow(z), events = sum(z$incident_cvd), events_5y = sum(z$incident_cvd == 1 & z$time_eval <= horizon)))
}
all_met <- list(); all_nb <- list(); all_n <- list(); all_boot <- list(); hr_rows <- list()
for (cc in cohorts) for (s in c("A", "B")) {
  log_message(cc, " sample ", s)
  r <- mclapply(1:30, function(i) tryCatch(one_imp(cc, i, s), error = function(e) e), mc.cores = 10)
  bad <- vapply(r, inherits, logical(1), "error"); if (any(bad)) stop(cc, s, ": ", conditionMessage(r[bad][[1]]))
  all_met[[paste(cc, s)]] <- bind_rows(lapply(r, `[[`, "metrics")); all_nb[[paste(cc, s)]] <- bind_rows(lapply(r, `[[`, "nb")); all_n[[paste(cc, s)]] <- r[[1]]$n
  forms <- make_forms(cc, s)
  # vulnerability HRs in the enhanced model
  zl <- lapply(1:30, function(i) complete_cov(cc, i, if (s == "A") keepA else keepB))
  top <- if (s == "A") "E1" else "B1"
  hr_rows[[paste(cc, s)]] <- pool_coefficients(lapply(zl, function(z) coxph(forms[[top]], data = z, ties = "efron")), cc, paste0(top, " sample ", s)) %>%
    filter(grepl("^f_|rx_bp", term))
  # bootstrap optimism: 10 imputations x 20 replicates
  bt <- mclapply(1:10, function(i) tryCatch(boot_validate(forms[intersect(names(forms), c("E0", "E1", "B0", "B1"))], zl[[i]], 20, 45000 + i + 100 * match(cc, cohorts) + ifelse(s == "A", 0, 50)) %>% mutate(imputation = i), error = function(e) NULL), mc.cores = 10)
  all_boot[[paste(cc, s)]] <- bind_rows(bt) %>% mutate(cohort = cc, sample = s)
}
metrics <- bind_rows(all_met)
pooled <- metrics %>% group_by(sample, cohort, metric, model) %>% group_modify(~ rubin(.x$estimate, .x$se)) %>% ungroup()
boots <- bind_rows(all_boot)
opt <- boots %>% group_by(sample, cohort, model) %>% summarise(replicates = n(), optimism_c = mean(c_app - c_test),
  calibration_slope = mean(slope_test), slope_p025 = quantile(slope_test, .025), slope_p975 = quantile(slope_test, .975),
  oe_test = mean(oe_test), .groups = "drop")
dw <- boots %>% select(sample, cohort, imputation, replicate, model, c_app, c_test) %>% mutate(d = c_app - c_test) %>%
  select(-c_app, -c_test) %>% pivot_wider(names_from = model, values_from = d)
if (!"B1" %in% names(dw)) { dw$B1 <- NA_real_; dw$B0 <- NA_real_ }
dopt <- dw %>% group_by(sample, cohort) %>% summarise(optimism_dC_E1_vs_E0 = mean(E1 - E0, na.rm = TRUE),
  optimism_dC_B1_vs_B0 = mean(B1 - B0, na.rm = TRUE), .groups = "drop")
nb <- bind_rows(all_nb) %>% group_by(sample, cohort, model, threshold) %>% summarise(net_benefit = mean(net_benefit), treat_all = mean(treat_all), .groups = "drop")
write_aggregate_csv(metrics, file.path(results_dir, "V45_02_metrics_by_imputation.csv"))
write_aggregate_csv(pooled, file.path(results_dir, "V45_02_metrics_pooled.csv"))
write_aggregate_csv(opt, file.path(results_dir, "V45_02_bootstrap_calibration.csv"))
write_aggregate_csv(dopt, file.path(results_dir, "V45_02_bootstrap_optimism_deltas.csv"))
write_aggregate_csv(nb, file.path(results_dir, "V45_02_net_benefit.csv"))
write_aggregate_csv(bind_rows(all_n), file.path(results_dir, "V45_02_sample_sizes.csv"))
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V45_02_vulnerability_HRs_enhanced.csv"))
log_message("== V45 02 finished ==")
