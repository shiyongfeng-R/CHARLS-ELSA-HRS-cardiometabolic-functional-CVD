#!/usr/bin/env Rscript
# V45 script 03 (post hoc, reviewer-prompted): low word recall and CVD.
#  (a) Score audit: direction (higher total recall = better), threshold, missing coding.
#  (b) Stepwise Cox models for the low-word-recall indicator (wave-year time, as Table S22):
#      M1 age+sex; M2 +education; M3 +smoking, drinking, physical activity, 4 cardiometabolic components;
#      M4 +depressive symptoms, functional and mobility limitation; M4r = M4 + marital status (published specification);
#      M5 = M4r + socioeconomic/health-care variables (residence, hukou, insurance, wealth and income quintiles,
#      recent doctor visit, hospitalisation; cohort-specific availability; missing as a category).
#      Also the continuous recall score (per 1-point lower) and an education interaction.
#  (c) Delta C of vulnerability components with and without low word recall (interview-date time; Table 5 sample).
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v45_jaha_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(riskRegression); library(parallel); library(haven); library(arrow) })
session_stamp("03_word_recall_stepwise"); log_message("== V45 03 start ==")
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dt <- readRDS(dates_path) %>% transmute(cohort = as.character(cohort), id = as.character(id), time_eval = time_date)
imputations <- readRDS(mice_path)
base <- primary %>% mutate(cohort = as.character(cohort)) %>% left_join(dt, by = c("cohort", "id"))
thr_fixed <- c(CHARLS = 5, ELSA = 8, HRS = 7)

# (a) audit
aud <- base %>% mutate(score = as.numeric(cognition_score_t0), flag = num01(cognitive_impairment_t0),
                       thr = thr_fixed[cohort], flag_from_score = as.integer(score <= thr)) %>%
  group_by(cohort) %>% summarise(n = n(), score_missing = sum(is.na(score)), flag_missing = sum(is.na(flag)),
    flag_missing_score_observed = sum(is.na(flag) & !is.na(score)), score_min = min(score, na.rm = TRUE), score_p25 = quantile(score, .25, na.rm = TRUE),
    score_median = median(score, na.rm = TRUE), score_mean = mean(score, na.rm = TRUE), score_sd = sd(score, na.rm = TRUE), score_max = max(score, na.rm = TRUE),
    score_zero_n = sum(score == 0, na.rm = TRUE), threshold = first(thr), flag_pct = 100 * mean(flag == 1, na.rm = TRUE),
    agreement_flag_vs_score_le_threshold = mean(flag == flag_from_score, na.rm = TRUE),
    mean_score_flag1 = mean(score[flag == 1], na.rm = TRUE), mean_score_flag0 = mean(score[flag == 0], na.rm = TRUE),
    agree_fixed_vs_used = mean(num01(cognitive_impairment_fixed_t0) == flag, na.rm = TRUE), .groups = "drop")
write_aggregate_csv(aud, file.path(results_dir, "V45_03_word_recall_audit.csv"))
cross <- base %>% mutate(flag = num01(cognitive_impairment_t0)) %>% group_by(cohort, education = as.character(education)) %>%
  summarise(n = n(), low_recall_pct = 100 * mean(flag == 1, na.rm = TRUE), depressive_pct = 100 * mean(num01(depressive_symptoms_t0) == 1, na.rm = TRUE),
            cvd_events = sum(incident_cvd), .groups = "drop") %>%
  mutate(across(c(low_recall_pct, depressive_pct), ~ ifelse(n <= 9, NA_real_, .x)), n = mask_n(n), cvd_events = mask_n(cvd_events))
write_aggregate_csv(cross, file.path(results_dir, "V45_03_low_recall_by_education.csv"))

# SES / health care
ses <- list()
ch <- read_dta(charls_harmonized, col_select = c("ID", "r3hukou", "h3rural", "r3higov", "r3hipriv", "r3hiothp", "h3atotb", "hh3itot", "r3doctor1m", "r3hosp1y"))
ses$CHARLS <- tibble(cohort = "CHARLS", id = as.character(zap(ch$ID)), residence = as.character(zap(ch$h3rural)), hukou = as.character(zap(ch$r3hukou)),
  insured = case_when(zap(ch$r3higov) == 1 | zap(ch$r3hipriv) == 1 | zap(ch$r3hiothp) == 1 ~ "Yes", !is.na(zap(ch$r3higov)) | !is.na(zap(ch$r3hipriv)) | !is.na(zap(ch$r3hiothp)) ~ "No", TRUE ~ NA_character_),
  wealth = as.numeric(zap(ch$h3atotb)), income = as.numeric(zap(ch$hh3itot)), doctor = as.character(zap(ch$r3doctor1m)), hosp = as.character(zap(ch$r3hosp1y)))
el <- read_dta(elsa_harmonized, col_select = c("idauniq", "r6hipriv", "h6atotb", "h6itot"))
ses$ELSA <- tibble(cohort = "ELSA", id = as.character(zap(el$idauniq)), residence = NA_character_, hukou = NA_character_,
  insured = as.character(zap(el$r6hipriv)), wealth = as.numeric(zap(el$h6atotb)), income = as.numeric(zap(el$h6itot)), doctor = NA_character_, hosp = NA_character_)
rh <- read_parquet(rand_hrs_file, col_select = c("hhidpn", "h10atotb", "h10itot", "r10covr", "r10higov", "r10hosp", "r10doctor"))
hr_slim <- read_csv(file.path(v36_root, "scratch/hrs_ses_slim.csv"), show_col_types = FALSE) %>% transmute(id = sprintf("%.0f", as.numeric(hhidpn)), residence = as.character(h10rural))
ses$HRS <- tibble(cohort = "HRS", id = sprintf("%.0f", as.numeric(rh$hhidpn)), hukou = NA_character_,
  insured = case_when(rh$r10covr == 1 | rh$r10higov == 1 ~ "Yes", !is.na(rh$r10covr) | !is.na(rh$r10higov) ~ "No", TRUE ~ NA_character_),
  wealth = as.numeric(rh$h10atotb), income = as.numeric(rh$h10itot), doctor = as.character(rh$r10doctor), hosp = as.character(rh$r10hosp)) %>%
  left_join(hr_slim, by = "id")
ses <- bind_rows(lapply(ses, function(x) x %>% distinct(cohort, id, .keep_all = TRUE)))
make_q <- function(x) { q <- quantile(x, c(0, .2, .4, .6, .8, 1), na.rm = TRUE); if (length(unique(q)) < 6) return(as.character(dplyr::ntile(x, 5))); as.character(cut(x, unique(q), include.lowest = TRUE, labels = FALSE)) }
base <- base %>% left_join(ses, by = c("cohort", "id")) %>% group_by(cohort) %>% mutate(wealth_q = make_q(wealth), income_q = make_q(income)) %>% ungroup()
fac_m <- function(x) fct_na_value_to_level(factor(ifelse(x %in% c("", "NA"), NA, x)), "Missing")
for (v in c("residence", "hukou", "insured", "wealth_q", "income_q", "doctor", "hosp")) base[[paste0(v, "_f")]] <- fac_m(base[[v]])
ses_aud <- base %>% group_by(cohort) %>% summarise(n = n(), across(c(residence, hukou, insured, wealth, income, doctor, hosp), ~ 100 * mean(is.na(.x)), .names = "{.col}_missing_pct"), .groups = "drop")
write_aggregate_csv(ses_aud, file.path(results_dir, "V45_03_ses_missingness.csv"))

for (v in c(comp_cm, comp_vu)) base[[paste0("f_", v)]] <- as.integer(!is.na(num01(base[[v]])) & num01(base[[v]]) >= 1)
base <- base %>% mutate(recall_lower = -as.numeric(cognition_score_t0))
ses_terms <- function(z) { k <- c("residence_f", "hukou_f", "insured_f", "wealth_q_f", "income_q_f", "doctor_f", "hosp_f"); k[vapply(k, function(v) nlevels(droplevels(z[[v]])) >= 2, logical(1))] }
steps <- function(z) { s5 <- paste(ses_terms(z), collapse = " + ")
  r <- list(M1 = "age + sex", M2 = "age + sex + education",
    M3 = "age + sex + education + smoking + drinking + physical_activity + f_high_bp_domain_t0 + f_adiposity_t0 + f_diabetes_t0 + f_dyslipidemia_t0")
  r$M4 <- paste(r$M3, "+ f_depressive_symptoms_t0 + f_functional_limitation_t0 + f_mobility_limitation_t0")
  r$M4r <- paste(r$M4, "+ marital_status"); r$M5 <- paste(r$M4r, "+", s5); r }
complete_cov <- function(cc, i) {
  ci <- mice::complete(imputations[[cc]], i) %>% mutate(id = as.character(id)) %>% select(id, all_of(imputed_covariates))
  base %>% filter(cohort == cc) %>% select(-all_of(imputed_covariates)) %>% left_join(ci, by = "id") %>% mutate(cohort = cc) %>% prepare_factors()
}
hr_rows <- list(); int_rows <- list(); dc_rows <- list()
for (cc in cohorts) {
  zl <- lapply(1:30, complete_cov, cc = cc); st <- steps(zl[[1]])
  for (tm in c("wave", "date")) {
    lhs <- if (tm == "wave") "Surv(followup_years, incident_cvd) ~ " else "Surv(time_eval, incident_cvd) ~ "
    for (m in names(st)) {
      f <- as.formula(paste0(lhs, "f_cognitive_impairment_t0 + ", st[[m]]))
      hr_rows[[paste(cc, tm, m)]] <- pool_coefficients(lapply(zl, function(z) coxph(f, data = z, ties = "efron")), cc, m) %>%
        filter(term == "f_cognitive_impairment_t0") %>% mutate(time = tm, exposure = "Low word recall (binary)", n = nrow(zl[[1]]), adjustment = st[[m]], .before = 1)
      if (m %in% c("M1", "M4r", "M5")) {
        f2 <- as.formula(paste0(lhs, "recall_lower + ", st[[m]]))
        hr_rows[[paste(cc, tm, m, "cont")]] <- pool_coefficients(lapply(zl, function(z) coxph(f2, data = z[!is.na(z$recall_lower), ], ties = "efron")), cc, m) %>%
          filter(term == "recall_lower") %>% mutate(time = tm, exposure = "Word recall, per 1 point lower (complete score)", n = sum(!is.na(zl[[1]]$recall_lower)), adjustment = st[[m]], .before = 1)
      }
    }
    # education interaction (M4r)
    zz <- lapply(zl, function(z) z %>% mutate(edu2 = factor(ifelse(as.character(education) == "Below high school", "Below high school", "High school or above"))))
    fi <- as.formula(paste0(lhs, "f_cognitive_impairment_t0 * edu2 + ", sub("education", "edu2", st$M4r)))
    fr <- as.formula(paste0(lhs, "f_cognitive_impairment_t0 + ", sub("education", "edu2", st$M4r)))
    fits_i <- lapply(zz, function(z) coxph(fi, data = z, ties = "efron")); fits_r <- lapply(zz, function(z) coxph(fr, data = z, ties = "efron"))
    int_rows[[paste(cc, tm)]] <- d1_result(fits_i, fits_r, "Low word recall x education (2 groups)") %>% mutate(cohort = cc, time = tm, .before = 1)
    for (lev in c("Below high school", "High school or above")) {
      sub_z <- lapply(zz, function(z) z[z$edu2 == lev, ]); if (sum(sub_z[[1]]$incident_cvd) < 30) next
      fs <- as.formula(paste0(lhs, "f_cognitive_impairment_t0 + ", gsub(" \\+ education", "", st$M4r)))
      hr_rows[[paste(cc, tm, lev)]] <- pool_coefficients(lapply(sub_z, function(z) coxph(fs, data = z, ties = "efron")), cc, "M4r within education stratum") %>%
        filter(term == "f_cognitive_impairment_t0") %>% mutate(time = tm, exposure = paste0("Low word recall (binary), ", lev), n = nrow(sub_z[[1]]), adjustment = "M4r without education", .before = 1)
    }
  }
  # (c) delta C with/without low word recall, interview-date time, primary sample (missing component = absent)
  lhs <- "Surv(time_eval, incident_cvd) ~ "; fcm <- paste0("f_", comp_cm); fvu <- paste0("f_", comp_vu)
  forms <- lapply(list(K0 = paste0(lhs, paste(fcm, collapse = " + "), " + ", covariate_rhs),
    K1 = paste0(lhs, paste(c(fcm, fvu), collapse = " + "), " + ", covariate_rhs),
    K1nc = paste0(lhs, paste(c(fcm, setdiff(fvu, "f_cognitive_impairment_t0")), collapse = " + "), " + ", covariate_rhs)), as.formula)
  r <- mclapply(1:30, function(i) { z <- zl[[i]]; fits <- lapply(forms, function(f) coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE, model = TRUE))
    bind_rows(c_with_deltas(fits, list(c("K0", "K1"), c("K0", "K1nc"), c("K1nc", "K1")), cc, i), score5(fits, z, list(c("K0", "K1"), c("K0", "K1nc"), c("K1nc", "K1")), cc, i)) }, mc.cores = 10)
  bad <- vapply(r, inherits, logical(1), "error"); if (any(bad)) stop(conditionMessage(r[bad][[1]]))
  dc_rows[[cc]] <- bind_rows(r); log_message(cc, " done")
}
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V45_03_low_recall_stepwise_HRs.csv"))
write_aggregate_csv(bind_rows(int_rows), file.path(results_dir, "V45_03_low_recall_education_interaction.csv"))
dc <- bind_rows(dc_rows)
write_aggregate_csv(dc %>% group_by(cohort, metric, model) %>% group_modify(~ rubin(.x$estimate, .x$se)) %>% ungroup(),
                    file.path(results_dir, "V45_03_deltaC_without_recall_pooled.csv"))
log_message("== V45 03 finished ==")
