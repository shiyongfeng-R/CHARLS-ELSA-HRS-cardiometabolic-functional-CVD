#!/usr/bin/env Rscript
# V39 script 03: (a) standardised five-year probabilities (Model B) re-estimated with date-based follow-up time,
#   same algorithm as V35 script 23 (Breslow baseline hazard at the largest event time <= 5 y, reference-zero
#   linear predictor; point = mean over 30 imputations; 500 bootstrap replicates, replicate b uses imputation
#   ((b-1) mod 30)+1, participants resampled, Model B refitted, standardised over the bootstrap sample; percentile CI);
# (b) Model A/B Cox estimates with date-based time; (c) conservative CHARLS horizon sensitivity in which first
#   reports at an interview > 5 y after T0 are censored at the previous (negative) interview.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v39_review2_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(parallel); library(riskRegression) })
session_stamp("03_date_based_probabilities_and_hr")
log_message("===== V39 script 03 start =====")
horizon <- 5; B <- 500L; n_cores <- 11L
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dt <- readRDS(file.path(v39_root, "scratch/V39_date_based_times.rds"))
imputations <- readRDS(mice_path)
add_t <- function(z, cc) {
  z %>% mutate(cohort = as.character(cohort), id = as.character(id)) %>%
    left_join(dt %>% filter(cohort == cc) %>% mutate(cohort = as.character(cohort)) %>% select(cohort, id, time_date, time_prev_date), by = c("cohort", "id")) %>%
    mutate(cons_event = as.integer(incident_cvd == 1 & !(time_date > horizon & followup_years <= horizon)),
           cons_time = ifelse(incident_cvd == 1 & time_date > horizon & followup_years <= horizon, time_prev_date, time_date))
}
completed <- setNames(lapply(cohorts, function(cc) lapply(1:30, function(i) add_t(prepare_factors(mice::complete(imputations[[cc]], i)), cc))), cohorts)
fB <- as.formula(paste0("Surv(time_date, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
fA <- as.formula(paste0("Surv(time_date, incident_cvd) ~ joint_t0 + ", covariate_rhs))
fBc <- as.formula(paste0("Surv(cons_time, cons_event) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
fAc <- as.formula(paste0("Surv(cons_time, cons_event) ~ joint_t0 + ", covariate_rhs))
h0_at <- function(fit, t) { h <- basehaz(fit, centered = FALSE); if (!any(h$time <= t)) 0 else max(h$hazard[h$time <= t]) }
std_prob <- function(fit, pop) {
  h0 <- h0_at(fit, horizon)
  one <- function(var, lab) bind_rows(lapply(joint_levels, function(s) { nd <- pop; nd[[var]] <- factor(s, levels = joint_levels)
    tibble(assessment = lab, state = s, probability = mean(1 - exp(-h0 * exp(predict(fit, newdata = nd, type = "lp", reference = "zero"))))) }))
  bind_rows(one("joint_t0", "Current T0 state"), one("joint_tminus4", "Historical T-4 state")) %>% group_by(assessment) %>%
    mutate(risk_difference = probability - probability[state == "Dual low"], risk_ratio = probability / probability[state == "Dual low"]) %>% ungroup()
}
prob_rows <- list(); hr_rows <- list(); glob_rows <- list(); cons_rows <- list()
for (cc in cohorts) {
  comp <- completed[[cc]]
  imp_res <- bind_rows(lapply(1:30, function(i) std_prob(coxph(fB, data = comp[[i]], ties = "efron", model = TRUE, x = TRUE), comp[[i]]) %>% mutate(imputation = i)))
  point <- imp_res %>% group_by(assessment, state) %>% summarise(probability = mean(probability), risk_difference = mean(risk_difference), risk_ratio = mean(risk_ratio), .groups = "drop")
  boot <- bind_rows(mclapply(seq_len(B), function(b) {
    set.seed(20261120 + b + 1e5 * match(cc, cohorts)); i <- ((b - 1L) %% 30L) + 1L; d <- comp[[i]]
    bd <- d[sample.int(nrow(d), replace = TRUE), , drop = FALSE]
    f <- tryCatch(coxph(fB, data = bd, ties = "efron", model = TRUE, x = TRUE), error = function(e) NULL); if (is.null(f)) return(NULL)
    std_prob(f, bd) %>% mutate(replicate = b)
  }, mc.cores = n_cores, mc.preschedule = FALSE))
  ci <- boot %>% group_by(assessment, state) %>% summarise(p_lo = quantile(probability, .025), p_hi = quantile(probability, .975),
    rd_lo = quantile(risk_difference, .025), rd_hi = quantile(risk_difference, .975), rr_lo = quantile(risk_ratio, .025), rr_hi = quantile(risk_ratio, .975),
    successful_replicates = n_distinct(replicate), .groups = "drop")
  prob_rows[[cc]] <- point %>% left_join(ci, by = c("assessment", "state")) %>% mutate(cohort = cc, .before = 1)
  # Cox with date-based time
  fa <- lapply(comp, function(z) coxph(fA, data = z, ties = "efron", model = TRUE, x = TRUE)); fb <- lapply(comp, function(z) coxph(fB, data = z, ties = "efron", model = TRUE, x = TRUE))
  hr_rows[[cc]] <- bind_rows(pool_coefficients(fa, cc, "Model A (date-based time)"), pool_coefficients(fb, cc, "Model B (date-based time)")) %>% filter(grepl("^joint_", term))
  glob_rows[[cc]] <- d1_result(fb, fa, "Historical T-4 state (date-based time)") %>% mutate(cohort = cc, .before = 1)
  # conservative horizon definition: KM risk and apparent B vs A at 5 y (CHARLS is the only affected cohort)
  sc <- lapply(1:30, function(i) { z <- comp[[i]]
    fits <- list(A = coxph(fAc, data = z, ties = "efron", model = TRUE, x = TRUE, y = TRUE), B = coxph(fBc, data = z, ties = "efron", model = TRUE, x = TRUE, y = TRUE))
    s <- Score(fits, formula = Hist(cons_time, cons_event) ~ 1, data = z, times = horizon, metrics = c("auc", "brier"), contrasts = TRUE,
               null.model = FALSE, se.fit = TRUE, conf.int = TRUE, cens.model = "km", split.method = "none", progress.bar = NULL)
    pr <- std_prob(fits$B, z)
    km <- 1 - summary(survfit(Surv(cons_time, cons_event) ~ 1, data = z), times = horizon, extend = TRUE)$surv
    bind_rows(
      as_tibble(s$AUC$score) %>% transmute(metric = "AUC(5y)", model = as.character(model), estimate = AUC, se = se),
      as_tibble(s$Brier$score) %>% transmute(metric = "Brier(5y)", model = as.character(model), estimate = Brier, se = se),
      as_tibble(s$AUC$contrasts) %>% transmute(metric = "Delta AUC(5y)", model = "B vs A", estimate = delta.AUC, se = se),
      as_tibble(s$Brier$contrasts) %>% transmute(metric = "Delta Brier(5y)", model = "B vs A", estimate = delta.Brier, se = se),
      tibble(metric = "KM 5y risk", model = "", estimate = km, se = NA_real_),
      pr %>% filter(state %in% c("Dual low", "Dual high")) %>% transmute(metric = paste0("Std probability: ", assessment, ": ", state), model = "B", estimate = probability, se = NA_real_)
    ) %>% mutate(imputation = i) })
  cons_rows[[cc]] <- bind_rows(sc) %>% group_by(metric, model) %>% summarise(
    est = mean(estimate), w = mean(se^2), b = var(estimate), .groups = "drop") %>%
    mutate(total_se = sqrt(w + (1 + 1/30) * b), lower = est - 1.96 * total_se, upper = est + 1.96 * total_se, cohort = cc, .before = 1) %>%
    mutate(n_reclassified_events = sum(comp[[1]]$incident_cvd == 1 & comp[[1]]$cons_event == 0))
  log_message(cc, " done")
}
write_aggregate_csv(bind_rows(prob_rows), file.path(results_dir, "V39_03_standardised_probabilities_date_based.csv"))
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V39_03_cox_date_based_HRs.csv"))
write_aggregate_csv(bind_rows(glob_rows), file.path(results_dir, "V39_03_cox_date_based_global_tests.csv"))
write_aggregate_csv(bind_rows(cons_rows), file.path(results_dir, "V39_03_conservative_horizon_sensitivity.csv"))
log_message("===== V39 script 03 finished =====")
