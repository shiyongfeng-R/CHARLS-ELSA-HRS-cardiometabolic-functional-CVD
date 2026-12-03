#!/usr/bin/env Rscript
# V45 script 04 (post hoc, reviewer-prompted): interval censoring and the 5-year estimand.
#  (a) Audit of the interview-interval (person-period) construction used by the complementary log-log models:
#      events whose immediately preceding scheduled interview was missed (onset interval misallocated to the
#      last interval) and censored participants with a missed intermediate interview (interval counted as event-free).
#  (b) Interval-censored proportional-hazards models (icenReg; Weibull baseline), Models A and B, 30 imputations:
#      left bound = last attended CVD-free interview before the first report (interview-date time; T0 = 0),
#      right bound = interview of first report; right-censored at the last interview otherwise.
#      Rubin-pooled HRs and multivariate Wald (D1) test of the historical state.
#  (c) Standardised 5-year probability of CVD onset (current state set to each level) under the interval-censored model,
#      with percentile intervals from 200 participant-level bootstrap replicates.
#  (d) Semi-parametric interval-censored Cox (ic_sp, point estimates) in 5 imputations as a check of the Weibull baseline.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v45_jaha_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(icenReg); library(parallel); library(haven); library(arrow) })
select <- dplyr::select
session_stamp("04_interval_censoring_five_year"); log_message("== V45 04 start ==")
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
dts <- readRDS(dates_path) %>% mutate(cohort = as.character(cohort), id = as.character(id))
imputations <- readRDS(mice_path)
base <- primary %>% mutate(cohort = as.character(cohort)) %>% left_join(dts, by = c("cohort", "id"))
waves <- list(CHARLS = c(`2015` = 3, `2018` = 4, `2020` = 5), ELSA = c(`2012` = 6, `2014` = 7, `2016` = 8, `2018` = 9),
              HRS = c(`2010` = 10, `2012` = 11, `2014` = 12, `2016` = 13, `2018` = 14, `2020` = 15))
# attendance flags (inwX) for intermediate waves
att <- list()
ch <- read_dta(charls_harmonized, col_select = c("ID", "inw4")); att$CHARLS <- tibble(cohort = "CHARLS", id = as.character(zap(ch$ID)), a2018 = zap(ch$inw4))
el <- read_dta(elsa_harmonized, col_select = c("idauniq", "inw7", "inw8", "inw9"))
att$ELSA <- tibble(cohort = "ELSA", id = as.character(zap(el$idauniq)), a2014 = zap(el$inw7), a2016 = zap(el$inw8), a2018 = zap(el$inw9))
rh <- read_parquet(rand_hrs_file, col_select = c("hhidpn", "inw11", "inw12", "inw13", "inw14", "inw15"))
att$HRS <- tibble(cohort = "HRS", id = sprintf("%.0f", as.numeric(rh$hhidpn)), a2012 = rh$inw11, a2014 = rh$inw12, a2016 = rh$inw13, a2018 = rh$inw14, a2020 = rh$inw15)
att_long <- bind_rows(lapply(att, function(a) a %>% distinct(cohort, id, .keep_all = TRUE) %>% pivot_longer(starts_with("a"), names_to = "wy", values_to = "attended") %>%
  mutate(wy = as.integer(sub("a", "", wy)), attended = as.integer(as.numeric(attended) == 1))))
t0y <- c(CHARLS = 2015L, ELSA = 2012L, HRS = 2010L)
b2 <- base %>% select(cohort, id, incident_cvd, end_wave_year, time_date, time_prev_date)
prev_info <- b2 %>% inner_join(att_long, by = c("cohort", "id"), relationship = "many-to-many") %>%
  filter(wy > t0y[cohort], wy < end_wave_year) %>% group_by(cohort, id) %>%
  summarise(n_between = n(), n_missed_between = sum(attended == 0 | is.na(attended)),
            last_attended_before_end = suppressWarnings(max(wy[attended == 1], na.rm = TRUE)),
            prev_sched = max(wy), prev_sched_attended = attended[which.max(wy)], .groups = "drop")
base <- base %>% left_join(prev_info, by = c("cohort", "id")) %>%
  mutate(n_missed_between = coalesce(n_missed_between, 0L), prev_sched_attended = coalesce(as.integer(prev_sched_attended), 1L),
         last_attended_before_end = ifelse(is.finite(last_attended_before_end), last_attended_before_end, t0y[cohort]),
         left = case_when(incident_cvd == 1 & prev_sched_attended == 1 ~ pmax(time_prev_date, 0),
                          incident_cvd == 1 ~ pmax(last_attended_before_end - t0y[cohort], 0),
                          TRUE ~ time_date),
         right = ifelse(incident_cvd == 1, time_date, Inf),
         left = ifelse(incident_cvd == 1 & left >= right, pmax(right - 1, 0), left))
pp_audit <- base %>% group_by(cohort) %>% summarise(n = n(), events = sum(incident_cvd),
  events_first_followup = sum(incident_cvd == 1 & is.na(prev_sched)),
  events_prev_interview_missed = sum(incident_cvd == 1 & prev_sched_attended == 0),
  censored_with_missed_intermediate = sum(incident_cvd == 0 & n_missed_between > 0),
  participants_with_any_missed_intermediate = sum(n_missed_between > 0),
  attendance_matched = mean(id %in% att_long$id[att_long$cohort == first(cohort)]),
  median_interval_width_events = median(right[incident_cvd == 1] - left[incident_cvd == 1]),
  p90_interval_width_events = quantile(right[incident_cvd == 1] - left[incident_cvd == 1], 0.9), .groups = "drop") %>%
  mutate(across(c(events_prev_interview_missed, censored_with_missed_intermediate, participants_with_any_missed_intermediate), ~ mask_n(.x)))
write_aggregate_csv(pp_audit, file.path(results_dir, "V45_04_person_period_audit.csv"))

complete_cov <- function(cc, i) {
  ci <- mice::complete(imputations[[cc]], i) %>% mutate(id = as.character(id)) %>% select(id, all_of(imputed_covariates))
  base %>% filter(cohort == cc) %>% select(-all_of(imputed_covariates)) %>% left_join(ci, by = "id") %>% mutate(cohort = cc) %>% prepare_factors()
}
rhsA <- paste0("joint_t0 + ", covariate_rhs); rhsB <- paste0("joint_t0 + joint_tminus4 + ", covariate_rhs)
fit_ic <- function(z, rhs) ic_par(as.formula(paste0("Surv(left, right, type = 'interval2') ~ ", rhs)), data = as.data.frame(z), model = "ph", dist = "weibull")
pool_ic <- function(fits, cc, label) {
  bn <- names(fits[[1]]$coefficients); keep <- !bn %in% c("log_shape", "log_scale")
  Q <- sapply(fits, function(f) f$coefficients[keep]); U <- lapply(fits, function(f) f$var[keep, keep, drop = FALSE])
  m <- length(fits); qb <- rowMeans(Q); ub <- Reduce(`+`, U) / m; B <- cov(t(Q)); Tm <- ub + (1 + 1 / m) * B
  se <- sqrt(diag(Tm)); r <- (1 + 1 / m) * diag(B) / diag(ub); df <- (m - 1) * (1 + 1 / r)^2
  tibble(cohort = cc, model = label, term = bn[keep], hr = exp(qb), hr_lower = exp(qb - qt(.975, df) * se), hr_upper = exp(qb + qt(.975, df) * se),
         p_value = 2 * pt(-abs(qb / se), df), hr_95ci = sprintf("%.2f (%.2f–%.2f)", exp(qb), exp(qb - qt(.975, df) * se), exp(qb + qt(.975, df) * se)))
}
d1_ic <- function(fits, pattern, label, cc) {
  bn <- names(fits[[1]]$coefficients); k <- grep(pattern, bn); m <- length(fits)
  Q <- sapply(fits, function(f) f$coefficients[k]); U <- lapply(fits, function(f) f$var[k, k, drop = FALSE])
  qb <- rowMeans(Q); ub <- Reduce(`+`, U) / m; B <- cov(t(Q)); kk <- length(k)
  rr <- (1 + 1 / m) * sum(diag(B %*% solve(ub))) / kk; D <- as.numeric(t(qb) %*% solve(ub) %*% qb) / (kk * (1 + rr))
  tt <- kk * (m - 1); v <- if (tt > 4) 4 + (tt - 4) * (1 + (1 - 2 / tt) / rr)^2 else tt * (1 + 1 / kk) * (1 + 1 / rr)^2 / 2
  tibble(cohort = cc, test = label, statistic = D, df1 = kk, df2 = v, p_value = pf(D, kk, v, lower.tail = FALSE))
}
# standardised 5-year probability of CVD onset; icenReg predictions (getFitEsts) handle its internal covariate centring
std5 <- function(fit, z) {
  vapply(joint_levels, function(lev) { zz <- as.data.frame(z); zz$joint_t0 <- factor(lev, levels = joint_levels)
    mean(getFitEsts(fit, newdata = zz, q = horizon)) }, numeric(1))
}
hr_rows <- list(); test_rows <- list(); std_rows <- list(); sp_rows <- list(); chk <- list()
for (cc in cohorts) {
  log_message(cc, " interval-censored models")
  zl <- lapply(1:30, complete_cov, cc = cc)
  fa <- mclapply(zl, fit_ic, rhs = rhsA, mc.cores = 10); fb <- mclapply(zl, fit_ic, rhs = rhsB, mc.cores = 10)
  hr_rows[[cc]] <- bind_rows(pool_ic(fa, cc, "Model A, interval-censored Weibull PH"), pool_ic(fb, cc, "Model B, interval-censored Weibull PH"))
  test_rows[[cc]] <- d1_ic(fb, "^joint_tminus4", "Historical T-4 state (3 df), interval-censored Weibull PH", cc)
  pt_est <- colMeans(do.call(rbind, mclapply(1:30, function(i) std5(fb[[i]], zl[[i]]), mc.cores = 10)))
  # percentile intervals: 200 participant-level bootstrap replicates, replicate b uses imputation ((b-1) mod 30)+1
  bs <- mclapply(1:200, function(b) { set.seed(9000 + b + 1000 * match(cc, cohorts)); z <- zl[[((b - 1) %% 30) + 1]]
    zb <- z[sample.int(nrow(z), replace = TRUE), ]; tryCatch(std5(fit_ic(zb, rhsB), zb), error = function(e) rep(NA_real_, 4)) }, mc.cores = 10)
  alld <- do.call(rbind, bs); alld <- alld[complete.cases(alld), , drop = FALSE]
  std_rows[[cc]] <- tibble(cohort = cc, state = joint_levels, probability_5y = pt_est,
    lower = apply(alld, 2, quantile, .025), upper = apply(alld, 2, quantile, .975), bootstrap_replicates = nrow(alld)) %>%
    bind_rows(tibble(cohort = cc, state = "Risk difference, dual high minus dual low", probability_5y = pt_est[4] - pt_est[1],
      lower = quantile(alld[, 4] - alld[, 1], .025), upper = quantile(alld[, 4] - alld[, 1], .975), bootstrap_replicates = nrow(alld)))
  # check: mean predicted 5-year onset probability (observed states) vs Kaplan-Meier 5-year first-report risk
  chk[[cc]] <- tibble(cohort = cc, mean_predicted_onset_5y = mean(vapply(1:30, function(i) mean(getFitEsts(fb[[i]], newdata = as.data.frame(zl[[i]]), q = horizon)), numeric(1))),
    km_first_report_5y = { z <- zl[[1]]; 1 - summary(survfit(Surv(time_date, incident_cvd) ~ 1, data = z), times = horizon, extend = TRUE)$surv })
  # semi-parametric check (point estimates, 5 imputations)
  sp <- mclapply(1:5, function(i) tryCatch(ic_sp(as.formula(paste0("Surv(left, right, type = 'interval2') ~ ", rhsB)), data = as.data.frame(zl[[i]]), model = "ph", bs_samples = 0)$coefficients, error = function(e) NULL), mc.cores = 5)
  sp <- do.call(rbind, sp[!vapply(sp, is.null, logical(1))])
  if (!is.null(sp)) sp_rows[[cc]] <- tibble(cohort = cc, term = colnames(sp), hr_semiparametric_mean5 = exp(colMeans(sp)), n_imputations = nrow(sp))
  log_message(cc, " done")
}
write_aggregate_csv(bind_rows(hr_rows), file.path(results_dir, "V45_04_interval_censored_HRs.csv"))
write_aggregate_csv(bind_rows(test_rows), file.path(results_dir, "V45_04_interval_censored_history_tests.csv"))
write_aggregate_csv(bind_rows(std_rows), file.path(results_dir, "V45_04_interval_censored_standardised_5y.csv"))
write_aggregate_csv(bind_rows(sp_rows), file.path(results_dir, "V45_04_semiparametric_check.csv"))
write_aggregate_csv(bind_rows(chk), file.path(results_dir, "V45_04_prediction_check.csv"))
log_message("== V45 04 finished ==")
