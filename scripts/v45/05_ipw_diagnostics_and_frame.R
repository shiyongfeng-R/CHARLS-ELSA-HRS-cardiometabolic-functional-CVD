#!/usr/bin/env Rscript
# V45 script 05 (post hoc, reviewer-prompted): diagnostics for inverse-probability-of-classification weights
# (re-estimated exactly as in V38 script 03) and a description of the 62,928-person exposure frame.
#  (a) effective sample size (Kish), weight distribution, propensity-score overlap (common support), max |SMD|;
#  (b) T-4 interview status in the exposure frame: interviewed at T-4; in the study but not interviewed at T-4;
#      first interviewed after T-4 (structurally missing T-4).
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v45_jaha_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(splines); library(haven); library(arrow) })
session_stamp("05_ipw_diagnostics_and_frame"); log_message("== V45 05 start ==")
enr <- read_csv(enriched_path, show_col_types = FALSE, guess_max = 50000) %>% mutate(cohort = as.character(cohort), id = as.character(id),
  classifiable = !is.na(joint_t0) & !is.na(joint_tminus4))
lvl <- function(x) { z <- as.character(x); z[is.na(z) | z %in% c("", "Unknown", "Missing", "NA")] <- "Missing"; z }
enr <- enr %>% mutate(sex_c = lvl(sex), marital_c = lvl(marital_status), education_c = lvl(education), smoking_c = lvl(smoking),
                      drinking_c = lvl(drinking), pa_c = lvl(physical_activity), age_tminus4 = age - 4)
smd_cont <- function(a, b, wa = NULL) { if (is.null(wa)) wa <- rep(1, length(a)); ma <- weighted.mean(a, wa, na.rm = TRUE); mb <- mean(b, na.rm = TRUE)
  va <- sum(wa * (a - ma)^2, na.rm = TRUE) / sum(wa[!is.na(a)]); vb <- var(b, na.rm = TRUE); (ma - mb) / sqrt((va + vb) / 2) }
smd_bin <- function(pa, pb) (pa - pb) / sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)
diag_rows <- list(); ps_rows <- list(); wq_rows <- list()
for (cc in cohorts) {
  e <- enr %>% filter(cohort == cc)
  keep <- c("sex_c", "marital_c", "education_c", "smoking_c", "drinking_c", "pa_c"); keep <- keep[sapply(keep, function(v) length(unique(e[[v]])) > 1)]
  g <- glm(as.formula(paste("classifiable ~ ns(age_tminus4, df = 4) +", paste(keep, collapse = " + "))), data = e, family = binomial())
  ps <- predict(g, type = "response"); marg <- mean(e$classifiable); w <- marg / ps
  lo <- quantile(w[e$classifiable], 0.01); hi <- quantile(w[e$classifiable], 0.99); wt <- pmin(pmax(w, lo), hi)
  wa <- wt[e$classifiable]; a <- e[e$classifiable, ]
  ess <- sum(wa)^2 / sum(wa^2); ess_untr <- sum(w[e$classifiable])^2 / sum(w[e$classifiable]^2)
  ps1 <- ps[e$classifiable]; ps0 <- ps[!e$classifiable]
  smds <- c(abs(smd_cont(a$age_tminus4, e$age_tminus4)), unlist(lapply(keep, function(v) sapply(sort(unique(e[[v]])), function(l) abs(smd_bin(mean(a[[v]] == l), mean(e[[v]] == l)))))))
  smdw <- c(abs(smd_cont(a$age_tminus4, e$age_tminus4, wa)), unlist(lapply(keep, function(v) sapply(sort(unique(e[[v]])), function(l) abs(smd_bin(weighted.mean(a[[v]] == l, wa), mean(e[[v]] == l)))))))
  diag_rows[[cc]] <- tibble(cohort = cc, frame_n = nrow(e), classifiable_n = nrow(a), model_c = { r <- rank(ps); n1 <- sum(e$classifiable); n0 <- sum(!e$classifiable); (sum(r[e$classifiable]) - n1 * (n1 + 1) / 2) / (n1 * n0) },
    ess_truncated = ess, ess_pct = 100 * ess / nrow(a), ess_untruncated = ess_untr, weight_mean = mean(wa), weight_sd = sd(wa), weight_cv = sd(wa) / mean(wa),
    n_truncated_low = sum(w[e$classifiable] < lo), n_truncated_high = sum(w[e$classifiable] > hi), max_untruncated_weight = max(w[e$classifiable]),
    ps_min_classifiable = min(ps1), ps_max_classifiable = max(ps1), ps_min_nonclassifiable = min(ps0), ps_max_nonclassifiable = max(ps0),
    pct_nonclassifiable_outside_classifiable_ps_range = 100 * mean(ps0 < min(ps1) | ps0 > max(ps1)),
    pct_classifiable_outside_nonclassifiable_ps_range = 100 * mean(ps1 < min(ps0) | ps1 > max(ps0)),
    pct_nonclassifiable_ps_below_0.05 = 100 * mean(ps0 < 0.05), pct_frame_ps_below_0.10 = 100 * mean(ps < 0.10),
    max_abs_smd_unweighted = max(smds), max_abs_smd_weighted = max(smdw), n_smd_terms = length(smds))
  qs <- c(0, .01, .05, .10, .25, .50, .75, .90, .95, .99, 1)
  ps_rows[[cc]] <- tibble(cohort = cc, quantile = qs, ps_classifiable = quantile(ps1, qs), ps_nonclassifiable = quantile(ps0, qs), weight_truncated = quantile(wa, qs))
  # histogram-style overlap (deciles of PS in the frame), aggregate counts only
  br <- unique(quantile(ps, seq(0, 1, .1))); bin <- cut(ps, br, include.lowest = TRUE, labels = FALSE)
  wq_rows[[cc]] <- tibble(cohort = cc, ps_bin = bin, cls = e$classifiable) %>% count(cohort, ps_bin, cls) %>% pivot_wider(names_from = cls, values_from = n, values_fill = 0) %>%
    rename(nonclassifiable = `FALSE`, classifiable = `TRUE`) %>% mutate(ps_lower = br[ps_bin], ps_upper = br[ps_bin + 1], nonclassifiable = mask_n(nonclassifiable), classifiable = mask_n(classifiable))
}
write_aggregate_csv(bind_rows(diag_rows), file.path(results_dir, "V45_05_classification_weight_diagnostics.csv"))
write_aggregate_csv(bind_rows(ps_rows), file.path(results_dir, "V45_05_ps_and_weight_quantiles.csv"))
write_aggregate_csv(bind_rows(wq_rows), file.path(results_dir, "V45_05_ps_overlap_by_decile.csv"))

# (b) exposure frame and T-4 interview status
disp <- read_csv(disposition_path, show_col_types = FALSE, guess_max = 70000) %>% mutate(cohort = as.character(cohort), id = as.character(id))
ch <- read_dta(charls_harmonized, col_select = c("ID", "inw1", "inw2", "inw3"))
el <- read_dta(elsa_harmonized, col_select = c("idauniq", paste0("inw", 1:6)))
rh <- read_parquet(rand_hrs_file, col_select = c("hhidpn", paste0("inw", 1:10)))
iw <- bind_rows(
  tibble(cohort = "CHARLS", id = as.character(zap(ch$ID)), at_tm4 = zap(ch$inw1) == 1, before_tm4 = FALSE, at_t0 = zap(ch$inw3) == 1),
  tibble(cohort = "ELSA", id = as.character(zap(el$idauniq)), at_tm4 = zap(el$inw4) == 1, before_tm4 = (zap(el$inw1) == 1 | zap(el$inw2) == 1 | zap(el$inw3) == 1), at_t0 = zap(el$inw6) == 1),
  tibble(cohort = "HRS", id = sprintf("%.0f", as.numeric(rh$hhidpn)), at_tm4 = rh$inw8 == 1, before_tm4 = rowSums(as.data.frame(rh[paste0("inw", 1:7)]) == 1, na.rm = TRUE) > 0, at_t0 = rh$inw10 == 1)) %>%
  distinct(cohort, id, .keep_all = TRUE)
fr <- disp %>% left_join(iw, by = c("cohort", "id")) %>%
  mutate(tm4_status = case_when(is.na(at_tm4) ~ "Not matched to harmonised file", at_tm4 ~ "Interviewed at T-4",
                                before_tm4 %in% TRUE ~ "In study before T-4 but not interviewed at T-4", TRUE ~ "Not in study at T-4 (entered later)"),
         t0_status = case_when(is.na(at_t0) ~ "Not matched", at_t0 ~ "Interviewed at T0", TRUE ~ "Not interviewed at T0"))
tab <- fr %>% count(cohort, classified = definitive_two_assessments, tm4_status, t0_status) %>% group_by(cohort, classified) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>% mutate(n = mask_n(n))
write_aggregate_csv(tab, file.path(results_dir, "V45_05_exposure_frame_interview_status.csv"))
write_aggregate_csv(fr %>% count(cohort, name = "frame_n") %>% left_join(fr %>% group_by(cohort) %>% summarise(classified_n = sum(definitive_two_assessments), match_rate = mean(!is.na(at_tm4)), .groups = "drop"), by = "cohort"),
                    file.path(results_dir, "V45_05_exposure_frame_counts.csv"))
log_message("== V45 05 finished ==")
