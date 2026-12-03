#!/usr/bin/env Rscript
# V38 script 02: narrower endpoints. Incident self-reported myocardial infarction (heart attack)
# and MI-or-stroke in ELSA and HRS, using harmonised heart-attack items held on this computer.
# CHARLS harmonised/core files contain no separate heart-attack item (V36 name scan); not fitted.
# Writes aggregate CSVs only.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v38_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(haven); library(arrow) })
session_stamp("02_mi_outcomes")
log_message("===== V38 script 02 start =====")

hrs_parquet <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v36_supplementary_analyses/scratch/h_hrs_d.parquet"
need_file(elsa_harmonized); need_file(hrs_parquet)
primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
imputations <- readRDS(mice_path)
zap <- function(x) as.numeric(haven::zap_labels(haven::zap_missing(x)))
idchr <- function(x) format(as.numeric(x), scientific = FALSE, trim = TRUE)

# --- locate variables by name (no values printed) ---
el_names <- names(haven::read_dta(elsa_harmonized, n_max = 0))
el_waves <- c(`6` = 2012L, `7` = 2014L, `8` = 2016L, `9` = 2018L)
el_cols <- intersect(c("idauniq", paste0("r", names(el_waves), "hrtatte"), paste0("r", names(el_waves), "hrtatt"), paste0("r", 4:5, "hrtatte")), el_names)
hrs_names <- arrow::open_dataset(hrs_parquet)$schema$names
hr_waves <- c(`8` = 2006L, `10` = 2010L, `11` = 2012L, `12` = 2014L, `13` = 2016L, `14` = 2018L, `15` = 2020L)
idc <- hrs_names[tolower(hrs_names) == "hhidpn"][1]
hr_cols <- intersect(c(idc, paste0("r", names(hr_waves), "hrtatte"), paste0("r", names(hr_waves), "hrtatt")), hrs_names)
write_aggregate_csv(bind_rows(tibble(cohort = "ELSA", file = basename(elsa_harmonized), variable = el_cols),
                              tibble(cohort = "HRS", file = basename(hrs_parquet), variable = hr_cols)),
                    file.path(results_dir, "V38_02_mi_variables_used.csv"))

build_mi <- function(raw, cohort_name, idvar, waves, t0_wave, t0_year, tm4_wave) {
  ids <- if (cohort_name == "ELSA") as.character(zap(raw[[idvar]])) else idchr(raw[[idvar]])
  fu <- names(waves)[waves > t0_year]
  ev_year <- rep(NA_integer_, nrow(raw)); last_year <- rep(NA_integer_, nrow(raw))
  for (w in fu) {
    e <- if (paste0("r", w, "hrtatte") %in% names(raw)) zap(raw[[paste0("r", w, "hrtatte")]]) else rep(NA_real_, nrow(raw))
    s <- if (paste0("r", w, "hrtatt") %in% names(raw)) zap(raw[[paste0("r", w, "hrtatt")]]) else rep(NA_real_, nrow(raw))
    obs <- !is.na(e) | !is.na(s)
    pos <- (e %in% 1) | (s %in% 1)
    ev_year[is.na(ev_year) & pos] <- waves[[w]]
    last_year[obs & is.na(ev_year | FALSE)] <- waves[[w]]
    last_year[obs & !is.na(ev_year) & ev_year == waves[[w]]] <- waves[[w]]
  }
  base_e <- function(w) if (paste0("r", w, "hrtatte") %in% names(raw)) zap(raw[[paste0("r", w, "hrtatte")]]) else rep(NA_real_, nrow(raw))
  tibble(cohort = cohort_name, id = ids, mi_year = ev_year, mi_last_obs_year = last_year,
         mi_ever_t0 = base_e(t0_wave), mi_ever_tm4 = base_e(tm4_wave))
}

el_raw <- haven::read_dta(elsa_harmonized, col_select = all_of(el_cols))
hr_raw <- arrow::read_parquet(hrs_parquet, col_select = all_of(hr_cols))
mi <- bind_rows(build_mi(el_raw, "ELSA", "idauniq", el_waves, "6", 2012L, "4"),
                build_mi(hr_raw, "HRS", idc, hr_waves, "10", 2010L, "8"))
rm(el_raw, hr_raw)

prim2 <- primary %>% filter(cohort %in% c("ELSA", "HRS")) %>% mutate(cohort = as.character(cohort)) %>%
  left_join(mi, by = c("cohort", "id"))
audit <- prim2 %>% group_by(cohort) %>% summarise(
  n_primary = n(), matched = sum(!is.na(mi_last_obs_year) | !is.na(mi_year)),
  prevalent_mi_t0_reported = sum(mi_ever_t0 %in% 1), prevalent_mi_tm4_reported = sum(mi_ever_tm4 %in% 1),
  mi_events_any_followup = sum(!is.na(mi_year)),
  mi_events_within_primary_window = sum(!is.na(mi_year) & mi_year <= t0_year + 10),
  mi_events_also_incident_heart = sum(!is.na(mi_year) & incident_heart == 1),
  mi_events_before_or_at_first_heart_year = sum(!is.na(mi_year) & !is.na(first_heart_year) & mi_year <= first_heart_year),
  mi_events_without_incident_heart = sum(!is.na(mi_year) & incident_heart == 0),
  incident_heart_events = sum(incident_heart == 1), incident_stroke_events = sum(incident_stroke == 1),
  .groups = "drop")
write_aggregate_csv(audit, file.path(results_dir, "V38_02_mi_linkage_audit.csv"))
log_message(paste(capture.output(print(as.data.frame(audit))), collapse = "\n"))

# Outcome construction. MI follow-up: to first MI wave or last wave with a heart-attack response;
# participants reporting MI at T0/T-4 (should be none, heart-disease-free by design) are excluded.
# MI-or-stroke: first of MI year or stroke year (primary stroke definition); censor at the later
# of the last MI-item wave and the primary last observed year when no event.
outc <- prim2 %>% transmute(
  cohort, id,
  excl_prev_mi = (mi_ever_t0 %in% 1) | (mi_ever_tm4 %in% 1),
  mi_event = as.integer(!is.na(mi_year)),
  mi_time = ifelse(!is.na(mi_year), mi_year - t0_year, mi_last_obs_year - t0_year),
  stroke_event_year = ifelse(incident_stroke == 1, first_stroke_year, NA_real_),
  ms_year = pmin(mi_year, stroke_event_year, na.rm = TRUE),
  ms_event = as.integer(!is.na(ms_year)),
  ms_time = ifelse(!is.na(ms_year), ms_year - t0_year, pmax(mi_last_obs_year, last_observed_year, na.rm = TRUE) - t0_year)
)
outcome_status <- outc %>% group_by(cohort) %>% summarise(
  excluded_prevalent_mi = sum(excl_prev_mi), mi_time_missing_or_nonpositive = sum(is.na(mi_time) | mi_time <= 0),
  mi_analysable_n = sum(!excl_prev_mi & !is.na(mi_time) & mi_time > 0),
  mi_events = sum(mi_event[!excl_prev_mi & !is.na(mi_time) & mi_time > 0]),
  ms_analysable_n = sum(!excl_prev_mi & !is.na(ms_time) & ms_time > 0),
  ms_events = sum(ms_event[!excl_prev_mi & !is.na(ms_time) & ms_time > 0]), .groups = "drop")
write_aggregate_csv(outcome_status, file.path(results_dir, "V38_02_mi_outcome_counts.csv"))

events_by_state <- bind_rows(lapply(c("mi", "ms"), function(o) {
  ok <- !outc$excl_prev_mi & !is.na(outc[[paste0(o, "_time")]]) & outc[[paste0(o, "_time")]] > 0
  prim2[ok, ] %>% mutate(ev = outc[[paste0(o, "_event")]][ok]) %>%
    tidyr::pivot_longer(c(joint_t0, joint_tminus4), names_to = "assessment", values_to = "state") %>%
    group_by(cohort, assessment, state) %>% summarise(n = n(), events = sum(ev), .groups = "drop") %>%
    mutate(outcome = ifelse(o == "mi", "Incident MI", "Incident MI or stroke"), .before = 1)
}))
write_aggregate_csv(events_by_state, file.path(results_dir, "V38_02_events_by_state.csv"))

coef_rows <- list(); glob_rows <- list()
for (cc in c("ELSA", "HRS")) {
  comp <- lapply(seq_len(imputations[[cc]]$m), function(i) {
    z <- prepare_factors(mice::complete(imputations[[cc]], i)) %>% mutate(cohort = as.character(cohort))
    z %>% left_join(outc, by = c("cohort", "id"))
  })
  for (o in c("mi", "ms")) {
    lab <- ifelse(o == "mi", "Incident MI", "Incident MI or stroke")
    dl <- lapply(comp, function(z) { tt <- z[[paste0(o, "_time")]]; z[!z$excl_prev_mi & !is.na(tt) & tt > 0, ] })
    fa <- as.formula(paste0("Surv(", o, "_time, ", o, "_event) ~ joint_t0 + ", covariate_rhs))
    fb <- as.formula(paste0("Surv(", o, "_time, ", o, "_event) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
    fits_a <- lapply(dl, function(z) fit_cox(fa, z)); fits_b <- lapply(dl, function(z) fit_cox(fb, z))
    n <- nrow(dl[[1]]); ev <- sum(dl[[1]][[paste0(o, "_event")]])
    coef_rows[[paste(cc, o)]] <- bind_rows(pool_coefficients(fits_a, cc, "Model A"), pool_coefficients(fits_b, cc, "Model B")) %>%
      mutate(outcome = lab, n = n, events = ev, .before = 1)
    glob_rows[[paste(cc, o)]] <- d1_result(fits_b, fits_a, "Historical T-4 state conditional on current T0 state") %>%
      mutate(cohort = cc, outcome = lab, n = n, events = ev, .before = 1)
    log_message(cc, " ", lab, ": n=", n, " events=", ev)
  }
}
coefs <- bind_rows(coef_rows); globs <- bind_rows(glob_rows)
write_aggregate_csv(coefs, file.path(results_dir, "V38_02_mi_all_coefficients.csv"))
write_aggregate_csv(globs, file.path(results_dir, "V38_02_mi_global_tests.csv"))
key <- coefs %>% filter(grepl("^joint_", term)) %>%
  mutate(assessment = ifelse(grepl("^joint_t0", term), "Current T0", "Historical T-4"), state = sub("^joint_t0|^joint_tminus4", "", term)) %>%
  select(outcome, cohort, n, events, model, assessment, state, adjusted_hr_95ci, hr, hr_lower, hr_upper, p_value) %>%
  left_join(globs %>% select(cohort, outcome, history_p = p_value), by = c("cohort", "outcome"))
write_aggregate_csv(key, file.path(results_dir, "V38_02_mi_key_HRs.csv"))
log_message("===== V38 script 02 finished =====")
