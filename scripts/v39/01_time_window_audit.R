#!/usr/bin/env Rscript
# V39 script 01: audit of the time variable and the 5-year horizon.
# The V35 follow-up time is (wave year of first positive report or last observed wave) - (T0 wave year),
# built from harmonized analysis files prepared locally from the public H-CHARLS, Harmonized ELSA and RAND/H-HRS releases (V6 script, wave->year recode). Here actual interview year/month
# (CHARLS iwy/iwm; ELSA iwindy/iwindm; HRS iwendy/iwendm) are linked to rebuild date-based times.
# Writes aggregate CSVs to results/ and a participant-level scratch file to scratch/ (stays on this Mac).
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v39_review2_analyses/scripts/00_paths_and_helpers.R")
# <LOCAL_HARMONIZED_DATA_LOADER>: load locally prepared harmonized data
session_stamp("01_time_window_audit")
log_message("===== V39 script 01 start =====")
scratch_dir <- file.path(v39_root, "scratch")

primary <- read_csv(primary_path, show_col_types = FALSE, guess_max = 50000) %>% prepare_factors()
stopifnot(nrow(primary) == 22270L)

spec <- list(
  CHARLS = list(obj = "charls", id = "ID", y = "iwy", m = "iwm", t0 = 3, waves = c(`2015` = 3, `2018` = 4, `2020` = 5)),
  ELSA   = list(obj = "elsa", id = "idauniqc", y = "iwindy", m = "iwindm", t0 = 6, waves = c(`2012` = 6, `2014` = 7, `2016` = 8, `2018` = 9)),
  HRS    = list(obj = "hrs", id = "hhidpn", y = "iwendy", m = "iwendm", t0 = 10, waves = c(`2010` = 10, `2012` = 11, `2014` = 12, `2016` = 13, `2018` = 14, `2020` = 15))
)

out_all <- list(); match_rows <- list(); month_rows <- list()
for (cc in cohorts) {
  s <- spec[[cc]]
  d <- get(s$obj, envir = asNamespace("<LOCAL_HARMONIZED_DATA>"))
  d <- as.data.frame(lapply(as.data.frame(d)[, c(s$id, "wave", s$y, s$m)], function(x) as.vector(haven::zap_labels(x))))
  d <- d[d$wave %in% s$waves, ]
  names(d) <- c("id", "wave", "iy", "im")
  zl <- function(x) as.vector(haven::zap_labels(x))
  idv <- zl(d$id); d$id <- if (is.numeric(idv)) sprintf("%.0f", idv) else trimws(as.character(idv))
  d$wave <- as.numeric(zl(d$wave)); d$iy <- as.numeric(zl(d$iy)); d$im <- as.numeric(zl(d$im))
  d$im[!is.na(d$im) & (d$im < 1 | d$im > 12)] <- NA
  d <- d %>% filter(!is.na(id)) %>% distinct(id, wave, .keep_all = TRUE)
  p <- primary %>% filter(cohort == cc) %>% select(id, t0_year, first_event_year, last_observed_year, incident_cvd, followup_years,
                                                   first_heart_year, first_stroke_year, incident_heart, incident_stroke)
  ids_in <- p$id %in% d$id
  # month-level distribution of interview dates in the primary sample (aggregate counts)
  dm <- d %>% filter(id %in% p$id)
  month_rows[[cc]] <- dm %>% mutate(wave_year = as.integer(names(s$waves))[match(wave, s$waves)]) %>%
    count(wave_year, interview_year = iy, interview_month = im, name = "n") %>% mutate(cohort = cc, .before = 1)
  date_of <- function(w) {
    x <- dm[dm$wave == w, ]
    dd <- x$iy + (x$im - 0.5) / 12
    dd[is.na(x$im) & !is.na(x$iy)] <- x$iy[is.na(x$im) & !is.na(x$iy)] + 0.5   # year known, month missing -> mid-year
    setNames(dd, x$id)
  }
  dates <- lapply(s$waves, date_of)          # named by wave year
  wave_median <- vapply(dates, function(v) median(v, na.rm = TRUE), numeric(1))
  get_date <- function(ids, wy) {
    out <- rep(NA_real_, length(ids)); imputed <- rep(FALSE, length(ids))
    for (k in unique(wy[!is.na(wy)])) {
      ix <- which(wy == k); v <- dates[[as.character(k)]][ids[ix]]
      imputed[ix] <- is.na(v); v[is.na(v)] <- wave_median[[as.character(k)]]
      out[ix] <- v
    }
    list(date = out, imputed = imputed)
  }
  t0d <- get_date(p$id, rep(as.integer(names(s$waves))[1], nrow(p)))
  ev_wy <- ifelse(p$incident_cvd == 1, p$first_event_year, p$last_observed_year)
  evd <- get_date(p$id, ev_wy)
  lastd <- get_date(p$id, p$last_observed_year)
  hd <- get_date(p$id, ifelse(p$incident_heart == 1, p$first_heart_year, p$last_observed_year))
  sd <- get_date(p$id, ifelse(p$incident_stroke == 1, p$first_stroke_year, p$last_observed_year))
  # last CVD-negative interview before the event (for interval bounds)
  wys <- as.integer(names(s$waves))
  prev_wy <- vapply(ev_wy, function(y) { k <- wys[wys < y]; if (length(k)) max(k) else NA_integer_ }, integer(1))
  prevd <- get_date(p$id, prev_wy)
  q <- p %>% mutate(
    t0_date = t0d$date, end_date = evd$date, prev_date = prevd$date,
    time_date = end_date - t0_date,
    time_prev_date = prev_date - t0_date,
    time_heart_date = hd$date - t0_date, time_stroke_date = sd$date - t0_date,
    t0_date_imputed = t0d$imputed, end_date_imputed = evd$imputed,
    end_wave_year = ev_wy)
  match_rows[[cc]] <- tibble(cohort = cc, n_primary = nrow(p), matched_any_wave = sum(ids_in),
    t0_date_observed = sum(!q$t0_date_imputed), t0_month_missing_or_imputed = sum(q$t0_date_imputed),
    end_date_observed = sum(!q$end_date_imputed), end_date_imputed = sum(q$end_date_imputed),
    nonpositive_time_date = sum(q$time_date <= 0, na.rm = TRUE))
  out_all[[cc]] <- q %>% mutate(cohort = cc, .before = 1)
}
aud <- bind_rows(out_all)

# minimal positive time guard: if a date-based time is <= 0 (same month), set to 1/24 year
aud <- aud %>% mutate(time_date = ifelse(time_date <= 0, 1 / 24, time_date),
                      time_heart_date = ifelse(time_heart_date <= 0, 1 / 24, time_heart_date),
                      time_stroke_date = ifelse(time_stroke_date <= 0, 1 / 24, time_stroke_date))
saveRDS(aud %>% select(cohort, id, time_date, time_prev_date, time_heart_date, time_stroke_date, end_wave_year, t0_date_imputed, end_date_imputed),
        file.path(scratch_dir, "V39_date_based_times.rds"))

# ---- aggregate summaries ----
by_wave <- aud %>% group_by(cohort, status = ifelse(incident_cvd == 1, "Event (first report)", "Censored (last interview)"), end_wave_year) %>%
  summarise(n = n(), wave_year_time = first(followup_years),
            date_time_min = min(time_date), date_time_p10 = quantile(time_date, 0.10), date_time_median = median(time_date),
            date_time_p90 = quantile(time_date, 0.90), date_time_max = max(time_date),
            n_over_5y = sum(time_date > 5), pct_over_5y = 100 * mean(time_date > 5), .groups = "drop")
horizon_check <- aud %>% group_by(cohort) %>% summarise(
  n = n(), events = sum(incident_cvd),
  events_in_5y_wave_year_rule = sum(incident_cvd == 1 & followup_years <= 5),
  events_in_5y_date_rule = sum(incident_cvd == 1 & time_date <= 5),
  events_counted_by_wave_rule_but_over_5y_by_date = sum(incident_cvd == 1 & followup_years <= 5 & time_date > 5),
  events_excluded_by_wave_rule_but_within_5y_by_date = sum(incident_cvd == 1 & followup_years > 5 & time_date <= 5),
  censored_le5_wave_rule = sum(incident_cvd == 0 & followup_years <= 5),
  censored_wave_le5_but_date_gt5 = sum(incident_cvd == 0 & followup_years <= 5 & time_date > 5),
  t0_interview_date_imputed = sum(t0_date_imputed), end_interview_date_imputed = sum(end_date_imputed),
  .groups = "drop")
t0_dist <- aud %>% group_by(cohort) %>% summarise(
  t0_date_min = min(t0_date), t0_date_p05 = quantile(t0_date, .05), t0_date_median = median(t0_date),
  t0_date_p95 = quantile(t0_date, .95), t0_date_max = max(t0_date), .groups = "drop")
corr <- aud %>% group_by(cohort) %>% summarise(mean_diff_date_minus_wave = mean(time_date - followup_years),
  sd_diff = sd(time_date - followup_years), cor_time = cor(time_date, followup_years), .groups = "drop")

write_aggregate_csv(bind_rows(match_rows), file.path(results_dir, "V39_01_date_linkage.csv"))
write_aggregate_csv(bind_rows(month_rows), file.path(results_dir, "V39_01_interview_month_distribution.csv"))
write_aggregate_csv(by_wave, file.path(results_dir, "V39_01_elapsed_time_by_wave.csv"))
write_aggregate_csv(horizon_check, file.path(results_dir, "V39_01_five_year_horizon_check.csv"))
write_aggregate_csv(t0_dist, file.path(results_dir, "V39_01_t0_interview_dates.csv"))
write_aggregate_csv(corr, file.path(results_dir, "V39_01_date_vs_wave_time.csv"))
log_message("===== V39 script 01 finished =====")
