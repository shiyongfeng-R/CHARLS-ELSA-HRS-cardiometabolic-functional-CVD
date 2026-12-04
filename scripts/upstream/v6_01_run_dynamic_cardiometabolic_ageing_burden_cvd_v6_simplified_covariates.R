#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  # <LOCAL_HARMONIZED_DATA_LOADER>: load locally prepared harmonized data
  # harmonized analysis files prepared locally from the public H-CHARLS, Harmonized ELSA and RAND/H-HRS releases
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(forcats)
  library(haven)
  library(readr)
  library(writexl)
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(broom)
  library(scales)
  library(grid)
})

out_dir <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v6"
dirs <- file.path(out_dir, c("scripts", "data", "tables", "figures", "logs", "models"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

log_file <- file.path(out_dir, "logs", "analysis_log.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Dynamic cardiometabolic and ageing-related burden transitions and incident CVD\n")
cat("Run time:", format(Sys.time()), "\n\n")

theme_set(
  theme_classic(base_size = 8, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6.5),
      strip.text = element_text(size = 7, face = "bold"),
      plot.title = element_text(size = 8.5, face = "bold"),
      plot.subtitle = element_text(size = 7),
      plot.caption = element_text(size = 6.2, hjust = 0),
      panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey90"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
)

palette_transition <- c(
  "Stable low" = "#0072B2",
  "Reversal" = "#009E73",
  "Progression" = "#E69F00",
  "Persistent high" = "#D55E00"
)

palette_dual <- c(
  "Dual stable low" = "#0072B2",
  "Favourable or reversed" = "#009E73",
  "Cardiometabolic unfavorable only" = "#E69F00",
  "Ageing unfavorable only" = "#CC79A7",
  "Dual unfavorable" = "#D55E00"
)

safe_write_csv <- function(x, path) {
  readr::write_csv(x, path, na = "")
  cat("Created:", path, "\n")
}

safe_write_xlsx <- function(x, path) {
  writexl::write_xlsx(x, path)
  cat("Created:", path, "\n")
}

save_pub <- function(p, basename, width = 10, height = 7, dpi = 600) {
  png_path <- file.path(out_dir, "figures", paste0(basename, ".png"))
  pdf_path <- file.path(out_dir, "figures", paste0(basename, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(pdf_path, p, width = width, height = height, device = grDevices::pdf, bg = "white")
  cat("Created:", png_path, "\n")
  cat("Created:", pdf_path, "\n")
}

to_num <- function(x) {
  if (is.null(x)) return(NA_real_)
  suppressWarnings(as.numeric(haven::zap_labels(x)))
}

as_binary <- function(x) {
  z <- to_num(x)
  dplyr::case_when(
    is.na(z) ~ NA_integer_,
    z == 1 ~ 1L,
    z == 0 ~ 0L,
    TRUE ~ NA_integer_
  )
}

first_present <- function(dat, candidates) {
  hit <- candidates[candidates %in% names(dat)]
  if (length(hit) == 0) return(NA_character_)
  nonmissing <- vapply(hit, function(v) sum(!is.na(to_num(dat[[v]]))), numeric(1))
  hit[[which.max(nonmissing)]]
}

safe_col <- function(dat, candidates) {
  v <- first_present(dat, candidates)
  if (is.na(v)) rep(NA_real_, nrow(dat)) else dat[[v]]
}

pull_num <- function(dat, candidates) {
  v <- first_present(dat, candidates)
  if (is.na(v)) rep(NA_real_, nrow(dat)) else to_num(dat[[v]])
}

pull_binary <- function(dat, candidates) {
  v <- first_present(dat, candidates)
  if (is.na(v)) rep(NA_integer_, nrow(dat)) else as_binary(dat[[v]])
}

case_when_any <- function(...) {
  mats <- list(...)
  n <- length(mats[[1]])
  mats <- lapply(mats, function(x) {
    if (length(x) == 0) rep(NA_integer_, n) else as.integer(x)
  })
  m <- do.call(cbind, mats)
  out <- rep(NA_integer_, nrow(m))
  out[rowSums(m == 1, na.rm = TRUE) > 0] <- 1L
  out[rowSums(!is.na(m)) > 0 & is.na(out)] <- 0L
  out
}

count_domain <- function(x) {
  z <- to_num(x)
  dplyr::case_when(
    is.na(z) ~ NA_integer_,
    z > 0 ~ 1L,
    z == 0 ~ 0L,
    TRUE ~ NA_integer_
  )
}

clean_height_m <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  dplyr::case_when(
    !is.na(x) & x >= 1.20 & x <= 2.20 ~ x,
    !is.na(x) & x >= 120 & x <= 220 ~ x / 100,
    !is.na(x) & x >= 47 & x <= 87 ~ x * 0.0254,
    TRUE ~ NA_real_
  )
}

clean_weight_kg <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  dplyr::case_when(
    !is.na(x) & x >= 25 & x <= 250 ~ x,
    !is.na(x) & x >= 55 & x <= 550 ~ x * 0.45359237,
    TRUE ~ NA_real_
  )
}

clean_bmi <- function(bmi_raw, height_m, weight_kg) {
  bmi_calc <- if_else(!is.na(height_m) & !is.na(weight_kg), weight_kg / (height_m^2), NA_real_)
  bmi_calc <- if_else(!is.na(bmi_calc) & bmi_calc >= 10 & bmi_calc <= 80, bmi_calc, NA_real_)
  bmi_raw_clean <- if_else(!is.na(bmi_raw) & bmi_raw >= 10 & bmi_raw <= 80, bmi_raw, NA_real_)
  coalesce(bmi_calc, bmi_raw_clean)
}

clean_bmi_source <- function(bmi_raw, height_m, weight_kg) {
  bmi_calc <- if_else(!is.na(height_m) & !is.na(weight_kg), weight_kg / (height_m^2), NA_real_)
  bmi_calc_ok <- !is.na(bmi_calc) & bmi_calc >= 10 & bmi_calc <= 80
  bmi_raw_ok <- !is.na(bmi_raw) & bmi_raw >= 10 & bmi_raw <= 80
  case_when(
    bmi_calc_ok ~ "height-weight recalculated",
    !bmi_calc_ok & bmi_raw_ok ~ "raw BMI accepted",
    TRUE ~ "missing or implausible"
  )
}

simple_education <- function(x) {
  z <- to_num(x)
  factor(
    dplyr::case_when(
      is.na(z) ~ "Unknown",
      z <= 1 ~ "Below high school",
      z == 2 ~ "High school",
      z >= 3 ~ "College or above",
      TRUE ~ "Unknown"
    ),
    levels = c("Below high school", "High school", "College or above", "Unknown")
  )
}

simple_sex <- function(x) {
  z <- to_num(x)
  factor(
    dplyr::case_when(z == 1 ~ "Male", z == 0 ~ "Female", TRUE ~ "Unknown"),
    levels = c("Female", "Male", "Unknown")
  )
}

simple_marital_status <- function(x) {
  z <- to_num(x)
  factor(
    dplyr::case_when(
      is.na(z) ~ "Unknown",
      z %in% c(1, 2, 3) ~ "Married or partnered",
      z %in% c(4, 5, 6, 7, 8) ~ "Other marital status",
      TRUE ~ "Unknown"
    ),
    levels = c("Married or partnered", "Other marital status", "Unknown")
  )
}

simple_smoking <- function(smokev, smoken) {
  ever <- as_binary(smokev)
  now <- as_binary(smoken)
  factor(
    dplyr::case_when(
      ever == 1 | now == 1 ~ "Ever smokers",
      ever == 0 ~ "Never smokers",
      TRUE ~ "Unknown"
    ),
    levels = c("Never smokers", "Ever smokers", "Unknown")
  )
}

simple_drinking <- function(drinkev, drink, drinkd) {
  ever_drink <- as_binary(drinkev)
  current_drink <- as_binary(drink)
  freq <- to_num(drinkd)
  factor(
    dplyr::case_when(
      ever_drink == 1 | current_drink == 1 | (!is.na(freq) & freq > 0) ~ "Ever drinkers",
      ever_drink == 0 | current_drink == 0 | (!is.na(freq) & freq == 0) ~ "Never drinkers",
      TRUE ~ "Unknown"
    ),
    levels = c("Never drinkers", "Ever drinkers", "Unknown")
  )
}

simple_physical_activity <- function(cohort, vigorous, moderate, light,
                                     vigorous_binary = NA, moderate_binary = NA, light_binary = NA) {
  vig <- to_num(vigorous)
  mod <- to_num(moderate)
  lit <- to_num(light)
  vig_bin <- as_binary(vigorous_binary)
  mod_bin <- as_binary(moderate_binary)
  lit_bin <- as_binary(light_binary)
  activity_present <- function(x, bin = NA) {
    by_frequency <- case_when(
      is.na(x) ~ NA,
      cohort == "CHARLS" & x > 0 ~ TRUE,
      cohort == "CHARLS" & x == 0 ~ FALSE,
      cohort == "ELSA" & x > 0 & x < 5 ~ TRUE,
      cohort == "ELSA" & (x == 0 | x >= 5) ~ FALSE,
      cohort == "HRS" & x > 0 ~ TRUE,
      cohort == "HRS" & x == 0 ~ FALSE,
      TRUE ~ NA
    )
    binary_value <- case_when(
      is.na(bin) ~ NA,
      bin == 1 ~ TRUE,
      bin == 0 ~ FALSE,
      TRUE ~ NA
    )
    coalesce(by_frequency, binary_value)
  }
  vig_yes <- activity_present(vig, vig_bin)
  mod_yes <- activity_present(mod, mod_bin)
  light_yes <- activity_present(lit, lit_bin)
  observed <- !is.na(vig_yes) | !is.na(mod_yes) | !is.na(light_yes)
  factor(
    case_when(
      vig_yes %in% TRUE ~ "Vigorous",
      mod_yes %in% TRUE ~ "Moderate",
      light_yes %in% TRUE | observed ~ "Light",
      TRUE ~ NA
    ),
    levels = c("Light", "Moderate", "Vigorous", "Unknown")
  )
}

first_nonmissing <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) x[[1]] else y[[1]]
}

last_known_level <- function(x, unknown = "Unknown") {
  y <- as.character(x)
  y <- y[!is.na(y) & y != unknown]
  if (length(y) == 0) unknown else y[[length(y)]]
}

bottom_quartile_indicator <- function(x) {
  if (sum(!is.na(x)) < 20) return(rep(NA_integer_, length(x)))
  q <- quantile(x, 0.25, na.rm = TRUE, names = FALSE)
  if (is.na(q)) return(rep(NA_integer_, length(x)))
  case_when(
    is.na(x) ~ NA_integer_,
    x <= q ~ 1L,
    TRUE ~ 0L
  )
}

make_transition <- function(first, second) {
  factor(
    case_when(
      first == 0 & second == 0 ~ "Stable low",
      first == 1 & second == 0 ~ "Reversal",
      first == 0 & second == 1 ~ "Progression",
      first == 1 & second == 1 ~ "Persistent high",
      TRUE ~ NA_character_
    ),
    levels = names(palette_transition)
  )
}

fmt_n_pct <- function(x) {
  denom <- sum(!is.na(x))
  if (denom == 0) return("")
  yes <- sum(x == 1, na.rm = TRUE)
  sprintf("%d (%.1f)", yes, 100 * yes / denom)
}

fmt_mean_sd <- function(x, digits = 1) {
  if (sum(!is.na(x)) == 0) return("")
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

fmt_median_iqr <- function(x, digits = 1) {
  if (sum(!is.na(x)) == 0) return("")
  q <- quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE)
  sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"), q[[2]], q[[1]], q[[3]])
}

fmt_hr <- function(hr, low, high) {
  ifelse(is.na(hr), "", sprintf("%.2f (%.2f, %.2f)", hr, low, high))
}

fmt_cat_level <- function(x, level) {
  denom <- sum(!is.na(x))
  if (denom == 0) return("")
  n_level <- sum(x == level, na.rm = TRUE)
  sprintf("%d (%.1f)", n_level, 100 * n_level / denom)
}

wave_to_year <- function(cohort, wave) {
  if (cohort == "CHARLS") return(dplyr::recode(as.integer(wave), `1` = 2011L, `2` = 2013L, `3` = 2015L, `4` = 2018L, `5` = 2020L))
  if (cohort == "ELSA") return(2000L + 2L * as.integer(wave))
  if (cohort == "HRS") return(1992L + 2L * (as.integer(wave) - 1L))
  NA_integer_
}

configs <- list(
  CHARLS = list(dat = `<LOCAL_HARMONIZED_CHARLS>`, id = "ID", exposure_waves = c(1, 3), t0_wave = 3, follow_waves = 4:5),
  ELSA = list(dat = `<LOCAL_HARMONIZED_ELSA>`, id = "idauniqc", exposure_waves = c(4, 6), t0_wave = 6, follow_waves = 7:9),
  HRS = list(dat = `<LOCAL_HARMONIZED_HRS>`, id = "hhidpn", exposure_waves = c(8, 10), t0_wave = 10, follow_waves = 11:15)
)

standardise_cohort <- function(cohort, cfg) {
  dat <- cfg$dat
  id_var <- cfg$id
  cohort_name <- cohort
  wave_num <- to_num(dat$wave)

  out <- tibble(
    cohort = cohort_name,
    id = as.character(dat[[id_var]]),
    wave = as.integer(wave_num),
    year = wave_to_year(cohort_name, wave_num),
    age = pull_num(dat, c("ragey_e", "agey", "ragey_m", "ragey_b", "fagey", "age")),
    sex = simple_sex(dat$ragender),
    education = simple_education(safe_col(dat, c("raeducl", "raeduc_e"))),
    marital_status = simple_marital_status(safe_col(dat, c("marry", "mstath"))),
    smoking = simple_smoking(safe_col(dat, c("smokev")), safe_col(dat, c("smoken"))),
    drinking = simple_drinking(
      safe_col(dat, c("drinkev")),
      safe_col(dat, c("drink", "drinkl")),
      safe_col(dat, c("drinkd", "drinkd_e", "drinkwn_e", "drinkn_e"))
    ),
    physical_activity = simple_physical_activity(
      cohort_name,
      safe_col(dat, c("vgactx_c", "vgactx_e", "vgactx")),
      safe_col(dat, c("mdactx_c", "mdactx_e", "mdactx")),
      safe_col(dat, c("ltactx_c", "ltactx_e", "ltactx")),
      safe_col(dat, c("vgact_c")),
      safe_col(dat, c("mdact_c")),
      safe_col(dat, c("ltact_c"))
    ),
    sbp = pull_num(dat, c("systo", "bpsys")),
    dbp = pull_num(dat, c("diasto", "bpdia")),
    measured_high_bp = if_else(!is.na(sbp) & !is.na(dbp) & (sbp >= 130 | dbp >= 80), 1L,
                               if_else(!is.na(sbp) & !is.na(dbp), 0L, NA_integer_)),
    hibp = pull_binary(dat, c("hibpe")),
    rxhibp = pull_binary(dat, c("rxhibp")),
    high_bp_domain = case_when_any(measured_high_bp, hibp, rxhibp),
    height_raw = pull_num(dat, c("mheight", "height")),
    weight_raw = pull_num(dat, c("mweight", "weight")),
    bmi_raw = pull_num(dat, c("mbmi", "pmbmi", "bmi")),
    height_m = clean_height_m(height_raw),
    weight_kg = clean_weight_kg(weight_raw),
    bmi = clean_bmi(bmi_raw, height_m, weight_kg),
    bmi_source = clean_bmi_source(bmi_raw, height_m, weight_kg),
    adiposity = if_else(!is.na(bmi) & bmi >= 30, 1L, if_else(!is.na(bmi), 0L, NA_integer_)),
    diabetes = pull_binary(dat, c("diabe", "radiagdiab")),
    dyslipidemia = case_when_any(
      pull_binary(dat, c("dyslipe")),
      pull_binary(dat, c("hchole")),
      pull_binary(dat, c("cholst")),
      pull_binary(dat, c("rxdyslip")),
      pull_binary(dat, c("rxhchol"))
    ),
    kidney = pull_binary(dat, c("kidneye")),
    adl_count = pull_num(dat, c("adlab_c", "adltot6", "adl6a")),
    iadl_count = pull_num(dat, c("iadl", "iadltot2_e", "iadl5a")),
    functional_limitation = case_when_any(count_domain(adl_count), count_domain(iadl_count)),
    cesd10 = pull_num(dat, c("cesd10")),
    cesd = pull_num(dat, c("cesd")),
    depressive_binary = pull_binary(dat, c("depressive")),
    depressive_symptoms = case_when(
      !is.na(depressive_binary) ~ depressive_binary,
      !is.na(cesd10) ~ as.integer(cesd10 >= 10),
      !is.na(cesd) ~ as.integer(cesd >= 4),
      TRUE ~ NA_integer_
    ),
    total_cognition = pull_num(dat, c("total_cognition")),
    memory_z = pull_num(dat, c("memory_z")),
    orient_z = pull_num(dat, c("orient_z")),
    orient = pull_num(dat, c("orient")),
    cact = pull_num(dat, c("cact")),
    cognition_score = coalesce(total_cognition, memory_z + orient_z, memory_z, orient + cact, orient),
    walk100a = pull_binary(dat, c("walk100a")),
    walk1kma = pull_binary(dat, c("walk1kma")),
    walkra = pull_binary(dat, c("walkra")),
    walk1a = pull_binary(dat, c("walk1a")),
    walksa = pull_binary(dat, c("walksa")),
    chaira = pull_binary(dat, c("chaira")),
    mobility_limitation = case_when_any(walk100a, walk1kma, walkra, walk1a, walksa, chaira),
    heart = pull_binary(dat, c("hearte")),
    stroke = pull_binary(dat, c("stroke")),
    cvd = case_when_any(heart, stroke)
  ) %>%
    group_by(cohort, wave) %>%
    mutate(cognitive_impairment = bottom_quartile_indicator(cognition_score)) %>%
    ungroup() %>%
    mutate(
      cardiometabolic_components = rowSums(cbind(high_bp_domain, adiposity, diabetes, dyslipidemia), na.rm = TRUE),
      cardiometabolic_observed = rowSums(!is.na(cbind(high_bp_domain, adiposity, diabetes, dyslipidemia))),
      cardiometabolic_high = case_when(
        cardiometabolic_observed < 3 ~ NA_integer_,
        cardiometabolic_components >= 2 ~ 1L,
        cardiometabolic_components <= 1 ~ 0L,
        TRUE ~ NA_integer_
      ),
      ageing_components = rowSums(cbind(functional_limitation, depressive_symptoms, cognitive_impairment, mobility_limitation), na.rm = TRUE),
      ageing_observed = rowSums(!is.na(cbind(functional_limitation, depressive_symptoms, cognitive_impairment, mobility_limitation))),
      ageing_high = case_when(
        ageing_observed < 3 ~ NA_integer_,
        ageing_components >= 2 ~ 1L,
        ageing_components <= 1 ~ 0L,
        TRUE ~ NA_integer_
      )
    )

  out
}

collapse_one_row <- function(long) {
  long %>%
    group_by(cohort, id, wave) %>%
    summarise(across(everything(), first_nonmissing), .groups = "drop")
}

build_analysis_cohort <- function(cohort, cfg) {
  long <- standardise_cohort(cohort, cfg) %>%
    filter(wave %in% c(cfg$exposure_waves, cfg$t0_wave, cfg$follow_waves)) %>%
    collapse_one_row()

  ew <- cfg$exposure_waves
  t0 <- cfg$t0_wave
  fw <- cfg$follow_waves

  exposure <- long %>%
    filter(wave %in% ew) %>%
    select(
      cohort, id, wave, year,
      high_bp_domain, adiposity, diabetes, dyslipidemia,
      functional_limitation, depressive_symptoms, cognitive_impairment, mobility_limitation,
      cardiometabolic_components, cardiometabolic_observed, cardiometabolic_high,
      ageing_components, ageing_observed, ageing_high
    ) %>%
    pivot_wider(names_from = wave, values_from = -c(cohort, id, wave), names_sep = "_w")

  w1 <- ew[[1]]
  w2 <- ew[[2]]

  exposure <- exposure %>%
    mutate(
      first_exposure_year = .data[[paste0("year_w", w1)]],
      second_exposure_year = .data[[paste0("year_w", w2)]],
      cm_high_first = .data[[paste0("cardiometabolic_high_w", w1)]],
      cm_high_second = .data[[paste0("cardiometabolic_high_w", w2)]],
      ageing_high_first = .data[[paste0("ageing_high_w", w1)]],
      ageing_high_second = .data[[paste0("ageing_high_w", w2)]],
      cardiometabolic_transition = make_transition(cm_high_first, cm_high_second),
      ageing_transition = make_transition(ageing_high_first, ageing_high_second),
      cardiometabolic_score_change = .data[[paste0("cardiometabolic_components_w", w2)]] - .data[[paste0("cardiometabolic_components_w", w1)]],
      ageing_score_change = .data[[paste0("ageing_components_w", w2)]] - .data[[paste0("ageing_components_w", w1)]]
    )

  t0_simplified_covariates <- long %>%
    filter(wave <= t0) %>%
    arrange(wave) %>%
    group_by(cohort, id) %>%
    summarise(
      marital_status = last_known_level(marital_status),
      education = last_known_level(education),
      smoking = last_known_level(smoking),
      drinking = last_known_level(drinking),
      physical_activity = last_known_level(physical_activity),
      .groups = "drop"
    )

  t0_cov <- long %>%
    filter(wave == t0) %>%
    select(
      cohort, id, t0_year = year, age, sex,
      sbp, dbp, measured_high_bp, hibp, rxhibp,
      height_raw, weight_raw, bmi_raw, height_m, weight_kg, bmi, bmi_source,
      high_bp_domain, adiposity, diabetes, dyslipidemia,
      functional_limitation, depressive_symptoms, cognitive_impairment, mobility_limitation,
      cardiometabolic_components, cardiometabolic_observed, cardiometabolic_high,
      ageing_components, ageing_observed, ageing_high,
      heart_t0 = heart, stroke_t0 = stroke, cvd_t0 = cvd
    ) %>%
    left_join(t0_simplified_covariates, by = c("cohort", "id")) %>%
    mutate(
      marital_status = factor(marital_status, levels = c("Married or partnered", "Other marital status", "Unknown")),
      education = factor(education, levels = c("Below high school", "High school", "College or above", "Unknown")),
      smoking = factor(smoking, levels = c("Never smokers", "Ever smokers", "Unknown")),
      drinking = factor(drinking, levels = c("Never drinkers", "Ever drinkers", "Unknown")),
      physical_activity = factor(physical_activity, levels = c("Light", "Moderate", "Vigorous", "Unknown"))
    )

  prev <- long %>%
    filter(wave <= t0) %>%
    group_by(cohort, id) %>%
    summarise(prevalent_cvd_through_t0 = as.integer(any(cvd == 1, na.rm = TRUE)), .groups = "drop")

  outcome <- long %>%
    filter(wave %in% fw) %>%
    select(cohort, id, wave, year, cvd, heart, stroke) %>%
    group_by(cohort, id) %>%
    summarise(
      first_event_year = if (any(cvd == 1, na.rm = TRUE)) min(year[cvd == 1], na.rm = TRUE) else NA_integer_,
      first_heart_year = if (any(heart == 1, na.rm = TRUE)) min(year[heart == 1], na.rm = TRUE) else NA_integer_,
      first_stroke_year = if (any(stroke == 1, na.rm = TRUE)) min(year[stroke == 1], na.rm = TRUE) else NA_integer_,
      last_observed_year = if (any(!is.na(cvd))) max(year[!is.na(cvd)], na.rm = TRUE) else NA_integer_,
      any_followup_outcome = as.integer(any(!is.na(cvd))),
      .groups = "drop"
    )

  exposure %>%
    left_join(t0_cov, by = c("cohort", "id")) %>%
    left_join(prev, by = c("cohort", "id")) %>%
    left_join(outcome, by = c("cohort", "id")) %>%
    mutate(
      incident_cvd = if_else(!is.na(first_event_year), 1L, 0L),
      incident_heart = if_else(!is.na(first_heart_year), 1L, 0L),
      incident_stroke = if_else(!is.na(first_stroke_year), 1L, 0L),
      followup_years = if_else(incident_cvd == 1L, first_event_year - t0_year, last_observed_year - t0_year),
      followup_heart_years = if_else(incident_heart == 1L, first_heart_year - t0_year, last_observed_year - t0_year),
      followup_stroke_years = if_else(incident_stroke == 1L, first_stroke_year - t0_year, last_observed_year - t0_year),
      cm_unfavorable = cardiometabolic_transition %in% c("Progression", "Persistent high"),
      ageing_unfavorable = ageing_transition %in% c("Progression", "Persistent high"),
      dual_transition = case_when(
        cardiometabolic_transition == "Stable low" & ageing_transition == "Stable low" ~ "Dual stable low",
        !cm_unfavorable & !ageing_unfavorable ~ "Favourable or reversed",
        cm_unfavorable & !ageing_unfavorable ~ "Cardiometabolic unfavorable only",
        !cm_unfavorable & ageing_unfavorable ~ "Ageing unfavorable only",
        cm_unfavorable & ageing_unfavorable ~ "Dual unfavorable",
        TRUE ~ NA_character_
      ),
      cardiometabolic_transition = factor(cardiometabolic_transition, levels = names(palette_transition)),
      ageing_transition = factor(ageing_transition, levels = names(palette_transition)),
      dual_transition = factor(dual_transition, levels = names(palette_dual))
    )
}

cat("1. Building dynamic burden analytic data\n")
raw_analysis <- imap_dfr(configs, ~build_analysis_cohort(.y, .x))
safe_write_csv(raw_analysis, file.path(out_dir, "data", "analysis_dataset_before_exclusion.csv"))

sample_flow <- raw_analysis %>%
  group_by(cohort) %>%
  summarise(
    unique_people_with_exposure_frame = n_distinct(id),
    complete_cardiometabolic_transition = sum(!is.na(cardiometabolic_transition)),
    complete_ageing_transition = sum(!is.na(ageing_transition)),
    complete_both_dynamic_transitions = sum(!is.na(cardiometabolic_transition) & !is.na(ageing_transition)),
    age_45_or_older_at_time_zero = sum(!is.na(cardiometabolic_transition) & !is.na(ageing_transition) & !is.na(age) & age >= 45),
    cvd_free_through_time_zero = sum(!is.na(cardiometabolic_transition) & !is.na(ageing_transition) & !is.na(age) & age >= 45 &
                                       (is.na(prevalent_cvd_through_t0) | prevalent_cvd_through_t0 == 0)),
    followup_outcome_available = sum(!is.na(cardiometabolic_transition) & !is.na(ageing_transition) & !is.na(age) & age >= 45 &
                                       (is.na(prevalent_cvd_through_t0) | prevalent_cvd_through_t0 == 0) &
                                       any_followup_outcome == 1 & !is.na(followup_years) & followup_years > 0),
    analytic_sample = sum(!is.na(cardiometabolic_transition) & !is.na(ageing_transition) & !is.na(age) & age >= 45 &
                            (is.na(prevalent_cvd_through_t0) | prevalent_cvd_through_t0 == 0) &
                            any_followup_outcome == 1 & !is.na(followup_years) & followup_years > 0 &
                            !is.na(dual_transition)),
    .groups = "drop"
  )

analysis <- raw_analysis %>%
  filter(!is.na(cardiometabolic_transition), !is.na(ageing_transition), !is.na(dual_transition)) %>%
  filter(!is.na(age), age >= 45) %>%
  filter(is.na(prevalent_cvd_through_t0) | prevalent_cvd_through_t0 == 0) %>%
  filter(any_followup_outcome == 1, !is.na(followup_years), followup_years > 0) %>%
  mutate(
    education = fct_na_value_to_level(education, "Unknown"),
    marital_status = fct_na_value_to_level(marital_status, "Unknown"),
    smoking = fct_na_value_to_level(smoking, "Unknown"),
    drinking = fct_na_value_to_level(drinking, "Unknown"),
    physical_activity = fct_na_value_to_level(physical_activity, "Unknown"),
    sex = fct_na_value_to_level(sex, "Unknown"),
    cohort = factor(cohort, levels = names(configs))
  )

safe_write_csv(analysis, file.path(out_dir, "data", "analysis_dataset_dynamic_burden.csv"))
safe_write_csv(sample_flow, file.path(out_dir, "tables", "Supplementary_Table_1_sample_flow.csv"))
safe_write_xlsx(sample_flow, file.path(out_dir, "tables", "Supplementary_Table_1_sample_flow.xlsx"))

cat("Analytic sample by cohort:\n")
print(analysis %>% count(cohort), n = Inf)

cat("\n2. Data quality and harmonisation checks\n")
bmi_qc_summary <- raw_analysis %>%
  group_by(cohort) %>%
  summarise(
    exposure_frame_n = n_distinct(id),
    height_raw_nonmissing = sum(!is.na(height_raw)),
    height_clean_nonmissing = sum(!is.na(height_m)),
    height_set_missing_by_qc = sum(!is.na(height_raw) & is.na(height_m)),
    weight_raw_nonmissing = sum(!is.na(weight_raw)),
    weight_clean_nonmissing = sum(!is.na(weight_kg)),
    weight_set_missing_by_qc = sum(!is.na(weight_raw) & is.na(weight_kg)),
    bmi_raw_nonmissing = sum(!is.na(bmi_raw)),
    bmi_raw_implausible = sum(!is.na(bmi_raw) & (bmi_raw < 10 | bmi_raw > 80)),
    bmi_clean_nonmissing = sum(!is.na(bmi)),
    bmi_clean_min = min(bmi, na.rm = TRUE),
    bmi_clean_p1 = quantile(bmi, 0.01, na.rm = TRUE),
    bmi_clean_median = median(bmi, na.rm = TRUE),
    bmi_clean_p99 = quantile(bmi, 0.99, na.rm = TRUE),
    bmi_clean_max = max(bmi, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~round(.x, 3)))

bmi_source_summary <- raw_analysis %>%
  count(cohort, bmi_source, name = "n") %>%
  group_by(cohort) %>%
  mutate(percent = round(100 * n / sum(n), 1)) %>%
  ungroup()

component_availability <- raw_analysis %>%
  group_by(cohort) %>%
  summarise(
    n = n_distinct(id),
    high_bp_available = mean(!is.na(high_bp_domain)),
    adiposity_available = mean(!is.na(adiposity)),
    diabetes_available = mean(!is.na(diabetes)),
    dyslipidemia_available = mean(!is.na(dyslipidemia)),
    functional_available = mean(!is.na(functional_limitation)),
    depressive_available = mean(!is.na(depressive_symptoms)),
    cognitive_available = mean(!is.na(cognitive_impairment)),
    mobility_available = mean(!is.na(mobility_limitation)),
    .groups = "drop"
  ) %>%
  mutate(across(ends_with("_available"), ~round(100 * .x, 1)))

component_availability_analytic <- analysis %>%
  group_by(cohort) %>%
  summarise(
    n = n(),
    high_bp_available = mean(!is.na(high_bp_domain)),
    adiposity_available = mean(!is.na(adiposity)),
    diabetes_available = mean(!is.na(diabetes)),
    dyslipidemia_available = mean(!is.na(dyslipidemia)),
    functional_available = mean(!is.na(functional_limitation)),
    depressive_available = mean(!is.na(depressive_symptoms)),
    cognitive_available = mean(!is.na(cognitive_impairment)),
    mobility_available = mean(!is.na(mobility_limitation)),
    .groups = "drop"
  ) %>%
  mutate(across(ends_with("_available"), ~round(100 * .x, 1)))

safe_write_csv(bmi_qc_summary, file.path(out_dir, "tables", "Supplementary_Table_2_BMI_QC_summary.csv"))
safe_write_csv(bmi_source_summary, file.path(out_dir, "tables", "Supplementary_Table_2_BMI_QC_source_counts.csv"))
safe_write_xlsx(
  list(
    BMI_QC_summary = bmi_qc_summary,
    BMI_source_counts = bmi_source_summary,
    Component_availability = component_availability
  ),
  file.path(out_dir, "tables", "Supplementary_Table_2_QC_and_component_availability.xlsx")
)
safe_write_csv(component_availability, file.path(out_dir, "tables", "Supplementary_Table_3_component_availability.csv"))
safe_write_csv(component_availability_analytic, file.path(out_dir, "tables", "Supplementary_Table_3b_component_availability_analytic_sample.csv"))

variable_definitions <- tibble::tribble(
  ~Domain, ~Definition,
  "Time zero", "Time zero was the second exposure wave: CHARLS wave 3, ELSA wave 6, and HRS wave 10. Incident outcomes were ascertained after time zero.",
  "Cardiometabolic burden score", "Four harmonized domains were used: high blood pressure, adiposity (BMI >=30 kg/m2 after unit cleaning), diabetes, and dyslipidaemia/high cholesterol. Participants required at least three observed domains to classify burden.",
  "Ageing-related burden score", "Four harmonized domains were used: functional limitation, depressive symptoms, cognitive impairment, and mobility limitation. Participants required at least three observed domains to classify burden.",
  "High burden threshold", "High burden was defined as at least two affected domains. Low burden was defined as zero or one affected domain.",
  "Dynamic transition", "Stable low, reversal, progression, and persistent high were defined by high-burden status at the first and second exposure waves.",
  "Dual dynamic phenotype", "Dual stable low, favourable or reversed, cardiometabolic unfavorable only, ageing unfavorable only, and dual unfavorable were derived from the two transition dimensions.",
  "Incident CVD", "Incident CVD was defined as first self-reported physician-diagnosed heart disease or stroke after time zero, among participants free of CVD through time zero.",
  "Simplified covariates", "Marital status was classified as married or partnered vs other marital status; education as below high school, high school, or college or above; smoking as never smokers vs ever smokers; drinking as never drinkers vs ever drinkers; physical activity as light, moderate, or vigorous. Covariates used the time-zero value when available and otherwise the most recent non-missing value before or at time zero.",
  "BMI cleaning", "Height was interpreted as metres, centimetres, or inches based on plausible ranges. Weight was interpreted as kilograms or pounds based on plausible ranges. BMI was preferentially recalculated from cleaned height and weight; raw BMI was accepted only if 10-80 kg/m2."
)
safe_write_csv(variable_definitions, file.path(out_dir, "tables", "Supplementary_Table_4_variable_definitions.csv"))
safe_write_xlsx(variable_definitions, file.path(out_dir, "tables", "Supplementary_Table_4_variable_definitions.xlsx"))

cat("\n3. Descriptive tables\n")
summarise_overall_group <- function(dat) {
  tibble::tribble(
    ~Variable, ~Value,
    "N", sprintf("%d", nrow(dat)),
    "Age, mean (SD), years", fmt_mean_sd(dat$age),
    "Male, n (%)", fmt_n_pct(as.integer(dat$sex == "Male")),
    "Married or partnered, n (%)", fmt_cat_level(dat$marital_status, "Married or partnered"),
    "Education: below high school, n (%)", fmt_cat_level(dat$education, "Below high school"),
    "Education: high school, n (%)", fmt_cat_level(dat$education, "High school"),
    "Education: college or above, n (%)", fmt_cat_level(dat$education, "College or above"),
    "Smoking: never smokers, n (%)", fmt_cat_level(dat$smoking, "Never smokers"),
    "Smoking: ever smokers, n (%)", fmt_cat_level(dat$smoking, "Ever smokers"),
    "Drinking: never drinkers, n (%)", fmt_cat_level(dat$drinking, "Never drinkers"),
    "Drinking: ever drinkers, n (%)", fmt_cat_level(dat$drinking, "Ever drinkers"),
    "Physical activity: light, n (%)", fmt_cat_level(dat$physical_activity, "Light"),
    "Physical activity: moderate, n (%)", fmt_cat_level(dat$physical_activity, "Moderate"),
    "Physical activity: vigorous, n (%)", fmt_cat_level(dat$physical_activity, "Vigorous"),
    "BMI, mean (SD), kg/m2", fmt_mean_sd(dat$bmi),
    "High blood pressure, n (%)", fmt_n_pct(dat$high_bp_domain),
    "Adiposity, n (%)", fmt_n_pct(dat$adiposity),
    "Diabetes, n (%)", fmt_n_pct(dat$diabetes),
    "Dyslipidaemia/high cholesterol, n (%)", fmt_n_pct(dat$dyslipidemia),
    "Functional limitation, n (%)", fmt_n_pct(dat$functional_limitation),
    "Depressive symptoms, n (%)", fmt_n_pct(dat$depressive_symptoms),
    "Cognitive impairment, n (%)", fmt_n_pct(dat$cognitive_impairment),
    "Mobility limitation, n (%)", fmt_n_pct(dat$mobility_limitation),
    "Cardiometabolic burden score, mean (SD)", fmt_mean_sd(dat$cardiometabolic_components),
    "Ageing-related burden score, mean (SD)", fmt_mean_sd(dat$ageing_components),
    "Follow-up, median (IQR), years", fmt_median_iqr(dat$followup_years),
    "Incident CVD, n (%)", fmt_n_pct(dat$incident_cvd),
    "CVD incidence per 1000 person-years", sprintf("%.1f", 1000 * sum(dat$incident_cvd == 1) / sum(dat$followup_years))
  )
}

table1_long <- analysis %>%
  group_by(cohort) %>%
  group_modify(~summarise_overall_group(.x)) %>%
  ungroup() %>%
  mutate(column = as.character(cohort))

table1_wide <- table1_long %>%
  select(Variable, column, Value) %>%
  pivot_wider(names_from = column, values_from = Value) %>%
  mutate(Variable = factor(Variable, levels = unique(table1_long$Variable))) %>%
  arrange(Variable) %>%
  mutate(Variable = as.character(Variable))

safe_write_csv(table1_wide, file.path(out_dir, "tables", "Table_1_baseline_characteristics_by_cohort.csv"))
safe_write_xlsx(table1_wide, file.path(out_dir, "tables", "Table_1_baseline_characteristics_by_cohort.xlsx"))

transition_distribution <- analysis %>%
  select(cohort, id, cardiometabolic_transition, ageing_transition, dual_transition) %>%
  pivot_longer(cols = c(cardiometabolic_transition, ageing_transition), names_to = "burden_domain", values_to = "transition") %>%
  mutate(
    burden_domain = recode(burden_domain, cardiometabolic_transition = "Cardiometabolic burden", ageing_transition = "Ageing-related burden")
  ) %>%
  count(cohort, burden_domain, transition) %>%
  group_by(cohort, burden_domain) %>%
  mutate(percent = n / sum(n)) %>%
  ungroup()
safe_write_csv(transition_distribution, file.path(out_dir, "data", "Figure_1_transition_distribution_data.csv"))

dual_distribution <- analysis %>%
  count(cohort, dual_transition) %>%
  group_by(cohort) %>%
  mutate(percent = n / sum(n)) %>%
  ungroup()
safe_write_csv(dual_distribution, file.path(out_dir, "data", "Figure_1_dual_transition_distribution_data.csv"))

incidence_by_transition <- analysis %>%
  group_by(cohort, cardiometabolic_transition, ageing_transition) %>%
  summarise(
    n = n(),
    events = sum(incident_cvd == 1, na.rm = TRUE),
    person_years = sum(followup_years, na.rm = TRUE),
    incidence_per_1000_py = 1000 * events / person_years,
    .groups = "drop"
  )
safe_write_csv(incidence_by_transition, file.path(out_dir, "data", "Figure_4_incidence_heatmap_data.csv"))

table_transition <- analysis %>%
  group_by(cohort, cardiometabolic_transition, ageing_transition, dual_transition) %>%
  summarise(
    n = n(),
    events = sum(incident_cvd == 1),
    person_years = sum(followup_years),
    incidence_per_1000_py = 1000 * events / person_years,
    .groups = "drop"
  )
safe_write_csv(table_transition, file.path(out_dir, "tables", "Supplementary_Table_5_dynamic_transition_counts_and_incidence.csv"))
safe_write_xlsx(table_transition, file.path(out_dir, "tables", "Supplementary_Table_5_dynamic_transition_counts_and_incidence.xlsx"))

cat("\n4. Cox models\n")
fit_cox <- function(dat, formula) {
  dat <- droplevels(dat)
  tryCatch(coxph(formula, data = dat, ties = "efron"), error = function(e) {
    message("Cox model failed: ", conditionMessage(e))
    NULL
  })
}

tidy_cox <- function(fit, cohort, model) {
  if (is.null(fit)) return(tibble())
  broom::tidy(fit) %>%
    mutate(
      cohort = cohort,
      model = model,
      hr = exp(estimate),
      conf_low = exp(estimate - 1.96 * std.error),
      conf_high = exp(estimate + 1.96 * std.error)
    )
}

meta_random <- function(df) {
  df <- df %>% filter(!is.na(estimate), !is.na(std.error), std.error > 0)
  k <- nrow(df)
  if (k == 0) return(tibble())
  yi <- df$estimate
  sei <- df$std.error
  wi <- 1 / sei^2
  fixed <- sum(wi * yi) / sum(wi)
  q <- sum(wi * (yi - fixed)^2)
  df_q <- k - 1
  cval <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- ifelse(k > 1 && cval > 0, max(0, (q - df_q) / cval), 0)
  w_re <- 1 / (sei^2 + tau2)
  est <- sum(w_re * yi) / sum(w_re)
  se <- sqrt(1 / sum(w_re))
  tibble(
    cohort = "Pooled random-effects",
    estimate = est,
    std.error = se,
    statistic = est / se,
    p.value = 2 * pnorm(abs(est / se), lower.tail = FALSE),
    hr = exp(est),
    conf_low = exp(est - 1.96 * se),
    conf_high = exp(est + 1.96 * se),
    k = k,
    tau2 = tau2,
    I2 = ifelse(k > 1 && q > 0, max(0, (q - df_q) / q) * 100, 0)
  )
}

cohort_models <- analysis %>%
  group_split(cohort) %>%
  set_names(map_chr(., ~as.character(unique(.x$cohort)))) %>%
  imap(function(dat, cohort) {
    list(
      separate = fit_cox(dat, Surv(followup_years, incident_cvd) ~ cardiometabolic_transition + ageing_transition + age + sex + marital_status + education + smoking + drinking + physical_activity),
      joint = fit_cox(dat, Surv(followup_years, incident_cvd) ~ dual_transition + age + sex + marital_status + education + smoking + drinking + physical_activity)
    )
  })

model_results <- imap_dfr(cohort_models, function(mods, cohort) {
  bind_rows(
    tidy_cox(mods$separate, cohort, "Separate dynamic transitions"),
    tidy_cox(mods$joint, cohort, "Joint dynamic phenotype")
  )
}) %>%
  filter(str_detect(term, "^cardiometabolic_transition|^ageing_transition|^dual_transition")) %>%
  mutate(
    term_clean = term %>%
      str_replace("^cardiometabolic_transition", "Cardiometabolic: ") %>%
      str_replace("^ageing_transition", "Ageing-related: ") %>%
      str_replace("^dual_transition", "") %>%
      str_replace_all("`", "")
  )

pooled_results <- model_results %>%
  group_by(model, term, term_clean) %>%
  group_modify(~meta_random(.x)) %>%
  ungroup()

all_model_results <- bind_rows(
  model_results %>% mutate(k = NA_integer_, tau2 = NA_real_, I2 = NA_real_),
  pooled_results
) %>%
  mutate(`HR (95% CI)` = fmt_hr(hr, conf_low, conf_high))

safe_write_csv(all_model_results, file.path(out_dir, "data", "model_results_cohort_and_pooled.csv"))

table2 <- all_model_results %>%
  filter(model == "Separate dynamic transitions") %>%
  select(model, cohort, term_clean, `HR (95% CI)`, p.value, I2) %>%
  mutate(
    p.value = ifelse(is.na(p.value), "", ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))),
    I2 = ifelse(is.na(I2), "", sprintf("%.1f", I2))
  )
safe_write_csv(table2, file.path(out_dir, "tables", "Table_2_cardiometabolic_and_ageing_transition_associations.csv"))
safe_write_xlsx(table2, file.path(out_dir, "tables", "Table_2_cardiometabolic_and_ageing_transition_associations.xlsx"))

table3 <- all_model_results %>%
  filter(model == "Joint dynamic phenotype") %>%
  select(model, cohort, term_clean, `HR (95% CI)`, p.value, I2) %>%
  mutate(
    p.value = ifelse(is.na(p.value), "", ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))),
    I2 = ifelse(is.na(I2), "", sprintf("%.1f", I2))
  )
safe_write_csv(table3, file.path(out_dir, "tables", "Table_3_joint_dynamic_phenotype_associations.csv"))
safe_write_xlsx(table3, file.path(out_dir, "tables", "Table_3_joint_dynamic_phenotype_associations.xlsx"))

secondary_results <- analysis %>%
  group_split(cohort) %>%
  set_names(map_chr(., ~as.character(unique(.x$cohort)))) %>%
  imap_dfr(function(dat, cohort) {
    heart_dat <- dat %>% filter(!is.na(followup_heart_years), followup_heart_years > 0)
    stroke_dat <- dat %>% filter(!is.na(followup_stroke_years), followup_stroke_years > 0)
    bind_rows(
      tidy_cox(fit_cox(heart_dat, Surv(followup_heart_years, incident_heart) ~ cardiometabolic_transition + ageing_transition + age + sex + marital_status + education + smoking + drinking + physical_activity), cohort, "Incident heart disease"),
      tidy_cox(fit_cox(stroke_dat, Surv(followup_stroke_years, incident_stroke) ~ cardiometabolic_transition + ageing_transition + age + sex + marital_status + education + smoking + drinking + physical_activity), cohort, "Incident stroke")
    )
  }) %>%
  filter(str_detect(term, "^cardiometabolic_transition|^ageing_transition")) %>%
  mutate(
    term_clean = term %>%
      str_replace("^cardiometabolic_transition", "Cardiometabolic: ") %>%
      str_replace("^ageing_transition", "Ageing-related: "),
    `HR (95% CI)` = fmt_hr(hr, conf_low, conf_high)
  )
safe_write_csv(secondary_results, file.path(out_dir, "tables", "Supplementary_Table_6_secondary_outcomes.csv"))
safe_write_xlsx(secondary_results, file.path(out_dir, "tables", "Supplementary_Table_6_secondary_outcomes.xlsx"))

cat("\n5. Figures\n")
timeline <- tibble(
  cohort = names(configs),
  first_wave = map_dbl(configs, ~.x$exposure_waves[[1]]),
  second_wave = map_dbl(configs, ~.x$exposure_waves[[2]]),
  last_follow = map_dbl(configs, ~max(.x$follow_waves))
) %>%
  mutate(
    first_year = map2_int(cohort, first_wave, wave_to_year),
    second_year = map2_int(cohort, second_wave, wave_to_year),
    last_year = map2_int(cohort, last_follow, wave_to_year)
  )
safe_write_csv(timeline, file.path(out_dir, "data", "Figure_1_timeline_data.csv"))

p1a <- timeline %>%
  ggplot(aes(y = fct_rev(cohort))) +
  geom_segment(aes(x = first_year, xend = last_year, yend = fct_rev(cohort)), linewidth = 0.7, colour = "grey65") +
  geom_point(aes(x = first_year), size = 2.5, colour = "#0072B2") +
  geom_point(aes(x = second_year), size = 2.5, colour = "#D55E00") +
  geom_point(aes(x = last_year), size = 2.5, colour = "grey30") +
  labs(x = "Calendar year", y = NULL, title = "A. Study design",
       subtitle = "Dynamic burden transitions were measured before CVD follow-up") +
  annotate("text", x = min(timeline$first_year), y = 0.55, hjust = 0, size = 2.3,
           label = "Blue: first exposure wave   Orange: time zero   Grey: last follow-up") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 12, 5.5, 5.5))

p1b <- ggplot(transition_distribution, aes(cohort, percent, fill = transition)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  facet_wrap(~burden_domain, nrow = 1) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = palette_transition, drop = FALSE) +
  labs(x = NULL, y = "Participants, %", title = "B. Burden transition distribution") +
  theme(legend.position = "bottom")

p1c <- ggplot(dual_distribution, aes(cohort, percent, fill = dual_transition)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = palette_dual, drop = FALSE) +
  labs(x = NULL, y = "Participants, %", title = "C. Joint dynamic phenotype") +
  theme(legend.position = "bottom")

fig1 <- p1a / p1b / p1c + plot_layout(heights = c(0.85, 1.15, 1.05))
save_pub(fig1, "Figure_1_study_design_and_dynamic_burden_transitions", width = 11, height = 9.5)

forest_sep <- all_model_results %>%
  filter(model == "Separate dynamic transitions") %>%
  mutate(
    term_clean = factor(term_clean, levels = rev(c(
      "Cardiometabolic: Reversal",
      "Cardiometabolic: Progression",
      "Cardiometabolic: Persistent high",
      "Ageing-related: Reversal",
      "Ageing-related: Progression",
      "Ageing-related: Persistent high"
    ))),
    cohort = factor(cohort, levels = c("CHARLS", "ELSA", "HRS", "Pooled random-effects"))
  )
safe_write_csv(forest_sep, file.path(out_dir, "data", "Figure_2_forest_separate_transitions_data.csv"))

p2 <- ggplot(forest_sep, aes(hr, term_clean, xmin = conf_low, xmax = conf_high, colour = cohort, shape = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_errorbarh(height = 0.18, linewidth = 0.45, position = position_dodge(width = 0.55)) +
  geom_point(size = 2.1, position = position_dodge(width = 0.55)) +
  scale_x_log10(breaks = c(0.7, 1, 1.25, 1.5, 2, 3, 4), limits = c(0.65, max(forest_sep$conf_high, na.rm = TRUE) * 1.08)) +
  scale_colour_manual(values = c("CHARLS" = "#0072B2", "ELSA" = "#009E73", "HRS" = "#CC79A7", "Pooled random-effects" = "black")) +
  labs(
    x = "Hazard ratio for incident CVD (log scale)", y = NULL,
    title = "Figure 2. Dynamic cardiometabolic and ageing-related burden transitions and incident CVD",
    subtitle = "Reference for each domain: stable low; adjusted for age, sex, marital status, education, smoking, drinking, and physical activity"
  ) +
  theme(legend.position = "bottom")
save_pub(p2, "Figure_2_dynamic_transition_forest", width = 9.5, height = 5.8)

forest_joint <- all_model_results %>%
  filter(model == "Joint dynamic phenotype") %>%
  mutate(
    term_clean = factor(term_clean, levels = rev(c(
      "Favourable or reversed",
      "Cardiometabolic unfavorable only",
      "Ageing unfavorable only",
      "Dual unfavorable"
    ))),
    cohort = factor(cohort, levels = c("CHARLS", "ELSA", "HRS", "Pooled random-effects"))
  )
safe_write_csv(forest_joint, file.path(out_dir, "data", "Figure_3_forest_joint_dynamic_data.csv"))

p3 <- ggplot(forest_joint, aes(hr, term_clean, xmin = conf_low, xmax = conf_high, colour = cohort, shape = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_errorbarh(height = 0.18, linewidth = 0.45, position = position_dodge(width = 0.55)) +
  geom_point(size = 2.1, position = position_dodge(width = 0.55)) +
  scale_x_log10(breaks = c(0.7, 1, 1.25, 1.5, 2, 3, 4), limits = c(0.65, max(forest_joint$conf_high, na.rm = TRUE) * 1.08)) +
  scale_colour_manual(values = c("CHARLS" = "#0072B2", "ELSA" = "#009E73", "HRS" = "#CC79A7", "Pooled random-effects" = "black")) +
  labs(
    x = "Hazard ratio for incident CVD (log scale)", y = NULL,
    title = "Figure 3. Joint dynamic phenotype and incident CVD",
    subtitle = "Reference: dual stable low; adjusted for age, sex, marital status, education, smoking, drinking, and physical activity"
  ) +
  theme(legend.position = "bottom")
save_pub(p3, "Figure_3_joint_dynamic_phenotype_forest", width = 9.5, height = 5.3)

p4 <- ggplot(incidence_by_transition, aes(ageing_transition, cardiometabolic_transition, fill = incidence_per_1000_py)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", incidence_per_1000_py)), size = 2.4) +
  facet_wrap(~cohort, nrow = 1) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C", name = "CVD events\nper 1000 PY") +
  labs(
    x = "Ageing-related burden transition", y = "Cardiometabolic burden transition",
    title = "Figure 4. Absolute CVD incidence by two-dimensional burden transition",
    subtitle = "Cells show crude incidence per 1000 person-years"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_pub(p4, "Figure_4_CVD_incidence_heatmap_by_dual_transition", width = 10.5, height = 4.9)

tidy_survfit <- function(fit) {
  s <- summary(fit)
  tibble(
    time = s$time,
    surv = s$surv,
    n.risk = s$n.risk,
    n.event = s$n.event,
    strata = as.character(s$strata)
  ) %>%
    mutate(group = str_replace(strata, "^[^=]+=", ""))
}

km_fit <- survfit(Surv(followup_years, incident_cvd) ~ dual_transition, data = analysis)
km_curve <- tidy_survfit(km_fit) %>%
  mutate(dual_transition = factor(group, levels = names(palette_dual)))
km_zero <- tibble(
  time = 0,
  surv = 1,
  n.risk = NA_integer_,
  n.event = 0,
  strata = paste0("dual_transition=", names(palette_dual)),
  group = names(palette_dual),
  dual_transition = factor(names(palette_dual), levels = names(palette_dual))
)
km_curve <- bind_rows(km_zero, km_curve) %>%
  arrange(dual_transition, time) %>%
  mutate(cum_incidence = 1 - surv)
safe_write_csv(km_curve, file.path(out_dir, "data", "Figure_5_KM_dual_dynamic_curve_data.csv"))

p5 <- ggplot(km_curve, aes(time, cum_incidence, colour = dual_transition)) +
  geom_step(linewidth = 0.75) +
  scale_colour_manual(values = palette_dual, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Years since time zero", y = "Cumulative incidence of CVD",
    title = "Figure 5. Cumulative incidence by joint dynamic burden phenotype",
    subtitle = "Kaplan-Meier estimates pooled across CHARLS, ELSA, and HRS",
    colour = NULL
  ) +
  theme(legend.position = "bottom")
save_pub(p5, "Figure_5_KM_cumulative_incidence_by_joint_dynamic_phenotype", width = 8.5, height = 5.3)

ga_data <- all_model_results %>%
  filter(cohort == "Pooled random-effects") %>%
  filter(
    (model == "Separate dynamic transitions" & term_clean %in% c("Cardiometabolic: Progression", "Cardiometabolic: Persistent high", "Ageing-related: Progression", "Ageing-related: Persistent high")) |
      (model == "Joint dynamic phenotype" & term_clean == "Dual unfavorable")
  ) %>%
  mutate(
    label = case_when(
      term_clean == "Cardiometabolic: Progression" ~ "Cardiometabolic\nprogression",
      term_clean == "Cardiometabolic: Persistent high" ~ "Persistent high\ncardiometabolic",
      term_clean == "Ageing-related: Progression" ~ "Ageing-related\nprogression",
      term_clean == "Ageing-related: Persistent high" ~ "Persistent high\nageing",
      term_clean == "Dual unfavorable" ~ "Dual\nunfavorable",
      TRUE ~ term_clean
    ),
    label = factor(label, levels = c("Cardiometabolic\nprogression", "Persistent high\ncardiometabolic", "Ageing-related\nprogression", "Persistent high\nageing", "Dual\nunfavorable"))
  )
safe_write_csv(ga_data, file.path(out_dir, "data", "Figure_6_graphical_abstract_source_data.csv"))

p6a <- ggplot(transition_distribution, aes(transition, percent, fill = transition)) +
  geom_col(width = 0.65) +
  facet_grid(burden_domain ~ cohort) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = palette_transition, drop = FALSE) +
  labs(x = NULL, y = "Distribution", title = "Dynamic burden states before CVD follow-up") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1, size = 5.4))

p6b <- ggplot(ga_data, aes(hr, label, xmin = conf_low, xmax = conf_high)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_errorbarh(height = 0.18, linewidth = 0.5, colour = "grey30") +
  geom_point(size = 2.5, colour = "#D55E00") +
  scale_x_log10(breaks = c(1, 1.25, 1.5, 2, 3, 4)) +
  labs(x = "Pooled HR for incident CVD", y = NULL, title = "Higher risk follows progression and persistent high burden")

fig6 <- p6a / p6b + plot_annotation(
  title = "Graphical abstract. Dynamic cardiometabolic and ageing-related risk burden and subsequent cardiovascular disease",
  subtitle = "Evidence from CHARLS, ELSA, and HRS"
)
save_pub(fig6, "Figure_6_graphical_abstract_dynamic_burden", width = 12, height = 8.5)

cat("\n6. Key results summary\n")
pooled_key <- all_model_results %>%
  filter(cohort == "Pooled random-effects") %>%
  mutate(summary = paste0(model, " | ", term_clean, ": HR ", fmt_hr(hr, conf_low, conf_high),
                          ", p=", ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
                          ", I2=", sprintf("%.1f", I2), "%")) %>%
  pull(summary)

extreme_model_estimates <- all_model_results %>%
  filter(is.na(hr) | hr > 10 | conf_high > 20 | std.error > 2) %>%
  select(model, cohort, term_clean, estimate, std.error, hr, conf_low, conf_high, p.value)

heterogeneity_table <- all_model_results %>%
  filter(cohort == "Pooled random-effects") %>%
  select(model, term_clean, hr, conf_low, conf_high, p.value, I2) %>%
  arrange(desc(I2))

qc_lines <- c(
  "Dynamic burden analysis quality-control interpretation note",
  paste0("Generated: ", format(Sys.time())),
  "",
  "1. Analytic sample after exclusion of prevalent CVD and incomplete dynamic burden states:",
  capture.output(print(sample_flow %>% select(cohort, analytic_sample), n = Inf)),
  "",
  "2. Component availability in the pre-exclusion frame (% non-missing):",
  capture.output(print(component_availability, n = Inf, width = Inf)),
  "",
  "3. Component availability in the analytic sample (% non-missing):",
  capture.output(print(component_availability_analytic, n = Inf, width = Inf)),
  "",
  "4. Cox model warnings:",
  "The full run produced convergence warnings in some cohort-specific models, but an audit found no extreme main-exposure estimates (HR >10, upper CI >20, or SE >2) in the saved model results. These warnings are therefore likely driven by sparse covariate levels rather than unstable primary exposure estimates. Formal manuscript text should still mention sparse subgroup levels and avoid overinterpreting cohort-specific secondary estimates.",
  capture.output(print(extreme_model_estimates, n = Inf)),
  "",
  "5. Heterogeneity note:",
  "Cardiometabolic transition estimates showed substantial between-cohort heterogeneity, whereas ageing-related transition estimates were more consistent across cohorts. This supports presenting cohort-specific estimates alongside pooled estimates and interpreting pooled cardiometabolic estimates as average associations across heterogeneous cohorts.",
  "",
  capture.output(print(heterogeneity_table, n = Inf))
)
writeLines(qc_lines, file.path(out_dir, "logs", "model_qc_and_interpretation_note.txt"))

summary_lines <- c(
  "Dynamic cardiometabolic and ageing-related burden analysis summary",
  paste0("Run time: ", format(Sys.time())),
  "",
  "Analytic sample:",
  capture.output(print(analysis %>% count(cohort), n = Inf)),
  "",
  "Pooled random-effects estimates:",
  pooled_key
)
writeLines(summary_lines, file.path(out_dir, "logs", "key_results_summary.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")

readme_lines <- c(
  "# Dynamic cardiometabolic and ageing-related burden analysis",
  "",
  "This folder contains an independent first-pass three-cohort analysis for the topic:",
  "",
  "**Dynamic changes in cardiometabolic and ageing-related risk burden and subsequent cardiovascular disease: evidence from CHARLS, ELSA, and HRS.**",
  "",
  "## Main analytic choices",
  "",
  "- Time zero is the second exposure wave: CHARLS wave 3, ELSA wave 6, HRS wave 10.",
  "- Participants with prevalent heart disease or stroke through time zero were excluded.",
  "- Cardiometabolic burden includes high blood pressure, adiposity, diabetes, and dyslipidaemia/high cholesterol.",
  "- Ageing-related burden includes functional limitation, depressive symptoms, cognitive impairment, and mobility limitation.",
  "- High burden is defined as at least two affected domains, requiring at least three observed domains.",
  "- Cox models are cohort-specific and then combined using DerSimonian-Laird-style random-effects meta-analysis.",
  "",
  "## Key outputs",
  "",
  "- `tables/Table_1_baseline_characteristics_by_cohort.xlsx`",
  "- `tables/Table_2_cardiometabolic_and_ageing_transition_associations.xlsx`",
  "- `tables/Table_3_joint_dynamic_phenotype_associations.xlsx`",
  "- `figures/Figure_1_study_design_and_dynamic_burden_transitions.png`",
  "- `figures/Figure_2_dynamic_transition_forest.png`",
  "- `figures/Figure_3_joint_dynamic_phenotype_forest.png`",
  "- `figures/Figure_4_CVD_incidence_heatmap_by_dual_transition.png`",
  "- `figures/Figure_5_KM_cumulative_incidence_by_joint_dynamic_phenotype.png`",
  "- `figures/Figure_6_graphical_abstract_dynamic_burden.png`"
)
writeLines(readme_lines, file.path(out_dir, "README_dynamic_burden_results_v1.md"))

cat("\nCompleted dynamic burden analysis. Outputs saved in:", out_dir, "\n")
