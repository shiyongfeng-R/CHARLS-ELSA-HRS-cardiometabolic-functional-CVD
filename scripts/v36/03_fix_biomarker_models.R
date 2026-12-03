#!/usr/bin/env Rscript
# V36 script 03: corrected biomarker-defined diabetes/dyslipidaemia models.
# Fixes: (1) join domain indicators from the primary file, not the MICE object;
# (2) CHARLS 2011 ID padding; (3) ELSA fglu + mmol/L lipid cuts + wave-6 HbA1c in mmol/mol.
# Aggregate output only.

source("scripts/00_paths_and_helpers.R")
session_stamp("03_fix_biomarker_models")
log_message("===== Script 03 start =====")

has_haven <- requireNamespace("haven", quietly = TRUE)
need_file(primary_path)
need_file(mice_path)
primary <- read_csv(primary_path, show_col_types = FALSE) %>% prepare_factors()
imputations <- readRDS(mice_path)
completed <- lapply(imputations, function(imp) {
  lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))
})
# domain indicators live on the primary file, not in the MICE objects
domains <- primary %>%
  transmute(
    cohort = as.character(cohort), id = as.character(id),
    high_bp_domain_t0, adiposity_t0, diabetes_t0, dyslipidemia_t0,
    high_bp_domain_tminus4, adiposity_tminus4, diabetes_tminus4, dyslipidemia_tminus4,
    vulnerability_definite_t0, vulnerability_definite_tminus4
  )

formula_a <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
formula_b <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
zap <- function(x) if (requireNamespace("haven", quietly = TRUE)) haven::zap_labels(x) else x

safe_read_dta <- function(path, cols = NULL) {
  if (!has_haven || !file.exists(path)) return(NULL)
  tryCatch({
    if (is.null(cols)) haven::read_dta(path) else {
      nm <- names(haven::read_dta(path, n_max = 0))
      use <- intersect(cols, nm)
      if (!length(use)) return(NULL)
      haven::read_dta(path, col_select = all_of(use))
    }
  }, error = function(e) { log_message(conditionMessage(e)); NULL })
}

id_schemes <- function(raw) {
  x <- trimws(as.character(raw))
  x_num <- suppressWarnings(as.numeric(x))
  list(
    raw = x,
    pad9 = ifelse(is.finite(x_num), sprintf("%09.0f", x_num), x),
    pad10 = ifelse(is.finite(x_num), sprintf("%010.0f", x_num), x),
    pad11 = ifelse(is.finite(x_num), sprintf("%011.0f", x_num), x),
    pad12 = ifelse(is.finite(x_num), sprintf("%012.0f", x_num), x),
    lead0 = paste0("0", x),
    drop0 = sub("^0+", "", x)
  )
}
best_id <- function(raw, target, label) {
  sch <- id_schemes(raw)
  rates <- vapply(sch, function(v) mean(target %in% v), numeric(1))
  log_message(label, " ID merge rates: ", paste(names(rates), sprintf("%.3f", rates), collapse = ", "))
  names(rates)[which.max(rates)]
}

# ----- CHARLS blood -----
ch11 <- safe_read_dta(charls_blood_2011)
ch15 <- safe_read_dta(charls_blood_2015)
charls_bio <- NULL
if (!is.null(ch11) && !is.null(ch15)) {
  tgt <- unique(as.character(primary$id[primary$cohort == "CHARLS"]))
  # nchar distribution only
  nchar_tab <- function(ids, src) {
    nch <- nchar(ids)
    as_tibble(as.data.frame(table(nch), stringsAsFactors = FALSE)) %>%
      transmute(source = src, nchar = as.integer(as.character(nch)), n = Freq)
  }
  write_aggregate_csv(bind_rows(
    nchar_tab(tgt, "V35 primary CHARLS id"),
    nchar_tab(as.character(zap(ch11$ID)), "CHARLS 2011 blood ID"),
    nchar_tab(as.character(zap(ch15$ID)), "CHARLS 2015 blood ID")
  ), file.path(results_dir, "V36_07_charls_id_nchar_distribution.csv"))
  s11 <- best_id(zap(ch11$ID), tgt, "CHARLS 2011 blood")
  s15 <- best_id(zap(ch15$ID), tgt, "CHARLS 2015 blood")
  a <- tibble(
    id = id_schemes(zap(ch11$ID))[[s11]],
    glu_tm4 = as.numeric(zap(ch11$newglu)), hba1c_tm4 = as.numeric(zap(ch11$newhba1c)),
    fasting_tm4 = as.numeric(zap(ch11$qc1_va003)),
    tc_tm4 = as.numeric(zap(ch11$newcho)), ldl_tm4 = as.numeric(zap(ch11$newldl))
  )
  b <- tibble(
    id = id_schemes(zap(ch15$ID))[[s15]],
    glu_t0 = as.numeric(zap(ch15$bl_glu)), hba1c_t0 = as.numeric(zap(ch15$bl_hbalc)),
    fasting_t0 = as.numeric(zap(ch15$bl_fasting)),
    tc_t0 = as.numeric(zap(ch15$bl_cho)), ldl_t0 = as.numeric(zap(ch15$bl_ldl))
  )
  charls_bio <- full_join(a, b, by = "id")
  log_message("CHARLS primary merge after ID fix: T-4=", sprintf("%.3f", mean(tgt %in% a$id)),
              " T0=", sprintf("%.3f", mean(tgt %in% b$id)),
              " both=", sprintf("%.3f", mean(tgt %in% a$id & tgt %in% b$id)))
}

# ----- ELSA nurse, corrected mapping/units -----
# w4/w6: idauniq, fglu (mmol/L, fasting), hba1c (w4 %; w6 mmol/mol), chol/ldl (mmol/L)
ifcc_to_ngsp <- function(x) {
  # IFCC mmol/mol -> NGSP %
  (x / 10.929) + 2.15
}
elsa_bio <- NULL
d4 <- safe_read_dta(elsa_nurse_w4, c("idauniq", "fglu", "hba1c", "chol", "ldl"))
d6 <- safe_read_dta(elsa_nurse_w6, c("idauniq", "fglu", "hba1c", "chol", "ldl"))
if (!is.null(d4) && !is.null(d6)) {
  tgt <- unique(as.character(primary$id[primary$cohort == "ELSA"]))
  s4 <- best_id(zap(d4$idauniq), tgt, "ELSA nurse w4")
  s6 <- best_id(zap(d6$idauniq), tgt, "ELSA nurse w6")
  # w6 HbA1c label is mmol/mol; values typically 20-150 rather than 4-15
  hba6_raw <- as.numeric(zap(d6$hba1c))
  hba6_is_ifcc <- isTRUE(median(hba6_raw, na.rm = TRUE) > 15)
  log_message("ELSA w6 HbA1c median=", sprintf("%.2f", median(hba6_raw, na.rm = TRUE)),
              " treated as ", if (hba6_is_ifcc) "mmol/mol (converted to %)" else "%")
  a <- tibble(
    id = id_schemes(zap(d4$idauniq))[[s4]],
    glu_tm4 = as.numeric(zap(d4$fglu)),
    hba1c_tm4 = as.numeric(zap(d4$hba1c)),
    fasting_tm4 = 1,
    tc_tm4 = as.numeric(zap(d4$chol)), ldl_tm4 = as.numeric(zap(d4$ldl))
  )
  a$hba1c_tm4 <- ifelse(!is.na(a$hba1c_tm4) & a$hba1c_tm4 > 15, ifcc_to_ngsp(a$hba1c_tm4), a$hba1c_tm4)
  b <- tibble(
    id = id_schemes(zap(d6$idauniq))[[s6]],
    glu_t0 = as.numeric(zap(d6$fglu)),
    hba1c_t0 = as.numeric(zap(d6$hba1c)),
    fasting_t0 = 1,
    tc_t0 = as.numeric(zap(d6$chol)), ldl_t0 = as.numeric(zap(d6$ldl))
  )
  if (hba6_is_ifcc) b$hba1c_t0 <- ifcc_to_ngsp(b$hba1c_t0)
  elsa_bio <- full_join(a, b, by = "id")
  log_message("ELSA primary merge: T-4=", sprintf("%.3f", mean(tgt %in% a$id)),
              " T0=", sprintf("%.3f", mean(tgt %in% b$id)))
}

# ----- HRS DBS (already had ~21% merge, expected for rotating half-sample) -----
h06 <- safe_read_dta(hrs_biomk_2006)
h10 <- safe_read_dta(hrs_biomk_2010)
hrs_bio <- NULL
if (!is.null(h06) && !is.null(h10)) {
  tgt <- unique(as.character(primary$id[primary$cohort == "HRS"]))
  make_raw <- function(d) paste0(as.character(zap(d$HHID)), as.character(zap(d$PN)))
  s06 <- best_id(make_raw(h06), tgt, "HRS BIOMK06")
  s10 <- best_id(make_raw(h10), tgt, "HRS BIOMK10")
  a <- tibble(
    id = id_schemes(make_raw(h06))[[s06]],
    glu_tm4 = NA_real_, hba1c_tm4 = as.numeric(zap(h06$KA1C_ADJ)), fasting_tm4 = NA_real_,
    tc_tm4 = as.numeric(zap(h06$KTC_ADJ)), ldl_tm4 = NA_real_
  )
  b <- tibble(
    id = id_schemes(make_raw(h10))[[s10]],
    glu_t0 = NA_real_, hba1c_t0 = as.numeric(zap(h10$MA1C_ADJ)), fasting_t0 = NA_real_,
    tc_t0 = as.numeric(zap(h10$MTC_ADJ)), ldl_t0 = NA_real_
  )
  hrs_bio <- full_join(a, b, by = "id")
}

make_joint <- function(cm, vul) {
  factor(case_when(
    cm == 0 & vul == 0 ~ "Dual low",
    cm == 1 & vul == 0 ~ "Cardiometabolic high only",
    cm == 0 & vul == 1 ~ "Multidomain vulnerability high only",
    cm == 1 & vul == 1 ~ "Dual high",
    TRUE ~ NA_character_
  ), levels = joint_levels)
}
definite_burden <- function(positive, observed, total = 4, threshold = 2) {
  case_when(
    is.na(positive) | is.na(observed) ~ NA_integer_,
    positive >= threshold ~ 1L,
    positive + (total - observed) < threshold ~ 0L,
    TRUE ~ NA_integer_
  )
}

fit_biomarker_models <- function(cc, bio_person, glu_cut, tc_cut, ldl_cut, use_glucose, unit_note) {
  if (is.null(bio_person) || !nrow(bio_person)) return(NULL)
  log_message("  biomarker models for ", cc, " [", unit_note, "]")
  recode_dm <- function(dx, glu, hba, fast) {
    as.integer(case_when(
      dx == 1 | (!is.na(hba) & hba >= 6.5) | (use_glucose & !is.na(fast) & fast == 1 & !is.na(glu) & glu >= glu_cut) ~ 1L,
      !is.na(dx) | !is.na(hba) | (use_glucose & !is.na(fast) & fast == 1 & !is.na(glu)) ~ 0L,
      TRUE ~ NA_integer_
    ))
  }
  recode_lip <- function(dx, tc, ldl) {
    as.integer(case_when(
      dx == 1 | (!is.na(tc) & tc >= tc_cut) | (!is.na(ldl) & ldl >= ldl_cut) ~ 1L,
      !is.na(dx) | !is.na(tc) | !is.na(ldl) ~ 0L,
      TRUE ~ NA_integer_
    ))
  }
  current_fits <- history_fits <- list()
  n1 <- ev1 <- NA_integer_
  n_with_bio <- NA_integer_
  for (i in seq_along(completed[[cc]])) {
    z <- completed[[cc]][[i]] %>%
      mutate(id = as.character(id), cohort = as.character(cohort)) %>%
      select(-any_of(c("high_bp_domain_t0","adiposity_t0","diabetes_t0","dyslipidemia_t0",
                       "high_bp_domain_tminus4","adiposity_tminus4","diabetes_tminus4","dyslipidemia_tminus4",
                       "vulnerability_definite_t0","vulnerability_definite_tminus4"))) %>%
      left_join(domains %>% filter(cohort == cc) %>% select(-cohort), by = "id") %>%
      left_join(bio_person, by = "id")
    dm0 <- recode_dm(z$diabetes_t0, z$glu_t0, z$hba1c_t0, z$fasting_t0)
    dm4 <- recode_dm(z$diabetes_tminus4, z$glu_tm4, z$hba1c_tm4, z$fasting_tm4)
    lip0 <- recode_lip(z$dyslipidemia_t0, z$tc_t0, z$ldl_t0)
    lip4 <- recode_lip(z$dyslipidemia_tminus4, z$tc_tm4, z$ldl_tm4)
    cm_t0_pos <- rowSums(cbind(as.numeric(z$high_bp_domain_t0), as.numeric(z$adiposity_t0), dm0, lip0), na.rm = TRUE)
    cm_t0_obs <- rowSums(!is.na(cbind(as.numeric(z$high_bp_domain_t0), as.numeric(z$adiposity_t0), dm0, lip0)))
    cm_tm4_pos <- rowSums(cbind(as.numeric(z$high_bp_domain_tminus4), as.numeric(z$adiposity_tminus4), dm4, lip4), na.rm = TRUE)
    cm_tm4_obs <- rowSums(!is.na(cbind(as.numeric(z$high_bp_domain_tminus4), as.numeric(z$adiposity_tminus4), dm4, lip4)))
    z$joint_t0 <- make_joint(definite_burden(cm_t0_pos, cm_t0_obs), as.integer(z$vulnerability_definite_t0))
    z$joint_tminus4 <- make_joint(definite_burden(cm_tm4_pos, cm_tm4_obs), as.integer(z$vulnerability_definite_tminus4))
    if (i == 1) {
      n_with_bio <- sum(!is.na(z$hba1c_t0) | !is.na(z$hba1c_tm4) | !is.na(z$glu_t0) | !is.na(z$tc_t0) | !is.na(z$tc_tm4))
    }
    z <- z %>% filter(!is.na(joint_t0), !is.na(joint_tminus4))
    if (i == 1) { n1 <- nrow(z); ev1 <- sum(z$incident_cvd) }
    if (nrow(z) < 300 || sum(z$incident_cvd) < 20) {
      log_message("    too few classifiable rows in ", cc, " n=", nrow(z))
      return(NULL)
    }
    current_fits[[i]] <- fit_cox(formula_a, z)
    history_fits[[i]] <- fit_cox(formula_b, z)
  }
  list(
    coef = bind_rows(
      pool_coefficients(current_fits, cc, "Model A, biomarker-defined CM domains"),
      pool_coefficients(history_fits, cc, "Model B, biomarker-defined CM domains")
    ) %>% mutate(n = n1, events = ev1, n_with_any_biomarker_in_primary = n_with_bio, unit_note = unit_note, .before = 1),
    glob = d1_result(history_fits, current_fits, "Historical state after biomarker recode") %>%
      mutate(cohort = cc, n = n1, events = ev1, unit_note = unit_note, .before = 1)
  )
}

bio_coef <- list(); bio_glob <- list()
if (!is.null(charls_bio)) {
  out <- tryCatch(fit_biomarker_models("CHARLS", charls_bio, glu_cut = 126, tc_cut = 240, ldl_cut = 160,
                                       use_glucose = TRUE, unit_note = "glucose mg/dL; HbA1c %; lipids mg/dL"),
                  error = function(e) { log_message("CHARLS error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}
if (!is.null(elsa_bio)) {
  # fasting glucose 7.0 mmol/L = 126 mg/dL; TC 6.21 mmol/L = 240 mg/dL; LDL 4.14 mmol/L = 160 mg/dL
  out <- tryCatch(fit_biomarker_models("ELSA", elsa_bio, glu_cut = 7.0, tc_cut = 6.21, ldl_cut = 4.14,
                                       use_glucose = TRUE, unit_note = "fglu mmol/L (fasting); HbA1c % after IFCC conversion of wave 6; lipids mmol/L"),
                  error = function(e) { log_message("ELSA error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}
if (!is.null(hrs_bio)) {
  out <- tryCatch(fit_biomarker_models("HRS", hrs_bio, glu_cut = 126, tc_cut = 240, ldl_cut = 160,
                                       use_glucose = FALSE, unit_note = "NHANES-equivalent HbA1c % and total cholesterol; no glucose/LDL"),
                  error = function(e) { log_message("HRS error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}

if (length(bio_coef)) {
  bc <- bind_rows(bio_coef)
  write_aggregate_csv(bc, file.path(results_dir, "V36_07_biomarker_model_coefficients.csv"))
  write_aggregate_csv(bc %>% filter(grepl("^joint_t0|^joint_tminus4", term), grepl("Model B", model)),
                      file.path(results_dir, "V36_07_biomarker_model_key_HRs.csv"))
}
if (length(bio_glob)) write_aggregate_csv(bind_rows(bio_glob), file.path(results_dir, "V36_07_biomarker_model_global_tests.csv"))
log_message("===== Script 03 finished =====")
