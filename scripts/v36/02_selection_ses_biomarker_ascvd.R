#!/usr/bin/env Rscript
# V36 script 02: selection, SES, biomarkers, ASCVD, exposure-imputation feasibility.
# Aggregate CSVs only. Does not modify the V35 folder. Never prints identifiers.

source("scripts/00_paths_and_helpers.R")
session_stamp("02_selection_ses_biomarker_ascvd")
log_message("===== Script 02 start =====")

has_haven <- requireNamespace("haven", quietly = TRUE)
if (!has_haven) log_message("WARNING: haven is not installed; source-file merges will be skipped")

need_file(primary_path)
need_file(mice_path)
need_file(disposition_path)

primary <- read_csv(primary_path, show_col_types = FALSE) %>% prepare_factors()
disposition <- read_csv(disposition_path, show_col_types = FALSE) %>%
  mutate(cohort = as.character(cohort), id = as.character(id))
imputations <- readRDS(mice_path)
completed <- lapply(imputations, function(imp) {
  lapply(seq_len(imp$m), function(i) prepare_factors(mice::complete(imp, i)))
})

formula_a <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", covariate_rhs))
formula_b <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", covariate_rhs))

safe_read_dta <- function(path, cols = NULL) {
  if (!has_haven || !file.exists(path)) return(NULL)
  tryCatch({
    if (is.null(cols)) {
      haven::read_dta(path)
    } else {
      nm <- names(haven::read_dta(path, n_max = 0))
      use <- intersect(cols, nm)
      if (!length(use)) return(NULL)
      haven::read_dta(path, col_select = all_of(use))
    }
  }, error = function(e) {
    log_message("read_dta failed for ", path, ": ", conditionMessage(e))
    NULL
  })
}

dta_names <- function(path) {
  if (!has_haven || !file.exists(path)) return(character(0))
  tryCatch(names(haven::read_dta(path, n_max = 0)), error = function(e) character(0))
}

dta_labels <- function(path, cols) {
  if (!has_haven || !file.exists(path)) return(tibble())
  tryCatch({
    d <- haven::read_dta(path, n_max = 0)
    keep <- intersect(cols, names(d))
    tibble(
      file = basename(path),
      variable = keep,
      label = vapply(keep, function(nm) {
        lb <- attr(d[[nm]], "label")
        if (is.null(lb) || is.na(lb)) "" else as.character(lb)
      }, character(1))
    )
  }, error = function(e) tibble())
}

zap <- function(x) {
  if (requireNamespace("haven", quietly = TRUE)) haven::zap_labels(x) else x
}

fmt_cell <- function(n) ifelse(is.na(n), NA_character_, ifelse(n < 10, "<10", as.character(as.integer(n))))


# ===========================================================================
# A. Excluded vs included at the definitive-classification step
# ===========================================================================
log_message("Building excluded-vs-included comparison")
stopifnot(nrow(disposition) == 62928L)

disp_flags <- disposition %>%
  mutate(
    definitive = as.integer(definitive_two_assessments == 1 | definitive_two_assessments == TRUE),
    in_primary = as.integer(final_primary == 1 | final_primary == TRUE)
  )

stage_counts <- disp_flags %>%
  group_by(cohort) %>%
  summarise(
    exposure_frame_n = n(),
    definitive_n = sum(definitive == 1, na.rm = TRUE),
    excluded_classification_n = sum(definitive != 1, na.rm = TRUE),
    excluded_classification_percent = 100 * mean(definitive != 1, na.rm = TRUE),
    age_eligible_n = sum(age_eligible == 1 | age_eligible == TRUE, na.rm = TRUE),
    cvd_free_n = sum(cvd_free_through_t0 == 1 | cvd_free_through_t0 == TRUE, na.rm = TRUE),
    outcome_available_n = sum(outcome_record_available == 1 | outcome_record_available == TRUE, na.rm = TRUE),
    final_primary_n = sum(in_primary == 1, na.rm = TRUE),
    .groups = "drop"
  )
write_aggregate_csv(stage_counts, file.path(results_dir, "V36_04_disposition_stage_counts.csv"))

balance_rows <- list()
for (cc in unique(disp_flags$cohort)) {
  d <- disp_flags %>% filter(cohort == cc)
  inc <- d %>% filter(definitive == 1)
  exc <- d %>% filter(definitive != 1)
  age_inc <- inc$age[is.finite(inc$age)]
  age_exc <- exc$age[is.finite(exc$age)]
  pooled_sd <- sqrt((var(age_inc) + var(age_exc)) / 2)
  smd_age <- if (is.finite(pooled_sd) && pooled_sd > 0) (mean(age_inc) - mean(age_exc)) / pooled_sd else NA_real_
  balance_rows[[length(balance_rows) + 1]] <- tibble(
    cohort = cc, variable = "age_at_T0",
    included_n = nrow(inc), excluded_n = nrow(exc),
    included_n_observed = length(age_inc), excluded_n_observed = length(age_exc),
    included_mean = mean(age_inc), excluded_mean = mean(age_exc),
    included_sd = sd(age_inc), excluded_sd = sd(age_exc),
    included_percent = NA_real_, excluded_percent = NA_real_,
    smd = smd_age,
    included_n_display = fmt_cell(length(age_inc)),
    excluded_n_display = fmt_cell(length(age_exc))
  )
  for (lvl in c("Female", "Male")) {
    p_inc <- mean(as.character(inc$sex) == lvl, na.rm = TRUE)
    p_exc <- mean(as.character(exc$sex) == lvl, na.rm = TRUE)
    n_inc <- sum(as.character(inc$sex) == lvl, na.rm = TRUE)
    n_exc <- sum(as.character(exc$sex) == lvl, na.rm = TRUE)
    pbar <- mean(c(p_inc, p_exc), na.rm = TRUE)
    smd <- if (is.finite(pbar) && pbar > 0 && pbar < 1) (p_inc - p_exc) / sqrt(pbar * (1 - pbar)) else NA_real_
    balance_rows[[length(balance_rows) + 1]] <- tibble(
      cohort = cc, variable = paste0("sex_", lvl),
      included_n = nrow(inc), excluded_n = nrow(exc),
      included_n_observed = sum(!is.na(inc$sex)), excluded_n_observed = sum(!is.na(exc$sex)),
      included_mean = NA_real_, excluded_mean = NA_real_,
      included_sd = NA_real_, excluded_sd = NA_real_,
      included_percent = 100 * p_inc, excluded_percent = 100 * p_exc,
      smd = smd,
      included_n_display = fmt_cell(n_inc),
      excluded_n_display = fmt_cell(n_exc)
    )
  }
  balance_rows[[length(balance_rows) + 1]] <- tibble(
    cohort = cc, variable = "sex_missing",
    included_n = nrow(inc), excluded_n = nrow(exc),
    included_n_observed = nrow(inc), excluded_n_observed = nrow(exc),
    included_mean = NA_real_, excluded_mean = NA_real_,
    included_sd = NA_real_, excluded_sd = NA_real_,
    included_percent = 100 * mean(is.na(inc$sex)), excluded_percent = 100 * mean(is.na(exc$sex)),
    smd = NA_real_,
    included_n_display = fmt_cell(sum(is.na(inc$sex))),
    excluded_n_display = fmt_cell(sum(is.na(exc$sex)))
  )
  balance_rows[[length(balance_rows) + 1]] <- tibble(
    cohort = cc, variable = "age_missing",
    included_n = nrow(inc), excluded_n = nrow(exc),
    included_n_observed = nrow(inc), excluded_n_observed = nrow(exc),
    included_mean = NA_real_, excluded_mean = NA_real_,
    included_sd = NA_real_, excluded_sd = NA_real_,
    included_percent = 100 * mean(!is.finite(inc$age)), excluded_percent = 100 * mean(!is.finite(exc$age)),
    smd = NA_real_,
    included_n_display = fmt_cell(sum(!is.finite(inc$age))),
    excluded_n_display = fmt_cell(sum(!is.finite(exc$age)))
  )
}
write_aggregate_csv(bind_rows(balance_rows), file.path(results_dir, "V36_04_excluded_vs_included_age_sex.csv"))

# ===========================================================================
# B. Merge SES / insurance / residence
# ===========================================================================
log_message("Merging SES covariates from source files")
ses_availability <- list()
label_rows <- list()
ses_by_person <- list()

if (file.exists(charls_harmonized) && has_haven) {
  ch_names <- dta_names(charls_harmonized)
  ch_cols <- intersect(
    c("ID", "r3hukou", "h3rural", "r3rural2",
      "r3higov", "r3hipriv", "r3hiothp",
      "h3atotb", "hh3atotb", "hh3itot", "h3itot"),
    ch_names
  )
  label_rows[[length(label_rows) + 1]] <- dta_labels(charls_harmonized, ch_cols)
  ch <- safe_read_dta(charls_harmonized, ch_cols)
  if (!is.null(ch) && "ID" %in% names(ch)) {
    ch <- ch %>% mutate(id = as.character(zap(ID)))
    rural_col <- if ("h3rural" %in% names(ch)) "h3rural" else if ("r3rural2" %in% names(ch)) "r3rural2" else NA_character_
    wealth_col <- if ("h3atotb" %in% names(ch)) "h3atotb" else if ("hh3atotb" %in% names(ch)) "hh3atotb" else NA_character_
    income_col <- if ("hh3itot" %in% names(ch)) "hh3itot" else if ("h3itot" %in% names(ch)) "h3itot" else NA_character_
    ch_ses <- ch %>%
      transmute(
        cohort = "CHARLS",
        id = id,
        hukou = if ("r3hukou" %in% names(ch)) as.character(haven::as_factor(r3hukou)) else NA_character_,
        residence = if (!is.na(rural_col)) as.character(haven::as_factor(.data[[rural_col]])) else NA_character_,
        higov = if ("r3higov" %in% names(ch)) as.numeric(zap(r3higov)) else NA_real_,
        hipriv = if ("r3hipriv" %in% names(ch)) as.numeric(zap(r3hipriv)) else NA_real_,
        hiothp = if ("r3hiothp" %in% names(ch)) as.numeric(zap(r3hiothp)) else NA_real_,
        wealth_raw = if (!is.na(wealth_col)) as.numeric(zap(.data[[wealth_col]])) else NA_real_,
        income_raw = if (!is.na(income_col)) as.numeric(zap(.data[[income_col]])) else NA_real_
      ) %>%
      mutate(
        any_insurance = case_when(
          higov == 1 | hipriv == 1 | hiothp == 1 ~ "Insured",
          !is.na(higov) | !is.na(hipriv) | !is.na(hiothp) ~ "Uninsured or none reported",
          TRUE ~ NA_character_
        )
      )
    ses_by_person[[length(ses_by_person) + 1]] <- ch_ses
    ses_availability[[length(ses_availability) + 1]] <- tibble(
      cohort = "CHARLS", source = "H_CHARLS_D_Data.dta",
      n_source_rows = nrow(ch_ses),
      merge_rate_disposition = mean(unique(disposition$id[disposition$cohort == "CHARLS"]) %in% ch_ses$id),
      merge_rate_primary = mean(unique(as.character(primary$id[primary$cohort == "CHARLS"])) %in% ch_ses$id),
      rural_variable = as.character(rural_col),
      wealth_variable = as.character(wealth_col),
      income_variable = as.character(income_col),
      insurance_variables = "r3higov, r3hipriv, r3hiothp",
      hukou_variable = "r3hukou"
    )
  }
} else {
  ses_availability[[length(ses_availability) + 1]] <- tibble(
    cohort = "CHARLS", source = "H_CHARLS_D_Data.dta",
    n_source_rows = NA_integer_, merge_rate_disposition = NA_real_, merge_rate_primary = NA_real_,
    rural_variable = NA_character_, wealth_variable = NA_character_, income_variable = NA_character_,
    insurance_variables = NA_character_, hukou_variable = NA_character_
  )
}

if (file.exists(elsa_harmonized) && has_haven) {
  el_names <- dta_names(elsa_harmonized)
  el_cols <- intersect(c("idauniqc", "idauniq", "r6hipriv", "h6atotb", "h6itot"), el_names)
  label_rows[[length(label_rows) + 1]] <- dta_labels(elsa_harmonized, el_cols)
  el <- safe_read_dta(elsa_harmonized, el_cols)
  if (!is.null(el)) {
    id_col <- if ("idauniqc" %in% names(el)) "idauniqc" else "idauniq"
    el_ses <- el %>%
      transmute(
        cohort = "ELSA",
        id = as.character(zap(.data[[id_col]])),
        hukou = NA_character_,
        residence = NA_character_,
        higov = NA_real_,
        hipriv = if ("r6hipriv" %in% names(el)) as.numeric(zap(r6hipriv)) else NA_real_,
        hiothp = NA_real_,
        wealth_raw = if ("h6atotb" %in% names(el)) as.numeric(zap(h6atotb)) else NA_real_,
        income_raw = if ("h6itot" %in% names(el)) as.numeric(zap(h6itot)) else NA_real_,
        any_insurance = case_when(
          hipriv == 1 ~ "Private insurance",
          hipriv == 0 ~ "No private insurance (NHS usual)",
          TRUE ~ NA_character_
        )
      )
    ses_by_person[[length(ses_by_person) + 1]] <- el_ses
    ses_availability[[length(ses_availability) + 1]] <- tibble(
      cohort = "ELSA", source = "h_elsa_g3.dta",
      n_source_rows = nrow(el_ses),
      merge_rate_disposition = mean(unique(disposition$id[disposition$cohort == "ELSA"]) %in% el_ses$id),
      merge_rate_primary = mean(unique(as.character(primary$id[primary$cohort == "ELSA"])) %in% el_ses$id),
      rural_variable = "not identified in Harmonized ELSA G3 name scan",
      wealth_variable = "h6atotb",
      income_variable = "h6itot",
      insurance_variables = "r6hipriv (private; NHS is near-universal)",
      hukou_variable = NA_character_
    )
  }
}

# HRS: extract h_hrs_d.parquet from the local Harmonized.zip into v36/scratch only
scratch <- file.path(v36_root, "scratch")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
hrs_src <- NA_character_
if (file.exists(harmonized_zip)) {
  list_py <- file.path(scratch, "list_hrs.py")
  writeLines(c(
    "import zipfile, sys",
    "z=zipfile.ZipFile(sys.argv[1])",
    "hits=[n for n in z.namelist() if n.lower().endswith('h_hrs_d.parquet') or n.lower().endswith('h_hrs_d.dta')]",
    "print('\\n'.join(hits))"
  ), list_py)
  listed <- tryCatch(system2("python3", c(list_py, harmonized_zip), stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  log_message("HRS archive members: ", paste(listed, collapse = " | "))
  member <- listed[grepl("h_hrs_d\\.parquet$", listed, ignore.case = TRUE)]
  if (!length(member)) member <- listed[grepl("h_hrs_d\\.dta$", listed, ignore.case = TRUE)]
  if (length(member)) {
    member <- member[[1]]
    ext <- if (grepl("\\.dta$", member, ignore.case = TRUE)) "dta" else "parquet"
    hrs_src <- file.path(scratch, paste0("h_hrs_d.", ext))
    ext_py <- file.path(scratch, "extract_hrs.py")
    writeLines(c(
      "import zipfile, sys, shutil, os",
      "z=zipfile.ZipFile(sys.argv[1])",
      "with z.open(sys.argv[2]) as fsrc, open(sys.argv[3],'wb') as fdst:",
      "    shutil.copyfileobj(fsrc, fdst)",
      "print(os.path.getsize(sys.argv[3]))"
    ), ext_py)
    out <- system2("python3", c(ext_py, harmonized_zip, member, hrs_src), stdout = TRUE, stderr = TRUE)
    log_message("extracted HRS source: ", paste(out, collapse = " "))
    if (!file.exists(hrs_src)) hrs_src <- NA_character_
  }
}

if (!is.na(hrs_src) && grepl("\\.parquet$", hrs_src) && file.exists(hrs_src)) {
  namefile <- file.path(scratch, "h_hrs_d_names.txt")
  slim_csv <- file.path(scratch, "hrs_ses_slim.csv")
  writeLines(c(
    "import pandas as pd, re, sys",
    "path, namefile, dest = sys.argv[1], sys.argv[2], sys.argv[3]",
    "import pyarrow.parquet as pq",
    "names=pq.read_schema(path).names",
    "open(namefile,'w').write('\\n'.join(names))",
    "idc=[n for n in names if n.lower()=='hhidpn']",
    "pat=re.compile(r'(rural|hukou|higov|hipriv|hiothp|covr$|cove$|atotb|itot$|iearn)', re.I)",
    "wave=re.compile(r'^(hhidpn|r10|h10|r8|h8)', re.I)",
    "cols=list(dict.fromkeys(idc+[n for n in names if wave.match(n) and pat.search(n)]))",
    "print('selected', ','.join(cols))",
    "if not idc or len(cols)<2:",
    "    print('insufficient columns'); raise SystemExit(0)",
    "df=pd.read_parquet(path, columns=cols)",
    "df.to_csv(dest, index=False)",
    "print('rows', len(df), 'cols', df.shape[1])"
  ), file.path(scratch, "extract_hrs_ses.py"))
  out <- system2("python3", c(file.path(scratch, "extract_hrs_ses.py"), hrs_src, namefile, slim_csv), stdout = TRUE, stderr = TRUE)
  log_message(paste(out, collapse = " | "))
  if (file.exists(namefile)) {
    hn <- readLines(namefile, warn = FALSE)
    write_aggregate_csv(
      tibble(variable = hn[grepl("rural|hukou|higov|hipriv|hiothp|covr|cove|atotb|itot|iearn|hhidpn", hn, ignore.case = TRUE)]),
      file.path(results_dir, "V36_05_hrs_harmonized_ses_variable_names.csv")
    )
  }
  if (file.exists(slim_csv) && isTRUE(file.info(slim_csv)$size > 0)) {
    hrs_ses_raw <- read_csv(slim_csv, show_col_types = FALSE)
    nm <- names(hrs_ses_raw)
    idc <- nm[tolower(nm) == "hhidpn"][1]
    rural_col <- nm[grepl("^r10.*rural|^h10rural$", nm, ignore.case = TRUE)][1]
    wealth_col <- nm[grepl("^h10atotb$", nm, ignore.case = TRUE)][1]
    income_col <- nm[grepl("^h10itot$", nm, ignore.case = TRUE)][1]
    higov_col <- nm[grepl("^r10higov$", nm, ignore.case = TRUE)][1]
    hipriv_col <- nm[grepl("^r10hipriv$", nm, ignore.case = TRUE)][1]
    hiothp_col <- nm[grepl("^r10hiothp$", nm, ignore.case = TRUE)][1]
    cov_col <- nm[grepl("^r10covr$|^r10cove$", nm, ignore.case = TRUE)][1]
    hrs_ses <- tibble(
      cohort = "HRS",
      id = as.character(hrs_ses_raw[[idc]]),
      hukou = NA_character_,
      residence = if (!is.na(rural_col)) as.character(hrs_ses_raw[[rural_col]]) else NA_character_,
      higov = if (!is.na(higov_col)) as.numeric(hrs_ses_raw[[higov_col]]) else NA_real_,
      hipriv = if (!is.na(hipriv_col)) as.numeric(hrs_ses_raw[[hipriv_col]]) else NA_real_,
      hiothp = if (!is.na(hiothp_col)) as.numeric(hrs_ses_raw[[hiothp_col]]) else NA_real_,
      wealth_raw = if (!is.na(wealth_col)) as.numeric(hrs_ses_raw[[wealth_col]]) else NA_real_,
      income_raw = if (!is.na(income_col)) as.numeric(hrs_ses_raw[[income_col]]) else NA_real_,
      any_insurance = NA_character_
    )
    if (!is.na(cov_col)) {
      hrs_ses$any_insurance <- dplyr::case_when(
        as.numeric(hrs_ses_raw[[cov_col]]) == 1 ~ "Insured",
        as.numeric(hrs_ses_raw[[cov_col]]) == 0 ~ "Uninsured",
        TRUE ~ NA_character_
      )
    } else {
      hrs_ses$any_insurance <- dplyr::case_when(
        hrs_ses$higov == 1 | hrs_ses$hipriv == 1 | hrs_ses$hiothp == 1 ~ "Insured",
        !is.na(hrs_ses$higov) | !is.na(hrs_ses$hipriv) | !is.na(hrs_ses$hiothp) ~ "Uninsured or none reported",
        TRUE ~ NA_character_
      )
    }
    ses_by_person[[length(ses_by_person) + 1]] <- hrs_ses
    ses_availability[[length(ses_availability) + 1]] <- tibble(
      cohort = "HRS", source = basename(hrs_src),
      n_source_rows = nrow(hrs_ses),
      merge_rate_disposition = mean(unique(disposition$id[disposition$cohort == "HRS"]) %in% hrs_ses$id),
      merge_rate_primary = mean(unique(as.character(primary$id[primary$cohort == "HRS"])) %in% hrs_ses$id),
      rural_variable = as.character(rural_col),
      wealth_variable = as.character(wealth_col),
      income_variable = as.character(income_col),
      insurance_variables = paste(na.omit(c(higov_col, hipriv_col, hiothp_col, cov_col)), collapse = ", "),
      hukou_variable = NA_character_
    )
  } else {
    ses_availability[[length(ses_availability) + 1]] <- tibble(
      cohort = "HRS", source = if (!is.na(hrs_src)) basename(hrs_src) else "not found",
      n_source_rows = NA_integer_, merge_rate_disposition = NA_real_, merge_rate_primary = NA_real_,
      rural_variable = NA_character_, wealth_variable = NA_character_, income_variable = NA_character_,
      insurance_variables = NA_character_, hukou_variable = NA_character_
    )
  }
} else {
  ses_availability[[length(ses_availability) + 1]] <- tibble(
    cohort = "HRS", source = "h_hrs_d not extracted",
    n_source_rows = NA_integer_, merge_rate_disposition = NA_real_, merge_rate_primary = NA_real_,
    rural_variable = NA_character_, wealth_variable = NA_character_, income_variable = NA_character_,
    insurance_variables = NA_character_, hukou_variable = NA_character_
  )
}

ses_avail_tbl <- bind_rows(ses_availability)
write_aggregate_csv(ses_avail_tbl, file.path(results_dir, "V36_05_ses_source_availability.csv"))
if (length(label_rows)) write_aggregate_csv(bind_rows(label_rows), file.path(results_dir, "V36_05_ses_variable_labels.csv"))

make_q <- function(x) {
  qs <- tryCatch(quantile(x, probs = c(0, .2, .4, .6, .8, 1), na.rm = TRUE, type = 7), error = function(e) NULL)
  if (is.null(qs) || any(!is.finite(qs)) || length(unique(qs)) < 3) return(rep(NA_character_, length(x)))
  br <- qs
  for (i in 2:length(br)) if (br[i] <= br[i - 1]) br[i] <- br[i - 1] + 1e-8
  as.character(cut(x, breaks = br, include.lowest = TRUE, labels = paste0("Q", 1:5)))
}

if (length(ses_by_person)) {
  ses_all <- bind_rows(ses_by_person)
  prim_keys <- primary %>% transmute(cohort = as.character(cohort), id = as.character(id))
  ses_primary <- ses_all %>% semi_join(prim_keys, by = c("cohort", "id"))
  q_map <- ses_primary %>%
    group_by(cohort) %>%
    mutate(wealth_quintile = make_q(wealth_raw), income_quintile = make_q(income_raw)) %>%
    ungroup() %>%
    select(cohort, id, wealth_quintile, income_quintile)
  ses_model <- ses_primary %>%
    left_join(q_map, by = c("cohort", "id")) %>%
    mutate(
      residence_f = fct_na_value_to_level(factor(residence), "Missing"),
      hukou_f = fct_na_value_to_level(factor(hukou), "Missing"),
      insurance_f = fct_na_value_to_level(factor(any_insurance), "Missing"),
      wealth_f = fct_na_value_to_level(factor(wealth_quintile), "Missing"),
      income_f = fct_na_value_to_level(factor(income_quintile), "Missing")
    )
  ses_miss <- ses_model %>%
    group_by(cohort) %>%
    summarise(
      n = n(),
      residence_missing_percent = 100 * mean(is.na(residence) | residence == ""),
      hukou_missing_percent = 100 * mean(is.na(hukou) | hukou == ""),
      insurance_missing_percent = 100 * mean(is.na(any_insurance) | any_insurance == ""),
      wealth_missing_percent = 100 * mean(!is.finite(wealth_raw)),
      income_missing_percent = 100 * mean(!is.finite(income_raw)),
      .groups = "drop"
    )
  write_aggregate_csv(ses_miss, file.path(results_dir, "V36_05_ses_missingness_in_primary.csv"))

  ses_disp <- ses_all %>% inner_join(disp_flags %>% select(cohort, id, definitive), by = c("cohort", "id"))
  ses_bal <- list()
  for (cc in unique(ses_disp$cohort)) {
    d <- ses_disp %>% filter(cohort == cc)
    inc <- d %>% filter(definitive == 1)
    exc <- d %>% filter(definitive != 1)
    add_cat <- function(varname, inc_x, exc_x) {
      lvls <- unique(na.omit(c(as.character(inc_x), as.character(exc_x))))
      bind_rows(lapply(lvls, function(lvl) {
        tibble(
          cohort = cc, variable = paste0(varname, "_", lvl),
          included_n = nrow(inc), excluded_n = nrow(exc),
          included_n_observed = sum(!is.na(inc_x)), excluded_n_observed = sum(!is.na(exc_x)),
          included_percent = 100 * mean(as.character(inc_x) == lvl, na.rm = TRUE),
          excluded_percent = 100 * mean(as.character(exc_x) == lvl, na.rm = TRUE),
          included_n_display = fmt_cell(sum(as.character(inc_x) == lvl, na.rm = TRUE)),
          excluded_n_display = fmt_cell(sum(as.character(exc_x) == lvl, na.rm = TRUE))
        )
      }))
    }
    ses_bal[[length(ses_bal) + 1]] <- bind_rows(
      add_cat("residence", inc$residence, exc$residence),
      add_cat("hukou", inc$hukou, exc$hukou),
      add_cat("insurance", inc$any_insurance, exc$any_insurance)
    )
  }
  write_aggregate_csv(bind_rows(ses_bal), file.path(results_dir, "V36_04_excluded_vs_included_ses.csv"))

  log_message("Refitting Model B with added SES covariates")
  ses_coef <- list()
  ses_glob <- list()
  for (cc in cohorts) {
    ses_cc <- ses_model %>% filter(cohort == cc)
    if (nrow(ses_cc) < 500) {
      log_message("  skip SES models for ", cc, " (merged n=", nrow(ses_cc), ")")
      next
    }
    added <- character(0)
    if (cc == "CHARLS") {
      if (nlevels(droplevels(ses_cc$residence_f)) >= 2) added <- c(added, "residence_f")
      if (nlevels(droplevels(ses_cc$hukou_f)) >= 2) added <- c(added, "hukou_f")
    } else if (cc == "HRS") {
      if (nlevels(droplevels(ses_cc$residence_f)) >= 2) added <- c(added, "residence_f")
    }
    if (nlevels(droplevels(ses_cc$insurance_f)) >= 2) added <- c(added, "insurance_f")
    if (nlevels(droplevels(ses_cc$wealth_f)) >= 2) added <- c(added, "wealth_f")
    if (nlevels(droplevels(ses_cc$income_f)) >= 2) added <- c(added, "income_f")
    added <- unique(added)
    if (!length(added)) { log_message("  no usable added SES terms for ", cc); next }
    rhs_ses <- paste(c(covariate_rhs, added), collapse = " + ")
    form_a_ses <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", rhs_ses))
    form_b_ses <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", rhs_ses))
    log_message("  SES Model B for ", cc, " added: ", paste(added, collapse = ", "))
    fits_a0 <- fits_b0 <- fits_as <- fits_bs <- list()
    for (i in seq_along(completed[[cc]])) {
      z <- completed[[cc]][[i]] %>%
        mutate(id = as.character(id)) %>%
        left_join(ses_cc %>% select(id, all_of(added)), by = "id")
      for (v in added) {
        if (!is.factor(z[[v]])) z[[v]] <- factor(z[[v]])
        z[[v]] <- fct_na_value_to_level(z[[v]], "Missing")
      }
      fits_a0[[i]] <- fit_cox(formula_a, z)
      fits_b0[[i]] <- fit_cox(formula_b, z)
      fits_as[[i]] <- fit_cox(form_a_ses, z)
      fits_bs[[i]] <- fit_cox(form_b_ses, z)
    }
    ses_coef[[cc]] <- bind_rows(
      pool_coefficients(fits_b0, cc, "Model B: original covariates"),
      pool_coefficients(fits_bs, cc, paste0("Model B plus SES: ", paste(added, collapse = " + ")))
    )
    ses_glob[[cc]] <- bind_rows(
      d1_result(fits_b0, fits_a0, "Historical state, original covariates") %>% mutate(adjustment = "original"),
      d1_result(fits_bs, fits_as, "Historical state, original plus SES") %>% mutate(adjustment = "plus SES")
    ) %>% mutate(cohort = cc, added_terms = paste(added, collapse = " + "), .before = 1)

    ses_cc_complete <- ses_cc
    for (v in added) ses_cc_complete <- ses_cc_complete %>% filter(as.character(.data[[v]]) != "Missing")
    form_a_cc <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + ", paste(c(all_covariates, added), collapse = " + ")))
    form_b_cc <- as.formula(paste0("Surv(followup_years, incident_cvd) ~ joint_t0 + joint_tminus4 + ", paste(c(all_covariates, added), collapse = " + ")))
    fits_a_ccase <- lapply(completed[[cc]], function(z) {
      z2 <- z %>% mutate(id = as.character(id)) %>% inner_join(ses_cc_complete %>% select(id, all_of(added)), by = "id")
      fit_cox(form_a_cc, z2)
    })
    fits_b_ccase <- lapply(completed[[cc]], function(z) {
      z2 <- z %>% mutate(id = as.character(id)) %>% inner_join(ses_cc_complete %>% select(id, all_of(added)), by = "id")
      fit_cox(form_b_cc, z2)
    })
    n_ccase <- nrow(ses_cc_complete)
    ev_ccase <- completed[[cc]][[1]] %>%
      mutate(id = as.character(id)) %>% inner_join(ses_cc_complete %>% select(id), by = "id") %>%
      pull(incident_cvd) %>% sum()
    ses_coef[[paste0(cc, "_cc")]] <- pool_coefficients(
      fits_b_ccase, cc, paste0("Model B plus SES, complete case (n=", n_ccase, ", events=", ev_ccase, ")")
    )
    ses_glob[[paste0(cc, "_cc")]] <- d1_result(fits_b_ccase, fits_a_ccase, "Historical state, SES complete case") %>%
      mutate(cohort = cc, adjustment = "plus SES complete case", added_terms = paste(added, collapse = " + "), n = n_ccase, events = ev_ccase, .before = 1)
  }
  if (length(ses_coef)) {
    ses_coef_all <- bind_rows(ses_coef)
    write_aggregate_csv(ses_coef_all, file.path(results_dir, "V36_05_ses_adjusted_coefficients.csv"))
    write_aggregate_csv(
      ses_coef_all %>% filter(grepl("^joint_t0Dual high$|^joint_tminus4", term), grepl("Model B", model)),
      file.path(results_dir, "V36_05_ses_adjusted_key_HRs.csv")
    )
  }
  if (length(ses_glob)) write_aggregate_csv(bind_rows(ses_glob), file.path(results_dir, "V36_05_ses_adjusted_global_tests.csv"))
} else {
  log_message("No SES person-level data merged; skipping SES-adjusted models")
}

# ===========================================================================
# C. Biomarker-defined diabetes and dyslipidaemia
# ===========================================================================
log_message("Biomarker sensitivity: assembling blood measures")
bio_avail <- list()
bio_labels <- list()
charls_bio_person <- elsa_bio_person <- hrs_bio_person <- NULL

ch11 <- safe_read_dta(charls_blood_2011)
ch15 <- safe_read_dta(charls_blood_2015)
if (!is.null(ch11) && !is.null(ch15) && "ID" %in% names(ch11) && "ID" %in% names(ch15)) {
  bio_labels[[length(bio_labels) + 1]] <- dta_labels(charls_blood_2011, names(ch11))
  bio_labels[[length(bio_labels) + 1]] <- dta_labels(charls_blood_2015, names(ch15))
  a <- ch11 %>% transmute(
    id = as.character(zap(ID)),
    glu_tm4 = as.numeric(zap(newglu)), hba1c_tm4 = as.numeric(zap(newhba1c)),
    fasting_tm4 = as.numeric(zap(qc1_va003)),
    tc_tm4 = as.numeric(zap(newcho)), ldl_tm4 = as.numeric(zap(newldl)),
    hdl_tm4 = as.numeric(zap(newhdl)), tg_tm4 = as.numeric(zap(newtg))
  )
  b <- ch15 %>% transmute(
    id = as.character(zap(ID)),
    glu_t0 = as.numeric(zap(bl_glu)), hba1c_t0 = as.numeric(zap(bl_hbalc)),
    fasting_t0 = as.numeric(zap(bl_fasting)),
    tc_t0 = as.numeric(zap(bl_cho)), ldl_t0 = as.numeric(zap(bl_ldl)),
    hdl_t0 = as.numeric(zap(bl_hdl)), tg_t0 = as.numeric(zap(bl_tg))
  )
  charls_bio_person <- full_join(a, b, by = "id") %>% mutate(cohort = "CHARLS", .before = 1)
  prim_ids <- as.character(primary$id[primary$cohort == "CHARLS"])
  bio_avail[[length(bio_avail) + 1]] <- tibble(
    cohort = "CHARLS",
    source = "CHARLS 2011 Blood_20140429.dta and 2015 Blood.dta",
    n_source_tminus4 = nrow(a), n_source_t0 = nrow(b), n_primary = length(prim_ids),
    merge_rate_primary_tminus4 = mean(prim_ids %in% a$id),
    merge_rate_primary_t0 = mean(prim_ids %in% b$id),
    merge_rate_primary_either = mean(prim_ids %in% union(a$id, b$id)),
    merge_rate_primary_both = mean(prim_ids %in% intersect(a$id, b$id)),
    units = "Glucose mg/dL; HbA1c %; lipids mg/dL",
    diabetes_rule = "Diagnosis OR fasting glucose >=126 mg/dL OR HbA1c >=6.5%",
    lipids_rule = "Diagnosis/treatment OR total cholesterol >=240 mg/dL OR LDL >=160 mg/dL",
    fasting_note = "Glucose threshold applied only when the fasting flag is 1"
  )
}

scan_nurse <- function(path, wave) {
  nm <- dta_names(path)
  if (!length(nm)) return(NULL)
  hit <- nm[grepl("glu|hba|glyc|chol|hdl|ldl|trig|tg$|glucose|haemoglobin|hemoglobin|cholest", nm, ignore.case = TRUE)]
  write_aggregate_csv(tibble(wave = wave, variable = nm), file.path(results_dir, paste0("V36_07_elsa_nurse_", wave, "_all_variable_names.csv")))
  list(names = nm, hits = hit, labels = dta_labels(path, hit), id_candidates = nm[grepl("idauniq|id$", nm, ignore.case = TRUE)])
}
pick_var <- function(names, patterns) {
  for (p in patterns) {
    hit <- names[grepl(p, names, ignore.case = TRUE)]
    if (length(hit) >= 1) return(hit[[1]])
  }
  NA_character_
}
n4 <- scan_nurse(elsa_nurse_w4, "w4")
n6 <- scan_nurse(elsa_nurse_w6, "w6")
if (!is.null(n4) && nrow(n4$labels)) write_aggregate_csv(n4$labels, file.path(results_dir, "V36_07_elsa_nurse_w4_biomarker_labels.csv"))
if (!is.null(n6) && nrow(n6$labels)) write_aggregate_csv(n6$labels, file.path(results_dir, "V36_07_elsa_nurse_w6_biomarker_labels.csv"))

if (!is.null(n4) && !is.null(n6) && length(n4$hits) && length(n6$hits) && has_haven) {
  map_one <- function(info, path) {
    idc <- if (length(info$id_candidates)) info$id_candidates[[1]] else NA_character_
    list(
      id = idc, path = path,
      glu = pick_var(info$names, c("^cfglu$", "cfglu", "glucose", "^glu")),
      hba = pick_var(info$names, c("^hba1c$", "hba1c", "glycated", "hba")),
      tc  = pick_var(info$names, c("^chol$", "totchol", "tchol", "cholesterol")),
      ldl = pick_var(info$names, c("^ldl$", "ldlch")),
      hdl = pick_var(info$names, c("^hdl$", "hdlch")),
      tg  = pick_var(info$names, c("^trig$", "^tg$", "triglycer"))
    )
  }
  m4 <- map_one(n4, elsa_nurse_w4)
  m6 <- map_one(n6, elsa_nurse_w6)
  write_aggregate_csv(
    bind_rows(tibble(wave = "w4 (T-4, 2008)", as_tibble(m4)), tibble(wave = "w6 (T0, 2012)", as_tibble(m6))),
    file.path(results_dir, "V36_07_elsa_nurse_variable_mapping_used.csv")
  )
  if (!is.na(m4$id) && !is.na(m6$id)) {
    d4 <- safe_read_dta(elsa_nurse_w4, unique(na.omit(c(m4$id, m4$glu, m4$hba, m4$tc, m4$ldl, m4$hdl, m4$tg))))
    d6 <- safe_read_dta(elsa_nurse_w6, unique(na.omit(c(m6$id, m6$glu, m6$hba, m6$tc, m6$ldl, m6$hdl, m6$tg))))
    getn <- function(d, v) if (!is.na(v) && v %in% names(d)) as.numeric(zap(d[[v]])) else rep(NA_real_, nrow(d))
    if (!is.null(d4) && !is.null(d6)) {
      a <- tibble(id = as.character(zap(d4[[m4$id]])), glu_tm4 = getn(d4, m4$glu), hba1c_tm4 = getn(d4, m4$hba),
                  fasting_tm4 = NA_real_, tc_tm4 = getn(d4, m4$tc), ldl_tm4 = getn(d4, m4$ldl),
                  hdl_tm4 = getn(d4, m4$hdl), tg_tm4 = getn(d4, m4$tg))
      b <- tibble(id = as.character(zap(d6[[m6$id]])), glu_t0 = getn(d6, m6$glu), hba1c_t0 = getn(d6, m6$hba),
                  fasting_t0 = NA_real_, tc_t0 = getn(d6, m6$tc), ldl_t0 = getn(d6, m6$ldl),
                  hdl_t0 = getn(d6, m6$hdl), tg_t0 = getn(d6, m6$tg))
      elsa_bio_person <- full_join(a, b, by = "id") %>% mutate(cohort = "ELSA", .before = 1)
      prim_ids <- as.character(primary$id[primary$cohort == "ELSA"])
      bio_avail[[length(bio_avail) + 1]] <- tibble(
        cohort = "ELSA", source = "ELSA nurse_4.dta and nurse_6.dta",
        n_source_tminus4 = nrow(a), n_source_t0 = nrow(b), n_primary = length(prim_ids),
        merge_rate_primary_tminus4 = mean(prim_ids %in% a$id),
        merge_rate_primary_t0 = mean(prim_ids %in% b$id),
        merge_rate_primary_either = mean(prim_ids %in% union(a$id, b$id)),
        merge_rate_primary_both = mean(prim_ids %in% intersect(a$id, b$id)),
        units = "Confirm against V36_07_elsa_nurse_*_labels.csv",
        diabetes_rule = "Diagnosis OR HbA1c >=6.5% (glucose not used unless fasting units are confirmed)",
        lipids_rule = "Diagnosis/treatment OR TC >=240 mg/dL if labels are mg/dL",
        fasting_note = "ELSA fasting flag may be absent"
      )
    }
  }
}

h06 <- safe_read_dta(hrs_biomk_2006)
h10 <- safe_read_dta(hrs_biomk_2010)
if (!is.null(h06) && !is.null(h10)) {
  bio_labels[[length(bio_labels) + 1]] <- dta_labels(hrs_biomk_2006, names(h06))
  bio_labels[[length(bio_labels) + 1]] <- dta_labels(hrs_biomk_2010, names(h10))
  make_ids <- function(d) {
    hhid <- as.character(zap(d$HHID)); pn <- as.character(zap(d$PN))
    tibble(id_raw = paste0(hhid, pn),
           id_pad = paste0(sprintf("%06d", as.integer(hhid)), sprintf("%03d", as.integer(pn))),
           id_num = paste0(as.character(as.integer(hhid)), as.character(as.integer(pn))))
  }
  prim_hrs <- unique(as.character(primary$id[primary$cohort == "HRS"]))
  ids06 <- make_ids(h06)
  rates <- c(raw = mean(prim_hrs %in% ids06$id_raw), pad = mean(prim_hrs %in% ids06$id_pad), num = mean(prim_hrs %in% ids06$id_num))
  log_message("HRS biomarker ID merge rates (2006 vs primary): ", paste(names(rates), sprintf("%.3f", rates), collapse = ", "))
  best <- names(rates)[which.max(rates)]
  id_from <- function(d) { x <- make_ids(d); if (best == "pad") x$id_pad else if (best == "num") x$id_num else x$id_raw }
  a <- tibble(id = id_from(h06), glu_tm4 = NA_real_, hba1c_tm4 = as.numeric(zap(h06$KA1C_ADJ)),
              fasting_tm4 = NA_real_, tc_tm4 = as.numeric(zap(h06$KTC_ADJ)), ldl_tm4 = NA_real_,
              hdl_tm4 = as.numeric(zap(h06$KHDl_ADJ)), tg_tm4 = NA_real_)
  b <- tibble(id = id_from(h10), glu_t0 = NA_real_, hba1c_t0 = as.numeric(zap(h10$MA1C_ADJ)),
              fasting_t0 = NA_real_, tc_t0 = as.numeric(zap(h10$MTC_ADJ)), ldl_t0 = NA_real_,
              hdl_t0 = as.numeric(zap(h10$MHDL_ADJ)), tg_t0 = NA_real_)
  hrs_bio_person <- full_join(a, b, by = "id") %>% mutate(cohort = "HRS", .before = 1)
  bio_avail[[length(bio_avail) + 1]] <- tibble(
    cohort = "HRS", source = paste0("BIOMK06BL_R.dta and BIOMK10BL_R.dta; ID scheme=", best),
    n_source_tminus4 = nrow(a), n_source_t0 = nrow(b), n_primary = length(prim_hrs),
    merge_rate_primary_tminus4 = mean(prim_hrs %in% a$id),
    merge_rate_primary_t0 = mean(prim_hrs %in% b$id),
    merge_rate_primary_either = mean(prim_hrs %in% union(a$id, b$id)),
    merge_rate_primary_both = mean(prim_hrs %in% intersect(a$id, b$id)),
    units = "NHANES-equivalent HbA1c %; adjusted total cholesterol and HDL",
    diabetes_rule = "Diagnosis OR HbA1c >=6.5% (no glucose in these DBS files)",
    lipids_rule = "Diagnosis/treatment OR total cholesterol >=240 mg/dL (no LDL or triglycerides)",
    fasting_note = "HRS DBS rotating half-sample; no fasting glucose"
  )
}
if (length(bio_avail)) write_aggregate_csv(bind_rows(bio_avail), file.path(results_dir, "V36_07_biomarker_availability.csv"))
if (length(bio_labels)) write_aggregate_csv(bind_rows(bio_labels), file.path(results_dir, "V36_07_biomarker_variable_labels.csv"))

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

fit_biomarker_models <- function(cc, bio_person, use_glucose = TRUE, tc_cut = 240, ldl_cut = 160) {
  if (is.null(bio_person)) return(NULL)
  log_message("  biomarker models for ", cc)
  current_fits <- history_fits <- list()
  n1 <- ev1 <- NA_integer_
  recode_dm <- function(dx, glu, hba, fast) {
    as.integer(case_when(
      dx == 1 | (!is.na(hba) & hba >= 6.5) | (use_glucose & !is.na(fast) & fast == 1 & !is.na(glu) & glu >= 126) ~ 1L,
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
  for (i in seq_along(completed[[cc]])) {
    z <- completed[[cc]][[i]] %>% mutate(id = as.character(id)) %>% left_join(bio_person, by = "id")
    dm0 <- recode_dm(z$diabetes_t0, z$glu_t0, z$hba1c_t0, z$fasting_t0)
    dm4 <- recode_dm(z$diabetes_tminus4, z$glu_tm4, z$hba1c_tm4, z$fasting_tm4)
    lip0 <- recode_lip(z$dyslipidemia_t0, z$tc_t0, z$ldl_t0)
    lip4 <- recode_lip(z$dyslipidemia_tminus4, z$tc_tm4, z$ldl_tm4)
    cm_t0_pos <- rowSums(cbind(z$high_bp_domain_t0, z$adiposity_t0, dm0, lip0), na.rm = TRUE)
    cm_t0_obs <- rowSums(!is.na(cbind(z$high_bp_domain_t0, z$adiposity_t0, dm0, lip0)))
    cm_tm4_pos <- rowSums(cbind(z$high_bp_domain_tminus4, z$adiposity_tminus4, dm4, lip4), na.rm = TRUE)
    cm_tm4_obs <- rowSums(!is.na(cbind(z$high_bp_domain_tminus4, z$adiposity_tminus4, dm4, lip4)))
    z$joint_t0 <- make_joint(definite_burden(cm_t0_pos, cm_t0_obs), as.integer(z$vulnerability_definite_t0))
    z$joint_tminus4 <- make_joint(definite_burden(cm_tm4_pos, cm_tm4_obs), as.integer(z$vulnerability_definite_tminus4))
    z <- z %>% filter(!is.na(joint_t0), !is.na(joint_tminus4))
    if (i == 1) { n1 <- nrow(z); ev1 <- sum(z$incident_cvd) }
    if (nrow(z) < 300 || sum(z$incident_cvd) < 20) {
      log_message("    too few classifiable rows after biomarker recode in ", cc)
      return(NULL)
    }
    current_fits[[i]] <- fit_cox(formula_a, z)
    history_fits[[i]] <- fit_cox(formula_b, z)
  }
  list(
    coef = bind_rows(
      pool_coefficients(current_fits, cc, "Model A, biomarker-defined CM domains"),
      pool_coefficients(history_fits, cc, "Model B, biomarker-defined CM domains")
    ) %>% mutate(n = n1, events = ev1, .before = 1),
    glob = d1_result(history_fits, current_fits, "Historical state after biomarker recode") %>%
      mutate(cohort = cc, n = n1, events = ev1, .before = 1)
  )
}

bio_coef <- list(); bio_glob <- list()
if (!is.null(charls_bio_person)) {
  out <- tryCatch(fit_biomarker_models("CHARLS", charls_bio_person, use_glucose = TRUE), error = function(e) { log_message("CHARLS biomarker model error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}
if (!is.null(elsa_bio_person)) {
  out <- tryCatch(fit_biomarker_models("ELSA", elsa_bio_person, use_glucose = FALSE), error = function(e) { log_message("ELSA biomarker model error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}
if (!is.null(hrs_bio_person)) {
  out <- tryCatch(fit_biomarker_models("HRS", hrs_bio_person, use_glucose = FALSE), error = function(e) { log_message("HRS biomarker model error: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { bio_coef[[length(bio_coef)+1]] <- out$coef; bio_glob[[length(bio_glob)+1]] <- out$glob }
}
if (length(bio_coef)) {
  bc <- bind_rows(bio_coef)
  write_aggregate_csv(bc, file.path(results_dir, "V36_07_biomarker_model_coefficients.csv"))
  write_aggregate_csv(bc %>% filter(grepl("^joint_t0|^joint_tminus4", term), grepl("Model B", model)),
                      file.path(results_dir, "V36_07_biomarker_model_key_HRs.csv"))
}
if (length(bio_glob)) write_aggregate_csv(bind_rows(bio_glob), file.path(results_dir, "V36_07_biomarker_model_global_tests.csv"))

# ===========================================================================
# D. Heart-item wording, stroke/heart HRs, ASCVD-split status
# ===========================================================================
log_message("ASCVD / heart-disease item wording")
heart_label_rows <- list()
if (file.exists(elsa_harmonized) && has_haven) {
  eln <- dta_names(elsa_harmonized)
  el_heart <- eln[grepl("hearte$|heartf$|hrtatte$|hrtatt$|hrtattf$|diagchf$|angina|chheart|hearts$", eln, ignore.case = TRUE)]
  el_heart <- el_heart[grepl("^r[4-9]|^ra", el_heart, ignore.case = TRUE)]
  heart_label_rows[[length(heart_label_rows)+1]] <- dta_labels(elsa_harmonized, el_heart) %>% mutate(cohort = "ELSA")
  write_aggregate_csv(tibble(variable = el_heart), file.path(results_dir, "V36_08_elsa_heart_component_variable_names.csv"))
}
if (file.exists(charls_harmonized) && has_haven) {
  chn <- dta_names(charls_harmonized)
  ch_heart <- chn[grepl("hearte$|heartf$|hrtatte$|hrtatt$|angina|diagchf|chf|hearts$", chn, ignore.case = TRUE)]
  heart_label_rows[[length(heart_label_rows)+1]] <- dta_labels(charls_harmonized, ch_heart) %>% mutate(cohort = "CHARLS")
  write_aggregate_csv(tibble(variable = ch_heart), file.path(results_dir, "V36_08_charls_heart_component_variable_names.csv"))
}
hrs_namefile <- file.path(v36_root, "scratch/h_hrs_d_names.txt")
if (file.exists(hrs_namefile)) {
  hn <- readLines(hrs_namefile, warn = FALSE)
  h_heart <- hn[grepl("hearte$|heartf$|hrtatte$|hrtatt$|angina|diagchf|chf|hearts$", hn, ignore.case = TRUE)]
  write_aggregate_csv(tibble(variable = h_heart), file.path(results_dir, "V36_08_hrs_heart_component_variable_names.csv"))
}
if (length(heart_label_rows)) write_aggregate_csv(bind_rows(heart_label_rows), file.path(results_dir, "V36_08_heart_item_labels.csv"))

log_message("Refitting secondary heart and stroke outcomes for full HRs")
outc_rows <- list()
for (cc in cohorts) {
  for (spec in list(
    list(name = "Incident heart disease", y = "incident_heart", t = "followup_heart_years"),
    list(name = "Incident stroke", y = "incident_stroke", t = "followup_stroke_years")
  )) {
    fa <- as.formula(paste0("Surv(", spec$t, ", ", spec$y, ") ~ joint_t0 + ", covariate_rhs))
    fb <- as.formula(paste0("Surv(", spec$t, ", ", spec$y, ") ~ joint_t0 + joint_tminus4 + ", covariate_rhs))
    fits_a <- lapply(completed[[cc]], function(z) fit_cox(fa, z))
    fits_b <- lapply(completed[[cc]], function(z) fit_cox(fb, z))
    n1 <- nrow(completed[[cc]][[1]])
    ev1 <- sum(completed[[cc]][[1]][[spec$y]])
    outc_rows[[length(outc_rows)+1]] <- bind_rows(
      pool_coefficients(fits_a, cc, "Model A"),
      pool_coefficients(fits_b, cc, "Model B")
    ) %>% mutate(analysis = spec$name, n = n1, events = ev1, .before = 1) %>%
      bind_cols(d1_result(fits_b, fits_a, "Historical T-4 state conditional on current T0 state") %>%
                  select(history_statistic = statistic, history_df1 = df1, history_df2 = df2, history_p_value = p_value))
  }
}
outc_all <- bind_rows(outc_rows)
write_aggregate_csv(outc_all, file.path(results_dir, "V36_08_heart_and_stroke_all_coefficients.csv"))
write_aggregate_csv(outc_all %>% filter(model == "Model B", grepl("^joint_t0|^joint_tminus4", term)),
                    file.path(results_dir, "V36_08_heart_and_stroke_key_HRs.csv"))

narrow_note <- tibble(
  cohort = c("CHARLS", "ELSA", "HRS"),
  attempt = "Narrower atherosclerotic sub-outcome (MI/angina versus other heart problems)",
  status = NA_character_
)
if (file.exists(file.path(results_dir, "V36_08_charls_heart_component_variable_names.csv"))) {
  v <- read_csv(file.path(results_dir, "V36_08_charls_heart_component_variable_names.csv"), show_col_types = FALSE)$variable
  narrow_note$status[narrow_note$cohort == "CHARLS"] <- if (any(grepl("hrtatt|angina|diagchf", v, ignore.case = TRUE))) {
    "Component names exist in Harmonized CHARLS; a full post-T0 incident reconstruction to 2020 was not fitted because follow-up may extend beyond Harmonized D. Labels are in V36_08_heart_item_labels.csv."
  } else {
    "No MI/angina/CHF component names were found in Harmonized CHARLS D. A clean ASCVD split is not possible from the held harmonised file."
  }
}
if (file.exists(file.path(results_dir, "V36_08_elsa_heart_component_variable_names.csv"))) {
  v <- read_csv(file.path(results_dir, "V36_08_elsa_heart_component_variable_names.csv"), show_col_types = FALSE)$variable
  narrow_note$status[narrow_note$cohort == "ELSA"] <- paste0(
    "Harmonized ELSA G3 contains hearte",
    if (any(grepl("hrtatt", v, ignore.case = TRUE))) " plus heart-attack items" else "",
    if (any(grepl("diagchf|chf", v, ignore.case = TRUE))) " and CHF (diagchf)." else ".",
    " Item labels were written so that wording (including other heart problems) can be quoted.",
    " A full post-T0 incident MI model was not fitted in this run; stroke and composite heart HRs are in V36_08_heart_and_stroke_key_HRs.csv."
  )
}
if (file.exists(file.path(results_dir, "V36_08_hrs_heart_component_variable_names.csv"))) {
  v <- read_csv(file.path(results_dir, "V36_08_hrs_heart_component_variable_names.csv"), show_col_types = FALSE)$variable
  narrow_note$status[narrow_note$cohort == "HRS"] <- if (length(v)) {
    paste0("Harmonized HRS column names include: ", paste(utils::head(v, 30), collapse = ", "),
           if (length(v) > 30) " ..." else "", ". Incident MI reconstruction was not fitted in this run.")
  } else {
    "HRS harmonized heart-component names were not found."
  }
} else {
  narrow_note$status[narrow_note$cohort == "HRS"] <- "HRS harmonized file was not available or heart-component names were not extracted."
}
write_aggregate_csv(narrow_note, file.path(results_dir, "V36_08_ascvd_split_status.csv"))

# ===========================================================================
# E. Exposure-component imputation feasibility
# ===========================================================================
log_message("Checking whether exposure-component imputation is feasible")
imp_status <- tibble(analysis = "impute_exposure_components", status = NA_character_, n_ambiguous_with_components = NA_integer_)
if (file.exists(enriched_path)) {
  enr_names <- names(read_csv(enriched_path, show_col_types = FALSE, n_max = 0))
  n_enr <- length(count.fields(enriched_path, sep = ",", quote = "\"", skip = 1, comment.char = ""))
  has_ambiguous <- all(c("cm_ambiguous_t0", "cm_ambiguous_tminus4", "vulnerability_ambiguous_t0", "vulnerability_ambiguous_tminus4", "joint_t0", "joint_tminus4") %in% enr_names)
  if (has_ambiguous) {
    flags <- read_csv(enriched_path, show_col_types = FALSE,
                      col_select = any_of(c("cohort", "cm_ambiguous_t0", "cm_ambiguous_tminus4",
                                            "vulnerability_ambiguous_t0", "vulnerability_ambiguous_tminus4",
                                            "joint_t0", "joint_tminus4")))
    tab <- flags %>%
      mutate(
        joint_classifiable = !is.na(joint_t0) & !is.na(joint_tminus4),
        any_ambiguous = (cm_ambiguous_t0 == 1 | cm_ambiguous_tminus4 == 1 |
                           vulnerability_ambiguous_t0 == 1 | vulnerability_ambiguous_tminus4 == 1)
      ) %>%
      group_by(cohort) %>%
      summarise(n = n(), classifiable_n = sum(joint_classifiable, na.rm = TRUE),
                any_ambiguous_n = sum(any_ambiguous %in% c(TRUE, 1), na.rm = TRUE), .groups = "drop")
    write_aggregate_csv(tab, file.path(results_dir, "V36_04_enriched_classifiable_vs_ambiguous_counts.csv"))
    n_amb <- sum(tab$any_ambiguous_n)
    imp_status$n_ambiguous_with_components <- n_amb
    imp_status$status <- paste0(
      "The enriched classification file has ", n_enr, " rows and ", n_amb,
      " rows flagged as ambiguous. The 30,443 participants excluded at definitive classification",
      " from the 62,928-person exposure frame are not fully represented with domain indicators",
      " in the V35 analytic files. Multiple imputation of exposure components for that 48% exclusion",
      " was therefore not performed. A dedicated exposure-frame file with domain indicators would be required."
    )
  } else {
    imp_status$status <- "Enriched file lacks ambiguous-state flags; imputation not performed."
  }
} else {
  imp_status$status <- "Enriched classification file not found; imputation not performed."
}
write_aggregate_csv(imp_status, file.path(results_dir, "V36_04_exposure_imputation_status.csv"))

log_message("===== Script 02 finished =====")
