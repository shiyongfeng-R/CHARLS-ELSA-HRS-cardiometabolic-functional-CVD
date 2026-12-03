#!/usr/bin/env Rscript
# V38 script 04: was a T-4 interview present? Distinguishes structural absence of the
# historical assessment (e.g., refreshment entrants, wave non-response) from item missingness.
# Uses harmonised interview-status (iwstat) and HRS entry cohort (hacohort). Aggregate output only.
source("<LOCAL_ROOT>/charls_2/dynamic_burden_results_v38_review_analyses/scripts/00_paths_and_helpers.R")
suppressPackageStartupMessages({ library(haven); library(arrow) })
session_stamp("04_tminus4_interview_status")
hrs_parquet <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v36_supplementary_analyses/scratch/h_hrs_d.parquet"
zap <- function(x) haven::as_factor(x, levels = "both")
enr <- read_csv(enriched_path, show_col_types = FALSE, guess_max = 50000) %>%
  mutate(cohort = as.character(cohort), id = as.character(id), classifiable = !is.na(joint_t0) & !is.na(joint_tminus4))
disp <- read_csv(disposition_path, show_col_types = FALSE, guess_max = 70000) %>% mutate(cohort = as.character(cohort), id = as.character(id))

ch_names <- names(haven::read_dta(charls_harmonized, n_max = 0))
el_names <- names(haven::read_dta(elsa_harmonized, n_max = 0))
hr_names <- arrow::open_dataset(hrs_parquet)$schema$names
idch <- intersect(c("ID", "id"), ch_names)[1]
src <- list(
  CHARLS = list(cols = intersect(c(idch, "r1iwstat", "r3iwstat", "inw1", "inw3"), ch_names)),
  ELSA = list(cols = intersect(c("idauniq", "r4iwstat", "r6iwstat", "inw4", "inw6"), el_names)),
  HRS = list(cols = intersect(c(hr_names[tolower(hr_names) == "hhidpn"][1], "r8iwstat", "r10iwstat", "inw8", "inw10", "hacohort"), hr_names)))
write_aggregate_csv(bind_rows(lapply(names(src), function(cc) tibble(cohort = cc, variable = src[[cc]]$cols))),
                    file.path(results_dir, "V38_04_interview_status_variables.csv"))
ch <- haven::read_dta(charls_harmonized, col_select = all_of(src$CHARLS$cols))
el <- haven::read_dta(elsa_harmonized, col_select = all_of(src$ELSA$cols))
hr <- arrow::read_parquet(hrs_parquet, col_select = all_of(src$HRS$cols))
std <- function(d, cc, idv, tm4, entry = NULL) {
  idval <- if (cc == "HRS") format(as.numeric(d[[idv]]), scientific = FALSE, trim = TRUE) else as.character(haven::zap_labels(d[[idv]]))
  tibble(cohort = cc, id = idval,
         inw_tminus4 = if (paste0("inw", tm4) %in% names(d)) as.numeric(haven::zap_labels(d[[paste0("inw", tm4)]])) else NA_real_,
         iwstat_tminus4 = if (paste0("r", tm4, "iwstat") %in% names(d)) as.character(zap(d[[paste0("r", tm4, "iwstat")]])) else NA_character_,
         entry_cohort = if (!is.null(entry) && entry %in% names(d)) as.character(zap(d[[entry]])) else NA_character_)
}
st <- bind_rows(std(ch, "CHARLS", idch, "1"), std(el, "ELSA", "idauniq", "4"), std(hr, "HRS", src$HRS$cols[1], "8", "hacohort"))
rm(ch, el, hr)
e2 <- enr %>% select(cohort, id, classifiable) %>% left_join(st, by = c("cohort", "id"))
tab1 <- e2 %>% group_by(cohort, classifiable) %>% summarise(n = n(), matched = sum(!is.na(inw_tminus4) | !is.na(iwstat_tminus4)),
  interviewed_at_tminus4 = sum(inw_tminus4 %in% 1), not_interviewed_at_tminus4 = sum(inw_tminus4 %in% 0), .groups = "drop") %>%
  mutate(pct_not_interviewed = 100 * not_interviewed_at_tminus4 / n, frame = "Landmark-eligible CVD-free frame with follow-up (n=37,309)")
d2 <- disp %>% mutate(classified = definitive_two_assessments) %>% select(cohort, id, classified) %>% left_join(st, by = c("cohort", "id"))
tab2 <- d2 %>% group_by(cohort, classifiable = classified) %>% summarise(n = n(), matched = sum(!is.na(inw_tminus4) | !is.na(iwstat_tminus4)),
  interviewed_at_tminus4 = sum(inw_tminus4 %in% 1), not_interviewed_at_tminus4 = sum(inw_tminus4 %in% 0), .groups = "drop") %>%
  mutate(pct_not_interviewed = 100 * not_interviewed_at_tminus4 / n, frame = "Exposure frame (n=62,928)")
write_aggregate_csv(bind_rows(tab2, tab1), file.path(results_dir, "V38_04_tminus4_interview_by_classification.csv"))
iw <- bind_rows(e2 %>% mutate(frame = "Enriched frame"), d2 %>% rename(classifiable = classified) %>% mutate(frame = "Exposure frame")) %>%
  count(frame, cohort, classifiable, iwstat_tminus4) %>% filter(n >= 10 | is.na(iwstat_tminus4))
write_aggregate_csv(iw, file.path(results_dir, "V38_04_tminus4_iwstat_distribution.csv"))
hc <- e2 %>% filter(cohort == "HRS") %>% count(classifiable, entry_cohort)
write_aggregate_csv(hc %>% mutate(n_display = ifelse(n < 10, "<10", as.character(n))) %>% select(-n), file.path(results_dir, "V38_04_hrs_entry_cohort.csv"))
log_message("V38 script 04 finished")
