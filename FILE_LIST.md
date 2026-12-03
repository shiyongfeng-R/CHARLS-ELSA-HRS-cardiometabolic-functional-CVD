# File list (26 R scripts + 1 Python figure script)

Sources: copies already on the box (V35, V36, V38, V39 analysis folders) and three upstream scripts copied from the Mac (code only).

| Release path | Original | Role |
|---|---|---|
| scripts/upstream/v6_01_run_dynamic_cardiometabolic_ageing_burden_cvd_v6_simplified_covariates.R | v6/scripts/01_… | builds pre-exclusion analysis data from cohort files |
| scripts/upstream/v8_01_run_dynamic_burden_ehj_mice_v8.R | v8_ehj_mice/scripts/01_… | MICE input dataset (v8) |
| scripts/upstream/v34_10_prepare_v34_data_and_disposition.R | v34/scripts/10_… | primary dataset and disposition (V34) |
| scripts/20_run_v35_core_and_mice.R | v35/scripts/20_… | core Cox models, MICE, PH diagnostics |
| scripts/21_run_v35_interval_censoring.R | v35/scripts/21_… | interval-censored (cloglog) models |
| scripts/22_run_v35_synced_competing_risk.R | v35/scripts/22_… | competing-risk analyses (Figure S7 data) |
| scripts/23_run_v35_standardized_risk_contrasts.R | v35/scripts/23_… | standardised 5-year risks |
| scripts/24_run_v35_diagnostics_selection_subgroups_mapping.R | v35/scripts/24_… | diagnostics, selection, subgroups, variable mapping |
| scripts/25_build_v35_alternative_exposure_definitions.R | v35/scripts/25_… | alternative exposure definitions |
| scripts/26_run_v35_core_history_sensitivities.R | v35/scripts/26_… | history-term sensitivity analyses |
| scripts/27_build_v35_publication_tables_figures.R | v35/scripts/27_… | tables and figures |
| scripts/v36/00_inspect_names_only.R, 00_paths_and_helpers.R, 01_…, 02_…, 03_… | V36_analyses/scripts | SES/selection/biomarker/ASCVD sensitivity |
| scripts/v38/00_paths_and_helpers.R, 01_incremental_prediction.R, 02_mi_outcomes.R, 03_selection_bias.R, 04_tminus4_interview_status.R | V38_analyses/scripts | incremental prediction (01, superseded by v39/02), MI outcome, selection |
| scripts/v39/00_paths_and_helpers.R, 01_time_window_audit.R, 02_prediction_validation.R, 03_date_based_probabilities_and_hr.R, 04_functional_increment_association.R | V39_analyses/scripts | five-year horizon audit, validation, functional increment |
| scripts/v43/make_main_figures.py | new in V43 | main Figures 1–3 from aggregate CSVs (no participant data) |
| scripts/v42/01_unadjusted_current_state_hr.R | new in V42 | unadjusted hazard ratios for the current T0 four-level state (Table 2 unadjusted rows); aggregate output only |


**Excluded by author decision (2026-12-03):**
- `19_correct_hrs_dyslipidemia_mapping.R` (v35/scripts/19_…). This script hard-codes one HRS participant ID to blank that person’s `joint_tminus4`. It is not included in the release because it contains an individual identifier (consequence: released code gives HRS n = 8,829; paper n = 8,828) and must not be made public. The original remains only in the private analysis folders on the author’s computer (not in this draft).

**Not included (author decision):**
- V35 `28_build_v35_ehj_word_package.py`, `29_audit_v35_package.py`, `30_build_v35_graphical_abstract.R` (journal-package/Word/graphical-abstract helpers; the V35 EHJ wording is obsolete).
- V36_revised stubs 31–36 (not used for V39 results).
- Supplement-figure redraw `redraw_figure_S7_no_subtitle.R` (V41 Mac folder, reads an aggregate CSV; may be added).
- The scripts in the v6/v8/v34 chain beyond the three listed (some upstream steps may be needed to fully reproduce the analysis dataset from raw files; to be confirmed by the authors).
