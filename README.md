# Analysis code — Current and Four-Year Historical Joint Cardiometabolic–Functional States and Incident Self-Reported CVD in CHARLS, ELSA, and HRS

Repository: https://github.com/shiyongfeng-R/CHARLS-ELSA-HRS-cardiometabolic-functional-CVD

This repository contains analysis code only (R scripts and one Python figure script). It contains **no data** from CHARLS, ELSA, or HRS and no individual-level or intermediate participant-level files. The cohort data are available from the study custodians (CHARLS waves 1–5, 2011–2020, including Harmonized CHARLS Version D for 2011–2018 and the public CHARLS Wave 5 [2020] release: charls.charlsdata.com; ELSA: UK Data Service SN 5050; HRS: hrsdata.isr.umich.edu) under their data-use agreements and cannot be redistributed.

## Layout
- `scripts/upstream/` — construction of the analysis dataset (v6, v8, v34 scripts).
- `scripts/20_…27_*.R` — primary analyses, multiple imputation, interval-censored and competing-risk models, standardised risks, sensitivity analyses, tables and figures (the “V35” analysis set). Script `19_correct_hrs_dyslipidemia_mapping.R` is **not included**: it hard-codes one HRS participant ID and must not be made public (author decision, 2026-12-03). Because this one-participant correction is not public, running the released code alone yields an HRS analytic sample of 8,829 rather than the 8,828 reported in the paper (the difference is the single exposure-ambiguous participant described in Figure 1 and Data S1).
- `scripts/v36/` — SES, selection and biomarker-defined sensitivity analyses.
- `scripts/v38/` — incremental prediction, myocardial-infarction endpoints, selection analyses. `v38/01_incremental_prediction.R` is superseded by `v39/02_prediction_validation.R` (interview-date follow-up and expanded internal validation); v38/01 is kept for provenance only.
- `scripts/v42/` — unadjusted current-state hazard ratios (Table 2).
- `scripts/v43/make_main_figures.py` — main Figures 1–3 redrawn from aggregate outputs (Python/matplotlib).
- `scripts/v39/` — interview-date horizon audit, prediction validation, date-based probabilities, functional-vulnerability increment.

## Use
1. Obtain the cohort data from the custodians.
2. Replace `<LOCAL_ROOT>` in each `00_paths_and_helpers.R` and in the first lines of each script with your local data/project folder.
3. Run in numeric order within each folder. Seeds are set in the scripts.

R 4.5.1 with the packages loaded at the top of each script. See `FILE_LIST.md` and `CHECK_RESULTS.md` for the release draft status.
