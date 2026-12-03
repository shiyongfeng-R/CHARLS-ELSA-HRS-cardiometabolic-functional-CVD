# Analysis code — Current and Four-Year Historical Joint Cardiometabolic–Functional States and Incident Self-Reported CVD in CHARLS, ELSA, and HRS

Repository: https://github.com/shiyongfeng-R/CHARLS-ELSA-HRS-cardiometabolic-functional-CVD

This repository contains R code only. It contains **no data** from CHARLS, ELSA, or HRS and no individual-level or intermediate participant-level files. The cohort data are available from the study custodians (CHARLS: charls.pku.edu.cn; ELSA: UK Data Service SN 5050; HRS: hrsdata.isr.umich.edu) under their data-use agreements and cannot be redistributed.

## Layout
- `scripts/upstream/` — construction of the analysis dataset (v6, v8, v34 scripts).
- `scripts/20_…27_*.R` — primary analyses, multiple imputation, interval-censored and competing-risk models, standardised risks, sensitivity analyses, tables and figures (the “V35” analysis set). Script `19_correct_hrs_dyslipidemia_mapping.R` is **not included**: it hard-codes one HRS participant ID and must not be made public (author decision, 2026-12-03).
- `scripts/v36/` — SES, selection and biomarker-defined sensitivity analyses.
- `scripts/v38/` — incremental prediction, myocardial-infarction endpoints, selection analyses.
- `scripts/v42/` — unadjusted current-state hazard ratios (Table 2).
- `scripts/v39/` — interview-date horizon audit, prediction validation, date-based probabilities, functional-vulnerability increment.

## Use
1. Obtain the cohort data from the custodians.
2. Replace `<LOCAL_ROOT>` in each `00_paths_and_helpers.R` and in the first lines of each script with your local data/project folder.
3. Run in numeric order within each folder. Seeds are set in the scripts.

R 4.5.1 with the packages loaded at the top of each script. See `FILE_LIST.md` and `CHECK_RESULTS.md` for the release draft status.
