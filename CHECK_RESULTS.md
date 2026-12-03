# Release checks (box, 2026-12-03)

All checks run with grep on the 26 .R files remaining after script 19 was removed (no data file was read).

| Check | Result |
|---|---|
| Non-script files in the folder | none (only .R, README, FILE_LIST, CHECK_RESULTS, .gitignore) |
| Data files (.dta/.rds/.csv/.tsv/.parquet) | none |
| Absolute local paths (`/path/to/data/…`) | 61 occurrences in 24 files in the original copies → replaced by `<LOCAL_ROOT>/`; 0 left (`grep "/Users/|/Volumes/|~/"` = 0). Remaining: Chinese local sub-folder names in `00_paths_and_helpers.R` (v36/v38/v39) such as `CHARLS数据库详解、变量表与R代码`, `中心数据仓/CoredataCenter` — folder names only; authors may wish to generalise. |
| Hard-coded participant ID | **1 found in the pre-release copy of `19_correct_hrs_dyslipidemia_mapping.R`** (line 226: an HRS record ID used to blank one participant's `joint_tminus4`). **This script was removed from the release on 2026-12-03 by author decision** (contains an individual identifier; must not be made public). It is not present in this folder (`grep` of remaining files finds no such ID and no `<ID_REDACTED>` token). The private original remains only in the author’s analysis folders. |
| Long digit strings otherwise | only random seeds (20260713, 20260712, 20260623, 20261120) and unit constants |
| Emails / keys / passwords / tokens | none |
| AI tool or vendor names in code or comments | none |
| Embedded data tables | only small `tribble()` variable-definition/mapping tables (variable names, cut-offs), no participant data |
| Scripts that *write* participant-level files when run (output paths only; no such file is in the release) | v8_01, v6_01 (CSV in `data/`), 20 (RDS imputations), v39/01 (RDS of date-based times) — covered by `.gitignore` (`data/`, `scratch/`, `*.rds`, `*.dta`) |
| Data used by the scripts | CHARLS (incl. 2011/2015 blood), ELSA (incl. w4/w6 nurse files), Harmonized CHARLS D / ELSA G.3 / HRS D, **HRS 2006 and 2010 Biomarker Data (BIOMK06BL_R, BIOMK10BL_R)**. No RAND HRS file is referenced. |
| Not checked | whether the scripts run end-to-end from `<LOCAL_ROOT>` (not executed); completeness of the upstream data-construction chain (see FILE_LIST.md) |
