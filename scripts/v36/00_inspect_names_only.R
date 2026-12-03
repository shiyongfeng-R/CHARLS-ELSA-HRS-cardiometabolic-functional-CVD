#!/usr/bin/env Rscript
# Inspect file names, dimensions, and column names only.
# Never print participant-level rows or identifiers.

Sys.setenv(LANG = "C.UTF-8", LC_ALL = "C.UTF-8")
options(warn = 1)

v35_data <- "<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade/data"
charls2 <- "<LOCAL_ROOT>/charls_2"

print_csv_schema <- function(path, max_name_preview = 400) {
  cat("\n==== FILE:", path, "====\n")
  if (!file.exists(path)) {
    cat("MISSING\n")
    return(invisible(NULL))
  }
  info <- file.info(path)
  cat("bytes:", info$size, "\n")
  hdr <- tryCatch(names(utils::read.csv(path, nrows = 0, check.names = FALSE)), error = function(e) {
    cat("HEADER ERROR:", conditionMessage(e), "\n")
    return(NULL)
  })
  if (is.null(hdr)) return(invisible(NULL))
  # Count rows from field counts; do not read body
  n <- tryCatch(length(count.fields(path, sep = ",", quote = "\"", skip = 1, comment.char = "")), error = function(e) NA_integer_)
  cat("nrow_approx:", n, "ncol:", length(hdr), "\n")
  cat("columns:\n")
  cat(paste(hdr, collapse = "\n"), "\n")
  invisible(hdr)
}

print_rds_schema <- function(path) {
  cat("\n==== FILE:", path, "====\n")
  if (!file.exists(path)) {
    cat("MISSING\n")
    return(invisible(NULL))
  }
  info <- file.info(path)
  cat("bytes:", info$size, "\n")
  obj <- readRDS(path)
  cat("class:", paste(class(obj), collapse = ","), "\n")
  if (is.list(obj)) {
    cat("list names:", paste(names(obj), collapse = " | "), "\n")
    if (length(obj) > 0 && inherits(obj[[1]], "mids")) {
      cat("mids m:", obj[[1]]$m, "iteration:", obj[[1]]$iteration,
          "n:", nrow(obj[[1]]$data), "p:", ncol(obj[[1]]$data), "\n")
      cat("mids columns:\n")
      cat(paste(names(obj[[1]]$data), collapse = "\n"), "\n")
    }
  }
  invisible(NULL)
}

files <- c(
  "V35_primary_definitive_classification_dataset.csv",
  "V35_landmark_eligible_selection_frame.csv",
  "V35_participant_disposition_audit_frame.csv",
  "V35_enriched_classification_sensitivity_dataset.csv",
  "V35_alternative_joint_state_definitions_long.csv",
  "V35_mortality_linked_competing_status.csv",
  "V35_post_landmark_selection_weights.csv",
  "V35_core_model_coefficients.csv",
  "V35_Cox_cloglog_comparison_data.csv"
)
for (f in files) print_csv_schema(file.path(v35_data, f))
print_rds_schema(file.path(v35_data, "V35_primary_MICE_30_objects_maxit20_cholst_corrected.rds"))

# Keyword scan of column names in sibling derived datasets (names only)
keyword <- paste0(
  "urban|rural|hukou|rural_nbs|urban_nbs|residence|hhidpn|",
  "insurance|insure|cove|higov|hiothp|hiltc|",
  "wealth|income|atotb|itot|atotn|iearn|hhincome|hhwealth|",
  "hba1c|a1c|glucose|glu|chol|hdl|ldl|trig|tg|creat|cystatin|",
  "hearte|heartae|heartatte|angina|hrtatt|hrtatt|hrtfail|chf|",
  "mi_|_mi|angine|hrtatke|hrtatt|hrtatt|hrtatta|",
  "rxdiab|diabe|dyslip|hchole|bl_|blood"
)

cat("\n\n======= KEYWORD COLUMN SCAN IN SELECTED SIBLING DATASETS =======\n")
candidate_paths <- c(
  file.path(charls2, "data/analysis_dataset_all_cleaned.csv"),
  file.path(charls2, "data/analysis_dataset_primary.csv"),
  file.path(charls2, "three_cohort_results_v3/data/analysis_dataset_before_exclusion.csv"),
  file.path(charls2, "dynamic_burden_results_v31_major_revision/asian_bmi_rebuild/data/analysis_dataset_dynamic_burden.csv"),
  file.path(charls2, "dynamic_burden_results_v6")
)

# Also walk a few version folders for analysis csvs (file names only first)
walk_roots <- c(
  file.path(charls2, "dynamic_burden_results_v4"),
  file.path(charls2, "dynamic_burden_results_v5"),
  file.path(charls2, "dynamic_burden_results_v6"),
  file.path(charls2, "reanalysis_v6"),
  file.path(charls2, "three_cohort_results_v3"),
  file.path(charls2, "three_cohort_results_v2"),
  file.path(charls2, "charlsR_elsaR_GlobalAgingR_repeat_v1"),
  file.path(charls2, "globalagingr_only_repeat_v1")
)
for (rr in walk_roots) {
  cat("\n-- tree (depth 3) of", rr, "--\n")
  if (!dir.exists(rr)) { cat("MISSING DIR\n"); next }
  files_found <- list.files(rr, recursive = TRUE, full.names = TRUE)
  # print only relative paths and sizes, skip hidden AppleDouble
  files_found <- files_found[!grepl("/\\._", files_found)]
  if (length(files_found) == 0) { cat("EMPTY\n"); next }
  info <- file.info(files_found)
  rel <- sub(paste0("^", rr, "/?"), "", files_found)
  for (i in seq_along(files_found)) {
    cat(sprintf("%12.0f  %s\n", info$size[i], rel[i]))
  }
}

# For reasonably sized csv/rds under those roots, print matching column names
cat("\n\n======= MATCHING COLUMN NAMES IN SIBLING FILES =======\n")
all_sib <- unique(c(
  candidate_paths,
  unlist(lapply(walk_roots, function(rr) {
    list.files(rr, pattern = "\\.(csv|rds)$", recursive = TRUE, full.names = TRUE)
  }))
))
all_sib <- all_sib[!grepl("/\\._", all_sib)]
all_sib <- all_sib[file.exists(all_sib)]
# skip very large files if any > 400MB
keep <- file.info(all_sib)$size < 400 * 1024^2
all_sib <- all_sib[keep]

for (p in all_sib) {
  ext <- tools::file_ext(p)
  hdr <- tryCatch({
    if (identical(ext, "rds")) {
      obj <- readRDS(p)
      if (is.data.frame(obj)) names(obj)
      else if (is.list(obj) && length(obj) && is.data.frame(obj[[1]])) names(obj[[1]])
      else if (inherits(obj, "mids")) names(obj$data)
      else character(0)
    } else {
      names(utils::read.csv(p, nrows = 0, check.names = FALSE))
    }
  }, error = function(e) {
    cat("\n", p, "ERROR:", conditionMessage(e), "\n")
    character(0)
  })
  if (!length(hdr)) next
  hit <- hdr[grepl(keyword, hdr, ignore.case = TRUE)]
  if (length(hit)) {
    cat("\nFILE:", p, "\n  hits:\n  ", paste(hit, collapse = "\n  "), "\n")
  }
}

cat("\nDONE schema inspection\n")
