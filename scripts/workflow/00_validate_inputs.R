#!/usr/bin/env Rscript
# 00 validate inputs
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 8
# Input root: CRC_INPUT_ROOT (default: <repo>/data/raw)
# Input inventory: data/input_manifest.csv
# Checkpoints: <repo>/data/checkpoints
# Outputs: <repo>/results/figures and <repo>/results/tables
#
# This maintained script is extracted from the final notebook. Update the
# notebook first if analytical logic changes, then run sync_from_notebook.py.

if (!exists("PROJECT_ROOT", inherits = TRUE)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(script_arg)) stop("Run this script with Rscript or source scripts/config.R first.")
  script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)
  repository_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
  Sys.setenv(CRC_RUN_ROOT = repository_root)
  source(file.path(repository_root, "scripts", "config.R"))
}
if (!exists("save_gg", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "common.R"))
}

if (isTRUE(get0("RUN_INPUT_CHECK", ifnotfound = TRUE, inherits = TRUE))) {

  # Purpose:
  #   Check the repository input manifest before running the workflow.
  #   The get0() guard makes this validation cell safe to run independently;
  #   input checking defaults to enabled when the configuration cell was skipped.
  #
  # Required files (default local paths):
  # - <repo>/data/input_manifest.csv: input IDs, expected relative paths,
  #   supported-run requirements, consuming scripts, and associated figures.
  # - Manifest entries resolve under <data-storage>/raw or
  #   <data-storage>/checkpoints.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_DATA_STORAGE_ROOT overrides the sibling external-data directory.
  # - CRC_INPUT_ROOT and CRC_CHECKPOINT_ROOT override its two subdirectories.
  #
  # Outputs:
  # - Prints a concise availability summary; creates no files.
  # - Stops with an error when a required supported-run input is missing.

  repo_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  data_storage_root <- Sys.getenv(
    "CRC_DATA_STORAGE_ROOT",
    unset = file.path(dirname(repo_root), "CRC_AA_final_clean_rerun_external_data")
  )
  input_root <- Sys.getenv(
    "CRC_INPUT_ROOT", unset = file.path(data_storage_root, "raw")
  )
  checkpoint_root <- Sys.getenv(
    "CRC_CHECKPOINT_ROOT", unset = file.path(data_storage_root, "checkpoints")
  )

  manifest <- read.csv(
    file.path(repo_root, "data", "input_manifest.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  resolve_path <- function(path) {
    if (startsWith(path, "checkpoints/")) {
      return(file.path(checkpoint_root, sub("^checkpoints/", "", path)))
    }
    file.path(input_root, path)
  }

  exists_local <- function(path) {
    candidate <- resolve_path(path)
    if (grepl("[*?[]", candidate)) {
      return(length(Sys.glob(candidate)) > 0L)
    }
    file.exists(candidate)
  }

  manifest$resolved_path <- vapply(
    manifest$expected_relative_path, resolve_path, character(1)
  )
  manifest$available_here <- vapply(
    manifest$expected_relative_path, exists_local, logical(1)
  )

  missing <- manifest[
    manifest$required_for_supported_run == "yes" & !manifest$available_here,
  ]
  cat(
    "
Data-storage root:", data_storage_root,
    "
Input root:", input_root,
    "
Checkpoint root:", checkpoint_root,
    "
Required inputs found:",
    sum(manifest$required_for_supported_run == "yes" & manifest$available_here),
    "/",
    sum(manifest$required_for_supported_run == "yes"),
    "
"
  )
  if (nrow(missing)) {
    cat("
Missing required inputs:
")
    print(missing[, c("id", "resolved_path", "used_by_scripts", "figures")],
          row.names = FALSE)
    stop("Input validation failed: required files are missing.", call. = FALSE)
  }
} else {
  message("Skipped scripts/workflow/00_validate_inputs.R: RUN_INPUT_CHECK is FALSE")
}
