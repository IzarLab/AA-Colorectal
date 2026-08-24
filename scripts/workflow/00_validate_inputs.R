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

if(isTRUE(RUN_INPUT_CHECK)){
  
  # Purpose:
  #   Check the repository input manifest before running the workflow.
  #
  # Required files (default local paths):
  # - <repo>/data/input_manifest.csv: input IDs, expected relative paths,
  #   supported-run requirements, consuming scripts, and associated figures.
  # - Manifest entries resolve under <repo>/data/raw or <repo>/data/checkpoints.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Outputs:
  # - Prints a concise availability summary; creates no files.
  # - Exits with status 2 when a required supported-run input is missing.
  
  repo_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv(
    "CRC_INPUT_ROOT", unset = file.path(repo_root, "data", "raw")
  )
  checkpoint_root <- Sys.getenv(
    "CRC_CHECKPOINT_ROOT", unset = file.path(repo_root, "data", "checkpoints")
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
    "\nRequired inputs found:",
    sum(manifest$required_for_supported_run == "yes" & manifest$available_here),
    "/",
    sum(manifest$required_for_supported_run == "yes"),
    "\n"
  )
  if (nrow(missing)) {
    cat("\nMissing required inputs:\n")
    print(missing[, c("id", "resolved_path", "used_by_scripts", "figures")],
          row.names = FALSE)
    quit(status = 2L)
  }
}else{
  message("Skipped scripts/workflow/00_validate_inputs.R: RUN_INPUT_CHECK is FALSE")
}
