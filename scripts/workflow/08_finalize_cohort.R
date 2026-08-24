#!/usr/bin/env Rscript
# 08 finalize cohort
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 25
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

if(isTRUE(REBUILD_CHECKPOINTS)){
  
  # Purpose:
  #   Build the final colon-only CUIMC checkpoint, retaining paired samples and
  #   samples from patients represented only once.
  #
  # Required files (default local paths):
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf:
  #   maftools::MAF with SurgicalSite, Class, PatientId, paired, and
  #   Tumor_Sample_Barcode clinical fields.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT would override <repo>/data/raw but is unused by this stage.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Outputs:
  # - <repo>/data/checkpoints/CUIMC_maf.RDS: final colon cohort used by figure
  #   scripts.
  
  suppressPackageStartupMessages(library(maftools))
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  cohort <- readRDS(
    file.path(checkpoint_root, "annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
  )
  cohort <- subsetMaf(cohort, clinQuery = "SurgicalSite == 'colon'", mafObj = TRUE)
  cohort@clinical.data$Class[cohort@clinical.data$Class == "@"] <- "T"
  patient_counts <- table(cohort@clinical.data$PatientId)
  keep_samples <- unique(c(
    cohort@clinical.data$Tumor_Sample_Barcode[cohort@clinical.data$paired == 1],
    cohort@clinical.data$Tumor_Sample_Barcode[
      cohort@clinical.data$PatientId %in% names(patient_counts[patient_counts == 1])
    ]
  ))
  cohort <- subsetMaf(cohort, tsb = keep_samples, mafObj = TRUE)
  saveRDS(cohort, file.path(checkpoint_root, "CUIMC_maf.RDS"))
  message(
    "Saved CUIMC_maf.RDS: ", nrow(cohort@clinical.data), " samples / ",
    length(unique(cohort@clinical.data$PatientId)), " patients"
  )
}else{
  message("Skipped scripts/workflow/08_finalize_cohort.R: REBUILD_CHECKPOINTS is FALSE")
}
