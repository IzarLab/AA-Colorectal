#!/usr/bin/env Rscript
# 04 cnv signatures
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 17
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
  #   Quantify copy-number signatures from the archived workflow matched-segment file
  #   and merge those activities into the exact upstream cohort checkpoint.
  #
  # Required files (default local paths):
  # - <repo>/data/raw/cnv_agg_batch: archived workflow matched segments with probes,
  #   log2, chromosome, start, end, and Tumor_Sample_Barcode.
  # - <repo>/data/checkpoints/annotated_merged.maf: exact upstream checkpoint.
  #
  # Historical source (not executed):
  # - 03_CNV_analysis.R computes an exploratory unmatched signature matrix from
  #   all_cnvs.txt, but only mySigs_matched is merged into and saved with the MAF.
  #   The unused unmatched calculation is therefore omitted from this minimal
  #   checkpoint runner.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Output:
  # - <repo>/data/checkpoints/annotated_merged_wCNV.maf: cohort with matched
  #   CN-signature activities and matched input segments in the cnv_data attribute.
  
  suppressPackageStartupMessages({
    library(CINSignatureQuantification)
    library(data.table)
    library(maftools)
  })
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  
  make_cin_input <- function(path) {
    segments <- fread(path)
    segments <- segments[probes > 20]
    # Although named `log2`, rounded CN values show this field is ln(CN / 2).
    # Match archived workflow 03_CNV_analysis.R: absolute CN = 2 * exp(value).
    segments[, segVal := 2 * exp(as.numeric(log2))]
    as.data.frame(
      segments[, .(
        chromosome = chromosome,
        start,
        end,
        segVal,
        sample = Tumor_Sample_Barcode
      )]
    )
  }
  
  cohort_path <- file.path(checkpoint_root, "annotated_merged.maf")
  cohort <- readRDS(cohort_path)
  clinical <- data.frame(cohort@clinical.data)
  clinical$pks_reads <- as.numeric(clinical$pks_reads)
  clinical$pks_reads_presence <- 0L
  clinical$pks_reads_presence[which(clinical$pks_reads > 0)] <- 1L
  rownames(clinical) <- clinical$Tumor_Sample_Barcode
  
  message("Quantifying matched CN signatures")
  matched_input <- make_cin_input(file.path(input_root, "cnv_agg_batch"))
  matched <- quantifyCNSignatures(matched_input)@activities$scaledAct3
  
  # Reproduce archived workflow 03_CNV_analysis.R lines 44-45. The full merge first
  # retains both clinical-only and signature-only rows. The following filter,
  # corresponding to archived workflow line 74, removes signature-only rows before save.
  clinical_with_cnv <- merge(
    clinical,
    matched,
    by = "row.names",
    all = TRUE
  )
  clinical_with_cnv <- clinical_with_cnv[
    !is.na(clinical_with_cnv$Tumor_Sample_Barcode),
    ,
    drop = FALSE
  ]
  
  cohort@clinical.data <- as.data.table(clinical_with_cnv)
  attr(cohort, "cnv_data") <- matched_input
  saveRDS(cohort, file.path(checkpoint_root, "annotated_merged_wCNV.maf"))
  message(
    "Saved annotated_merged_wCNV.maf with ",
    sum(complete.cases(clinical_with_cnv[, colnames(matched), drop = FALSE])),
    " complete matched CN-signature profiles"
  )
}else{
  message("Skipped scripts/workflow/04_cnv_signatures.R: REBUILD_CHECKPOINTS is FALSE")
}
