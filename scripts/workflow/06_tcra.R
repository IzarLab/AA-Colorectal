#!/usr/bin/env Rscript
# 06 tcra
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 21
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
  #   Add adjusted T-cell receptor abundance estimates and derive MSS, MSI, and
  #   POLE patient classes.
  #
  # Required files (default local paths):
  # - <repo>/data/raw/TCRA_adjusted: adjusted estimates containing
  #   TCRA.tcell.fraction.adj.
  # - <repo>/data/raw/TCRA_unadjusted: unadjusted estimates containing sample and
  #   TCRA.tcell.fraction for samples absent from the adjusted table.
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV.maf.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Outputs:
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV_wTCRA.maf:
  #   cohort with TCRA, TCRA_source, and type_pats clinical fields.
  
  suppressPackageStartupMessages({
    library(maftools)
    library(data.table)
  })
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  
  cohort <- readRDS(file.path(checkpoint_root, "annotated_merged_wsigCNV_wsigSNV.maf"))
  clinical <- data.frame(cohort@clinical.data)
  
  # Archived workflow Script 05 performs these operations before TCRA annotation. The
  # >2 pks threshold is retained here for provenance, although the archived workflow's
  # final merge saves only TCRA and type_pats, leaving the upstream >0 field in
  # the checkpoint unchanged.
  annotation_clinical <- clinical
  annotation_clinical$pks_reads <- as.numeric(annotation_clinical$pks_reads)
  annotation_clinical$pks_reads_presence <- 0L
  annotation_clinical$pks_reads_presence[
    which(annotation_clinical$pks_reads > 2)
  ] <- 1L
  annotation_clinical <- annotation_clinical[
    which(annotation_clinical$SurgicalSite == "colon"),
    , drop = FALSE
  ]
  
  adjusted <- read.csv(file.path(input_root, "TCRA_adjusted"), row.names = 2)
  unadjusted <- read.csv(file.path(input_root, "TCRA_unadjusted"), row.names = 2)
  
  # Follow archived workflow Script 05 exactly: every row present in TCRA_adjusted uses
  # its adjusted estimate; TCRA_unadjusted contributes only sample IDs absent
  # from the adjusted table. Selection is based on row membership, not missingness.
  unadjusted_only <- setdiff(rownames(unadjusted), rownames(adjusted))
  tcra <- data.frame(
    Tumor_Sample_Barcode = c(rownames(adjusted), unadjusted_only),
    TCRA = c(
      adjusted$TCRA.tcell.fraction.adj,
      unadjusted[unadjusted_only, "TCRA.tcell.fraction"]
    ),
    TCRA_source = c(
      rep("TCRA_adjusted", nrow(adjusted)),
      rep("TCRA_unadjusted", length(unadjusted_only))
    ),
    stringsAsFactors = FALSE
  )
  
  # Annotate only the historical workflow's SurgicalSite-colon cohort. The full
  # checkpoint is restored below, leaving the 27 liver surgical-site rows with
  # NA TCRA/type values, as in the archived workflow's outer metadata merge.
  annotation_clinical <- annotation_clinical[
    , !names(annotation_clinical) %in% c("TCRA", "type_pats", "TCRA_source"),
    drop = FALSE
  ]
  annotation_clinical <- merge(
    annotation_clinical,
    tcra,
    by = "Tumor_Sample_Barcode",
    all.x = TRUE,
    sort = FALSE
  )
  msi_patients <- unique(annotation_clinical$PatientId[annotation_clinical$msin == 1])
  pole_patients <- unique(annotation_clinical$PatientId[
    annotation_clinical$poleP286RL == "P286R" |
      annotation_clinical$poleV411L == "V411L"
  ])
  annotation_clinical$type_pats <- "MSS"
  annotation_clinical$type_pats[
    annotation_clinical$PatientId %in% msi_patients
  ] <- "MSI"
  annotation_clinical$type_pats[
    annotation_clinical$PatientId %in% pole_patients
  ] <- "POLE"
  
  # Preserve the original metadata fields and row order. As in archived workflow lines
  # 101-108, only TCRA and type_pats are analytical additions; TCRA_source is an
  # extra provenance field in this reproduction.
  annotation_index <- match(
    clinical$Tumor_Sample_Barcode,
    annotation_clinical$Tumor_Sample_Barcode
  )
  clinical <- clinical[
    , !names(clinical) %in% c("TCRA", "type_pats", "TCRA_source"),
    drop = FALSE
  ]
  clinical$TCRA <- annotation_clinical$TCRA[annotation_index]
  clinical$type_pats <- annotation_clinical$type_pats[annotation_index]
  clinical$TCRA_source <- annotation_clinical$TCRA_source[annotation_index]
  
  cohort@clinical.data <- as.data.table(clinical)
  saveRDS(
    cohort,
    file.path(checkpoint_root, "annotated_merged_wsigCNV_wsigSNV_wTCRA.maf")
  )
  message(
    "Saved TCRA checkpoint: ",
    sum(clinical$TCRA_source == "TCRA_adjusted", na.rm = TRUE), " adjusted + ",
    sum(clinical$TCRA_source == "TCRA_unadjusted", na.rm = TRUE),
    " unadjusted SurgicalSite-colon samples; ",
    sum(is.na(clinical$TCRA_source)), " non-colon rows left unannotated"
  )
}else{
  message("Skipped scripts/workflow/06_tcra.R: REBUILD_CHECKPOINTS is FALSE")
}
