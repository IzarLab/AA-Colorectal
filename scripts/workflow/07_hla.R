#!/usr/bin/env Rscript
# 07 hla
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 23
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
  #   Reproduce archived workflow script 07_HLA_analysis.R: parse HLA-HD calls,
  #   calculate the archived workflow-defined typed-locus homozygosity fraction, and
  #   append patient-harmonized two-field HLA allele calls to the TCRA checkpoint.
  #
  # Required files (default local paths):
  # - <repo>/data/raw/HLA_types/*result.txt: headerless HLA-HD files;
  #   columns 1-3 contain locus, allele 1, and allele 2, and filenames identify
  #   samples.
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV_wTCRA.maf.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Outputs:
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf:
  #   cohort with HLA calls and the archived workflow-defined homozygosity percentage.

  suppressPackageStartupMessages({
    library(maftools)
    library(data.table)
  })

  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  loci <- c(
    "HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1",
    "HLA-DPA1", "HLA-DPB1", "HLA-DMA", "HLA-DMB", "HLA-DOA", "HLA-DOB",
    "HLA-DRA", "HLA-DRB2", "HLA-DRB3", "HLA-DRB5", "HLA-DRB6", "HLA-DRB9",
    "HLA-E", "HLA-F", "HLA-G", "HLA-H", "HLA-J", "HLA-K", "HLA-L", "HLA-V"
  )

  parse_hla_file <- function(path) {
    sample_id <- sub("_.*$", "", basename(path))
    calls <- read.delim(path, header = FALSE, fill = TRUE, stringsAsFactors = FALSE)
    calls <- calls[, 2:3, drop = FALSE]

    # Script 07 derives each locus from allele 1, removes untyped loci, and keeps
    # the first row if HLA-HD reports a locus more than once.
    calls$locus <- sub("[*].*$", "", calls$V2)
    calls <- calls[calls$locus != "Not typed", , drop = FALSE]
    calls <- calls[!duplicated(calls$locus), , drop = FALSE]
    rownames(calls) <- make.unique(calls$locus)
    calls <- calls[loci, , drop = FALSE]

    # Preserve the archived workflow definition exactly. A locus is called homozygous
    # only when HLA-HD represents allele 2 as "-"; an explicitly repeated allele
    # remains classified as heterozygous by the supplied script.
    status <- ifelse(calls$V3 == "-", "Homozygous", "Heterozygous")
    allele1 <- sub("^([^:]+:[^:]+).*", "\\1", calls$V2)
    allele2 <- sub("^([^:]+:[^:]+).*", "\\1", calls$V3)

    # Script 07 sorts each allele pair lexicographically. Consequently a
    # homozygous call is stored as "-/HLA-...", not as a single allele.
    pairs <- rep(NA_character_, length(loci))
    typed <- !is.na(allele1)
    if (sum(typed) > 1L) {
      pairs[typed] <- vapply(which(typed), function(i) {
        paste(sort(c(allele1[i], allele2[i])), collapse = "/")
      }, character(1))
    }
    # data.frame(cbind(...)) in Script 07 sanitizes locus names (HLA-A -> HLA.A).
    names(pairs) <- make.names(loci)

    data.frame(
      Tumor_Sample_Barcode = sample_id,
      # Preserve Script 07's 0/0 result (NaN) when no loci are typed.
      t.t.Hom_percent.. =
        sum(status == "Homozygous", na.rm = TRUE) / sum(!is.na(status)),
      as.list(pairs),
      check.names = FALSE
    )
  }

  hla_files <- list.files(
    file.path(input_root, "HLA_types"),
    pattern = "result\\.txt$",
    full.names = TRUE
  )
  if (!length(hla_files)) stop("No HLA-HD result files were found in data/raw/HLA_types")
  hla <- rbindlist(lapply(hla_files, parse_hla_file), fill = TRUE)
  if (anyDuplicated(hla$Tumor_Sample_Barcode)) {
    stop("Multiple HLA result files resolved to the same sample barcode")
  }
  message("Observed HLA input: ", length(hla_files), " result files")

  cohort <- readRDS(
    file.path(checkpoint_root, "annotated_merged_wsigCNV_wsigSNV_wTCRA.maf")
  )
  clinical <- data.frame(cohort@clinical.data)
  clinical <- clinical[, !names(clinical) %in% setdiff(names(hla), "Tumor_Sample_Barcode"), drop = FALSE]
  clinical <- merge(
    clinical,
    hla,
    by = "Tumor_Sample_Barcode",
    all.x = TRUE,
    sort = FALSE
  )

  # Script 07 merges by row names with the default sort, retains that key as the
  # redundant Row.names field, and serializes the cohort in barcode order. Keep
  # those structural details so this checkpoint is byte-structure comparable.
  clinical$Row.names <- I(clinical$Tumor_Sample_Barcode)
  clinical <- clinical[order(clinical$Row.names), , drop = FALSE]
  clinical <- clinical[, c("Row.names", setdiff(names(clinical), "Row.names")), drop = FALSE]

  # Archived workflow Script 07 resolves occasional specimen-level HLA differences by
  # assigning every specimen from a patient the lexicographically greatest call
  # observed for that patient at each locus. Missing calls are first represented
  # as "---", exactly as in the supplied code; this literal value is therefore
  # retained for untyped loci in the saved checkpoint.
  hla_columns <- make.names(loci)
  patient_calls <- matrix(
    NA_character_,
    nrow = nrow(clinical),
    ncol = length(hla_columns),
    dimnames = list(NULL, hla_columns)
  )
  for (row_index in seq_len(nrow(clinical))) {
    patient <- clinical$PatientId[row_index]
    calls_for_patient <- clinical[
      clinical$PatientId == patient,
      hla_columns,
      drop = FALSE
    ]
    calls_for_patient[is.na(calls_for_patient)] <- "---"
    patient_calls[row_index, ] <- vapply(
      calls_for_patient,
      function(x) sort(x)[length(x)],
      character(1)
    )
  }
  clinical[, hla_columns] <- patient_calls

  cohort@clinical.data <- as.data.table(clinical)
  saveRDS(
    cohort,
    file.path(checkpoint_root, "annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
  )
  message(
    "Saved HLA checkpoint after parsing ", nrow(hla), " result files: ",
    sum(hla$Tumor_Sample_Barcode %in% clinical$Tumor_Sample_Barcode),
    " cohort specimens annotated; ",
    sum(!hla$Tumor_Sample_Barcode %in% clinical$Tumor_Sample_Barcode),
    " HLA-only specimens excluded from the checkpoint"
  )
}else{
  message("Skipped scripts/workflow/07_hla.R: REBUILD_CHECKPOINTS is FALSE")
}
