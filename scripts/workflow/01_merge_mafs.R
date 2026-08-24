#!/usr/bin/env Rscript
# 01 merge mafs
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 11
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
  
  # Purpose: rebuild the complete 384-specimen mutation cohort from per-sample
  # MAFs using Tao_clinical.csv as the archived workflow's inclusion manifest.
  # Historical source (not executed): historical_scripts/01_Hypermutator_detection.R, lines 9-109.
  # Inputs: MAF_files/*.maf, Tao_clinical.csv, batches_novogene.csv, all_pks_reads.
  # Output: data/checkpoints/raw_filtered_with_clinical_metadata.rds.
  # metadata_nov2024.xlsx is intentionally not used for inclusion; it is a later
  # annotation sheet containing only 322 specimens.
  
  suppressPackageStartupMessages({
    library(data.table)
    library(maftools)
    library(stringr)
  })
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  INPUT_ROOT <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  TABLE_ROOT <- file.path(PROJECT_ROOT, "results", "tables")
  dir.create(CHECKPOINT_ROOT, recursive = TRUE, showWarnings = FALSE)
  dir.create(TABLE_ROOT, recursive = TRUE, showWarnings = FALSE)
  
  maf_files <- list.files(
    file.path(INPUT_ROOT, "MAF_files"), pattern = "\\.maf$", full.names = TRUE
  )
  if (!length(maf_files)) stop("No raw .maf files were found in data/raw/MAF_files")
  message("Merging ", length(maf_files), " raw MAF files")
  merged <- merge_mafs(maf_files)
  mutations <- rbindlist(list(as.data.table(merged@data), as.data.table(merged@maf.silent)), fill = TRUE, use.names = TRUE)
  raw_variant_count <- nrow(mutations)
  mutations <- mutations[FILTER != "common_variant"]
  mutations[, t_vaf := as.numeric(t_alt_count) / as.numeric(t_depth)]
  mutations[is.na(AFR_AF), AFR_AF := 0]
  mutations <- mutations[as.numeric(AFR_AF) < 0.001]
  
  clinical <- read.csv(file.path(INPUT_ROOT, "Tao_clinical.csv"), check.names = TRUE, stringsAsFactors = FALSE)
  clinical$novogene_name <- gsub(".* ", "", clinical$Book3_Sheet1.Sample)
  clinical$novogene_name <- gsub("-", "", clinical$novogene_name)
  clinical$novogene_name <- gsub("_recut", "r", clinical$novogene_name)
  prefix <- stringr::str_extract(clinical$novogene_name, "[A-Z]+")
  clinical$novogene_name <- paste0(prefix, clinical$novogene_name)
  clinical$Tumor_Sample_Barcode <- clinical$novogene_name
  clinical$Tumor_Sample_Barcode[clinical$Tumor_Sample_Barcode == "NA050023463n"] <- "N050023463N"
  clinical <- clinical[!is.na(clinical$pickedupyet) & clinical$pickedupyet != "", , drop = FALSE]
  clinical <- clinical[clinical$Tumor_Sample_Barcode %in% unique(as.character(mutations$Tumor_Sample_Barcode)), , drop = FALSE]
  if (anyDuplicated(clinical$Tumor_Sample_Barcode)) {
    stop("Tao_clinical.csv contains duplicate sample barcodes after normalization")
  }
  mutation_sample_ids <- unique(as.character(mutations$Tumor_Sample_Barcode))
  if (!setequal(clinical$Tumor_Sample_Barcode, mutation_sample_ids)) {
    stop(
      "The clinical manifest and merged MAF sample IDs differ: clinical-only=",
      length(setdiff(clinical$Tumor_Sample_Barcode, mutation_sample_ids)),
      ", MAF-only=", length(setdiff(mutation_sample_ids, clinical$Tumor_Sample_Barcode))
    )
  }
  message("Observed matched raw cohort: ", nrow(clinical), " samples")
  
  batches <- read.csv(file.path(INPUT_ROOT, "batches_novogene.csv"), stringsAsFactors = FALSE)
  rownames(batches) <- make.unique(as.character(batches$Sample))
  clinical$batches_novogene <- batches[clinical$Tumor_Sample_Barcode, "Batch"]
  

  #######################
  # Find paired samples #
  #######################
  # Reproduce the archived workflow's pair resolution order.
  colon <- clinical[clinical$SurgicalSite == "colon", , drop = FALSE]
  pair_table <- table(colon[c("Class", "PatientId")])
  eligible <- colnames(pair_table)[pair_table["N", ] >= 1 & pair_table["T", ] >= 1]
  eligible_table <- pair_table[, eligible, drop = FALSE]
  trivial_pairs <- colnames(eligible_table)[colSums(eligible_table) == 2]
  ambiguous_patients <- colnames(eligible_table)[colSums(eligible_table) > 2]
  ambiguous <- colon[colon$PatientId %in% ambiguous_patients, , drop = FALSE]
  #inspect ambiguous pairs
  if (nrow(ambiguous)) {
    base_barcode_counts <- table(gsub("r", "", ambiguous$Tumor_Sample_Barcode, fixed = TRUE))
    barcodes_with_recut <- names(base_barcode_counts)[base_barcode_counts > 1]
    ambiguous <- ambiguous[!ambiguous$Tumor_Sample_Barcode %in% barcodes_with_recut, , drop = FALSE]
    case_table <- table(ambiguous[c("Class", "CaseId")])
    case_ids_without_pair <- colnames(case_table)[colSums(case_table) <= 1]
    ambiguous <- ambiguous[!ambiguous$CaseId %in% case_ids_without_pair, , drop = FALSE]
    remaining_table <- table(ambiguous[c("Class", "PatientId")])
    still_ambiguous <- colnames(remaining_table)[colSums(remaining_table) > 2]
    discard <- character()
    for (patient in still_ambiguous) {
      patient_rows <- colon[colon$PatientId == patient, , drop = FALSE]
      for (class_value in c("T", "N")) {
        class_rows <- patient_rows[patient_rows$Class == class_value, , drop = FALSE]
        if (nrow(class_rows) > 1) {
          maximum <- max(class_rows$Qubit..tube.conc., na.rm = TRUE)
          discard <- c(discard, class_rows$Tumor_Sample_Barcode[class_rows$Qubit..tube.conc. != maximum])
        }
      }
    }
    ambiguous <- ambiguous[!ambiguous$Tumor_Sample_Barcode %in% discard, , drop = FALSE]
  }
  selected_pair_barcodes <- colon$Tumor_Sample_Barcode[
    colon$PatientId %in% trivial_pairs | colon$Tumor_Sample_Barcode %in% ambiguous$Tumor_Sample_Barcode
  ]
  clinical$paired <- as.integer(clinical$Tumor_Sample_Barcode %in% selected_pair_barcodes)
  
  # Select maximum-Qubit specimens separately for each patient and tissue class.
  best_barcodes <- character()
  for (patient in unique(clinical$PatientId)) {
    patient_rows <- clinical[clinical$PatientId == patient, , drop = FALSE]
    for (class_value in unique(patient_rows$Class)) {
      class_rows <- patient_rows[patient_rows$Class == class_value, , drop = FALSE]
      maximum <- suppressWarnings(max(class_rows$Qubit..tube.conc., na.rm = TRUE))
      if (is.finite(maximum)) {
        best_barcodes <- c(best_barcodes, class_rows$Tumor_Sample_Barcode[class_rows$Qubit..tube.conc. == maximum])
      }
    }
  }
  clinical$best_of_patient <- as.integer(clinical$Tumor_Sample_Barcode %in% best_barcodes)
  
  pks_raw <- read.table(file.path(INPUT_ROOT, "all_pks_reads"), header = FALSE, sep = "\t", fill = TRUE, stringsAsFactors = FALSE)
  pks_tags <- unlist(pks_raw, use.names = FALSE)
  pks_tags <- pks_tags[grepl("RG:", pks_tags, fixed = TRUE)]
  pks_tags <- gsub("RG:Z:", "", pks_tags, fixed = TRUE)
  pks_tags <- gsub("_onlyMapped", "", pks_tags, fixed = TRUE)
  pks_counts <- table(pks_tags)
  clinical$pks_reads <- as.integer(pks_counts[match(clinical$Tumor_Sample_Barcode, names(pks_counts))])
  clinical$pks_reads[is.na(clinical$pks_reads)] <- 0L
  clinical$pks_reads_presence <- as.integer(clinical$pks_reads > 0)
  
  cohort <- read.maf(maf = mutations, clinicalData = clinical, verbose = FALSE)
  saveRDS(cohort, file.path(CHECKPOINT_ROOT, "raw_filtered_with_clinical_metadata.rds"))
  audit <- data.frame(
    stage = c("raw_maf_files", "raw_variants", "filtered_variants", "tao_matched_samples", "paired_flag_samples"),
    value = c(length(maf_files), raw_variant_count, nrow(mutations), nrow(clinical), sum(clinical$paired == 1))
  )
  write.csv(audit, file.path(TABLE_ROOT, "cohort_stage_01_raw.csv"), row.names = FALSE)
  message("Saved raw cohort: ", nrow(clinical), " specimens / ", length(unique(clinical$PatientId)), " patients; ", nrow(mutations), " filtered variants")
}else{
  message("Skipped scripts/workflow/01_merge_mafs.R: REBUILD_CHECKPOINTS is FALSE")
}
