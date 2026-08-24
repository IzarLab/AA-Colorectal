#!/usr/bin/env Rscript
# 03 enrich and select
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 15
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
  
  # Purpose: complete archived workflow script 01 after CCF annotation by adding MSI,
  # POLE, pathology/location, mapping, smoking, and late November 2024 fields,
  # then retain the best specimen per patient/class while retaining all liver
  # specimens. This produces the pre-00 checkpoint used by upstream figures.
  # Historical source (not executed): historical_scripts/01_Hypermutator_detection.R, lines 149-280.
  # Inputs: annotated_merged_wCCF_preselection.maf from runner 02 plus
  # all_samples.msisensor,
  # Hanina_clinical.csv, Tum_location_equivalence.csv, mapped_unmapped.txt,
  # CDG-938 Smoking Hx 27JULY23.xlsx, and metadata_nov2024.xlsx.
  # Outputs: annotated_merged2.maf and annotated_merged.maf.
  
  suppressPackageStartupMessages({
    library(data.table)
    library(maftools)
    library(readxl)
  })
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  INPUT_ROOT <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  TABLE_ROOT <- file.path(PROJECT_ROOT, "results", "tables")
  dir.create(TABLE_ROOT, recursive = TRUE, showWarnings = FALSE)
  
  cohort <- readRDS(file.path(
    CHECKPOINT_ROOT, "annotated_merged_wCCF_preselection.maf"
  ))
  clinical <- data.frame(cohort@clinical.data, check.names = TRUE, stringsAsFactors = FALSE)
  
  # POLE hotspot calls are mutation-derived; MSI is derived from MSIsensor > 20.
  pole_v411l <- unique(as.character(cohort@data$Tumor_Sample_Barcode[
    paste(cohort@data$Hugo_Symbol, cohort@data$HGVSp_Short) == "POLE p.V411L"
  ]))
  pole_p286r <- unique(as.character(cohort@data$Tumor_Sample_Barcode[
    paste(cohort@data$Hugo_Symbol, cohort@data$HGVSp_Short) == "POLE p.P286R"
  ]))
  msi <- read.delim(file.path(INPUT_ROOT, "all_samples.msisensor"), header = FALSE, row.names = 1)
  clinical$MSI_Score <- as.numeric(msi[match(clinical$Tumor_Sample_Barcode, rownames(msi)), "V4"])
  clinical$poleV411L <- ifelse(clinical$Tumor_Sample_Barcode %in% pole_v411l, "V411L", "0")
  clinical$poleP286RL <- ifelse(clinical$Tumor_Sample_Barcode %in% pole_p286r, "P286R", "0")
  clinical$msin <- as.integer(clinical$MSI_Score > 20)
  clinical$msin[is.na(clinical$msin)] <- 0L
  
  # Rebuild the Hanina pathology/location annotations used by microbial and
  # location analyses. Accession Number is matched to Tao SpecimenNo.
  epidata <- read.csv(file.path(INPUT_ROOT, "Hanina_clinical.csv"), check.names = TRUE, stringsAsFactors = FALSE)
  location_lookup <- read.csv(file.path(INPUT_ROOT, "Tum_location_equivalence.csv"), check.names = TRUE, stringsAsFactors = FALSE)
  epidata$tumor_location <- location_lookup$Tumor.location[
    match(epidata$Tissue.Site, location_lookup$Clinical.annotation)
  ]
  epidata$tumor_location2 <- epidata$tumor_location
  right_sites <- c(
    "ASCENDING COLON", "CECAL", "CECUM", "COLON RIGHT", "COLON, RIGHT",
    "R COLON", "RIGHT COLON", "R COLON, CECUM", "STOMACH(D),RIGHT COLON(A)",
    "R COLON, ILEUM", "R COLON/ILEUM", "LIVER SEGMENT 1(B); R COLON(G)",
    "COLON AND TERMINAL ILEUM AND APPENDIX"
  )
  left_sites <- c(
    "COLON LEFT", "DESCENDING COLON", "LEFT COLON", "LEFT COLON CA",
    "RECTALSIGMOID COLON", "RECTOSIGMOID", "SIGMOID", "RECTUM SIGMOID",
    "SIGMOID - RECTAL COLON", "SIGMOID COLON"
  )
  epidata$tumor_location2[epidata$Original.Tissue.Site %in% right_sites] <- "Right"
  epidata$tumor_location2[epidata$Original.Tissue.Site %in% left_sites] <- "Left"
  epidata$tumor_location3 <- epidata$tumor_location2
  annotation <- epidata$Annotations_post_call_wHanina_07_27_2023
  epidata$tumor_location3[annotation %in% c(
    "Left sided because diverticulosis",
    "Left sided because Splenic flexure",
    "Left sided, Hanina checked the staff notes"
  )] <- "Left"
  epidata$tumor_location3[annotation == "Right sided because “Appendix”"] <- "Right"
  epidata$tumor_location4 <- epidata$tumor_location3
  diagnosis <- tolower(epidata$Diagnosis)
  missing_location <- is.na(epidata$tumor_location4)
  epidata$tumor_location4[missing_location & grepl("small intestine", diagnosis)] <- "Right"
  missing_location <- is.na(epidata$tumor_location4)
  epidata$tumor_location4[missing_location & grepl("cecum", diagnosis)] <- "Right"
  missing_location <- is.na(epidata$tumor_location4)
  epidata$tumor_location4[missing_location & grepl("rectum|recto|sigmoid", diagnosis)] <- "Left"
  
  clinical <- clinical[, !names(clinical) %in% c("pickedupyet", "To.be.decided", "F34"), drop = FALSE]
  epi_index <- match(as.character(clinical$SpecimenNo), as.character(epidata$Accession.Number))
  epi_add <- epidata[epi_index, , drop = FALSE]
  for (field in names(epi_add)) {
    if (!field %in% names(clinical)) clinical[[field]] <- epi_add[[field]]
  }
  
  # The mapping file stores sample, unmapped count, mapped count in repeating
  # three-line records.
  mapping_lines <- scan(file.path(INPUT_ROOT, "mapped_unmapped.txt"), what = character(), quiet = TRUE)
  stopifnot(length(mapping_lines) %% 3L == 0L)
  mapping <- data.frame(
    Tumor_Sample_Barcode = mapping_lines[seq(1, length(mapping_lines), 3)],
    unmapped_counts = as.numeric(mapping_lines[seq(2, length(mapping_lines), 3)]),
    mapped_counts = as.numeric(mapping_lines[seq(3, length(mapping_lines), 3)]),
    stringsAsFactors = FALSE
  )
  map_index <- match(clinical$Tumor_Sample_Barcode, mapping$Tumor_Sample_Barcode)
  clinical$unmapped_counts <- mapping$unmapped_counts[map_index]
  clinical$mapped_counts <- mapping$mapped_counts[map_index]
  
  smoking <- data.frame(read_excel(file.path(INPUT_ROOT, "CDG-938 Smoking Hx 27JULY23.xlsx")), check.names = TRUE)
  smoking_index <- match(as.character(clinical$Accession.Number), as.character(smoking$Accession.Number))
  clinical$smoking <- smoking$Smoking_reannotated_Carino_07_27_2023[smoking_index]
  clinical$smoking[clinical$smoking == "NA"] <- NA_character_
  
  cohort@clinical.data <- as.data.table(clinical)
  saveRDS(cohort, file.path(CHECKPOINT_ROOT, "annotated_merged2.maf"))
  
  # The November sheet supplements selected fields only. It must not determine
  # cohort membership because it contains only the paired 322-specimen subset.
  metadata <- data.frame(read_excel(file.path(INPUT_ROOT, "metadata_nov2024.xlsx"), sheet = "AA CRC data "), check.names = TRUE)
  supplemental_fields <- c(
    "SEX", "PATHOLOGY.STAGING", "TNM.STAGE", "PATHOLOGIC.GRADE",
    "METASTATIC.RECURRENCE", "DATE.OF.METASTATIC.RECURRENCE",
    "TIME.FROM.PRIMARY.TUMOR.TO.METASTATIC.RECURRENCE..DAYS.",
    "ADJUVANT.THERAPY", "TYPE.OF.ADJUVANT.THERAPY",
    "POST.METASTASIS.TREATMENT", "ALIVE.DEAD",
    "DATE.OF.LAST.FOLLOW.UP.OR.DEATH", "YEAR.OF.PRIMARY.TUMOR.RESECTION"
  )
  metadata_index <- match(clinical$novogene_name, metadata$novogene_name)
  for (field in supplemental_fields) {
    clinical[[field]] <- metadata[[field]][metadata_index]
  }
  
  # Archived workflow ordering: retain best specimen per patient/class, force all
  # liver samples to best, and normalize the special @ tumor code only afterward.
  clinical$best_of_patient[clinical$SurgicalSite == "liver"] <- 1L
  clinical$Class[clinical$Class == "@"] <- "T"
  cohort@clinical.data <- as.data.table(clinical)
  keep <- clinical$Tumor_Sample_Barcode[clinical$best_of_patient == 1]
  cohort <- subsetMaf(cohort, tsb = keep, mafObj = TRUE)
  saveRDS(cohort, file.path(CHECKPOINT_ROOT, "annotated_merged.maf"))
  
  final_clinical <- data.frame(cohort@clinical.data)
  summary_rows <- rbind(
    data.frame(stage = "best_all_sites", site = "all", class = "all", samples = nrow(final_clinical), patients = length(unique(final_clinical$PatientId))),
    data.frame(stage = "best_colon_pre00", site = "colon", class = "all", samples = sum(final_clinical$SurgicalSite == "colon"), patients = length(unique(final_clinical$PatientId[final_clinical$SurgicalSite == "colon"]))),
    data.frame(stage = "best_colon_pre00", site = "colon", class = "T", samples = sum(final_clinical$SurgicalSite == "colon" & final_clinical$Class == "T"), patients = length(unique(final_clinical$PatientId[final_clinical$SurgicalSite == "colon" & final_clinical$Class == "T"]))),
    data.frame(stage = "best_colon_pre00", site = "colon", class = "N", samples = sum(final_clinical$SurgicalSite == "colon" & final_clinical$Class == "N"), patients = length(unique(final_clinical$PatientId[final_clinical$SurgicalSite == "colon" & final_clinical$Class == "N"])))
  )
  write.csv(summary_rows, file.path(TABLE_ROOT, "cohort_stage_02_pre00.csv"), row.names = FALSE)
  message("Saved pre-selection checkpoint: ", nrow(final_clinical), " specimens; colon T=", sum(final_clinical$SurgicalSite == "colon" & final_clinical$Class == "T"), ", N=", sum(final_clinical$SurgicalSite == "colon" & final_clinical$Class == "N"))
}else{
  message("Skipped scripts/workflow/03_enrich_and_select.R: REBUILD_CHECKPOINTS is FALSE")
}
