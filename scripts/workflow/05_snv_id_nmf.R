#!/usr/bin/env Rscript
# 05 snv id nmf
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 19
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

  # Purpose: extract 12 SBS96 and 6 ID83 de novo signatures from the archived workflow's
  # final eligible tumor set, then attach exposures to the full pre-00 checkpoint.
  # Historical source (not executed): historical_scripts/04_SNV_signature_analysis.R, lines 21-194.
  # Input: data/checkpoints/annotated_merged_wCNV.maf.
  # Outputs: signature_fits.rds, CRC_tnm.csv, and
  # annotated_merged_wsigCNV_wsigSNV.maf.
  
  suppressPackageStartupMessages({
    library(BSgenome.Hsapiens.UCSC.hg19)
    library(data.table)
    library(maftools)
    library(sigminer)
  })
  set.seed(1234567)
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  TABLE_ROOT <- file.path(PROJECT_ROOT, "results", "tables")
  dir.create(TABLE_ROOT, recursive = TRUE, showWarnings = FALSE)
  
  pre00 <- readRDS(file.path(CHECKPOINT_ROOT, "annotated_merged_wCNV.maf"))
  signature_cohort <- subsetMaf(pre00, clinQuery = "PrimarySite == 'colon'", mafObj = TRUE)
  signature_cohort@clinical.data$Class[signature_cohort@clinical.data$Class == "@"] <- "T"
  patient_counts <- table(signature_cohort@clinical.data$PatientId)
  keep_samples <- unique(c(
    signature_cohort@clinical.data$Tumor_Sample_Barcode[signature_cohort@clinical.data$paired == 1],
    signature_cohort@clinical.data$Tumor_Sample_Barcode[
      signature_cohort@clinical.data$PatientId %in% names(patient_counts[patient_counts == 1])
    ]
  ))
  signature_cohort <- subsetMaf(signature_cohort, tsb = keep_samples, mafObj = TRUE)
  tumors <- subsetMaf(signature_cohort, clinQuery = "Class == 'T'", mafObj = TRUE)
  message("Tallying SBS96 and ID83 contexts for ", nrow(tumors@clinical.data), " tumors")
  
  tally <- sig_tally(
    tumors,
    ref_genome = "BSgenome.Hsapiens.UCSC.hg19",
    use_syn = TRUE,
    mode = "ALL",
    add_trans_bias = TRUE
  )
  write.csv(t(tally$SBS_96), file.path(CHECKPOINT_ROOT, "CRC_tnm.csv"))
  # sigminer 2.3.1 hard-codes NMF's verbose-parallel option ("vp"). In an
  # IRkernel notebook, forked workers inherit the ZeroMQ output connection and
  # their progress bars can emit R_zmq_msg_send warnings. Make a local copy of
  # sig_extract() and remove only the verbose flag; the algorithm, seed, runs,
  # worker count, and parallel RNG streams remain unchanged.
  quiet_sig_extract <- function(...) {
    extractor <- sigminer::sig_extract
    extractor_body <- paste(
      deparse(body(extractor), width.cutoff = 500L), collapse = "\n"
    )
    verbose_parallel <- 'paste0("vp", cores)'
    if (!grepl(verbose_parallel, extractor_body, fixed = TRUE)) {
      stop("Installed sigminer::sig_extract no longer has the expected NMF option.")
    }
    extractor_body <- sub(
      verbose_parallel, 'paste0("p", cores)',
      extractor_body, fixed = TRUE
    )
    body(extractor) <- parse(text = extractor_body)[[1L]]
    environment(extractor) <- environment(sigminer::sig_extract)
    extractor(...)
  }

  # Match archived workflow execution: use 24 workers and initialize the random stream
  # once before SBS extraction. ID extraction continues from the post-SBS state.
  cores <- 24L
  set.seed(1234567)
  sbs_fit <- quiet_sig_extract(
    tally$SBS_96, n_sig = 12, nrun = 20, cores = cores
  )
  sbs_similarity <- get_sig_similarity(sbs_fit, sig_db = "SBS")
  sbs_names <- make.unique(paste(
    "Sig_",
    gsub(" \\[.*", "", gsub("Best match: ", "", sapply(sbs_similarity$best_match, `[[`, 2))),
    sapply(sbs_similarity$best_match, `[[`, 1)
  ))
  rownames(sbs_fit$Exposure.norm) <- sbs_names
  colnames(sbs_fit$Signature.norm) <- sbs_names
  
  # Do not reset the seed here: archived workflow 04_SNV_signature_analysis.R runs
  # this extraction immediately after SBS using the continued RNG state.
  id_fit <- quiet_sig_extract(
    tally$ID_83, n_sig = 6, nrun = 20, cores = cores
  )
  id_similarity <- get_sig_similarity(id_fit, sig_db = "ID")
  id_names <- make.unique(paste(
    "Sig_",
    gsub(" \\[.*", "", gsub("Best match: ", "", sapply(id_similarity$best_match, `[[`, 2))),
    sapply(id_similarity$best_match, `[[`, 1)
  ))
  rownames(id_fit$Exposure.norm) <- id_names
  colnames(id_fit$Signature.norm) <- id_names
  
  # The archived workflow first merges ID and SBS exposures into tumor metadata and then
  # merges those columns back into the full pre-00 cohort. Its final selector,
  # grep("Signature_*", ...), is a typo: the generated columns begin with "Sig_"
  # and the literal pattern selects zero columns. Joining the exposure matrix by
  # barcode reproduces the intended merge and preserves the values used in plots.
  exposure <- as.data.frame(cbind(t(id_fit$Exposure.norm), t(sbs_fit$Exposure.norm)), check.names = FALSE)
  exposure$Tumor_Sample_Barcode <- rownames(exposure)
  clinical <- data.frame(pre00@clinical.data, check.names = FALSE)
  clinical <- merge(clinical, exposure, by = "Tumor_Sample_Barcode", all.x = TRUE, sort = FALSE)
  pre00@clinical.data <- as.data.table(clinical)
  attr(pre00, "SBS_signatures") <- data.frame(sbs_fit$Signature.norm)
  attr(pre00, "ID_signatures") <- data.frame(id_fit$Signature.norm)
  attr(pre00, "signature_tally") <- tally
  saveRDS(pre00, file.path(CHECKPOINT_ROOT, "annotated_merged_wsigCNV_wsigSNV.maf"))
  saveRDS(
    list(SBS = sbs_fit, ID = id_fit, SBS_similarity = sbs_similarity, ID_similarity = id_similarity),
    file.path(CHECKPOINT_ROOT, "signature_fits.rds")
  )
  write.csv(
    data.frame(
      stage = c("signature_input_all", "signature_input_tumor", "signature_input_normal"),
      samples = c(nrow(signature_cohort@clinical.data), nrow(tumors@clinical.data), sum(signature_cohort@clinical.data$Class == "N")),
      patients = c(length(unique(signature_cohort@clinical.data$PatientId)), length(unique(tumors@clinical.data$PatientId)), length(unique(signature_cohort@clinical.data$PatientId[signature_cohort@clinical.data$Class == "N"])))
    ),
    file.path(TABLE_ROOT, "cohort_stage_04_signature_input.csv"),
    row.names = FALSE
  )
  message("Saved signature checkpoint; exposures fitted on ", nrow(tumors@clinical.data), " tumors")
}else{
  message("Skipped scripts/workflow/05_snv_id_nmf.R: REBUILD_CHECKPOINTS is FALSE")
}
