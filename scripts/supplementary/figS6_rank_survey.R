#!/usr/bin/env Rscript
# figS6 rank survey
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 63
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

if (!exists("SUPPLEMENTARY_DIMENSIONS", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "supplementary", "common.R"))
}

if(isTRUE(RUN_SUPPLEMENTARY&&RUN_HEAVY_FIGURES)){
  
  # Purpose:
  #   Run the SBS96 and ID83 NMF rank surveys used for Figure S6, testing ranks
  #   2-20 with 20 NMF runs per rank. Adapted from archived workflow script
  #   04_SNV_signature_analysis.R, lines 47-65.
  #
  # Required files (default local paths):
  # - <repo>/data/checkpoints/CRC_tnm.csv: archived workflow-workflow SBS96 mutation
  #   context tally; after import/transposition it must contain 96 channels.
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV.maf: serialized
  #   maftools::MAF containing mutation records and PrimarySite, Class, paired,
  #   PatientId, and Tumor_Sample_Barcode clinical fields; used to reconstruct
  #   the ID83 tally against BSgenome.Hsapiens.UCSC.hg19.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  # - CRC_OUTPUT_ROOT overrides <repo>/results/figures.
  #
  # Outputs:
  # - <repo>/results/figures/Figure_S6_signature_tallies.rds: SBS96 and ID83
  #   matrices used by the rank surveys.
  # - <repo>/results/figures/Figure_S6_{SBS_96,ID_83}_rank_survey.rds:
  #   full sigminer rank-survey results.
  # - <repo>/results/figures/Figure_S6_{SBS_96,ID_83}_rank_survey.png:
  #   raster rank-survey plots.
  # - <repo>/results/figures/Figure_S6_{SBS_96,ID_83}_rank_survey.pdf:
  #   vector plots with the same aspect ratio as their PNG counterparts.
  # - <repo>/results/figures/Figure_S6_rank_survey_runtime.csv: branch-level
  #   dimensions, parameters, timing, and artifact paths.
  
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1"
  )
  
  set.seed(1234567)
  
  suppressPackageStartupMessages({
    library(maftools)
    library(sigminer)
    library(ggplot2)
    library(BSgenome.Hsapiens.UCSC.hg19)
  })
  
  project_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(project_root, "data", "checkpoints"))
  output_root <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(project_root, "results", "generated"))
  
  maf_path <- file.path(
    checkpoint_root,
    "annotated_merged_wsigCNV_wsigSNV.maf"
  )
  sbs_path <- file.path(checkpoint_root, "CRC_tnm.csv")
  
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  
  message("[S6] Loading workflow SBS_96 tally: ", sbs_path)
  sbs_table <- read.csv(
    sbs_path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  sbs_96 <- t(as.matrix(sbs_table))
  storage.mode(sbs_96) <- "numeric"
  
  stopifnot(ncol(sbs_96) == 96L)
  stopifnot(all(is.finite(sbs_96)))
  message(
    "[S6] SBS_96 dimensions: ",
    nrow(sbs_96), " samples x ", ncol(sbs_96), " components"
  )
  
  message("[S6] Loading checkpoint for ID_83 tally: ", maf_path)
  nyc_all <- readRDS(maf_path)
  stopifnot(inherits(nyc_all, "MAF"))
  
  # Reproduce the cohort selection at the beginning of archived workflow script 04.
  nyc_all <- subsetMaf(
    nyc_all,
    clinQuery = "PrimarySite == 'colon'",
    mafObj = TRUE
  )
  nyc_all@clinical.data$Class[
    nyc_all@clinical.data$Class == "@"
  ] <- "T"
  
  singleton_patients <- names(
    which(table(nyc_all@clinical.data$PatientId) == 1L)
  )
  patients_final <- unique(c(
    nyc_all@clinical.data$Tumor_Sample_Barcode[
      nyc_all@clinical.data$paired == 1
    ],
    nyc_all@clinical.data$Tumor_Sample_Barcode[
      nyc_all@clinical.data$PatientId %in% singleton_patients
    ]
  ))
  nyc_all <- subsetMaf(nyc_all, tsb = patients_final)
  nyc_all <- subsetMaf(
    nyc_all,
    clinQuery = "Class %in% c('@','T')",
    mafObj = TRUE
  )
  
  message(
    "[S6] Reconstructing ID_83 tally for ",
    nrow(nyc_all@clinical.data), " tumor samples"
  )
  tally_start <- proc.time()[["elapsed"]]
  id_tally <- sig_tally(
    nyc_all,
    ref_genome = "BSgenome.Hsapiens.UCSC.hg19",
    use_syn = TRUE,
    mode = "ID",
    add_trans_bias = TRUE
  )
  tally_seconds <- proc.time()[["elapsed"]] - tally_start
  
  if (!is.null(id_tally$ID_83)) {
    id_83 <- id_tally$ID_83
  } else if (!is.null(id_tally$all_matrices$ID_83)) {
    id_83 <- id_tally$all_matrices$ID_83
  } else if (!is.null(id_tally$nmf_matrix)) {
    id_83 <- id_tally$nmf_matrix
  } else {
    stop("sig_tally(mode='ID') did not return ID_83 or nmf_matrix.")
  }
  stopifnot(ncol(id_83) == 83L)
  message(
    "[S6] ID_83 dimensions: ",
    nrow(id_83), " samples x ", ncol(id_83), " components; tally ",
    round(tally_seconds, 1), " s"
  )
  saveRDS(
    list(SBS_96 = sbs_96, ID_83 = id_83),
    file.path(output_root, "Figure_S6_signature_tallies.rds")
  )
  
  run_survey <- function(nmf_matrix, label) {
    message(
      "[S6] Starting ", label,
      " sig_estimate(range=2:20, nrun=20, cores=16)"
    )
    started <- Sys.time()
    elapsed_start <- proc.time()[["elapsed"]]
  
    set.seed(1234567)
    estimate <- sig_estimate(
      nmf_matrix,
      range = 2:20,
      nrun = 20,
      use_random = FALSE,
      cores = 16,
      keep_nmfObj = FALSE,
      save_plots = FALSE,
      verbose = TRUE
    )
  
    elapsed_seconds <- proc.time()[["elapsed"]] - elapsed_start
    finished <- Sys.time()
  
    saveRDS(
      estimate,
      file.path(output_root, paste0("Figure_S6_", label, "_rank_survey.rds"))
    )
  
    png_path <- file.path(
      output_root,
      paste0("Figure_S6_", label, "_rank_survey.png")
    )
    png_width_px <- 2200
    png_height_px <- 1600
    pdf_width_in <- 10
    pdf_height_in <- pdf_width_in * png_height_px / png_width_px
  
    survey_plot <- show_sig_number_survey2(estimate$survey) +
      scale_x_continuous(
        name = "Total signatures",
        breaks = c(2, 5, 8, 11, 14, 17, 20)
      ) +
      theme_bw(base_size = 14) +
      theme(
        plot.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 11),
        axis.title = element_text(size = 14),
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 12)
      )
  
    png(
      png_path,
      width = png_width_px,
      height = png_height_px,
      res = 220
    )
    print(survey_plot)
    dev.off()
  
    pdf_path <- file.path(
      output_root,
      paste0("Figure_S6_", label, "_rank_survey.pdf")
    )
    pdf(pdf_path, width = pdf_width_in, height = pdf_height_in)
    print(survey_plot)
    dev.off()
  
    data.frame(
      branch = label,
      status = "success",
      samples = nrow(nmf_matrix),
      matrix_components = ncol(nmf_matrix),
      rank_min = 2L,
      rank_max = 20L,
      nrun = 20L,
      cores = 16L,
      started_utc = format(started, tz = "UTC", usetz = TRUE),
      finished_utc = format(finished, tz = "UTC", usetz = TRUE),
      elapsed_seconds = elapsed_seconds,
      result_rds = file.path(
        output_root,
        paste0("Figure_S6_", label, "_rank_survey.rds")
      ),
      plot_png = png_path,
      plot_pdf = pdf_path,
      stringsAsFactors = FALSE
    )
  }
  
  sbs_summary <- run_survey(sbs_96, "SBS_96")
  write.csv(
    sbs_summary,
    file.path(output_root, "Figure_S6_rank_survey_runtime.csv"),
    row.names = FALSE
  )
  
  id_summary <- run_survey(id_83, "ID_83")
  summary_table <- rbind(sbs_summary, id_summary)
  write.csv(
    summary_table,
    file.path(output_root, "Figure_S6_rank_survey_runtime.csv"),
    row.names = FALSE
  )
  
  message("[S6] Both rank surveys completed successfully.")
  print(summary_table)
}else{
  message("Skipped scripts/supplementary/figS6_rank_survey.R: RUN_SUPPLEMENTARY&&RUN_HEAVY_FIGURES is FALSE")
}

# Embed this cell's canonical output(s) directly below the generating code.
display_cell_outputs(c("Figure_S6_SBS_96_rank_survey.png", "Figure_S6_ID_83_rank_survey.png"))
