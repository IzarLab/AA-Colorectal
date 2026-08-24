#!/usr/bin/env Rscript
# fig1b ancestry
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 28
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

if(isTRUE(RUN_MAIN_FIGURES)){
  
  # Purpose:
  #   Generate Figure 1B with the archived workflow's native EthSEQ 3D analysis.
  # Historical source (not executed): historical_scripts/08_ancestry_analysis.R, lines 1-17.
  # Input: data/raw/merged_384_samples.vcf (restricted; never commit).
  # Native EthSEQ outputs:
  #   data/checkpoints/ethseq/{Report.pdf,Report.txt,Report.PCAcoord,
  #   Aggregated.gds,Target.gds}.
  # Figure-tracked outputs:
  #   results/figures/Fig1b_EthSEQ_report.pdf
  #   results/tables/Fig1b_EthSEQ_values.tsv
  
  suppressPackageStartupMessages(library(EthSEQ))
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  INPUT_ROOT <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  OUTPUT_ROOT <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(PROJECT_ROOT, "results", "figures"))
  TABLE_ROOT <- file.path(PROJECT_ROOT, "results", "tables")
  
  # Keep the archived workflow's EthSEQ parameters together with Figure 1B. The native
  # Report.* names are preserved in the checkpoint directory because EthSEQ writes
  # a coordinated set of files; named Figure 1B copies make the publication output
  # and its tabular values immediately identifiable.
  generate_figure_1b <- function(
    target_vcf = file.path(INPUT_ROOT, "merged_384_samples.vcf"),
    checkpoint_dir = file.path(CHECKPOINT_ROOT, "ethseq"),
    figure_pdf = file.path(OUTPUT_ROOT, "Fig1b_EthSEQ_report.pdf"),
    values_tsv = file.path(TABLE_ROOT, "Fig1b_EthSEQ_values.tsv")
  ) {
    dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(dirname(figure_pdf), recursive = TRUE, showWarnings = FALSE)
    dir.create(dirname(values_tsv), recursive = TRUE, showWarnings = FALSE)
  
    fit <- ethseq.Analysis(
      target.vcf = target_vcf,
      model.available = "SS6r2.Regions",
      model.assembly = "hg19",
      model.pop = "All",
      out.dir = checkpoint_dir,
      verbose = TRUE,
      cores = 20,
      composite.model.call.rate = 1,
      space = "3D"
    )
  
    file.copy(file.path(checkpoint_dir, "Report.pdf"), figure_pdf, overwrite = TRUE)
    file.copy(file.path(checkpoint_dir, "Report.txt"), values_tsv, overwrite = TRUE)
  
    if (interactive() && requireNamespace("IRdisplay", quietly = TRUE)) {
      IRdisplay::display_pdf(file = figure_pdf, width = 900, height = 650)
    } else {
      message("Created Figure 1B: ", normalizePath(figure_pdf, mustWork = TRUE))
      message("Created Figure 1B values: ", normalizePath(values_tsv, mustWork = TRUE))
    }
    invisible(c(figure_pdf = figure_pdf, values_tsv = values_tsv))
  }
  
  generate_figure_1b()
}else{
  message("Skipped scripts/fig1/fig1b_ancestry.R: RUN_MAIN_FIGURES is FALSE")
}
