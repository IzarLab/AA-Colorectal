#!/usr/bin/env Rscript
# common
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 51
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

if (isTRUE(RUN_SUPPLEMENTARY)) {
  # Shared checkpoint loader for supplementary figures. It deliberately loads
  # the precise upstream stage requested by each panel rather than the final RDS.
  read_panel_checkpoint <- function(filename, panel) {
    path <- file.path(CHECKPOINT_ROOT, filename)
    if (!file.exists(path)) {
      stop(panel, " requires missing checkpoint: ", path)
    }
    object <- readRDS(path)
    if (!methods::is(object, "MAF")) {
      stop(panel, " checkpoint is not a maftools::MAF object: ", path)
    }
    object
  }

  # Publication-facing dimensions shared by the corresponding figure cells.
  SUPPLEMENTARY_DIMENSIONS <- list(
    figS7a = c(width = 12.5, height = 5.4),
    figS7b = c(width = 7.0, height = 5.5),
    figS8 = c(width = 4.6, height = 5.6),
    figS13 = c(width = 7.6, height = 5.0)
  )
} else {
  message("Skipped supplementary setup: RUN_SUPPLEMENTARY is FALSE")
}
