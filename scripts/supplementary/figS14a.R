#!/usr/bin/env Rscript
# figS14a
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 73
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

if (isTRUE(RUN_SUPPLEMENTARY)) {
# ---- Figure S14A ----
  # Historical source (not executed): historical_scripts/01_Hypermutator_detection.R and
  # historical_scripts/14_mini_validations.R.
  # MSIsensor scores are sorted across samples and plotted against the
  # archived workflow's 20% somatic-indel threshold.
  suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
  })
  
  msisensor_all <- read.delim(
    file.path(INPUT_ROOT, "all_samples.msisensor"),
    header = FALSE,
    col.names = c("Tumor_Sample_Barcode", "Sites_tested", "Somatic_sites", "MSI_Score")
  )
  plot_data <- msisensor_all %>%
    transmute(
      Tumor_Sample_Barcode = as.character(Tumor_Sample_Barcode),
      MSI_Score = as.numeric(MSI_Score)
    ) %>%
    filter(is.finite(MSI_Score)) %>%
    arrange(MSI_Score, Tumor_Sample_Barcode) %>%
    mutate(Sample_rank = row_number())
  
  x_upper <- ceiling(max(plot_data$Sample_rank) / 10) * 10
  figS14a <- ggplot(plot_data, aes(Sample_rank, MSI_Score)) +
    geom_point(color = "#4B927D", size = 1.6, alpha = 0.98) +
    geom_hline(yintercept = 20, linetype = "dashed", color = "black", linewidth = 0.55) +
    scale_x_continuous(
      breaks = seq(0, x_upper, by = 100),
      limits = c(0, x_upper), expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = seq(0, 80, by = 20),
      limits = c(0, 85), expand = expansion(mult = c(0, 0))
    ) +
    labs(
      tag = "A",
      x = "Samples sorted by MSI score",
      y = "Percentage of microsatellite sites with a somatic indel"
    ) +
    theme_classic(base_size = 12) +
    theme(
      aspect.ratio = 1.55,
      axis.line = element_blank(),
      axis.text.y = element_text(angle = 90, vjust = 0.5),
      panel.border = element_rect(fill = NA, color = "#666666", linewidth = 0.65),
      plot.tag = element_text(face = "bold", size = 32),
      plot.tag.position = c(-0.04, 1.02),
      plot.margin = margin(20, 12, 10, 42)
    )
  figS14a_path <- save_gg(figS14a, "FigS14a_MSI_rank.png", 4.2, 6.4)
  write.csv(
    plot_data,
    file.path(OUTPUT_ROOT, "FigS14a_MSI_rank_data.csv"),
    row.names = FALSE
  )
  cat("Finite MSIsensor scores:", nrow(plot_data),
      "| scores >20:", sum(plot_data$MSI_Score > 20), "\n")
  if (interactive()) print(figS14a)
} else {
  message("Skipped Figure S14A: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs(c("FigS14a_MSI_rank.png"))
