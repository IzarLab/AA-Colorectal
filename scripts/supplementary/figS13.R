#!/usr/bin/env Rscript
# figS13
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 71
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
  # ---- Figure S13 ----
  # Historical source (not executed): historical_scripts/14_mini_validations.R
  # Samples represented in the microbial BIOM table are retained, and age is
  # compared by pks status with the archived workflow's one-sided Wilcoxon test.
  
  microbial_se <- mia::loadFromBiom(file.path(INPUT_ROOT, "bracken.biom"))
  s13_maf <- read_panel_checkpoint(
    "annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf", "Figure S13"
  )
  s13_clinical <- data.frame(s13_maf@clinical.data, check.names = FALSE)
  microbial_sample_ids <- intersect(
    colnames(microbial_se), s13_clinical$Tumor_Sample_Barcode
  )
  microbial_sample_ids <- s13_clinical$Tumor_Sample_Barcode[
    s13_clinical$Tumor_Sample_Barcode %in% microbial_sample_ids &
    s13_clinical$Class %in% c("T", "N") &
    s13_clinical$SurgicalSite == "colon"
  ]
      plot_data <- s13_clinical %>%
        filter(Tumor_Sample_Barcode %in% microbial_sample_ids) %>%
        transmute(
          Age = as.numeric(Age),
          pks = factor(
            pks_reads_presence, levels = c(0, 1),
            labels = c("pks absent", "pks present")
          )
        ) %>%
        filter(!is.na(pks), is.finite(Age))
      p_value <- wilcox.test(
        Age ~ pks, data = plot_data,
        alternative = "greater", exact = FALSE
      )$p.value
      write.csv(
        data.frame(
          n_pks_absent = sum(plot_data$pks == "pks absent"),
          n_pks_present = sum(plot_data$pks == "pks present"),
          alternative = "pks absent age > pks present age",
          p_value = p_value
        ),
        file.path(OUTPUT_ROOT, "FigS13_age_by_pks_stats.csv"),
        row.names = FALSE
      )
      s13_age_range <- diff(range(plot_data$Age, na.rm = TRUE))
      s13_bracket <- data.frame(
        group1 = "pks absent",
        group2 = "pks present",
        y.position = max(plot_data$Age, na.rm = TRUE) +
          0.035 * s13_age_range,
        label = format_p(
          p_value,
          digits = 3,
          eps = .Machine$double.eps
        )
      )
      p <- ggplot(plot_data, aes(pks, Age, fill = pks)) +
        geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.72) +
        geom_jitter(
          position = position_jitter(
            width = 0.11, height = 0, seed = 1234567
          ),
          size = 1, alpha = 0.34
        ) +
        scale_fill_manual(values = c(
          "pks absent" = "#4C78A8", "pks present" = "#F58518"
        )) +
        ggpubr::stat_pvalue_manual(
          s13_bracket,
          label = "label", xmin = "group1", xmax = "group2",
          y.position = "y.position", tip.length = 0.012,
          bracket.size = 0.45, size = 4
        ) +
        labs(x = NULL, y = "Age") +
        theme_classic(base_size = 12) +
        theme(legend.position = "none")
      save_gg(
        p, "FigS13_age_by_pks.png",
        SUPPLEMENTARY_DIMENSIONS$figS13[["width"]],
        SUPPLEMENTARY_DIMENSIONS$figS13[["height"]],
        dpi = 300
      )
  
  show_png(file.path(OUTPUT_ROOT, "FigS13_age_by_pks.png"))
} else {
  message("Skipped Figure S13: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs(c("FigS13_age_by_pks.png"))
