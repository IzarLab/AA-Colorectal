#!/usr/bin/env Rscript
# figS7
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 65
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
  # ---- Figure S7 ----
  # Historical source (not executed): historical_scripts/04_SNV_signature_analysis.R
  # The first panel tests SBS4 exposure by smoking history; the two heatmaps
  # display de novo-to-COSMIC similarity matrices saved by signature fitting.
  
  s7c_maf <- read_panel_checkpoint(
    "annotated_merged_wsigCNV_wsigSNV.maf", "Figure S7C"
  )
  s7c_clinical <- data.frame(s7c_maf@clinical.data, check.names = FALSE)
  tobacco_column <- grep(
        "Tobacco.smoking", names(s7c_clinical), value = TRUE
      )[1]
  plot_data <- s7c_clinical %>%
    filter(Class == "T") %>%
    transmute(
      Smoking = case_when(
        smoking == "Smoker/ Former smoker" ~ "Smoker/ Former smoker",
        smoking %in% c("Never smoker", "Current non-smoker") ~ "Never smoker",
        TRUE ~ "NA"
      ),
      Exposure = as.numeric(.data[[tobacco_column]])
    ) %>%
    filter(is.finite(Exposure)) %>%
    mutate(Smoking = factor(
      Smoking,
      levels = c("Smoker/ Former smoker", "Never smoker", "NA")
    ))
  
  # The archived workflow comparison and paper bracket test only the two known-history
  # groups. The NA group is displayed, but it is not included in that test.
  known_smoking <- filter(plot_data, Smoking != "NA")
  p_value <- wilcox.test(
    Exposure ~ Smoking, data = known_smoking,
    alternative = "two.sided", exact = FALSE
  )$p.value
  exposure_range <- diff(range(plot_data$Exposure, na.rm = TRUE))
  s7c_bracket <- data.frame(
    group1 = "Smoker/ Former smoker",
    group2 = "Never smoker",
    y.position = max(plot_data$Exposure, na.rm = TRUE) + 0.08 * exposure_range,
    label = format_p(p_value, digits = 2, eps = .Machine$double.eps)
  )
  s7c_counts <- plot_data %>%
    dplyr::count(Smoking, name = "n") %>%
    mutate(label = paste0("n=", n), y = -0.065)
  
  p <- ggplot(plot_data, aes(Smoking, Exposure)) +
    geom_boxplot(
      width = 0.62, fill = "#F8766D", alpha = 0.80,
      outlier.shape = 16, outlier.size = 1.7
    ) +
    geom_text(
      data = s7c_counts,
      aes(Smoking, y, label = label),
      inherit.aes = FALSE,
      size = 3.5
    ) +
    ggpubr::stat_pvalue_manual(
      s7c_bracket,
      label = "label", xmin = "group1", xmax = "group2",
      y.position = "y.position", tip.length = 0.012,
      bracket.size = 0.45, size = 4
    ) +
    scale_y_continuous(
      limits = c(-0.09, 0.83),
      breaks = seq(0, 0.8, by = 0.2),
      expand = expansion(mult = c(0, 0.01))
    ) +
    labs(
      x = NULL, y = "value",
      title = "Sig_ SBS4 Tobacco smoking"
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
      panel.grid.minor = element_blank()
    )
      save_gg(p, "FigS7_smoking_signature.png", 5.5, 5)
  
  show_png(file.path(OUTPUT_ROOT, "FigS7_smoking_signature.png"))
  
  # Figure S7A/B: source-equivalent heatmaps (04 lines 67-96).
  signature_fits <- readRDS(file.path(CHECKPOINT_ROOT, "signature_fits.rds"))
  render_similarity_heatmap <- function(
    similarity, filename, title, width, height, fontsize,
    label_every = 1L
  ) {
    column_labels <- colnames(similarity)
    if (label_every > 1L) {
      # Choose evenly spaced labels in the same complete-linkage order that
      # pheatmap displays, rather than in the pre-clustering matrix order.
      column_order <- hclust(dist(t(similarity)), method = "complete")$order
      keep_columns <- column_order[
        seq.int(1L, length(column_order), by = label_every)
      ]
      column_labels[-keep_columns] <- ""
    }
    heatmap <- pheatmap::pheatmap(
      similarity,
      main = title,
      fontsize = fontsize,
      fontsize_row = fontsize,
      fontsize_col = fontsize,
      labels_col = column_labels,
      silent = TRUE
    )
    save_gg(heatmap$gtable, filename, width, height)
  }
  s7a_path <- render_similarity_heatmap(
    signature_fits$SBS_similarity$similarity,
    "FigS7a_SBS_similarity_heatmap.png",
    "SBS de novo-to-COSMIC similarity",
    SUPPLEMENTARY_DIMENSIONS$figS7a[["width"]],
    SUPPLEMENTARY_DIMENSIONS$figS7a[["height"]],
    fontsize = 14,
    label_every = 1L
  )
  s7b_path <- render_similarity_heatmap(
    signature_fits$ID_similarity$similarity,
    "FigS7b_ID_similarity_heatmap.png",
    "ID de novo-to-COSMIC similarity",
    SUPPLEMENTARY_DIMENSIONS$figS7b[["width"]],
    SUPPLEMENTARY_DIMENSIONS$figS7b[["height"]],
    fontsize = 12,
    label_every = 1L
  )
  show_png(s7a_path)
  show_png(s7b_path)
} else {
  message("Skipped Figure S7A-C: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs(c("FigS7_smoking_signature.png", "FigS7a_SBS_similarity_heatmap.png", "FigS7b_ID_similarity_heatmap.png"))
