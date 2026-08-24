#!/usr/bin/env Rscript
# fig2cd immune density
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 38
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

# Purpose:
# Generate Figure 2C-D paired immune-density estimates from CellViT++ and
# HoVer-NeXt using the requested >15% epithelial/neoplastic coverage filter.
#
# Statistical analysis:
# - Two-sided exact Wilcoxon signed-rank tests compare paired Tumor and Normal
#   patient means separately within MSS and MSI.
# - Two-sided exact Mann-Whitney U tests compare patient-level
#   log2(Tumor/Normal) changes between MSS and MSI.
#
# Required files (default local paths):
# - <repo>/data/raw/cellvit++_hovernext_paper_immune_density_all_samples.csv
#   Per-image immune density, model, patient, tissue, MSI status, processing
#   status, and epithelial/neoplastic tested-area fraction.
#
# Path configuration:
# - Repository root: CRC_REPO_ROOT, otherwise the current working directory.
# - Raw inputs: CRC_INPUT_ROOT, otherwise <repo>/data/raw.
# - Results: CRC_OUTPUT_ROOT, otherwise <repo>/results/figures.
#
# Outputs:
# - <results>/Fig2c_CellViT_immune_density_epi_neo_gt15pct.{png,pdf}
# - <results>/Fig2d_HoverNeXt_immune_density_epi_neo_gt15pct.{png,pdf}
# - <results>/Fig2c_2d_immune_density_epi_neo_gt15pct.{png,pdf}
# - <results>/Fig2c_2d_immune_density_stats_epi_neo_gt15pct.csv
# - <results>/Fig2c_2d_patient_means_and_fold_changes_epi_neo_gt15pct.csv
# - <results>/Fig2c_2d_immune_density_inclusion_epi_neo_gt15pct.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(scales)
})

project_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(project_root, "data", "raw"))
input_path <- file.path(input_root, "cellvit++_hovernext_paper_immune_density_all_samples.csv")
output_root <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(project_root, "results", "generated"))
coverage_cutoff <- 0.15
shared_y_limits <- c(30, 6000)
# Match the common Figure 2 annotation zone in transformed axis space.
log_axis_position <- function(fraction) {
  10^(log10(shared_y_limits[1]) + fraction * diff(log10(shared_y_limits)))
}
stat_annotation_y <- log_axis_position(0.97)
stat_bracket_y <- log_axis_position(0.95)
stat_leg_y <- log_axis_position(0.93)
shared_y_breaks <- c(50, 100, 300, 1000, 3000)
panel_height <- 5.8
panel_width <- 3.4

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(input_path))

required_columns <- c(
  "sample_id", "PatientId", "til_source", "status", "tissue_status",
  "MSI_status", "immune_density_per_mm2",
  "epi_neo_tested_to_grid_area_fraction"
)
immune_raw <- read.csv(input_path, check.names = FALSE)
missing_columns <- setdiff(required_columns, names(immune_raw))
if (length(missing_columns)) stop("Missing required columns: ", paste(missing_columns, collapse = ", "))

model_labels <- c(cellvit_pannuke = "CellViT++", hovernext_lizard_large = "Hover-NeXt")

# Retain only successful estimates with more than 15% epithelial/neoplastic
# area so each tested image has adequate tissue coverage.
immune_all <- immune_raw %>%
  mutate(
    coverage_fraction = as.numeric(epi_neo_tested_to_grid_area_fraction),
    immune_density = as.numeric(immune_density_per_mm2),
    included = status == "success" &
      is.finite(coverage_fraction) & coverage_fraction > coverage_cutoff &
      is.finite(immune_density) & immune_density > 0 &
      til_source %in% names(model_labels) &
      tissue_status %in% c("Normal", "Tumor") &
      MSI_status %in% c("MSS", "MSI")
  )

immune_filtered <- immune_all %>%
  filter(included) %>%
  mutate(
    Model = factor(unname(model_labels[til_source]), levels = unname(model_labels)),
    tissue_status = factor(tissue_status, levels = c("Normal", "Tumor")),
    MSI_status = factor(MSI_status, levels = c("MSI", "MSS"))
  )
if (!nrow(immune_filtered)) stop("No rows passed the >15% epithelial/neoplastic coverage cutoff")

# Average duplicate images within patient, model, and tissue before pairing.
# The paired signed-rank tests below therefore use patient as the unit.
patient_tissue_means <- immune_filtered %>%
  group_by(Model, MSI_status, PatientId, tissue_status) %>%
  summarise(immune_density = mean(immune_density), n_images_averaged = n(), .groups = "drop")

paired_wide <- patient_tissue_means %>%
  dplyr::select(Model, MSI_status, PatientId, tissue_status, immune_density) %>%
  pivot_wider(names_from = tissue_status, values_from = immune_density) %>%
  filter(is.finite(Normal), is.finite(Tumor)) %>%
  mutate(fold_change = Tumor / Normal, log2_fold_change = log2(fold_change))

paired_long <- paired_wide %>%
  dplyr::select(Model, MSI_status, PatientId, Normal, Tumor) %>%
  pivot_longer(c(Normal, Tumor), names_to = "tissue_status", values_to = "immune_density") %>%
  mutate(tissue_status = factor(tissue_status, levels = c("Normal", "Tumor"), labels = c("N", "T")))

format_panel_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) formatC(p, format = "e", digits = 1) else formatC(p, format = "fg", digits = 2)
}

paired_stats <- paired_wide %>%
  group_by(Model, MSI_status) %>%
  summarise(
    n_pairs = n(),
    p_value = if (n_pairs > 0) {
      wilcox.test(Tumor, Normal, paired = TRUE, alternative = "two.sided", exact = TRUE)$p.value
    } else NA_real_,
    .groups = "drop"
  ) %>%
  mutate(
    bracket_y = stat_bracket_y,
    bracket_leg_y = stat_leg_y,
    annotation_y = stat_annotation_y,
    test = "Two-sided exact Wilcoxon signed-rank test",
    label = vapply(p_value, format_panel_p, character(1)),
    coverage_cutoff = coverage_cutoff
  )

# Compare tumor-associated change between molecular subtypes on a symmetric
# log2 scale using a two-sided Mann-Whitney U test.
fold_change_stats <- paired_wide %>%
  group_by(Model) %>%
  summarise(
    n_MSS = sum(MSI_status == "MSS"),
    n_MSI = sum(MSI_status == "MSI"),
    p_value = if (n_MSS > 0 && n_MSI > 0) {
      wilcox.test(log2_fold_change ~ MSI_status, paired = FALSE,
                  alternative = "two.sided", exact = TRUE)$p.value
    } else NA_real_,
    .groups = "drop"
  ) %>%
  mutate(
    test = "Two-sided exact Mann-Whitney U test on log2(Tumor/Normal)",
    coverage_cutoff = coverage_cutoff
  )

make_panel <- function(model_name, panel_letter) {
  plot_data <- paired_long %>% filter(Model == model_name)
  stats_data <- paired_stats %>% filter(Model == model_name)

  ggplot(plot_data, aes(tissue_status, immune_density, fill = tissue_status)) +
    geom_line(aes(group = PatientId), color = "grey68", linewidth = 0.35, alpha = 0.80) +
    geom_boxplot(
      width = 0.52, alpha = 1, outlier.shape = NA,
      color = "black", linewidth = 0.75
    ) +
    geom_point(
      position = position_jitter(width = 0.055, height = 0, seed = 1234567),
      color = "black", fill = "black", shape = 21, size = 1.75,
      stroke = 0.2, alpha = 0.92
    ) +
    geom_segment(
      data = stats_data, inherit.aes = FALSE,
      aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y), linewidth = 0.6
    ) +
    geom_segment(
      data = stats_data, inherit.aes = FALSE,
      aes(x = 1, xend = 1, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
    ) +
    geom_segment(
      data = stats_data, inherit.aes = FALSE,
      aes(x = 2, xend = 2, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
    ) +
    geom_text(
      data = stats_data, inherit.aes = FALSE,
      aes(x = 1.5, y = annotation_y, label = label), size = 4.0
    ) +
    facet_wrap(~MSI_status, nrow = 1) +
    scale_fill_manual(values = c("N" = "#F2CCCC", "T" = "#C9EEEE")) +
    scale_y_log10(
      breaks = shared_y_breaks,
      labels = label_number(big.mark = "", accuracy = 1),
      limits = shared_y_limits,
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      tag = panel_letter,
      x = NULL,
      y = expression("Immune density (cells / mm"^2*")")
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      axis.line = element_line(color = "black", linewidth = 0.7),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.text = element_text(color = "black", size = 11),
      axis.title.y = element_text(color = "black", size = 13, margin = margin(r = 7)),
      strip.background = element_rect(fill = "grey85", color = NA),
      strip.text = element_text(color = "black", size = 13, face = "plain"),
      panel.spacing.x = unit(0.14, "lines"),
      plot.tag = element_text(face = "bold", size = 40),
      plot.tag.position = c(0.005, 0.995),
      plot.margin = margin(28, 6, 5, 18)
    )
}

fig2c <- make_panel("CellViT++", "c")
fig2d <- make_panel("Hover-NeXt", "d")
combined <- gridExtra::arrangeGrob(fig2c, fig2d, nrow = 1)

fig2c_path <- file.path(output_root, "Fig2c_CellViT_immune_density_epi_neo_gt15pct.png")
fig2d_path <- file.path(output_root, "Fig2d_HoverNeXt_immune_density_epi_neo_gt15pct.png")
combined_path <- file.path(output_root, "Fig2c_2d_immune_density_epi_neo_gt15pct.png")
stats_path <- file.path(output_root, "Fig2c_2d_immune_density_stats_epi_neo_gt15pct.csv")
patient_path <- file.path(output_root, "Fig2c_2d_patient_means_and_fold_changes_epi_neo_gt15pct.csv")
inclusion_path <- file.path(output_root, "Fig2c_2d_immune_density_inclusion_epi_neo_gt15pct.csv")

# Match the paper's narrow portrait panels while retaining a common scale.
save_plot_pair <- function(png_path, plot, width, height) {
  pdf_path <- sub("\\.png$", ".pdf", png_path)
  ggsave(
    png_path, plot, width = width, height = height, dpi = 300,
    bg = "white", limitsize = FALSE
  )
  ggsave(
    pdf_path, plot, width = width, height = height,
    device = grDevices::pdf, bg = "white", limitsize = FALSE
  )
  c(png = png_path, pdf = pdf_path)
}

fig2c_paths <- save_plot_pair(
  fig2c_path, fig2c, width = panel_width, height = panel_height
)
fig2d_paths <- save_plot_pair(
  fig2d_path, fig2d, width = panel_width, height = panel_height
)
combined_paths <- save_plot_pair(
  combined_path, combined, width = 2 * panel_width, height = panel_height
)

write.csv(
  bind_rows(
    paired_stats %>% transmute(
      Model, Group = as.character(MSI_status), test,
      n_1 = n_pairs, n_2 = n_pairs, p_value, coverage_cutoff
    ),
    fold_change_stats %>% transmute(
      Model, Group = "MSS_vs_MSI_log2_fold_change", test,
      n_1 = n_MSS, n_2 = n_MSI, p_value, coverage_cutoff
    )
  ),
  stats_path, row.names = FALSE, na = ""
)
write.csv(paired_wide, patient_path, row.names = FALSE, na = "")
write.csv(
  immune_all %>% dplyr::select(
    sample_id, PatientId, til_source, tissue_status, MSI_status,
    immune_density_per_mm2, epi_neo_tested_to_grid_area_fraction,
    status, included
  ),
  inclusion_path, row.names = FALSE, na = ""
)

cat("Shared plot scale: log10, limits", paste(shared_y_limits, collapse = "-"),
    "; breaks", paste(shared_y_breaks, collapse = ", "), "\n")
cat("Eligible images:", n_distinct(immune_filtered$sample_id), "of", n_distinct(immune_all$sample_id), "\n")
cat("Paired patients:", n_distinct(paired_wide$PatientId), "\n\n")
print(paired_stats %>% dplyr::select(Model, MSI_status, n_pairs, p_value))
print(fold_change_stats %>% dplyr::select(Model, n_MSS, n_MSI, p_value))
cat(
  "\nSaved:\n",
  paste(
    c(
      fig2c_paths, fig2d_paths, combined_paths,
      stats_path, patient_path, inclusion_path
    ),
    collapse = "\n"
  ),
  "\n"
)

# Explicitly draw the combined grob when this self-contained block is run
# interactively (including an IRkernel/Jupyter session). ggsave() writes files
# but does not itself create an inline notebook display.
if (interactive() || isTRUE(getOption("jupyter.in_kernel"))) {
  grid::grid.newpage()
  grid::grid.draw(combined)
}
