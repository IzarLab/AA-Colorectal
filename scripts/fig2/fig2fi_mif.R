#!/usr/bin/env Rscript
# fig2fi mif
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 40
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
# Generate Figure 2F-I multiplex-immunofluorescence marker-positive cell
# fractions and paired Normal-versus-Tumour tests from the supplied workbook.
#
# Required files (default local paths):
# - <repo>/data/raw/Fig 2F-2I.xlsx
#   Four sheets of patient-level Normal/Tumour percentages: MSI at A5:C24 and
#   MSS at F5:H17 for CD8/CD103, CD8, CD103, and CD19 panels.
#
# Path configuration:
# - Repository root: CRC_REPO_ROOT, otherwise the current working directory.
# - Raw inputs: CRC_INPUT_ROOT, otherwise <repo>/data/raw.
# - Workbook: CRC_FIG2FI_WORKBOOK overrides the complete workbook path.
# - Results: CRC_OUTPUT_ROOT, otherwise <repo>/results/figures.
#
# Outputs:
# - <results>/Fig2f_CD8_CD103_fraction.{png,pdf}
# - <results>/Fig2g_CD8_fraction.{png,pdf}
# - <results>/Fig2h_CD103_fraction.{png,pdf}
# - <results>/Fig2i_CD19_fraction.{png,pdf}
# - <results>/Fig2f_2i_mIF_fractions.{png,pdf}
# - <results>/Fig2f_2i_mIF_paired_wilcoxon.csv
# - <results>/Fig2f_2i_mIF_input_audit.csv
#
# Values are plotted without rescaling. Tests are two-sided exact Wilcoxon
# signed-rank tests paired by patient and stratified by MSI/MSS; replacement
# workbook duplicates are averaged before testing.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
})

project_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
input_root <- Sys.getenv(
  "CRC_INPUT_ROOT",
  unset = file.path(project_root, "data", "raw")
)
input_path <- Sys.getenv(
  "CRC_FIG2FI_WORKBOOK",
  unset = file.path(input_root, "Fig 2F-2I.xlsx")
)
output_root <- Sys.getenv(
  "CRC_OUTPUT_ROOT",
  unset = file.path(project_root, "results", "generated")
)
# Preserve the previously validated publication-style aspect ratio. Statistical
# annotation coordinates are independent of these output dimensions.
panel_width <- 3.4
panel_height <- 5.8
combined_width <- 4 * panel_width
combined_height <- panel_height

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(input_path))

panel_spec <- data.frame(
  panel = c("2F", "2G", "2H", "2I"),
  tag = c("f", "g", "h", "i"),
  sheet = c("2f (CD8, CD103)", "2g (CD8)", "2h CD103", "2i CD19"),
  marker = c(
    "CD8 and/or CD103",
    "CD8",
    "CD103",
    "CD19"
  ),
  y_label = c(
    "Fraction of cells CD8+ and/or CD103+",
    "Fraction of cells CD8+",
    "Fraction of cells CD103+",
    "Fraction of cells CD19+"
  ),
  output = c(
    "Fig2f_CD8_CD103_fraction.png",
    "Fig2g_CD8_fraction.png",
    "Fig2h_CD103_fraction.png",
    "Fig2i_CD19_fraction.png"
  ),
  stringsAsFactors = FALSE
)

read_workbook_group <- function(sheet, range, subtype) {
  value <- readxl::read_excel(
    input_path,
    sheet = sheet,
    range = range,
    col_names = c("Patient", "Normal", "Tumour"),
    col_types = c("text", "numeric", "numeric")
  )
  value %>%
    filter(!is.na(Patient), is.finite(Normal), is.finite(Tumour)) %>%
    mutate(
      Patient = as.character(Patient),
      Subtype = subtype
    )
}

read_panel <- function(panel, sheet, marker) {
  bind_rows(
    read_workbook_group(sheet, "A5:C24", "MSI"),
    read_workbook_group(sheet, "F5:H17", "MSS")
  ) %>%
    mutate(panel = panel, marker = marker)
}

# Extract the fixed workbook ranges, then average any replacement-workbook
# duplicates so every subtype/patient contributes one paired observation.
panel_wide <- bind_rows(lapply(seq_len(nrow(panel_spec)), function(i) {
  read_panel(
    panel_spec$panel[i],
    panel_spec$sheet[i],
    panel_spec$marker[i]
  )
})) %>%
  group_by(panel, marker, Subtype, Patient) %>%
  summarise(
    Normal = mean(Normal),
    Tumour = mean(Tumour),
    rows_averaged = n(),
    .groups = "drop"
  ) %>%
  mutate(
    Subtype = factor(Subtype, levels = c("MSI", "MSS"))
  )

stopifnot(
  !anyDuplicated(panel_wide[c("panel", "Subtype", "Patient")]),
  all(panel_wide$Normal > 0),
  all(panel_wide$Tumour > 0)
)

panel_long <- panel_wide %>%
  pivot_longer(
    c(Normal, Tumour),
    names_to = "Tissue",
    values_to = "Fraction"
  ) %>%
  mutate(
    Tissue = factor(Tissue, levels = c("Normal", "Tumour"),
                    labels = c("N", "T"))
  )

format_panel_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.01) {
    formatC(p, format = "fg", digits = 2)
  } else {
    formatC(p, format = "f", digits = 2)
  }
}

# Test Normal versus Tumour separately within MSI and MSS using patient as
# the pairing unit, exactly as specified for these panels.
paired_stats <- panel_wide %>%
  group_by(panel, marker, Subtype) %>%
  summarise(
    n_pairs = n(),
    normal_median = median(Normal),
    tumour_median = median(Tumour),
    p_value = wilcox.test(
      Tumour,
      Normal,
      paired = TRUE,
      alternative = "two.sided",
      exact = TRUE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_label = vapply(p_value, format_panel_p, character(1)),
    test = "Two-sided exact Wilcoxon signed-rank test",
    pairing_unit = "Patient",
    input_unit = "Workbook percentage; plotted without rescaling"
  )

shared_y_limits <- c(0.0015, 300)
# Match the common Figure 2 annotation zone in transformed axis space.
log_axis_position <- function(fraction) {
  10^(log10(shared_y_limits[1]) + fraction * diff(log10(shared_y_limits)))
}
stat_annotation_y <- log_axis_position(0.97)
stat_bracket_y <- log_axis_position(0.95)
stat_leg_y <- log_axis_position(0.93)
shared_y_breaks <- c(0.01, 0.1, 1, 10, 100)

make_panel <- function(panel_id) {
  spec <- panel_spec[panel_spec$panel == panel_id, , drop = FALSE]
  plot_data <- panel_long %>% filter(panel == panel_id)
  stats_data <- paired_stats %>%
    filter(panel == panel_id) %>%
    mutate(
      bracket_y = stat_bracket_y,
      bracket_leg_y = stat_leg_y,
      annotation_y = stat_annotation_y
    )

  ggplot(plot_data, aes(Tissue, Fraction, fill = Tissue)) +
    geom_line(
      aes(group = Patient),
      color = "grey68",
      linewidth = 0.35,
      alpha = 0.80
    ) +
    geom_boxplot(
      width = 0.52,
      outlier.shape = NA,
      color = "black",
      linewidth = 0.75,
      alpha = 1
    ) +
    geom_point(
      position = position_jitter(width = 0.055, height = 0, seed = 1234567),
      color = "black",
      fill = "black",
      shape = 21,
      size = 1.75,
      stroke = 0.2,
      alpha = 0.92
    ) +
    geom_segment(
      data = stats_data,
      inherit.aes = FALSE,
      aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
      linewidth = 0.6
    ) +
    geom_segment(
      data = stats_data,
      inherit.aes = FALSE,
      aes(x = 1, xend = 1, y = bracket_y, yend = bracket_leg_y),
      linewidth = 0.6
    ) +
    geom_segment(
      data = stats_data,
      inherit.aes = FALSE,
      aes(x = 2, xend = 2, y = bracket_y, yend = bracket_leg_y),
      linewidth = 0.6
    ) +
    geom_text(
      data = stats_data,
      inherit.aes = FALSE,
      aes(x = 1.5, y = annotation_y, label = p_label),
      size = 4.0
    ) +
    facet_wrap(~Subtype, nrow = 1) +
    scale_fill_manual(values = c("N" = "#F2CCCC", "T" = "#C9EEEE")) +
    scale_y_log10(
      limits = shared_y_limits,
      breaks = shared_y_breaks,
      labels = function(x) format(x, scientific = TRUE, digits = 1),
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(clip = "off") +
    labs(
      tag = spec$tag,
      x = NULL,
      y = spec$y_label
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      axis.line = element_line(color = "black", linewidth = 0.7),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.text = element_text(color = "black", size = 11),
      axis.title.y = element_text(
        color = "black",
        size = 13,
        margin = margin(r = 7)
      ),
      strip.background = element_rect(fill = "grey85", color = NA),
      strip.text = element_text(color = "black", face = "plain", size = 13),
      panel.spacing.x = grid::unit(0.14, "lines"),
      plot.tag = element_text(color = "black", face = "bold", size = 40),
      plot.tag.position = c(0.005, 0.995),
      plot.margin = margin(28, 6, 5, 18)
    )
}

panel_plots <- setNames(
  lapply(panel_spec$panel, make_panel),
  panel_spec$panel
)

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

panel_output_paths <- character()
for (i in seq_len(nrow(panel_spec))) {
  panel_output_paths <- c(
    panel_output_paths,
    save_plot_pair(
      file.path(output_root, panel_spec$output[i]),
      panel_plots[[panel_spec$panel[i]]],
      width = panel_width,
      height = panel_height
    )
  )
}

combined_plot <- gridExtra::arrangeGrob(grobs = panel_plots, nrow = 1)
combined_path <- file.path(output_root, "Fig2f_2i_mIF_fractions.png")
combined_paths <- save_plot_pair(
  combined_path,
  combined_plot,
  width = combined_width,
  height = combined_height
)

stats_path <- file.path(output_root, "Fig2f_2i_mIF_paired_wilcoxon.csv")
audit_path <- file.path(output_root, "Fig2f_2i_mIF_input_audit.csv")

write.csv(paired_stats, stats_path, row.names = FALSE, na = "")
write.csv(
  panel_wide %>%
    group_by(panel, marker, Subtype) %>%
    summarise(
      n_pairs = n(),
      duplicate_patient_tissue_rows_averaged =
        sum(rows_averaged > 1),
      minimum_value = min(c(Normal, Tumour)),
      maximum_value = max(c(Normal, Tumour)),
      .groups = "drop"
    ),
  audit_path,
  row.names = FALSE,
  na = ""
)

cat(
  "Figure 2F-I workbook:", normalizePath(input_path), "\n",
  "Shared log10 scale:", paste(shared_y_limits, collapse = " to "), "\n\n"
)
print(
  paired_stats %>%
    dplyr::select(
      panel, marker, Subtype, n_pairs, p_value, p_label
    )
)
cat(
  "\nThis workbook represents a different sample set from the publication; ",
  "the plots report its computed values.\n",
  "Saved:\n",
  paste(
    c(
      panel_output_paths,
      combined_paths,
      stats_path,
      audit_path
    ),
    collapse = "\n"
  ),
  "\n"
)

# Display the PNG generated by this cell directly in Jupyter so the notebook uses the
# same 13.6 x 5.8 aspect ratio as the saved publication output. Drawing the
# grob on IRkernel directly would instead use its default square device.
if (isTRUE(getOption("jupyter.in_kernel"))) {
  IRdisplay::display_png(file = unname(combined_paths["png"]))
} else if (interactive()) {
  grid::grid.newpage()
  grid::grid.draw(combined_plot)
}
