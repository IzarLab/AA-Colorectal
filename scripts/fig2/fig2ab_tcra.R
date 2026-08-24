#!/usr/bin/env Rscript
# fig2ab tcra
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 36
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

# Figure 2A-B: TCRA analysis using unadjusted values.
#
# Historical provenance and implementation decision:
# - full_files/CRC_AA/05_TCR_analysis.R, lines 7-16 and 46-97.
# - Script 05 supplies the colon/paired/subtype cohort structure, but its
#   adjusted-first values and one-sided tests do not reproduce the published
#   Panel 2A annotations with the delivered files.
# - Both panels use TCRA_unadjusted so their measurement scale is consistent.
# - Panel 2A uses two-sided unpaired Wilcoxon rank-sum tests across subtypes.
# - Panel 2B averages duplicate samples within patient/tissue and uses a
#   two-sided paired Wilcoxon signed-rank test on complete T/N pairs.
#
# Required files (default local paths):
# - <repo>/data/raw/TCRA_unadjusted
#   Required columns: sample and TCRA.tcell.fraction.
# - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV.maf
#   Exact Script 05 input checkpoint supplying cohort and subtype annotations.
#
# Analysis policy:
# - Keep every eligible paired colon sample; no barcode-specific exclusions.
# - Panel 2A: two-sided unpaired Wilcoxon rank-sum, exact = FALSE.
# - Panel 2B: two-sided paired Wilcoxon signed-rank, exact = FALSE.
# - Patient lines in Panel 2B show the same pairs used by the test.
# - Styling changes do not affect the analysis or statistics.
#
# Path configuration:
# - Repository root: CRC_REPO_ROOT, otherwise the current working directory.
# - Raw inputs: CRC_INPUT_ROOT, otherwise <repo>/data/raw.
# - Checkpoints: CRC_CHECKPOINT_ROOT, otherwise <repo>/data/checkpoints.
# - Results: CRC_OUTPUT_ROOT, otherwise <repo>/results/generated.
#
# Outputs:
# - <results>/Fig2a_TCRA_by_subtype.{png,pdf}
# - <results>/Fig2b_TCRA_by_tissue.{png,pdf}
# - <results>/Fig2a_2b_TCRA.{png,pdf}
# - <results>/Fig2a_2b_TCRA_two_sided_tests.csv
# - <results>/Fig2a_2b_TCRA_unadjusted_input_audit.csv
# - <results>/Fig2a_2b_TCRA_plot_data.csv
# - <results>/Fig2b_TCRA_paired_patient_data.csv

suppressPackageStartupMessages({
  library(maftools)
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
})

project_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(project_root, "data", "raw"))
tcra_unadjusted_path <- Sys.getenv(
  "CRC_TCRA_UNADJUSTED",
  unset = file.path(input_root, "TCRA_unadjusted")
)
checkpoint_root <- Sys.getenv(
  "CRC_CHECKPOINT_ROOT",
  unset = file.path(project_root, "data", "checkpoints")
)
maf_path <- file.path(
  checkpoint_root,
  "annotated_merged_wsigCNV_wsigSNV.maf"
)
output_root <- Sys.getenv(
  "CRC_OUTPUT_ROOT",
  unset = file.path(project_root, "results", "generated")
)

shared_y_limits <- c(0, 0.72)
# Use a common annotation zone across Figure 2: p-value at 97%, bracket
# at 95%, and bracket-leg endpoint at 93% of the displayed y-axis.
linear_axis_position <- function(fraction) {
  shared_y_limits[1] + fraction * diff(shared_y_limits)
}
stat_annotation_top <- linear_axis_position(0.97)
stat_bracket_top <- linear_axis_position(0.95)
stat_leg_top <- linear_axis_position(0.93)
# Panel 2A has two comparisons per facet, so its second comparison uses
# one consistently lower annotation row.
stat_annotation_secondary <- linear_axis_position(0.90)
stat_bracket_secondary <- linear_axis_position(0.88)
stat_leg_secondary <- linear_axis_position(0.86)
shared_y_breaks <- c(0, 0.2, 0.4, 0.6)
panel_height <- 6.2
panel_a_width <- 4.0
panel_b_width <- 4.6

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(tcra_unadjusted_path), file.exists(maf_path))

maf_all <- readRDS(maf_path)
stopifnot(methods::is(maf_all, "MAF"))
clinical_input <- as.data.frame(maf_all@clinical.data)

required_clinical <- c(
  "Tumor_Sample_Barcode", "PatientId", "SurgicalSite", "paired",
  "Class", "msin", "poleP286RL", "poleV411L"
)
missing_clinical <- setdiff(required_clinical, names(clinical_input))
if (length(missing_clinical)) {
  stop("Missing clinical columns: ", paste(missing_clinical, collapse = ", "))
}

# Construct the Script-05 patient-level subtype field at the point where the
# archived workflow creates it: MSI first, then POLE (POLE takes precedence).
msi_patients <- unique(as.character(clinical_input$PatientId[
  as.numeric(clinical_input$msin) == 1
]))
pole_patients <- unique(as.character(clinical_input$PatientId[
  clinical_input$poleP286RL == "P286R" |
    clinical_input$poleV411L == "V411L"
]))
clinical_input$type_pats <- "MSS"
clinical_input$type_pats[
  as.character(clinical_input$PatientId) %in% msi_patients
] <- "MSI"
clinical_input$type_pats[
  as.character(clinical_input$PatientId) %in% pole_patients
] <- "POLE"

# Read the unadjusted archived workflow table by explicit column name. The first
# CSV column is only a serialized row counter; `sample` is the biological key.
tcra_unadjusted_raw <- read.csv(
  tcra_unadjusted_path, check.names = FALSE, stringsAsFactors = FALSE, row.names = 1
)
required_tcra <- c("sample", "TCRA.tcell.fraction")
missing_tcra <- setdiff(required_tcra, names(tcra_unadjusted_raw))
if (length(missing_tcra)) {
  stop("Missing TCRA_unadjusted columns: ", paste(missing_tcra, collapse = ", "))
}

tcra_unadjusted <- tcra_unadjusted_raw %>%
  dplyr::transmute(
    input_row = dplyr::row_number(),
    Tumor_Sample_Barcode = trimws(as.character(sample)),
    TCRA = as.numeric(`TCRA.tcell.fraction`)
  )
stopifnot(
  nrow(tcra_unadjusted) > 0L,
  !anyDuplicated(tcra_unadjusted$Tumor_Sample_Barcode),
  all(nzchar(tcra_unadjusted$Tumor_Sample_Barcode)),
  all(is.finite(tcra_unadjusted$TCRA))
)

clinical_for_join <- clinical_input %>%
  dplyr::transmute(
    clinical_row = dplyr::row_number(),
    Tumor_Sample_Barcode = as.character(Tumor_Sample_Barcode),
    PatientId = as.character(PatientId),
    SurgicalSite = as.character(SurgicalSite),
    paired_value = as.character(paired),
    Class = as.character(Class),
    type_pats = as.character(type_pats)
  )
stopifnot(!anyDuplicated(clinical_for_join$Tumor_Sample_Barcode))

# Preserve every TCRA_unadjusted row in the audit. Rows outside the clinical
# cohort remain visible with an explicit exclusion reason rather than being
# silently removed.
input_audit <- tcra_unadjusted %>%
  dplyr::left_join(clinical_for_join, by = "Tumor_Sample_Barcode") %>%
  dplyr::mutate(
    matched_clinical = !is.na(clinical_row),
    source_colon = matched_clinical & tolower(SurgicalSite) == "colon",
    source_paired = matched_clinical & paired_value == "1",
    valid_class = matched_clinical & Class %in% c("N", "T"),
    valid_subtype = matched_clinical & type_pats %in% c("MSI", "MSS", "POLE"),
    included = source_colon & source_paired & valid_class & valid_subtype,
    inclusion_reason = dplyr::case_when(
      included ~ "Included in Figure 2 analysis cohort",
      !matched_clinical ~ "No row in delivered colon clinical checkpoint",
      !source_colon ~ "Outside colon analysis cohort",
      !source_paired ~ "Outside paired analysis cohort",
      !valid_class ~ "Class is not N or T",
      !valid_subtype ~ "Molecular subtype is not MSI, MSS, or POLE",
      TRUE ~ "Outside Figure 2 analysis cohort"
    ),
    manual_exclusion = FALSE
  )

eligible_clinical <- clinical_for_join %>%
  dplyr::filter(
    tolower(SurgicalSite) == "colon",
    paired_value == "1",
    Class %in% c("N", "T"),
    type_pats %in% c("MSI", "MSS", "POLE")
  )
missing_eligible_tcra <- dplyr::anti_join(
  eligible_clinical,
  tcra_unadjusted,
  by = "Tumor_Sample_Barcode"
)
if (nrow(missing_eligible_tcra)) {
  stop(
    "TCRA_unadjusted is missing ", nrow(missing_eligible_tcra),
    " eligible clinical samples"
  )
}

tcra_data <- input_audit %>%
  dplyr::filter(included) %>%
  dplyr::mutate(
    Class = factor(Class, levels = c("N", "T")),
    type_pats = factor(type_pats, levels = c("MSI", "MSS", "POLE"))
  )

stopifnot(
  nrow(tcra_data) == nrow(eligible_clinical),
  !anyDuplicated(tcra_data$Tumor_Sample_Barcode),
  all(is.finite(tcra_data$TCRA)),
  !any(tcra_data$manual_exclusion)
)

# Panel 2B uses patient as the pairing unit. If more than one sample exists
# for a patient/tissue group, average those measurements before testing.
panel_b_patient_data <- tcra_data %>%
  dplyr::group_by(PatientId, type_pats, Class) %>%
  dplyr::summarise(
    TCRA = mean(TCRA),
    samples_collapsed = dplyr::n(),
    .groups = "drop"
  )
complete_pair_ids <- panel_b_patient_data %>%
  dplyr::count(PatientId, type_pats, name = "tissue_groups") %>%
  dplyr::filter(tissue_groups == 2L)
panel_b_data <- panel_b_patient_data %>%
  dplyr::semi_join(complete_pair_ids, by = c("PatientId", "type_pats")) %>%
  dplyr::mutate(
    Class = factor(Class, levels = c("N", "T")),
    type_pats = factor(type_pats, levels = c("MSI", "MSS", "POLE"))
  )

stopifnot(all(table(panel_b_data$PatientId) == 2L))

uniform_rank_sum <- function(x, y) {
  suppressWarnings(wilcox.test(
    x, y,
    paired = FALSE,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE
  ))
}

paired_signed_rank <- function(tumor, normal) {
  suppressWarnings(wilcox.test(
    tumor, normal,
    paired = TRUE,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE
  ))
}

format_panel_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 0.001) {
    trimws(formatC(p, format = "e", digits = 1))
  } else {
    format(signif(p, 2), scientific = FALSE, trim = TRUE)
  }
}

# Panel A compares molecular subtypes separately within normal and tumor tissue.
panel_a_comparisons <- data.frame(
  Class = factor(rep(c("N", "T"), each = 2), levels = c("N", "T")),
  group1 = rep(c("MSS", "MSS"), 2),
  group2 = rep(c("MSI", "POLE"), 2),
  x1 = rep(c(1, 2), 2),
  x2 = rep(c(2, 3), 2),
  bracket_y = rep(c(stat_bracket_secondary, stat_bracket_top), 2),
  bracket_leg_y = rep(c(stat_leg_secondary, stat_leg_top), 2),
  annotation_y = rep(c(stat_annotation_secondary, stat_annotation_top), 2),
  stringsAsFactors = FALSE
)

panel_a_stats <- dplyr::bind_rows(lapply(seq_len(nrow(panel_a_comparisons)), function(i) {
  comparison <- panel_a_comparisons[i, , drop = FALSE]
  stratum <- tcra_data %>% dplyr::filter(Class == comparison$Class)
  x <- stratum$TCRA[stratum$type_pats == comparison$group1]
  y <- stratum$TCRA[stratum$type_pats == comparison$group2]
  result <- uniform_rank_sum(x, y)
  comparison %>%
    dplyr::mutate(
      n_group1 = length(x),
      n_group2 = length(y),
      statistic_W = unname(result$statistic),
      p_value = result$p.value,
      label = format_panel_p(result$p.value)
    )
}))

# Panel B compares paired patient-level normal and tumor values within subtype.
panel_b_stats <- dplyr::bind_rows(lapply(levels(panel_b_data$type_pats), function(subtype) {
  stratum <- panel_b_data %>% dplyr::filter(type_pats == subtype)
  normal <- stratum %>% dplyr::filter(Class == "N") %>% dplyr::arrange(PatientId)
  tumor <- stratum %>% dplyr::filter(Class == "T") %>% dplyr::arrange(PatientId)
  stopifnot(identical(normal$PatientId, tumor$PatientId))
  result <- paired_signed_rank(tumor$TCRA, normal$TCRA)
  differences <- tumor$TCRA - normal$TCRA
  data.frame(
    type_pats = factor(subtype, levels = levels(panel_b_data$type_pats)),
    n_pairs = nrow(tumor),
    statistic_V = unname(result$statistic),
    p_value = result$p.value,
    median_tumor_minus_normal = median(differences),
    mean_tumor_minus_normal = mean(differences),
    x1 = 1,
    x2 = 2,
    bracket_y = stat_bracket_top,
    bracket_leg_y = stat_leg_top,
    annotation_y = stat_annotation_top,
    label = format_panel_p(result$p.value)
  )
}))

common_theme <- theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    axis.text = element_text(color = "black", size = 11),
    axis.title.y = element_text(color = "black", size = 13, margin = margin(r = 7)),
    strip.background = element_rect(fill = "grey85", color = NA),
    strip.text = element_text(color = "black", size = 13, face = "plain"),
    panel.spacing.x = grid::unit(0.08, "lines"),
    plot.tag = element_text(face = "bold", size = 40),
    plot.tag.position = c(0.005, 0.995),
    plot.margin = margin(15, 5, 5, 15)
  )

fig2a <- ggplot(tcra_data, aes(type_pats, TCRA, fill = type_pats)) +
  geom_boxplot(
    width = 0.52, outlier.shape = NA,
    color = "black", linewidth = 0.75
  ) +
  geom_point(
    position = position_jitter(width = 0.055, height = 0, seed = 1234567),
    color = "black", fill = "black", shape = 21,
    size = 1.75, stroke = 0.2, alpha = 0.92
  ) +
  geom_segment(
    data = panel_a_stats, inherit.aes = FALSE,
    aes(x = x1, xend = x2, y = bracket_y, yend = bracket_y), linewidth = 0.6
  ) +
  geom_segment(
    data = panel_a_stats, inherit.aes = FALSE,
    aes(x = x1, xend = x1, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
  ) +
  geom_segment(
    data = panel_a_stats, inherit.aes = FALSE,
    aes(x = x2, xend = x2, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
  ) +
  geom_text(
    data = panel_a_stats, inherit.aes = FALSE,
    aes(x = (x1 + x2) / 2, y = annotation_y, label = label), size = 4.0
  ) +
  facet_wrap(~Class, nrow = 1) +
  scale_fill_manual(values = c(
    "MSI" = "#F2CCCC", "MSS" = "#CDE8D1", "POLE" = "#CCDDF0"
  )) +
  scale_y_continuous(
    limits = shared_y_limits,
    breaks = shared_y_breaks,
    expand = expansion(mult = c(0, 0))
  ) +
  labs(tag = "a", x = NULL, y = "TCRA T cell fraction") +
  common_theme

fig2b <- ggplot(panel_b_data, aes(Class, TCRA, fill = Class)) +
  geom_line(
    aes(group = PatientId),
    color = "grey68", linewidth = 0.35, alpha = 0.80
  ) +
  geom_boxplot(
    width = 0.52, outlier.shape = NA,
    color = "black", linewidth = 0.75
  ) +
  geom_point(
    position = position_jitter(width = 0.055, height = 0, seed = 1234567),
    color = "black", fill = "black", shape = 21,
    size = 1.75, stroke = 0.2, alpha = 0.92
  ) +
  geom_segment(
    data = panel_b_stats, inherit.aes = FALSE,
    aes(x = x1, xend = x2, y = bracket_y, yend = bracket_y), linewidth = 0.6
  ) +
  geom_segment(
    data = panel_b_stats, inherit.aes = FALSE,
    aes(x = x1, xend = x1, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
  ) +
  geom_segment(
    data = panel_b_stats, inherit.aes = FALSE,
    aes(x = x2, xend = x2, y = bracket_y, yend = bracket_leg_y), linewidth = 0.6
  ) +
  geom_text(
    data = panel_b_stats, inherit.aes = FALSE,
    aes(x = 1.5, y = annotation_y, label = label), size = 4.0
  ) +
  facet_wrap(~type_pats, nrow = 1) +
  scale_fill_manual(values = c("N" = "#F2CCCC", "T" = "#C9EEEE")) +
  scale_y_continuous(
    limits = shared_y_limits,
    breaks = shared_y_breaks,
    expand = expansion(mult = c(0, 0))
  ) +
  labs(tag = "b", x = NULL, y = "TCRA T cell fraction") +
  common_theme

combined <- gridExtra::arrangeGrob(
  fig2a, fig2b, nrow = 1, widths = c(panel_a_width, panel_b_width)
)

fig2a_path <- file.path(output_root, "Fig2a_TCRA_by_subtype.png")
fig2b_path <- file.path(output_root, "Fig2b_TCRA_by_tissue.png")
combined_path <- file.path(output_root, "Fig2a_2b_TCRA.png")
stats_path <- file.path(output_root, "Fig2a_2b_TCRA_two_sided_tests.csv")
input_audit_path <- file.path(
  output_root, "Fig2a_2b_TCRA_unadjusted_input_audit.csv"
)
plot_data_path <- file.path(output_root, "Fig2a_2b_TCRA_plot_data.csv")
panel_b_data_path <- file.path(output_root, "Fig2b_TCRA_paired_patient_data.csv")

save_plot_pair <- function(png_path, plot, width, height) {
  pdf_path <- sub("\\.png$", ".pdf", png_path)
  ggsave(
    png_path, plot, width = width, height = height,
    dpi = 300, bg = "white", limitsize = FALSE
  )
  ggsave(
    pdf_path, plot, width = width, height = height,
    device = grDevices::pdf, bg = "white", limitsize = FALSE
  )
  c(png = png_path, pdf = pdf_path)
}

fig2a_paths <- save_plot_pair(
  fig2a_path, fig2a, width = panel_a_width, height = panel_height
)
fig2b_paths <- save_plot_pair(
  fig2b_path, fig2b, width = panel_b_width, height = panel_height
)
combined_paths <- save_plot_pair(
  combined_path, combined,
  width = panel_a_width + panel_b_width, height = panel_height
)

panel_a_test_name <- paste(
  "Two-sided unpaired Wilcoxon rank-sum test;",
  "asymptotic with continuity correction"
)
panel_b_test_name <- paste(
  "Two-sided paired Wilcoxon signed-rank test;",
  "patient pairing with duplicate samples averaged within tissue"
)
write.csv(
  dplyr::bind_rows(
    panel_a_stats %>% dplyr::transmute(
      Panel = "2A",
      Stratum = as.character(Class),
      Comparison = paste(group1, group2, sep = "_vs_"),
      n_group1,
      n_group2,
      n_pairs = NA_integer_,
      statistic = statistic_W,
      p_value,
      median_tumor_minus_normal = NA_real_,
      mean_tumor_minus_normal = NA_real_,
      label,
      test = panel_a_test_name,
      paired = FALSE
    ),
    panel_b_stats %>% dplyr::transmute(
      Panel = "2B",
      Stratum = as.character(type_pats),
      Comparison = "T_vs_N",
      n_group1 = n_pairs,
      n_group2 = n_pairs,
      n_pairs,
      statistic = statistic_V,
      p_value,
      median_tumor_minus_normal,
      mean_tumor_minus_normal,
      label,
      test = panel_b_test_name,
      paired = TRUE
    )
  ) %>%
    dplyr::mutate(
      alternative = "two.sided",
      exact = FALSE,
      continuity_correction = TRUE,
      TCRA_input = "TCRA_unadjusted",
      metadata_checkpoint = basename(maf_path),
      manual_exclusions = 0L
    ),
  stats_path,
  row.names = FALSE,
  na = ""
)
write.csv(
  input_audit %>% dplyr::mutate(metadata_checkpoint = basename(maf_path)),
  input_audit_path, row.names = FALSE, na = ""
)
write.csv(
  tcra_data %>%
    dplyr::select(
      Tumor_Sample_Barcode, PatientId, Class, type_pats, TCRA,
      input_row, manual_exclusion
    ) %>%
    dplyr::mutate(metadata_checkpoint = basename(maf_path)),
  plot_data_path,
  row.names = FALSE,
  na = ""
)

write.csv(
  panel_b_data %>%
    dplyr::arrange(type_pats, PatientId, Class) %>%
    dplyr::mutate(metadata_checkpoint = basename(maf_path)),
  panel_b_data_path,
  row.names = FALSE,
  na = ""
)

cat(
  "TCRA input:", normalizePath(tcra_unadjusted_path), "\n",
  "Metadata checkpoint:", normalizePath(maf_path), "\n",
  "Panel 2A test:", panel_a_test_name, "
",
  "Panel 2B test:", panel_b_test_name, "
",
  "Manual exclusions: 0", "\n",
  "Retained Figure 2 analysis samples:", nrow(tcra_data), "of",
  nrow(tcra_unadjusted), "TCRA_unadjusted rows", "\n",
  "Rows outside the delivered colon checkpoint/cohort:",
  sum(!input_audit$included), "\n\n"
)
print(table(tcra_data$Class, tcra_data$type_pats))
cat("\nPanel 2A tests:\n")
print(panel_a_stats %>% dplyr::select(Class, group1, group2, n_group1, n_group2, p_value, label))
cat("\nPanel 2B tests:\n")
print(panel_b_stats %>% dplyr::select(type_pats, n_pairs, p_value, median_tumor_minus_normal, label))
cat(
  "\nSaved:\n",
  paste(
    c(
      fig2a_paths, fig2b_paths, combined_paths,
      stats_path, input_audit_path, plot_data_path, panel_b_data_path
    ),
    collapse = "\n"
  ),
  "\n"
)

# Display the combined panel when this self-contained block runs in Jupyter.
if (interactive() || isTRUE(getOption("jupyter.in_kernel"))) {
  grid::grid.newpage()
  grid::grid.draw(combined)
}
