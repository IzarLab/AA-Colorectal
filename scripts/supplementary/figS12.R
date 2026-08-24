#!/usr/bin/env Rscript
# figS12
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 69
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
  # ---- Figure S12 ----
  # Historical source (not executed): historical_scripts/03_CNV_analysis.R lines 11-64.
  #
  # Rebuild the publication panel from matched cnv_agg_batch segments only.
  # Script 03 uses 2 * exp(log2). Although the column is named log2, the supplied
  # rounded cn values support natural-log inversion; this is audited below.
  # The paper branch remains specimen-level and includes every site, exactly as
  # Script 03. No patient averaging or colon-only substitution is applied. Raw
  # and BH-adjusted two-sided Wilcoxon results are both shown.
  
  suppressPackageStartupMessages(library(CINSignatureQuantification))
  
  s12_source_maf <- read_panel_checkpoint(
    "annotated_merged.maf", "Figure S12 source metadata"
  )
  s12_clinical <- data.frame(
    s12_source_maf@clinical.data,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  s12_clinical$pks_reads <- suppressWarnings(
    as.numeric(as.character(s12_clinical$pks_reads))
  )
  s12_clinical$pks_reads_presence <- as.integer(s12_clinical$pks_reads > 0)
  
  s12_segments <- data.table::fread(file.path(INPUT_ROOT, "cnv_agg_batch"))
  required_s12_fields <- c(
    "chromosome", "start", "end", "log2", "cn", "probes",
    "Tumor_Sample_Barcode"
  )
  stopifnot(all(required_s12_fields %in% names(s12_segments)))
  s12_raw_segment_count <- nrow(s12_segments)
  s12_raw_sample_count <- data.table::uniqueN(s12_segments$Tumor_Sample_Barcode)
  s12_segments <- s12_segments[
    probes > 20 & is.finite(as.numeric(log2)) & !is.na(Tumor_Sample_Barcode)
  ]
  s12_segments[, segVal_exp := 2 * exp(as.numeric(log2))]
  s12_segments[, segVal_base2 := 2^(as.numeric(log2) + 1)]
  
  # Validate the archived workflow transform against the supplied rounded absolute CN.
  cn_ok <- is.finite(as.numeric(s12_segments$cn))
  cn_target <- as.numeric(s12_segments$cn[cn_ok])
  s12_transform_audit <- data.frame(
    transformation = c("2 * exp(stored value)", "2^(stored value + 1)"),
    role = c("publication analysis", "sensitivity interpretation"),
    n_segments = sum(cn_ok),
    median_absolute_error_vs_rounded_cn = c(
      median(abs(s12_segments$segVal_exp[cn_ok] - cn_target)),
      median(abs(s12_segments$segVal_base2[cn_ok] - cn_target))
    ),
    proportion_within_half_copy = c(
      mean(abs(s12_segments$segVal_exp[cn_ok] - cn_target) <= 0.5),
      mean(abs(s12_segments$segVal_base2[cn_ok] - cn_target) <= 0.5)
    )
  )
  stopifnot(
    s12_transform_audit$median_absolute_error_vs_rounded_cn[1] <
      s12_transform_audit$median_absolute_error_vs_rounded_cn[2],
    s12_transform_audit$proportion_within_half_copy[1] >
      s12_transform_audit$proportion_within_half_copy[2]
  )
  write.csv(
    s12_transform_audit,
    file.path(OUTPUT_ROOT, "FigS12_segment_transformation_audit.csv"),
    row.names = FALSE
  )
  
  # Preserve the archived workflow chromosome representation. Package 1.2.0 detects
  # and removes the chr prefix internally; a direct audit produced identical
  # activities with and without it (maximum absolute difference = 0).
  s12_cin_input <- data.frame(
    chromosome = as.character(s12_segments$chromosome),
    start = s12_segments$start,
    end = s12_segments$end,
    segVal = s12_segments$segVal_exp,
    sample = s12_segments$Tumor_Sample_Barcode
  )
  s12_activity <-
    CINSignatureQuantification::quantifyCNSignatures(
      s12_cin_input
    )@activities$scaledAct3
  cx_columns <- paste0("CX", 1:17)
  stopifnot(identical(colnames(s12_activity), cx_columns))
  
  # Make every package or metadata exclusion visible at the sample level.
  s12_profile_audit <- data.frame(
    Tumor_Sample_Barcode = sort(unique(s12_segments$Tumor_Sample_Barcode)),
    stringsAsFactors = FALSE
  )
  s12_profile_audit$n_segments_probes_gt20 <- as.integer(table(
    s12_segments$Tumor_Sample_Barcode
  )[s12_profile_audit$Tumor_Sample_Barcode])
  s12_profile_audit$signature_computed <-
    s12_profile_audit$Tumor_Sample_Barcode %in% rownames(s12_activity)
  s12_profile_audit$metadata_available <-
    s12_profile_audit$Tumor_Sample_Barcode %in% s12_clinical$Tumor_Sample_Barcode
  s12_profile_audit$pks_available <- !is.na(s12_clinical$pks_reads[
    match(
      s12_profile_audit$Tumor_Sample_Barcode,
      s12_clinical$Tumor_Sample_Barcode
    )
  ])
  s12_profile_audit$included <- with(
    s12_profile_audit,
    signature_computed & metadata_available & pks_available
  )
  s12_profile_audit$exclusion_reason <- ifelse(
    !s12_profile_audit$signature_computed,
    "CINSignatureQuantification: insufficient segments for features",
    ifelse(
      !s12_profile_audit$metadata_available,
      "sample absent from annotated_merged.maf metadata",
      ifelse(!s12_profile_audit$pks_available, "pks_reads unavailable", "included")
    )
  )
  write.csv(
    s12_profile_audit,
    file.path(OUTPUT_ROOT, "FigS12_profile_inclusion_audit.csv"),
    row.names = FALSE
  )
  
  # Inner matching below is equivalent to the complete rows produced by the
  # archived workflow's all=TRUE merge, while making the four metadata misses explicit.
  activity_metadata_index <- match(
    rownames(s12_activity), s12_clinical$Tumor_Sample_Barcode
  )
  activity_has_metadata <- !is.na(activity_metadata_index)
  s12_activity_matched <- s12_activity[activity_has_metadata, , drop = FALSE]
  activity_metadata_index <- activity_metadata_index[activity_has_metadata]
  s12_analysis <- cbind(
    s12_clinical[activity_metadata_index, c(
      "Tumor_Sample_Barcode", "PatientId", "Class", "SurgicalSite",
      "best_of_patient", "pks_reads", "pks_reads_presence"
    )],
    as.data.frame(s12_activity_matched[, cx_columns, drop = FALSE])
  )
  stopifnot(
    !anyDuplicated(s12_clinical$Tumor_Sample_Barcode),
    !anyDuplicated(s12_analysis$Tumor_Sample_Barcode),
    all(s12_analysis$Class == "T"),
    all(s12_analysis$pks_reads_presence %in% c(0L, 1L)),
    sum(s12_profile_audit$signature_computed) == nrow(s12_activity),
    sum(s12_profile_audit$included) == nrow(s12_analysis)
  )
  
  s12_exclusion_summary <- data.frame(
    stage = c(
      "raw cnv_agg_batch", "profiles after probes > 20",
      "signatures computed", "metadata and pks matched",
      "pks absent", "pks present"
    ),
    n_segments = c(s12_raw_segment_count, nrow(s12_segments), rep(NA_integer_, 4)),
    n_samples = c(
      s12_raw_sample_count,
      data.table::uniqueN(s12_segments$Tumor_Sample_Barcode),
      nrow(s12_activity), nrow(s12_analysis),
      sum(s12_analysis$pks_reads_presence == 0),
      sum(s12_analysis$pks_reads_presence == 1)
    )
  )
  write.csv(
    s12_exclusion_summary,
    file.path(OUTPUT_ROOT, "FigS12_cohort_flow_audit.csv"),
    row.names = FALSE
  )
  
  s12_to_long <- function(data) {
    data %>%
      tidyr::pivot_longer(
        dplyr::all_of(cx_columns),
        names_to = "Signature", values_to = "Activity"
      ) %>%
      dplyr::mutate(
        Signature = factor(Signature, levels = sort(cx_columns)),
        pks = factor(
          pks_reads_presence, levels = c(0, 1), labels = c("0", "1")
        ),
        Activity = as.numeric(Activity)
      ) %>%
      dplyr::filter(!is.na(pks), is.finite(Activity))
  }
  plot_data <- s12_to_long(s12_analysis)
  
  # A is the probability that a randomly chosen pks-present activity exceeds a
  # randomly chosen pks-absent activity, with ties receiving half weight.
  s12_A_present_over_absent <- function(absent, present) {
    pairwise_difference <- outer(present, absent, "-")
    (sum(pairwise_difference > 0) + 0.5 * sum(pairwise_difference == 0)) /
      length(pairwise_difference)
  }
  
  s12_summarise_tests <- function(data, analysis_label) {
    data %>%
      dplyr::group_by(Signature) %>%
      dplyr::summarise(
        n_absent = sum(pks == "0"),
        n_present = sum(pks == "1"),
        median_absent = median(Activity[pks == "0"]),
        median_present = median(Activity[pks == "1"]),
        median_difference_present_minus_absent = median_present - median_absent,
        A_present_vs_absent = s12_A_present_over_absent(
          Activity[pks == "0"], Activity[pks == "1"]
        ),
        rank_biserial_present_vs_absent = 2 * A_present_vs_absent - 1,
        p_value_raw = wilcox.test(
          Activity[pks == "0"], Activity[pks == "1"],
          alternative = "two.sided", exact = FALSE, correct = TRUE
        )$p.value,
        activity_min = min(Activity),
        activity_max = max(Activity),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        analysis = analysis_label,
        p_adjust_bh = p.adjust(p_value_raw, method = "BH"),
        test = "two-sided Wilcoxon rank-sum",
        profile_source = "matched cnv_agg_batch only",
        transformation = "2 * exp(stored log2 field)"
      )
  }
  
  # Primary analysis: specimen-level, all-site comparison documented in Script 03.
  # Effect sizes and FDR are additions that do not alter the archived workflow test.
  s12_stats <- s12_summarise_tests(
    plot_data, "publication_sample_level_all_sites"
  )
  
  write.csv(
    s12_stats,
    file.path(OUTPUT_ROOT, "FigS12_CNV_signatures_by_pks_stats.csv"),
    row.names = FALSE
  )
  write.csv(
    s12_analysis[
      complete.cases(s12_analysis[cx_columns]) &
        is.finite(s12_analysis$pks_reads_presence),
      c(
        "Tumor_Sample_Barcode", "PatientId", "Class", "SurgicalSite",
        "best_of_patient", "pks_reads", "pks_reads_presence"
      )
    ],
    file.path(OUTPUT_ROOT, "FigS12_included_samples.csv"),
    row.names = FALSE
  )
  
  # Use compact panel geometry. Brackets denote nominal significance at alpha = 0.05, and
  # the label/caption state clearly that it is nominal; the audit CSV retains all
  # effect sizes, raw p values, and FDR values for the specimen-level analysis.
s12_brackets <- s12_stats %>%
  dplyr::filter(p_value_raw < 0.05) %>%
  dplyr::mutate(
    group1 = "0",
    group2 = "1",
    y_position = activity_max + 0.10 * pmax(
      activity_max - activity_min,
      abs(activity_max),
      0.05
    ),
    plot_label = vapply(
      p_value_raw,
      format_p,
      character(1),
      digits = 2,
      eps = .Machine$double.eps
    )
  )

figS12 <- ggpubr::ggboxplot(
  plot_data,
  x = "pks",
  y = "Activity",
  fill = "Signature",
  width = 0.62,
  outlier.shape = 19,
  outlier.size = 1,
  color = "black",
  xlab = ""
) +
  ggpubr::stat_pvalue_manual(
    s12_brackets,
    label = "plot_label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y_position",
    tip.length = 0.01,
    bracket.size = 0.30,
    size = 3,
    inherit.aes = FALSE
  ) +
  facet_wrap(~Signature, scales = "free_y", ncol = 5) +
  scale_y_continuous(
    expand = expansion(mult = c(0.04, 0.24))
  ) +
  labs(
    x = NULL,
    y = "Signature Contribution"
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 9),
    axis.text.x = element_text(
      size = 8,
      angle = 25,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(size = 8),
    axis.title.y = element_text(
      size = 11,
      margin = margin(r = 8)
    ),
    plot.margin = margin(8, 8, 10, 24)
  )
  save_gg(
    figS12,
    "FigS12_CNV_signatures_by_pks.png",
    7.6,
    6.15
  )
  
  show_png(file.path(OUTPUT_ROOT, "FigS12_CNV_signatures_by_pks.png"))
} else {
  message("Skipped Figure S12: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs("FigS12_CNV_signatures_by_pks.png")
