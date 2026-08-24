#!/usr/bin/env Rscript
# fig1ef
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 34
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
  #   Generate Figures 1E-F from the archived workflow-defined final CUIMC checkpoint.
  #
  # Historical source (not executed):
  #   - 00_CRC_AA_Analysis.R lines 3-12 constructs CUIMC_maf.RDS; its Figure 1E block only references a legacy caf field and contains no test.
  #   - 12_Unaffected_colon.R lines 146-147 explicitly plots CLONAL / (CLONAL + SUBCLONAL), which is reproducible from the checkpoint.
  #   - 04_SNV_signature_analysis.R lines 20-105 fits 12 SBS96 and 6 ID83
  #     signatures on eligible PrimarySite-colon tumors, assigns each factor
  #     its top COSMIC v3.2 match, and merges exposures into the metadata.
  #   - Lines 116-166 select dMMR, age, and POLE factors from those top-match
  #     descriptions and compare their exposures between clinical groups.
  #
  # Required inputs:
  #   data/checkpoints/CUIMC_maf.RDS
  #   data/checkpoints/signature_fits.rds
  #
  # Cohort distinction:
  #   NMF factors are fitted upstream on the eligible tumor cohort. Figure 1F
  #   uses final surgical-colon tumors with valid exposures; all cohort counts
  #   are calculated and exported during execution.
  #
  # Data-driven rule:
  #   De novo factors are selected using the archived workflow's top-COSMIC description
  #   rule. The plot does not force nine manuscript slots, manually reassign a
  #   factor, or draw an empty facet when a factor category is not recovered.
  
  repo_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  CUIMC <- readRDS(file.path(CHECKPOINT_ROOT, "CUIMC_maf.RDS"))
  suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(tidyr)
  })
  fits <- readRDS(file.path(CHECKPOINT_ROOT, "signature_fits.rds"))
  clinical <- data.frame(CUIMC@clinical.data, check.names = FALSE)
  message(
    "Final checkpoint observed: ", nrow(clinical), " samples; ",
    sum(clinical$Class == "T", na.rm = TRUE), " tumors; ",
    sum(clinical$Class == "N", na.rm = TRUE), " normals"
  )
  
  # ---- Figure 1E: fraction of clonal mutations ----
  # The archived workflow places this panel after the final script-00 filter. CLONAL and
  # SUBCLONAL are mutation counts computed upstream by the CCF workflow. Samples
  # with a zero/undefined denominator are excluded because no fraction exists.
  fig1e_data <- clinical %>%
    transmute(
      sample_id = Tumor_Sample_Barcode,
      Tissue = factor(
        Class, levels = c("N", "T"), labels = c("Unaffected", "Affected")
      ),
      clonal = as.numeric(CLONAL),
      subclonal = as.numeric(SUBCLONAL),
      clonal_fraction = clonal / (clonal + subclonal)
    ) %>%
    filter(!is.na(Tissue), is.finite(clonal_fraction))
  # Retain the raw p-value, but format the label using base R print.htest defaults.
    fig1e_test <- wilcox.test(
      clonal_fraction ~ Tissue,
      data = fig1e_data,
      alternative = "two.sided"
    )

    fig1e_p_label <- format_p(
      fig1e_test$p.value,
      digits = max(1L, getOption("digits") - 3L),
      eps = .Machine$double.eps
    )
  write.csv(
    fig1e_data,
    file.path(PROJECT_ROOT, "results", "tables", "Fig1e_plot_data.csv"),
    row.names = FALSE
  )
  write.csv(
    data.frame(
      test = "two-sided Wilcoxon rank-sum",
      n_unaffected = sum(fig1e_data$Tissue == "Unaffected"),
      n_affected = sum(fig1e_data$Tissue == "Affected"),
      p_value = fig1e_test$p.value,
      display_label = fig1e_p_label
    ),
    file.path(PROJECT_ROOT, "results", "tables", "Fig1e_statistics.csv"),
    row.names = FALSE
  )
  fig1e <- ggplot(fig1e_data, aes(Tissue, clonal_fraction, fill = Tissue)) +
    geom_boxplot(
      width = 0.55, color = "black",
      # Hide outlier glyphs for display only; all observations remain in the Wilcoxon test.
      outlier.shape = NA
    ) +
    scale_fill_manual(values = c(Unaffected = "#BC8DCB", Affected = "#C36464")) +
    labs(
      x = NULL, y = "% clonal mutations per sample",
      subtitle = fig1e_p_label
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      plot.subtitle = element_text(
        size = 10.5, color = "#B2182B", hjust = 0.5, face = "bold"
      )
    )
  save_gg(fig1e, "Fig1e_clonal_mutation_fraction.png", 3.1, 5.6, 300)
  
  # ---- Figure 1F: de novo NMF factor associations ----
  # Reconstruct the archived workflow's automatic top-match inventory. Factor names are
  # the strings created in workflow runner 04 from sigminer::get_sig_similarity;
  # no external target mapping is supplied to this function.
  top1_inventory <- function(similarity_result, matrix_name, factor_names) {
    similarity <- similarity_result$similarity
    top_match <- gsub(
      " \\[.*", "",
      gsub(
        "Best match: ", "",
        vapply(similarity_result$best_match, `[[`, character(1), 2)
      )
    )
    top_column <- match(top_match, colnames(similarity))
    if (anyNA(top_column)) {
      stop("A sigminer top match is absent from its similarity matrix")
    }
    data.frame(
      matrix = matrix_name,
      factor_index = seq_len(nrow(similarity)),
      factor_name = factor_names,
      top_cosmic_match = top_match,
      top_cosine_similarity = similarity[
        cbind(seq_len(nrow(similarity)), top_column)
      ],
      stringsAsFactors = FALSE
    )
  }
  inventory <- bind_rows(
    top1_inventory(
      fits$SBS_similarity, "SBS96", rownames(fits$SBS$Exposure.norm)
    ),
    top1_inventory(
      fits$ID_similarity, "ID83", rownames(fits$ID$Exposure.norm)
    )
  ) %>%
    mutate(
      selection_group = case_when(
        grepl("Spontaneous deamination of 5-methylcytosine", factor_name) ~ "Age",
        grepl("SBS10a|Polymerase epsilon.*10a", factor_name) ~ "POLEa",
        grepl("SBS10b|Polymerase epsilon.*10b", factor_name) ~ "POLEb",
        grepl("DNA mismatch repair", factor_name) |
          grepl("DNA replication of the template DNA strand", factor_name) ~ "dMMR",
        TRUE ~ "Other"
      ),
      clinical_column = make.names(factor_name),
      selected_for_figure_1f = selection_group != "Other" &
        clinical_column %in% names(clinical)
    )
  write.csv(
    inventory,
    file.path(
      PROJECT_ROOT, "results", "tables", "NMF_factor_top1_inventory.csv"
    ),
    row.names = FALSE
  )
  
  selection <- inventory %>%
    filter(selected_for_figure_1f) %>%
    arrange(
      factor(selection_group, levels = c("Age", "POLEa", "POLEb", "dMMR")),
      matrix, factor_index
    ) %>%
    group_by(selection_group) %>%
    mutate(within_group_index = row_number()) %>%
    ungroup() %>%
    mutate(
      panel_label = case_when(
        selection_group == "Age" ~ paste0("Age\n", top_cosmic_match, "-like"),
        selection_group == "POLEa" ~ paste0("POLEa\n", top_cosmic_match, "-like"),
        selection_group == "POLEb" ~ paste0("POLEb\n", top_cosmic_match, "-like"),
        TRUE ~ paste0(
          "dMMR ", within_group_index, "\n", top_cosmic_match, "-like"
        )
      ),
      panel_order = row_number()
    )
  if (!nrow(selection)) stop("No age, POLE, or dMMR factor was selected by the top-similarity rule")
  write.csv(
    selection,
    file.path(PROJECT_ROOT, "results", "tables", "Fig1f_NMF_factor_selection.csv"),
    row.names = FALSE
  )
  
  tumor <- clinical %>%
    filter(Class == "T") %>%
    mutate(Age = as.numeric(Age))
  
  make_factor_panel <- function(selection_row) {
    exposure <- as.numeric(tumor[[selection_row$clinical_column]])
    group <- switch(
      selection_row$selection_group,
      Age = ifelse(
        tumor$Age > median(tumor$Age, na.rm = TRUE),
        "Age > Median", "Age < Median"
      ),
      POLEa = ifelse(
        tumor$poleP286RL == "P286R", "POLE p.P286R", "POLE wildtype"
      ),
      POLEb = ifelse(
        tumor$poleV411L == "V411L", "POLE p.V411L", "POLE wildtype"
      ),
      dMMR = ifelse(as.character(tumor$msin) == "1", "MSI", "MSS")
    )
    data.frame(
      sample_id = tumor$Tumor_Sample_Barcode,
      Panel = selection_row$panel_label,
      panel_order = selection_row$panel_order,
      selection_group = selection_row$selection_group,
      Group = group,
      Exposure = exposure,
      stringsAsFactors = FALSE
    )
  }
  plot_data <- bind_rows(lapply(
    seq_len(nrow(selection)),
    function(index) make_factor_panel(selection[index, ])
  )) %>%
    filter(!is.na(Group), is.finite(Exposure)) %>%
    mutate(
      Panel = factor(Panel, levels = selection$panel_label),
      Group = factor(
        Group,
        levels = c(
          "Age < Median", "Age > Median",
          "POLE wildtype", "POLE p.P286R", "POLE p.V411L",
          "MSS", "MSI"
        )
      )
    )
  counts <- plot_data %>%
    dplyr::count(Panel, Group, name = "n", .drop = FALSE) %>%
    filter(n > 0) %>%
    mutate(label = paste0("n=", n))
  stats <- plot_data %>%
    group_by(Panel) %>%
    summarise(
      group_count = n_distinct(Group),
      p = if (group_count == 2L) {
        wilcox.test(Exposure ~ Group, alternative = "two.sided")$p.value
      } else {
        NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(label = ifelse(is.finite(p), vapply(p, format_p, character(1)), "not tested"))
  write.csv(
    plot_data,
    file.path(PROJECT_ROOT, "results", "tables", "Fig1f_plot_data.csv"),
    row.names = FALSE
  )
  write.csv(
    counts,
    file.path(PROJECT_ROOT, "results", "tables", "Fig1f_displayed_sample_counts.csv"),
    row.names = FALSE
  )
  write.csv(
    stats,
    file.path(PROJECT_ROOT, "results", "tables", "Fig1f_statistics.csv"),
    row.names = FALSE
  )
  
  factor_colors <- setNames(
    grDevices::hcl.colors(nrow(selection), palette = "Dynamic", rev = FALSE),
    selection$panel_label
  )
  fig1f <- ggplot(plot_data, aes(Group, Exposure, fill = Panel)) +
    geom_boxplot(
      width = 0.58, color = "black",
      outlier.shape = 16, outlier.size = 0.65, outlier.alpha = 0.35
    ) +
    geom_text(
      data = counts,
      aes(x = Group, y = -0.035, label = label),
      inherit.aes = FALSE, size = 2.7
    ) +
    geom_text(
      data = stats,
      aes(x = 1.5, y = 1.02, label = label),
      inherit.aes = FALSE, color = "#C7303C", size = 2.7
    ) +
    facet_grid(. ~ Panel, scales = "free_x", space = "free_x", drop = TRUE) +
    scale_fill_manual(values = factor_colors) +
    scale_y_continuous(limits = c(-0.06, 1.08), breaks = seq(0, 1, 0.25)) +
    labs(x = NULL, y = "Signature contribution") +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(size = 9.5, face = "bold", lineheight = 0.9),
      axis.text.x = element_text(
        angle = 90, hjust = 1, vjust = 0.5, size = 8.5
      ),
      panel.spacing.x = grid::unit(0.48, "lines")
    )
  plot_width <- max(9.5, 1.5 * nrow(selection) + 2.0)
  save_gg(fig1f, "Fig1f_signature_associations.png", plot_width, 4.7, 300)
  message(
    "Generated Figure 1E from the final checkpoint and Figure 1F from ",
    length(unique(plot_data$sample_id)),
    " final tumors using ", nrow(selection), " selected de novo factors"
  )
}else{
  message("Skipped scripts/fig1/fig1ef.R: RUN_MAIN_FIGURES is FALSE")
}

# Embed only the canonical publication output(s) below the generating code.
display_cell_outputs(c("Fig1e_clonal_mutation_fraction.png", "Fig1f_signature_associations.png"))
