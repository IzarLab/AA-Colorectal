#!/usr/bin/env Rscript
# figS1
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 53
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
# ---- Figure S1 ----
  # Historical source (not executed): historical_scripts/07_HLA_analysis.R
  # HLA-HD calls are converted to specimen-level allele frequencies and compared
  # with the two archived workflow-supplied population reference tables. The
  # available HLA files represent 192 patients; repeated specimens are retained
  # to preserve the archived specimen-level analysis.
  
  suppressPackageStartupMessages({
        library(ggplot2)
        library(dplyr)
        library(ggrepel)
        library(scales)
        library(gridExtra)
      })
      set.seed(1234567)
  
      # Rebuild the plotted frequency table from the available archived workflow
      # HLA-HD files. This is the input used by 07_HLA_analysis.R; a downstream
      # colon MAF checkpoint is not the Figure S1 input.
      hla_loci <- c(
        "HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DQA1",
        "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "HLA-DMA", "HLA-DMB",
        "HLA-DOA", "HLA-DOB", "HLA-DRA", "HLA-DRB2", "HLA-DRB3",
        "HLA-DRB5", "HLA-DRB6", "HLA-DRB9", "HLA-E", "HLA-F",
        "HLA-G", "HLA-H", "HLA-J", "HLA-K", "HLA-L", "HLA-V"
      )
      hla_files <- sort(list.files(
        file.path(INPUT_ROOT, "HLA_types"),
        pattern = "resu", full.names = TRUE
      ))
      if (!length(hla_files)) stop("Figure S1 requires HLA-HD result files")
  
      alleles_by_sample <- lapply(hla_files, function(path) {
        hla <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)[, 2:3]
        names(hla) <- c("allele_1", "allele_2")
        hla$hla_id <- gsub("\\*.*", "", hla$allele_1)
        hla <- hla[hla$hla_id != "Not typed", , drop = FALSE]
        hla <- hla[!duplicated(hla$hla_id), , drop = FALSE]
        rownames(hla) <- make.unique(hla$hla_id)
        hla <- hla[hla_loci, , drop = FALSE]
        hla$allele_1 <- sub("^([^:]+:[^:]+).*", "\\1", hla$allele_1)
        hla$allele_2 <- sub("^([^:]+:[^:]+).*", "\\1", hla$allele_2)
        unlist(hla[, c("allele_1", "allele_2")], use.names = FALSE)
      })
      # A result file is usable when at least one locus contains an allele call.
      # This excludes an all-untyped file from both the numerator and denominator.
      usable_hla_sample <- vapply(
        alleles_by_sample,
        function(x) any(!is.na(x) & x != "-"),
        logical(1)
      )
      hla_sample_count <- sum(usable_hla_sample)
      allele_counts <- sort(
        table(unlist(alleles_by_sample[usable_hla_sample])),
        decreasing = TRUE
      )
      allele_counts <- allele_counts[names(allele_counts) != "-"]
      names(allele_counts) <- gsub("^HLA-", "", names(allele_counts))
  
      # Divide pooled allele counts by two chromosomes per successfully typed
      # specimen. This reproduces the archived specimen-level denominator while
      # deriving the count from the supplied files instead of hard-coding it.
      frequency_denominator <- 2 * hla_sample_count
      cohort_frequency <- data.frame(
        Allele = names(allele_counts),
        CUIMC = as.numeric(allele_counts) / frequency_denominator,
        hla_samples = hla_sample_count,
        frequency_denominator = frequency_denominator,
        stringsAsFactors = FALSE
      )
  
      read_reference <- function(filename, reference) {
        value <- read.delim(
          file.path(INPUT_ROOT, filename),
          comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE
        )
        value <- value[, c("Allele", "Frequency", "Sample_Size"), drop = FALSE]
        value$Frequency <- as.numeric(value$Frequency)
        value$Reference <- reference
        value$Sample_Size <- as.character(value$Sample_Size)
        value
      }
      references <- bind_rows(
        read_reference(
          "allelefrequencies_data_caucasian.txt", "Caucasian American"
        ),
        read_reference(
          "allelefrequencies_data.txt", "African American"
        )
      )
      plot_data <- merge(cohort_frequency, references, by = "Allele") %>%
        filter(is.finite(CUIMC), CUIMC > 0, is.finite(Frequency), Frequency > 0)
  
      # The published plot labels all alleles and lets ggrepel suppress labels
      # with more than five overlaps. This replaces the former artificial 94th
      # percentile frequency cutoff.
      half_decade_labels <- scales::trans_format(
        "log10", scales::math_format(10^.x)
      )
      frequency_panel <- function(
        data, database_label, database_n
      ) {
        correlation <- cor.test(
          data$CUIMC, data$Frequency,
          method = "spearman", exact = FALSE
        )
        rho <- unname(correlation$estimate)
        p_value <- correlation$p.value
        # Plotmath renders Spearman rho consistently in PNG and vector PDF.
        correlation_label <- paste0(
          "rho == ", formatC(rho, format = "f", digits = 1),
          " * ', p ", format.pval(
            p_value,
            digits = 2,
            eps = .Machine$double.eps
          ), "'"
        )
  
        ggplot(data, aes(Frequency, CUIMC, label = Allele)) +
          geom_point(color = "red", size = 1.55) +
          ggrepel::geom_text_repel(
            max.overlaps = 5, seed = 1234567, size = 3.5,
            box.padding = 0.22, point.padding = 0.12,
            min.segment.length = 0, segment.size = 0.28
          ) +
          annotate(
            "text", x = min(data$Frequency), y = max(data$CUIMC),
            label = correlation_label, parse = TRUE,
            hjust = 0, vjust = 1, size = 4.3
          ) +
          scale_x_log10(
            labels = half_decade_labels,
            expand = expansion(mult = c(0.06, 0.12))
          ) +
          scale_y_log10(
            labels = half_decade_labels,
            expand = expansion(mult = c(0.06, 0.12))
          ) +
          coord_cartesian(clip = "off") +
          labs(
            x = paste0("Frequency in database (n=", database_n, " ", database_label, ")"),
            y = paste0("Frequency in AA-CUIMC (n=", hla_sample_count, ")")
          ) +
          theme_bw(base_size = 12) +
          theme(
            aspect.ratio = 0.54,
            panel.grid.major = element_line(color = "#E6E6E6", linewidth = 0.55),
            panel.grid.minor = element_line(color = "#EFEFEF", linewidth = 0.35),
            # Panel letters are intentionally omitted and can be added during
            # final multi-panel figure assembly without covering plot content.
            plot.margin = margin(18, 30, 28, 18)
          )
      }
  
      # Keep the population label attached to its own reference table while
      # restoring the requested A/B display order.
      panel_a_data <- filter(plot_data, Reference == "African American")
      panel_b_data <- filter(plot_data, Reference == "Caucasian American")
      panel_a <- frequency_panel(
        panel_a_data, "African American",
        database_n = unique(panel_a_data$Sample_Size)[1]
      )
      panel_b <- frequency_panel(
        panel_b_data, "Caucasian American",
        database_n = unique(panel_b_data$Sample_Size)[1]
      )
  
      combined <- gridExtra::arrangeGrob(panel_a, panel_b, ncol = 1)
      figure_path <- save_gg(
        combined, "FigS1_HLA_frequency_comparison.png", 8.6, 10.3
      )
      write.csv(
        plot_data,
        file.path(OUTPUT_ROOT, "FigS1_HLA_frequency_data.csv"),
        row.names = FALSE
      )
      figure_path
  
  show_png(file.path(OUTPUT_ROOT, "FigS1_HLA_frequency_comparison.png"))
} else {
  message("Skipped Figure S1: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs(c("FigS1_HLA_frequency_comparison.png"))
