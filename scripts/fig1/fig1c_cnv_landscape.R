#!/usr/bin/env Rscript
# fig1c cnv landscape
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 30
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
  #   Generate Figure 1C: the copy-number landscape.
  #
  # Required files (default local paths):
  #   - <repo>/data/raw/all_cnvs.txt, data_cna_hg19.seg, Tao_clinical.csv: CUIMC
  #     and TCGA CN segments plus the colon-sample mapping.
  #
  # Path configuration:
  #   Set CRC_REPO_ROOT to <repo>, CRC_INPUT_ROOT to <repo>/data/raw,
  #   CRC_CHECKPOINT_ROOT to <repo>/data/checkpoints, and CRC_OUTPUT_ROOT to
  #   <repo>/results/figures when overriding defaults. Change these variables
  #   instead of editing individual file paths.
  #
  # Outputs:
  #   Figure 1C as same-basename PNG and vector PDF files, plus the reusable
  #   1-Mb CN matrix checkpoint under OUTPUT_ROOT.
  
  repo_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  
  # Publication-facing Figure 1 runners assembled from the listed archived workflow
  # scripts. Dimensions are named here so the panel aspect ratios are
  # explicit and can be reviewed without searching the plotting code.
  FIG1_DIMENSIONS <- list(
    fig1c = c(width = 7.1, height = 3.85),
    fig1d = c(width = 13, height = 3.6, dpi = 600),
    fig1e = c(width = 3.1, height = 5.6),
    fig1f = c(width = 7.1, height = 3.34)
  )
  
  # ---- Figure 1C ----
  # Historical source (not executed): historical_scripts/09_HRD_analysis.R
  # Clean source blocks: 09_HRD_analysis.R:28-94 and 126-141.
  # Input CNV segments are binned at 1 Mb. Figure 1C draws the CUIMC landscape;
  # the TCGA matrix is retained in the checkpoint for the S3 comparisons.
  
  matrix_path <- file.path(OUTPUT_ROOT, "Fig1c_CNV_1Mb_matrices.rds")
      matrices <- if (!isTRUE(REBUILD_CHECKPOINTS) && file.exists(matrix_path)) {
        readRDS(matrix_path)
      } else {
        NULL
      }
      if (!is.list(matrices) || !identical(matrices$bin_index_version, 2L)) {
        cuimc_segments <- read_cuimc_segments()
        cuimc_segments <- cuimc_segments[
          cuimc_segments$sample %in% colon_cnv_sample_ids() &
            suppressWarnings(as.numeric(cuimc_segments$chromosome)) %in% 1:22,
        ]
        # Source 09 retains every colon profile selected above, including the
        # archived workflow's curated and random-match FACETS solutions.
        cuimc_cn <- bin_copy_number_segments(cuimc_segments, window = 1e6)
  
        tcga_segments <- read_tcga_segments()
        tcga_segments <- tcga_segments[
          suppressWarnings(as.numeric(tcga_segments$chromosome)) %in% 1:22,
        ]
        tcga_cn <- bin_copy_number_segments(tcga_segments, window = 1e6)
        common_bins <- intersect(rownames(cuimc_cn), rownames(tcga_cn))
        matrices <- list(
          bin_index_version = 2L,
          cuimc_cn = cuimc_cn[common_bins, , drop = FALSE],
          tcga_cn = tcga_cn[common_bins, , drop = FALSE]
        )
        saveRDS(matrices, matrix_path)
      }
  
      landscape <- bind_rows(lapply("cuimc_cn", function(group_name) {
        value <- matrices[[group_name]]
        positive <- value
        negative <- value
        positive[positive < 0] <- 0
        negative[negative > 0] <- 0
        parsed <- stringr::str_match(rownames(value), "^([^:]+):([0-9.e+]+)-")
        data.frame(
          Group = ifelse(group_name == "tcga_cn", "TCGA", "CUIMC"),
          chromosome = factor(parsed[, 2], levels = as.character(1:22)),
          start = as.numeric(parsed[, 3]),
          Gain = rowMeans(positive, na.rm = TRUE),
          Loss = rowMeans(negative, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      })) %>%
        arrange(Group, chromosome, start) %>%
        group_by(Group) %>%
        mutate(bin_index = row_number()) %>%
        ungroup() %>%
        pivot_longer(c(Gain, Loss), names_to = "Direction", values_to = "Mean") %>%
        filter(is.finite(Mean))
  
      chromosome_labels <- landscape %>%
        distinct(Group, chromosome, bin_index) %>%
        group_by(Group, chromosome) %>%
        summarise(midpoint = mean(range(bin_index)), .groups = "drop")
      chromosome_boundaries <- landscape %>%
        distinct(Group, chromosome, bin_index) %>%
        group_by(Group, chromosome) %>%
        summarise(boundary = max(bin_index), .groups = "drop")
  
      p <- ggplot(landscape, aes(bin_index, Mean, fill = Direction)) +
        geom_col(width = 1, linewidth = 0) +
        geom_vline(
          data = chromosome_boundaries,
          aes(xintercept = boundary),
          linewidth = 0.18, color = "grey58"
        ) +
        facet_grid(Group ~ ., scales = "fixed") +
        scale_fill_manual(values = c(Gain = "#2B6CB0", Loss = "#C53030")) +
        scale_x_continuous(
          breaks = chromosome_labels$midpoint[chromosome_labels$Group == "CUIMC"],
          labels = as.character(chromosome_labels$chromosome[
            chromosome_labels$Group == "CUIMC"
          ]),
          expand = expansion(mult = c(0, 0))
        ) +
        coord_cartesian(ylim = c(-1, 1)) +
        labs(x = "Chromosome", y = "Mean segment value", fill = NULL) +
        theme_classic(base_size = 11.5) +
        theme(
          legend.position = "top",
          panel.spacing.y = grid::unit(0.25, "lines"),
          strip.background = element_blank(),
          strip.text.y = element_text(face = "bold", size = 10),
          axis.text.x = element_text(size = 8.5),
          axis.text.y = element_text(size = 9.5),
          axis.title = element_text(size = 11),
          legend.text = element_text(size = 9.5)
        )
      invisible(c(
        save_gg(
          p, "Fig1c_CNV_comparison.png",
          FIG1_DIMENSIONS$fig1c[["width"]],
          FIG1_DIMENSIONS$fig1c[["height"]],
          dpi = 300
        ),
        normalizePath(matrix_path, mustWork = TRUE)
      ))
  
  show_png(file.path(OUTPUT_ROOT, "Fig1c_CNV_comparison.png"))
}else{
  message("Skipped scripts/fig1/fig1c_cnv_landscape.R: RUN_MAIN_FIGURES is FALSE")
}

# Embed only the canonical publication output(s) below the generating code.
display_cell_outputs(c("Fig1c_CNV_comparison.png"))
