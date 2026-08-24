#!/usr/bin/env Rscript
# figS3b
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 59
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

if(isTRUE(RUN_SUPPLEMENTARY)){
  
  # Purpose:
  #   Generate Figure S3B by comparing the mean signed copy-number segment value
  #   in each complete 1-Mb genomic bin between CUIMC and TCGA. The publication
  #   places CUIMC on the x-axis and TCGA on the y-axis. Adapted from archived
  #   workflow script 09_HRD_analysis.R, lines 143-177.
  #
  #   The publication-facing analysis is the Pearson correlation between raw
  #   bin-level cohort means. The archived workflow additionally calculated
  #   per-bin Wilcoxon statistics after cohort scaling; those statistics are not
  #   used in the published S3B correlation panel and are therefore omitted from
  #   this clean reproduction.
  #
  # Required files (default local paths):
  # - <repo>/results/figures/Fig1c_CNV_1Mb_matrices.rds: a version-2 list made
  #   by scripts/fig1/fig1c_cnv_landscape.R from all_cnvs.txt, Tao_clinical.csv, and
  #   data_cna_hg19.seg. Rows are 1-Mb genomic bins; columns are cohort samples.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_OUTPUT_ROOT overrides <repo>/results/figures.
  #
  # Outputs:
  # - <repo>/results/figures/FigS3b_CUIMC_TCGA_CNV_concordance.png
  # - <repo>/results/figures/FigS3b_CUIMC_TCGA_CNV_concordance.pdf
  # - <repo>/results/figures/FigS3_bin_statistics.csv
  
  repo_root <- Sys.getenv(
    "CRC_REPO_ROOT",
    unset = normalizePath(getwd())
  )
  
  matrix_path <- file.path(
    OUTPUT_ROOT,
    "Fig1c_CNV_1Mb_matrices.rds"
  )
  
  cn_bins <- readRDS(matrix_path)
  
  if (!identical(cn_bins$bin_index_version, 2L)) {
    stop(
      "The CNV matrix predates the genomic-bin indexing correction. ",
      "Run scripts/fig1/fig1c_cnv_landscape.R to rebuild it."
    )
  }
  
  common_bins <- intersect(
    rownames(cn_bins$cuimc_cn),
    rownames(cn_bins$tcga_cn)
  )
  
  cuimc_s3 <- cn_bins$cuimc_cn[
    common_bins,
    ,
    drop = FALSE
  ]
  
  tcga_s3 <- cn_bins$tcga_cn[
    common_bins,
    ,
    drop = FALSE
  ]
  
  
  # ---------------------------------------------------------------------------
  # Primary complete-case analysis
  # ---------------------------------------------------------------------------
  
  # Match the archived workflow's na.omit() behavior: retain bins having a finite
  # value for every sample in both cohorts.
  
  complete_bins <- complete.cases(cuimc_s3) &
    complete.cases(tcga_s3)
  
  common_bins <- common_bins[complete_bins]
  
  cuimc_s3 <- cuimc_s3[
    complete_bins,
    ,
    drop = FALSE
  ]
  
  tcga_s3 <- tcga_s3[
    complete_bins,
    ,
    drop = FALSE
  ]
  
  
  # ---------------------------------------------------------------------------
  # Raw bin-level cohort means
  # ---------------------------------------------------------------------------
  
  # Figure S3B compares the raw mean signed CNV value for each genomic bin
  # between CUIMC and TCGA. No per-bin normalization is applied to these values.
  
  s3_rows <- lapply(seq_along(common_bins), function(index) {
    
    tcga_values <- as.numeric(tcga_s3[index, ])
    cuimc_values <- as.numeric(cuimc_s3[index, ])
    
    data.frame(
      bin = common_bins[index],
      CUIMC = mean(cuimc_values),
      TCGA = mean(tcga_values),
      stringsAsFactors = FALSE
    )
  })
  
  s3_data <- dplyr::bind_rows(s3_rows)
  s3_data$record_status <- "Measured in both cohorts"
  
  
  # ---------------------------------------------------------------------------
  # Correlation label helper
  # ---------------------------------------------------------------------------
  
  # Use the actual p-value returned by cor.test() 
  
  format_cor_label <- function(cor_test) {
    
    p_label <- format.pval(
      cor_test$p.value,
      digits = 2,
      eps = .Machine$double.eps
    )
    
    paste0(
      "R=",
      formatC(
        unname(cor_test$estimate),
        format = "f",
        digits = 2
      ),
      ", p",
      if (startsWith(p_label, "<")) "" else "=",
      p_label
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Primary Figure S3B
  # ---------------------------------------------------------------------------
  
  # Test the correlation across genomic bins between the raw CUIMC and TCGA
  # cohort means. The p-value displayed in the panel is the p-value associated
  # with this Pearson correlation.
  
  cor_test <- cor.test(
    s3_data$CUIMC,
    s3_data$TCGA,
    method = "pearson"
  )
  
  cor_label <- format_cor_label(cor_test)
  
  figS3 <- ggplot(
    s3_data,
    aes(CUIMC, TCGA)
  ) +
    geom_point(
      color = "#8A2BE2",
      size = 1.05,
      alpha = 0.9
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      color = "#3366FF",
      linewidth = 0.75
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = cor_label,
      hjust = -0.08,
      vjust = 1.35,
      color = "#B00000",
      fontface = "bold",
      size = 4.6
    ) +
    scale_x_continuous(
      breaks = c(-0.2, 0, 0.2)
    ) +
    scale_y_continuous(
      breaks = c(-0.25, 0, 0.25, 0.5)
    ) +
    coord_cartesian(
      xlim = c(-0.34, 0.37),
      ylim = c(-0.46, 0.53)
    ) +
    labs(
      x = "CNV frequency in CUIMC",
      y = "CNV frequency in TCGA"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 12),
      axis.line = element_line(linewidth = 0.65),
      axis.ticks = element_line(linewidth = 0.55)
    )
  
  save_gg(
    figS3,
    "FigS3b_CUIMC_TCGA_CNV_concordance.png",
    6.5,
    5.8
  )
  
  write.csv(
    s3_data,
    file.path(
      OUTPUT_ROOT,
      "FigS3_bin_statistics.csv"
    ),
    row.names = FALSE
  )
  
  show_png(
    file.path(
      OUTPUT_ROOT,
      "FigS3b_CUIMC_TCGA_CNV_concordance.png"
    )
  )
  
  
  # ---------------------------------------------------------------------------
}else{
  
  message(
    "Skipped scripts/supplementary/figS3b.R: RUN_SUPPLEMENTARY is FALSE"
  )
}

# Embed this cell's canonical output(s) directly below the generating code.
display_cell_outputs(
  c("FigS3b_CUIMC_TCGA_CNV_concordance.png")
)
