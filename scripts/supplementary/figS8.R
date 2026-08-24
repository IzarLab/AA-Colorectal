#!/usr/bin/env Rscript
# figS8
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 67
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

if (isTRUE(RUN_SUPPLEMENTARY && ALLOW_NETWORK)) {
  # ---- Figure S8 ----
  # Antigen-presentation pathway genes are retrieved from the current KEGG
  # hsa04612 definition. Paired colon samples are grouped according to whether
  # the patient's tumor carries a mutation in an antigen-presentation gene.
  # All displayed p-values are freshly calculated from the current data.

  suppressPackageStartupMessages({
    library(KEGGREST)
    library(maftools)
    library(dplyr)
    library(ggplot2)
    library(ggpubr)
  })

  # Current KEGG antigen-processing/presentation gene set
  kegg_gene_vector <- KEGGREST::keggGet("hsa04612")[[1]]$GENE

  antigen_genes <- unique(sub(
    ";.*",
    "",
    kegg_gene_vector[
      seq(2, length(kegg_gene_vector), by = 2)
    ]
  ))

  # Load TCRA-annotated cohort
  s8_maf <- read_panel_checkpoint(
    "annotated_merged_wsigCNV_wsigSNV_wTCRA.maf",
    "Figure S8"
  )

  # Colon specimens only
  s8_colon_maf <- subsetMaf(
    s8_maf,
    clinQuery = "SurgicalSite == 'colon'",
    mafObj = TRUE
  )

  # Paired patients only
  paired_maf <- subsetMaf(
    s8_colon_maf,
    clinQuery = "paired == '1'",
    mafObj = TRUE
  )

  s8_clinical <- data.frame(
    paired_maf@clinical.data
  )

  # Tumor samples carrying at least one mutation in the KEGG pathway
  mutated_samples <- unique(as.character(
    paired_maf@data$Tumor_Sample_Barcode[
      paired_maf@data$Hugo_Symbol %in% antigen_genes
    ]
  ))

  # Determine mutation status at the patient level from the tumor
  mutated_patients <- unique(
    s8_clinical$PatientId[
      s8_clinical$Class == "T" &
        s8_clinical$Tumor_Sample_Barcode %in% mutated_samples
    ]
  )

  # Build plotting groups
  figS8_data <- s8_clinical %>%
    mutate(
      sample_type = case_when(
        Class == "N" ~ "N",
        Class == "T" & PatientId %in% mutated_patients ~ "T_APMmt",
        Class == "T" ~ "T_APMwt"
      ),
      sample_type = factor(
        sample_type,
        levels = c("N", "T_APMmt", "T_APMwt")
      ),
      TCRA = as.numeric(TCRA)
    ) %>%
    filter(
      !is.na(sample_type),
      is.finite(TCRA)
    )

  # Pairwise comparisons shown in the figure
  tcra_range <- diff(range(figS8_data$TCRA, na.rm = TRUE))
  s8_contrasts <- data.frame(
    group1 = c(
      "N",
      "N",
      "T_APMmt"
    ),
    group2 = c(
      "T_APMmt",
      "T_APMwt",
      "T_APMwt"
    ),
    y.position = max(figS8_data$TCRA, na.rm = TRUE) +
      c(0.08, 0.18, 0.28) * tcra_range,
    stringsAsFactors = FALSE
  )

  # Two-sided Wilcoxon p-values calculated from the current data
  s8_contrasts$p_value <- vapply(
    seq_len(nrow(s8_contrasts)),
    function(i) {
      stats::wilcox.test(
        figS8_data$TCRA[
          figS8_data$sample_type == s8_contrasts$group1[i]
        ],
        figS8_data$TCRA[
          figS8_data$sample_type == s8_contrasts$group2[i]
        ],
        alternative = "two.sided",
        paired = FALSE,
        exact = FALSE
      )$p.value
    },
    numeric(1)
  )

  s8_contrasts$plot_label <- vapply(
    s8_contrasts$p_value,
    format_p,
    character(1),
    digits = 2,
    eps = .Machine$double.eps
  )

  # Record group sizes
  s8_contrasts$n_group1 <- vapply(
    s8_contrasts$group1,
    function(x) {
      sum(figS8_data$sample_type == x)
    },
    integer(1)
  )

  s8_contrasts$n_group2 <- vapply(
    s8_contrasts$group2,
    function(x) {
      sum(figS8_data$sample_type == x)
    },
    integer(1)
  )

  # Save calculated statistics
  write.csv(
    s8_contrasts,
    file.path(
      OUTPUT_ROOT,
      "FigS8_statistics.csv"
    ),
    row.names = FALSE
  )

  s8_display_labels <- c(
    N = "Normal samples",
    T_APMmt = paste0(
      "Tumors with mutations\n",
      "in the antigen presentation\n",
      "pathway"
    ),
    T_APMwt = paste0(
      "Tumors without mutations\n",
      "in the antigen presentation\n",
      "pathway"
    )
  )

  figS8 <- ggplot(
    figS8_data,
    aes(
      sample_type,
      TCRA,
      fill = sample_type
    )
  ) +
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0.7
    ) +
    geom_jitter(
      position = position_jitter(
        width = 0.08,
        height = 0,
        seed = 1234567
      ),
      size = 1,
      alpha = 0.5
    ) +
    ggpubr::stat_pvalue_manual(
      s8_contrasts,
      label = "plot_label",
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      tip.length = 0.012,
      bracket.size = 0.45,
      size = 3.5
    ) +
    scale_x_discrete(
      labels = s8_display_labels
    ) +
    scale_fill_manual(
      values = c(
        N = "#F2A3A3",
        T_APMmt = "#63C77A",
        T_APMwt = "#8FB5EB"
      )
    ) +
    scale_y_continuous(
      limits = c(0, 0.78),
      expand = expansion(
        mult = c(0, 0.01)
      )
    ) +
    labs(
      x = NULL,
      y = "TCRA T cell infiltration"
    ) +
    theme_bw(
      base_size = 10.5
    ) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        size = 6,
        lineheight = 0.92
      ),
      axis.title.y = element_text(
        size = 11.5
      ),
      panel.grid.minor = element_blank()
    )

  figS8_path <- save_gg(
    figS8,
    "FigS8_APM_mutations_and_TCRA.png",
    SUPPLEMENTARY_DIMENSIONS$figS8[["width"]],
    SUPPLEMENTARY_DIMENSIONS$figS8[["height"]]
  )

  if (interactive()) {
    print(figS8)
  }

} else {
  message(
    "Skipped Figure S8: ",
    "RUN_SUPPLEMENTARY && ALLOW_NETWORK is FALSE"
  )
}

display_cell_outputs(
  "FigS8_APM_mutations_and_TCRA.png"
)
