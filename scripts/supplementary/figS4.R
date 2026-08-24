#!/usr/bin/env Rscript
# figS4
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 61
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

if(isTRUE(RUN_SUPPLEMENTARY&&ALLOW_NETWORK)){
  
  # Purpose:
  #   Generate Figure S4 by comparing per-gene mutation-record frequencies in
  #   ancestry- and MSI-filtered TCGA COAD/READ tumors with CUIMC colon tumors.
  #   Adapted from archived workflow script 12_Unaffected_colon.R, lines 34-46 and
  #   89-114.
  #
  # Required files (default local paths):
  # - <repo>/data/raw/TCGA_ancestry.csv: TCGA sample ancestry table containing
  #   consensus_ancestry, indexed by TCGA patient barcode.
  # - <repo>/data/checkpoints/annotated_merged_wCNV.maf: serialized
  #   maftools::MAF containing CUIMC mutation records plus SurgicalSite and Class
  #   clinical fields.
  # - <repo>/data/raw/TCGA_MC3_cache/COAD_MC3.maf.rds: cached TCGA COAD MC3
  #   maftools::MAF. If absent, maftools::tcgaLoad downloads it from GitHub.
  # - <repo>/data/raw/TCGA_MC3_cache/READ_MC3.maf.rds: cached TCGA READ MC3
  #   maftools::MAF. If absent, maftools::tcgaLoad downloads it from GitHub.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw, including TCGA_MC3_cache.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  # - CRC_OUTPUT_ROOT overrides <repo>/results/figures.
  # - Network access is required only when either TCGA MC3 cache file is absent.
  #
  # Outputs:
  # - <repo>/results/figures/FigS4_CUIMC_TCGA_mutation_concordance.png:
  #   raster mutation-frequency comparison.
  # - <repo>/results/figures/FigS4_CUIMC_TCGA_mutation_concordance.pdf:
  #   vector comparison with the same dimensions and aspect ratio as the PNG.
  # - <repo>/results/figures/FigS4_gene_mutation_frequencies.csv: shared-gene
  #   CUIMC and TCGA mutation-record frequencies.
  # - <repo>/results/figures/FigS4_run_summary.csv: cohort sizes, variant
  #   counts, and Pearson correlation results.
  # - <repo>/data/raw/TCGA_MC3_cache/COAD_READ_primary_EUR_nonMSI_or_unknown.maf.rds:
  #   filtered combined TCGA checkpoint; COAD/READ cache files are also created
  #   here if they were absent.
  
  suppressPackageStartupMessages({
    library(maftools)
    library(ggplot2)
    library(ggrepel)
  })
  
  set.seed(1234567)
  
  project_root <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(project_root, "data", "raw"))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(project_root, "data", "checkpoints"))
  output_root <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(project_root, "results", "generated"))
  cache_root <- file.path(input_root, "TCGA_MC3_cache")
  
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)
  
  load_or_download_mc3 <- function(study) {
    cache_path <- file.path(cache_root, paste0(study, "_MC3.maf.rds"))
    if (file.exists(cache_path)) {
      return(readRDS(cache_path))
    }
    cohort <- tcgaLoad(study = study, source = "MC3", repo = "github")
    saveRDS(cohort, cache_path, compress = FALSE)
    cohort
  }
  
  coad_mc3 <- load_or_download_mc3("COAD")
  read_mc3 <- load_or_download_mc3("READ")
  coad_read_mc3 <- merge_mafs(list(coad_mc3, read_mc3))
  
  # Historical source (not executed): historical_scripts/12_Unaffected_colon.R, lines 34-46.
  # The historical object had sample_type_description. In the current
  # TCGAmutations MC3 object, sample type 01 in positions 14-15 of the TCGA
  # barcode is the equivalent "Primary Solid Tumor" designation.
  if ("sample_type_description" %in% names(coad_read_mc3@clinical.data)) {
    primary_samples <- coad_read_mc3@clinical.data$Tumor_Sample_Barcode[
      coad_read_mc3@clinical.data$sample_type_description == "Primary Solid Tumor"
    ]
  } else {
    primary_samples <- coad_read_mc3@clinical.data$Tumor_Sample_Barcode[
      substr(coad_read_mc3@clinical.data$Tumor_Sample_Barcode, 14, 15) == "01"
    ]
  }
  coad_read_mc3 <- subsetMaf(
    coad_read_mc3,
    tsb = primary_samples,
    mafObj = TRUE
  )
  
  tcga_ancestry <- read.csv(
    file.path(input_root, "TCGA_ancestry.csv"),
    row.names = 1,
    check.names = FALSE
  )
  tcga_patient <- substr(
    coad_read_mc3@clinical.data$Tumor_Sample_Barcode,
    1,
    12
  )
  coad_read_mc3@clinical.data$ancestry <- tcga_ancestry[
    tcga_patient,
    "consensus_ancestry"
  ]
  
  # The archived workflow filter was microsatellite_instability %in% c(NA, "NO").
  # The current MC3 cache spells missing values as bracketed strings, so convert
  # those values to NA before applying the same biological filter.
  msi <- as.character(coad_read_mc3@clinical.data$microsatellite_instability)
  msi[msi %in% c("[Not Available]", "[Unknown]", "", "NA")] <- NA_character_
  coad_read_mc3@clinical.data$microsatellite_instability <- msi
  keep_tcga <- coad_read_mc3@clinical.data$ancestry %in%
    c("eur", "eur_admix") &
    (
      is.na(coad_read_mc3@clinical.data$microsatellite_instability) |
        coad_read_mc3@clinical.data$microsatellite_instability == "NO"
    )
  coad_read_mc3_eur <- subsetMaf(
    coad_read_mc3,
    tsb = coad_read_mc3@clinical.data$Tumor_Sample_Barcode[keep_tcga],
    mafObj = TRUE
  )
  saveRDS(
    coad_read_mc3_eur,
    file.path(cache_root, "COAD_READ_primary_EUR_nonMSI_or_unknown.maf.rds"),
    compress = FALSE
  )
  
  # Use the exact CUIMC checkpoint named in 12_Unaffected_colon.R.
  nyc_all <- readRDS(file.path(checkpoint_root, "annotated_merged_wCNV.maf"))
  nyc_all <- subsetMaf(
    nyc_all,
    clinQuery = "SurgicalSite == 'colon'",
    mafObj = TRUE
  )
  nyc_t <- subsetMaf(nyc_all, clinQuery = "Class == 'T'", mafObj = TRUE)
  
  # Reproduce the archived workflow's per-gene mutation-row frequencies. These are
  # counts of mutation records divided by the number of cohort samples.
  mutated_genes_tcga <- table(as.character(coad_read_mc3_eur@data$Hugo_Symbol))
  mutated_genes_cuimc <- table(as.character(nyc_t@data$Hugo_Symbol))
  shared_genes <- intersect(names(mutated_genes_tcga), names(mutated_genes_cuimc))
  mutated_genes_tcga <- mutated_genes_tcga[shared_genes]
  mutated_genes_cuimc <- mutated_genes_cuimc[shared_genes]
  
  n_tcga <- nrow(coad_read_mc3_eur@clinical.data)
  n_cuimc <- nrow(nyc_t@clinical.data)
  to_plot <- data.frame(
    Gene = shared_genes,
    CUIMC = as.numeric(mutated_genes_cuimc) / n_cuimc,
    TCGA = as.numeric(mutated_genes_tcga) / n_tcga,
    stringsAsFactors = FALSE
  )
  to_plot$combined_frequency <- to_plot$CUIMC + to_plot$TCGA
  # These six gene names are declared Figure S4 presentation annotations. Map
  # each label by exact Gene identity so it cannot be attached to another point.
  s4_label_genes <- c("TTN", "APC", "TP53", "MUC16", "SYNE1", "KRAS")
  missing_s4_labels <- setdiff(s4_label_genes, to_plot$Gene)
  duplicated_s4_labels <- s4_label_genes[
    vapply(s4_label_genes, function(gene) sum(to_plot$Gene == gene) != 1L, logical(1))
  ]
  if (length(missing_s4_labels) || length(duplicated_s4_labels)) {
    stop(
      "Figure S4 label mapping failed. Missing: ",
      paste(missing_s4_labels, collapse = ", "),
      "; non-unique: ", paste(duplicated_s4_labels, collapse = ", ")
    )
  }
  to_plot$Label <- ifelse(to_plot$Gene %in% s4_label_genes, to_plot$Gene, "")
  to_plot$label_declared <- to_plot$Gene %in% s4_label_genes
  
  correlation <- cor.test(to_plot$CUIMC, to_plot$TCGA, method = "pearson")
# Format the p-value from the actual correlation test rather than hard-coding it.
  p_label <- format.pval(
    correlation$p.value,
    digits = 2,
    eps = .Machine$double.eps
  )

  correlation_label <- paste0(
    "R=",
    formatC(
      unname(correlation$estimate),
      format = "f",
      digits = 1
    ),
    ", p",
    if (startsWith(p_label, "<")) "" else "=",
    p_label
  )
  fig_s4 <- ggplot(to_plot, aes(CUIMC, TCGA, label = Label)) +
    geom_text_repel(
      max.overlaps = 20, seed = 1234567,
      min.segment.length = Inf, fontface = "bold", size = 4.1
    ) +
    geom_point(color = "purple", size = 1.8) +
    annotate(
      "text", x = -Inf, y = Inf, label = correlation_label,
      hjust = -0.10, vjust = 1.35, color = "#A00000",
      fontface = "bold", size = 5
    ) +
    labs(
      x = "Average # mutations in CUIMC",
      y = "Average # mutations in TCGA"
    ) +
    theme_classic(base_size = 16)
  
  figure_path <- file.path(
    output_root,
    "FigS4_CUIMC_TCGA_mutation_concordance.png"
  )
  figure_pdf_path <- file.path(
    output_root,
    "FigS4_CUIMC_TCGA_mutation_concordance.pdf"
  )
  ggsave(
    figure_path,
    fig_s4,
    width = 7,
    height = 6.5,
    dpi = 300,
    bg = "white"
  )
  ggsave(
    figure_pdf_path,
    fig_s4,
    width = 7,
    height = 6.5,
    bg = "white"
  )
  write.csv(
    to_plot,
    file.path(output_root, "FigS4_gene_mutation_frequencies.csv"),
    row.names = FALSE
  )
  write.csv(
    data.frame(
      cohort = c("TCGA COAD/READ EUR, non-MSI/unknown", "CUIMC colon tumor"),
      samples = c(n_tcga, n_cuimc),
      variants = c(nrow(coad_read_mc3_eur@data), nrow(nyc_t@data)),
      pearson_r = c(unname(correlation$estimate), NA_real_),
      pearson_p = c(correlation$p.value, NA_real_)
    ),
    file.path(output_root, "FigS4_run_summary.csv"),
    row.names = FALSE
  )
  
  if (interactive()) print(fig_s4)
  message("Figure S4: ", figure_path)
  message(
    "TCGA samples = ", n_tcga,
    "; CUIMC samples = ", n_cuimc,
    "; shared genes = ", nrow(to_plot),
    "; Pearson r = ", signif(unname(correlation$estimate), 4),
    "; ", format_p(correlation$p.value)
  )
}else{
  message("Skipped scripts/supplementary/figS4.R: RUN_SUPPLEMENTARY&&ALLOW_NETWORK is FALSE")
}

# Embed this cell's canonical output(s) directly below the generating code.
display_cell_outputs(c("FigS4_CUIMC_TCGA_mutation_concordance.png"))
