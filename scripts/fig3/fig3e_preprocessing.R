#!/usr/bin/env Rscript
# fig3e preprocessing
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 42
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
  # Generate Figure 3E from archived workflow script 13_metagenomic_QCn.R using its
  # cohort rebuild, taxonomy reconciliation, Fisher tests, and plot assembly.
  #
  # Required files (default local paths):
  # - <repo>/data/checkpoints/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf
  #   Serialized CUIMC maftools::MAF clinical checkpoint.
  # - <repo>/data/raw/bracken.biom
  #   CUIMC Bracken counts and seven-rank taxonomy.
  # - <repo>/data/raw/goldData.xlsx
  #   Taxonomy fallback table; sheet 4 supplies organism names and NCBI taxids.
  # - <repo>/data/raw/41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.xlsx
  #   AC-ICAM/SIDRA full-taxonomy abundance table, sheet 17.1_Full_taxonomy.
  # - <repo>/data/raw/41591_2023_2324_MOESM4_ESM.xlsx
  #   AC-ICAM/SIDRA clinical metadata from sheets 3, 4, 10, and 18.
  # - <repo>/data/raw/tcga_metagenomic
  # - <repo>/data/raw/sidra_metagenomic
  #   Delivered serialized comparison microbiomes and their taxonomy snapshot.
  # - <repo>/data/raw/GOMS.csv
  #   Species-level immunotherapy response/nonresponse annotations.
  # - <repo>/data/raw/accessionTaxa.sql
  #   taxonomizr taxonomy database cache; prepareDatabase() creates/downloads it
  #   in the raw-input directory when it is absent.
  #
  # Path configuration:
  # - Repository root: CRC_REPO_ROOT, otherwise the current working directory.
  # - Raw inputs: CRC_INPUT_ROOT, otherwise <repo>/data/raw.
  # - Checkpoints: CRC_CHECKPOINT_ROOT, otherwise <repo>/data/checkpoints.
  # - Results: CRC_OUTPUT_ROOT, otherwise <repo>/results/figures.
  #
  # Outputs:
  # - <results>/Fig3e_CUIMC_vs_ACICAM.{png,pdf}
  # - <results>/Fig3e_CUIMC_vs_ACICAM_statistics.csv
  # - <results>/Fig3e_current_to_publication_taxonomy_profile_map.csv
  # - <results>/clean13_cuimc_metagenomic.rds (used by Figure S10)
  #
  # Local compatibility changes use current mia/taxonomizr APIs and explicitly
  # resolve tcga_ea as CUIMC and tcga_aa as SIDRA/AC-ICAM.
  
  suppressPackageStartupMessages({
    library(phyloseq)
    library(ggplot2)
    library(mia)
    library(taxonomizr)
    library(readxl)
    library(stringr)
    library(ggpubr)
    library(ggrepel)
    library(cowplot)
    library(SummarizedExperiment)
    library(TreeSummarizedExperiment)
  })
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  INPUT_ROOT <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  OUTPUT_ROOT <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(PROJECT_ROOT, "results", "figures"))
  dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
  TAXONOMY_DB <- file.path(INPUT_ROOT, "accessionTaxa.sql")
  
  # Match the wide 14:8 geometry used by archived workflow script 13. The extra
  # horizontal room leaves space for the publication-visible species labels.
  FIG3E_WIDTH_IN <- 14
  FIG3E_HEIGHT_IN <- 8
  FINAL_PNG_DPI <- 300
  
  # Inputs: the CUIMC MAF/Bracken pair, AC-ICAM source workbooks, archived workflow
  # taxonomy checkpoints, and GOMS response annotations under INPUT_ROOT.
  goldData <- data.frame(read_excel(
    file.path(INPUT_ROOT, "goldData.xlsx"),
    sheet = 4,
    col_types = "text",
    .name_repair = "unique_quiet"
  ), check.names = FALSE)
  
  # Semantic equivalent of get_taxID() from clean 13_metagenomic_QCn.R.
  # Compatibility repair: current taxonomizr no longer returns numeric taxids as
  # getTaxonomy() row names, so retain getId() output explicitly. The clean
  # script's goldData fallback and canonical taxonomy replacement are unchanged.
  get_taxID <- function(tse) {
    is_tse <- is(tse, "TreeSummarizedExperiment")
    if (!file.exists(TAXONOMY_DB)) prepareDatabase(TAXONOMY_DB)
    input_species <- if (is_tse) {
      as.character(rowData(tse)$Species)
    } else {
      as.character(tse)
    }
    taxa_id <- getId(input_species, TAXONOMY_DB)
    for (i in which(is.na(taxa_id))) {
      matches <- grep(input_species[i], goldData$`ORGANISM SPECIES`)
      tax_id_counts <- sort(
        table(goldData[matches, "ORGANISM NCBI TAX ID", drop = TRUE]),
        decreasing = TRUE
      )
      if (length(tax_id_counts)) {
        taxa_id[i] <- names(tax_id_counts)[1]
      }
    }
  
    taxa2 <- data.frame(
      getTaxonomy(taxa_id, TAXONOMY_DB),
      stringsAsFactors = FALSE
    )
    taxa2$species <- ifelse(
      is.na(taxa2$species),
      input_species,
      taxa2$species
    )
    names_species_updated <- taxa2$species
  
    if (is_tse) {
      rowData(tse)$Domain <- ifelse(
        is.na(taxa2$domain), rowData(tse)$Domain, taxa2$domain
      )
      rowData(tse)$Phylum <- ifelse(
        is.na(taxa2$phylum), rowData(tse)$Phylum, taxa2$phylum
      )
      rowData(tse)$Class <- ifelse(
        is.na(taxa2$class), rowData(tse)$Class, taxa2$class
      )
      rowData(tse)$Order <- ifelse(
        is.na(taxa2$order), rowData(tse)$Order, taxa2$order
      )
      rowData(tse)$Family <- ifelse(
        is.na(taxa2$family), rowData(tse)$Family, taxa2$family
      )
      rowData(tse)$Genus <- ifelse(
        is.na(taxa2$genus), rowData(tse)$Genus, taxa2$genus
      )
      rowData(tse)$Species <- taxa2$species
      rowData(tse) <- rowData(tse)[,
        c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
        drop = FALSE
      ]
      tse <- agglomerateByRank(tse, rank = "Species", onRankOnly = TRUE)
      return(tse)
    }
    names_species_updated
  }
  
  # Copied from microbial_functions.R; only biom_file_path is localized.
  # `importBIOM()` was renamed to `loadFromBiom()` in the installed mia release.
  importBIOM <- mia::loadFromBiom
  remove_low_prev_taxas <- function(
    tse,
    rank_ = "Genus",
    prevalence_ = 0.05
  ) {
    # Existing pa values are not consumed after this aggregation: they are
    # recomputed from counts immediately below. Suppress only that known warning.
    tse <- suppressWarnings(agglomerateByRank(tse, rank = rank_)) |>
  
      transformAssay(
        assay.type = "counts",
        method = "pa",
        MARGIN = "samples"
      ) |>
      subsetByPrevalentFeatures(
        detection = 0,
        prevalence = prevalence_,
        assay.type = "pa"
      )
    tse <- tse[, colSums(assay(tse, "pa")) > 0]
    tse <- transformAssay(tse, method = "relabundance")
    tse <- transformAssay(tse, method = "pa")
    tse
  }
  
  import_microbiome_NYC_clean13 <- function(maf_path) {
    biom_file_path <- file.path(INPUT_ROOT, "bracken.biom")
    se <- importBIOM(biom_file_path)
    rowdata_modified <- BiocParallel::bplapply(
      rowData(se),
      FUN = stringr::str_remove,
      pattern = ".*[kpcofgs]__"
    )
    rowdata_modified <- S4Vectors::DataFrame(rowdata_modified)
    rowdata_modified$taxonomy7 <- paste(
      rowdata_modified$taxonomy6,
      rowdata_modified$taxonomy7
    )
    rowData(se) <- rowdata_modified
    names(rowData(se)) <- c(
      "Domain", "Phylum", "Class", "Order",
      "Family", "Genus", "Species"
    )
  
    NYC_all <- readRDS(maf_path)
    clini_NYC <- data.frame(NYC_all@clinical.data)
    clini_NYC$microbial_reads <- colSums(assay(se))[
      clini_NYC$Tumor_Sample_Barcode
    ]
    rm(NYC_all)
    sample_meta <- clini_NYC
    rownames(sample_meta) <- sample_meta$Tumor_Sample_Barcode
    sample_meta <- sample_meta[rownames(se@colData), ]
    sample_meta <- S4Vectors::DataFrame(sample_meta)
    sample_meta$pks_reads_presence <- 1 * (
      as.numeric(sample_meta$pks_reads) > 0
    )
    colData(se) <- sample_meta
    se <- subsetTaxa(se, rowData(se)$Species != "Homo sapiens")
    se <- subsetSamples(se, colData(se)$Class %in% c("T", "N"))
    se <- subsetSamples(se, colData(se)$SurgicalSite %in% c("colon"))
    se <- transformAssay(se, method = "relabundance")
    se <- transformAssay(se, method = "pa")
    se
  }
  
  # SIDRA/AC-ICAM rebuild copied from clean script 13.
  # `importMetaPhlAn()` was renamed to `loadFromMetaphlan()` in the installed
  # mia release; the latter is the package current MetaPhlAn importer.
  importMetaPhlAn <- mia::loadFromMetaphlan
  file_path <- readxl::read_excel(
    file.path(INPUT_ROOT, "41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.xlsx"),
    sheet = "17.1_Full_taxonomy",
    skip = 1,
    .name_repair = "unique_quiet"
  )
  file_path[, 2:168] <- file_path[, 2:168] * 100
  colnames(file_path)[1] <- "clade_name"
  sidra_metaphlan_path <- tempfile("fig3e_sidra_", fileext = ".txt")
  write.table(
    file_path,
    sidra_metaphlan_path,
    quote = FALSE,
    row.names = FALSE,
    sep = "\t"
  )
  
  sidra <- importMetaPhlAn(sidra_metaphlan_path)
  unlink(sidra_metaphlan_path)
  sidra <- transformAssay(sidra, method = "relabundance")
  sidra <- transformAssay(sidra, method = "pa")
  colnames(rowData(sidra)) <- str_to_title(colnames(rowData(sidra)))
  # Older mia returned this rank as Domain; current mia calls it Kingdom.
  colnames(rowData(sidra))[colnames(rowData(sidra)) == "Kingdom"] <- "Domain"
  rowData(sidra)$Species <- gsub(".*__", "", rowData(sidra)$Species)
  rowData(sidra)$Species <- gsub("_", " ", rowData(sidra)$Species)
  rowData(sidra)$Genus <- gsub(".*__", "", rowData(sidra)$Genus)
  rowData(sidra)$Genus <- gsub("_", " ", rowData(sidra)$Genus)
  rowData(sidra)$Family <- gsub(".*__", "", rowData(sidra)$Family)
  rowData(sidra)$Family <- gsub("_", " ", rowData(sidra)$Family)
  
  file_path <- data.frame(readxl::read_excel(
    file.path(INPUT_ROOT, "41591_2023_2324_MOESM4_ESM.xlsx"),
    sheet = 4,
    skip = 1,
    .name_repair = "unique_quiet"
  ))
  file_path2 <- data.frame(readxl::read_excel(
    file.path(INPUT_ROOT, "41591_2023_2324_MOESM4_ESM.xlsx"),
    sheet = 3,
    skip = 1,
    .name_repair = "unique_quiet"
  ))
  file_path3 <- data.frame(readxl::read_excel(
    file.path(INPUT_ROOT, "41591_2023_2324_MOESM4_ESM.xlsx"),
    sheet = 18,
    skip = 1,
    .name_repair = "unique_quiet"
  ))
  file_path4 <- data.frame(readxl::read_excel(
    file.path(INPUT_ROOT, "41591_2023_2324_MOESM4_ESM.xlsx"),
    sheet = 10,
    skip = 1,
    .name_repair = "unique_quiet"
  ))
  file_path <- merge(file_path, file_path2, by = "Patient_ID", all = TRUE)
  file_path <- merge(file_path, file_path3, by = "Patient_ID", all = TRUE)
  file_path <- merge(file_path, file_path4, by = "Patient_ID", all = TRUE)
  file_path$Class <- file_path$Tissue.x
  file_path$msin <- as.factor(file_path$MSI)
  file_path$Tumor_Sample_Barcode <- paste0(file_path$Sample, "-D-02")
  file_path$tumor_location4 <- NA
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "ceceum"
  ] <- "right"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "colon ascendens"
  ] <- "right"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "colon descendens"
  ] <- "left"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "colon sigmoideum"
  ] <- "left"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "colon transversum"
  ] <- NA
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "flexura hepatica"
  ] <- "right"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "flexura lienalis"
  ] <- "right"
  file_path$tumor_location4[
    file_path$Tumor_anatomic_location == "rectosigmoideum"
  ] <- "left"
  file_path$TCRA <- file_path$MiXCR_Clonality
  metadata_ <- file_path
  rownames(metadata_) <- file_path$Tumor_Sample_Barcode
  colData(sidra) <- S4Vectors::DataFrame(metadata_[colnames(sidra), ])
  sidra <- remove_low_prev_taxas(
    sidra,
    rank_ = "Species",
    prevalence_ = 0.03
  )
  
  sidra_renames <- c(
    "Burkholderiales bacterium 1 1 47" = "Burkholderiales bacterium 1_1_47",
    "Clostridiales bacterium 1 7 47FAA" = "Clostridiales bacterium 1_7_47FAA",
    "Erysipelotrichaceae bacterium 6 1 45" = "Erysipelotrichaceae bacterium 6_1_45",
    "Streptococcus mitis oralis pneumoniae" = "Streptococcus mitis",
    "Lachnospiraceae bacterium 1 1 57FAA" = "Lachnospiraceae bacterium 1_1_57FAA",
    "Lachnospiraceae bacterium 2 1 58FAA" = "Lachnospiraceae bacterium 2_1_58FAA",
    "Lachnospiraceae bacterium 3 1 46FAA" = "Lachnospiraceae bacterium 3_1_46FAA",
    "Lachnospiraceae bacterium 3 1 57FAA CT1" = "Lachnospiraceae bacterium 3_1_57FAA_CT1",
    "Lachnospiraceae bacterium 5 1 63FAA" = "Lachnospiraceae bacterium 5_1_63FAA",
    "Lachnospiraceae bacterium 7 1 58FAA" = "Lachnospiraceae bacterium 7_1_58FAA",
    "Lachnospiraceae bacterium 8 1 57FAA" = "Lachnospiraceae bacterium 8_1_57FAA",
    "Lachnospiraceae bacterium 2 1 46FAA" = "Lachnospiraceae bacterium 2_1_46FAA",
    "Lachnospiraceae bacterium 5 1 57FAA" = "Lachnospiraceae bacterium 5_1_57FAA",
    "Bacteroidales bacterium ph8" = "Alistipes obesi"
  )
  for (old_name in names(sidra_renames)) {
    rowData(sidra)$Species[
      rowData(sidra)$Species == old_name
    ] <- sidra_renames[[old_name]]
  }
  rowData(sidra)[["Clade_name"]] <- NULL
  rowData(sidra)[["strain"]] <- NULL
  sidra <- get_taxID(sidra)
  
  # CUIMC rebuild copied from clean script 13.
  maf_path <- file.path(
    CHECKPOINT_ROOT,
    "annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf"
  )
  cuimc <- import_microbiome_NYC_clean13(maf_path)
  cuimc <- remove_low_prev_taxas(
    cuimc,
    rank_ = "Species",
    prevalence_ = 0.03
  )
  cuimc_renames <- c(
    "Lachnoclostridium [Clostridium] scindens" = "Clostridium scindens",
    "Mediterraneibacter [Ruminococcus] gnavus" = "Ruminococcus gnavus",
    "Mediterraneibacter [Ruminococcus] lactaris" = "Ruminococcus lactaris",
    "Mediterraneibacter [Ruminococcus] torques" = "Ruminococcus torques",
    "Thomasclavelia [Clostridium] innocuum" = "Clostridium innocuum"
  )
  for (old_name in names(cuimc_renames)) {
    rowData(cuimc)$Species[
      rowData(cuimc)$Species == old_name
    ] <- cuimc_renames[[old_name]]
  }
  cuimc <- get_taxID(cuimc)
  tcga <- readRDS(file.path(INPUT_ROOT, "tcga_metagenomic"))
  
  # Recover the delivered taxonomy snapshot from the historical workflow-supplied
  # sidra_metagenomic checkpoint. Raw AC-ICAM samples and PA profiles are
  # identical, so a unique complete presence/absence profile provides the row map;
  # no manual species alias table is used. All 63 Figure 3E taxa map uniquely.
  sidra_publication <- readRDS(
    file.path(INPUT_ROOT, "sidra_metagenomic")
  )
  profile_samples <- intersect(
    colnames(sidra),
    colnames(sidra_publication)
  )
  profile_key <- function(x) {
    apply(x, 1, paste0, collapse = "")
  }
  current_key <- profile_key(
    assay(sidra, "pa")[, profile_samples, drop = FALSE]
  )
  publication_key <- profile_key(
    assay(sidra_publication, "pa")[, profile_samples, drop = FALSE]
  )
  publication_index <- match(current_key, publication_key)
  publication_duplicate <- duplicated(publication_key) |
    duplicated(publication_key, fromLast = TRUE)
  unique_profile_match <- !is.na(publication_index) &
    !publication_duplicate[publication_index]
  taxonomy_map <- data.frame(
    current_species = as.character(rowData(sidra)$Species),
    current_genus = as.character(rowData(sidra)$Genus),
    publication_species = NA_character_,
    publication_genus = NA_character_,
    unique_profile_match = unique_profile_match
  )
  taxonomy_map$publication_species[unique_profile_match] <-
    as.character(rowData(sidra_publication)$Species)[
      publication_index[unique_profile_match]
    ]
  taxonomy_map$publication_genus[unique_profile_match] <-
    as.character(rowData(sidra_publication)$Genus)[
      publication_index[unique_profile_match]
    ]
  write.csv(
    taxonomy_map,
    file.path(
      OUTPUT_ROOT,
      "Fig3e_current_to_publication_taxonomy_profile_map.csv"
    ),
    row.names = FALSE
  )
  
  apply_publication_taxonomy <- function(tse) {
    map_index <- match(
      as.character(rowData(tse)$Species),
      taxonomy_map$current_species
    )
    matched <- !is.na(map_index) &
      taxonomy_map$unique_profile_match[map_index]
    rowData(tse)$Species[matched] <-
      taxonomy_map$publication_species[map_index[matched]]
    rowData(tse)$Genus[matched] <-
      taxonomy_map$publication_genus[map_index[matched]]
    # Downstream prevalence uses pa > 0, so aggregation preserves presence.
    suppressWarnings(agglomerateByRank(
      tse, rank = "Species", onRankOnly = TRUE
    ))
  }
  to_publication_name <- function(x) {
    map_index <- match(x, taxonomy_map$current_species)
    matched <- !is.na(map_index) &
      taxonomy_map$unique_profile_match[map_index]
    x[matched] <- taxonomy_map$publication_species[map_index[matched]]
    x
  }
  cuimc <- apply_publication_taxonomy(cuimc)
  sidra <- apply_publication_taxonomy(sidra)
  
  saveRDS(
    cuimc,
    file.path(OUTPUT_ROOT, "clean13_cuimc_metagenomic.rds")
  )
  
  # Category definitions copied verbatim from clean script 13.
  GOMS <- read.csv(file.path(INPUT_ROOT, "GOMS.csv"))
  response_bact <- to_publication_name(
    get_taxID(GOMS[GOMS$Response == "R", "Species"])
  )
  nonresponse_bact <- to_publication_name(
    get_taxID(GOMS[GOMS$Response == "NR", "Species"])
  )
  lumen_bact_g <- c(
    "Roseburia", "Prevotella", "Unclassified Victivallaceae",
    "Selenomonas", "Clostridium", "Ruminococcus", "Coprococcus",
    "Clostridium", "Mediterraneibacter", "Blautia", "Dorea",
    "Unclassified Erysipelotrichaeae", "Faecalibacterium",
    "Megasphaera", "Bulleidia", "Collinsella", "Dialister", "Weissella",
    "Streptococcus", "Lactobacillus", "Slackia", "Methanosphaera",
    "Acidaminococcus"
  )
  lumen_bact_s <- unique(c(
    rowData(cuimc)$Species[rowData(cuimc)$Genus %in% lumen_bact_g],
    rowData(tcga)$Species[rowData(tcga)$Genus %in% lumen_bact_g],
    rowData(sidra)$Species[rowData(sidra)$Genus %in% lumen_bact_g]
  ))
  
  # The clean snapshot uses stale names here. Surrounding labels and the paper
  # resolve them unambiguously: tcga_ea is CUIMC and tcga_aa is SIDRA/AC-ICAM.
  tcga_ea <- cuimc
  tcga_aa <- sidra
  
  # Figure 3E statistics copied from clean script 13.
  cuimc2 <- suppressWarnings(agglomerateByRank(
    tcga_ea,
    rank = "Species",
    onRankOnly = TRUE
  ))
  sidra2 <- suppressWarnings(agglomerateByRank(
    tcga_aa,
    rank = "Species",
    onRankOnly = TRUE
  ))
  bact_incommon <- intersect(
    rowData(tcga_ea)$Species,
    rowData(tcga_aa)$Species
  )
  data_bact <- data.frame(
    species = bact_incommon,
    relabundance_WGS_SIDRA =
      colSums(t(assay(sidra2)) > 0)[bact_incommon] /
        length(colnames(assay(sidra2))),
    relabundance_WES_CUIMC =
      colSums(t(assay(cuimc2)) > 0)[bact_incommon] /
        length(colnames(assay(cuimc2)))
  )
  data_bact$relabundance_WGS_SIDRA[
    is.na(data_bact$relabundance_WGS_SIDRA)
  ] <- 0
  data_bact$relabundance_WES_CUIMC[
    is.na(data_bact$relabundance_WES_CUIMC)
  ] <- 0
  data_bact$lumen_or_bact <- "other"
  data_bact[
    data_bact$species %in% response_bact,
    "lumen_or_bact"
  ] <- "response_bact"
  data_bact[
    data_bact$species %in% nonresponse_bact,
    "lumen_or_bact"
  ] <- "nonresponse_bact"
  data_bact[
    data_bact$species %in% c(lumen_bact_s, lumen_bact_g),
    "lumen_or_bact"
  ] <- "lumen"
  
  df_ <- data.frame(
    a = data_bact$relabundance_WGS_SIDRA * ncol(sidra2),
    b = data_bact$relabundance_WES_CUIMC * ncol(cuimc2),
    c = ncol(sidra2) -
      data_bact$relabundance_WGS_SIDRA * ncol(sidra2),
    d = ncol(cuimc2) -
      data_bact$relabundance_WES_CUIMC * ncol(cuimc2)
  )
  rownames(df_) <- data_bact$species
  row_fisher <- function(row, alt = "two.sided", cnf = 0.95) {
    f <- fisher.test(
      matrix(row, nrow = 2),
      alternative = alt,
      conf.level = cnf
    )
    c(
      row,
      p_val = f$p.value,
      or = f$estimate[[1]],
      or_ll = f$conf.int[1],
      or_ul = f$conf.int[2]
    )
  }
  p_df_raw <- data.frame(t(apply(df_, 1, row_fisher)))
  p_df <- p_df_raw
  p_df$tax_name <- rownames(p_df)
  p_df$current_tax_name <- taxonomy_map$current_species[
    match(p_df$tax_name, taxonomy_map$publication_species)
  ]
  p_df$publication_taxonomy_profile_match <- !is.na(
    p_df$current_tax_name
  )
  p_df$lumen_or_not <- data_bact$lumen_or_bact
  p_df$minuslogpval <- -log(p_df$p_val)
  p_df$logor <- log(p_df$or)
  p_df$names <- rownames(p_df)
  p_df$included_in_density <- p_df$lumen_or_not != "other"
  # Archived workflow script 13 passes every taxon name to ggrepel. Which labels remain
  # visible is determined by the collision solver, not a curated paper list.
  p_df$plot_label <- p_df$names
  # Retain a single canonical statistics table for every taxon in the panel.
  write.csv(
    p_df,
    file.path(OUTPUT_ROOT, "Fig3e_CUIMC_vs_ACICAM_statistics.csv"),
    row.names = FALSE
  )
  
  # Plot block follows archived workflow script 13 lines 418-447. The Fisher tests still
  # use every shared taxon. The publication display makes the unannotated "other"
  # taxa hollow and shows density curves only for the three annotated bacterial
  # sets; this is a presentation choice and does not filter the analysis.
  figure3e_colors <- c(
    nonresponse_bact = "salmon",
    response_bact = "#56B4E9",
    lumen = "#E69F00"
  )
  figure3e_labels <- c(
    nonresponse_bact = "ICI-nonresponder\nassociated bacterias",
    response_bact = "ICI-responder\nassociated bacterias",
    lumen = "Lumen associated\nbacterias"
  )
  density_groups <- names(figure3e_colors)
  density_data <- p_df[
    p_df$lumen_or_not %in% density_groups,
    ,
    drop = FALSE
  ]
  # ggdensity() maps an unnamed palette in factor-level order. Without this
  # explicit factor, it alphabetizes the character groups (lumen, nonresponse,
  # response), which assigns the correct three colors to the wrong curves.
  density_data$lumen_or_not <- factor(
    density_data$lumen_or_not,
    levels = density_groups
  )
  
  p <- ggplot(p_df, aes(x = logor, y = minuslogpval)) +
    geom_point(
      data = p_df[p_df$lumen_or_not == "other", , drop = FALSE],
      shape = 21,
      fill = "white",
      color = "grey65",
      size = 3,
      stroke = 0.35,
      alpha = 0.9
    ) +
    geom_point(
      data = p_df[p_df$lumen_or_not %in% density_groups, , drop = FALSE],
      aes(color = lumen_or_not),
      size = 3,
      stroke = 0.1,
      alpha = 0.9
    ) +
    scale_color_manual(values = figure3e_colors, guide = "none") +
    geom_text_repel(
      aes(label = plot_label),
      size = 3,
      seed = 42,
      box.padding = 0.5,
      max.overlaps = 10,
      nudge_x = 0.15,
      nudge_y = 0.5,
      color = "grey50"
    ) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      panel.background = element_blank(),
      axis.line = element_line(colour = "black")
    ) +
    geom_hline(yintercept = 5, color = "red", linewidth = 0.1)
  
  # The source code supplies four groups to ggdensity(), but the paper shows only
  # three curves. Excluding "other" here reconciles the executable source with the
  # published visual: those taxa remain in the test and as hollow scatter points.
  xplot <- ggdensity(
    density_data,
    "logor",
    fill = "lumen_or_not",
    palette = unname(figure3e_colors)
  ) + clean_theme() + rremove("legend")
  
  # The manuscript uses circular colored markers in a single legend row rather
  # than ggplot's default rectangular density keys. Build that key separately so
  # the density geometry and its data remain untouched.
  legend_source <- ggplot(
    data.frame(
      group = factor(density_groups, levels = density_groups),
      x = seq_along(density_groups),
      y = 1
    ),
    aes(x = x, y = y, color = group)
  ) +
    geom_point(size = 4) +
    scale_color_manual(
      values = figure3e_colors,
      breaks = density_groups,
      labels = figure3e_labels,
      name = NULL
    ) +
    guides(color = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_void() +
    theme(
      legend.position = "top",
      legend.justification = "center",
      legend.direction = "horizontal",
      legend.text = element_text(size = 11),
      legend.key.width = grid::unit(6, "mm"),
      legend.spacing.x = grid::unit(7, "mm")
    )
  legend_plot <- get_legend(legend_source)
  sp <- p
  plt_ <- plot_grid(
    legend_plot,
    xplot,
    sp,
    ncol = 1,
    align = "v",
    axis = "lr",
    rel_heights = c(0.28, 1, 2)
  )
  suppressWarnings(ggsave(
    file.path(OUTPUT_ROOT, "Fig3e_CUIMC_vs_ACICAM.pdf"),
    plt_,
    width = FIG3E_WIDTH_IN,
    height = FIG3E_HEIGHT_IN
  ))
  suppressWarnings(ggsave(
    file.path(OUTPUT_ROOT, "Fig3e_CUIMC_vs_ACICAM.png"),
    plt_,
    width = FIG3E_WIDTH_IN,
    height = FIG3E_HEIGHT_IN,
    dpi = FINAL_PNG_DPI,
    bg = "white"
  ))
  
  message(
    "Clean script 13 Figure 3E complete: ",
    nrow(p_df),
    " shared taxa; ",
    ncol(cuimc2),
    " CUIMC samples; ",
    ncol(sidra2),
    " AC-ICAM samples."
  )
}else{
  message("Skipped scripts/fig3/fig3e_preprocessing.R: RUN_MAIN_FIGURES is FALSE")
}

# Embed only the canonical publication output(s) below the generating code.
display_cell_outputs(c("Fig3e_CUIMC_vs_ACICAM.png"))
