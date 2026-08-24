#!/usr/bin/env Rscript
# 02 purity ccf hypermutator
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 13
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

if(isTRUE(REBUILD_CHECKPOINTS)){
  
  # Purpose:
  #   Curate purity/ploidy and TCRA copy number, calculate mutation CCF and
  #   clonality, and add sample-level clonality counts.
  #
  # Required files (default local paths):
  # - <repo>/data/raw/Purity_ploidies.txt: sample purity, ploidy, and em_flag.
  # - <repo>/data/raw/all_TCRA_cnvs.txt: headerless table with sample in column 1
  #   and TCRA-locus copy number in column 6.
  # - <repo>/data/raw/to_compute_ccf.txt: headerless sample, chromosome, start,
  #   end, total CN, minor CN, cellular fraction, and allele fields.
  # - <repo>/data/checkpoints/raw_filtered_with_clinical_metadata.rds:
  #   filtered maftools::MAF produced by runner 01.
  #
  # Path configuration:
  # - CRC_REPO_ROOT overrides <repo>; otherwise the current directory is used.
  # - CRC_INPUT_ROOT overrides <repo>/data/raw.
  # - CRC_CHECKPOINT_ROOT overrides <repo>/data/checkpoints.
  #
  # Outputs:
  # - <repo>/data/checkpoints/curated_purities_ploidies_cnvs.csv.
  # - <repo>/data/checkpoints/annotated_merged_wCCF_preselection.maf:
  #   384-specimen CCF-annotated intermediate before best-specimen selection.
  
  suppressPackageStartupMessages({
    library(maftools)
    library(facetsSuite)
    library(data.table)
  })
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  input_root <- Sys.getenv("CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw"))
  checkpoint_root <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  
  # Adapted from historical_scripts/10_CNV_benchmark.R. The supplied all_cnvs.txt
  # contains both rounded and unrounded copy number, so column 7 is the segVal
  # used by the archived workflow's benchmark logic.
  purities_raw <- read.delim(
    file.path(input_root, "Purity_ploidies.txt"),
    check.names = FALSE
  )
  purities_ploidies <- as.data.frame(t(purities_raw)[-1, ], stringsAsFactors = FALSE)
  colnames(purities_ploidies) <- c("purity", "ploidy", "em_flag")
  purities_ploidies$purity <- as.numeric(purities_ploidies$purity)
  purities_ploidies$ploidy <- as.numeric(purities_ploidies$ploidy)
  
  random_pp <- purities_ploidies[grepl("\\.random\\.match$", rownames(purities_ploidies)), ]
  rownames(random_pp) <- sub("\\.random\\.match$", "", rownames(random_pp))
  curated_pp <- purities_ploidies[!grepl("\\.random\\.match$", rownames(purities_ploidies)), ]
  curated_pp <- rbind(
    curated_pp,
    random_pp[setdiff(rownames(random_pp), rownames(curated_pp)), , drop = FALSE]
  )
  curated_pp$purity[is.na(curated_pp$purity)] <- 1
  
  tcra_cn <- read.table(
    file.path(input_root, "all_TCRA_cnvs.txt"),
    quote = "\"",
    comment.char = ""
  )
  tcra_curated <- tcra_cn[!grepl("\\.random\\.match$", tcra_cn$V1), ]
  tcra_random <- tcra_cn[grepl("\\.random\\.match$", tcra_cn$V1), ]
  tcra_random$V1 <- sub("\\.random\\.match$", "", tcra_random$V1)
  tcra_curated <- aggregate(V6 ~ V1, data = tcra_curated, max)
  tcra_random <- aggregate(V6 ~ V1, data = tcra_random, max)
  tcra_curated <- rbind(
    tcra_curated,
    tcra_random[!tcra_random$V1 %in% tcra_curated$V1, , drop = FALSE]
  )
  rownames(tcra_curated) <- tcra_curated$V1
  
  curated <- data.frame(
    curated_pp,
    cnv = tcra_curated[rownames(curated_pp), "V6"],
    check.names = FALSE
  )
  write.csv(curated, file.path(checkpoint_root, "curated_purities_ploidies_cnvs.csv"))
  message("Curated purity/ploidy rows: ", nrow(curated))
  
  # Adapted from historical_scripts/01_Hypermutator_detection.R.
  cohort <- readRDS(file.path(checkpoint_root, "raw_filtered_with_clinical_metadata.rds"))
  mutations <- rbindlist(
    list(as.data.table(cohort@data), as.data.table(cohort@maf.silent)),
    fill = TRUE,
    use.names = TRUE
  )
  if (!"t_vaf" %in% names(mutations)) {
    mutations[, t_vaf := as.numeric(t_alt_count) / as.numeric(t_depth)]
  }
  
  segments <- read.table(
    file.path(input_root, "to_compute_ccf.txt"),
    quote = "\"",
    comment.char = "",
    fill = TRUE
  )
  colnames(segments) <- c("sample", "chrom", "start", "end", "tcn.em", "lcn.em", "cf.em", "A")
  segments[segments$cf.em == ".", "cf.em"] <- "1"
  segments[segments$lcn.em == ".", "lcn.em"] <- "1"
  numeric_columns <- c("start", "end", "tcn.em", "lcn.em", "cf.em")
  segments[numeric_columns] <- lapply(segments[numeric_columns], as.numeric)
  
  sample_ids <- unique(as.character(mutations$Tumor_Sample_Barcode))
  annotate_one_sample <- function(sample_id) {
    sample_maf <- mutations[Tumor_Sample_Barcode == sample_id]
    segment_id <- if (sample_id %in% segments$sample) {
      sample_id
    } else if (paste0(sample_id, ".random.match") %in% segments$sample) {
      paste0(sample_id, ".random.match")
    } else {
      NA_character_
    }
    if (sample_id %in% rownames(curated) && !is.na(segment_id)) {
      sample_segments <- segments[segments$sample == segment_id, , drop = FALSE]
      sample_segments$sample <- sample_id
      return(as.data.table(
        ccf_annotate_maf(
          maf = sample_maf,
          segs = sample_segments,
          algorithm = "em",
          purity = curated[sample_id, "purity"]
        )
      ))
    }
    sample_maf
  }
  
  # Use independent PSOCK workers. Unlike forked mclapply() children, these R
  # processes do not inherit IRkernel ZeroMQ connections. parLapply() preserves
  # input order and performs the same per-sample CCF calculation.
  workers <- min(8L, length(sample_ids))
  message("CCF annotating ", length(sample_ids), " samples with ", workers, " PSOCK workers")
  ccf_cluster <- parallel::makeCluster(workers, type = "PSOCK")
  invisible(parallel::clusterEvalQ(ccf_cluster, {
    suppressPackageStartupMessages({
      library(facetsSuite)
      library(data.table)
    })
    NULL
  }))
  invisible(parallel::clusterExport(
    ccf_cluster,
    c("mutations", "segments", "curated", "annotate_one_sample"),
    envir = environment()
  ))
  annotated_parts <- tryCatch(
    parallel::parLapply(ccf_cluster, sample_ids, annotate_one_sample),
    finally = parallel::stopCluster(ccf_cluster)
  )
  annotated <- rbindlist(annotated_parts, fill = TRUE, use.names = TRUE)
  annotated[is.na(ccf_expected_copies), ccf_expected_copies := t_vaf]
  annotated[
    is.na(clonality),
    clonality := ifelse(ccf_expected_copies > 0.7, "CLONAL", "SUBCLONAL")
  ]
  
  clinical <- data.frame(cohort@clinical.data)
  clonality_counts <- as.data.frame.matrix(
    table(annotated$Tumor_Sample_Barcode, annotated$clonality)
  )
  clinical <- cbind(
    clinical,
    clonality_counts[clinical$Tumor_Sample_Barcode, setdiff(names(clonality_counts), names(clinical)), drop = FALSE]
  )
  cohort_ccf <- read.maf(maf = annotated, clinicalData = clinical, verbose = FALSE)
  saveRDS(
    cohort_ccf,
    file.path(checkpoint_root, "annotated_merged_wCCF_preselection.maf")
  )
  message("Saved annotated_merged_wCCF_preselection.maf (384-specimen intermediate)")
}else{
  message("Skipped scripts/workflow/02_purity_ccf_hypermutator.R: REBUILD_CHECKPOINTS is FALSE")
}
