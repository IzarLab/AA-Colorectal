#!/usr/bin/env Rscript
# common
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 5
# Input root: CRC_INPUT_ROOT (default: <repo>/data/raw)
# Input inventory: data/input_manifest.csv
# Checkpoints: <repo>/data/checkpoints
# Outputs: <repo>/results/figures and <repo>/results/tables
#
# This maintained script is extracted from the final notebook. Update the
# notebook first if analytical logic changes, then run sync_from_notebook.py.


# Purpose:
#   Configure portable paths, load shared packages, and provide plotting/CNV
#   helpers used by figure scripts.
#
# Helper-specific files under <repo>/data/raw: all_cnvs.txt,
#   data_cna_hg19.seg, and Tao_clinical.csv.
#
# Path configuration:
#   Set CRC_REPO_ROOT to <repo>, CRC_INPUT_ROOT to <repo>/data/raw,
#   CRC_CHECKPOINT_ROOT to <repo>/data/checkpoints, CRC_OUTPUT_ROOT to
#   <repo>/results/figures, and CRC_CACHE_ROOT to
#   <repo>/data/checkpoints/microbial_cache when overriding defaults.
#
# Outputs:
#   Creates configured directories. save_gg() writes same-basename PNG and
#   vector PDF files; common.R itself does not create a figure.
crc_find_repo_root <- function(start = getwd()) {
  current <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(current, "environment.yml")) &&
        dir.exists(file.path(current, "scripts"))) return(current)
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Cannot locate repository root; set CRC_REPO_ROOT.")
    }
    current <- parent
  }
}

PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = "")
if (!nzchar(PROJECT_ROOT)) PROJECT_ROOT <- crc_find_repo_root()
INPUT_ROOT <- Sys.getenv(
  "CRC_INPUT_ROOT", unset = file.path(PROJECT_ROOT, "data", "raw")
)
CHECKPOINT_ROOT <- Sys.getenv(
  "CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints")
)
OUTPUT_ROOT <- Sys.getenv(
  "CRC_OUTPUT_ROOT", unset = file.path(PROJECT_ROOT, "results", "figures")
)
CACHE_ROOT <- Sys.getenv(
  "CRC_CACHE_ROOT", unset = file.path(CHECKPOINT_ROOT, "microbial_cache")
)
dir.create(CHECKPOINT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_ROOT, recursive = TRUE, showWarnings = FALSE)
set.seed(1234567)

show_png <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  if (interactive() && requireNamespace("IRdisplay", quietly = TRUE) &&
      !isTRUE(getOption("crc.defer_inline_display", FALSE))) {
    IRdisplay::display_png(file = path)
  } else {
    message("Created: ", path)
  }
}

# Load the shared packages and helper functions used by the figure runners.
suppressPackageStartupMessages({
  library(maftools); library(ggplot2); library(dplyr); library(tidyr)
  library(readr); library(stringr); library(data.table); library(ggrepel)
  library(gridExtra); library(ggpubr); library(HRDCNA); library(CNpare)
  library(Homo.sapiens); library(TreeSummarizedExperiment)
  library(SummarizedExperiment)
})
pdf_companion_path <- function(path) {
  if (!grepl("\\.png$", path, ignore.case = TRUE)) return(NA_character_)
  sub("\\.png$", ".pdf", path, ignore.case = TRUE)
}

save_gg <- function(plot, filename, width, height, dpi = 300) {
  path <- file.path(OUTPUT_ROOT, filename)
  ggsave(
    path, plot = plot, width = width, height = height,
    dpi = dpi, bg = "white", limitsize = FALSE
  )
  pdf_path <- pdf_companion_path(path)
  if (!is.na(pdf_path)) {
    ggsave(
      pdf_path, plot = plot, width = width, height = height,
      device = "pdf", bg = "white", limitsize = FALSE
    )
  }
  normalizePath(path, mustWork = TRUE)
}

format_p <- function(
  p,
  digits = 2,
  eps = .Machine$double.eps,
  prefix = "p"
) {
  if (!is.finite(p)) {
    return(paste0(prefix, " = NA"))
  }

  p_text <- format.pval(
    p,
    digits = digits,
    eps = eps
  )

  if (startsWith(p_text, "<")) {
    paste0(prefix, " ", p_text)
  } else {
    paste0(prefix, " = ", p_text)
  }
}

bin_copy_number_segments <- function(segments, window) {
  required <- c("sample", "chromosome", "start", "end", "segVal")
  stopifnot(all(required %in% names(segments)))

  chromosomes <- as.character(1:22)
  bins <- data.table::rbindlist(lapply(seq_along(chromosomes), function(i) {
    CNpare::getBinsStartsEnds(
      window = window,
      chr = as.integer(chromosomes[i]),
      lengthChr = lengthChr[as.integer(chromosomes[i])]
    )
  }))
  bins[, chromosome := as.character(chromosome)]
  # foverlaps() sorts its keyed table. Assign bin_id only after that sort so
  # the matrix row index and genomic row name always refer to the same bin.
  data.table::setkey(bins, chromosome, start, end)
  bins[, bin_id := .I]

  seg <- data.table::as.data.table(segments[, required])
  seg[, chromosome := as.character(chromosome)]
  seg[, `:=`(
    start = as.numeric(start),
    end = as.numeric(end),
    segVal = as.numeric(segVal),
    sample = as.character(sample)
  )]
  seg <- seg[chromosome %in% chromosomes &
               is.finite(start) & is.finite(end) & is.finite(segVal)]

  overlap <- data.table::foverlaps(
    seg, bins,
    by.x = c("chromosome", "start", "end"),
    by.y = c("chromosome", "start", "end"),
    type = "any", nomatch = NA
  )
  aggregate_values <- overlap[
    !is.na(bin_id),
    .(segVal = mean(segVal, na.rm = TRUE)),
    by = .(bin_id, sample)
  ]

  samples <- unique(seg$sample)
  output <- matrix(
    NA_real_,
    nrow = nrow(bins),
    ncol = length(samples),
    dimnames = list(
      paste0(bins$chromosome, ":", bins$start, "-", bins$end),
      samples
    )
  )
  output[cbind(
    aggregate_values$bin_id,
    match(aggregate_values$sample, samples)
  )] <- aggregate_values$segVal
  output
}

read_cuimc_segments <- function() {
  value <- read.table(
    file.path(INPUT_ROOT, "all_cnvs.txt"),
    quote = "\"", comment.char = "", stringsAsFactors = FALSE
  )
  stopifnot(ncol(value) == 7L)
  names(value) <- c(
    "sample", "chromosome", "start", "end",
    "CNV_type", "cnv", "segVal"
  )
  value[, c("sample", "chromosome", "start", "end", "segVal")]
}

read_tcga_segments <- function() {
  value <- read.delim(
    file.path(INPUT_ROOT, "data_cna_hg19.seg"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  value <- value[, c("ID", "chrom", "loc.start", "loc.end", "seg.mean")]
  names(value) <- c("sample", "chromosome", "start", "end", "segVal")
  value
}

colon_cnv_sample_ids <- function() {
  # Sample-name normalization follows historical_scripts/09_HRD_analysis.R.
  tao <- read.csv(
    file.path(INPUT_ROOT, "Tao_clinical.csv"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  ids <- gsub(".* ", "", tao$Book3_Sheet1.Sample)
  ids <- gsub("-", "", ids)
  ids <- gsub("_recut", "r", ids)
  prefix <- stringr::str_extract(ids, "[A-Z]+")
  ids <- paste0(prefix, ids)
  ids <- ids[tao$SurgicalSite == "colon" & !is.na(ids)]
  unique(c(ids, paste0(ids, ".random.match")))
}
