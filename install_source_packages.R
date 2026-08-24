#!/usr/bin/env Rscript

# Purpose:
#   Install R packages that are unavailable from, or intentionally installed
#   outside, the conda environment specification.
#
# Required files (default local paths):
#   - <repo>/environment.yml: recommended base environment; BiocManager and
#     remotes must already be available before this installer is run.
#   - Network access to CRAN, Bioconductor, the CRAN archive, and GitHub for
#     the declared package sources.
#
# Path configuration:
#   CRC_REPO_ROOT may identify <repo> for orchestration, but this installer
#   reads no study data. CRC_INPUT_ROOT, CRC_CHECKPOINT_ROOT, and
#   CRC_OUTPUT_ROOT are unused. Packages install into the active R library.
#
# Outputs:
#   Installs the listed CRAN/Bioconductor packages, archived akmeans 1.1, and
#   five GitHub packages into the active R library; creates no repo artifact.

# NOTE: GitHub packages below are installed from their default branches.
# Pin commit SHAs before creating an archival release.

cran_packages <- c(
  "taxize", "taxizedb", "taxonomizr", "diptest", "egg", "argparse",
  "limSolve", "doMC", "flexmix", "caret", "gbm", "DT", "nnls", "Rmisc",
  "taxadb", "VennDiagram", "mclust", "metacoder", "MicrobiomeStat",
  "GUniFrac", "corncob", "rlist"
)
install.packages(cran_packages, repos = "https://cloud.r-project.org")

BiocManager::install(c("EthSEQ", "YAPSA", "EnhancedVolcano"), ask = FALSE, update = FALSE)

# akmeans was archived by CRAN but is still a hard dependency of CNpare.
install.packages(
  "https://cran.r-project.org/src/contrib/Archive/akmeans/akmeans_1.1.tar.gz",
  repos = NULL,
  type = "source"
)

github_packages <- c(
  "mskcc/facets-suite",
  "markowetzlab/CINSignatureQuantification",
  "XSLiuLab/HRDCNA",
  "parklab/SigMA",
  "macintyrelab/CNpare"
)
for (repository in github_packages) {
  remotes::install_github(
    repository,
    dependencies = FALSE,
    upgrade = "never",
    build_vignettes = FALSE
  )
}
