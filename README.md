# AA-CUIMC analysis workflow

## Overview

This repository contains the AA-CUIMC colorectal-cancer checkpoint and figure workflow. The primary analysis is implemented in R; the upstream CellViT++ and HoVer-NeXt image-analysis workflow used to derive the Figure 2C-D immune-density table is included as a separate Python section.

The maintained implementation is defined by [`notebooks/CRC_AA_final_clean_rerun.ipynb`](notebooks/CRC_AA_final_clean_rerun.ipynb). Files under `scripts/` are organized extracts of that notebook for command-line execution and review. If the notebook and maintained scripts differ, the notebook is authoritative for the maintained workflow.

The analyses were performed primarily using R 4.3, Bioconductor, `maftools`, `sigminer`, `CINSignatureQuantification`, `mia`, `TreeSummarizedExperiment`, `SpiecEasi`, `mclust`, and the plotting packages listed in `environment.yml`.

## Repository structure

```text
CRC_AA_final_clean_rerun/
├── data/
│   ├── input_manifest.csv         # required-input and distribution manifest
│   └── README.md                  # external-data placement instructions
├── metadata/                      # panel plans and checkpoint provenance
├── notebooks/
│   └── CRC_AA_final_clean_rerun.ipynb
├── scripts/
│   ├── workflow/                  # checkpoint construction
│   ├── fig1/
│   ├── fig2/
│   ├── fig3/
│   ├── fig4/
│   ├── immune_density/            # CellViT++/HoVer-NeXt upstream workflow
│   ├── supplementary/
│   ├── config.R
│   ├── common.R
│   └── run_all.R
├── historical_scripts/            # unchanged first-version analysis scripts
├── results/
│   ├── figures/
│   └── tables/
├── environment.yml
├── install_source_packages.R
└── README.md
```

## Input data

Study data, third-party reference data, and large generated checkpoints are stored outside this code repository. Some study inputs cannot be publicly released, while large or externally licensed resources may be distributed through their original providers or a separate data archive. [`data/input_manifest.csv`](data/input_manifest.csv) is the machine-readable inventory and records each relative path, analytical role, dependent figure, availability, and distribution policy.

Use the following external layout:

```text
<external-data-root>/
├── raw/                            # supplied study and reference inputs
└── checkpoints/                    # generated or separately distributed R objects
```

Configure both locations before starting R or Jupyter:

```bash
export CRC_INPUT_ROOT=/absolute/path/to/external-data/raw
export CRC_CHECKPOINT_ROOT=/absolute/path/to/external-data/checkpoints
```

### Required inputs for checkpoint construction

All paths below are relative to `CRC_INPUT_ROOT`.

| Required path | Contents | Workflow stage |
|---|---|---|
| `MAF_files/*.maf` | Per-specimen mutation annotation files | MAF merge and all downstream stages |
| `Tao_clinical.csv` | Initial specimen and patient manifest | Cohort construction |
| `metadata_nov2024.xlsx` | Supplemental clinical annotations | Metadata enrichment and validation |
| `batches_novogene.csv` | Sequencing-batch annotations | Initial annotation |
| `all_pks_reads` | pks read-group evidence | Initial annotation and microbial panels |
| `mapped_unmapped.txt` | Mapped and unmapped read counts | Microbial normalization |
| `Purity_ploidies.txt` | FACETS purity and ploidy estimates | Purity and CCF annotation; Figure S2 |
| `all_TCRA_cnvs.txt` | TCRA-locus copy-number calls | Purity and CCF annotation |
| `to_compute_ccf.txt` | FACETS segments used to calculate mutation CCF | CCF annotation |
| `all_cnvs.txt` | CUIMC FACETS copy-number segments | CNV analyses and Figures 1C, S2, S3, S12 |
| `cnv_agg_batch` | Matched CN segments and probe counts | CN-signature calculation |
| `cnv_agg_unmatch` | Unmatched-normal CN benchmark profiles | Figure S2 benchmark |
| `all_samples.msisensor` | Per-specimen MSIsensor scores | MSI annotation and Figure S14A |
| `Hanina_clinical.csv` | Pathology and tumor-location annotations | Cohort enrichment |
| `Tum_location_equivalence.csv` | Tumor-location harmonization table | Cohort enrichment |
| `CDG-938 Smoking Hx 27JULY23.xlsx` | Smoking-history annotations | Signature-associated supplementary analysis |
| `TCRA_adjusted` | Copy-number-adjusted TCRA estimates | TCRA checkpoint construction |
| `TCRA_unadjusted` | Unadjusted TCRA estimates | TCRA checkpoint and Figures 2A-B, S8 |
| `HLA_types/*result*.txt` | HLA-HD specimen-level calls | HLA checkpoint and Figure S1 |

### Additional inputs required for figure generation

| Required path | Contents | Figures |
|---|---|---|
| `MutPanningGeneTumorPairs.csv` | Driver-gene reference | S8 |
| `allelefrequencies_data.txt` | African American HLA reference frequencies | S1A |
| `allelefrequencies_data_caucasian.txt` | Caucasian American HLA reference frequencies | S1B |
| `merged_384_samples.vcf` | Germline VCF; restricted and marked do not publish | 1B |
| `TCGA_ancestry.csv` | TCGA ancestry assignments | S4 |
| `data_cna_hg19.seg` | TCGA copy-number segments | 1C, S3 |
| `TCGA_MC3_cache/COAD_MC3.maf.rds` | Cached TCGA COAD MAF | S4 |
| `TCGA_MC3_cache/READ_MC3.maf.rds` | Cached TCGA READ MAF | S4 |
| `bracken.biom` | CUIMC Bracken abundance profile | 3, 4, S9, S10, S13 |
| `Poore_contaminants.csv` | Published contaminant list | S9A |
| `Dohlman_contaminants.txt` | Published contaminant list | S9A |
| `16S_AC-ICAM246_Normal_Colon_OTU_table_and_tax_table.Rdata` | AC-ICAM normal 16S counts and taxonomy | 3E |
| `16S_AC-ICAM246_Tumor_OTU_table_and_tax_table.Rdata` | AC-ICAM tumor 16S counts and taxonomy | 3E |
| `goldData.xlsx` | Taxonomy fallback table | 3E, S10 |
| `41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.xlsx` | AC-ICAM abundance workbook | 3E, S10 |
| `41591_2023_2324_MOESM4_ESM.xlsx` | AC-ICAM clinical workbook | 3E, S10 |
| `species_associated_with_D015179.tsv` | GMrepo disease-associated species | 3, 4 |
| `S1 Calls per Patient-Table 1.csv` | TCGA patient ancestry calls | 3E, S10 |
| `GOMS.csv` | Immunotherapy-response annotations | 3E |
| `tcga_metagenomic` | Serialized TCGA microbial object | 3E, S10 |
| `sidra_metagenomic` | Serialized AC-ICAM microbial object | 3E, S10 |
| `accessionTaxa.sql` | NCBI taxonomy SQLite cache | 3E, S10 |
| `cellvit++_hovernext_paper_immune_density_all_samples.csv` | Aggregated immune-density measurements | 2C-D |
| `Fig 2F-2I.xlsx` | Multiplex-immunofluorescence measurements | 2F-I |

The optional upstream image workflow additionally needs `immune_density/combined_metadata_CRC_AA.xlsx` and locally supplied slide/model-output directories as described in [`scripts/immune_density/README.md`](scripts/immune_density/README.md). Manually assembled histology, mIF image, IGV, and SigMA assets are not required by the automated supported run and remain separately documented in the manifest.

The full workflow rebuilds `CRC_CHECKPOINT_ROOT`; precomputed checkpoints are useful for figure-only reruns but are not substitutes for the raw inputs when validating the complete analysis.

## Figure 1

Scripts are under `scripts/fig1/`.

- `fig1b_ancestry.R` runs the three-dimensional EthSEQ ancestry analysis.
- `fig1c_cnv_landscape.R` builds 1-Mb CUIMC/TCGA CN matrices and the CUIMC landscape.
- `fig1d.R` generates the pre-final-filter colon oncoplot.
- `fig1ef.R` calculates clonal-mutation fractions and NMF-factor associations.

See [`scripts/fig1/README.md`](scripts/fig1/README.md) for exact inputs and outputs.

## Figure 2

Scripts are under `scripts/fig2/`.

- `fig2ab_tcra.R` analyzes unadjusted TCRA fractions using subtype and paired tumor-normal comparisons.
- `fig2cd_immune_density.R` analyzes CellViT++ and HoverNeXt immune densities after the epithelial/neoplastic-area filter.
- `fig2fi_mif.R` analyzes the supplied multiplex-immunofluorescence workbook.

See [`scripts/fig2/README.md`](scripts/fig2/README.md).

The image-analysis steps that create the immune-density input table are under [`scripts/immune_density/`](scripts/immune_density/README.md). This auxiliary Python workflow starts from locally supplied CellViT++, HoVer-NeXt, mask, and whole-slide-image files and is independent of the R checkpoint workflow.

## Figures 3 and 4

Run `scripts/fig3/fig3e_preprocessing.R` before `fig3ad_s9_s10.R`; it creates the maintained CUIMC microbiome and taxonomy-reconciliation table used downstream.

Figure 4 is generated by `scripts/fig4/fig4_sparcc.R`. A full rebuild regenerates the synthetic controls, SparCC matrix, and model-based clustering rather than loading a prior analytical result.

See [`scripts/fig3/README.md`](scripts/fig3/README.md) and [`scripts/fig4/README.md`](scripts/fig4/README.md).

## Supplementary figures

Supported supplementary panels are individual scripts under `scripts/supplementary/`. Figures S9 and S10 are generated with Figure 3 because they use the same microbiome objects. See [`scripts/supplementary/README.md`](scripts/supplementary/README.md).

## Software requirements

```bash
conda env create -f environment.yml
conda activate crc_repro_r
Rscript install_source_packages.R
Rscript -e 'IRkernel::installspec(name="crc_repro_r", displayname="R (crc_repro_r)")'
```

Network access is required for live external references, including current KEGG and TCGA resources when their input caches are absent.

The optional upstream immune-density workflow additionally requires Python, OpenSlide, and the packages listed in [`scripts/immune_density/requirements.txt`](scripts/immune_density/requirements.txt). It assumes that slide and model-output files are already available locally.

## Running the analysis

Notebook workflow:

```bash
cd /path/to/CRC_AA_final_clean_rerun
export CRC_INPUT_ROOT=/absolute/path/to/external-data/raw
export CRC_CHECKPOINT_ROOT=/absolute/path/to/external-data/checkpoints
jupyter lab
```

Open `notebooks/CRC_AA_final_clean_rerun.ipynb` with the `R (crc_repro_r)` kernel and run all cells from the top.

Command-line workflow:

```bash
cd /path/to/CRC_AA_final_clean_rerun
export CRC_INPUT_ROOT=/absolute/path/to/external-data/raw
export CRC_CHECKPOINT_ROOT=/absolute/path/to/external-data/checkpoints
Rscript scripts/run_all.R
```

The checkpoint order is documented in [`scripts/workflow/README.md`](scripts/workflow/README.md).

## Historical scripts and interpretation

The files under [`historical_scripts/`](historical_scripts/) are unchanged copies of scripts used for the first version of the study. They retain historical absolute paths, package assumptions, exploratory code, and ambiguities. They are preserved for provenance and are not sourced by the maintained workflow.

The maintained notebook and `scripts/` tree are a portable, documented reimplementation and organization of that historical analysis. Numerical or graphical discrepancies can arise from stochastic algorithms, software versions, live reference databases, taxonomy changes, incomplete provenance, or errors and ambiguities in either implementation. The maintained workflow calculates values from its configured inputs and does not insert numerical results copied from an earlier figure.

The first study version used publication-era NMF signature fits; stochastic fitting and software-version changes mean that the maintained workflow may not reproduce those NMF values exactly.

For determining exactly what the first-version analysis code specified, `historical_scripts/` is the authoritative historical record. For executing the organized repository workflow, the final notebook is the authoritative maintained source.

## Notes

- Analytical caches are recomputed during the notebook's full rebuild.
- Reference download caches may be reused when they represent external inputs rather than calculated study results.
- Presentation parameters such as colors, dimensions, declared gene panels, and annotation eligibility rules do not replace calculated statistical values.
- Panels requiring unavailable manual images or alignment review should be documented rather than inferred.

## Citation

Add the final article citation and DOI before public release. Cite the associated article when using this workflow, and cite the repository version when reporting the maintained reproduction.
