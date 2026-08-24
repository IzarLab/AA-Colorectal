# Local CellViT++ and HoVer-NeXt immune-density workflow

This directory contains the upstream image-analysis code that generated
`data/raw/cellvit++_hovernext_paper_immune_density_all_samples.csv`, the input
used for Figure 2C-D. It is intentionally separate from the R notebook: the
notebook starts from the completed aggregate CSV and does not rerun whole-slide
image processing.

The CSV produced by the recorded image-analysis run and the copy used by the
notebook have the same SHA-256 checksum:

```text
8deb56cce66aeb6c112f428255de9a648c40fe8d78df184056830168a2fa2c01
```

This repository assumes that users have already downloaded the whole-slide
images, CellViT++ results, masks, and—when requested—HoVer-NeXt results. It
contains no AWS download, streaming, upload, or remote-cleanup code.

## Execution order

```text
local SVS + CellViT++ cells and masks
  -> paper_compute_region_masks_from_cellvit.py
       -> paper_crc_region_core.py
  -> tested-region and epithelial/neoplastic QC masks
  -> paper_compute_immune_density.py
       -> paper_merge_hovernext_cell_types.py, when HoVer-NeXt is requested
  -> aggregate immune-density CSV
  -> paper_plot_immune_density_stats.py
  -> Figure 2C-D R analysis
```

## Included scripts

- `paper_crc_region_core.py` implements metadata parsing and region-mask
  calculations shared by the other modules.
- `paper_compute_region_masks_from_cellvit.py` constructs the tissue-grid,
  lymph-node-like exclusion, tested-region, and epithelial/neoplastic QC
  masks.
- `paper_merge_hovernext_cell_types.py` combines HoVer-NeXt cell-type TSVs
  into a sample-level cell table.
- `paper_compute_immune_density.py` calculates CellViT++ and/or HoVer-NeXt
  immune densities in the tested region and creates the aggregate CSV.
- `paper_plot_immune_density_stats.py` performs the patient-level paired and
  between-group tests after aggregation.

`SOURCE_MANIFEST.csv` records checksums for both the archived production copies and the maintained portable copies. Only local analytical components are included;
the AWS downloader and S3 streaming utilities are omitted.

## Required local inputs

The restricted metadata workbook is stored locally at:

```text
data/raw/immune_density/combined_metadata_CRC_AA.xlsx
```

It reads the `MSS` and `MSI` sheets and requires `image_id`, `T_or_N`, and
`PatientId`. It remains excluded from Git.

Create one directory per sample under a local input root:

```text
<local-input-root>/
└── <sample_id>/
    ├── <sample_id>.svs
    ├── cells.json
    ├── masks/
    │   ├── mask.jpeg
    │   └── mask_nogrid.jpeg
    └── hovernext_lizard_large/             # needed for hovernext or both
        └── <sample_id>/
            ├── pred_connective-tissue-cell.tsv
            ├── pred_eosinophil.tsv
            ├── pred_epithelial-cell.tsv
            ├── pred_lymphocyte.tsv
            ├── pred_mitosis.tsv
            ├── pred_neutrophil.tsv
            └── pred_plasma-cell.tsv
```

The CellViT++ `cells.json`, SVS, and mask files are required to reconstruct the
tested region even when only the HoVer-NeXt immune density is requested. If
those files are unavailable, HoVer-NeXt can be analyzed only when the region
mask outputs from the first step have already been supplied.

Prepare a text file containing one sample ID per line, for example:

```text
data/raw/immune_density/sample_ids.txt
```

## Metric definition

The analyzed region is:

```text
tissue_grid_keep_mask_level & ~lymph_region_mask_level
```

CellViT++ immune cells are the adjusted `Inflammatory` class. HoVer-NeXt immune
cells are the `lymphocyte` class. Density is the number of included immune
cells divided by the tested-mask area in mm2.

The epithelial/neoplastic fraction is a post-aggregation QC measurement:

```text
area(epi_neo_region_keep_mask_level & keep_non_ln_mask_grid_tissue_level)
-----------------------------------------------------------------------
                 area(tissue_grid_keep_mask_level)
```

Figure 2C-D includes samples with
`epi_neo_tested_to_grid_area_fraction >= 0.15`. This selection does not change
the per-sample immune-density denominator.

## Software

The workflow requires Python, OpenSlide and its native library, plus the
packages listed in `requirements.txt`. AWS software and credentials are not
required for the local workflow.

## Running the local analysis

Run all commands from the repository root. Replace
`data/raw/immune_density_samples` with the directory containing the local
sample folders.

### 1. Construct the tested-region masks

```bash
python scripts/immune_density/paper_compute_region_masks_from_cellvit.py \
  --sample-id-file data/raw/immune_density/sample_ids.txt \
  --downloaded-root data/raw/immune_density_samples \
  --region-output-root results/immune_density/per_sample/region_pipeline \
  --metadata-xlsx data/raw/immune_density/combined_metadata_CRC_AA.xlsx \
  --type-prob-min 0.8 \
  --min-cellvit-cells 5000 \
  --vis-level 2
```

### 2. Compute and aggregate immune density

Use `--source cellvit`, `--source hovernext`, or `--source both`. The following
command calculates both measurements:

```bash
python scripts/immune_density/paper_compute_immune_density.py \
  --sample-id-file data/raw/immune_density/sample_ids.txt \
  --source both \
  --region-output-root results/immune_density/per_sample/region_pipeline \
  --downloaded-root data/raw/immune_density_samples \
  --hovernext-merged-root results/immune_density/work/hovernext_merged \
  --output-root results/immune_density/per_sample/paper_immune_density \
  --metadata-xlsx data/raw/immune_density/combined_metadata_CRC_AA.xlsx \
  --hovernext-subdir hovernext_lizard_large \
  --force-merge \
  --save-csv results/immune_density/summary/paper_immune_density_all_samples.csv
```

### 3. Run the image-analysis statistical summary

```bash
python scripts/immune_density/paper_plot_immune_density_stats.py \
  --metrics-csv results/immune_density/summary/paper_immune_density_all_samples.csv \
  --output-dir results/immune_density/summary/paper_immune_density_stats_epi15 \
  --apply-epi-neo-filter \
  --min-epi-neo-fraction 0.15
```

### 4. Supply the aggregate to the R figure workflow

After reviewing the aggregate and QC outputs, place the aggregate at:

```text
data/raw/cellvit++_hovernext_paper_immune_density_all_samples.csv
```

The Figure 2C-D R block will read that file during the main notebook run.
