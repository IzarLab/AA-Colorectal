# Checkpoint workflow

Run in this order:

1. `00_validate_inputs.R` validates `data/input_manifest.csv` against `CRC_INPUT_ROOT`.
2. `01_merge_mafs.R` merges per-sample MAFs and clinical, batch, and pks metadata.
3. `02_purity_ccf_hypermutator.R` adds FACETS purity/ploidy, mutation CCF, and hypermutator annotations.
4. `03_enrich_and_select.R` adds MSI/pathology metadata and performs specimen selection.
5. `04_cnv_signatures.R` quantifies CN signatures from matched CN segments.
6. `05_snv_id_nmf.R` tallies SBS96/ID83 contexts and fits fixed-rank de novo signatures.
7. `06_tcra.R` adds TCRA fractions and molecular-subtype annotations.
8. `07_hla.R` parses HLA-HD calls and adds HLA homozygosity annotations.
9. `08_finalize_cohort.R` applies the final cohort filter and writes `CUIMC_maf.RDS`.

Inputs are listed in `data/input_manifest.csv`. Intermediate objects are written to `data/checkpoints/`; cohort-flow and signature-selection tables are written to `results/tables/`.
