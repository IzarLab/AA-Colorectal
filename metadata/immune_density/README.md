# Immune-density run provenance

The specimen-level production run records are stored outside the public code repository because they contain study specimen identifiers and private storage locations. Authorized users may place the following files in this directory when auditing the original image-processing run:

- `streaming_run_parameters.json`
- `streaming_final_report.json`
- `stats_run_parameters_epi15.json`

These records document production paths and parameters but are not runtime inputs for the maintained local workflow. Portable execution instructions and all required command-line parameters are provided in `scripts/immune_density/README.md`.
