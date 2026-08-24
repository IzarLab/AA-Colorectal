# Figure 2 scripts

The upstream CellViT++ and HoVer-NeXt processing that creates the Figure 2C-D input is documented in `../immune_density/README.md`. The R panel script starts from the resulting aggregate CSV and does not rerun slide processing.

| Script | Required input | Generates |
|---|---|---|
| `fig2ab_tcra.R` | `TCRA_unadjusted`, `annotated_merged_wsigCNV_wsigSNV.maf` | Figures 2A/B and test/input-audit CSV files |
| `fig2cd_immune_density.R` | `cellvit++_hovernext_paper_immune_density_all_samples.csv` | Figures 2C/D and patient/statistical audit CSV files |
| `fig2fi_mif.R` | `FIg 2F-2I.xlsx` | Figures 2F-I and paired-test/input-audit CSV files |

Every displayed p-value is calculated by the script. Historical method sources are retained under `historical_scripts/`.
