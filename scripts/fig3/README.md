# Figure 3 scripts

| Script | Required input | Generates |
|---|---|---|
| `fig3e_preprocessing.R` | CUIMC microbiome inputs, AC-ICAM inputs, delivered TCGA/AC-ICAM serialized microbiomes, taxonomy resources | Figure 3E, maintained CUIMC microbiome RDS, taxonomy reconciliation table |
| `fig3ad_s9_s10.R` | `bracken.biom`, final annotated MAF, contaminant lists, AC-ICAM RData files, and outputs of `fig3e_preprocessing.R` | Figures 3A-D, S9, S10 and association/statistical tables |

Run `fig3e_preprocessing.R` first. Historical method sources: `historical_scripts/02_Microbial_analysis.R`, `13_metagenomic_QCn.R`, and `microbial_functions.R`.
