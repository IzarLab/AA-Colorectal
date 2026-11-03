# Figure 3 scripts

| Script | Required input | Generates |
|---|---|---|
| `fig3e_preprocessing.R` | CUIMC microbiome inputs, AC-ICAM inputs, delivered TCGA/AC-ICAM serialized microbiomes, taxonomy resources | Figure 3E, maintained CUIMC microbiome RDS, taxonomy reconciliation table |
| `fig3ad_s9_s10.R` | `bracken.biom`, final annotated MAF, contaminant lists, AC-ICAM RData files, and outputs of `fig3e_preprocessing.R` | Figures 3A-D, S9, S10 and association/statistical tables |

Run `fig3e_preprocessing.R` first. Historical method sources: `historical_scripts/02_Microbial_analysis.R`, `13_metagenomic_QCn.R`, and `microbial_functions.R`.

## Figure S10 dataset naming

Use **AC-ICAM** for the comparison dataset throughout the maintained figures and documentation. The input `sidra_metagenomic` is the historical filename for the AC-ICAM object; it is not a separate cohort. Input filenames and historical scripts are unchanged.

S10 compares (A) AA-CUIMC versus TCGA, (B) AA-CUIMC versus AC-ICAM, and (C) AC-ICAM versus TCGA. Outputs are `FigS10a_CUIMC_vs_TCGA`, `FigS10b_CUIMC_vs_AC_ICAM`, `FigS10c_AC_ICAM_vs_TCGA`, and the combined `FigS10a-c_metagenomic_concordance` (PNG and PDF). Cohort naming does not change species matching, prevalence values, or Spearman statistics.
