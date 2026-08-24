# Figure 1 scripts

| Script | Required input | Generates |
|---|---|---|
| `fig1b_ancestry.R` | `merged_384_samples.vcf` | EthSEQ PDF, ancestry-value TSV, EthSEQ checkpoint files |
| `fig1c_cnv_landscape.R` | `all_cnvs.txt`, `data_cna_hg19.seg`, `Tao_clinical.csv` | Figure 1C PNG/PDF and 1-Mb CUIMC/TCGA matrix RDS |
| `fig1d.R` | `annotated_merged_wCNV.maf` | Figure 1D PNG/PDF and cohort/variant audit CSV |
| `fig1ef.R` | `CUIMC_maf.RDS`, `signature_fits.rds` | Figures 1E/F PNG/PDF and calculated statistics/plot-data tables |

Historical method sources: `historical_scripts/08_ancestry_analysis.R`, `09_HRD_analysis.R`, `12_Unaffected_colon.R`, `04_SNV_signature_analysis.R`, and `00_CRC_AA_Analysis.R`.
