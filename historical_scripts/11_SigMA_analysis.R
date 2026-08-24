library(SigMA)
setwd("/home/cgurjao/SigMA/")
devtools::load_all()

NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
write.mafSummary(maf = NYC_all, basename = "CUMC.maf")

data_file <- ("CUMC.maf_maftools.maf")
genomes_matrix <- make_matrix(data_file, file_type = 'maf', ref_genome_name = 'hg19')
genomes <- conv_snv_matrix_to_df(genomes_matrix)

genome_file = 'CUMC_maf.csv'

write.table(genomes,
            genome_file,
            sep = ',',
            row.names = F,
            col.names = T ,
            quote = F)


message(paste0('96-dimensional matrix is saved in ', genome_file))

message('Running SigMA')

# this dataset contains one MSI sample so we can set check_msi to be TRUE
# this makes the algorithm run extra steps of NNLS and the run time 
# increases. If the MSI tumors are not present in the dataset, as they
# might be identified in other ways, it is not necessary to have this 
# setting TRUE
list_tumor_types()
list_data_options()

run(genome_file, 
    data = "tcga_mc3", 
    do_assign = F, 
    do_mva = F, 
    lite_format = T, 
    check_msi = T, 
    output_file = "CUMC",
    catalog_name = 'cosmic_v3p2_inhouse')

CUMC <- read.csv("~/SigMA/CUMC")
table(CUMC$categ)

