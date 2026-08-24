library("phyloseq")
library("ggplot2")
library("mia")
source("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/microbial_functions.R")

##########################@@@@
# Preprocessing and basic QC #
##########################@@@@

# Import data
maf_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
maf_all = subsetMaf(maf_all, clinQuery = "SurgicalSite == 'colon'", mafObj = T)

subset_df = data.frame(maf_all@clinical.data)
subset_df[which(subset_df$METASTATIC.RECURRENCE == "Metastatic at resection"), 'METASTATIC.RECURRENCE'] = "Yes"
subset_df = subset_df[which(subset_df$METASTATIC.RECURRENCE %in% c("Yes", "No")),]


subset_df = subset_df[which(subset_df$Class == 'T'),]

chisq.test(table(subset_df$METASTATIC.RECURRENCE, subset_df$SEX))
chisq.test(table(subset_df$METASTATIC.RECURRENCE, subset_df$tumor_location4))
chisq.test(table(subset_df$METASTATIC.RECURRENCE, subset_df$pks_reads_presence))
chisq.test(table(subset_df$METASTATIC.RECURRENCE, subset_df$msin))

wilcox.test(subset_df$TCRA ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CLONAL ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$SUBCLONAL ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$Age ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX1 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX2 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX3 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX4 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX5 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX6 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX7 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX8 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX9 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX10 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX11 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX12 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX13 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX14 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX15 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX16 ~ subset_df$METASTATIC.RECURRENCE)
wilcox.test(subset_df$CX17 ~ subset_df$METASTATIC.RECURRENCE)



