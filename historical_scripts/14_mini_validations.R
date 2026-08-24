library("phyloseq")
library("ggplot2")
library("mia")
source("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/microbial_functions.R")

##########################@@@@
# Preprocessing and basic QC #
##########################@@@@

# Import data
# tse_nyc = import_microbiome_NYC("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
# metadata = as.data.frame(colData(tse_nyc))
# metadata$Age = as.numeric(metadata$Age)
# metadata$pks_reads_presence = (metadata$pks_reads > 0)*1
# p <- ggboxplot(metadata, y = "Age", x = "pks_reads_presence",
#                color = "pks_reads_presence", palette = "jco",
#                add = "jitter")
# p + stat_compare_means( comparisons = list(c("0", "1")), method.args = list(alternative = "g"))
# 
# SBS_96 = read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CRC_tnm.maf", row.names = 1)
# mut_mat <- SBS_96 + 0.0001
# 
# library("MutationalPatterns")
# estimate <- nmf(mut_mat, rank = 2:20, method = "brunet", 
#                 nrun = 10, seed = 1234567, .opt = "v-p")
# plot(estimate)

# Import TCGA
set.seed(1234567)
library("maftools")
library("data.table")
NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
NYC_all = subsetMaf(NYC_all, clinQuery = "SurgicalSite == 'colon'")
NYC_all  = subsetMaf(NYC_all, clinQuery = "Class == 'T'")
TCGA_COAD = tcgaLoad(study = "COAD")
TCGA_COAD@clinical.data$pathologic_stage = gsub("Stage ", "", TCGA_COAD@clinical.data$pathologic_stage)
# -> comparing ages
wilcox.test(NYC_all@clinical.data$Age, as.numeric(TCGA_COAD@clinical.data$age_at_initial_pathologic_diagnosis))
boxplot(NYC_all@clinical.data$Age, as.numeric(TCGA_COAD@clinical.data$age_at_initial_pathologic_diagnosis))

# -> comparing sex https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018
table(NYC_all@clinical.data$SEX)
M = data.frame(female = c(97, 174),
               of_not_stage = c(63, 202))
print(chisq.test(M))

# -> comparing MSI https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018
table(NYC_all@clinical.data$msin)
M = data.frame(MSI = c(25, 52),
               MSS = c(150, 313))
print(chisq.test(M))

M_bis = data.frame(Cohort = c('TCGA', 'TCGA', 'AA_CUIMC', 'AA_CUIMC'),
                   MSI_status = c('MSI', 'MSS', 'MSI', 'MSS'),
                   Value = c(52/365, 313/365, 25/175, 150/175))

ggbarplot(M_bis, x = "MSI_status", y = "Value",
          color = "Cohort", palette = "jco", 
          position = position_dodge(0.8)) 

# -> comparing Stage
x1 = table(NYC_all@clinical.data$TNM.STAGE)
x2 = table(TCGA_COAD@clinical.data$pathologic_stage)

x1 = x1[intersect(names(x1), names(x2))]
x2 = x2[intersect(names(x1), names(x2))]

data_all = data.frame(t(rbind(AA_CUIMC = x1, 
                              TCGA = x2, 
                              Stage = names(x1))))
data_all$AA_CUIMC = as.numeric(data_all$AA_CUIMC)
data_all$TCGA = as.numeric(data_all$TCGA)

for (i in 1:8)  
{
  M = data.frame(of_stage = c(data_all$AA_CUIMC[i], data_all$TCGA[i]),
             of_not_stage = c(sum(data_all$AA_CUIMC) - data_all$AA_CUIMC[i], sum(data_all$TCGA) - data_all$TCGA[i]))
  print(data_all$Stage[i])
  print(chisq.test(M)$p.value)
}

data_all = data.frame(t(rbind(AA_CUIMC = x1, 
                              TCGA = x2, 
                              Stage = names(x1))))  
data_all$AA_CUIMC = as.numeric(data_all$AA_CUIMC)
data_all$TCGA = as.numeric(data_all$TCGA)
data_all$AA_CUIMC = data_all$AA_CUIMC/sum(data_all$AA_CUIMC)
data_all$TCGA = data_all$TCGA/sum(data_all$TCGA)

data_all = data_all %>%
  pivot_longer(c('TCGA', 'AA_CUIMC')) %>%
  group_by(name) %>%
  ungroup()

data_all$value = as.numeric(data_all$value)

ggbarplot(data_all, x = "Stage", y = "value",
          color = "name", palette = "jco", 
          position = position_dodge(0.8))
