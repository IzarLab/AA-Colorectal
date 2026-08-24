# library(CINSignatureQuantification)
library(maftools)
library(dplyr)
library(tidyr)
library(gapminder)

NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV.maf")
clini_NYC = data.frame(NYC_all@clinical.data)
clini_NYC$pks_reads = as.numeric(clini_NYC$pks_reads)
clini_NYC$pks_reads_presence = 0
clini_NYC$pks_reads_presence[which(clini_NYC$pks_reads > 2)] = 1
clini_NYC = clini_NYC[which(clini_NYC$SurgicalSite == "colon"),]

df_ = clini_NYC
# df_ = df_[which(df_$paired == 1),]
df_ = df_[which(df_$Class %in% c("T", "N")),]
msi_score_N = c()
msi_score_T = c()

# msi_score_diff = c()
# for (i in unique(df_$PatientId))
# {
#   df_tmp = df_[which(df_$PatientId == i),]
#   msi_score_diff = c(msi_score_diff,
#     df_tmp[which(df_tmp$Class == 'T'),]$MSI_Score -  df_tmp[which(df_tmp$Class == 'N'),]$MSI_Score)
#   msi_score_T = c(msi_score_T , df_tmp[which(df_tmp$Class == 'T'),]$MSI_Score )
#   msi_score_N = c(msi_score_N , df_tmp[which(df_tmp$Class == 'N'),]$MSI_Score )
#   if (df_tmp[which(df_tmp$Class == 'N'),]$MSI_Score >= 10)
#   {print(i); print(df_tmp$Tumor_Sample_Barcode)}
# }
# plot(msi_score_N, msi_score_T, log = "xy")
# abline(h=10, v=10)

# all_pairs = c()
# for (i in unique(df_$PatientId))
# {
#   df_tmp = df_[which(df_$PatientId == i),]
#   all_pairs = rbind(all_pairs,
#                     cbind(df_tmp$Tumor_Sample_Barcode[which(df_tmp$Class == "N")],
#                           df_tmp$Tumor_Sample_Barcode[which(df_tmp$Class == "T")])
#   )
# }
# 
# rm(NYC_all)

TCRA_v0 <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TCRA_v0.out")
TCRA_adjusted <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TCRA_adjusted", row.names=2)
TCRA_adjusted$sample_id = rownames(TCRA_adjusted)
TCRA_unadjusted <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TCRA_unadjusted", row.names=2)
TCRA_unadjusted$sample_id = rownames(TCRA_unadjusted)

plot(TCRA_adjusted$TCRA.tcell.fraction.adj, TCRA_adjusted$TCRA.tcell.fraction)

TCRA_adjusted$TCRA.tcell.fraction = TCRA_adjusted$TCRA.tcell.fraction.adj
TCRA = plyr::rbind.fill(TCRA_adjusted, TCRA_unadjusted[setdiff(rownames(TCRA_unadjusted), 
                                             rownames(TCRA_adjusted)),])

TCRA = TCRA
rownames(TCRA) = TCRA$sample_id

rownames(clini_NYC) = clini_NYC$Tumor_Sample_Barcode

clini_NYC$TCRA = TCRA[clini_NYC$Tumor_Sample_Barcode, "TCRA.tcell.fraction"]
msin_pats_ID = clini_NYC$PatientId[which(clini_NYC$msin == 1)]
pole_pats_ID = clini_NYC$PatientId[which(clini_NYC$poleP286RL == "P286R")]
pole_pats_ID = c(pole_pats_ID,
                 clini_NYC$PatientId[which(clini_NYC$poleV411L == "V411L")])

to_plot_paired_mss = clini_NYC[which(clini_NYC$PatientId != msin_pats_ID),]
to_plot_paired_msi = clini_NYC[which(clini_NYC$PatientId %in% msin_pats_ID),]
to_plot_paired_pole = clini_NYC[which(clini_NYC$PatientId %in% pole_pats_ID),]

clini_NYC$type_pats = "MSS"
clini_NYC$type_pats[which(clini_NYC$PatientId %in% msin_pats_ID)] = "MSI"
clini_NYC$type_pats[which(clini_NYC$PatientId %in% pole_pats_ID)] = "POLE"

to_plot_paired = clini_NYC[which(clini_NYC$paired == 1),]

p1 = ggplot(to_plot_paired, aes(x = Class, y = TCRA)) + 
  geom_boxplot(aes(fill = Class), alpha = 0.5) +
  geom_line(aes(group = PatientId), color = "darkgrey", size = 0.2) + 
  geom_point(size = 2) + theme_bw() + 
  facet_wrap(~ type_pats) + 
  stat_compare_means(comparisons = list(c("T", "N")), 
                     paired = F, 
                     method = "wilcox",
                     method.args = list(alternative = "l"))

p2 = ggplot(to_plot_paired, aes(x = type_pats, y = TCRA)) + 
  geom_boxplot(aes(fill = Class), alpha = .5) +
  geom_line(aes(group = PatientId), color = "darkgrey", size = 0.4) + 
  geom_point(size = 2) + theme_bw() + 
  facet_wrap(~ Class) + 
  stat_compare_means( comparisons = list(c("MSS", "MSI"), c("MSS", "POLE")), 
                      paired = F, 
                      method = "wilcox",
                      method.args = list(alternative = "l"))
grid.arrange(p1, p2,nrow = 1)


new_meta_ = clini_NYC
rownames(new_meta_) = new_meta_$Tumor_Sample_Barcode
NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV.maf")
old_meta = data.frame(NYC_all@clinical.data)
rownames(old_meta) = old_meta$Tumor_Sample_Barcode
new_meta_ <- merge(old_meta, new_meta_[, c("TCRA", "type_pats")],
                   by="row.names", all=TRUE)
NYC_all@clinical.data = data.table::setDT(new_meta_)

NYC_all@clinical.data = data.table::setDT(NYC_all@clinical.data)

saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA.maf")
