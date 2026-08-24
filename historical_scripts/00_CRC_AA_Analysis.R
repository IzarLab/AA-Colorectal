library(maftools)

NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
NYC_all = subsetMaf(NYC_all, clinQuery = "SurgicalSite == 'colon'", mafObj = T)
NYC_all@clinical.data$Class[which(NYC_all@clinical.data$Class == "@")] = "T"
patients_final = c(NYC_all@clinical.data[which(NYC_all@clinical.data$paired == 1),]$Tumor_Sample_Barcode, 
  NYC_all@clinical.data$Tumor_Sample_Barcode[which(NYC_all@clinical.data$PatientId %in% names(which(table(NYC_all@clinical.data$PatientId) == 1)))])

NYC_all = subsetMaf(NYC_all, tsb = patients_final)
table(NYC_all@clinical.data$Class)

saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CUIMC_maf.RDS")

# Figure 1D
NYC_T = subsetMaf(NYC_all, clinQuery = "Class == 'T'")
NYC_N = subsetMaf(NYC_all, clinQuery = "Class == 'N'")

coOncoplot(NYC_T, NYC_N, 
           genes = c("APC", "TP53", "KRAS", "PIK3CA",  "BRAF", "NRAS", "AMER1", "FBXW7", "SOX9", "CDC27"),
          clinicalFeatures1 = 'msin')

# Figure 1E
NYC_all@clinical.data$caf

