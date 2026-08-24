library("EthSEQ")
library("ggfortify")
library(splitstackshape)
library(dplyr)
library(readr)

x = ethseq.Analysis(
  target.vcf = file.path("/home/cgurjao/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/merged_384_samples.vcf"),
  model.available = "SS6r2.Regions",
  model.assembly = "hg19",
  model.pop = "All",
  out.dir = file.path("/home/cgurjao/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Germline_variants/"),
  verbose=TRUE,
  cores =20,
  composite.model.call.rate = 1,
  space = "3D")

admixtures_nyc <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Germline_variants/Report.txt")
admixtures_nyc = cSplit(admixtures_nyc, "contribution", "|")
admixtures_nyc = data.frame(admixtures_nyc)
rownames(admixtures_nyc) = admixtures_nyc$sample.id

NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")
clini_NYC = data.frame(NYC_all@clinical.data)
rownames(clini_NYC) = clini_NYC$Tumor_Sample_Barcode
admixtures_nyc = cbind(clini_NYC, admixtures_nyc[clini_NYC$Tumor_Sample_Barcode,])
admixtures_nycT = admixtures_nyc[which(admixtures_nyc$Class == "T"),]
admixtures_nycN = admixtures_nyc[which(admixtures_nyc$Class == "N"),]
admixtures_nyc = admixtures_nyc[which(admixtures_nyc$PrimarySite == "colon"),]
  
admixtures_nyc <- admixtures_nyc %>%
  mutate(across(c(contribution_1, contribution_2, contribution_3, contribution_4, contribution_5), parse_number))
admixtures_nyc[is.na(admixtures_nyc)] <- 0

x2 = prcomp(admixtures_nyc[, c('contribution_1', 'contribution_2', 'contribution_3', 'contribution_4', 'contribution_5')], 
            center = TRUE, 
            scale = TRUE)

autoplot(x2, 
         data = admixtures_nyc,
         colour = 'pop')



admixtures_tcga <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Germline_variants/admixtures_tcga.csv")
x = admixtures_tcga[, c(9:13)]

x2 = prcomp((na.omit(x)), center = TRUE, scale = TRUE)

autoplot(x2, data = na.omit(admixtures_tcga), colour = 'consensus_ancestry')
