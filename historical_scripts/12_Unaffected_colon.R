set.seed(1234567)
library("maftools")
library("MutationalPatterns")
library(BSgenome)
library('BSgenome.Hsapiens.UCSC.hg19', character.only = TRUE)
library(dplyr)
library(tidyr)
library("sigminer")
library("EnvStats")

NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wCNV.maf")
NYC_all = subsetMaf(NYC_all, clinQuery = "SurgicalSite == 'colon'")
# NYC_all = subsetMaf(NYC_all, clinQuery = "paired == '1'")
NYC_N =  subsetMaf(NYC_all, clinQuery = "Class == 'N'")
NYC_T  = subsetMaf(NYC_all, clinQuery = "Class == 'T'")
# NYC_T = subsetMaf(NYC_T, clinQuery = "msin == '0'")
clinical_ = data.frame(NYC_all@clinical.data)
rownames(clinical_) = clinical_$Tumor_Sample_Barcode

NYC_N_inter = somaticInteractions(maf = NYC_N, top = 10, pvalue = c(0.005, 0.01))
NYC_T_inter = somaticInteractions(maf = NYC_T, top = 10, pvalue = c(0.005, 0.01), genes = c("BRAF",
                                                                                            "KRAS",
                                                                                            "APC",
                                                                                            "RNF43",
                                                                                            "TP53",
                                                                                            "PIK3CA"))
coOncoplot(NYC_T, NYC_N, 
           genes = c("APC", "TP53", "KRAS", "PIK3CA",  "BRAF", "NRAS", "AMER1", "FBXW7", "SOX9", "CDC27"),
           clinicalFeatures1 = 'msin')
coOncoplot(NYC_T, NYC_N, 
           genes = c("APC", "TP53", "KRAS", "PIK3CA",  "BRAF", "NRAS", "AMER1", "FBXW7", "SOX9", "CDC27"),
           clinicalFeatures1 = 'msin')

coad_mc3 = tcgaLoad(study = "COAD")
read_mc3 = tcgaLoad(study = "READ")
coad_read_mc3 = merge_mafs(list(coad_mc3,read_mc3))
coad_read_mc3 = subsetMaf(coad_read_mc3, clinQuery = "sample_type_description == 'Primary Solid Tumor'")
library(stringr)
library(dplyr)
df_ = coad_read_mc3@clinical.data %>% 
  mutate(Tumor_Sample_Barcode = str_replace(Tumor_Sample_Barcode, "^(([^-]+-){2}[^-]+)-.*", "\\1"))
TCGA_ancestry <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TCGA_ancestry.csv", row.names = 1)
df_$ancestry = TCGA_ancestry[df_$Tumor_Sample_Barcode,]$consensus_ancestry
coad_read_mc3@clinical.data$ancestry = df_$ancestry
coad_read_mc3_eur = subsetMaf(coad_read_mc3, clinQuery = "ancestry %in% c('eur', 'eur_admix')")
coad_read_mc3_eur = subsetMaf(coad_read_mc3_eur, clinQuery = "microsatellite_instability %in% c(NA, 'NO')")

coad_read_mc3_afr = subsetMaf(coad_read_mc3, clinQuery = "ancestry %in% c('afr', 'afr_admix')")
oncoplot(coad_read_mc3_eur)
oncoplot(coad_read_mc3_afr)

hist(coad_read_mc3@variants.per.sample$Variants, breaks = 40, freq = F)
hist(NYC_T@variants.per.sample$Variants, add = T, col = adjustcolor("red", 0.5), breaks = 40, freq = F)

eur.vs.afr <- mafCompare(m1 = coad_read_mc3_eur, 
                         m2 = coad_read_mc3_afr, 
                         m1Name = 'eur',
                         m2Name = 'afr', 
                         minMut = 5)
eur.vs.afr <- mafCompare(m1 = NYC_T, 
                         m2 = coad_read_mc3_afr, 
                         m1Name = 'afr_cumc', pseudoCount = T,
                         m2Name = 'afr_tcga', 
                         minMut = 5)
eur.vs.afr <- mafCompare(m1 = NYC_T, 
                         m2 = coad_read_mc3_eur, 
                         m1Name = 'afr_cumc',
                         m2Name = 'eur_tcga', 
                         minMut = 5)

pathogenic_N <- NYC_N@data[grep("pathogenic", NYC_N@data$CLIN_SIG), ]
pathogenic_N$PatientId = clinical_[pathogenic_N$Tumor_Sample_Barcode,]$PatientId
oncoplot(read.maf(pathogenic_N))
pathogenic_N_muts = paste0(pathogenic_N$PatientId, ":", 
                           pathogenic_N$Hugo_Symbol,"-", 
                           pathogenic_N$HGVSp_Short)
pathogenic_T <- NYC_T@data#[grep("pathogenic", NYC_T@data$CLIN_SIG), ]
pathogenic_T$PatientId = clinical_[pathogenic_T$Tumor_Sample_Barcode,]$PatientId
pathogenic_T_muts = paste0(pathogenic_T$PatientId, ":",
                           pathogenic_T$Hugo_Symbol,"-",
                           pathogenic_T$HGVSp_Short)

intersect(pathogenic_N_muts, pathogenic_T_muts)

oncoplot(NYC_N, clinicalFeatures = "msin",
         genes = c("MLH1", "PMS2", "MSH2", "MSH3"))


Mutated_Genes_cbio = table(paste0(coad_read_mc3_eur@data$Hugo_Symbol))#, "-", sub("(\\d)[^0-9]+$", "\\1", coad_read_mc3_eur@data$HGVSp_Short)))
Mutated_Genes_aacumc = table(paste0(NYC_T@data$Hugo_Symbol))#, "-", sub("(\\d)[^0-9]+$", "\\1", NYC_T@data$HGVSp_Short)))
Mutated_Genes_aacumc = Mutated_Genes_aacumc[intersect(names(Mutated_Genes_cbio), names(Mutated_Genes_aacumc))]
Mutated_Genes_cbio = Mutated_Genes_cbio[intersect(names(Mutated_Genes_cbio), names(Mutated_Genes_aacumc))]

plot(as.numeric(Mutated_Genes_cbio)/as.numeric(coad_read_mc3_eur@summary$summary[3]), 
     as.numeric(Mutated_Genes_aacumc)/as.numeric(NYC_T@summary$summary[3]),
     log = "", xlab = "TCGA", ylab = "CUMC", pch =19, cex = 0.5, col = "white", xlim = c(0, 1.5), ylim = c(0, 1.5))
text(as.numeric(Mutated_Genes_cbio)/as.numeric(coad_read_mc3_eur@summary$summary[3]), 
     as.numeric(Mutated_Genes_aacumc)/as.numeric(NYC_T@summary$summary[3]),
     names(Mutated_Genes_cbio), cex = 0.8)
# abline(a = 0, b=1)
cor.test(as.numeric(Mutated_Genes_cbio)/as.numeric(coad_read_mc3_eur@summary$summary[3]), 
     as.numeric(Mutated_Genes_aacumc)/as.numeric(NYC_T@summary$summary[3]))


to_plot = data.frame(Gene = names(Mutated_Genes_cbio),
                     CUIMC = as.numeric(Mutated_Genes_aacumc)/as.numeric(NYC_T@summary$summary[3]),
                     TCGA = as.numeric(Mutated_Genes_cbio)/as.numeric(coad_read_mc3_eur@summary$summary[3]))
to_plot$Gene = ifelse(to_plot$CUIMC+to_plot$TCGA>0.1, to_plot$Gene, "")

library(ggrepel)
ggplot(to_plot, aes(CUIMC, TCGA, label = Gene)) +
  geom_text_repel(max.overlaps = 20) +
  geom_point(color = 'purple') +
  theme_classic(base_size = 16)








Mutated_Genes_aacumc = data.frame(Mutated_Genes_aacumc)
Mutated_Genes_cbio = data.frame(Mutated_Genes_cbio)

df_ = data.frame(Mutated_Genes_cbio$Freq, 475-Mutated_Genes_cbio$Freq, 
                 Mutated_Genes_aacumc$Freq, 180 -  Mutated_Genes_aacumc$Freq)
rownames(df_) = (Mutated_Genes_aacumc$Var1)

# fisher test on each row
row_fisher <- function(row, alt = 'two.sided', cnf = 0.95) {
  f <- fisher.test(matrix(row, nrow = 2), alternative = alt, conf.level = cnf)
  return(c(row,
           p_val = f$p.value,
           or = f$estimate[[1]],
           or_ll = f$conf.int[1],
           or_ul = f$conf.int[2]))
}

# run
p <- data.frame(t(apply(df_, 1, row_fisher)))
plot(-log(p$or), -log(p$p_val), pch = 19, col = "white")
text(-log(p$or), -log(p$p_val), rownames(p))


boxplot(as.numeric(NYC_all@clinical.data$CLONAL)/(as.numeric(NYC_all@clinical.data$CLONAL)+as.numeric(NYC_all@clinical.data$SUBCLONAL))~(NYC_all@clinical.data$Class),
        ylab = "% Clonal mutations", xlab = "Tissue type")

tab_ = table(paste(grepl("pathogenic", NYC_T@data$CLIN_SIG),NYC_T@data$clonality, NYC_T@data$Tumor_Sample_Barcode))
as.numeric(tab_[which(grepl( "TRUE CLONAL", names(tab_)))])/(as.numeric(tab_[which(grepl( "TRUE CLONAL", names(tab_)))]) + as.numeric(tab_[which(grepl( "TRUE SUBCLONAL", names(tab_)))]))

tab_ = table(paste(grepl("pathogenic", NYC_N@data$CLIN_SIG),NYC_N@data$clonality, NYC_N@data$Tumor_Sample_Barcode))


barplot(table(paste(grepl("damaging", NYC_N@data$CLIN_SIG),NYC_N@data$clonality))/sum(table(paste(grepl("damaging", NYC_N@data$CLIN_SIG),NYC_N@data$clonality))))
barplot(table(paste(grepl("damaging", NYC_T@data$CLIN_SIG),NYC_T@data$clonality))/sum(table(paste(grepl("damaging", NYC_T@data$CLIN_SIG),NYC_T@data$clonality))))

NYC_T_msin = subsetMaf(NYC_T, clinQuery = "msin == '1'")
par(mfrow = c(4,4))
plot.new()
for (i in unique(NYC_T_msin@data$Tumor_Sample_Barcode)[1:25])
{
  tmp_ = NYC_T_msin@data[which(NYC_T_msin@data$Tumor_Sample_Barcode == i)]
  hist(tmp_$ccf_expected_copies, main = i, breaks = 30, 
       xlab = "CCF", freq = F, 
       ylim = c(0,20))
}

