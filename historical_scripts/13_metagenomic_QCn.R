setwd("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/")

library("phyloseq")
library("ggplot2")
library("mia")
source("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/microbial_functions.R")
library(taxizedb)
library("taxize")
# library("rgnparser")
# library(bdc)
library(taxonomizr)
goldData <- read_excel("goldData.xlsx", sheet = 4)

compare_tse = function(tse1, tse2, label_tse1, label_tse2)
{
  bact_incommon = unique(c(rowData(tse1)$Species,
                           rowData(tse2)$Species))
  
  data_bact = data.frame(species = bact_incommon,
                         relabundance_tse1 = (colSums(t(assay(tse1)) > 0)[bact_incommon])/length(colnames(assay(tse1))),
                         relabundance_tse2 = (colSums(t(assay(tse2)) > 0)[bact_incommon])/length(colnames(assay(tse2))))
  
  data_bact$relabundance_tse1[which(is.na(data_bact$relabundance_tse1))] = 0
  data_bact$relabundance_tse2[which(is.na(data_bact$relabundance_tse2))] = 0
  
  plt1 <- ggplot(data_bact, aes(x = relabundance_tse1, y = relabundance_tse2)) + xlim(c(0,1)) + ylim(c(0,1)) + 
    geom_point(col = "darkblue",
               aes(size = 0.7, 
                   alpha = 0.8)) + xlab(label_tse1) + ylab(label_tse2)
  plt1 = plt1 + stat_cor(method = "spearman", label.x = 0.6, label.y = 0.2) + #geom_smooth(alpha=0.3, method="lm") +
    geom_text_repel(max.overlaps = 7, 
                    aes(label = species))  + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                                                   panel.background = element_blank(),
                                                   axis.line = element_line(colour = "black"),
                                                   legend.position="none")
  return(plt1)
}

get_taxID <-function(tse)
{
  is_tse = (class(tse) == 'TreeSummarizedExperiment')
  prepareDatabase('accessionTaxa.sql')
  if (is_tse)
  { taxaId<-getId(rowData(tse)$Species,'accessionTaxa.sql')} else
  {taxaId<-getId(tse,'accessionTaxa.sql')}
  
  taxa <- getTaxonomy(taxaId,'accessionTaxa.sql')
  if (is_tse)
  {taxa = data.frame(taxid = as.numeric(rownames(taxa)), 
                     cbind(rowData(tse)$Species, taxa))} else {
                       taxa = data.frame(taxid = as.numeric(rownames(taxa)), 
                                         cbind(V1 = tse, taxa))
                     }
  for (i in which(is.na(taxa$taxid)))
  {
    tax_ID = names(sort(table(goldData[grep(taxa$V1[i], goldData$`ORGANISM SPECIES`), 'ORGANISM NCBI TAX ID']), 
                        decreasing = T)[1])
    taxa$taxid[i] = ifelse(is.null(tax_ID), NA, tax_ID)
  }
  
  taxa2 <- getTaxonomy(taxa$taxid,'accessionTaxa.sql')
  taxa2 = data.frame(taxa2, taxid = rownames(taxa2))
  taxa2$species =  ifelse(is.na(taxa2$species), taxa$V1, taxa2$species)
  
  names_species_updated = taxa2$species
  
  if (is_tse)
  {
    rowData(tse)$Domain <- ifelse(is.na(taxa2$superkingdom), rowData(tse)$Domain, taxa2$superkingdom)
    rowData(tse)$Phylum <- ifelse(is.na(taxa2$phylum), rowData(tse)$Phylum, taxa2$phylum)
    rowData(tse)$Class <- ifelse(is.na(taxa2$class), rowData(tse)$Class, taxa2$class)
    rowData(tse)$Order <- ifelse(is.na(taxa2$order), rowData(tse)$Order, taxa2$order)
    rowData(tse)$Family <- ifelse(is.na(taxa2$family), rowData(tse)$Family, taxa2$family)
    rowData(tse)$Genus <- ifelse(is.na(taxa2$genus), rowData(tse)$Genus, taxa2$genus)
    rowData(tse)$Species <- ifelse(is.na(taxa2$species), rowData(tse)$species, taxa2$species)
    rowData(tse)= rowData(tse)[c('Domain', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species')]
    tse <- agglomerateByRank(tse, rank ="Species", onRankOnly=TRUE)
    return(tse)
  }
  return(names_species_updated)
}

# load("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/16S_AC-ICAM246_Tumor_OTU_table_and_tax_table.Rdata")
# load("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/16S_AC-ICAM246_Normal_Colon_OTU_table_and_tax_table.Rdata")
# 
# OTU = otu_table(cbind(OTU_table_dat_246, OTU_table_dat_246_Normal), taxa_are_rows = TRUE)
# TAX = tax_table(gsub( ".*__", "", tax_table_dat))
# physeq_ = phyloseq(OTU, TAX)
# 
# mia_ <- convertFromPhyloseq(physeq_)
# mia_ <- transformAssay(mia_, method = "relabundance")
# mia_ <- transformAssay(mia_, method = "pa")
# 
# metadata_ = rbind(cbind(colnames(OTU_table_dat_246_Normal), "N"),
#       cbind(colnames(OTU_table_dat_246), "T"))
# rownames(metadata_) = metadata_[,1]
# metadata_$Class = metadata_[,2]
# colData(mia_) = DataFrame(metadata_)
# 
# # View contaminants


#  SIDRA import
file_path  = readxl::read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.xlsx",
           sheet = "17.1_Full_taxonomy", skip = 1)
file_path[, c(2:168)] = file_path[, c(2:168)]*100
colnames(file_path)[1] = "clade_name"
write.table(file_path, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.txt", quote = F, row.names = F, sep = "\t")

sidra =importMetaPhlAn("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM_NAT_MEDICINE.txt")
sidra <- transformAssay(sidra, method = "relabundance")
sidra <- transformAssay(sidra, method = "pa")
colnames(rowData(sidra)) = str_to_title(colnames(rowData(sidra)))  
rowData(sidra)$Species = gsub( ".*__", "", rowData(sidra)$Species)
rowData(sidra)$Species = gsub( "_", " ", rowData(sidra)$Species)
rowData(sidra)$Genus = gsub( ".*__", "", rowData(sidra)$Genus)
rowData(sidra)$Genus = gsub( "_", " ", rowData(sidra)$Genus)
rowData(sidra)$Family = gsub( ".*__", "", rowData(sidra)$Family)
rowData(sidra)$Family = gsub( "_", " ", rowData(sidra)$Family)

file_path  = data.frame(readxl::read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM.xlsx",
                                sheet = 4, skip = 1))
file_path2  = data.frame(readxl::read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM.xlsx",
                                           sheet = 3, skip = 1))
file_path3 =  data.frame(readxl::read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM.xlsx",
                                 sheet = 18, skip = 1))
file_path4 =  data.frame(readxl::read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/41591_2023_2324_MOESM4_ESM.xlsx",
                                            sheet = 10, skip = 1))

file_path = merge(file_path, file_path2, by = "Patient_ID", all = TRUE)
file_path = merge(file_path, file_path3, by = "Patient_ID", all = TRUE)
file_path = merge(file_path, file_path4, by = "Patient_ID", all = TRUE)

file_path$Class = file_path$Tissue.x
file_path$msin = as.factor(file_path$MSI)
file_path$Tumor_Sample_Barcode = file_path$Sample
file_path$Tumor_Sample_Barcode = paste0(file_path$Sample, '-D-02')

file_path$tumor_location4 = NA
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "ceceum")] = "right"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "colon ascendens")] = "right"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "colon descendens")] = "left"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "colon sigmoideum")] = "left"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "colon transversum")] = NA
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "flexura hepatica")] = "right"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "flexura lienalis")] = "right"
file_path$tumor_location4[which(file_path$Tumor_anatomic_location == "rectosigmoideum")] = "left"
file_path$TCRA = file_path$MiXCR_Clonality

metadata_ = file_path
rownames(metadata_) = file_path$Tumor_Sample_Barcode

colData(sidra) = DataFrame(metadata_[colnames(sidra),])
sidra = remove_low_prev_taxas(sidra, rank_ = "Species", prevalence_ = 0.03)
get_contaminant(sidra)[[1]]
rowData(sidra)$Species[which(rowData(sidra)$Species == "Burkholderiales bacterium 1 1 47")] = "Burkholderiales bacterium 1_1_47"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Clostridiales bacterium 1 7 47FAA")] = "Clostridiales bacterium 1_7_47FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Erysipelotrichaceae bacterium 6 1 45")] = "Erysipelotrichaceae bacterium 6_1_45"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Streptococcus mitis oralis pneumoniae")] = "Streptococcus mitis"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 1 1 57FAA")] = "Lachnospiraceae bacterium 1_1_57FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 2 1 58FAA")] = "Lachnospiraceae bacterium 2_1_58FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 3 1 46FAA")] = "Lachnospiraceae bacterium 3_1_46FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 3 1 57FAA CT1")] = "Lachnospiraceae bacterium 3_1_57FAA_CT1"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 5 1 63FAA")] = "Lachnospiraceae bacterium 5_1_63FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 7 1 58FAA")] = "Lachnospiraceae bacterium 7_1_58FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 8 1 57FAA")] = "Lachnospiraceae bacterium 8_1_57FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 2 1 46FAA")] = "Lachnospiraceae bacterium 2_1_46FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Lachnospiraceae bacterium 5 1 57FAA")] = "Lachnospiraceae bacterium 5_1_57FAA"
rowData(sidra)$Species[which(rowData(sidra)$Species == "Bacteroidales bacterium ph8")] = "Alistipes obesi"
rowData(sidra)['Clade_name'] <- NULL
rowData(sidra)['strain'] <- NULL
sidra = get_taxID(sidra)

#  CUIMC import
cuimc = import_microbiome_NYC("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
cuimc = remove_low_prev_taxas(cuimc, rank_ = "Species", prevalence_ = 0.03)
rowData(cuimc)$Species[which(rowData(cuimc)$Species == "Lachnoclostridium [Clostridium] scindens")] = "Clostridium scindens"
rowData(cuimc)$Species[which(rowData(cuimc)$Species == "Mediterraneibacter [Ruminococcus] gnavus")] = "Ruminococcus gnavus"
rowData(cuimc)$Species[which(rowData(cuimc)$Species == "Mediterraneibacter [Ruminococcus] lactaris")] = "Ruminococcus lactaris"
rowData(cuimc)$Species[which(rowData(cuimc)$Species == "Mediterraneibacter [Ruminococcus] torques")] = "Ruminococcus torques"
rowData(cuimc)$Species[which(rowData(cuimc)$Species == "Thomasclavelia [Clostridium] innocuum")] = "Clostridium innocuum"
cuimc = get_taxID(cuimc)

# Import GMRepo 
species_associated_with_D015179 <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/species_associated_with_D015179.tsv")
species_associated_with_D015179$scientific.name = gsub("\\]", "", species_associated_with_D015179$scientific.name)
species_associated_with_D015179$scientific.name = gsub("\\[", "", species_associated_with_D015179$scientific.name)
species_associated_with_D015179$species = species_associated_with_D015179$scientific.name
species_associated_with_D015179$species = get_taxID(species_associated_with_D015179$species)
rownames(species_associated_with_D015179) = make.unique(species_associated_with_D015179$species)

GMrepo <- TreeSummarizedExperiment(assays = list(counts = species_associated_with_D015179['Nr..runs.in.which.the.species.genus.can.be.found']))
taxa <- getTaxonomy(species_associated_with_D015179$NCBI.taxon.id,'accessionTaxa.sql')
taxa = taxa[,c('superkingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species')]
colnames(taxa) = c('Domain', 'Phylyum', 'Class', 'Order', 'Family', 'Genus', 'Species')
rowData(GMrepo) = DataFrame(taxa)
GMrepo <- transformAssay(GMrepo, method = "relabundance")
GMrepo <- transformAssay(GMrepo, method = "pa")

## Import TCGA
library(readxl)
TableS1 <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TableS1_Kraken-TCGA-WGS-5734-Samples-11349-Species.Microbial2023_noEuk.RawCounts.csv", check.names = F)
metadata_TCGA <- read_excel("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TableS12_Metadata-TCGA-WGS-5734-Samples.xlsx")
metadata_TCGA = metadata_TCGA[which(metadata_TCGA$project_id %in% c("TCGA-COAD")),]

ethseq_call <- read.csv("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/Carrot_Zhang_ancestry/S1 Calls per Patient-Table 1.csv", skip = 1)
metadata_TCGA$ethnicity = NA
metadata_TCGA$patient = stringr::str_extract(metadata_TCGA$aliquot_submitter_id, "[^-]*-[^-]*-[^-]*")
metadata_TCGA = merge(metadata_TCGA, ethseq_call, by="patient")
rownames(metadata_TCGA) = metadata_TCGA$HopkinsID

TableS1 = TableS1[which(TableS1$HopkinsID %in% intersect(TableS1$HopkinsID, metadata_TCGA$HopkinsID)), ]
rownames(TableS1) = TableS1$HopkinsID
TableS1$HopkinsID = NULL
TableS1 <- dplyr::mutate_all(TableS1, function(x) as.numeric(as.character(x)))
salz_ = TableS1[,-(which(colSums(TableS1)==0))]

tcga <- TreeSummarizedExperiment(assays = list(counts = t(salz_)))
rowData(tcga) = DataFrame(Species = colnames(salz_),
                          Domain = NA,
                          Phylum = NA,
                          Class = NA,
                          Order = NA,
                          Family = NA,
                          Genus = NA
                          )

colData(tcga) = DataFrame(metadata_TCGA[colnames(tcga),])
tcga <- get_taxID(tcga)
bact_to_keep = rowData(tcga)$Species[which(rowData(tcga)$Domain == "Bacteria")]
tcga = tcga[bact_to_keep,]
tcga <- transformAssay(tcga, method = "relabundance")
tcga <- transformAssay(tcga, method = "pa")
tcga = remove_low_prev_taxas(tcga, rank_ = "Species", prevalence_ = 0.03)
tcga = tcga[,which(colData(tcga)$sample_type == "primary_tumor")]
tcga = tcga[,which(colData(tcga)$consensus_ancestry == "eur")]

saveRDS(tcga, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/tcga_metagenomic")
saveRDS(sidra, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/sidra_metagenomic")

# Comparison

#Plotsx

plt1 = compare_tse(cuimc, tcga, "cuimc", "tcga")
plt2 = compare_tse(cuimc, sidra, "cuimc", "sidra")
plt3 = compare_tse(sidra, tcga, "sidra", "tcga")

plt_all = grid.arrange(plt1, plt2, plt3, nrow = 1)
ggsave( "~/Dropbox (Partners HealthCare)/cuimc_sidra.pdf", 
        plt_all, width = 14, height = 7)

#Plots
bact_incommon = unique(c(rowData(cuimc)$Species,
                          species_associated_with_D015179$species))    

data_bact = data.frame(species = bact_incommon,
                       relabundance_WES_CUIMC = (colSums(t(assay(cuimc)) > 0)[bact_incommon])/length(colnames(assay(cuimc))),
                       relabundance_GMrepo = (species_associated_with_D015179[bact_incommon, 'Nr..runs.in.which.the.species.genus.can.be.found'])/1697)

data_bact$relabundance_WES_CUIMC[which(is.na(data_bact$relabundance_WES_CUIMC))] = 0
data_bact$relabundance_GMrepo[which(is.na(data_bact$relabundance_GMrepo))] = 0

plt1 <- ggplot(data_bact, aes(x = relabundance_WES_CUIMC, y = relabundance_GMrepo)) + xlim(c(0,1)) + ylim(c(0,1)) + 
  geom_point(col = "darkblue",
             aes(size = 1.5, 
                 alpha = 0.8))# + scale_x_log10() +  scale_y_log10()


plt1 = plt1 + stat_cor(method = "spearman", label.x = 0.75, label.y = 0) + geom_smooth(alpha=0.3, method="lm") +
  geom_text_repel(max.overlaps = 1, 
                  aes(label = species))  + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                                                 panel.background = element_blank(),
                                                 axis.line = element_line(colour = "black"),
                                                 legend.position="none")


#Plots
bact_incommon = unique(c(rowData(sidra)$Species, species_associated_with_D015179$species))

data_bact = data.frame(species = bact_incommon,
                       relabundance_WGS_SIDRA = (colSums(t(assay(sidra)) > 0)[bact_incommon])/167,
                       relabundance_GMrepo = (species_associated_with_D015179[bact_incommon, 'Nr..runs.in.which.the.species.genus.can.be.found'])/1697)
data_bact$relabundance_WGS_SIDRA[which(is.na(data_bact$relabundance_WGS_SIDRA))] = 0
data_bact$relabundance_GMrepo[which(is.na(data_bact$relabundance_GMrepo))] = 0

plt2 <- ggplot(data_bact, aes(x = relabundance_WGS_SIDRA, y = relabundance_GMrepo)) + xlim(c(0,1)) + ylim(c(0,1)) + 
  geom_point(col = "darkblue",
             aes(size = 1.5, 
                 alpha = 0.8)) #+ scale_x_log10() +  scale_y_log10()


plt2 = plt2 + stat_cor(method = "spearman", label.x = 0, label.y = 1) + geom_smooth(alpha=0.3, method="lm") +
  geom_text_repel(max.overlaps = 7, 
                  aes(label = species))  + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                                                 panel.background = element_blank(),
                                                 axis.line = element_line(colour = "black"),
                                                 legend.position="none")

grid.arrange(plt1, plt2, nrow = 1)


#Plots


GOMS <- read.csv("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/GOMS.csv")
response_bact = get_taxID(GOMS[which(GOMS$Response == "R"), "Species"])
nonresponse_bact = get_taxID(GOMS[which(GOMS$Response == "NR"), "Species"])

tissue_bact = c('Bacteroides', 'Streptococcus', 'Prevotella', 'Fusobacterium',
                'Peptostreptococcus', 'Haemophilus', 'Bilophila', 'Delftia',
                'Gemella', 'Veillonella', 'Acinetobacter', 'Dialister',
                'Granulicatella')
lumen_bact = c("Pseudobutyrivibrio", 'Blautia', 'Faecalibacterium', 'Porphyromonas',
               'Lactobacillus', 'Roseburia', 'Dorea', 'Coprococcus')

tissue_bact_g = c('Haemophilus', 'Porphyromonas', 'Helicobacter', 'Brachyspira', 'Pasteurella',
                       'Moraxella', 'Rothia', 'Vagococcus','Granulicatella', 'Mitsuokella', 'Klebsiella', 
                       'Actinobacillus', 'Gemella','Veillonella','Akkermansia', 'Treponema','Bacteroides')
lumen_bact_g = c('Roseburia', 'Prevotella', 'Unclassified Victivallaceae', 'Selenomonas', 'Clostridium', 
               'Ruminococcus', 'Coprococcus', 'Clostridium', 'Mediterraneibacter', 'Blautia', 'Dorea',
               'Unclassified Erysipelotrichaeae', 'Faecalibacterium', 'Megasphaera', 'Bulleidia',
               'Collinsella', 'Dialister', 'Weissella', 'Streptococcus', 'Lactobacillus', 'Slackia', 
               'Methanosphaera', 'Acidaminococcus')


tissue_bact_s = unique(c(rowData(cuimc)$Species[which(rowData(cuimc)$Genus %in% tissue_bact_g)],
                         rowData(tcga)$Species[which(rowData(tcga)$Genus %in% tissue_bact_g)],
                         rowData(sidra)$Species[which(rowData(sidra)$Genus %in% tissue_bact_g)]))
lumen_bact_s = unique(c(rowData(cuimc)$Species[which(rowData(cuimc)$Genus %in% lumen_bact_g)],
                         rowData(tcga)$Species[which(rowData(tcga)$Genus %in% lumen_bact_g)],
                         rowData(sidra)$Species[which(rowData(sidra)$Genus %in% lumen_bact_g)]))

## Salz
cuimc_g <- agglomerateByRank(cuimc, rank ="Species", onRankOnly=TRUE)
sidra_g <- agglomerateByRank(sidra, rank ="Species", onRankOnly=TRUE)
bact_incommon = unique(c(rowData(cuimc_g)$Species, rowData(sidra)$Species))

data_bact = data.frame(species = bact_incommon,
                       relabundance_WGS_SIDRA = colSums(t(assay(sidra)) > 0)[bact_incommon]/length(colnames(assay(sidra))),
                       relabundance_WES_CUIMC = colSums(t(assay(cuimc_g)) > 0)[bact_incommon]/length(colnames(assay(cuimc_g))))
data_bact = data_bact[!duplicated(data_bact), ]
data_bact$relabundance_WGS_SIDRA[which(is.na(data_bact$relabundance_WGS_SIDRA))] = 0
data_bact$relabundance_WES_CUIMC[which(is.na(data_bact$relabundance_WES_CUIMC))] = 0


data_bact$lumen_or_bact = 'other'
data_bact[which(data_bact$species %in% c(response_bact)),'lumen_or_bact'] = 'response_bact'
data_bact[which(data_bact$species %in% c(nonresponse_bact)),'lumen_or_bact'] = 'nonresponse_bact'
data_bact[which(data_bact$species %in% c(lumen_bact_s, lumen_bact_g)),'lumen_or_bact'] = 'lumen'

# data_bact[which(data_bact$species %in% tissue_bact),'lumen_or_bact'] = 'tissue'

plt6 <- ggplot(data_bact, aes(x = relabundance_WES_CUIMC, y = relabundance_WGS_SIDRA)) + #geom_abline() +
  xlim(c(0,1)) + ylim(c(0,1)) +
  geom_point(aes(size = 3, colour = factor(lumen_or_bact), alpha = 0.7)) 

plt6 = plt6 + geom_abline() + #stat_cor(method = "spearman", label.x = 0, label.y = 1) + geom_smooth(alpha=0.3, method="lm",) +
  geom_text_repel(max.overlaps = 30, 
                  aes(label = ifelse(data_bact$lumen_or_bact == "other", "", data_bact$species), 
                      colour = lumen_or_bact))  + 
theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                                               panel.background = element_blank(),
                                               axis.line = element_line(colour = "black"),
                                              legend.position="none"
                                               )

plt6

ggsave( "~/Dropbox (Partners HealthCare)/cuimc_sidra2.pdf", 
        plt6, 
        width = 8,
        height = 8)


# pvals
cuimc2 <- agglomerateByRank(tcga_ea, rank ="Species", onRankOnly=TRUE)
sidra2 <- agglomerateByRank(tcga_aa, rank ="Species", onRankOnly=TRUE)
bact_incommon = intersect(rowData(tcga_ea)$Species, rowData(tcga_aa)$Species)

data_bact = data.frame(species = bact_incommon,
                       relabundance_WGS_SIDRA = colSums(t(assay(sidra2)) > 0)[bact_incommon]/length(colnames(assay(sidra2))),
                       relabundance_WES_CUIMC = colSums(t(assay(cuimc2)) > 0)[bact_incommon]/length(colnames(assay(cuimc2))))
data_bact$relabundance_WGS_SIDRA[which(is.na(data_bact$relabundance_WGS_SIDRA))] = 0
data_bact$relabundance_WES_CUIMC[which(is.na(data_bact$relabundance_WES_CUIMC))] = 0
# data_bact$relabundance_WES_CUIMC = 2*data_bact$relabundance_WES_CUIMC


data_bact$lumen_or_bact = 'other'
data_bact[which(data_bact$species %in% c(response_bact)),'lumen_or_bact'] = 'response_bact'
data_bact[which(data_bact$species %in% c(nonresponse_bact)),'lumen_or_bact'] = 'nonresponse_bact'
data_bact[which(data_bact$species %in% c(lumen_bact_s, lumen_bact_g)),'lumen_or_bact'] = 'lumen'

df_ = data.frame(a = data_bact$relabundance_WGS_SIDRA*length(colnames(assay(sidra2))),
                 b = data_bact$relabundance_WES_CUIMC*length(colnames(assay(cuimc2))),
                 c = length(colnames(assay(sidra2))) - data_bact$relabundance_WGS_SIDRA*length(colnames(assay(sidra2))),
                 d = length(colnames(assay(cuimc2))) - data_bact$relabundance_WES_CUIMC*length(colnames(assay(cuimc2))))
rownames(df_) =    data_bact$species
row_fisher <- function(row, alt = 'two.sided', cnf = 0.95) {
  f <- fisher.test(matrix(row, nrow = 2), alternative = alt, conf.level = cnf)
  return(c(row,
           p_val = f$p.value,
           or = f$estimate[[1]],
           or_ll = f$conf.int[1],
           or_ul = f$conf.int[2]))
}

# run
p_df_raw <- data.frame(t(apply(df_, 1, row_fisher)))
p_df = p_df_raw
p_df$tax_name = rownames(p_df)
p_df$lumen_or_not = data_bact$lumen_or_bact

p_df$minuslogpval = -log(p_df$p_val)
# p_df$minuslogpval[which(p_df$minuslogpval > 20)] = 20
p_df$logor = log(p_df$or)
p_df$names = rownames(p_df)
p = ggplot(p_df, aes(x = logor, y = minuslogpval)) +
  geom_point(
    aes(color = as.factor(p_df$lumen_or_not)),
    size = 3, stroke = 0.1,
    alpha = 0.9 # It's nice to add some transparency because there may be overlap.
  ) + scale_color_manual(values=c( "#E69F00", "salmon", "grey",   "#56B4E9")) + 
    geom_text_repel(
    aes(label = names),
    size = 3,
    seed = 42, 
    box.padding = 0.5,
    max.overlaps = 10,
    # arrow = arrow(length = unit(0.010, "npc")),
    nudge_x = .15,
    nudge_y = .5,
    color = "grey50"
  ) + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position=  "right",
           panel.background = element_blank(), axis.line = element_line(colour = "black")) + 
  geom_hline(yintercept=5, 
             color = "red", size=0.1)

# Marginal density plot of x (top panel) and y (right panel)
xplot <- ggdensity(p_df, "logor", fill = "lumen_or_not",
                   palette = c( "#E69F00", "salmon", "grey",   "#56B4E9")) 
sp <- p + rremove("legend")
xplot <- xplot + clean_theme() + rremove("legend")
# Arranging the plot using cowplot
library(cowplot)
plt_ = plot_grid(xplot, NULL, sp, NULL, ncol = 2, align = "hv", 
          rel_widths = c(2, 1), rel_heights = c(1, 2))

ggsave( "~/Dropbox (Partners HealthCare)/to_trash.pdf", 
        plt_, 
        width = 14,
        height = 8)


# 
# 
# # 
# # ids <- name2taxid(rowData(cuimc)$Species, out_type="summary")
# # x = tax_name(ids$name, get = c("genus"), db = "ncbi")
# # x = gn_parse_tidy(ids$name)
# 
# parse_names <- bdc_clean_names(sci_names = rowData(cuimc)$Species,
#                                save_outputs = FALSE)
# parse_names <-
#   parse_names %>%
#   dplyr::select(.uncer_terms, names_clean)
# database <- parse_names
# 
# x = bdc_query_names_taxadb(
#   rowData(cuimc)$Species,
#   replace_synonyms = TRUE,
#   suggest_names = TRUE,
#   suggestion_distance = 0.5,
#   db = "itis",
#   rank_name = NULL,
#   rank = NULL,
#   parallel = FALSE,
#   ncores = 2,
#   export_accepted = FALSE
# )
# 
# database <-
#   database %>%
#   dplyr::rename(verbatim_scientificName = scientificName) %>%
#   dplyr::select(-names_clean) %>%
#   dplyr::bind_cols(., query_names)
# 
# cuimc_gnr = gnr_resolve(rowData(cuimc)$Species, 
#                         with_canonical_ranks=T)
# result.cuimc <- 
#   cuimc_gnr[, c('submitted_name', 'matched_name2', 'score')] %>%
#   distinct() %>% group_by(submitted_name, matched_name2) %>%
#   filter(score == max(score)) %>%
#   arrange(submitted_name, matched_name2)
# result.cuimc = data.frame(result.cuimc)
# result.cuimc = result.cuimc[which(result.cuimc$matched_name2 != "Clostridium clostridiiforme"),] 
# name2taxid(result.cuimc$matched_name2)
# 
# sidra_gnr = gnr_resolve(rowData(sidra)$Species, 
#                         with_canonical_ranks=T)
# result.sidra <- 
#   sidra_gnr[, c('submitted_name', 'matched_name2', 'score')] %>%
#   distinct() %>% group_by(submitted_name, matched_name2) %>%
#   filter(score == max(score)) %>%
#   arrange(submitted_name, matched_name2)
# #Clostridium clostridiiforme
