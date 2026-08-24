`%notin%` <- Negate(`%in%`)
library("KEGGREST")
library("maftools")
pathways = system.file("extdata", "BP_SMGs.txt.gz", 
                       package = "maftools")
pathways = data.table::fread(file = pathways, skip = "Gene")
hsa_pathways <- keggList("pathway", "hsa") %>% 
  tibble(pathway = names(.), description = .)
hsa_pathways_CRC = (data.frame(wnt ='hsa04310', #wnt
                              apopt = 'hsa04210', #apopt
                              mapk ='hsa04010', #mapk
                              cell_cycle='hsa04110', #cell_cycle
                              TGFB='hsa04350', #TGFB
                              PI3K= 'hsa04151', #PI3K
                              NFKB='hsa04064', #NFKB
                              TFs_CRC ='hsa05202', #TFs cancer
                              NOTCH='hsa04330', #NOTCH
                              mtor='hsa04150', #mtor
                              tcell = "hsa04660",
                              antigen='hsa04612'
                              )) #antigen)
#Get the list of numbers, gene symbols and gene description
pathways_ = c()
for (i in 1:length(hsa_pathways_CRC))
{
  names_ <- keggGet(hsa_pathways_CRC[1,i])[[1]]$GENE
  namesodd <-  names_[seq(0,length(names_),2)]
  namestrue <- gsub("\\;.*","",namesodd)
  pathways_ = rbind(pathways_,
                    data.frame(Gene= na.omit(namestrue),
                               Pathway = names(hsa_pathways_CRC[i]),
                          stringsAsFactors = FALSE))
}

NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA.maf")
NYC_all = subsetMaf(NYC_all, clinQuery = "SurgicalSite == 'colon'")
NYC_all = subsetMaf(NYC_all, clinQuery = "paired == '1'")
NYC_N = subsetMaf(NYC_all, clinQuery = "Class == 'N'")
NYC_T = subsetMaf(NYC_all, clinQuery = "Class == 'T'")
OncogenicPathways(maf = NYC_N, 
                  pathways = pathways_)

NYC_N@clinical.data$TCRA = as.numeric(NYC_N@clinical.data$TCRA)
oncoplot(maf = NYC_N, 
                  pathways = pathways_, 
         clinicalFeatures = "TCRA"
         )


NYC_T@clinical.data$TCRA = as.numeric(NYC_T@clinical.data$TCRA)
oncoplot(maf = NYC_T, 
         pathways = pathways_, 
         clinicalFeatures = c( "msin","Class", "pole"),
        sortByAnnotation = T
)

pathways_[which(pathways_$Pathway=='antigen'),]$Gene

NYC_T_antigen = subsetMaf(NYC_T, query = "Hugo_Symbol %in% pathways_[which(pathways_$Pathway=='antigen'),]$Gene")
NYC_T_nonantigen = subsetMaf(NYC_T, query = "Tumor_Sample_Barcode %notin% NYC_T_antigen@clinical.data$Tumor_Sample_Barcode")

NYC_N_antigen = subsetMaf(NYC_N, clinQuery  = "PatientId %in% NYC_T_antigen@clinical.data$PatientId")
NYC_N_nonantigen = subsetMaf(NYC_N, clinQuery  = "PatientId %in% NYC_T_nonantigen@clinical.data$PatientId")

df_ = data.frame(t(cbind(
      rbind("N", NYC_N_antigen@clinical.data$PatientId, NYC_N_antigen@clinical.data$TCRA),
      rbind("N", NYC_N_nonantigen@clinical.data$PatientId, NYC_N_nonantigen@clinical.data$TCRA),
      rbind("T_APMmt", NYC_T_antigen@clinical.data$PatientId, NYC_T_antigen@clinical.data$TCRA),
      rbind("T_APMwt", NYC_T_nonantigen@clinical.data$PatientId, NYC_T_nonantigen@clinical.data$TCRA))))
colnames(df_) = c("sample_type", "PatientId", "TCRA")
df_$TCRA = as.numeric(df_$TCRA)

ggplot(df_, aes(x = sample_type, y = TCRA)) + 
  geom_boxplot(aes(fill = sample_type), alpha = 0.5) +
  # geom_line(aes(group = PatientId), color = "darkgrey", size = 0.2) + 
  geom_point(size = 2) + theme_bw()  + 
  stat_compare_means(comparisons = list(c("T_APMmt", "N"),
                                        c("T_APMwt", "N"),
                                          c("T_APMwt", "T_APMmt")),
                     paired = F,
                     method.args = list(alternative = "t"))



pat_id = c('10381','10379','4525','10355','10305','10392','10394','10368')

genes_ <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/MutPanningGeneTumorPairs.csv")
genes_ = genes_[which(genes_$Cancer.Type %in% c("Colorectal")),]
NYC_tostainN = subsetMaf(NYC_N, clinQuery = "PatientId %in% pat_id")
NYC_tostainT = subsetMaf(NYC_T, clinQuery = "PatientId %in% pat_id")

oncoplot(NYC_N,
           clinicalFeatures = "PatientId", 
           genes = unique(genes_$Gene))

oncoplot(NYC_tostainN,
         clinicalFeatures = "PatientId", 
         genes = unique(genes_$Gene))

coOncoplot(NYC_tostainN, NYC_tostainT, m1Name = "Normal", m2Name = "Tumor",
           clinicalFeatures1 = "PatientId", 
           clinicalFeatures2 = "PatientId", 
           genes = unique(genes_$Gene))

