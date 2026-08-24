library("maftools")
library("ggformula")
library("tidyverse")
library("facetsSuite")
library("readxl")


setwd("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/")

# Load NYC CRCs
NYC_samples = list.files("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/MAF_fully_annotated", 
                         ".maf", full.names = T)

# Import genomic data
NYC_all = merge_mafs(NYC_samples)
all_mutations = rbind(NYC_all@data, NYC_all@maf.silent)

# Do filtering
all_mutations = all_mutations[which(all_mutations$FILTER != "common_variant"),]
all_mutations$t_vaf =  all_mutations$t_alt_count/all_mutations$t_depth
all_mutations$AFR_AF[which(is.na(all_mutations$AFR_AF))] = 0
all_mutations = all_mutations[which(all_mutations$AFR_AF < 0.001),]

# load meta data
clini_NYC = read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Tao_clinical.csv")
clini_NYC$novogene_name = gsub( ".* ", "", clini_NYC$Book3_Sheet1.Sample)
clini_NYC$novogene_name = gsub("-", "", clini_NYC$novogene_name)
clini_NYC$novogene_name = gsub("_recut", "r", clini_NYC$novogene_name)
add_prefix = stringr::str_extract_all(clini_NYC$novogene_name, "[A-Z]+")
add_prefix[lengths(add_prefix) == 0] <- NA
clini_NYC$novogene_name  = paste0(add_prefix, clini_NYC$novogene_name)
clini_NYC$Tumor_Sample_Barcode = clini_NYC$novogene_name
# Correct for one sample with mispelled name
clini_NYC$Tumor_Sample_Barcode[which(clini_NYC$Tumor_Sample_Barcode == "NA050023463n")] = "N050023463N"
clini_NYC = clini_NYC[which(clini_NYC$pickedupyet != ""),]
# CHECK IF NO SAMPLES ARE LOST (NYC_all@data$Tumor_Sample_Barcode should all be in metadata)
clini_NYC = clini_NYC[which(clini_NYC$Tumor_Sample_Barcode %in% unique(all_mutations$Tumor_Sample_Barcode)),]
batches_NYC = read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/batches_novogene.csv")
rownames(batches_NYC) = make.unique(batches_NYC$Sample)
clini_NYC$batches_novogene = batches_NYC[clini_NYC$Tumor_Sample_Barcode,]$Batch

#######################
# Find paired samples #
#######################

clini_NYC_paired = clini_NYC[which(clini_NYC$SurgicalSite == "colon"),]
table_pairs = table(clini_NYC_paired[c("Class", "PatientId")])
paired_samples_ = table_pairs[, which((table_pairs["N",] >= 1) & (table_pairs["T",] >= 1))]
trivial_pairs = colnames(paired_samples_[, which(colSums(paired_samples_) == 2)])
ambiguous_pairs = paired_samples_[, which(colSums(paired_samples_) > 2)]

#inspect ambiguous pairs
clini_NYC_ambiguous = clini_NYC_paired[which(clini_NYC_paired$PatientId %in% colnames(ambiguous_pairs)),]
#select pair member that is recut
patients_w_recut = table( gsub("r", "", clini_NYC_ambiguous$Tumor_Sample_Barcode))
patients_w_recut = patients_w_recut[which(patients_w_recut>1)]
clini_NYC_ambiguous = clini_NYC_ambiguous[which(!(clini_NYC_ambiguous$Tumor_Sample_Barcode %in% names(patients_w_recut))),]
#select pairs that have same Case Id
table_pairs = table(clini_NYC_ambiguous[c("Class", "CaseId")])
paired_samples_ = table_pairs[, which(!(colSums(table_pairs) > 1))]
clini_NYC_ambiguous = clini_NYC_ambiguous[which(!(clini_NYC_ambiguous$CaseId %in% colnames(paired_samples_))),]
#Find still ambiguous pairs
paired_samples_ = table(clini_NYC_ambiguous[c("Class", "PatientId")])
still_ambiguous_pairs = paired_samples_[, which(colSums(paired_samples_) > 2)]

non_best_Ts = c()
non_best_Ns = c()
for (patient in colnames(still_ambiguous_pairs))
{
  tmp_ = clini_NYC_paired[which(clini_NYC_paired$PatientId == patient),]
  non_best_T = tmp_[which(tmp_$Class == "T"),]
  non_best_T = non_best_T[which(non_best_T$Qubit..tube.conc. !=  max(non_best_T$Qubit..tube.conc.)), "Tumor_Sample_Barcode"]
  non_best_N = tmp_[which(tmp_$Class == "N"),]
  non_best_N = non_best_N[which(non_best_N$Qubit..tube.conc. !=  max(non_best_N$Qubit..tube.conc.)), "Tumor_Sample_Barcode"]
  non_best_Ts = c(non_best_Ts, non_best_T)
  non_best_Ns = c(non_best_Ns, non_best_N)
}
clini_NYC_ambiguous = clini_NYC_ambiguous[which(!(clini_NYC_ambiguous$Tumor_Sample_Barcode %in% c(non_best_Ts, non_best_Ns))),]
clini_NYC_paired = clini_NYC_paired[which((clini_NYC_paired$PatientId %in% trivial_pairs) | (clini_NYC_paired$Tumor_Sample_Barcode %in% clini_NYC_ambiguous$Tumor_Sample_Barcode)),]

clini_NYC$paired = 0
clini_NYC[which(clini_NYC$Tumor_Sample_Barcode %in% clini_NYC_paired$Tumor_Sample_Barcode), "paired"] = 1

# Best on a per patient basis
best_of_patient = c()
for (patient in unique(clini_NYC$PatientId))
{
  tmp_2 = clini_NYC[which(clini_NYC$PatientId == patient),]
  for (class_ in unique(tmp_2$Class))
  {
    tmp_ = tmp_2[which(tmp_2$Class == class_),]
    best_of_patient = c(best_of_patient, tmp_[which(tmp_$Qubit..tube.conc. == max(tmp_$Qubit..tube.conc.)), "Tumor_Sample_Barcode"])
  }
}

clini_NYC[which(clini_NYC$Tumor_Sample_Barcode %in% best_of_patient), "best_of_patient"] = 1

table(clini_NYC[c("Class", "PatientId")])

# Find # of pks reads
pks_table = read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/all_pks_reads", 
                       header = FALSE, sep = "\t", fill = TRUE)
pks_table = pks_table[sapply(pks_table, grepl, pattern = 'RG:')]
pks_table = gsub("RG:Z:", "", pks_table)
pks_table = gsub("_onlyMapped", "", pks_table)
pks_table = table(pks_table)
rownames(clini_NYC) = clini_NYC$Tumor_Sample_Barcode
clini_NYC$pks_reads = 0
clini_NYC[names(pks_table), "pks_reads"] = pks_table
clini_NYC[names(pks_table), "pks_reads_presence"] = (pks_table>0)*1

# Add CCF
to_compute_ccf <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CNV_analysis/to_compute_ccf.txt", quote="\"", comment.char="")
curated_purities_ploidies_cnvs2 = read.csv("~/Dropbox (Partners HealthCare)/curated_purities_ploidies_cnvs", row.names = 1)
colnames(to_compute_ccf) = c("sample", "chrom", "start", "end", "tcn.em", "lcn.em", "cf.em", "A")
to_compute_ccf[which(to_compute_ccf$cf.em == "."),] = "1"
to_compute_ccf[which(to_compute_ccf$lcn.em == "."),] = "1"
cols.num <- c( "start", "end", "tcn.em", "lcn.em", "cf.em")
to_compute_ccf[cols.num] <- sapply(to_compute_ccf[cols.num],as.numeric)

all_mutations_ccf = c()
for (i in unique(all_mutations$Tumor_Sample_Barcode))
{
  all_mutations_tmp = all_mutations[which(all_mutations$Tumor_Sample_Barcode == i),]
  if (i %in% unique(rownames(curated_purities_ploidies_cnvs2)))
    {
    to_compute_ccf_tmp = to_compute_ccf[which(to_compute_ccf$sample == i),]
    all_mutations_ccf = rbind(all_mutations_ccf, ccf_annotate_maf(maf = all_mutations_tmp, 
                                                                  segs = data.frame(to_compute_ccf_tmp), 
                                                                  algorithm = "em", 
                                                                  purity = curated_purities_ploidies_cnvs2[i,"purity"]),
                              fill=TRUE)
    } else {
      all_mutations_ccf = rbind(all_mutations_ccf, all_mutations_tmp, fill=TRUE)
    }
}

all_mutations = all_mutations_ccf
all_mutations[is.na(all_mutations$ccf_expected_copies)]$ccf_expected_copies = all_mutations[is.na(all_mutations$ccf_expected_copies)]$t_vaf
all_mutations[is.na(all_mutations$clonality)]$clonality = ifelse(all_mutations$ccf_expected_copies[is.na(all_mutations$clonality)] > 0.7, "CLONAL", "SUBCLONAL")

# Add genomic data to clinical
clini_NYC = cbind(clini_NYC[intersect(clini_NYC$Tumor_Sample_Barcode, all_mutations$Tumor_Sample_Barcode),], as.data.frame.matrix(table(all_mutations$Tumor_Sample_Barcode, 
                                                        all_mutations$clonality)[intersect(clini_NYC$Tumor_Sample_Barcode, all_mutations$Tumor_Sample_Barcode),]))
# NYC_all@clinical.data = data.table::setDT(NYC_all@clinical.data)

NYC_all = read.maf(maf = all_mutations, clinicalData = clini_NYC)
rm(all_mutations, clini_NYC)

# MSI_samples = NYC_all@variant.type.summary$Tumor_Sample_Barcode[which((NYC_all@variant.type.summary$DEL+NYC_all@variant.type.summary$INS) > 200)]
POLE_samples_V411L = as.character(NYC_all@data$Tumor_Sample_Barcode[which(paste(NYC_all@data$Hugo_Symbol, NYC_all@data$HGVSp_Short) %in% c("POLE p.V411L"))])
POLE_samples_P286R = as.character(NYC_all@data$Tumor_Sample_Barcode[which(paste(NYC_all@data$Hugo_Symbol, NYC_all@data$HGVSp_Short) %in% c("POLE p.P286R"))])

MSI_samples <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/all_samples.msisensor", 
                             header=FALSE, row.names = 1)
NYC_all@clinical.data$MSI_Score = MSI_samples[NYC_all@clinical.data$Tumor_Sample_Barcode,]$V4
MSI_samples = rownames(MSI_samples[which(as.numeric(MSI_samples$V4) > 20),])

NYC_all@clinical.data$poleV411L = "0"
NYC_all@clinical.data$poleV411L[NYC_all@clinical.data$Tumor_Sample_Barcode %in% POLE_samples_V411L] = "V411L"

NYC_all@clinical.data$poleP286RL = "0"
NYC_all@clinical.data$poleP286RL[NYC_all@clinical.data$Tumor_Sample_Barcode %in% POLE_samples_P286R] = "P286R"

NYC_all@clinical.data$msin = 0
NYC_all@clinical.data$msin[NYC_all@clinical.data$Tumor_Sample_Barcode %in% MSI_samples] = 1

# Add Hanina meta data
epidata <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Hanina_clinical.csv", header = T)
rownames(epidata) = epidata$Accession.Number
Tum_location_equivalence <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Tum_location_equivalence.csv")
rownames(Tum_location_equivalence) = Tum_location_equivalence$Clinical.annotation
epidata$tumor_location = (as.factor(Tum_location_equivalence[epidata$Tissue.Site,"Tumor.location"]))
epidata$tumor_location2 = epidata$tumor_location

epidata$tumor_location2[which(epidata$Original.Tissue.Site == "ASCENDING COLON")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "CECAL")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "CECUM")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "COLON RIGHT")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "COLON, RIGHT")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "R COLON")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "RIGHT COLON")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "R COLON, CECUM")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "STOMACH(D),RIGHT COLON(A)")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "R COLON, ILEUM")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "R COLON/ILEUM")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "LIVER SEGMENT 1(B); R COLON(G)")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "COLON AND TERMINAL ILEUM AND APPENDIX")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "COLON AND TERMINAL ILEUM AND APPENDIX")] = "Right"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "COLON LEFT")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "DESCENDING COLON")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "LEFT COLON")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "LEFT COLON CA")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "RECTALSIGMOID COLON")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "RECTOSIGMOID")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "SIGMOID")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "RECTUM SIGMOID")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "SIGMOID - RECTAL COLON")] = "Left"
epidata$tumor_location2[which(epidata$Original.Tissue.Site == "SIGMOID COLON")] = "Left"

epidata$tumor_location3 = epidata$tumor_location2
epidata$tumor_location3[which(epidata$Annotations_post_call_wHanina_07_27_2023 == "Left sided because diverticulosis")] = "Left"
epidata$tumor_location3[which(epidata$Annotations_post_call_wHanina_07_27_2023 == "Left sided because Splenic flexure")] = "Left"
epidata$tumor_location3[which(epidata$Annotations_post_call_wHanina_07_27_2023 == "Left sided, Hanina checked the staff notes")] = "Left"
epidata$tumor_location3[which(epidata$Annotations_post_call_wHanina_07_27_2023 == "Right sided because “Appendix”")] = "Right"

epidata$tumor_location4 = epidata$tumor_location3
epidata$tumor_location4[intersect(which(is.na(epidata$tumor_location4)),
                                  grep("small intestine", tolower(epidata$Diagnosis)))] = "Right"
epidata$tumor_location4[intersect(which(is.na(epidata$tumor_location4)),
                                  grep("cecum", tolower(epidata$Diagnosis)))] = "Right"
epidata$tumor_location4[intersect(which(is.na(epidata$tumor_location4)),
                                  grep("rectum", tolower(epidata$Diagnosis)))] = "Left"
epidata$tumor_location4[intersect(which(is.na(epidata$tumor_location4)),
                                  grep("recto", tolower(epidata$Diagnosis)))] = "Left"
epidata$tumor_location4[intersect(which(is.na(epidata$tumor_location4)),
                                  grep("sigmoid", tolower(epidata$Diagnosis)))] = "Left"



NYC_all@clinical.data$pickedupyet <- NULL
NYC_all@clinical.data$To.be.decided <- NULL
NYC_all@clinical.data$F34 <- NULL
NYC_all@clinical.data = cbind(NYC_all@clinical.data, epidata[NYC_all@clinical.data$SpecimenNo,])

# Add mapped/ unmapped info
mapped_unmapped <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/mapped_unmapped.txt", quote="\"", comment.char="")
mapped_unmapped = data.frame(Tumor_Sample_Barcode = mapped_unmapped[seq(1, nrow(mapped_unmapped), 3), ],
                             unmapped_counts = as.numeric(mapped_unmapped[seq(2, nrow(mapped_unmapped), 3), ]),
                             mapped_counts = as.numeric(mapped_unmapped[seq(3, nrow(mapped_unmapped), 3), ]))
rownames(mapped_unmapped) = mapped_unmapped$Tumor_Sample_Barcode                             
NYC_all@clinical.data$unmapped_counts = mapped_unmapped[NYC_all@clinical.data$Tumor_Sample_Barcode, "unmapped_counts"]
NYC_all@clinical.data$mapped_counts = mapped_unmapped[NYC_all@clinical.data$Tumor_Sample_Barcode, "mapped_counts"]

# Add smoking
smoking_ <- readxl::read_excel("CDG-938 Smoking Hx 27JULY23.xlsx")
rownames(smoking_) = make.unique(smoking_$`Accession Number`)
NYC_all@clinical.data$smoking = smoking_[NYC_all@clinical.data$Accession.Number,]$Smoking_reannotated_Carino_07_27_2023
NYC_all@clinical.data$smoking[which(NYC_all@clinical.data$smoking == "NA")] = NA

saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged2.maf")

NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged2.maf")

# Add metadata
metadata_nov2024_S0 <- data.frame(read_excel("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/metadata_nov2024.xlsx", sheet = "AA CRC data "))
# metadata_nov2024_S1 <- data.frame(read_excel("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/metadata_nov2024.xlsx", sheet = 2))
# metadata_nov2024_S1$MRN = metadata_nov2024_S1$mrn
# metadata_nov2024_merged = merge(metadata_nov2024_S0, metadata_nov2024_S1, by = "MRN")
for (sample_ in 1:length(metadata_nov2024_S0$PatientId))
{
  if(is.na(metadata_nov2024_S0[sample_,]$SEX))
  {
    row_w_info = order(metadata_nov2024_S0[which(metadata_nov2024_S0$PatientId == metadata_nov2024_S0[sample_,]$PatientId), 'SEX'])[1]
    metadata_nov2024_S0[sample_, c('SEX', 'PATHOLOGY.STAGING',	'TNM.STAGE',	'PATHOLOGIC.GRADE',	'METASTATIC.RECURRENCE',
                                   'DATE.OF.METASTATIC.RECURRENCE',	'TIME.FROM.PRIMARY.TUMOR.TO.METASTATIC.RECURRENCE..DAYS.',
                                   'ADJUVANT.THERAPY',	'TYPE.OF.ADJUVANT.THERAPY',	'POST.METASTASIS.TREATMENT', 
                                   'ALIVE.DEAD',	'DATE.OF.LAST.FOLLOW.UP.OR.DEATH', 	'YEAR.OF.PRIMARY.TUMOR.RESECTION')] = 
      metadata_nov2024_S0[which(metadata_nov2024_S0$PatientId == metadata_nov2024_S0[sample_,]$PatientId), c('SEX', 'PATHOLOGY.STAGING',	'TNM.STAGE',	'PATHOLOGIC.GRADE',	'METASTATIC.RECURRENCE',
                                                                                                             'DATE.OF.METASTATIC.RECURRENCE',	'TIME.FROM.PRIMARY.TUMOR.TO.METASTATIC.RECURRENCE..DAYS.',
                                                                                                             'ADJUVANT.THERAPY',	'TYPE.OF.ADJUVANT.THERAPY',	'POST.METASTASIS.TREATMENT', 
                                                                                                             'ALIVE.DEAD',	'DATE.OF.LAST.FOLLOW.UP.OR.DEATH', 	'YEAR.OF.PRIMARY.TUMOR.RESECTION')][row_w_info,]
  }
}

metadata_nov2024_merged = metadata_nov2024_S0
NYC_all@clinical.data = data.table::as.data.table(merge(metadata_nov2024_merged[, c('SEX', 'PATHOLOGY.STAGING',	'TNM.STAGE',	'PATHOLOGIC.GRADE',	'METASTATIC.RECURRENCE',
                                                         'DATE.OF.METASTATIC.RECURRENCE',	'TIME.FROM.PRIMARY.TUMOR.TO.METASTATIC.RECURRENCE..DAYS.',
                                                         'ADJUVANT.THERAPY',	'TYPE.OF.ADJUVANT.THERAPY',	'POST.METASTASIS.TREATMENT', 
                                                         'ALIVE.DEAD',	'DATE.OF.LAST.FOLLOW.UP.OR.DEATH', 	'YEAR.OF.PRIMARY.TUMOR.RESECTION',
                                                         'novogene_name')], data.frame(NYC_all@clinical.data), 
          by = "novogene_name", all = T))

# NYC_all = subsetMaf(NYC_all, clinQuery = "SurgicalSite == 'colon'", mafObj = T)
NYC_all@clinical.data$best_of_patient[which(NYC_all@clinical.data$SurgicalSite == "liver")] = 1
NYC_all@clinical.data$Class[which(NYC_all@clinical.data$Class == "@")] = "T"
NYC_all = subsetMaf(NYC_all, clinQuery = "best_of_patient == 1", mafObj = T)


saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")

# NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")
# NYC_all@clinical.data$SurgicalSite_original = NYC_all@clinical.data$SurgicalSite
# NYC_all@clinical.data$SurgicalSite[which(NYC_all@clinical.data$Annotations_post_call_wHanina_07_27_2023 == "This is a GI sample, to exclude from the analysis")] = "GI"
# saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")


# sampleswap = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/sampleswap.RDS")
# cor_table = cor(sampleswap$AF_table)
# colnames(cor_table) = gsub(".clean", "", colnames(cor_table))
# rownames(cor_table) = gsub(".clean", "", rownames(cor_table))
# clinical = data.frame(NYC_all@clinical.data)
# rownames(clinical) = clinical$Tumor_Sample_Barcode
# clinical = clinical[, c("PatientId","CaseId","SpecimenNo","BlockId",
#                         "qryBlock.AliquotId","Class","BlockLabel","BlockType","PathClass","UnderScopeType","UnderScopeComment",    
#                         "OriginalTumorPurity","BlockAvailable","SurgicalSite","PrimarySite","Seq.","Book3_Sheet1.Sample","Run.ID",               
#                         "Assay.Name","Test.Name","Test.Date","Qubit..tube.conc.","Units","Original.sample.conc.","Units1", "batches_novogene")]
# 
# pheatmap::pheatmap(cor_table[c("T050024547T", "N050024546N",  "T050057034T",  "T050013167Tr","N050057033Nr", "N050057033N"),
#                              c("T050024547T", "N050024546N", "T050057034T","T050013167Tr",  "N050057033Nr", "N050057033N")], cluster_cols = F, cluster_rows = F)
# 
# clinical[c("T050024547T", "N050024546N", "N050057033Nr", "N050057033N", "T050013167Tr", "T050057034T"),]
# 
# 
# df_ = c()
# for (i in unique(NYC_all@clinical.data$PatientId))
# {
#   samples_ = NYC_all@clinical.data[which(NYC_all@clinical.data$PatientId == i),]$Tumor_Sample_Barcode
#   if (length(samples_) > 1 )
#   {
#     x = expand.grid(samples_, samples_)
#     x = data.frame(t(apply(x, 1, sort)))
#     x = x[which(x$X1 != x$X2),]
#     x = x[!duplicated(x),]
#     x = data.frame(x, stringsAsFactors = F)
#     for (j in 1:length(x$X1))
#     {
#       df_ = rbind(df_, cbind(i, as.character(x[j, 'X1']), as.character(x[j, 'X2']), 
#                              paste(cor_table[as.character(x[j, 'X1']), as.character(x[j, 'X2'])])))
#       # delete rows by name
#       cor_table[as.character(x$X1[j]), as.character(x$X2[j])] = NA
#       cor_table[as.character(x$X2[j]), as.character(x$X1[j])] = NA
#     }
#   }
# }
# 
# cor_table = cor_table[!colnames(cor_table) %in% c("T050024547T", "N050024546N",  "T050057034T",  "T050013167Tr","N050057033Nr", "N050057033N"),
#           !rownames(cor_table) %in% c("T050024547T", "N050024546N", "T050057034T","T050013167Tr",  "N050057033Nr", "N050057033N")]
# df_ = df_[which(!df_[,2] %in% c("T050024547T", "N050024546N",  "T050057034T",  "T050013167Tr","N050057033Nr", "N050057033N")),]
# df_ = df_[which(!df_[,3] %in% c("T050024547T", "N050024546N",  "T050057034T",  "T050013167Tr","N050057033Nr", "N050057033N")),]
# 
# cor_table[which(cor_table > 0.8)]
# 
# cor_table[which(cor_table == 1)] = NA
# boxplot(as.numeric(df_[,4]), cor_table)
# 
# 
# 
# tsb_ = NYC_all@clinical.data$Row.names[which(NYC_all@clinical.data$PatientId %in% c("4525", "10355", "10394", "10368"))]
# 
# APC_muts = NYC_all@data[which(NYC_all@data$Hugo_Symbol == "APC"),]
# View(APC_muts[which(APC_muts$Tumor_Sample_Barcode %in% tsb_),c("ccf_expected_copies")])
# 
