library(maftools)
library(ggplot2)
library(ggrepel)
library(scales)
list_samples = list.files("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/HLA_types/", pattern = '*resu*')
all_hlas = data.frame(row.names = c("HLA-A",
                                    "HLA-B",
                                    "HLA-C",
                                    "HLA-DRB1",
                                    "HLA-DQA1",
                                    "HLA-DQB1",
                                    "HLA-DPA1",
                                    "HLA-DPB1",
                                    "HLA-DMA",
                                    "HLA-DMB",
                                    "HLA-DOA",
                                    "HLA-DOB",
                                    "HLA-DRA",
                                    "HLA-DRB2",
                                    "HLA-DRB3",
                                    "HLA-DRB5",
                                    "HLA-DRB6",
                                    "HLA-DRB9",
                                    "HLA-E",
                                    "HLA-F",
                                    "HLA-G",
                                    "HLA-H",
                                    "HLA-J",
                                    "HLA-K",
                                    "HLA-L",
                                    "HLA-V"))
all_hlas_v2 = all_hlas
all_hlas_v3 = all_hlas

for (i in list_samples)
  {
  # i = "N050008643N_final.result.txt"
  sample_name = gsub("_.*", "", i)
  hla_ <- read.delim(paste0("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/HLA_types/",i),
                                         header = F)[,2:3]
  hla_$hla_id = gsub( "\\*.*", "", hla_$V2)
  hla_ = hla_[which(!(hla_$hla_id == "Not typed")),]
  if (sum(duplicated(hla_$hla_id)) > 0)
    {
    hla_ = hla_[which(!(duplicated(hla_$hla_id))),]
    }
  hla_$V4 = ifelse(hla_$V3 == "-", "Homozygous", "Heterozygous")
  rownames(hla_) = make.unique(hla_$hla_id)
  hla_ = hla_[rownames(all_hlas),]
  hla_$V5 = sample_name
  
  hla_$V2 = sub('^([^:]+:[^:]+).*', '\\1', hla_$V2)
  hla_$V3 = sub('^([^:]+:[^:]+).*', '\\1', hla_$V3)
  
  all_hlas_v3[,sample_name] = cbind(hla_$V2, hla_$V3)
  sorted_rows = data.frame(hla_$V2, hla_$V3)
  sorted_rows = sorted_rows[which(!(is.na(sorted_rows$hla_.V2))),]
  sorted_rows = t(apply(sorted_rows,1,sort))
  hla_$V6 = NA
  if (dim(sorted_rows)[1] > 1)
  {
    rownames(sorted_rows) = gsub("\\*.*", "", sorted_rows[,2])
    hla_[rownames(sorted_rows),]$V6 = paste0(sorted_rows[,1],
                                             "/", 
                                             sorted_rows[,2])
  }
  all_hlas_v2[,sample_name] = hla_$V6
  all_hlas[,sample_name] = hla_$V4
}

# all_hlas_v3 = all_hlas_v3[c("HLA-A", "HLA-B", "HLA-C",
#                       "HLA-E", "HLA-F", "HLA-G", "HLA-H", 
#                       #"HLA-J", "HLA-K",
#                       # "HLA-L", "HLA-V")
#                       "HLA-DPA1","HLA-DPB1",
#                       # "HLA-DMA",  "HLA-DMB",
#                       # "HLA-DOA", "HLA-DOB",
#                       "HLA-DQA1", "HLA-DQB1",
#                       "HLA-DRA", "DRB2", "DRB3", "DRB5", "DRB6", "DRB9")
#                     ,]

par(mar = c(10,3,2,2))
# barplot(sort(table(unlist(all_hlas_v3)), decreasing = T)[2:10], las =2)
# barplot(sort(table(unlist(all_hlas_v3[1:3,])), decreasing = T)[3:20], las =2)

plot_AF = function(allelefrequencies_data)
  {
    allelefrequencies_NYC = sort(table(unlist(all_hlas_v3)), decreasing = T)[-1]
    names(allelefrequencies_NYC) = gsub("HLA-", "", names(allelefrequencies_NYC))
    allelefrequencies_NYC = allelefrequencies_NYC/(2*383)

    df_ = data.frame(names_ = names(allelefrequencies_NYC),
                      Allele_database = allelefrequencies_data[names(allelefrequencies_NYC),"Frequency"],
                     CUMC_cohort = as.numeric(allelefrequencies_NYC))

    p <- ggplot(df_, aes(Allele_database, CUMC_cohort, label = names_)) +
      geom_point(color = "red")
    p2 <- p + geom_text_repel(max.overlaps = 5) + labs(title = "HLA typing")  +
      xlab(label = paste("Frequency in database: ", allelefrequencies_data$Sample_Size[1])) +
      ylab(label = "Frequency in CUMC cohort (n=180)") +
      scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x),
                    labels = trans_format("log10", math_format(10^.x))) +
      scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
                    labels = trans_format("log10", math_format(10^.x))) +
      theme_bw() + stat_cor(method = "spearman", label.x = -3, label.y = -0.5)
    return(p2)
    }


allelefrequencies_data <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/allelefrequencies_data_caucasian.txt",
                                     comment.char="#", row.names = 1)
rownames(allelefrequencies_data) = allelefrequencies_data$Allele
p1 = plot_AF(allelefrequencies_data)
allelefrequencies_data_AA <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/allelefrequencies_data.txt",
                                     comment.char="#", row.names = 1)
rownames(allelefrequencies_data_AA) = allelefrequencies_data_AA$Allele
p2 = plot_AF(allelefrequencies_data_AA)

gridExtra::grid.arrange(p1, p2, ncol = 2)




Hom_percent <- colSums(all_hlas == "Homozygous", na.rm = T)/ (colSums(all_hlas == "Heterozygous", na.rm = T) + colSums(all_hlas == "Homozygous", na.rm = T))
new_meta_ = data.frame(t(t(Hom_percent)))



NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA.maf")
old_meta = data.frame(NYC_all@clinical.data)
rownames(old_meta) = old_meta$Tumor_Sample_Barcode

new_meta_x <- merge(old_meta, new_meta_,
                   by="row.names", all=TRUE)

new_meta_ = as.data.frame(new_meta_x)
df_ = c()
for (i in 1:384)
{
  if(!is.na(new_meta_[i,]$t.t.Hom_percent..))
  {
    pat_ID = as.character(new_meta_[i,"PatientId"])
    df_ = rbind(df_,
                (c(new_meta_[i,"Tumor_Sample_Barcode"], 
                as.numeric(new_meta_[which(new_meta_$PatientId == pat_ID), "t.t.Hom_percent.."])[1:2],
                var(as.numeric(new_meta_[which(new_meta_$PatientId == pat_ID), "t.t.Hom_percent.."])) == 0)))
    # new_meta_[which(new_meta_$PatientId == pat_ID), "t.t.Hom_percent.."] = new_meta_[i,"t.t.Hom_percent.."]
  }
}

new_meta_ = new_meta_[which(!is.na(new_meta_$Tumor_Sample_Barcode)),]

# new_meta__ = new_meta_
# new_meta_ = new_meta__
new_meta_ = data.frame(cbind(new_meta_, t(all_hlas_v2)[new_meta_$Tumor_Sample_Barcode,]))

df_ = c()
new_meta_tmp = c()
for (i in new_meta_$PatientId)
{
  tmp_ = data.frame(new_meta_[which(new_meta_$PatientId == i), grepl( "HLA" , colnames(new_meta_))])
  tmp_[is.na(tmp_)] <- "---"
  if (nrow(tmp_) == 1)
    {new_meta_tmp = rbind(new_meta_tmp, as.character(apply(tmp_, 2, sort)[colnames(tmp_)]))
    }else{
    new_meta_tmp = rbind(new_meta_tmp, as.character(apply(tmp_, 2, sort)[nrow(tmp_), colnames(tmp_)]))}
}

new_meta_[, grepl( "HLA" , colnames(new_meta_))] = new_meta_tmp

new_meta_tmp = new_meta_
rownames(new_meta_tmp) = new_meta_tmp$Tumor_Sample_Barcode

df_ = c()
for (i in names(sort(table(unlist(all_hlas_v3)), decreasing = T)[6:100]))
{
  tmp_ = apply(new_meta_tmp,2,function(x){grepl(gsub( "\\*", "", i), gsub( "\\*", "", x))})
  new_meta_tmp$wHLA = 0
  new_meta_tmp[new_meta_tmp$Tumor_Sample_Barcode[apply(X = tmp_, 1, any)],]$wHLA = 1
  df_ = rbind(df_,
              c(i, wilcox.test(as.numeric(new_meta_tmp$Age) ~ new_meta_tmp$wHLA)$p.value))
}

df_ = data.frame(df_)
df_$X2 = as.numeric(df_$X2)*100

tmp_ = apply(new_meta_tmp,2,function(x){grepl(gsub( "\\*", "", "-/HLA-DQB1*05:01"), gsub( "\\*", "", x))})
new_meta_tmp$wHLA = 0
new_meta_tmp[new_meta_tmp$Tumor_Sample_Barcode[apply(X = tmp_, 1, any)],]$wHLA = 1
# boxplot(new_meta_tmp$Age~ new_meta_tmp$wHLA)

NYC_all@clinical.data = data.table::setDT(new_meta_)
new_meta_$Row.names <- NULL
new_meta_$Row.names.1 <- NULL
new_meta_$Row.names.2 <- NULL
saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")

