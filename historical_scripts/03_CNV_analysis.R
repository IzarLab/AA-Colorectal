library(CINSignatureQuantification)
library(maftools)
library(dplyr)
library(tidyr)
library(ggplot2)
library(MASS)
library(ggplot2)
library(viridis)
library(ggpubr)

NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")
clini_NYC = data.frame(NYC_all@clinical.data)
clini_NYC$pks_reads = as.numeric(clini_NYC$pks_reads)
clini_NYC$pks_reads_presence = 0
clini_NYC$pks_reads_presence[which(clini_NYC$pks_reads > 0)] = 1
rm(NYC_all)

meta_ = clini_NYC
rownames(meta_) = clini_NYC$Tumor_Sample_Barcode

all_cnvs <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CNV_analysis/all_cnvs.txt", quote="\"", comment.char="")
colnames(all_cnvs) = c("Tumor_Sample_Barcode", "chromosome", "start", "end", "CNV_type", "rounded_cn",  "unrounded_cn")
all_cnvs = all_cnvs[,c("Tumor_Sample_Barcode", "chromosome", "start", "end", "unrounded_cn")]


CNV_metrics <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/cnv_agg_unmatch")
CNV_metrics$unrounded_cn = exp(CNV_metrics$log2)*2
CNV_metrics = CNV_metrics[which(CNV_metrics$probes > 20),]
cnvs_unmatched_ = table(CNV_metrics$Tumor_Sample_Barcode)
all_cnvs$unrounded_cn = exp(all_cnvs$unrounded_cn)*2
input_CINsig = all_cnvs[, c('chromosome', 'start', 'end', 'unrounded_cn', 'Tumor_Sample_Barcode')]
colnames(input_CINsig) = c('chromosome','start','end','segVal','sample')
mySigs_unmatched = CINSignatureQuantification::quantifyCNSignatures(input_CINsig)@activities$scaledAct3
# meta_ = meta_[intersect(rownames(mySigs_unmatched), rownames(meta_)),]

CNV_metrics <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/cnv_agg_batch")
CNV_metrics$unrounded_cn = exp(CNV_metrics$log2)*2
CNV_metrics = CNV_metrics[which(CNV_metrics$probes > 20),]
cnvs_matched_ = table(CNV_metrics$Tumor_Sample_Barcode)
input_CINsig = CNV_metrics[, c('chromosome', 'start', 'end', 'unrounded_cn', 'Tumor_Sample_Barcode')]
colnames(input_CINsig) = c('chromosome','start','end','segVal','sample')
mySigs_matched = CINSignatureQuantification::quantifyCNSignatures(input_CINsig)@activities$scaledAct3

meta_wCNVsigs <- merge(meta_, mySigs_matched,
              by="row.names", all=TRUE)

data_long <- meta_wCNVsigs %>%
  gather(Description, value, CX1:CX17)

ggboxplot(subset(data_long, !is.na(pks_reads_presence)), 
          x = 'pks_reads_presence',
          y= 'value', #facet.by = "Description",
          fill = 'Description', 
          xlab="") +
  #geom_bar(stat="identity", width=.5, position = "dodge") +
  #ylim(c(0,1.25)) + 
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) +
  stat_compare_means(comparisons = list(c("0", "1")) ,
                     method = "wilcox.test", 
                     hide.ns = F, 
                     vjust = 1.5,
                    method.args =  list(c(alternative = "t"))) + 
  facet_wrap(~Description, scales="free_y")

for_tsne = meta_wCNVsigs[, which(grepl("CX",colnames(meta_wCNVsigs)))]
for_tsne = for_tsne[complete.cases(for_tsne),]
x = Rtsne::Rtsne(for_tsne, perplexity =10)
# plot(x$Y, col = 1+1*(for_tsne$CX6>mean(for_tsne$CX6)))


data_long
new_meta_ = meta_wCNVsigs
new_meta_ = new_meta_[!is.na(new_meta_$Tumor_Sample_Barcode),]
NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged.maf")
NYC_all@clinical.data = data.table::setDT(new_meta_)
attributes(NYC_all)$cnv_data = input_CINsig
saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wCNV.maf")
