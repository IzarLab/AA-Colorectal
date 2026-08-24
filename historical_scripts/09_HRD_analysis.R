library('HRDCNA')
library('CNpare')
library('ggExtra')
library('Homo.sapiens')
library('dplyr')
library('ggpubr')
library('ggrepel')

getCNbins2 <- function (posBins, data, samples) 
{
  # data = all_cnvs
  # samples = unique(all_cnvs$sample)
  pb = data.table::rbindlist(posBins)
  data$chromosome = as.numeric(data$chromosome)
  data <- data.table::as.data.table(data[, c(5, 4, 1:3)])
  pb$chromosome = as.numeric(pb$chromosome)
  data.table::setkey(pb, chromosome, start, end)
  overlap <- as.data.frame(data.table::foverlaps(data, pb))
  out <- list()
  out <- lapply(seq_len(nrow(pb)), function(b) getCNbins.bin(b, 
                                                             pb, overlap, samples))
  cn <- as.matrix(do.call(rbind, out))
  colnames(cn) <- samples
  rownames(cn) <- paste0(pb$chromosome, ":", as.numeric(pb$start), "-", as.numeric(pb$end))
  return(cn)
}

## ----pos_bins-----------------------------------------------------------------
allchr=c(1:22) #Add 23 if want to include chrX
lengthChr<-lengthChr
posBins <- lapply(allchr,function(chr) 
  getBinsStartsEnds(window=1e6, chr, lengthChr[chr]))


# Select colonic samples
clini_NYC = read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Tao_clinical.csv")
clini_NYC$novogene_name = gsub( ".* ", "", clini_NYC$Book3_Sheet1.Sample)
clini_NYC$novogene_name = gsub("-", "", clini_NYC$novogene_name)
clini_NYC$novogene_name = gsub("_recut", "r", clini_NYC$novogene_name)
add_prefix = stringr::str_extract_all(clini_NYC$novogene_name, "[A-Z]+")
add_prefix[lengths(add_prefix) == 0] <- NA
clini_NYC$novogene_name  = paste0(add_prefix, clini_NYC$novogene_name)
clini_NYC$Tumor_Sample_Barcode = clini_NYC$novogene_name
clini_NYC = data.frame(Tumor_Sample_Barcode = clini_NYC$Tumor_Sample_Barcode,
          SurgicalSite = clini_NYC$SurgicalSite)
clini_NYC = clini_NYC[which(clini_NYC$SurgicalSite == "colon"),]
clini_NYC = unique(c(clini_NYC$Tumor_Sample_Barcode, 
              paste0(clini_NYC$Tumor_Sample_Barcode,".random.match")))

## ----Read_CUIMC-----------------------------------------------------------------
all_cnvs <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/all_cnvs.txt", quote="\"", comment.char="")
colnames(all_cnvs) = c("sample", "chromosome", "start", "end", "CNV_type", "cnv", "segVal")
all_cnvs = all_cnvs[,c("sample", "chromosome", "start", "end", "segVal")]
all_cnvs$chromosome = as.numeric(all_cnvs$chromosome)
all_cnvs = all_cnvs[which(all_cnvs$chromosome %in% seq(1:22)),]
all_cnvs$chromosome = as.character(all_cnvs$chromosome)
all_cnvs = all_cnvs[which(all_cnvs$sample %in% intersect(all_cnvs$sample,
                                                          clini_NYC)),]

## ----Read_TCGA-----------------------------------------------------------------
all_tcga_cnvs <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CNV_analysis/TCGA_data/data_cna_hg19.seg")
all_tcga_cnvs = all_tcga_cnvs[,c("ID", "chrom", "loc.start", "loc.end", "seg.mean")]
colnames(all_tcga_cnvs) = c("sample", "chromosome", "start", "end", "segVal")
all_tcga_cnvs$chromosome = as.numeric(all_tcga_cnvs$chromosome)
all_tcga_cnvs = all_tcga_cnvs[which(all_tcga_cnvs$chromosome %in% seq(1:22)),]
all_tcga_cnvs$chromosome = as.character(all_tcga_cnvs$chromosome)


all_tcga_cnvs_amp = all_tcga_cnvs
all_tcga_cnvs_amp$segVal = ifelse(all_tcga_cnvs_amp$segVal < 0, 0, all_tcga_cnvs_amp$segVal)
all_tcga_cnvs_amp$segVal = ifelse(all_tcga_cnvs_amp$segVal > 0, 1, all_tcga_cnvs_amp$segVal)
all_tcga_cnvs_del = all_tcga_cnvs
all_tcga_cnvs_del$segVal = ifelse(all_tcga_cnvs_del$segVal > 0, 0, all_tcga_cnvs_del$segVal)
all_tcga_cnvs_del$segVal = ifelse(all_tcga_cnvs_del$segVal < 0, 1, all_tcga_cnvs_del$segVal)

all_cnvs_amp =  all_cnvs
all_cnvs_amp$segVal = ifelse(all_cnvs_amp$segVal < 0, 0, all_cnvs_amp$segVal)
all_cnvs_amp$segVal = ifelse(all_cnvs_amp$segVal > 0, 1, all_cnvs_amp$segVal)
all_cnvs_del = all_cnvs
all_cnvs_del$segVal = ifelse(all_cnvs_del$segVal > 0, 0, all_cnvs_del$segVal)
all_cnvs_del$segVal = ifelse(all_cnvs_del$segVal < 0, 1, all_cnvs_del$segVal)

#get copy-number data per bin
# cuimc_cn <- getCNbins2(posBins=posBins, data=all_cnvs, samples=unique(all_cnvs$sample))
# cuimc_cn = cuimc_cn[, colnames(cuimc_cn)[grep("random", colnames(cuimc_cn))]]
# tcga_cn <- getCNbins2(posBins=posBins, data=all_tcga_cnvs, samples=unique(all_tcga_cnvs$sample))

# write.csv(cuimc_cn, "~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/cuimc_cn.txt")
# write.csv(tcga_cn, "~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/tcga_cn.txt")

cuimc_cn = read.csv("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/cuimc_cn.txt", 
                    header  = T, row.names = "X")
tcga_cn = read.csv("~/Partners HealthCare Dropbox/Carino Gurjao/Izarlab/Projects/CRC_AA_HA/tcga_cn.txt",
                   header  = T, row.names = "X")


# cuimc_cn_del <- getCNbins2(posBins=posBins, data=all_cnvs_del, samples=unique(all_cnvs_del$sample))
# tcga_cn_del <- getCNbins2(posBins=posBins, data=all_tcga_cnvs_del, samples=unique(all_tcga_cnvs_del$sample))
# cuimc_cn_amp <- getCNbins2(posBins=posBins, data=all_cnvs_amp, samples=unique(all_cnvs_amp$sample))
# tcga_cn_amp <- getCNbins2(posBins=posBins, data=all_tcga_cnvs_amp, samples=unique(all_tcga_cnvs_amp$sample))


par(mfrow = c(2,1))
par(mar=c(2,2,1,1))
tcga_cn2_pos = tcga_cn
tcga_cn2_neg = tcga_cn

tcga_cn2_pos[tcga_cn2_pos<0] <- 0
bp_ = barplot((rowSums(tcga_cn2_pos, na.rm = T)/length(colnames(tcga_cn2_pos))),
        names.arg = gsub( "\\..*", "", rownames(tcga_cn2_pos)),
        ylim = c(-1, 1),
        border = NA,
        col=ifelse(as.numeric(rowSums(tcga_cn2_pos, na.rm = T)) > 0, "blue", "red"))

tcga_cn2_neg[tcga_cn2_neg>0] <- 0
barplot((rowSums(tcga_cn2_neg, na.rm = T)/length(colnames(tcga_cn2_neg))),
        names.arg = gsub( "\\..*", "", rownames(tcga_cn2_neg)),
        ylim = c(-1, 1),
        border = NA,
        col=ifelse(as.numeric(rowSums(tcga_cn2_neg, na.rm = T)) > 0, "blue", "red"), add = T)

abline(h = c(-1,-0.75,-0.5, -0.25, 0, 0.25,  0.5, 0.75, 1), col = "grey")
abline(v=c(which(!duplicated(gsub( "\\:.*", "", rownames(tcga_cn))))*max(bp_)/length(rownames(tcga_cn)))-min(bp_))


cuimc_cn2_pos = cuimc_cn
cuimc_cn2_neg = cuimc_cn
cuimc_cn2_pos[cuimc_cn2_pos<0] <- 0
bp_ = barplot((rowSums(cuimc_cn2_pos, na.rm = T)/length(colnames(cuimc_cn2_pos))),
              names.arg = gsub( "\\..*", "", rownames(cuimc_cn2_pos)),
              ylim = c(-1, 1),
              border = NA,
              col=ifelse(as.numeric(rowSums(cuimc_cn2_pos, na.rm = T)) > 0, "blue", "red"))
cuimc_cn2_neg[cuimc_cn2_neg>0] <- 0
bp_ = barplot((rowSums(cuimc_cn2_neg, na.rm = T)/length(colnames(cuimc_cn2_neg))),
              names.arg = gsub( "\\..*", "", rownames(cuimc_cn2_neg)),
              ylim = c(-1, 1),
              border = NA,
              col=ifelse(as.numeric(rowSums(cuimc_cn2_neg, na.rm = T)) > 0, "blue", "red"), add = T)
abline(h = c(-1,-0.75,-0.5, -0.25, 0, 0.25,  0.5, 0.75, 1), col = "grey")
abline(v=c(which(!duplicated(gsub( "\\:.*", "", rownames(cuimc_cn2_neg))))*max(bp_)/length(rownames(cuimc_cn2_neg)))-min(bp_))

ps_ = c()
to_plot2 = c()
tcga_cn <- na.omit(tcga_cn)
cuimc_cn <- na.omit(cuimc_cn)

tcga_cn = tcga_cn[intersect(rownames(tcga_cn), rownames(cuimc_cn)),]
cuimc_cn = cuimc_cn[intersect(rownames(tcga_cn), rownames(cuimc_cn)),]

for (i in 1:dim(cuimc_cn)[1])
{
    ps_ = rbind(ps_, 
      c(
      rownames(tcga_cn)[i],
      wilcox.test(as.numeric(tcga_cn[i,]), as.numeric(cuimc_cn[i,]/ mean(as.numeric(cuimc_cn[i,]))/ mean(as.numeric(tcga_cn[i,]))))$p.value*dim(cuimc_cn)[1],
      wilcoxonR(x = c(as.numeric(tcga_cn[i,]), as.numeric(cuimc_cn[i,])), 
              g = c(rep(1,length(tcga_cn[i,])), rep(2, length(cuimc_cn[i,]))))["r"]))
    to_plot2 = rbind(to_plot2,
                     c(rownames(tcga_cn)[i], sum(tcga_cn[i,])/length(tcga_cn[i,]), sum(cuimc_cn[i,])/length(tcga_cn[i,])))
}

to_plot3 = to_plot2
to_plot2 = data.frame(to_plot3)
to_plot2$X2 = as.numeric(to_plot2$X2)
to_plot2$X3 = as.numeric(to_plot2$X3)
to_plot2$X2 = to_plot2$X2/(mean(to_plot2$X2)/mean(to_plot2$X3))

library(ggrepel)
ggplot(to_plot2, aes(X2, X3, label = X1), add) +
  # geom_text_repel(max.overlaps = 100) +
  geom_point(color = 'purple') + #xlim(-0.1, 0.1) + ylim(-0.1, 0.1) +
  theme_classic(base_size = 16) +                                     
  stat_smooth(method = "lm",
              formula = y ~ x, 
              show.legend = T,
              geom = "smooth") 

ps_ = data.frame(ps_)
ps_$V2 = as.numeric(ps_$V2)
ps_$r = as.numeric(ps_$r)
ps_$V2 = ifelse(as.numeric(ps_$V2) < 0.01, ps_$V2, "")

top_genes = ps_$V1[which(ps_$V2 != "")]
top_genes = data.frame(stringr::str_split_fixed(top_genes, "\\:|-", n = 3))
top_genes$X1 = as.numeric(top_genes$X1)
top_genes$X2 = as.numeric(top_genes$X2)
top_genes$X3 = as.numeric(top_genes$X3)



# ggscatter(
#   to_plot2,
#   # label = "location_2",
#   x = "X2",
#   y = "X3", 
#   color = "black", shape = 21, size = 3, # Points color, shape and size
#   add = "loess",  # Add regressin line
#   add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
#   conf.int = TRUE, # Add confidence interval
#   cor.coef = TRUE, # Add correlation coefficient. see ?stat_cor
#   cor.coeff.args = list(method = "pearson", label.x = 0.1, label.sep = "\n")
# ) +   geom_abline()


all_genes = c()
top_genes__sum = 0
for (i in 1:length(top_genes$X1))
{
  mycoords.gr <- GRanges(
    seqnames = paste0("chr", top_genes$X1[i]),
    ranges = IRanges(top_genes$X2[i], end = top_genes$X3[i]))
  gr <- subsetByOverlaps(genes(TxDb.Hsapiens.UCSC.hg19.knownGene), mycoords.gr)
  org.Hs.egSYMBOL = as.data.frame(org.Hs.egSYMBOL)
  rownames(org.Hs.egSYMBOL) = org.Hs.egSYMBOL$gene_id
  top_genes_ = org.Hs.egSYMBOL[gr$gene_id,]
  print(paste(paste0("chr", top_genes$X1[i]),
              top_genes$X2[i],
              top_genes$X3[i]))
  # print(top_genes_$symbol)
  top_genes__sum = length(top_genes_$symbol)+top_genes__sum
  all_genes = c(all_genes, top_genes_$symbol)
}

all_genes
