library(HRDCNA)
library(CNpare)
library(dplyr)
library(ggpubr)
library(ggrepel)
library(ggExtra)


all_cnvs <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CNV_analysis/all_cnvs.txt", quote="\"", comment.char="")
colnames(all_cnvs) = c("sample", "chromosome", "start", "end", "CNV_type", "segVal")
all_cnvs = all_cnvs[,c("sample", "chromosome", "start", "end", "segVal")]

purities_ploidies <- read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CNV_analysis/Purity_ploidies.txt")

purities_ploidies = as.data.frame(t(purities_ploidies)[-1,])
colnames(purities_ploidies) = c("purity", "ploidy", "em_flag")
purities_ploidies$purity = as.numeric(purities_ploidies$purity)
purities_ploidies$ploidy = as.numeric(purities_ploidies$ploidy)

random_purities_ploidies= purities_ploidies[grepl("*.random.match", rownames(purities_ploidies)), ]
rownames(random_purities_ploidies) = gsub("\\.random.match", "", rownames(random_purities_ploidies))
curated_purities_ploidies = purities_ploidies[!grepl("*.random.match", rownames(purities_ploidies)), ]
curated_purities_ploidies = rbind(curated_purities_ploidies,
                                  random_purities_ploidies[setdiff(rownames(random_purities_ploidies), rownames(curated_purities_ploidies)),])
curated_purities_ploidies[which(is.na(curated_purities_ploidies$purity)),]$purity = 1

all_TCRA_cnvs <- read.table("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/all_TCRA_cnvs.txt", quote="\"", comment.char="")
all_TCRA_cnvs_curated = all_TCRA_cnvs[!grepl("*.random.match", all_TCRA_cnvs$V1), ]
all_TCRA_cnvs_random = all_TCRA_cnvs[grepl("*.random.match", all_TCRA_cnvs$V1), ]
all_TCRA_cnvs_random$V1 = gsub(".random.match", "", all_TCRA_cnvs_random$V1)

all_TCRA_cnvs_curated = aggregate(V6 ~ V1, data = all_TCRA_cnvs_curated, max)
all_TCRA_cnvs_random = aggregate(V6 ~ V1, data = all_TCRA_cnvs_random, max)
all_TCRA_cnvs_curated = rbind(all_TCRA_cnvs_curated, 
      all_TCRA_cnvs_random[which(!(all_TCRA_cnvs_random$V1 %in% all_TCRA_cnvs_curated$V1)),])
rownames(all_TCRA_cnvs_curated) = all_TCRA_cnvs_curated$V1
curated_purities_ploidies_cnvs = data.frame(curated_purities_ploidies,
                                       cnv = all_TCRA_cnvs_curated[rownames(curated_purities_ploidies),]$V6)


write.csv(curated_purities_ploidies_cnvs, "~/Dropbox (Partners HealthCare)/curated_purities_ploidies_cnvs")
curated_purities_ploidies_cnvs2 = read.csv("~/Dropbox (Partners HealthCare)/curated_purities_ploidies_cnvs", row.names = 1)



pp_rand = purities_ploidies[grep(".random.match", rownames(purities_ploidies)), ]
rownames(pp_rand) = gsub(".random.match", "", rownames(pp_rand))
pp_real = purities_ploidies[rownames(pp_rand),]

purities_pairs = data.frame(matched = pp_real$purity, unmatched = pp_rand$purity)
sp1 <- ggscatter(purities_pairs, x = "matched", y = "unmatched",
                 add = "reg.line",  # Add regressin line
                 add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
                 conf.int = TRUE # Add confidence interval
) + stat_cor(method = "pearson", label.x = 0, label.y = 0.70)

ploidies_pairs = data.frame(matched = pp_real$ploidy, unmatched = pp_rand$ploidy)
sp2 <- ggscatter(ploidies_pairs, x = "matched", y = "unmatched",
                 add = "reg.line",  # Add regressin line
                 add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
                 conf.int = TRUE # Add confidence interval
) + stat_cor(method = "pearson", label.x = 0, label.y = 4)

## ----pos_bins-----------------------------------------------------------------
allchr=c(1:22) #Add 23 if want to include chrX
lengthChr<-lengthChr
posBins <- lapply(allchr,function(chr) 
  getBinsStartsEnds(window=1e7, chr, lengthChr[chr]))

#get copy-number data per bin
cuimc_cn <- getCNbins(posBins=posBins, data=all_cnvs, samples=unique(all_cnvs$sample))
plot(colSums(cuimc_cn, na.rm = T))

## ----comparisons, warning=FALSE-----------------------------------------------
exp_cell=as.matrix(cuimc_cn)
colnames(exp_cell)<-colnames(cuimc_cn)
measures<-getSimilarities(dat1=exp_cell,dat2=cuimc_cn,method="all", pvalue = F)

library("reshape2")
x = dcast(measures, fileid  ~ id,
          value.var=c("r"))
rownames(x) = x$fileid
x$fileid = NULL

all_pairs = c()
all_nonpairs = c()
for (i in colnames(x))
{
  for (j in rownames(x))
  {
    if (grepl("random.match",i, fixed = TRUE))
    {
      if (gsub(".random.match", "", i) == j)
      {
        all_pairs = c(all_pairs, x[i, j])
        print(paste(i, j))
        print(x[i, j])
      } else {
        all_nonpairs = c(all_nonpairs, x[i, j])
      }
    }
  }
}

wdata = data.frame(correlation = c(all_nonpairs, all_pairs),
                   groups_ = c(rep("all_nonpairs", length(all_nonpairs)),
                               rep("all_pairs", length(all_pairs))))
wdata$correlation = wdata$correlation + rnorm(70638, 0, 0.1)

gghistogram(wdata, x = "correlation",
            add = "mean", rug = TRUE,
            color = "groups_", fill = "groups_",
            palette = c("#00AFBB", "#E7B800"), add_density = TRUE)

sp3 = ggplot(wdata, aes(correlation, fill=groups_, colour=groups_)) +
  geom_histogram(aes(y=..density..), alpha=0.6, breaks=seq(-1,1,0.05), 
                 position="identity", lwd=0.2)  + 
  theme_bw() + theme(legend.position = 'none')
sp3
wilcox.test(all_nonpairs, all_pairs)

gridExtra::grid.arrange(sp1, sp2,sp3, 
                        layout_matrix=rbind(c(1,2),c(3,3)))


