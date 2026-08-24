set.seed(1234567)
library("maftools")
library("MutationalPatterns")
library('BSgenome')
library('BSgenome.Hsapiens.UCSC.hg19', character.only = TRUE)
library('dplyr')
library('tidyr')
library("sigminer")
library("EnvStats")
library("pheatmap")
library('gridExtra')

# get signatures
signatures_SBS = get_known_signatures(muttype = "snv", source = "COSMIC_v3.2", incl_poss_artifacts = TRUE)
signatures_ID = get_known_signatures(muttype = "indel", source = "COSMIC_v3.2", incl_poss_artifacts = TRUE)
signaturesCRC = get_known_signatures(source = "SIGNAL",
                                     sig_type = "tissue", 
                                     tissue_type = "Colorectal", incl_poss_artifacts = T)

# import all mutations
NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wCNV.maf")
NYC_all = subsetMaf(NYC_all, clinQuery = "PrimarySite == 'colon'", mafObj = T)
NYC_all@clinical.data$Class[which(NYC_all@clinical.data$Class == "@")] = "T"
patients_final = c(NYC_all@clinical.data[which(NYC_all@clinical.data$paired == 1),]$Tumor_Sample_Barcode, 
                   NYC_all@clinical.data$Tumor_Sample_Barcode[which(NYC_all@clinical.data$PatientId %in% names(which(table(NYC_all@clinical.data$PatientId) == 1)))])
NYC_all = subsetMaf(NYC_all, tsb = patients_final)

# subset tumors only
NYC_T = subsetMaf(NYC_all, clinQuery = "Class %in% c('@','T')")
NYC_N = subsetMaf(NYC_all, clinQuery = "Class == 'N'")
NYC_all = NYC_T

meta_ = data.frame(NYC_all@clinical.data)
rownames(meta_) = meta_$Tumor_Sample_Barcode

mt_tally <- sig_tally(
  NYC_all,
  ref_genome = "BSgenome.Hsapiens.UCSC.hg19",
  use_syn = TRUE,
  mode = "ALL",
  add_trans_bias = TRUE
)

write.csv(t(mt_tally$SBS_96), "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/CRC_tnm.maf")

set.seed(1234567)
# mt_est_96 <- sig_estimate(mt_tally$SBS_96,
#                        range = 2:20,
#                        nrun = 20, # increase this value if you wana a more stable estimation
#                        use_random = FALSE, # if TRUE, add results from randomized input
#                        cores = 20,
#                        verbose = TRUE
# )

set.seed(1234567)
# mt_est_83 <- sig_estimate(mt_tally$ID_83,
#                           range = 2:20,
#                           nrun = 20, # increase this value if you wana a more stable estimation
#                           use_random = FALSE, # if TRUE, add results from randomized input
#                           cores = 20,
#                           verbose = TRUE
# )

# show_sig_number_survey2(mt_est_96$survey)
# show_sig_number_survey2(mt_est_83$survey)

mt_sig_SBS <- sig_extract(mt_tally$SBS_96,
                      n_sig = 12,
                      nrun = 20,
                      cores = 24)
sim <- get_sig_similarity(mt_sig_SBS, sig_db = "SBS")
rownames(mt_sig_SBS$Exposure.norm) = make.unique(paste("Sig_",
                                                       gsub( " \\[.*", "", gsub("Best match: ","", sapply(sim$best_match, "[[", 2))),
                                                       sapply(sim$best_match, "[[", 1)))
colnames(mt_sig_SBS$Signature.norm) = make.unique(paste("Sig_",
                                                        gsub( " \\[.*", "", gsub("Best match: ","", sapply(sim$best_match, "[[", 2))),
                                                        sapply(sim$best_match, "[[", 1)))
pheatmap(sim$similarity)

# pheatmap(sim$similarity)

# plot_cosine_heatmap(cos_sim_samples_signatures,
#                     cluster_rows = F, cluster_cols = F)

mt_sig_ID <- sig_extract(mt_tally$ID_83,
                      n_sig = 6,
                      nrun = 20,
                      cores = 24)
sim <- get_sig_similarity(mt_sig_ID, sig_db = "ID")
rownames(mt_sig_ID$Exposure.norm) = make.unique(paste("Sig_",
                                                      gsub( " \\[.*", "", gsub("Best match: ","", sapply(sim$best_match, "[[", 2))),
                                                       sapply(sim$best_match, "[[", 1)))
colnames(mt_sig_ID$Signature.norm) = make.unique(paste("Sig_",
                                                       gsub( " \\[.*", "", gsub("Best match: ","", sapply(sim$best_match, "[[", 2))),
                                                        sapply(sim$best_match, "[[", 1)))
pheatmap(sim$similarity)


meta_ = data.frame(NYC_all@clinical.data)
rownames(meta_) = meta_$Tumor_Sample_Barcode
meta_wSigs <- merge(meta_, t(mt_sig_ID$Exposure.norm),
                       by="row.names", all=TRUE)
rownames(meta_wSigs) = meta_wSigs$Tumor_Sample_Barcode
meta_wSigs <- merge(meta_wSigs, t(mt_sig_SBS$Exposure.norm),
                    by="row.names", all=TRUE)

data_long <- meta_wSigs %>%
  gather(Description, value, starts_with("Sig_"))
data_long$Row.names <- NULL
data_long = data_long[which(!is.na(data_long$value)),]
# data_long$Description = gsub("\\..", "", data_long$Description)

data_long$Age = as.numeric(data_long$Age)
data_long$age = (data_long$Age > median(data_long$Age, na.rm = F))

dmmr_sigs = unique(data_long$Description)[grepl("DNA mismatch repair", unique(data_long$Description))]
dmmr_sigs = c(dmmr_sigs,
              unique(data_long$Description)[grepl("DNA replication of the template DNA strand", unique(data_long$Description))])
pole_sigs_P286R = "Sig_ SBS10a Polymerase epsilon exonuclease domain mutations"
pole_sigs_V411L = "Sig_ SBS10b Polymerase epsilon exonuclease domain mutations"

age_sigs = unique(data_long$Description)[grepl("Spontaneous deamination of 5-methylcytosine", unique(data_long$Description))]
smoking_sigs = unique(data_long$Description)[grepl("Tobacco", unique(data_long$Description))]
pks_sigs = unique(data_long$Description)[grepl("pks", unique(data_long$Description))]

data_long$smoking[which(data_long$smoking == "Current non-smoker")] = "Never smoker"

ggboxplot(subset(data_long, Description %in% smoking_sigs), 
               x = 'smoking', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) + #scale_y_continuous(limits = c(-0.1, 35296.43)) + coord_trans(y = "log1p")+ 
  stat_compare_means(
    comparisons = list(c("Smoker/ Former smoker","Never smoker")),
    method = "wilcox.test", hide.ns = F, vjust = 0, label = "p.format") + 
  #stat_compare_means(aes(label = paste0("p = ", after_stat(p.format)))) +  
  facet_wrap(~Description, ncol = 6)+stat_n_text(y.pos	= -0.1)


p0 = ggboxplot(subset(data_long, Description %in% dmmr_sigs), 
          x = 'msin', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) + scale_y_continuous(limits = c(-0.1, 1)) + #coord_trans(y = "log1p")+ 
  stat_compare_means(#comparisons = c("0","1"),
    method = "wilcox.test", hide.ns = F, vjust = 1.5) + stat_compare_means(aes(label = paste0("p = ", after_stat(p.format)))) +  
  facet_wrap(~Description, ncol = 6)+stat_n_text(y.pos	= -0.1)

p1 = ggboxplot(subset(data_long, Description %in% age_sigs), 
               x = 'age', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) +  scale_y_continuous(limits = c(-0.1, 1)) + #coord_trans(y = "log1p")+ 
  stat_compare_means(method = "wilcox.test", hide.ns = F, vjust = 1.5) + stat_compare_means(aes(label = paste0("p = ", after_stat(p.format)))) +  
  facet_wrap(~Description)+stat_n_text(y.pos	= -0.1)

p2 = ggboxplot(subset(data_long, Description %in% pole_sigs_P286R), 
               x = 'poleP286RL', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) +  scale_y_continuous(limits = c(-0.1, 1)) + #coord_trans(y = "log1p")+ 
  stat_compare_means(method = "wilcox.test", hide.ns = F, vjust = 1.5) + stat_compare_means(aes(label = paste0("p = ", after_stat(p.format)))) +  
  facet_wrap(~Description)+stat_n_text(y.pos	= -0.1)

p3 = ggboxplot(subset(data_long, Description %in% pole_sigs_V411L), 
               x = 'poleV411L', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) + scale_y_continuous(limits = c(-0.1, 1)) + #coord_trans(y = "log1p")+ 
  stat_compare_means(method = "wilcox.test", hide.ns = F, vjust = 1.5) + stat_compare_means(aes(label = paste0("p = ", after_stat(p.format)))) + 
  facet_wrap(~Description)+stat_n_text(y.pos	= -0.1)


p4 = ggboxplot(subset(data_long, Description %in% smoking_sigs), 
               x = 'smoking', y= 'value', fill = 'Description', xlab="") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust =1), 
        strip.background = element_blank(),) + #scale_y_continuous(limits = c(-0.1, 35296.43)) + coord_trans(y = "log1p")+
  stat_compare_means(comparisons = list(c("Smoker/ Former smoker", "Never smoker")), 
                     method = "wilcox.test", hide.ns = F, vjust = 1.5,) + 
  facet_wrap(~Description)+stat_n_text(y.pos	= -0.1)

# gridExtra::grid.arrange(p0, p1, p2, p3,
#                         ncol=4, widths = c(4,1,1,1))


new_meta_ = meta_wSigs
rownames(new_meta_) = new_meta_$Row.names
NYC_all = readRDS( "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wCNV.maf")
old_meta = data.frame(NYC_all@clinical.data)
rownames(old_meta) = old_meta$Row.names
new_meta_ <- merge(old_meta, new_meta_[, grep("Signature_*", names(new_meta_))],
                    by="row.names", all=TRUE)


NYC_all@clinical.data = data.table::setDT(new_meta_)
attributes(NYC_all)$SBS_signatures = data.frame(mt_sig_SBS$Signature.norm)
attributes(NYC_all)$ID_signatures = data.frame(mt_sig_ID$Signature.norm)

saveRDS(NYC_all, "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV.maf")

NYC_all = readRDS("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV.maf")
df_clin = data.frame(NYC_all@clinical.data)
all_sigs = unique(colnames(df_clin))[grepl("Signature", unique(colnames(df_clin)))]

plots = NULL
par(mfrow = c(4,4))
for (sig_ in all_sigs)
{
  print(sig_)
  print(wilcox.test(df_clin[,sig_]~df_clin$tumor_location4)$p.value)
  plots[[sig_]] = ggboxplot(
          df_clin %>% filter(!is.na(tumor_location4)),
          x = 'tumor_location4', y = sig_, title =  gsub("Signature.", "", sig_),
          color = "tumor_location4", palette = c("#00AFBB", "#E7B800")
        ) + stat_compare_means()
}

grid.arrange(plots[[1]],plots[[2]],
             plots[[3]],plots[[4]],
             plots[[5]],plots[[6]],
             plots[[7]],plots[[8]],
             plots[[9]],plots[[10]],
             plots[[11]],plots[[12]],
             plots[[13]],plots[[14]],
             plots[[15]],plots[[16]],
             ncol = 4, nrow = 4)
