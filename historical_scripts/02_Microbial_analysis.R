source("/home/ubuntu/tmp_volumn/CRC_reproducible/full_files/CRC_AA/microbial_functions.R")

##########################@@@@
# Preprocessing and basic QC #
##########################@@@@

# Import data
tse_nyc = import_microbiome_NYC("/home/ubuntu/tmp_volumn/CRC_reproducible/full_files/CRC_AA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
tcga_metagenomic = readRDS("/home/ubuntu/tmp_volumn/CRC_reproducible/full_files/CRC_AA/tcga_metagenomic")
sidra_metagenomic = readRDS("/home/ubuntu/tmp_volumn/CRC_reproducible/full_files/CRC_AA/sidra_metagenomic")


# for_eugene = as.data.frame(colData(tse_nyc))[, c('Row.names', 'PatientId', 'Class', 'msin', 'TCRA')]
# colnames(for_eugene) = c('SampleId', 'PatientId', 'T_or_N', 'MSI_status', 'WES_derived_Tcell_infiltration')
# 
# til_coverage <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/til_coverage.csv")
# rownames(til_coverage) = til_coverage$slide_id
# til_coverage$slide_id <- NULL
# metadata = colData(tse_nyc)
# rownames(metadata) = metadata$qryBlock.AliquotId
# pats_ = intersect(rownames(metadata), rownames(til_coverage))
# 
# cor.test(metadata[pats_,]$TCRA, til_coverage[pats_,7])
# 
# boxplot(til_coverage[pats_,7]~metadata[pats_,]$msin, log = '', ylim = c(0,0.1))
# 
# plot(metadata[pats_,]$TCRA, til_coverage[pats_,7], log = '', xlim = c(0.001,1),
#      col = as.factor(metadata[pats_,]$msin))

# tse_tcga = import_microbiome_TCGA()
# tse_246 = import_arcicam()


# View contaminants
get_contaminant(tse_nyc)[[1]]

# Remove low prevalence taxas
tse_nyc = remove_low_prev_taxas(tse_nyc, rank_ = "Species", prevalence_ = 0.03)
get_contaminant(tse_nyc)[[1]]

# tse_246 = remove_low_prev_taxas(tse_246, rank_ = "Species", prevalence_ = 0.03)
# tse_tcga = remove_low_prev_taxas(tse_tcga, rank_ = "Species", prevalence_ = 0.03)
# 
# # Compare all cohorts
# compare_cohorts(list(tse_246, tse_nyc, tse_tcga))

##########################
# Check for contaminants #
##########################

set.seed(1234567)
x = find_DA(tse_nyc, group_ = "batches_novogene",  
            rank_ = "Species")

# View potential contaminant
get_contaminant(tse_nyc)[[1]]

# Differental T and N
get_differential_microbes(tse_nyc,top_ = 10)
# get_differential_microbes(tse_246,top_ = 10)
# get_differential_microbes(tse_tcga,top_ = 10)

x = sparcc_analysis(tse_nyc)



plotAbundanceDensity(tse_nyc, layout = "jitter", assay.type = "relabundance", colour_by="Class",
                     n = 40, point_size=1, point_shape=19, point_alpha=0.4) + 
  scale_x_log10(label=scales::percent)


###################
# Compare_cohorts #
###################

# Differential abundance analysis
tse_nyc_TN_ratios = estinate_TN_ratios(tse_nyc, rank_ = "Species")

# tse_tcga_TN_ratios = estinate_TN_ratios(tse_tcga, rank_ = "Genus")
# tse_246_TN_ratios = estinate_TN_ratios(tse_246, rank_ = "Species")

fisher_tse_nyc = pa_fisher_analysis(tse_nyc, rank_ = "Species")
# fisher_tse_246 = pa_fisher_analysis(tse_246, rank_ = "Genus")
# fisher_tse_tcga = pa_fisher_analysis(tse_tcga, rank_ = "Genus")
# fisher_tse_tcga$or[which(is.infinite(fisher_tse_tcga$or))] = 5

library(ggrepel)
fisher_tse_nyc$minuslogpval = -log(fisher_tse_nyc$p_val)
fisher_tse_nyc$names = rownames(fisher_tse_nyc)
fisher_tse_nyc$or[which(is.infinite(fisher_tse_nyc$or))] = 8
fisher_tse_nyc$logor = log(fisher_tse_nyc$or)

ggplot(fisher_tse_nyc, aes(x = logor, y = minuslogpval)) +
  geom_point(
    aes(color = fisher_tse_nyc$logor < 0),
    size = 1.5, 
    alpha = 0.8 # It's nice to add some transparency because there may be overlap.
  ) +
  # Use custom colors
  scale_color_manual(
    values = c("#386cb0", "#fdb462", "#7fc97f")
  ) + 
  geom_text_repel(
    aes(label = names),
    family = "Poppins",
    size = 3,
    min.segment.length = 0, 
    seed = 42, 
    box.padding = 0.5,
    # max.overlaps = Inf,
    # arrow = arrow(length = unit(0.010, "npc")),
    nudge_x = .15,
    nudge_y = .5,
    color = "grey50"
  )+ theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
           panel.background = element_blank(), axis.line = element_line(colour = "black"))



# plot(tse_nyc_TN_ratios[rownames(fisher_tse_nyc),], -log(fisher_tse_nyc$p_val))
# text(tse_nyc_TN_ratios[rownames(fisher_tse_nyc),], -log(fisher_tse_nyc$p_val), rownames(fisher_tse_nyc))
# 
# 
# plot(tse_246_TN_ratios[rownames(fisher_tse_246),], -log(fisher_tse_246$p_val))
# text(tse_246_TN_ratios[rownames(fisher_tse_246),], -log(fisher_tse_246$p_val), rownames(fisher_tse_246))
# plot(tse_tcga_TN_ratios[rownames(fisher_tse_tcga),], -log(fisher_tse_tcga$p_val))
# text(tse_tcga_TN_ratios[rownames(fisher_tse_tcga),], -log(fisher_tse_tcga$p_val), rownames(fisher_tse_tcga))

# 
# par(mfrow = c(1,3))
# bacts_ = intersect(rownames(fisher_tse_nyc), rownames(fisher_tse_246))
# plot(fisher_tse_nyc[bacts_,]$or, fisher_tse_246[bacts_,]$or, xlim = c(0,15), ylim = c(0,15))
# text(fisher_tse_nyc[bacts_,]$or, fisher_tse_246[bacts_,]$or-0.05, bacts_)
# cor.test(fisher_tse_nyc[bacts_,]$or, fisher_tse_246[bacts_,]$or)
# abline(coef = c(0,1))
# 
# bacts_ = intersect(rownames(fisher_tse_tcga), rownames(fisher_tse_246))
# plot(fisher_tse_tcga[bacts_,]$or, fisher_tse_246[bacts_,]$or, xlim = c(0,15), ylim = c(0,15))
# text(fisher_tse_tcga[bacts_,]$or, fisher_tse_246[bacts_,]$or-0.05, bacts_)
# cor.test(fisher_tse_tcga[bacts_,]$or, fisher_tse_246[bacts_,]$or)
# abline(coef = c(0,1))
# 
# bacts_ = intersect(rownames(fisher_tse_nyc), rownames(fisher_tse_tcga))
# plot(fisher_tse_nyc[bacts_,]$or, fisher_tse_tcga[bacts_,]$or, xlim = c(0,15), ylim = c(0,15))
# text(fisher_tse_nyc[bacts_,]$or, fisher_tse_tcga[bacts_,]$or-0.05, bacts_)
# cor.test(fisher_tse_nyc[bacts_,]$or, fisher_tse_tcga[bacts_,]$or)
# abline(coef = c(0,1))


#####################
# Coabundance group #
#####################

x = sparcc_analysis(tse_nyc)
x[[5]]
gridExtra::grid.arrange(x[[3]], x[[4]])
gridExtra::grid.arrange(x[[1]], x[[2]])
x2 = sparcc_analysis(tse_nyc)
gridExtra::grid.arrange(x2[[3]], x2[[4]])

# Do location
View(estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "t.t.Hom_percent.."))

fisher_tse_nyc = fisher_analysis(tse_nyc, rank_ = "Species", meta_ = "tumor_location")


estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "TCRA")


# tse_nyc

library(ggrepel)

colData(tse_nyc)$smoking[which(colData(tse_nyc)$smoking == "Never smoker")] = "Current non-smoker"

x = estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "Class", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p9 =plot_bact_assoc(x)
# to remove
colData(tse_nyc)$tumor_location4[which(is.na(colData(tse_nyc)$tumor_location4))] = 'right'
x = estimate_bact_assoc(tse_nyc, 
                        rank_ = "Species", meta_ = "tumor_location4", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p10 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc,
                         rank_ = "Species", meta_ = "TCRA", analysis_type = "corr"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p11 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc, 
                         rank_ = "Species", meta_ = "type_pats", analysis_type = "fisher"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p12 = plot_bact_assoc(x)


x = estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "Class", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p1 =plot_bact_assoc(x)
# to remove
colData(tse_nyc)$tumor_location4[which(is.na(colData(tse_nyc)$tumor_location4))] = 'right'
x = estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "N")]], 
                        rank_ = "Species", meta_ = "tumor_location4", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p2 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "N")]], 
                         rank_ = "Species", meta_ = "TCRA", analysis_type = "corr"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p3 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "N")]], 
                         rank_ = "Species", meta_ = "type_pats", analysis_type = "fisher"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p4 = plot_bact_assoc(x)

x = estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "Class", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p5 =plot_bact_assoc(x)
# to remove
colData(tse_nyc)$tumor_location4[which(is.na(colData(tse_nyc)$tumor_location4))] = 'right'
x = estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "T")]], 
                        rank_ = "Species", meta_ = "tumor_location4", analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p6 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "T")]], 
                         rank_ = "Species", meta_ = "TCRA", analysis_type = "corr"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p7 = plot_bact_assoc(x)
x = (estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "T")]], 
                         rank_ = "Species", meta_ = "type_pats", analysis_type = "fisher"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
p8 = plot_bact_assoc(x)
# p5 = (estimate_bact_assoc(tse_nyc, rank_ = "Species", meta_ = "Age", analysis_type = "wilcox"))
# plot_bact_assoc(x)
# x = (estimate_bact_assoc(tse_nyc, rank_ = "Species", 
#                          meta_ = "smoking", 
#                          analysis_type = "fisher"))
# plot_bact_assoc(x)
# x = (estimate_bact_assoc(tse = tse_nyc, rank_ = "Species", 
#                          meta_ = "Smoking", 
#                          analysis_type = "wilcox"))
# plot_bact_assoc(x)

grid.arrange(p1, p2, p3, p4,
             p5, p6, p7, p8,
             p9, p10, p11, p12, nrow = 3)


######################
# Including metadata #
######################


# Compare to human gut project
gut_microbes = read.delim("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/species_associated_with_D015179.tsv", row.names=NULL, comment.char="#")
rownames(assay(tse_nyc)) %in% gut_microbes$NCBI.taxon.id
diff_ = setdiff(rownames(assay(tse_nyc)), gut_microbes$NCBI.taxon.id)

correct_words <- gut_microbes$NCBI.taxon.id[stringdist::amatch( diff_, gut_microbes$NCBI.taxon.id, maxDist = Inf)]
data.frame(diff_, correct_words)


# Plot most abundant
tse_tmp <- agglomerateByRank(tse_nyc, rank ="Genus", onRankOnly=TRUE)
top_taxa <- getTopTaxa(tse_tmp,top = 5, assay.type = "relabundance")
phylum_renamed <- lapply(rowData(tse_tmp)$Genus,
                         function(x){if (x %in% top_taxa) {x} else {"Other"}})
rowData(tse_tmp)$Genus <- as.character(phylum_renamed)
plotAbundance(tse_tmp, assay.type="relabundance", rank = "Genus",
              order_rank_by="abund", order_sample_by = setdiff(top_taxa, "Other")[1])


# Heat trees
create_heat_tree(tse_nyc, "TCRA.y")

plot_paired(tse = tse_nyc, group_x = "Class")
# Paired analysis
plot_paired <- function(tse = tse_nyc, group_x = "Class", group_y = "Fusobacterium nucleatum")
{
  tse_tmp <- agglomerateByRank(tse_nyc, rank ="Species", onRankOnly=TRUE)
  sorted_ids = data.frame(colData(tse_tmp))
  sorted_ids = sorted_ids[which(sorted_ids$paired == 1), ]
  sorted_ids = sorted_ids[sorted_ids$PatientId %in% sorted_ids$PatientId[duplicated(sorted_ids$PatientId)],]
  sorted_ids = sorted_ids[with(sorted_ids, order(PatientId, Class)), ]
  mat_presence = (assay(tse_tmp,"relabundance")) + 0.0001
  sort(rownames(mat_presence))
  in_N = mat_presence[group_y, sorted_ids$Tumor_Sample_Barcode[which(sorted_ids[group_x] == "N")]]
  in_T = mat_presence[group_y, sorted_ids$Tumor_Sample_Barcode[which(sorted_ids[group_x] == "T")]]
  
  to_plot_paired = data.frame(relabundance = c(in_N,
                                               in_T),
                              T_or_N = c(rep("N", sum(sorted_ids[group_x] == "N")),
                                         rep("T", sum(sorted_ids[group_x] == "T"))),
                              PatientId = c(sorted_ids$PatientId[which(sorted_ids[group_x] == "N")],
                                            sorted_ids$PatientId[which(sorted_ids[group_x] == "T")]))
  
  ggpaired(to_plot_paired, x = "T_or_N", y = "relabundance", id = "PatientId", 
           color = "T_or_N", line.color = "gray", line.size = 0.4,
           palette = "jco")+   scale_y_continuous(trans='log10') + 
    stat_compare_means(paired = TRUE, method = "wilcox.test")
}


# Paired analysis
tse_tmp <- agglomerateByRank(tse_nyc, rank ="Species", onRankOnly=TRUE)
sorted_ids = data.frame(colData(tse_tmp))
sorted_ids = sorted_ids[which(sorted_ids$paired == 1), ]
sorted_ids = sorted_ids[sorted_ids$PatientId %in% sorted_ids$PatientId[duplicated(sorted_ids$PatientId)],]
sorted_ids = sorted_ids[with(sorted_ids, order(PatientId, Class)), ]
sorted_ids$pks_reads = as.numeric(sorted_ids$pks_reads)

ggpaired(sorted_ids, x = "msin", y = "t.t.Hom_percent..", id = "PatientId", 
         color = "msin", line.color = "gray", line.size = 0.4,
         palette = "jco") +   
  stat_compare_means(#comparisons = list(c("0", "1")),
                     paired = TRUE,  method = "wilcox.test")


library(hablar)

library(dplyr)

data_for_lm = rbind( t(data.frame(colData(tse_nyc)[colnames(assay(tse_nyc)), c('Class', 'TCRA', 'Age',  'pks_reads_presence', 'msin')])), 
                     data.frame(assay(tse_nyc, "relabundance")))
data_for_lm = data.frame(t(data_for_lm))
data_for_lm = data_for_lm %>%
  mutate(across(-c('Class',  'msin', 'pks_reads_presence'), as.numeric))

model_all = c()
for (i in colnames(data_for_lm)[-c(1:5)])
{
  x = lm(TCRA  ~ data_for_lm[,i]*Class*msin, data = data_for_lm)
  model_df <- data.table::data.table(coef(summary(x)), keep.rownames = 'term')
  model_df = cbind(model_df, i)
  model_all = rbind(model_all, model_df)
}
model_all = data.frame(model_all)
model_all = model_all[which(model_all$term != "(Intercept)"),]

x = lm(TCRA ~ .*Class, data = data_for_lm)
model_df <- data.table::data.table(coef(summary(x)), keep.rownames = 'term')
View(model_df)

# Diversity
# tse_tmp <- tse_nyc[ , colSums(assay(tse_nyc, "counts")) > 100]
get_diversity(tse_nyc, group_ = "t.t.Hom_percent..")

#######################
# METASTASIS ANALYSIS #
#######################

subset_df = colData(tse_nyc)
subset_df = data.frame(subset_df[which(subset_df$METASTATIC.RECURRENCE %in% c("Yes", "No")),])

wilcox.test(subset_df$TCRA ~ subset_df$METASTATIC.RECURRENCE)


colData(tse_nyc)[which(colData(tse_nyc)$METASTATIC.RECURRENCE == "Metastatic at resection"), 'METASTATIC.RECURRENCE'] = "Yes"


x = (estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which(colData(tse_nyc)$Class == "T")]], 
                         rank_ = "Species", 
                         meta_ = "METASTATIC.RECURRENCE", 
                         analysis_type = "fisher"))
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
plot_bact_assoc(x)


x = estimate_bact_assoc(tse_nyc[, rownames(colData(tse_nyc))[which((colData(tse_nyc)$Class == "T") & (colData(tse_nyc)$METASTATIC.RECURRENCE %in% c("Yes", "No")))]],
                        rank_ = "Species", 
                        meta_ = "METASTATIC.RECURRENCE", 
                        analysis_type = "fisher")
x[which(is.infinite(x$assoc_strength)),'assoc_strength'] = 3
plot_bact_assoc(x)
