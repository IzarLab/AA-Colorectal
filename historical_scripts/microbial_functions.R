# setwd("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/")
# 
# require(XML)
# genome_sizes = list.files("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/genome_sizes", full.names = T,
#                           pattern = "*expected_genome_size*")
# 
# genomes_db = list.files("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/genome_sizes", full.names = T,
#                           pattern = "*expected_genome_size*")
# 
# df_ = data.frame()
# for (i in genome_sizes)
# {
#   df_ = plyr::rbind.fill(df_,
#                          data.frame(t(unlist(xmlToList(xmlParse(i))))))
# }
# 
# rownames(df_) = make.unique(df_$species_taxid)
# rownames(genomes_db) = make.unique(as.character(genomes_db$V5))
# 
# df_ = df_[intersect(genomes_db$V5, df_$species_taxid),]
# genomes_db = genomes_db[intersect(genomes_db$V5, df_$species_taxid),]
# 
# mean(as.numeric(df_$expected_ungapped_length), na.rm = T)



library("taxadb")
library('VennDiagram')
library('igraph')
library('ggplot2')
library('ggpubr')
library('mclust')
library('ape')
library('dplyr')
library('patchwork')
library('metacoder')
library('vegan')  
library('taxizedb')
library('knitr')
library('tidyverse')
library('MicrobiomeStat')
library('GUniFrac')
library('pheatmap')
library('RColorBrewer')
library('viridis')
library('rcompanion')
library('corncob')
library('rlist')
library('gridExtra')

library('devtools')
library('maftools')

library('EnhancedVolcano')
library('mia')
library('miaViz')
library('scater')
# library('ALDEx2')
# library('ANCOMBC')
library('ComplexHeatmap')

library('SpiecEasi')
# library('Maaslin2')

plot_bact_assoc <- function(x)
{
  x$minuslogpval = -log(x$pval)
  x$logor = (x$assoc_strength)
  x$names = rownames(x)
  p = ggplot(x, aes(x = logor, y = minuslogpval)) +
  geom_point(
    aes(color = x$logor < 0),
    size = 1.5, 
    alpha = 0.8 # It's nice to add some transparency because there may be overlap.
  ) + ylim(0,10) + xlim(-4, 4) +
  # Use custom colors
  scale_color_manual(
    values = c("#386cb0", "#fdb462", "#7fc97f")
  ) + 
  geom_text_repel(
    aes(label = names),
    # family = "Poppins",
    size = 3,
    # min.segment.length = 0, 
    seed = 42, 
    box.padding = 0.5,
    max.overlaps = 3,
    # arrow = arrow(length = unit(0.010, "npc")),
    nudge_x = .15,
    nudge_y = .5,
    color = "grey50"
  )+ theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position="none",
           panel.background = element_blank(), axis.line = element_line(colour = "black")) #+ ylim(0, 10)
return(p)
}

# Co-abundance analysis
sparcc_analysis <- function(tse = tse_nyc)
{
  # Add random bacts
  tse_tmp <- agglomerateByRank(tse, rank = "Species")
  tse_tmp <- add_random_bact(tse = tse_tmp, num_rand = dim(assay(tse_tmp))[1])
  sparcc_input = t((assay(tse_tmp,"counts")))
  
  # Run SPARCC
  sparrcc_microbs_ = SpiecEasi::sparcc(sparcc_input, iter = 100)
  colnames(sparrcc_microbs_$Cor) = colnames(t(assay(tse_tmp,"counts")))
  rownames(sparrcc_microbs_$Cor) = colnames(t(assay(tse_tmp,"counts")))
  sparrcc_microbs = data.frame(sparrcc_microbs_$Cor, check.names=FALSE)
  
  # Find best number of clusters 
  d_clust <- Mclust(as.matrix(sparrcc_microbs), G=1:20)
  m.best <- dim(d_clust$z)[2]
  cat("model-based optimal number of clusters:", m.best, "\n")
  
  # library(apcluster)
  # set.seed(1234567)
  # apres <- apcluster(negDistMat(), as.matrix(sparrcc_microbs))
  # pheatmap(apres@sim)
  # apres <- apcluster(as.matrix(sparrcc_microbs), q=0.5)
  # pheatmap(apres@sim)
  # cat("affinity propogation optimal number of clusters:", length(d.apclus2@clusters), "\n")
  # m.best = 27
  
  # Remove species in the random clusters
  cluster_ = data.frame(t(t(d_clust$classification)))
  colnames(cluster_) = "cluster_number"
  random_clusts = random_per_clust(cluster_)
  random_clusts = random_clusts[order(random_clusts$Prop),]
  random_clusts$cluster_number - sort(random_clusts$cluster_number)
  random_clusts= random_clusts$cluster_number[which(random_clusts$Prop > 0.2)]
  all_nonrandombacts = rownames(cluster_)[which(!(cluster_$cluster_number %in% random_clusts))]
  all_nonrandombacts = all_nonrandombacts[-(grep("random*" , all_nonrandombacts))] 
  sparrcc_microbs[sparrcc_microbs==1] = NA
  cluster_$cluster_number = ifelse(rownames(cluster_) %in% all_nonrandombacts,
         cluster_$cluster_number,
         10)
  sparrcc_microbs  = sparrcc_microbs[all_nonrandombacts, all_nonrandombacts]
  sparrcc_microbs = sparrcc_microbs[order(cluster_[all_nonrandombacts, , drop = F]$cluster_number),
                                    order(cluster_[all_nonrandombacts, , drop = F]$cluster_number)]
  plot_rand = T
  if (plot_rand == F)
  {
    sparrcc_microbs = sparrcc_microbs[-(grep("random*" , colnames(sparrcc_microbs))),-(grep("random*" , colnames(sparrcc_microbs)))]
    cluster_tmp = cluster_[-(grep("random*" , rownames(cluster_))), ,drop=FALSE]
    sparrcc_microbs = sparrcc_microbs[order(cluster_tmp$cluster_number),
                            order(cluster_tmp$cluster_number)]
  }
  
  
  # Rename clusters
  for (i in 1:length(unique(cluster_$cluster_number)))
  {
    if (unique(cluster_$cluster_number)[i] != 10)
      {cluster_$cluster_number[which(cluster_$cluster_number == unique(cluster_$cluster_number)[i])] = paste0("Cluster_", i)} else
      {cluster_$cluster_number[which(cluster_$cluster_number == unique(cluster_$cluster_number)[i])] = "Random"}
  }
  
  # Get TN informations
  fisher_tse_nyc = pa_fisher_analysis(tse_tmp, rank_ = "Species")
  fisher_tse_nyc$or[which(is.infinite(fisher_tse_nyc$or))] = max(fisher_tse_nyc$or[which(!(is.infinite(fisher_tse_nyc$or)))])
  TN_ratios = fisher_tse_nyc
  TN_ratios$logor = log(fisher_tse_nyc$or)
  # TN_ratios[which(abs(TN_ratios$logor)<1),]$logor = 0
  TN_ratios = TN_ratios[,"logor", drop=FALSE]
  colnames(TN_ratios) = "TN_ratios"
  
  # Get TCR informations
  TCR_ef = estimate_bact_assoc(tse_tmp, rank_ = "Species", meta_ = "TCRA", analysis_type = "wilcox")
  # TCR_ef[which(abs(TCR_ef$assoc_strength)<0.1),]$assoc_strength = 0
  TCR_ef = TCR_ef[,"assoc_strength", drop=FALSE]
  colnames(TCR_ef) = "TCR_assoc"
  
  # Create annotation columns
  annoCol = Reduce(merge, lapply(list(TN_ratios, TCR_ef, cluster_),
                                 function(x) data.frame(x, rn = row.names(x))))
  colnames(annoCol)[1] = c("Row.names")
  annoCol = transform(annoCol,
                      row.names=Row.names,
                      Row.names=NULL)
  annoCol$cluster_number = factor(annoCol$cluster_number)

  colorBlindBlack8  <- c("#000000", "#E69F00", "#56B4E9", "#009E73", 
                         "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
  my_colour = list(
    cluster_number = c(Cluster_1 = "#000000", 
                       Cluster_2 = "#E69F00", 
                       Cluster_3 = "#56B4E9", 
                       Cluster_4 = "#009E73", 
                       Cluster_5 = "#F0E442", 
                       Cluster_6 = "#0072B2", 
                       Cluster_7 = "#D55E00",
                       Cluster_8 = "#CC79A7", 
                       Cluster_9 = "red", 
                       Cluster_10 = "cyan",
                       Random = "grey",
                       Cluster_5 = "red"), #c(depleted = "#5977ff", enriched = "#f74747", neither = "grey"),
    TCR_assoc =  c("yellow", "blue"), #c(depleted ="#5977ff", enriched = "#f74747", neither = "grey")
    TN_ratios =  c("yellow", "blue") #c(depleted ="#5977ff", enriched = "#f74747", neither = "grey")
  )
  
  # Plot heatmap
  annoCol = annoCol[order(annoCol$cluster_number),]
  pheatmap::pheatmap(sparrcc_microbs, 
                     annotation_row = annoCol[, "cluster_number" , drop = F],
                     annotation_colors = my_colour,
                     cluster_rows = F, cluster_cols = F, clustering_method = "complete",
                     color = inferno(10), 
                     show_rownames = F,
                     show_colnames = T, border_color = NULL,
                     annotation_col = annoCol[, "cluster_number" , drop = F],
                     # cutree_cols = 4, cutree_rows = 4
                     )
               
  
  df_ = annoCol
  df_$cluster_number = as.character(df_$cluster_number)
  df_[grep("random", rownames(df_)),]$cluster_number = "Real_Random"
  df_ = df_[-grep("random", rownames(df_)),]
  df_$random = ifelse(df_$cluster_number == "Random", "Random", "Nonrandom")
  for (i in as.character(unique(df_$cluster_number))[-length(as.character(unique(df_$cluster_number)))])
  {
    df_tmp = df_[which(df_$cluster_number == "Random"),]
    df_tmp$cluster_number = i
    df_ = rbind(df_,
                df_tmp)
  }
  df_ = df_[which(df_$cluster_number != "Random"),]
  
  p1 = ggplot(df_, aes(cluster_number, TN_ratios, fill = random)) #+ geom_split_violin()
  p2 = ggplot(df_, aes(cluster_number, TCR_assoc, fill = random)) #+ geom_split_violin()

  
  df_ = annoCol
  df_$cluster_number = as.character(df_$cluster_number)
  df_[grep("random", rownames(df_)),]$cluster_number = "Real_Random"
  df_$cluster_number= factor(df_$cluster_number , levels=sort(unique(df_$cluster_number)))
  df_$random = ifelse(df_$cluster_number == "Random", "Random", "Nonrandom")
  
  # Boxplot per cluster across T/N and TCR
  p3 = ggboxplot(
    df_, x = "cluster_number", y = "TN_ratios", width = 0.5, order = sort(unique(df_$cluster_number)),
     fill = "cluster_number", palette =  my_colour$cluster_number,
  ) + geom_pwc(
               # p.adjust.method = "bonferroni", 
               # p.adjust.by = "none",
               ref.group = "Random",
               hide.ns = F)+ theme(legend.position = "none")
  p4 = ggboxplot(
    df_, x = "cluster_number", y = "TCR_assoc", width = 0.5, order = sort(unique(df_$cluster_number)),
     fill = "cluster_number", palette =  my_colour$cluster_number,
  ) + geom_pwc(
               # p.adjust.method = "bonferroni", 
               # p.adjust.by = "none",
               ref.group = "Random",
               hide.ns = F)+ theme(legend.position = "none")

  #####
  par(mfrow=c(1,4))
  for (clust_ in as.character(unique(annoCol$cluster_number))[-1])
      {
      names_Bact_in_cluster = rownames(annoCol[which(annoCol$cluster_number == clust_), ])
      sparcc.graph <- abs(sparrcc_microbs_$Cor[names_Bact_in_cluster, names_Bact_in_cluster]) >= 0.2
      diag(sparcc.graph) <- 0
      library(Matrix)
      sparcc.graph <- Matrix(sparcc.graph, sparse=TRUE)
      ## Create igraph objects
      elist.sparcc <- summary(sparcc.graph*sparrcc_microbs_$Cor[names_Bact_in_cluster, names_Bact_in_cluster])
      ig.sparcc <- SpiecEasi::adj2igraph(sparcc.graph, rmEmptyNodes = T,
                                         vertex.attr=list(name=(rownames(sparcc.graph))), 
                                         edge.attr = elist.sparcc)
      ## set size of vertex proportional to clr-mean
      vsize    <- rowMeans(SpiecEasi::clr(sparrcc_microbs_$Cor, 1))+6
      #am.coord <- layout.fruchterman.reingold(ig.mb)
      
      
      # par(mfrow=c(1,3))
      plot(ig.sparcc, #layout=am.coord,     
           # vertex.size=vsize, 
           label.cex = 10,#edge.width=10*elist.sparcc$x,
           main=clust_)
  }
  return((list(p1, p2, p3, p4)))
  }

GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, 
                           draw_group = function(self, data, ..., draw_quantiles = NULL) {
                             data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
                             grp <- data[1, "group"]
                             newdata <- plyr::arrange(transform(data, x = if (grp %% 2 == 1) xminv else xmaxv), if (grp %% 2 == 1) y else -y)
                             newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
                             newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
                             
                             if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
                               stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <=
                                                                         1))
                               quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
                               aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
                               aesthetics$alpha <- rep(1, nrow(quantiles))
                               both <- cbind(quantiles, aesthetics)
                               quantile_grob <- GeomPath$draw_panel(both, ...)
                               ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
                             }
                             else {
                               ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
                             }
                           })

geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", position = "identity", ..., 
                              draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, 
                              show.legend = NA, inherit.aes = TRUE) {
  layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, 
        position = position, show.legend = show.legend, inherit.aes = inherit.aes, 
        params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}

random_per_clust <- function(cluster_)
{
  cluster_$names = "non_random"
  cluster_[grep("random*" , rownames(cluster_)),]$names = "random"
  
  prop_random = cluster_ %>%
    group_by(cluster_number) %>%
    summarise(Prop = mean(names == 'random'),
              Total_random = sum(names == 'random'),
              Total = sum(names %in% c('non_random', 'random')))
  return(prop_random)
}
  
add_random_bact <- function(tse = tse_nyc, num_rand = 100)
{
  set.seed(1234567)
  # tse = tse_nyc
  rowdata_ = data.frame(rowData(tse))
  coldata_ = data.frame(colData(tse))
  counts = data.frame(assay(tse))
  # num_rand = dim(counts)[1]
  
  for (i in 1:num_rand)
  {
    name_ = paste0("random", i)
    counts = rbind(counts,
                   random = as.character(apply(assay(tse), 2, sample, size = 1)))
    rowdata_ = rbind(rowdata_,
                     random = name_)
  }
  
  tse <- TreeSummarizedExperiment(list(counts = as.matrix(sapply(counts, as.numeric))),
                                      colData = colData(tse),
                                      rowData = rowdata_)
  return(tse)
}

compare_cohorts <- function(list_tse = list(tse_246, tse_nyc, tse_tcga))
{
  list_prevalences = list()
  for (tse in list_tse)
  {
    tse <- agglomerateByRank(tse, rank ="Genus", onRankOnly=TRUE)
    tse <- transformAssay(tse, method = "pa")
    tumors_ = colData(tse)[which(colData(tse)$Class == "T"), "Tumor_Sample_Barcode"]
    normals = colData(tse)[which(colData(tse)$Class == "N"), "Tumor_Sample_Barcode"]
    pa_mat = assay(tse,"pa")#[,tumors_]
    prev_ = (rowSums(pa_mat>0)/length(colnames(pa_mat)))
    list_prevalences[[length(list_prevalences) + 1]] =  ((prev_))
  }
  
  all_genera = unique(unlist(lapply(list_prevalences, names)))
  list_prevalences_expanded = lapply(list_prevalences, function(x) x[all_genera])
  
  df_ = list.cbind(list_prevalences_expanded)
  rownames(df_) = all_genera
  df_=df_[order(df_[,1]),]
  df_ = 1*(df_>0)
  df_ = !is.na(df_)*1
  pheatmap(df_, cluster_rows = F, cluster_cols = F)
  
  list_for_venn = lapply(list_prevalences, names)
  list_for_venn2 = list()
  list_for_venn2$S16 = list_for_venn[[1]]
  list_for_venn2$TCGA_COAD = list_for_venn[[2]]
  list_for_venn2$NYC = list_for_venn[[3]]

  display_venn(list_for_venn2, category.names = c("S16" , "NYC " , "TCGA_COAD"))
}

display_venn <- function(x, ...){
  library(VennDiagram)
  grid.newpage()
  venn_object <- venn.diagram(x, filename = NULL, ...)
  grid.draw(venn_object)
}

remove_low_prev_taxas <- function(tse, rank_ = "Genus", prevalence_ = 0.05)
{
  tse <- agglomerateByRank(tse, rank = rank_) %>%
    transformAssay(assay.type = "counts",
                    method = "pa",
                    MARGIN = "samples") %>%
    subsetByPrevalentTaxa(detection = 0,
                          prevalence = prevalence_,
                          assay.type = "pa")
  tse <- tse[ , colSums(assay(tse, "pa")) > 0]
  
  tse <- transformAssay(tse, method = "relabundance")
  tse <- transformAssay(tse, method = "pa")
  return(tse)
}

clean_all_names_246 <- function(all_genus_)
{
  # taxadb::td_create("ncbi")
  all_genus_ = tax_normal$Genus
  all_genus = na.omit(all_genus_)
  all_genus2 = taxadb::clean_names(all_genus)
  
  ids_raw = data.frame(name2taxid(unique(all_genus),out_type = "summary", db = "ncbi"))
  ids_clean = data.frame(name2taxid((all_genus2),out_type = "summary", db = "ncbi"))
  
  df_ = data.frame(cbind(clean = all_genus2, raw = all_genus))
  df_ = unique(df_)
  
  rownames(ids_clean) = make.unique(ids_clean$name)
  df_$clean_ids = as.numeric(ids_clean[df_[,"clean"],]$id)
  
  rownames(ids_raw) = make.unique(ids_raw$name)
  df_$raw_ids = as.numeric(ids_raw[df_[,"raw"],]$id)
  
  df_ = read.csv("~/Dropbox (Partners HealthCare)/table.csv")
  
  ids_manual = data.frame(name2taxid(unique(df_$manual_ids),out_type = "summary", db = "ncbi"))
  rownames(ids_manual) = make.unique(ids_manual$name)
  df_$manual = as.numeric(ids_manual[df_[,"manual_ids"],]$id)
  
  df_ = df_ %>% 
    mutate(Max = pmax(manual, clean_ids, raw_ids, na.rm = T))

  df_[!is.na(df_$Max), "final_names"] = taxizedb::taxid2name(na.omit(df_$Max), db = "ncbi")
  rownames(df_) = df_$raw
  
  return(df_[all_genus_,"final_names"])
}

import_arcicam <- function()
{
  load("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/16S_AC-ICAM246_Normal_Colon_OTU_table_and_tax_table.Rdata")
  count_normal = OTU_table_dat_246_Normal
  tax_normal = data.frame(tax_table_dat)
  clinical_normal = data.frame(row.names = colnames(count_normal))
  clinical_normal$Class = "N"
  clinical_normal$Tumor_Sample_Barcode = rownames(clinical_normal)

  tax_normal$Genus = gsub("D_5__", "", tax_normal$Genus)
  # tax_normal$Genus = clean_all_names_246(tax_normal$Genus)
  
  tax_normal = tax_normal[which(!is.na(tax_normal$Genus)),]
  count_normal = count_normal[rownames(tax_normal),]
  clinical_normal = clinical_normal[colnames(count_normal),]

  load("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/16S_AC-ICAM246_Tumor_OTU_table_and_tax_table.Rdata")
  count_tumor = OTU_table_dat_246
  tax_tumor = data.frame(tax_table_dat)
  clinical_tumor = data.frame(row.names = colnames(count_tumor))
  clinical_tumor$Class = "T"
  clinical_tumor$Tumor_Sample_Barcode = rownames(clinical_tumor)

  tax_tumor$Genus = gsub("D_5__", "", tax_tumor$Genus)
  # tax_tumor$Genus = clean_all_names_246(tax_tumor$Genus)
  
  tax_tumor = tax_tumor[which(!is.na(tax_tumor$Genus)),]
  count_tumor = count_tumor[rownames(tax_tumor),]
  clinical_tumor = clinical_tumor[colnames(count_tumor),]
  
  tse_normal <- TreeSummarizedExperiment(list(counts = (count_normal)),
                                         rowData = tax_normal,
                                         colData = clinical_normal)
  tse_tumor <- TreeSummarizedExperiment(list(counts = (count_tumor)),
                                        rowData = tax_tumor,
                                        colData = clinical_tumor)
  tse_all = mia::mergeSEs(tse_normal, tse_tumor)
  
  # WGS_microbiome_246 <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/WGS_microbiome_246.csv", 
  #                                header=TRUE, skip = 0)
  # 
  # tax_data = data.frame(row.names = WGS_microbiome_246[,"X"])
  # tax_data$X = WGS_microbiome_246[,"X"]
  # tax_data <- data.frame(do.call('rbind', strsplit(as.character(tax_data$X),'|',fixed=TRUE)))
  # WGS_microbiome_246 = WGS_microbiome_246[which(grepl("s__", tax_data$X7, fixed = TRUE)),]
  # tax_data = tax_data[which(grepl("s__", tax_data$X7, fixed = TRUE)),]
  # colnames(tax_data) = c("kingdom", "Class", "Order", "Family", "Genus", "Species", "Type")
  # WGS_microbiome_246$X <- NULL
  # tse_all <- TreeSummarizedExperiment(list(counts = round(1000*(WGS_microbiome_246))),
  #                                       rowData = tax_data 
  #                                       # colData = clinical_tumor
  #                                       )
  
  tse_all <- transformAssay(tse_all, method = "relabundance")
  tse_all <- transformAssay(tse_all, method = "pa")
  
  return(tse_all)
}

estimate_hla_assoc <- function(tse = tse_nyc, rank_ = "Species", meta_ = "t.t.Hom_percent..")
{
  # T/N ratios
  tse <- agglomerateByRank(tse, rank = rank_, onRankOnly=TRUE)
  tse <- transformAssay(tse, method = "pa")
  
  all_ids = data.frame(colData(tse))
  all_alles_ = sort(table((unlist(str_split(unlist(all_ids[ , grepl( "HLA" , names(all_ids) ) ]), "/")))),
                    decreasing = T)
  
  # all_alles_ = sort(table((unlist(str_split(unlist(all_ids[ , c("HLA.A", "HLA.B", "HLA.C")]), "/")))), 
  #                   decreasing = T)
  mat_presence = as.matrix(assay(tse,"pa"))
  cors_all = c()
  
  all_alles_ = all_alles_[which(names(all_alles_) != "-")]
  all_alles_ = all_alles_[which(names(all_alles_) != "---")]
  all_alles_ = all_alles_[which(all_alles_ > 10)]
  
  for (hla in names(all_alles_)[4:length(names(all_alles_))])
  {
    df_ = c()
    cors_ = c()
    for (bact_ in rownames(mat_presence))
    { 
      tmp_ = apply(all_ids,2,function(x){grepl(gsub( "\\*", "", hla), gsub( "\\*", "", x))})
      all_ids$wHLA = 0
      all_ids[all_ids$Tumor_Sample_Barcode[apply(X = tmp_, 1, any)],]$wHLA = 1
      
      cors_tmp = fisher.test(x = all_ids$wHLA, y = mat_presence[bact_,rownames(all_ids)])$p.value
      cors_tmp2 = fisher.test(x = all_ids$wHLA, y = mat_presence[bact_,rownames(all_ids)])$estimate
      cors_ = rbind(cors_, c(bact = bact_,
                              ef_ = cors_tmp2, 
                             pval = cors_tmp))
    }
    cors_ = data.frame(cors_)
    #cors_[,3] = as.numeric(cors_[,3])
    cors_$hla = hla
    cors_all = rbind(cors_all, cors_)
  }
  
  cors_all = data.frame(cors_all)
  cors_all$ef_.odds.ratio = as.numeric(cors_all$ef_.odds.ratio)
  cors_all$pval = as.numeric(cors_all$pval)
  
  mat_presence = as.matrix(assay(tse,"pa"))
  all_ids = all_ids[which(!(is.na(all_ids$Tumor_Sample_Barcode))),]
  #  analysis 
  cors_ = c()
  for (bact_ in rownames(mat_presence))
  { 
    cors_tmp = c(bact_,
                 wilcoxonR(x = all_ids[, meta_], g = mat_presence[bact_,rownames(all_ids)]))
    boxplot(all_ids[, "hlb27"]~mat_presence["Hungatella hathewayi",rownames(all_ids)])
    cors_tmp2 = wilcox.test(all_ids[, meta_]~mat_presence[bact_,rownames(all_ids)])$p.value
    cors_ = rbind(cors_, c(ef_ = cors_tmp, pval = cors_tmp2))
  }
  
  cors_ = data.frame(cors_)
  colnames(cors_) = c("sampleID", "assoc_strength", "pval")
  rownames(cors_) = cors_$sampleID
  cors_$sampleID <- NULL
  cors_$assoc_strength = as.numeric(cors_$assoc_strength)
  cors_$pval = as.numeric(cors_$pval)
  tax_abundance = cors_
  return(tax_abundance)
}

estimate_bact_assoc <- function(tse = tse_nyc, 
                                rank_ = "Species",
                                meta_ = "Class",
                                analysis_type = "wilcox")
{

  tse <- agglomerateByRank(tse, rank = rank_, onRankOnly=TRUE)
  tse <- transformAssay(tse, method = "pa")
  
  all_ids = data.frame(colData(tse))
  mat_presence = as.matrix(assay(tse,"pa"))
  all_ids = all_ids[which(!(is.na(all_ids$Tumor_Sample_Barcode))),]
  #  analysis 
  cors_ = c()
  
  if (analysis_type == "fisher")
  {
    cors_ = fisher_analysis(tse, rank_, meta_)
    cors_ = data.frame(sampleID = rownames(cors_),
                       ef_ = log(cors_$or),
                       pval =cors_$p_val)
  }else {
    for (bact_ in rownames(mat_presence))
    { 
      if (analysis_type == "corr")
        {x = summary(lm(mat_presence[bact_,rownames(all_ids)]~as.numeric(all_ids[, meta_])))
        cors_ = rbind(cors_, c(sampleID = bact_, 
                               ef_ = x$coefficients[2], 
                               pval = x$coefficients[2,4]))}
      if (analysis_type == "corr2")
        {x = cor.test(as.numeric(all_ids[, meta_]), t(assay(tse,"relabundance"))[rownames(all_ids), bact_])
        cors_ = rbind(cors_, c(sampleID = bact_, 
                               ef_ = x$estimate, 
                               pval = x$p.value))}
      if (analysis_type == "wilcox")
        {
        cors_tmp = wilcoxonRG(g = as.numeric(mat_presence[bact_,rownames(all_ids)]),
                              x = as.numeric(all_ids[, meta_]), na.last = T)
        cors_tmp2 = wilcox.test(as.numeric(all_ids[, meta_]) ~ mat_presence[bact_,rownames(all_ids)])$p.value
        cors_ = rbind(cors_, c(sampleID = bact_, 
                               ef_ = (cors_tmp), 
                               pval = cors_tmp2))}
    }
  }
  cors_ = data.frame(cors_)
  colnames(cors_) = c("sampleID", "assoc_strength", "pval")
  rownames(cors_) = cors_$sampleID
  cors_$sampleID <- NULL
  cors_$assoc_strength = as.numeric(cors_$assoc_strength)
  cors_$pval = as.numeric(cors_$pval)
  tax_abundance = cors_
  return(tax_abundance)
}

estinate_TN_ratios <- function(tse, rank_ = "Species")
{
  # T/N ratios
  tse <- agglomerateByRank(tse, rank =rank_, onRankOnly=TRUE)
  sorted_ids = data.frame(colData(tse))
  # sorted_ids = sorted_ids[which(sorted_ids$paired == 1), ]
  # sorted_ids = sorted_ids[sorted_ids$PatientId %in% sorted_ids$PatientId[duplicated(sorted_ids$PatientId)],]
  # sorted_ids = sorted_ids[with(sorted_ids, order(PatientId, Class)), ]
  mat_presence = (assay(tse,"pa"))
  tax_abundance = log2(rowSums(mat_presence[, sorted_ids$Tumor_Sample_Barcode[which(sorted_ids$Class == "T")]]+1)/ rowSums(mat_presence[, sorted_ids$Tumor_Sample_Barcode[which(sorted_ids$Class == "N")]]+1))
  tax_abundance = data.frame(t(t(tax_abundance)))
  colnames(tax_abundance) = "T/N ratios"
  return(tax_abundance)
}

import_GM <-function()
{
  CRC_species <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/species_associated_with_D015179.csv")
  CRC_species$Nr..runs.in.which.the.species.genus.can.be.found = CRC_species$Nr..runs.in.which.the.species.genus.can.be.found/1697
  CRC_species = CRC_species[which(CRC_species$Nr..runs.in.which.the.species.genus.can.be.found > 0.70),]
  
  taxize::taxize_options(ncbi_sleep = 10)
  names_ = taxize::id2name(as.character(CRC_species$NCBI.taxon.id), db = 'ncbi', downto = 'species') 
  taxized_ = taxize::tax_name(sci =  names_, get = c("kingdom", "phylum", "class", "order", 
                                                             "family", "genus"), db = "ncbi")
}

import_microbiome_NYC <- function(maf_path = "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/annotated_merged_wsigCNV_wsigSNV_wTCRA_wHLA.maf")
{
  biom_file_path <- "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/bracken.biom"
  
  # Imports the data
  se <- importBIOM(biom_file_path)
  # Goes through the whole DataFrame. Removes '.*[kpcofg]__' from strings, where [kpcofg] 
  # is any character from listed ones, and .* any character.
  rowdata_modified <- BiocParallel::bplapply(rowData(se), 
                                             FUN = stringr::str_remove, 
                                             pattern = '.*[kpcofgs]__')
  
  # rowdata_modified is a list, so it is converted back to DataFrame format. 
  rowdata_modified <- DataFrame(rowdata_modified)
  #rowdata_modified$taxonomy6 <- taxid2name(rownames(rowData(se)), out_type="summary", warn = T)
  #taxized_ = taxize::tax_name(sci =rowdata_modified$taxonomy6, get = c("kingdom", "phylum", "class", "order", 
  #                                                           "family", "genus"), db = "ncbi")
  rowdata_modified$taxonomy7 = paste(rowdata_modified$taxonomy6, rowdata_modified$taxonomy7)
  
  # And then assigned back to the SE object
  rowData(se) <- rowdata_modified
  names(rowData(se)) <- c("Domain", "Phylum", "Class", "Order", 
                          "Family", "Genus", "Species")
  
  # Metadata
  NYC_all = readRDS(maf_path)
  clini_NYC = data.frame(NYC_all@clinical.data)
  clini_NYC$microbial_reads = colSums(assay(se))[clini_NYC$Tumor_Sample_Barcode]
  rm(NYC_all)
  sample_meta = clini_NYC
  # Add sample names to rownames
  rownames(sample_meta) <- sample_meta$Tumor_Sample_Barcode
  
  
  # Delete column that included sample names
  #sample_meta$Tumor_Sample_Barcode <- NULL
  sample_meta = sample_meta[rownames(se@colData), ]
  sample_meta = DataFrame(sample_meta)
  sample_meta$pks_reads_presence = 1*(as.numeric(sample_meta$pks_reads) > 0)
  
  # Then it can be added to colData
  colData(se) <- sample_meta
  
  # Remove Human
  se = subsetTaxa(se, rowData(se)$Species != "Homo sapiens")
  se = subsetSamples(se, colData(se)$Class %in% c("T", "N"))
  se = subsetSamples(se, colData(se)$SurgicalSite %in% c("colon"))
  colData(se)$Class
  
  
  se <- transformAssay(se, method = "relabundance")
  se <- transformAssay(se, method = "pa")
  
  return(se)
}



import_microbiome_TCGA <- function()
{
  file_path <- "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/bacteria.sample.relabund.genus.txt"
  sample_file <- "~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/sample_metadata.txt"
  
  samples <- read.csv(sample_file, row.names = 1, sep = "\t")
  samples = samples[which(samples$project %in% c("COAD", "READ")),]
  samples$Tumor_Sample_Barcode = sub("^([^-]*-[^-]*-[^-]*).*", "\\1",  rownames(samples))
  
  TCGA_ancestry <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/TCGA_ancestry.csv")
  TCGA_ancestry$Tumor_Sample_Barcode = TCGA_ancestry$patient
  samples = merge(samples, TCGA_ancestry, by = "Tumor_Sample_Barcode")
  samples$consensus_ancestry = ifelse(samples$consensus_ancestry == "afr_admix", "afr", samples$consensus_ancestry)
  samples$consensus_ancestry = ifelse(samples$consensus_ancestry == "eas", "", samples$consensus_ancestry)
  samples = samples[which(samples$consensus_ancestry != ""),]
  # samples = samples[which(samples$consensus_ancestry == "afr"),]
  
  samples$Class = ifelse(samples$Sample == "PT", "T", "N")
  
  rownames(samples) = gsub("-", "\\.", make.unique(samples$Tumor_Sample_Barcode))
  samples$Tumor_Sample_Barcode = paste0(samples$Tumor_Sample_Barcode)
  samples$Tumor_Sample_Barcode = gsub("-", "\\.", samples$Tumor_Sample_Barcode)
  counts2 <- read.csv(file_path, row.names=1, sep = "\t")
  colnames(counts2) = sub(".[^.]+$", "", colnames(counts2))

  # Match rows and columns
  counts <- counts2[,intersect(colnames(counts2), rownames(samples))]
  samples <- samples[intersect(colnames(counts2), rownames(samples)), ]
  # Let us ensure that the data is in correct (numeric matrix) format:
  counts <- as.matrix(counts)
  counts = counts[rowSums(counts[])>0,]
  
  na_count <-sapply(data.frame(counts), function(y) sum(length(which(is.na(y)))))
  
  # rowdata_modified_ = strsplit(colnames(counts),'\\.')
  # rowdata_modified_ = sapply(rowdata_modified_,tail,1)
  # rowdata_modified_ = gsub( "g__", "", rowdata_modified_)
  # rowdata_modified_[grep("virus$", rowdata_modified_)]
  
  # rowdata_modified_id = name2taxid(rowdata_modified_, db = "ncbi", out_type = "summary")
  # taxize_options(ncbi_sleep = 0.5) # just as an e.g., you can adjust this time
  # taxized_ = tax_name(sci =taxizedb::taxid2name(rowdata_modified_id$id), get = c("kingdom", "phylum", "class", "order",
  #                                                           "family", "genus"), db = "ncbi", pref = "ncbi")
  
  
  # colnames(counts) = rowdata_modified_
  rowdata_modified = data.frame(row.names = rownames(counts))
  rowdata_modified$Genus = rownames(counts)
  
  tse_tcga <- TreeSummarizedExperiment(list(counts = round(1000*(counts))),
                                       colData = DataFrame(samples),
                                       rowData = rowdata_modified)
  
  
  tse_tcga <- transformAssay(tse_tcga, method = "relabundance")
  tse_tcga <- transformAssay(tse_tcga, method = "pa")
  
  return(tse_tcga)
}


get_contaminant <- function(tse)
{
  # import Poore et al. Genera contaminant
  Poore_contaminants <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/Poore_contaminants.csv")
  contaminants_genera = Poore_contaminants$Genera[which(Poore_contaminants$Category == "LIKELY CONTAMINANT")]
  ids <- name2taxid(contaminants_genera, out_type="summary")
  contaminants_genera <- taxid2name(ids$id, out_type="summary")
  
  # import Dohlman et al. species contaminant
  contaminants_species <- read.csv("~/Dropbox (Partners HealthCare)/Izarlab/Projects/CRC_AA_HA/Microbial_analysis/Dohlman_contaminants.txt", header=FALSE)$V1
  contaminants_species = gsub(" ", "_", contaminants_species)
  #contaminants_species = setdiff(contaminants_species, "Escherichia_coli")
  ids <- name2taxid(contaminants_species, out_type="summary")
  contaminants_species <- taxid2name(ids$id, out_type="summary")
  
  tse_tmp <- agglomerateByRank(tse, rank = "Species")
  tse_tmp <- tse_tmp[ , colSums(assay(tse_tmp, "pa")) > 0]
  tse_tmp = subsetTaxa(tse_tmp, (rowData(tse_tmp)$Species %in% contaminants_species | rowData(tse_tmp)$Genus %in% contaminants_genera))
  to_plot = plotAbundanceDensity(tse_tmp, layout = "point", 
                                 assay.type = "relabundance",
                         colour_by="Class", 
                        point_alpha=10/10) +
    scale_x_log10() + 
    ggtitle("Potential contaminants")
  print(to_plot)
  
  contaminated_tse <- agglomerateByRank(tse, rank = "Species")
  contaminated_tse <- contaminated_tse[ , colSums(assay(contaminated_tse, "pa")) > 0]
  contaminated_tse = subsetTaxa(tse_tmp, (rowData(tse_tmp)$Species %in% contaminants_species | rowData(tse_tmp)$Genus %in% contaminants_genera))
  
  decontaminated_tse <- agglomerateByRank(tse, rank = "Species")
  decontaminated_tse <- decontaminated_tse[ , colSums(assay(decontaminated_tse, "pa")) > 0]
  decontaminated_tse = subsetTaxa(tse_tmp, !(rowData(tse_tmp)$Species %in% contaminants_species | rowData(tse_tmp)$Genus %in% contaminants_genera))

  return(list(decontaminated_tse, contaminated_tse))
}

get_differential_microbes <- function(tse, top_ = 15)
{
  # Agglomerate data to Species level
  tse <- agglomerateByRank(tse, rank = "Species")
  
  # analysis. 
  permanova <- adonis2(t(assay(tse,"relabundance")) ~ Class,
                       by = "margin", # each term (here only 'Group') analyzed individually
                       data = colData(tse),
                       method = "euclidean",
                       permutations = 1000)
  
  # Perform dbRDA
  dbrda <- dbrda(t(assay(tse,"relabundance")) ~ Class, 
                 data = colData(tse))
  # Perform permutational analysis
  permanova2 <- anova.cca(dbrda,
                          by = "margin", # each term (here only 'Group') analyzed individually
                          method = "euclidean",
                          permutations = 1000)
  
  # Get p-values
  p_values <- c( permanova["Class", "Pr(>F)"], permanova2["Class", "Pr(>F)"] )
  p_values <-as.data.frame(p_values)
  rownames(p_values) <- c("adonis2", "dbRDA+anova.cca")
  p_values
  
  # Add taxa info
  sppscores(dbrda) <- t(assay(tse,"relabundance"))
  # Get coefficients
  coef <- dbrda$CCA$v
  # Get the taxa with biggest weights
  top.coef <- head( coef[rev(order(abs(coef))), , drop = FALSE], top_)
  # Sort weights in increasing order
  top.coef <- top.coef[ order(top.coef), ]
  # Get top names
  top_names <- names(top.coef)[ order(abs(top.coef), decreasing = TRUE) ]
  to_plot = ggplot(data.frame(x = top.coef,
                    y = factor(names(top.coef),
                               unique(names(top.coef)))),
         aes(x = x, y = y)) +
    geom_bar(stat="identity") +
    labs(x="",y="",title="Top Taxa") +
    theme_bw()
  print(to_plot)
  
  # tse_tmp = subsetTaxa(tse, (rowData(tse)$Genus %in% top_names))
  # plotAbundanceDensity(tse_tmp, layout = "density", assay.type = "relabundance",
  #                      n = top_, colour_by="Class", point_alpha=1/10) +
  #   scale_x_log10()
  return(coef)
}



get_diversity <- function(tse, group_ = "Class")
{
  tse <- estimateRichness(tse, 
                               assay.type = "counts", 
                               index = "observed", 
                               name="observed")
  tse <- mia::estimateDiversity(tse, 
                                assay.type = "counts",
                                index = "shannon", 
                                name = "shannon")
  tse <- estimateEvenness(tse, 
                          assay.type = "counts", 
                          index="simpson")
  tse <- estimateDominance(tse, 
                           assay.type = "counts", 
                           index="relative")
  tse <- mia::estimateDiversity(tse, 
                                assay.type = "counts",
                                index = "log_modulo_skewness")
  tse <- mia::estimateDivergence(tse,
                                 assay.type = "counts",
                                 reference = "median",
                                 FUN = vegan::vegdist)
  
  
  plots <- lapply(c("observed", "shannon", "simpson", "relative", "log_modulo_skewness"),
                  plotColData,
                  object = tse,
                  x = group_,
                  colour_by = group_)
  
  plots <- lapply(plots, "+", 
                  theme(axis.text.x = element_blank(),
                        axis.title.x = element_blank(),
                        axis.ticks.x = element_blank()))
  
  plots = ((plots[[1]] | plots[[2]] | plots[[3]]) / 
      (plots[[4]] | plots[[5]])) +
    plot_layout(guides = "collect")
  print(plots)
}

find_DA <- function(tse = tse_nyc, group_ = "Class", adj_groups = NULL, rank_ = "Species")
{
  tse <- agglomerateByRank(tse, rank = rank_)
  zicoseq.obj <- GUniFrac::ZicoSeq(meta.dat = as.data.frame(colData(tse)) , 
                                   feature.dat = as.matrix(assay(tse)),
                                   grp.name = group_,
                                   feature.dat.type = 'count',outlier.pct = 0,
                                   adj.name = adj_groups,
                                   prev.filter = 0,
                                   perm.no = 999,
                                   mean.abund.filter = 0,
                                   max.abund.filter = 0,
                                   return.feature.dat = T)
  zicoseq_out <- cbind.data.frame(p.raw=zicoseq.obj$p.raw,
                                  p.adj.fdr=zicoseq.obj$p.adj.fdr) 
  return(kable(head(filter(zicoseq_out, p.adj.fdr<0.1))))
}


aldex2_analysis <- function(tse, group_ = "Class")
{
  #tse = tse_nyc
  tse <- transformAssay(tse, method="clr", pseudocount=1)
  set.seed(254)
  x <- aldex.clr(assay(tse), colData(tse)[,group_]) 
  x_tt <- aldex.ttest(x, paired.test = FALSE, verbose = FALSE)
  
  groups_ = unique(colData(tse)[,group_])
  mm <- model.matrix(~ groups_, colData(tse))
  x <- aldex.clr(assay(tse), mm, mc.samples=1, denom="all")
  glm.test <- aldex.glm(x)
  
  x_effect <- aldex.effect(x, CI = TRUE, verbose = FALSE)
  aldex_out <- data.frame(x_tt, x_effect)
  par(mfrow = c(1, 2))
  aldex.plot(
    aldex_out, 
    type = "MA", 
    test = "welch", 
    xlab = "Log-ratio abundance",
    ylab = "Difference",
    cutoff = 0.05
  )
  aldex.plot(
    aldex_out, 
    type = "MW", 
    test = "welch",
    xlab = "Dispersion",
    ylab = "Difference",
    cutoff = 0.05
  )
  
  rownames_to_column(aldex_out, "genus") %>%
    filter(wi.eBH <= 0.05)  %>% # here we chose the wilcoxon output rather than tt
    dplyr::select(genus, we.eBH, wi.eBH, effect, overlap) %>%
    kable()
}


pa_fisher_analysis <- function(tse, rank_ = "Species")
{
  # Agglomerate data to Species level
  tse <- agglomerateByRank(tse, rank = rank_)
  tse <- transformAssay(tse, method="pa")
  
  # tse = tse_246
  tumors_ = colData(tse)[which(colData(tse)$Class == "T"), "Tumor_Sample_Barcode"]
  normals = colData(tse)[which(colData(tse)$Class == "N"), "Tumor_Sample_Barcode"]

  mat_ = assay(tse, "pa")
  mat_ = data.frame(cbind(presence_tumor = rowSums(mat_[, tumors_]), 
                          absence_tumor = length(tumors_) - rowSums(mat_[, tumors_]),
                          presence_normal = rowSums(mat_[, normals]),
                          absence_normal =   length(normals) - rowSums(mat_[, normals])))
  
  row_fisher <- function(row, alt = 'two.sided', cnf = 0.95) {
    f <- fisher.test(matrix(row, nrow = 2), alternative = alt, conf.level = cnf)
    return(c(row,
             p_val = f$p.value,
             or = f$estimate[[1]],
             or_ll = f$conf.int[1],
             or_ul = f$conf.int[2]))
  }
  
  # run
  p_df_raw <- data.frame(t(apply(mat_, 1, row_fisher)))
  p_df = p_df_raw
  p_df$tax_name = rownames(p_df)
  p_df = p_df[which(p_df$p_val < 0.05),]
  # p_df$or_ul[which(p_df$or_ul > 15)] = 15
  # p_df$or[which(p_df$or > 15)] = 9
  
  p <- ggplot(p_df, aes(x = or, y = tax_name)) + 
      geom_vline(aes(xintercept = 1), size = .25, linetype = "dashed") + 
      geom_errorbarh(aes(xmax = or_ll, xmin = or_ul), size = .5, height = 
                       .2, color = "gray50") + 
      geom_point(size = 3.5, color = "orange") + 
      scale_x_continuous(limits = (c(-1, 15))) +
      # coord_trans(x = scales:::exp_trans(10)) +
      # scale_x_continuous(breaks = log10(seq(0.1, 15, 1)), 
      #                    labels = seq(0.1, 15, 1),
      #                    limits = log10(c(0.09, 15))) +
      theme_bw()+
      theme(panel.grid.minor = element_blank()) +
      ylab("") +
      xlab("Odds ratio") +
      ggtitle("Presence/ absence differential analysis")
  print(p)
  return(p_df_raw)
}



fisher_analysis <- function(tse, rank_ = "Species",  meta_ = "tumor_location")
{
  # Agglomerate data to Species level
  tse <- agglomerateByRank(tse, rank = rank_)
  tse <- transformAssay(tse, method="pa")
  
  # tse = tse_246
  tumors_ = colData(tse)[which(colData(tse)[,meta_] == na.omit(unique(colData(tse)[,meta_]))[1]), "Tumor_Sample_Barcode"]
  normals = colData(tse)[which(colData(tse)[,meta_] == na.omit(unique(colData(tse)[,meta_]))[2]), "Tumor_Sample_Barcode"]
  
  mat_ = assay(tse, "pa")
  mat_ = data.frame(cbind(presence_tumor = rowSums(mat_[, tumors_]), 
                          absence_tumor = length(tumors_) - rowSums(mat_[, tumors_]),
                          presence_normal = rowSums(mat_[, normals]),
                          absence_normal =   length(normals) - rowSums(mat_[, normals])))
  
  row_fisher <- function(row, alt = 'two.sided', cnf = 0.95) {
    f <- fisher.test(matrix(row, nrow = 2), alternative = alt, conf.level = cnf)
    return(c(row,
             p_val = f$p.value,
             or = f$estimate[[1]],
             or_ll = f$conf.int[1],
             or_ul = f$conf.int[2]))
  }
  
  # run
  p_df_raw <- data.frame(t(apply(mat_, 1, row_fisher)))
  p_df = p_df_raw
  p_df$tax_name = rownames(p_df)
  # p_df = p_df[which(p_df$p_val < 0.05),]
  # p_df$or_ul[which(p_df$or_ul > 15)] = 15
  # p_df$or[which(p_df$or > 15)] = 9
  
  p <- ggplot(p_df, aes(x = or, y = tax_name)) + 
    geom_vline(aes(xintercept = 1), size = .25, linetype = "dashed") + 
    geom_errorbarh(aes(xmax = or_ll, xmin = or_ul), size = .5, height = 
                     .2, color = "gray50") + 
    geom_point(size = 3.5, color = "orange") + 
    scale_x_continuous(limits = (c(-1, 15))) +
    # coord_trans(x = scales:::exp_trans(10)) +
    # scale_x_continuous(breaks = log10(seq(0.1, 15, 1)), 
    #                    labels = seq(0.1, 15, 1),
    #                    limits = log10(c(0.09, 15))) +
    theme_bw()+
    theme(panel.grid.minor = element_blank()) +
    ylab("") +
    xlab("Odds ratio") +
    ggtitle("Presence/ absence differential analysis")
  print(p)
  return(p_df_raw)
}

create_heat_tree <- function(tse, group_ = "Class")
{
  #tse = tse_nyc
  tse <- agglomerateByRank(tse, rank ="Species", onRankOnly=TRUE)
  
  meta_ = colData(tse)
  meta_ = colData(tse)
  
  relab_mat =  data.frame(assay(tse,"counts"))
  
  lineage_ = data.frame(rowData(tse))
  lineage_["Gemella morbillorum", "Family"] = "Staphylococcaceae"
  
  relab_mat$lineage = paste0("r__Root;p__", 
                           lineage_$Phylum,
                           ";c__",
                           lineage_$Class,
                           ";o__",
                           lineage_$Order,
                           ";f__",
                           lineage_$Family,
                           ";g__",
                           lineage_$Genus,
                           ";s__",
                           lineage_$Species)
  
  
  obj_ <- parse_tax_data(relab_mat,
                        class_cols = "lineage", # the column that contains taxonomic information
                        class_sep = ";", # The character used to separate taxa in the classification
                        class_regex = "^(.+)__(.+)$", # Regex identifying where the data for each taxon is
                        class_key = c(tax_rank = "info", # A key describing each regex capture group
                                      tax_name = "taxon_name"))
  
  obj_$data$tax_data <- zero_low_counts(obj_, dataset = "tax_data", min_count = 0)
  no_reads <- rowSums(obj_$data$tax_data[, (meta_$Tumor_Sample_Barcode)]) == 0
  obj_ <- filter_obs(obj_, target = "tax_data", ! no_reads, drop_taxa = TRUE)
  
  obj_$data$tax_data <- calc_obs_props(obj_, "tax_data")
  obj_$data$tax_abund <- calc_taxon_abund(obj_, "tax_data",
                                         cols = (meta_$Tumor_Sample_Barcode))
  obj_$data$tax_occ <- calc_n_samples(obj_, "tax_abund", 
                                      groups = (meta_[,group_]), 
                                      cols = (meta_$Tumor_Sample_Barcode))
  
  
  obj_$data$diff_table <- compare_groups(obj_,
                                        dataset = "tax_abund",
                                        cols = (meta_$Tumor_Sample_Barcode), # What columns of sample data to use
                                        groups = (meta_[,group_])) # What category each sample is assigned to
  obj_$data$diff_table$wilcox_p_value_significant = obj_$data$diff_table$wilcox_p_value < 0.05
  obj_$data$diff_table$wilcox_p_value_significant[which((obj_$data$diff_table$wilcox_p_value_significant == F))] = 0
  obj_$data$diff_table$wilcox_p_value_significant[which((obj_$data$diff_table$wilcox_p_value_significant == T) & (obj_$data$diff_table$mean_diff <0))] = -1
  obj_$data$diff_table$wilcox_p_value_significant[which((obj_$data$diff_table$wilcox_p_value_significant == T) & (obj_$data$diff_table$mean_diff >0))] = 1
  
  print(obj_$data$diff_table)
  
  set.seed(999)
  heat_tree(obj_, 
            node_label = taxon_names,
            node_size = obj_$n_obs()/max(obj_$n_obs()), # n_obs is a function that calculates, in this case, the number of OTUs per taxon
            node_color = wilcox_p_value_significant, # A column from `obj$data$diff_table`
            #node_color_interval = c(-2, 2), # The range of `log2_median_ratio` to display
            node_color_range = c("red", "gray", "blue"), # The color palette used
            node_size_axis_label = "Relabundance",
            node_color_axis_label = "Enrichment in T (red) or N (blue)",
            layout = "davidson-harel", # The primary layout algorithm
            initial_layout = "reingold-tilford") # The layout algorithm that initializes node locations
  
}

