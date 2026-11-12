#!/usr/bin/env Rscript
# fig4 sparcc
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 48
# Input root: CRC_INPUT_ROOT (default: <repo>/data/raw)
# Input inventory: data/input_manifest.csv
# Checkpoints: <repo>/data/checkpoints
# Outputs: <repo>/results/figures and <repo>/results/tables
#
# This maintained script is extracted from the final notebook. Update the
# notebook first if analytical logic changes, then run sync_from_notebook.py.

if (!exists("PROJECT_ROOT", inherits = TRUE)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(script_arg)) stop("Run this script with Rscript or source scripts/config.R first.")
  script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)
  repository_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
  Sys.setenv(CRC_RUN_ROOT = repository_root)
  source(file.path(repository_root, "scripts", "config.R"))
}
if (!exists("save_gg", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "common.R"))
}

if(isTRUE(RUN_MAIN_FIGURES&&RUN_HEAVY_FIGURES)){

  
  # Purpose:
  #   Generate Figure 4 by adding random taxa controls, estimating/loading a
  #   SparCC correlation matrix, selecting mclust groups, and testing cluster
  #   associations with tumor status and TCRA infiltration.
  #
  # Required files (default local paths):
  #   - <repo>/data/checkpoints/microbial_cache/
  #     preprocessed_microbiomes_source02_v1.rds: CUIMC microbiome object made
  #     by scripts/fig3/fig3ad_s9_s10.R.
  #   - Optional reusable caches in the same directory:
  #     figure4_sparcc_correlation_source02_literal_rng_v2.rds and
  #     figure4_mclust_source02_literal_rng_v2.rds; they are recomputed if absent.
  #     Version v2 preserves the archived workflow's continuous RNG stream from
  #     synthetic-control sampling into SparCC.
  #
  # Path configuration:
  #   Set CRC_REPO_ROOT to <repo>, CRC_CHECKPOINT_ROOT to
  #   <repo>/data/checkpoints, CRC_CACHE_ROOT to
  #   <repo>/data/checkpoints/microbial_cache, and CRC_OUTPUT_ROOT to
  #   <repo>/results/figures when overriding defaults. Change these variables
  #   instead of editing individual file paths.
  #
  # Outputs:
  #   Fig4a, Fig4b, and the combined Figure 4 as same-basename PNG/vector PDF
  #   files, plus cluster tables and Fig4_SparCC_analysis.rds under OUTPUT_ROOT.
  
  # Figure 4 SparCC co-abundance workflow.
  #
  # Historical source (not executed):
  #   * full_files/CRC_AA/02_Microbial_analysis.R
  #   * sparcc_analysis(), add_random_bact(), random_per_clust(), and
  #     estimate_bact_assoc() from full_files/CRC_AA/microbial_functions.R
  #
  # The original function printed the heatmap and network panels as side
  # effects. This implementation retains the intermediate matrix, annotations,
  # and model classification so the notebook can display and audit Figure 4.
  #
  # Methodological notes:
  #   * The archived workflow seed is set once while synthetic controls are created.
  #     The resulting RNG state continues into SparCC and Mclust; it is not reset.
  #   * Neither model G nor heatmap block sizes are prescribed. Mclust selects G
  #     from 1:20, and blocks are the retained model clusters after applying the
  #     archived workflow threshold of <=20% synthetic controls.
  #   * Figure 4B compares each retained cluster with rejected real taxa. The
  #     synthetic rows are model controls and are not pooled into that reference.
  
  suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(TreeSummarizedExperiment)
    library(mia)
    library(SpiecEasi)
    library(mclust)
    library(rcompanion)
    library(ggplot2)
    library(patchwork)
    library(ComplexHeatmap)
    library(circlize)
    library(viridis)
  })
  
  PROJECT_ROOT <- Sys.getenv("CRC_REPO_ROOT", unset = normalizePath(getwd()))
  CHECKPOINT_ROOT <- Sys.getenv("CRC_CHECKPOINT_ROOT", unset = file.path(PROJECT_ROOT, "data", "checkpoints"))
  CACHE_ROOT <- Sys.getenv(
    "CRC_CACHE_ROOT", unset = file.path(CHECKPOINT_ROOT, "microbial_cache")
  )
  OUTPUT_ROOT <- Sys.getenv("CRC_OUTPUT_ROOT", unset = file.path(PROJECT_ROOT, "results", "generated"))
  dir.create(CACHE_ROOT, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
  
  # Paper-oriented export geometry. Figure 4A is the dominant square panel;
  # Figure 4B is a narrow vertical strip beside it in the combined figure.
  FINAL_PNG_DPI <- 300
  FIG4A_WIDTH_IN <- 7
  FIG4A_HEIGHT_IN <- 8.2
  FIG4B_WIDTH_IN <- 4.4
  FIG4B_HEIGHT_IN <- 7.4
  FIG4_COMBINED_WIDTH_IN <- 7.1
  FIG4_COMBINED_HEIGHT_IN <- 5.29
  FIG4_COMBINED_RELATIVE_WIDTHS <- c(1.75, 1)
  
  pdf_companion_path <- function(path) {
    sub("\\.png$", ".pdf", path, ignore.case = TRUE)
  }
  
  save_plot_pair <- function(path, plot, width, height, dpi = FINAL_PNG_DPI) {
    ggsave(
      path, plot, width = width, height = height,
      dpi = dpi, bg = "white", limitsize = FALSE
    )
    ggsave(
      pdf_companion_path(path), plot, width = width, height = height,
      device = "pdf", bg = "white", limitsize = FALSE
    )
  }
  
  # Input: the source-02 microbiome cache generated by
  # scripts/fig3/fig3ad_s9_s10.R.
  microbiomes <- readRDS(
    file.path(CACHE_ROOT, "preprocessed_microbiomes_source02_v1.rds")
  )
  cuimc <- agglomerateByRank(
    microbiomes$cuimc,
    rank = "Species",
    onRankOnly = TRUE
  )
  counts <- as.matrix(assay(cuimc, "counts"))
  storage.mode(counts) <- "numeric"
  
  add_random_controls <- function(real_counts) {
    # Direct vectorized equivalent of archived workflow add_random_bact():
    # one value is sampled from each sample column for every random taxon.
    set.seed(1234567)
    number_random <- nrow(real_counts)
    random_counts <- t(vapply(
      seq_len(number_random),
      function(i) {
        vapply(
          seq_len(ncol(real_counts)),
          function(j) sample(real_counts[, j], size = 1),
          numeric(1)
        )
      },
      numeric(ncol(real_counts))
    ))
    rownames(random_counts) <- paste0("random", seq_len(number_random))
    colnames(random_counts) <- colnames(real_counts)
    rbind(real_counts, random_counts)
  }
  
  combined_counts <- add_random_controls(counts)
  cor_cache <- file.path(
    CACHE_ROOT,
    "figure4_sparcc_correlation_source02_literal_rng_v2.rds"
  )
  if (!isTRUE(REBUILD_CHECKPOINTS) && file.exists(cor_cache)) {
    message("Loading cached SparCC correlation matrix...")
    sparcc_cor <- readRDS(cor_cache)
  } else {
    message(
      "Running SparCC: ", ncol(combined_counts), " samples x ",
      nrow(combined_counts), " observed/control taxa, 100 iterations..."
    )
    # Do not reset the seed here. Archived workflow add_random_bact() sets the seed
    # once, samples every synthetic control, and lets SparCC continue from
    # that exact RNG state. SparCC uses Dirichlet draws internally.
    sparcc_fit <- SpiecEasi::sparcc(t(combined_counts), iter = 100)
    sparcc_cor <- sparcc_fit$Cor
    rownames(sparcc_cor) <- rownames(combined_counts)
    colnames(sparcc_cor) <- rownames(combined_counts)
    saveRDS(sparcc_cor, cor_cache)
  }
  
  cluster_cache <- file.path(
    CACHE_ROOT, "figure4_mclust_source02_literal_rng_v2.rds"
  )
  if (!isTRUE(REBUILD_CHECKPOINTS) && file.exists(cluster_cache)) {
    message("Loading cached model-based clustering...")
    model_fit <- readRDS(cluster_cache)
  } else {
    message("Selecting the model-based number of clusters (G = 1:20)...")
    # Preserve the historical execution sequence: Mclust follows SparCC without
    # another seed reset. The selected model is determined from the current run.
    model_fit <- mclust::Mclust(
      as.matrix(sparcc_cor),
      G = 1:20,
      verbose = FALSE
    )
    saveRDS(model_fit, cluster_cache)
  }
  
  classification <- model_fit$classification
  cluster_table <- data.frame(
    taxon = names(classification),
    model_cluster = as.integer(classification),
    is_random = grepl("^random", names(classification)),
    stringsAsFactors = FALSE,
    row.names = names(classification)
  )
  random_fraction <- aggregate(
    is_random ~ model_cluster,
    cluster_table,
    mean
  )
  names(random_fraction)[2] <- "random_fraction"
  cluster_table <- merge(
    cluster_table,
    random_fraction,
    by = "model_cluster",
    all.x = TRUE,
    sort = FALSE
  )
  rownames(cluster_table) <- cluster_table$taxon
  
  # Archived workflow threshold: discard any model cluster containing >20% controls.
  kept_model_clusters <- unique(
    cluster_table$model_cluster[cluster_table$random_fraction <= 0.20]
  )
  real_kept <- cluster_table[
    !cluster_table$is_random &
      cluster_table$model_cluster %in% kept_model_clusters,
    ,
    drop = FALSE
  ]
  if (!nrow(real_kept)) {
    stop("No observed taxa survived the historical synthetic-control threshold.")
  }
  
  # Relabel surviving groups in their numeric model order. The pinned reference
  # run yields four publication groups, but no group count is enforced here.
  cluster_map <- setNames(
    paste0("Cluster ", seq_along(kept_model_clusters)),
    kept_model_clusters
  )
  real_kept$cluster <- unname(cluster_map[
    as.character(real_kept$model_cluster)
  ])
  cluster_levels <- unique(cluster_map)
  real_kept$cluster <- factor(real_kept$cluster, levels = cluster_levels)
  
  ordered_taxa <- rownames(real_kept)[order(
    real_kept$cluster,
    rownames(real_kept)
  )]
  heat_matrix <- sparcc_cor[ordered_taxa, ordered_taxa, drop = FALSE]
  diag(heat_matrix) <- NA_real_
  
  metadata <- data.frame(colData(cuimc), check.names = FALSE)
  metadata <- metadata[colnames(combined_counts), , drop = FALSE]
  presence <- combined_counts > 0
  
  tn_odds <- vapply(seq_len(nrow(presence)), function(i) {
    group <- as.character(metadata$Class)
    present <- presence[i, ]
    # Literal pa_fisher_analysis() orientation:
    # presence_T, absence_T, presence_N, absence_N.
    tab <- matrix(
      c(
        sum(present & group == "T", na.rm = TRUE),
        sum(!present & group == "T", na.rm = TRUE),
        sum(present & group == "N", na.rm = TRUE),
        sum(!present & group == "N", na.rm = TRUE)
      ),
      nrow = 2
    )
    unname(suppressWarnings(fisher.test(tab)$estimate))
  }, numeric(1))
  # Literal source convention: cap +Inf odds before taking log; an odds ratio of
  # zero remains -Inf after log rather than being symmetrically capped.
  finite_odds <- tn_odds[is.finite(tn_odds)]
  tn_odds[is.infinite(tn_odds)] <- max(finite_odds, na.rm = TRUE)
  tn_log_odds <- log(tn_odds)
  
  # wilcoxonRG compares absence (0) with presence (1). Positive effects
  # therefore indicate lower TCRA-derived T-cell estimates with species present.
  tcr <- suppressWarnings(as.numeric(metadata$TCRA))
  tcr_effect <- vapply(seq_len(nrow(presence)), function(i) {
    keep <- is.finite(tcr)
    if (length(unique(presence[i, keep])) < 2L) {
      return(NA_real_)
    }
    suppressWarnings(
      as.numeric(rcompanion::wilcoxonRG(
        x = tcr[keep],
        g = as.numeric(presence[i, keep]),
        verbose = FALSE
      ))
    )
  }, numeric(1))
  
  all_annotations <- data.frame(
    taxon = rownames(combined_counts),
    TN_log_odds = tn_log_odds,
    TCR_effect = tcr_effect,
    stringsAsFactors = FALSE,
    row.names = rownames(combined_counts)
  )
  all_annotations$model_cluster <- cluster_table[
    rownames(all_annotations),
    "model_cluster"
  ]
  all_annotations$random_fraction <- cluster_table[
    rownames(all_annotations),
    "random_fraction"
  ]
  all_annotations$is_synthetic_control <- grepl(
    "^random", rownames(all_annotations)
  )
  all_annotations$is_kept_real <-
    !all_annotations$is_synthetic_control &
    all_annotations$model_cluster %in% kept_model_clusters
  all_annotations$analysis_group <- ifelse(
    all_annotations$is_synthetic_control,
    "Synthetic control",
    ifelse(all_annotations$is_kept_real, NA_character_, "Rejected real")
  )
  for (model_id in names(cluster_map)) {
    all_annotations$analysis_group[
      all_annotations$model_cluster == as.integer(model_id) &
        all_annotations$is_kept_real
    ] <- cluster_map[[model_id]]
  }
  all_annotations$analysis_group <- factor(
    all_annotations$analysis_group,
    levels = c(cluster_levels, "Rejected real", "Synthetic control")
  )
  cluster_sizes <- table(real_kept$cluster)
  if (any(real_kept$random_fraction > 0.2)) {
    stop("Internal error: a retained cluster exceeded the historical 20% synthetic-control threshold.")
  }
  message(
    "Data-driven model result: G = ", model_fit$G,
    "; retained real-taxon block sizes = ",
    paste(as.integer(cluster_sizes), collapse = ", ")
  )
  
  write.csv(
    data.frame(
      real_kept,
      TN_log_odds = all_annotations[rownames(real_kept), "TN_log_odds"],
      TCR_effect = all_annotations[rownames(real_kept), "TCR_effect"]
    ),
    file.path(OUTPUT_ROOT, "Fig4_cluster_assignments.csv"),
    row.names = FALSE
  )
  write.csv(
    random_fraction,
    file.path(OUTPUT_ROOT, "Fig4_random_fraction_by_model_cluster.csv"),
    row.names = FALSE
  )
  saveRDS(
    list(
      sparcc_cor = sparcc_cor,
      heat_matrix = heat_matrix,
      model = model_fit,
      annotations = all_annotations,
      kept_model_clusters = kept_model_clusters
    ),
    file.path(OUTPUT_ROOT, "Fig4_SparCC_analysis.rds")
  )
  
  cluster_colors <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442")
  extra_cluster_colors <- if (length(cluster_levels) > length(cluster_colors)) {
    grDevices::hcl.colors(
      length(cluster_levels) - length(cluster_colors), palette = "Dark 3"
    )
  } else {
    character()
  }
  cluster_colors <- setNames(
    c(cluster_colors, extra_cluster_colors)[seq_along(cluster_levels)],
    cluster_levels
  )
  heat_cluster <- factor(
    as.character(real_kept[ordered_taxa, "cluster"]),
    levels = cluster_levels
  )
  
  # Arrange cluster labels over a colored top strip,
  # a matching left strip, visible cell borders, complete vertical species labels,
  # gaps between clusters, and a horizontal correlation legend below the matrix.
  heat_colors <- circlize::colorRamp2(
    seq(-0.25, 0.50, length.out = 10),
    viridis::inferno(10)
  )
  top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    Title = ComplexHeatmap::anno_block(
      gp = grid::gpar(fill = NA, col = NA),
      labels = cluster_levels,
      labels_gp = grid::gpar(fontsize = 9, fontface = "bold")
    ),
    Cluster = heat_cluster,
    col = list(Cluster = cluster_colors),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    annotation_height = grid::unit.c(
      grid::unit(5, "mm"), grid::unit(3, "mm")
    )
  )
  left_annotation <- ComplexHeatmap::rowAnnotation(
    Cluster = heat_cluster,
    col = list(Cluster = cluster_colors),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    width = grid::unit(3, "mm")
  )
  
  make_heatmap_grob <- function() {
    heatmap_object <- ComplexHeatmap::Heatmap(
      heat_matrix,
      name = "microbe-microbe\ncorrelation",
      col = heat_colors,
      na_col = "white",
      left_annotation = left_annotation,
      top_annotation = top_annotation,
      row_split = heat_cluster,
      column_split = heat_cluster,
      row_title = NULL,
      column_title = NULL,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      show_row_names = FALSE,
      show_column_names = TRUE,
      column_names_rot = 90,
      column_names_gp = grid::gpar(fontsize = 4.5),
      column_names_max_height = grid::unit(39, "mm"),
      row_gap = grid::unit(2, "mm"),
      column_gap = grid::unit(2, "mm"),
      rect_gp = grid::gpar(col = "#262626", lwd = 0.22),
      border = TRUE,
      heatmap_legend_param = list(
        direction = "horizontal",
        title_position = "leftcenter",
        legend_width = grid::unit(31, "mm"),
        labels_gp = grid::gpar(fontsize = 7),
        title_gp = grid::gpar(fontsize = 7)
      )
    )
    grid::grid.grabExpr(
      ComplexHeatmap::draw(
        heatmap_object,
        heatmap_legend_side = "bottom",
        merge_legend = TRUE,
        padding = grid::unit(c(2, 2, 2, 2), "mm")
      ),
      wrap = TRUE
    )
  }
  
  heatmap_grob <- make_heatmap_grob()
  fig4a_path <- file.path(OUTPUT_ROOT, "Fig4a_SparCC_heatmap.png")
  png(
    fig4a_path,
    width = FIG4A_WIDTH_IN,
    height = FIG4A_HEIGHT_IN,
    units = "in",
    res = FINAL_PNG_DPI,
    bg = "white"
  )
  grid::grid.newpage()
  grid::grid.draw(heatmap_grob)
  dev.off()
  pdf(
    pdf_companion_path(fig4a_path),
    width = FIG4A_WIDTH_IN, height = FIG4A_HEIGHT_IN,
    useDingbats = FALSE
  )
  grid::grid.newpage()
  grid::grid.draw(heatmap_grob)
  dev.off()
  
  density_frame <- function(x, xlim, side, group) {
    x <- x[is.finite(x)]
    if (length(unique(x)) < 2L) {
      return(data.frame(
        x = mean(xlim), y = 0, side = group,
        stringsAsFactors = FALSE
      ))
    }
    # Match archived workflow geom_split_violin(trim = TRUE): estimate each curve
    # only across that group's observed support. geom_area() then closes the
    # polygon vertically at the observed minimum and maximum. The common xlim
    # is retained below for cross-cluster comparability and does not remove data.
    support <- range(x, finite = TRUE)
    den <- density(
      x, from = support[1], to = support[2], n = 256, na.rm = TRUE
    )
    data.frame(
      x = den$x,
      y = side * den$y / max(den$y),
      side = group,
      stringsAsFactors = FALSE
    )
  }
  
  format_fig4_p <- function(pvalue) {
    format_p(pvalue, digits = 2, eps = .Machine$double.eps)
  }
  
  # In the archived workflow object, synthetic taxa are renamed Real_Random and are
  # not the gray comparison distribution. The group named Random comprises real
  # taxa from model clusters rejected for having >20% synthetic controls.
  fig4_reference <- all_annotations$analysis_group == "Rejected real"
  
  fig4b_stats <- do.call(rbind, lapply(cluster_levels, function(cluster_name) {
    do.call(rbind, lapply(c("TCR_effect", "TN_log_odds"), function(metric) {
      observed <- all_annotations[
        all_annotations$analysis_group == cluster_name, metric
      ]
      reference <- all_annotations[fig4_reference, metric]
      observed <- observed[is.finite(observed)]
      reference <- reference[is.finite(reference)]
      data.frame(
        cluster = cluster_name,
        metric = metric,
        n_cluster = length(observed),
        n_rejected_real_reference = length(reference),
        p_value = wilcox.test(
          observed, reference,
          alternative = "two.sided", exact = FALSE, correct = TRUE
        )$p.value,
        median_cluster = median(observed),
        median_rejected_real_reference = median(reference),
        reference_definition =
          "real taxa in model clusters with >20% synthetic controls",
        stringsAsFactors = FALSE
      )
    }))
  }))
  write.csv(
    fig4b_stats,
    file.path(OUTPUT_ROOT, "Fig4b_cluster_association_statistics.csv"),
    row.names = FALSE
  )
  
  mirrored_density <- function(metric, cluster_name, color, xlim, x_title) {
    observed <- all_annotations[
      all_annotations$analysis_group == cluster_name, metric
    ]
    reference <- all_annotations[fig4_reference, metric]
    density_data <- rbind(
      density_frame(observed, xlim, 1, cluster_name),
      density_frame(reference, xlim, -1, "Rejected real")
    )
    pvalue <- fig4b_stats$p_value[
      fig4b_stats$cluster == cluster_name & fig4b_stats$metric == metric
    ]
    ggplot(density_data, aes(x, y, fill = side)) +
      geom_area(alpha = 0.98, linewidth = 0.28, color = "black") +
      geom_hline(yintercept = 0, linewidth = 0.32) +
      scale_fill_manual(values = c(
        setNames(color, cluster_name), "Rejected real" = "grey88"
      )) +
      scale_x_continuous(
        limits = xlim,
        breaks = pretty(xlim, n = 3),
        expand = expansion(mult = c(0, 0))
      ) +
      coord_cartesian(ylim = c(-1.05, 1.05), clip = "off") +
      annotate(
        "text",
        x = xlim[2] - 0.025 * diff(xlim),
        y = 0.61,
        hjust = 0.5,
        angle = 90,
        color = "#D62728",
        fontface = "bold",
        size = 2.15,
        label = format_fig4_p(pvalue)
      ) +
      labs(x = x_title, y = NULL) +
      theme_classic(base_size = 9) +
      theme(
        legend.position = "none",
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 7, face = "bold", lineheight = 0.92,
                                    margin = margin(t = 3)),
        axis.text.x = element_text(size = 6.5),
        plot.margin = margin(2, 3, 2, 3)
      )
  }
  
  # Use one observed range per metric across all real taxa. This preserves
  # comparability among clusters while ensuring no real taxon is clipped.
  padded_metric_range <- function(value, fraction = 0.06) {
    observed <- range(value, finite = TRUE)
    padding <- max(0.02, fraction * diff(observed))
    observed + c(-padding, padding)
  }
  real_taxa <- all_annotations$analysis_group != "Synthetic control"
  tcr_range <- padded_metric_range(all_annotations$TCR_effect[real_taxa])
  tn_range <- padded_metric_range(all_annotations$TN_log_odds[real_taxa])
  
  ridge_rows <- lapply(seq_along(cluster_levels), function(i) {
    cluster_name <- cluster_levels[i]
    bottom_row <- i == length(cluster_levels)
    left <- mirrored_density(
      "TCR_effect", cluster_name, cluster_colors[[cluster_name]], tcr_range,
      if (bottom_row) "T-cell association\n(rank-biserial\neffect size)" else NULL
    )
    right <- mirrored_density(
      "TN_log_odds", cluster_name, cluster_colors[[cluster_name]], tn_range,
      if (bottom_row) "Tumour/normal\n(log odds ratio)" else NULL
    )
    left + right + plot_layout(ncol = 2)
  })
  # Direction labels describe the association when a species is present.
  # Cluster-comparison p-values are from the two-sided Wilcoxon rank-sum tests
  # above; per-species test names are not axis labels.
  direction_key <- function(left_label, right_label) {
    ggplot() +
      annotate(
        "segment", x = 0.03, xend = 0.97, y = 0.78, yend = 0.78,
        arrow = grid::arrow(ends = "both", type = "closed",
                            length = grid::unit(0.9, "mm")),
        linewidth = 0.25
      ) +
      annotate(
        "text", x = c(0.03, 0.97), y = 0.23, hjust = c(0, 1),
        label = c(left_label, right_label), size = 1.8
      ) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1),
                      expand = FALSE, clip = "off") +
      theme_void() +
      theme(plot.margin = margin(0, 3, 0, 3))
  }
  direction_row <- direction_key("Enrichment", "Depletion") +
    direction_key("Depletion", "Enrichment") + plot_layout(ncol = 2)
  figure4b <- wrap_plots(
    c(ridge_rows, list(direction_row)), ncol = 1,
    heights = c(rep(1, length(cluster_levels)), 0.20)
  )
  figure4b_tagged <- figure4b +
    plot_annotation(tag_levels = list("b")) &
    theme(plot.tag = element_text(face = "bold", size = 22))
  save_plot_pair(
    file.path(OUTPUT_ROOT, "Fig4b_cluster_associations.png"),
    figure4b_tagged,
    width = FIG4B_WIDTH_IN,
    height = FIG4B_HEIGHT_IN
  )
  
  # Assemble the heatmap and association strip using the paper's panel balance.
  figure4 <- wrap_elements(full = heatmap_grob) +
    wrap_elements(full = figure4b) +
    plot_layout(widths = FIG4_COMBINED_RELATIVE_WIDTHS) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 20))
  save_plot_pair(
    file.path(OUTPUT_ROOT, "Fig4_SparCC_clusters.png"),
    figure4,
    width = FIG4_COMBINED_WIDTH_IN,
    height = FIG4_COMBINED_HEIGHT_IN
  )
  
  message(
    "Figure 4 completed: ", length(cluster_levels),
    " observed co-abundance clusters retained from model G = ",
    model_fit$G, " using the documented RNG stream and rejected-real reference."
  )
  

}else{
  message("Skipped scripts/fig4/fig4_sparcc.R: RUN_MAIN_FIGURES&&RUN_HEAVY_FIGURES is FALSE")
}

# Embed this cell's canonical output(s) directly below the generating code.
display_cell_outputs(c("Fig4_SparCC_clusters.png"))

# P-value display note: the initial submission version uses ggpubr::geom_pwc(), which
# calls rstatix and rounds test p-values to three significant digits.
# With the same Wilcoxon settings used here (exact = FALSE, correct = TRUE),
# further decimal rounding to two significant digits gives
# 0.5745889 -> 0.575 -> 0.58 for Cluster 1's tumour/normal comparison.
# The other seven displayed p-values are unchanged. This can reproduce
# the original 0.58 label.
