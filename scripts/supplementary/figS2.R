#!/usr/bin/env Rscript
# figS2
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): 55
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

if (!exists("SUPPLEMENTARY_DIMENSIONS", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "supplementary", "common.R"))
}

if (isTRUE(RUN_SUPPLEMENTARY)) {
# ---- Figure S2 ----
# Historical source (not executed): historical_scripts/10_CNV_benchmark.R, lines 13-123.
# Panels A-B compare purity/ploidy from tumor+matched-normal and
# tumor+unmatched-normal FACETS runs. Panel C compares 10-Mb CN profiles.
# Recover the Methods-defined matched-tumor cohort from the paired
# flag created by archived workflow Script 01, rather than treating every FACETS
# profile in the supplied benchmark files as a study sample.

raw_pp <- read.delim(
  file.path(INPUT_ROOT, "Purity_ploidies.txt"),
  check.names = FALSE, stringsAsFactors = FALSE
)
pp <- as.data.frame(t(raw_pp)[-1, ], stringsAsFactors = FALSE)
names(pp) <- c("purity", "ploidy", "em_flag")
pp$purity <- as.numeric(pp$purity)
pp$ploidy <- as.numeric(pp$ploidy)

# Script 10 itself does not load clinical metadata, so it cannot reconstruct
# the Methods cohort. Script 01's annotated_merged.maf is the earliest checkpoint
# containing the final paired flag used here.
s2_maf <- read_panel_checkpoint("annotated_merged.maf", "Figure S2")
s2_clinical <- data.frame(s2_maf@clinical.data, check.names = FALSE)
s2_clinical$Class[s2_clinical$Class == "@"] <- "T"
paired_tumor_ids <- unique(as.character(s2_clinical$Tumor_Sample_Barcode[
  s2_clinical$PrimarySite == "colon" &
    s2_clinical$Class == "T" &
    s2_clinical$paired == 1
]))

# Match by exact tumor barcode. This deliberately avoids the archived workflow
# script's partial row-name lookup, which turns random-only profiles into
# artificial identity comparisons. Samples lacking either FACETS profile are
# recorded in the audit table and excluded from the paired benchmark.
matched_index <- match(paired_tumor_ids, rownames(pp))
random_source_names <- paste0(paired_tumor_ids, ".random.match")
random_index <- match(random_source_names, rownames(pp))
has_matched_profile <- !is.na(matched_index)
has_random_profile <- !is.na(random_index)
has_complete_profile_pair <- has_matched_profile & has_random_profile

pair_audit <- data.frame(
  sample = paired_tumor_ids,
  in_paired_tumor_roster = TRUE,
  matched_source_name = ifelse(has_matched_profile, paired_tumor_ids, NA_character_),
  random_source_name = ifelse(has_random_profile, random_source_names, NA_character_),
  has_matched_profile = has_matched_profile,
  has_random_profile = has_random_profile,
  complete_profile_pair = has_complete_profile_pair,
  exclusion_reason = ifelse(
    has_complete_profile_pair,
    NA_character_,
    ifelse(
      !has_matched_profile & !has_random_profile,
      "matched and random-normal FACETS profiles missing",
      ifelse(
        !has_matched_profile,
        "matched-normal FACETS profile missing",
        "random-normal FACETS profile missing"
      )
    )
  ),
  stringsAsFactors = FALSE
)

complete_ids <- paired_tumor_ids[has_complete_profile_pair]
complete_random_names <- paste0(complete_ids, ".random.match")
matched_pp <- pp[complete_ids, , drop = FALSE]
random_pp <- pp[complete_random_names, , drop = FALSE]
pairs <- data.frame(
  sample = complete_ids,
  matched_purity = matched_pp$purity,
  unmatched_purity = random_pp$purity,
  matched_ploidy = matched_pp$ploidy,
  unmatched_ploidy = random_pp$ploidy,
  stringsAsFactors = FALSE
)
write.csv(
  pair_audit,
  file.path(OUTPUT_ROOT, "FigS2_purity_ploidy_pair_audit.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    cohort = c(
      "Methods-defined paired colon tumors",
      "Complete matched/random FACETS profile pairs",
      "Excluded for missing random-normal FACETS profile"
    ),
    n = c(length(paired_tumor_ids), nrow(pairs), sum(!has_random_profile)),
    sample = c(
      NA_character_, NA_character_,
      paste(paired_tumor_ids[!has_random_profile], collapse = ";")
    ),
    stringsAsFactors = FALSE
  ),
  file.path(OUTPUT_ROOT, "FigS2_cohort_summary.csv"),
  row.names = FALSE
)

p1 <- ggplot(pairs, aes(matched_purity, unmatched_purity)) +
  geom_point(size = 1.55, color = "black") +
  geom_smooth(
    method = "lm", se = TRUE,
    color = "blue", fill = "lightgray", linewidth = 0.75
  ) +
  ggpubr::stat_cor(method = "pearson", label.x = 0, label.y = 0.70) +
  labs(
    tag = "A",
    x = "Purity\nT+matched N",
    y = "Purity\nT+unmatched N"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.tag = element_text(face = "bold", size = 30, hjust = 0, vjust = 1),
    plot.tag.position = c(0.01, 0.98),
    plot.margin = margin(18, 8, 8, 30)
  )

p2 <- ggplot(pairs, aes(matched_ploidy, unmatched_ploidy)) +
  geom_point(size = 1.55, color = "black") +
  geom_smooth(
    method = "lm", se = TRUE,
    color = "blue", fill = "lightgray", linewidth = 0.75
  ) +
  ggpubr::stat_cor(method = "pearson", label.x = 0, label.y = 4) +
  labs(
    tag = "B",
    x = "Ploidy\nT+matched N",
    y = "Ploidy\nT+unmatched N"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.tag = element_text(face = "bold", size = 30, hjust = 0, vjust = 1),
    plot.tag.position = c(0.01, 0.98),
    plot.margin = margin(18, 8, 8, 30)
  )

all_cnvs <- read_cuimc_segments()
all_cnvs <- all_cnvs[
  suppressWarnings(as.numeric(all_cnvs$chromosome)) %in% 1:22,
]
cn_10mb <- bin_copy_number_segments(all_cnvs, window = 1e7)
correlations <- cor(cn_10mb, use = "pairwise.complete.obs")
cn_complete <- complete_ids[
  complete_ids %in% rownames(correlations) &
    paste0(complete_ids, ".random.match") %in% colnames(correlations)
]
cn_random_names <- paste0(cn_complete, ".random.match")

# Intratumor: each tumor's matched-normal profile versus the same tumor run
# with a random unmatched normal. Intertumor: that random-normal result versus
# each *different* tumor's matched-normal result. This implements the Methods
# comparison without including unrelated FACETS profiles or random-vs-random
# comparisons from the unrestricted nested loop in archived workflow Script 10.
paired_values <- vapply(seq_along(cn_complete), function(index) {
  correlations[cn_complete[index], cn_random_names[index]]
}, numeric(1))
nonpaired_values <- unlist(lapply(seq_along(cn_complete), function(index) {
  other_tumors <- cn_complete[-index]
  correlations[other_tumors, cn_random_names[index]]
}), use.names = FALSE)

intratumor_label <- paste(
  "Intratumor correlations",
  "(between T+matched N",
  "and same T+unmatched N)",
  sep = "\n"
)
intertumor_label <- paste(
  "Intertumor correlations",
  "(between different T)",
  sep = "\n"
)
raw_correlation <- c(nonpaired_values, paired_values)
source_group <- factor(
  c(
    rep(intertumor_label, length(nonpaired_values)),
    rep(intratumor_label, length(paired_values))
  ),
  levels = c(intratumor_label, intertumor_label)
)

# The paper-generating script adds N(0, 0.1) display jitter without recording a
# seed. Fix the seed so this display operation is reproducible; the statistical
# tests and exported raw correlations remain unjittered.
set.seed(1234567)
correlation_data <- data.frame(
  Correlation = raw_correlation + rnorm(length(raw_correlation), 0, 0.1),
  Raw_correlation = raw_correlation,
  Group = source_group
) %>% filter(is.finite(Correlation), is.finite(Raw_correlation))

purity_complete <- complete.cases(pairs[c("matched_purity", "unmatched_purity")])
ploidy_complete <- complete.cases(pairs[c("matched_ploidy", "unmatched_ploidy")])
purity_test <- cor.test(
  pairs$matched_purity[purity_complete], pairs$unmatched_purity[purity_complete],
  method = "pearson"
)
ploidy_test <- cor.test(
  pairs$matched_ploidy[ploidy_complete], pairs$unmatched_ploidy[ploidy_complete],
  method = "pearson"
)
cnv_test <- wilcox.test(nonpaired_values, paired_values, exact = FALSE)
write.csv(
  data.frame(
    comparison = c("Purity", "Ploidy", "CNV profile correlation"),
    n = c(sum(purity_complete), sum(ploidy_complete), length(paired_values)),
    comparison_values = c(
      NA_integer_, NA_integer_, length(nonpaired_values)
    ),
    statistic = c(
      unname(purity_test$estimate),
      unname(ploidy_test$estimate),
      unname(cnv_test$statistic)
    ),
    p_value = c(purity_test$p.value, ploidy_test$p.value, cnv_test$p.value),
    test = c("Pearson correlation", "Pearson correlation", "Wilcoxon rank-sum"),
    stringsAsFactors = FALSE
  ),
  file.path(OUTPUT_ROOT, "FigS2_statistics.csv"),
  row.names = FALSE
)

paper_colors <- c(
  intratumor_label = "#4DD0D5",
  intertumor_label = "#FF9A92"
)
names(paper_colors) <- c(intratumor_label, intertumor_label)
p3 <- ggplot(correlation_data, aes(Correlation, fill = Group, color = Group)) +
  geom_histogram(
    aes(y = after_stat(density)),
    breaks = seq(-1, 1, 0.05),
    alpha = 0.60, position = "identity", linewidth = 0.25
  ) +
  scale_fill_manual(values = paper_colors) +
  scale_color_manual(values = paper_colors) +
  labs(
    tag = "C",
    x = "Pearson's r correlation coefficient",
    y = "density",
    fill = NULL,
    color = NULL
  ) +
  guides(
    fill = guide_legend(override.aes = list(alpha = 0.9)),
    color = "none"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.08, 0.97),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 9.5),
    legend.key.width = grid::unit(0.38, "cm"),
    legend.key.height = grid::unit(0.55, "cm"),
    plot.tag = element_text(face = "bold", size = 30, hjust = 0, vjust = 1),
    plot.tag.position = c(0.01, 0.98),
    plot.margin = margin(22, 10, 10, 20)
  )

combined <- gridExtra::arrangeGrob(
  p1, p2, p3,
  layout_matrix = rbind(c(1, 2), c(3, 3)),
  heights = c(0.92, 1.08)
)
save_gg(combined, "FigS2_CNV_benchmark.png", 10, 8.5)

show_png(file.path(OUTPUT_ROOT, "FigS2_CNV_benchmark.png"))
} else {
  message("Skipped Figure S2: RUN_SUPPLEMENTARY is FALSE")
}

display_cell_outputs(c("FigS2_CNV_benchmark.png"))
