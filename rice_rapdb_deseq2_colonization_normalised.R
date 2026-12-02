# RAP-DB rice DESeq2 analysis with microscopy colonization as a covariate
#
# IMPORTANT:
# - DESeq2 size-factor normalization is still performed from the RNA-seq counts.
# - Colonization percentage is added as a continuous model covariate. It is not
#   used as a DESeq2 size factor and counts are not divided by colonization.
# - Because uninoculated controls all have 0% colonization, treatment and
#   colonization may be partly confounded. This script therefore saves both:
#     1. the primary treatment-only model;
#     2. the colonization-adjusted model requested here.
#
# Microscopy source:
# /Volumes/Expansion/Esther/AM_colonization/w7_coneexp2_AM_Scoring_Table.xlsx
#
# Gene list:
# /Volumes/Expansion/Esther/updated_rice_genes_of_interest.csv

library(readr)
library(readxl)
library(dplyr)
library(tidyr)
library(tximport)
library(DESeq2)
library(pheatmap)
library(ggplot2)

base_dir <- "/Volumes/Expansion/Esther"

metadata_file <- file.path(
  base_dir,
  "RNAseq_metadata.csv"
)

colonization_file <- file.path(
  base_dir,
  "AM_colonization",
  "w7_coneexp2_AM_Scoring_Table.xlsx"
)

tx2gene_file <- file.path(
  base_dir,
  "references",
  "rapdb",
  "processed",
  "rice",
  "rapdb_tx2gene.csv"
)

gene_list_file <- file.path(
  base_dir,
  "/Volumes/Expansion/Esther/rice_genelists/updated_chancellor_rice_genes_of_interest.csv"
)

kallisto_dir <- file.path(
  base_dir,
  "results",
  "kallisto_rapdb_split"
)

output_dir <- file.path(
  base_dir,
  "results",
  "DESeq2_rapdb_colonization_adjusted"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ---------------------------------------------------------------------------
# 1. Read metadata
# ---------------------------------------------------------------------------

metadata_rap <- read_csv(
  metadata_file,
  show_col_types = FALSE
) |>
  filter(sample_id != "A9")

required_metadata_columns <- c(
  "sample_id",
  "treatment"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  names(metadata_rap)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "Metadata is missing required columns: ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

if (anyDuplicated(metadata_rap$sample_id)) {
  stop("RNAseq_metadata.csv contains duplicated sample IDs.")
}

# ---------------------------------------------------------------------------
# 2. Calculate microscopy colonization percentage
# ---------------------------------------------------------------------------
#
# The AM Results sheet already reports Total as the percentage of intersections
# containing any fungal structure. Counted == 1 identifies samples that were
# actually scored. Slide corresponds to the RNA-seq sample ID.
#
# For example:
#   Slide = A6
#   Total = 100
# gives colonization_percent = 100.

colonization_raw <- read_excel(
  colonization_file,
  sheet = "AM Results"
)

required_colonization_columns <- c(
  "Condition",
  "Slide",
  "Total",
  "Counted"
)

missing_colonization_columns <- setdiff(
  required_colonization_columns,
  names(colonization_raw)
)

if (length(missing_colonization_columns) > 0) {
  stop(
    "AM Results sheet is missing required columns: ",
    paste(missing_colonization_columns, collapse = ", ")
  )
}

colonization_table <- colonization_raw |>
  transmute(
    condition_letter = as.character(Condition),
    sample_id = trimws(as.character(Slide)),
    colonization_percent = as.numeric(Total),
    counted = as.numeric(Counted)
  ) |>
  filter(
    condition_letter %in% LETTERS[1:8],
    counted == 1,
    !is.na(sample_id),
    sample_id != ""
  ) |>
  distinct(
    sample_id,
    .keep_all = TRUE
  ) |>
  filter(sample_id != "A9")

if (anyDuplicated(colonization_table$sample_id)) {
  stop("Colonization table contains duplicated sample IDs.")
}

write_csv(
  colonization_table,
  file.path(
    output_dir,
    "microscopy_colonization_percent_by_sample.csv"
  )
)

# Join by sample ID rather than by treatment name.
metadata_rap <- metadata_rap |>
  left_join(
    colonization_table |>
      select(
        sample_id,
        colonization_percent
      ),
    by = "sample_id"
  )

missing_colonization <- metadata_rap |>
  filter(is.na(colonization_percent)) |>
  select(sample_id, treatment)

if (nrow(missing_colonization) > 0) {
  write_csv(
    missing_colonization,
    file.path(
      output_dir,
      "samples_missing_colonization.csv"
    )
  )

  stop(
    "Some RNA-seq samples do not have microscopy colonization values. ",
    "See samples_missing_colonization.csv."
  )
}

if (
  any(
    metadata_rap$colonization_percent < 0 |
      metadata_rap$colonization_percent > 100
  )
) {
  stop("Colonization percentages must be between 0 and 100.")
}

# Continuous covariate on a 0-1 scale.
metadata_rap <- metadata_rap |>
  mutate(
    colonization_fraction = colonization_percent / 100,
    colonization_scaled = as.numeric(
      scale(colonization_fraction)
    )
  )

metadata_rap$treatment <- factor(
  metadata_rap$treatment
)

metadata_rap$treatment <- relevel(
  metadata_rap$treatment,
  ref = "none"
)

metadata_rap <- as.data.frame(metadata_rap)
rownames(metadata_rap) <- metadata_rap$sample_id

write_csv(
  tibble::rownames_to_column(
    metadata_rap,
    var = "metadata_rowname"
  ),
  file.path(
    output_dir,
    "RNAseq_metadata_with_colonization.csv"
  )
)

colonization_summary <- metadata_rap |>
  tibble::rownames_to_column("rowname") |>
  group_by(treatment) |>
  summarise(
    n = n(),
    mean_colonization_percent = mean(
      colonization_percent
    ),
    sd_colonization_percent = sd(
      colonization_percent
    ),
    minimum_colonization_percent = min(
      colonization_percent
    ),
    maximum_colonization_percent = max(
      colonization_percent
    ),
    .groups = "drop"
  )

write_csv(
  colonization_summary,
  file.path(
    output_dir,
    "colonization_summary_by_treatment.csv"
  )
)

print(colonization_summary)

# ---------------------------------------------------------------------------
# 3. Read tx2gene and Kallisto files
# ---------------------------------------------------------------------------

tx2gene_rap <- read_csv(
  tx2gene_file,
  show_col_types = FALSE
)

files_rap <- file.path(
  kallisto_dir,
  metadata_rap$sample_id,
  "rice_abundance.tsv"
)

names(files_rap) <- metadata_rap$sample_id

missing_quantification_files <- files_rap[
  !file.exists(files_rap)
]

if (length(missing_quantification_files) > 0) {
  stop(
    "Missing rice_abundance.tsv files:\n",
    paste(
      missing_quantification_files,
      collapse = "\n"
    )
  )
}

files_rap <- files_rap[
  rownames(metadata_rap)
]

if (
  !identical(
    names(files_rap),
    rownames(metadata_rap)
  )
) {
  stop(
    "Kallisto file order does not match metadata order."
  )
}

txi_rap <- tximport(
  files = files_rap,
  type = "none",
  tx2gene = tx2gene_rap,
  txIdCol = "target_id",
  abundanceCol = "tpm",
  countsCol = "est_counts",
  lengthCol = "eff_length",
  countsFromAbundance = "lengthScaledTPM",
  importer = function(x) {
    readr::read_tsv(
      x,
      show_col_types = FALSE,
      progress = FALSE
    )
  }
)

if (
  !identical(
    colnames(txi_rap$counts),
    rownames(metadata_rap)
  )
) {
  stop(
    "tximport columns do not match metadata rows."
  )
}

# ---------------------------------------------------------------------------
# 4. Build primary and colonization-adjusted DESeq2 objects
# ---------------------------------------------------------------------------

# Primary model: original treatment analysis.
dds_primary <- DESeqDataSetFromTximport(
  txi = txi_rap,
  colData = metadata_rap,
  design = ~ treatment
)

keep_rap <- rowSums(
  counts(dds_primary) >= 10
) >= 3

dds_primary <- dds_primary[
  keep_rap,
]

dds_primary <- DESeq(
  dds_primary
)

saveRDS(
  dds_primary,
  file.path(
    output_dir,
    "dds_rapdb_primary_treatment_noA9.rds"
  )
)

# Requested adjusted model.
#
# Colonization is numeric, not a categorical factor. Treating each percentage
# as a factor would consume many degrees of freedom and would not represent a
# continuous colonization gradient.
#
# The treatment coefficient now represents a treatment difference after
# accounting for the linear association with colonization.

dds_colonization <- DESeqDataSetFromTximport(
  txi = txi_rap,
  colData = metadata_rap,
  design = ~ colonization_scaled + treatment
)

dds_colonization <- dds_colonization[
  keep_rap,
]

# Confirm that the model matrix is full rank.
model_matrix <- model.matrix(
  ~ colonization_scaled + treatment,
  data = as.data.frame(
    colData(dds_colonization)
  )
)

if (
  qr(model_matrix)$rank <
    ncol(model_matrix)
) {
  stop(
    "The colonization-adjusted design matrix is not full rank. ",
    "Treatment and colonization are too confounded for this model."
  )
}

dds_colonization <- DESeq(
  dds_colonization
)

saveRDS(
  dds_colonization,
  file.path(
    output_dir,
    "dds_rapdb_colonization_adjusted_noA9.rds"
  )
)

writeLines(
  capture.output(
    {
      cat("Primary model:\n")
      print(design(dds_primary))
      cat("\nColonization-adjusted model:\n")
      print(design(dds_colonization))
      cat("\nAdjusted model coefficient names:\n")
      print(resultsNames(dds_colonization))
      cat("\nModel-matrix rank:\n")
      print(qr(model_matrix)$rank)
      cat("\nModel-matrix columns:\n")
      print(ncol(model_matrix))
      cat("\nColonization by treatment:\n")
      print(colonization_summary)
    }
  ),
  file.path(
    output_dir,
    "model_diagnostics.txt"
  )
)

# ---------------------------------------------------------------------------
# 5. PCA and sample-distance heatmap
# ---------------------------------------------------------------------------

vsd_colonization <- vst(
  dds_colonization,
  blind = FALSE
)

pca_data <- plotPCA(
  vsd_colonization,
  intgroup = c(
    "treatment",
    "colonization_percent"
  ),
  returnData = TRUE
)

percent_variance <- round(
  100 * attr(
    pca_data,
    "percentVar"
  )
)

pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = treatment,
    size = colonization_percent,
    label = name
  )
) +
  geom_point(
    alpha = 0.85
  ) +
  geom_text(
    vjust = -0.8,
    size = 3,
    show.legend = FALSE
  ) +
  labs(
    title = "Rice RNA-seq PCA",
    subtitle = paste(
      "Point size represents microscopy colonization percentage"
    ),
    x = paste0(
      "PC1: ",
      percent_variance[1],
      "% variance"
    ),
    y = paste0(
      "PC2: ",
      percent_variance[2],
      "% variance"
    ),
    color = "Treatment",
    size = "Colonization (%)"
  ) +
  theme_classic()

ggsave(
  file.path(
    output_dir,
    "PCA_colonization_adjusted.png"
  ),
  pca_plot,
  width = 10,
  height = 7,
  dpi = 300
)

sample_dist_rap <- dist(
  t(
    assay(vsd_colonization)
  )
)

sample_annotation <- as.data.frame(
  colData(dds_colonization)[
    ,
    c(
      "treatment",
      "colonization_percent"
    )
  ]
)

pheatmap(
  as.matrix(sample_dist_rap),
  labels_row = colnames(vsd_colonization),
  labels_col = colnames(vsd_colonization),
  annotation_row = sample_annotation,
  annotation_col = sample_annotation,
  filename = file.path(
    output_dir,
    "sample_distance_heatmap_colonization_adjusted.png"
  ),
  width = 11,
  height = 10
)

# ---------------------------------------------------------------------------
# 6. Differential-expression results
# ---------------------------------------------------------------------------

treatments_rap <- setdiff(
  levels(metadata_rap$treatment),
  "none"
)

get_all_contrasts <- function(
  dds_object,
  model_label
) {
  output <- lapply(
    treatments_rap,
    function(trt) {
      result <- results(
        dds_object,
        contrast = c(
          "treatment",
          trt,
          "none"
        ),
        alpha = 0.05
      )

      result <- as.data.frame(result)
      result$Gene_ID <- rownames(result)
      result$treatment <- trt
      result$model <- model_label

      result
    }
  )

  names(output) <- treatments_rap
  output
}

results_primary <- get_all_contrasts(
  dds_primary,
  "primary_treatment_only"
)

results_colonization <- get_all_contrasts(
  dds_colonization,
  "colonization_adjusted"
)

for (trt in treatments_rap) {
  write_csv(
    results_primary[[trt]],
    file.path(
      output_dir,
      paste0(
        trt,
        "_vs_none_primary.csv"
      )
    )
  )

  write_csv(
    results_colonization[[trt]],
    file.path(
      output_dir,
      paste0(
        trt,
        "_vs_none_colonization_adjusted.csv"
      )
    )
  )
}

all_results_primary <- bind_rows(
  results_primary
)

all_results_colonization <- bind_rows(
  results_colonization
)

write_csv(
  all_results_primary,
  file.path(
    output_dir,
    "all_fungi_vs_none_primary_DESeq2_results.csv"
  )
)

write_csv(
  all_results_colonization,
  file.path(
    output_dir,
    "all_fungi_vs_none_colonization_adjusted_DESeq2_results.csv"
  )
)

# Save the colonization coefficient for each rice gene.
colonization_coefficient_name <- grep(
  "^colonization_scaled$",
  resultsNames(dds_colonization),
  value = TRUE
)

if (
  length(
    colonization_coefficient_name
  ) == 1
) {
  colonization_effect <- results(
    dds_colonization,
    name = colonization_coefficient_name,
    alpha = 0.05
  ) |>
    as.data.frame()

  colonization_effect$Gene_ID <- rownames(
    colonization_effect
  )

  write_csv(
    colonization_effect,
    file.path(
      output_dir,
      "rice_gene_association_with_colonization.csv"
    )
  )
}

# ---------------------------------------------------------------------------
# 7. Read updated rice genes of interest
# ---------------------------------------------------------------------------
gene_list_file <- "/Volumes/Expansion/Esther/rice_genelists/updated_chancellor_rice_genes_of_interest.csv"

genes_of_interest <- read_csv(
  gene_list_file,
  show_col_types = FALSE
)

required_gene_columns <- c(
  "Category",
  "Gene_ID",
  "Name"
)

missing_gene_columns <- setdiff(
  required_gene_columns,
  names(genes_of_interest)
)

if (length(missing_gene_columns) > 0) {
  stop(
    "Updated gene list is missing required columns: ",
    paste(missing_gene_columns, collapse = ", ")
  )
}

genes_of_interest <- genes_of_interest |>
  mutate(
    Category = as.character(Category),
    Gene_ID = as.character(Gene_ID),
    Name = as.character(Name)
  ) |>
  distinct(
    Gene_ID,
    .keep_all = TRUE
  )

gene_presence <- genes_of_interest |>
  mutate(
    found_in_quantification =
      Gene_ID %in%
      rownames(txi_rap$counts),
    retained_after_filtering =
      Gene_ID %in%
      rownames(dds_colonization)
  )

write_csv(
  gene_presence,
  file.path(
    output_dir,
    "updated_gene_list_presence_check.csv"
  )
)

missing_from_filtered_dds <- gene_presence |>
  filter(
    !retained_after_filtering
  )

write_csv(
  missing_from_filtered_dds,
  file.path(
    output_dir,
    "updated_gene_list_missing_from_filtered_dds.csv"
  )
)

# ---------------------------------------------------------------------------
# 8. Heatmap: colonization-adjusted log2 fold change versus mock
# ---------------------------------------------------------------------------

plot_data_adjusted <- genes_of_interest |>
  inner_join(
    all_results_colonization,
    by = "Gene_ID"
  ) |>
  mutate(
    significance = case_when(
      is.na(padj) ~ "",
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

write_csv(
  plot_data_adjusted,
  file.path(
    output_dir,
    "updated_rice_genes_colonization_adjusted_results.csv"
  )
)

plot_data_adjusted$treatment <- factor(
  plot_data_adjusted$treatment,
  levels = treatments_rap
)

gene_order <- genes_of_interest |>
  filter(
    Gene_ID %in%
      plot_data_adjusted$Gene_ID
  ) |>
  pull(Name) |>
  unique()

plot_data_adjusted$Name <- factor(
  plot_data_adjusted$Name,
  levels = rev(gene_order)
)

heatmap_limit <- max(
  abs(
    plot_data_adjusted$log2FoldChange
  ),
  na.rm = TRUE
)

if (
  !is.finite(heatmap_limit) ||
    heatmap_limit == 0
) {
  heatmap_limit <- 1
}

heatmap_adjusted <- ggplot(
  plot_data_adjusted,
  aes(
    x = treatment,
    y = Name,
    fill = log2FoldChange
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = significance
    ),
    size = 3
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -heatmap_limit,
      heatmap_limit
    ),
    na.value = "grey85",
    name = "Adjusted\nlog2 fold change"
  ) +
  facet_grid(
    Category ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  labs(
    title = paste(
      "Rice transcriptional responses",
      "adjusted for microscopy colonization"
    ),
    subtitle = paste(
      "DESeq2 treatment effects relative to uninoculated controls;",
      "colonization included as a continuous covariate"
    ),
    x = "Fungal treatment",
    y = NULL
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    strip.text.y = element_text(
      angle = 0
    ),
    panel.spacing.y = grid::unit(
      0.4,
      "lines"
    )
  )

heatmap_adjusted

ggsave(
  filename = file.path(
    output_dir,
    "updated_rice_genes_colonization_adjusted_heatmap.png"
  ),
  plot = heatmap_adjusted,
  width = 12,
  height = max(
    8,
    0.30 * length(gene_order) + 3
  ),
  dpi = 300,
  limitsize = FALSE
)

ggsave(
  filename = file.path(
    output_dir,
    "updated_rice_genes_colonization_adjusted_heatmap.svg"
  ),
  plot = heatmap_adjusted,
  width = 12,
  height = max(
    8,
    0.30 * length(gene_order) + 3
  ),
  limitsize = FALSE
)


# ---------------------------------------------------------------------------
# 9. OsNOPE1 Expression Across Species vs. Mock
# ---------------------------------------------------------------------------

# Replace this with the exact RAP-DB Gene_ID for OsNOPE1.
OsNOPE1_gene_id <- "Os04g0105400"

if (!OsNOPE1_gene_id %in% rownames(vsd_colonization)) {
  stop(
    "OsNOPE1 Gene_ID was not found in the VST object: ",
    OsNOPE1_gene_id
  )
}

OsNOPE1_expression <- tibble(
  sample_id = colnames(vsd_colonization),
  vst_expression = as.numeric(
    assay(vsd_colonization)[
      OsNOPE1_gene_id,
    ]
  )
) |>
  left_join(
    metadata_rap |>
      as.data.frame() |>
      dplyr::select(
        sample_id,
        treatment,
        colonization_percent
      ),
    by = "sample_id"
  )

OsNOPE1_stats <- bind_rows(
  lapply(
    names(results_colonization),
    function(trt) {
      result <- results_colonization[[trt]]
      
      row <- result[
        result$Gene_ID == OsNOPE1_gene_id,
        ,
        drop = FALSE
      ]
      
      if (nrow(row) == 0) {
        return(NULL)
      }
      
      tibble(
        treatment = trt,
        log2FoldChange = row$log2FoldChange,
        padj = row$padj
      )
    }
  )
) |>
  mutate(
    significance = case_when(
      is.na(padj) ~ "NA",
      padj < 0.001 ~ "***",
      padj < 0.01 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

write_csv(
  OsNOPE1_expression,
  file.path(
    output_dir,
    "OsNOPE1_sample_expression.csv"
  )
)

write_csv(
  OsNOPE1_stats,
  file.path(
    output_dir,
    "OsNOPE1_fungi_vs_mock_DESeq2_results.csv"
  )
)

OsNOPE1_expression$treatment <- factor(
  OsNOPE1_expression$treatment,
  levels = levels(metadata_rap$treatment)
)

annotation_positions <- OsNOPE1_expression |>
  group_by(treatment) |>
  summarise(
    y_position = max(
      vst_expression,
      na.rm = TRUE
    ) + 0.35,
    .groups = "drop"
  ) |>
  left_join(
    OsNOPE1_stats |>
      select(
        treatment,
        significance
      ),
    by = "treatment"
  ) |>
  filter(
    treatment != "none"
  )

OsNOPE1_plot <- ggplot(
  OsNOPE1_expression,
  aes(
    x = treatment,
    y = vst_expression
  )
) +
  geom_jitter(
    aes(
      size = colonization_percent
    ),
    width = 0.12,
    alpha = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.45,
    linewidth = 0.6
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.5
  ) +
  geom_text(
    data = annotation_positions,
    aes(
      x = treatment,
      y = y_position,
      label = significance
    ),
    inherit.aes = FALSE,
    size = 4
  ) +
  labs(
    title = "OsNOPE1 expression across AM fungal treatments",
    subtitle = paste(
      "Points show individual samples;",
      "significance is from colonization-adjusted DESeq2 comparisons versus mock"
    ),
    x = NULL,
    y = "VST-normalized OsNOPE1 expression",
    size = "Colonization (%)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

OsNOPE1_plot

ggsave(
  file.path(
    output_dir,
    "OsNOPE1_expression_all_fungi_vs_mock.png"
  ),
  OsNOPE1_plot,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "OsNOPE1_expression_all_fungi_vs_mock.pdf"
  ),
  OsNOPE1_plot,
  width = 10,
  height = 7
)



# ---------------------------------------------------------------------------
# 9. Comparison heatmap: primary versus colonization-adjusted estimates
# ---------------------------------------------------------------------------

comparison_data <- bind_rows(
  all_results_primary,
  all_results_colonization
) |>
  inner_join(
    genes_of_interest,
    by = "Gene_ID"
  )

write_csv(
  comparison_data,
  file.path(
    output_dir,
    "updated_rice_genes_primary_vs_adjusted_results.csv"
  )
)

cat(
  "\nAnalysis completed.\n",
  "Output directory:\n",
  output_dir,
  "\n",
  sep = ""
)


#########################################
# rerun deseq for all other genelists
#########################################

# run NOPE1 graphs
source(
  "/Volumes/Expansion/Esther/scripts/plot_rice_OsNOPE1_colonization_adjusted_pairwise_letters.R"
)

#run NGT1 graphs
source(
  ""
)
