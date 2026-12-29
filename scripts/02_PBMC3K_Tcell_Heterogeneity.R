
# ----- T-cell Heterogeneity in PBMC 3K -----
# ----- Asal Rabiee -----

# ----- Part 1: Quality Control Assessment -----

# 1) Preparing the environment
# Set the working directory to the project root.
# All file paths are relative to this directory.
getwd()

# Loading required packages
library(Seurat)
library(ggplot2)

# Checking whether the saved object exists
file.exists("results/pbmc3k_annotated.rds")

# Loading the previously annotated Seurat object
pbmc <- readRDS(
  "results/pbmc3k_annotated.rds"
)

# Setting the active assay
DefaultAssay(pbmc) <- "RNA"

# Setting the original cluster identities
Idents(pbmc) <- "seurat_clusters"

# Creating a directory for independent research results
dir.create(
  "Tcell_Heterogeneity",
  showWarnings = FALSE
)

dir.create(
  "Tcell_Heterogeneity/results",
  showWarnings = FALSE
)



# 2) Inspecting the restored Seurat object
# Displaying the Seurat object
pbmc

# Checking the dimensions
dim(pbmc)

# Examining metadata
head(pbmc[[]])

# Checking available metadata columns
colnames(pbmc[[]])

# Checking available dimensionality reductions
Reductions(pbmc)

# Checking the original cluster assignments
table(Idents(pbmc))

# Checking the proposed cell type annotations
table(pbmc$proposed_celltype)



# 3) Extracting QC metadata
# Selecting relevant metadata columns
qc_metadata <- pbmc[[]][, c(
  "seurat_clusters",
  "proposed_celltype",
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt"
)]

# Examining the extracted metadata
head(qc_metadata)

# Checking the dimensions
dim(qc_metadata)

# Checking for missing values
colSums(is.na(qc_metadata))

# Extracting QC metadata for clusters 0 and 2
qc_tcells <- subset(
  qc_metadata,
  seurat_clusters %in% c("0", "2")
)

# Examining the extracted data
head(qc_tcells)

# Checking the dimensions
dim(qc_tcells)

# Checking the number of cells per cluster
table(qc_tcells$seurat_clusters)

# Removing unused factor levels
qc_tcells$seurat_clusters <- droplevels(
  qc_tcells$seurat_clusters
)

# Checking the retained cluster levels
levels(qc_tcells$seurat_clusters)

# Checking the updated cell counts
table(qc_tcells$seurat_clusters)



# 4) Descriptive statistical analysis
# Loading packages for data manipulation
library(dplyr)
library(tidyr)

# Converting QC metadata to long format
qc_long <- qc_metadata |>
  tibble::rownames_to_column(var = "cell_id") |>
  pivot_longer(
    cols = c(
      nCount_RNA,
      nFeature_RNA,
      percent.mt
    ),
    names_to = "metric",
    values_to = "value"
  )

# Examining the transformed data
head(qc_long)

# Checking the dimensions
dim(qc_long)

# Checking the number of observations per metric
table(qc_long$metric)

# Calculating descriptive statistics for each cluster
qc_summary <- qc_long |>
  group_by(seurat_clusters, metric) |>
  summarise(
    n_cells = n(),
    mean = mean(value),
    median = median(value),
    sd = sd(value),
    Q1 = quantile(value, 0.25),
    Q3 = quantile(value, 0.75),
    IQR = IQR(value),
    min = min(value),
    max = max(value),
    .groups = "drop"
  )

# Displaying the summary table
print(qc_summary, n = Inf, width = Inf)

# Checking the dimensions
dim(qc_summary)

# Extracting descriptive statistics for target clusters
qc_summary_tcells <- qc_summary |>
  filter(seurat_clusters %in% c("0", "2")) |>
  arrange(metric, seurat_clusters)

# Displaying the target cluster summary
print(
  qc_summary_tcells,
  n = Inf,
  width = Inf
)

# Checking the dimensions
dim(qc_summary_tcells)



# 5) QC visualization
# Extracting long-format data for target clusters
qc_long_tcells <- qc_long |>
  filter(seurat_clusters %in% c("0", "2")) |>
  mutate(
    seurat_clusters = droplevels(seurat_clusters)
  )

# Checking the dimensions
dim(qc_long_tcells)

# Checking the number of observations
table(
  qc_long_tcells$seurat_clusters,
  qc_long_tcells$metric
)

# Defining consistent colors for target clusters
cluster_colors <- c(
  "0" = "#7B61C9",
  "2" = "#009E9A"
)

# Defining readable QC metric labels
qc_metric_labels <- c(
  "nCount_RNA" = "Total UMI counts",
  "nFeature_RNA" = "Detected genes",
  "percent.mt" = "Mitochondrial RNA (%)"
)

# Visualizing QC metrics across all clusters
p_qc_all <- VlnPlot(
  pbmc,
  features = c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt"
  ),
  group.by = "seurat_clusters",
  pt.size = 0,
  ncol = 3
)

# Displaying the plot
print(p_qc_all)

# Generating combined violin and box plots
p_qc_tcells <- ggplot(
  qc_long_tcells,
  aes(
    x = seurat_clusters,
    y = value,
    fill = seurat_clusters
  )
) +
  geom_violin(
    trim = TRUE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    outlier.shape = NA
  ) +
  facet_wrap(
    ~ metric,
    scales = "free_y",
    labeller = as_labeller(qc_metric_labels),
    nrow = 1
  ) +
  scale_fill_manual(
    values = cluster_colors
  ) +
  labs(
    title = "Comparison of QC Metrics Between Clusters 0 and 2",
    x = "Cluster",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

# Displaying the plot
print(p_qc_tcells)

# Saving descriptive statistics
write.csv(
  qc_summary,
  "Tcell_Heterogeneity/results/QC_summary_all_clusters.csv",
  row.names = FALSE
)

write.csv(
  qc_summary_tcells,
  "Tcell_Heterogeneity/results/QC_summary_clusters_0_2.csv",
  row.names = FALSE
)

# Saving the QC plot for all clusters
ggsave(
  filename = "Tcell_Heterogeneity/results/QC_all_clusters.png",
  plot = p_qc_all,
  width = 14,
  height = 5,
  dpi = 300,
  bg = "white"
)

# Saving the QC comparison plot
ggsave(
  filename = "Tcell_Heterogeneity/results/QC_clusters_0_2.png",
  plot = p_qc_tcells,
  width = 12,
  height = 5,
  dpi = 300,
  bg = "white"
)



# 6) QC distribution and correlation analysis
# Generating density plots for QC metrics
p_qc_density <- ggplot(
  qc_long_tcells,
  aes(
    x = value,
    fill = seurat_clusters,
    color = seurat_clusters
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 0.8,
    trim = TRUE
  ) +
  facet_wrap(
    ~ metric,
    scales = "free",
    labeller = as_labeller(qc_metric_labels),
    nrow = 1
  ) +
  scale_fill_manual(values = cluster_colors) +
  scale_color_manual(values = cluster_colors) +
  labs(
    title = "Distribution of QC Metrics in Clusters 0 and 2",
    x = NULL,
    y = "Density",
    fill = "Cluster",
    color = "Cluster"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(face = "bold")
  )

print(p_qc_density)

# Defining QC variables
qc_variables <- c(
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt"
)

# Extracting QC data for cluster 0
qc_cluster0 <- qc_tcells |>
  filter(seurat_clusters == "0") |>
  select(all_of(qc_variables))

# Extracting QC data for cluster 2
qc_cluster2 <- qc_tcells |>
  filter(seurat_clusters == "2") |>
  select(all_of(qc_variables))

# Calculating Spearman correlation matrices
cor_cluster0 <- cor(
  qc_cluster0,
  method = "spearman"
)

cor_cluster2 <- cor(
  qc_cluster2,
  method = "spearman"
)

# Displaying correlation matrices
round(cor_cluster0, 3)
round(cor_cluster2, 3)

# Comparing Pearson and Spearman correlations
qc_correlation_summary <- qc_tcells |>
  group_by(seurat_clusters) |>
  summarise(
    n_cells = n(),
    pearson_r = cor(
      nCount_RNA,
      nFeature_RNA,
      method = "pearson"
    ),
    spearman_rho = cor(
      nCount_RNA,
      nFeature_RNA,
      method = "spearman"
    ),
    .groups = "drop"
  )

print(qc_correlation_summary)

# Visualizing the relationship between UMI counts
# and detected genes
p_qc_scatter <- ggplot(
  qc_tcells,
  aes(
    x = nCount_RNA,
    y = nFeature_RNA,
    color = seurat_clusters
  )
) +
  geom_point(
    alpha = 0.35,
    size = 1.5
  ) +
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    linewidth = 1.2
  ) +
  scale_color_manual(
    values = cluster_colors
  ) +
  labs(
    title = "Relationship Between UMI Counts and Detected Genes",
    x = "Total UMI counts",
    y = "Number of detected genes",
    color = "Cluster"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

print(p_qc_scatter)

# Saving density plots
ggsave(
  filename = "Tcell_Heterogeneity/results/QC_density_clusters_0_2.png",
  plot = p_qc_density,
  width = 12,
  height = 5,
  dpi = 300,
  bg = "white"
)

# Saving scatter plot
ggsave(
  filename = "Tcell_Heterogeneity/results/QC_UMI_vs_detected_genes.png",
  plot = p_qc_scatter,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Saving correlation matrices
write.csv(
  cor_cluster0,
  "Tcell_Heterogeneity/results/QC_correlation_cluster0.csv"
)

write.csv(
  cor_cluster2,
  "Tcell_Heterogeneity/results/QC_correlation_cluster2.csv"
)

# Saving correlation summary
write.csv(
  qc_correlation_summary,
  "Tcell_Heterogeneity/results/QC_correlation_summary.csv",
  row.names = FALSE
)



# 7) UMI-adjusted comparison of detected genes
# Defining UMI bin width
bin_width <- 500

# Defining UMI bin boundaries
umi_breaks <- seq(
  from = floor(
    min(qc_tcells$nCount_RNA) / bin_width
  ) * bin_width,
  to = ceiling(
    max(qc_tcells$nCount_RNA) / bin_width
  ) * bin_width,
  by = bin_width
)

# Displaying bin boundaries
umi_breaks

# Assigning cells to UMI bins
qc_tcells_binned <- qc_tcells |>
  mutate(
    umi_bin = cut(
      nCount_RNA,
      breaks = umi_breaks,
      include.lowest = TRUE,
      right = FALSE
    )
  )

# Examining the binned data
head(qc_tcells_binned)

# Checking cell counts per bin and cluster
table(
  qc_tcells_binned$umi_bin,
  qc_tcells_binned$seurat_clusters
)

# Summarizing detected genes within each UMI bin
qc_bin_summary <- qc_tcells_binned |>
  group_by(umi_bin, seurat_clusters) |>
  summarise(
    n_cells = n(),
    median_umi = median(nCount_RNA),
    median_genes = median(nFeature_RNA),
    mean_genes = mean(nFeature_RNA),
    Q1_genes = quantile(nFeature_RNA, 0.25),
    Q3_genes = quantile(nFeature_RNA, 0.75),
    IQR_genes = IQR(nFeature_RNA),
    .groups = "drop"
  )

# Displaying the summary
print(
  qc_bin_summary,
  n = Inf,
  width = Inf
)

# Reshaping the summary for direct comparison
qc_bin_comparison <- qc_bin_summary |>
  select(
    umi_bin,
    seurat_clusters,
    n_cells,
    median_umi,
    median_genes
  ) |>
  pivot_wider(
    names_from = seurat_clusters,
    values_from = c(
      n_cells,
      median_umi,
      median_genes
    ),
    names_glue = "{.value}_cluster{seurat_clusters}"
  ) |>
  mutate(
    umi_difference =
      median_umi_cluster2 - median_umi_cluster0,
    
    gene_difference =
      median_genes_cluster2 - median_genes_cluster0,
    
    gene_difference_pct =
      100 * gene_difference / median_genes_cluster0
  )

print(
  qc_bin_comparison,
  n = Inf,
  width = Inf
)

# Defining minimum cell count per cluster
min_cells_per_bin <- 20

# Retaining bins with sufficient representation
qc_bin_comparison_valid <- qc_bin_comparison |>
  filter(
    n_cells_cluster0 >= min_cells_per_bin,
    n_cells_cluster2 >= min_cells_per_bin
  )

# Displaying retained bins
print(
  qc_bin_comparison_valid,
  n = Inf,
  width = Inf
)

# Checking the number of retained bins
nrow(qc_bin_comparison_valid)

# Selecting cells from retained UMI bins
qc_binned_valid <- qc_tcells_binned |>
  filter(
    umi_bin %in% qc_bin_comparison_valid$umi_bin
  ) |>
  mutate(
    umi_bin = droplevels(umi_bin)
  )

# Comparing detected genes within UMI bins
p_qc_binned <- ggplot(
  qc_binned_valid,
  aes(
    x = umi_bin,
    y = nFeature_RNA,
    fill = seurat_clusters
  )
) +
  geom_boxplot(
    width = 0.65,
    alpha = 0.7,
    outlier.alpha = 0.3,
    position = position_dodge(width = 0.75)
  ) +
  scale_fill_manual(
    values = cluster_colors
  ) +
  labs(
    title = "Detected Genes Within Comparable UMI Ranges",
    x = "Total UMI count interval",
    y = "Number of detected genes",
    fill = "Cluster"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

print(p_qc_binned)

# Saving the complete UMI-bin summary
write.csv(
  qc_bin_summary,
  "Tcell_Heterogeneity/results/QC_UMI_bin_summary.csv",
  row.names = FALSE
)

# Saving the complete bin comparison
write.csv(
  qc_bin_comparison,
  "Tcell_Heterogeneity/results/QC_UMI_bin_comparison.csv",
  row.names = FALSE
)

# Saving the comparison of retained bins
write.csv(
  qc_bin_comparison_valid,
  "Tcell_Heterogeneity/results/QC_UMI_bin_comparison_valid.csv",
  row.names = FALSE
)

# Saving the stratified comparison plot
ggsave(
  filename = "Tcell_Heterogeneity/results/QC_UMI_stratified_comparison.png",
  plot = p_qc_binned,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)




# ----- Part 2: PCA and Clustering Robustness Analysis -----

# 8) Assessing Principal Component Selection
# Checking the number of available PCs
ncol(Embeddings(pbmc, reduction = "pca"))

# Visualizing the first 30 principal components
p_elbow <- ElbowPlot(
  pbmc,
  ndims = 30,
  reduction = "pca"
)

print(p_elbow)

# Defining the number of PCs to evaluate
pc_values <- c(8, 10, 15)

# Creating a table to preserve cluster assignments
pc_assignments <- data.frame(
  cell_id = Cells(pbmc),
  original_cluster = as.character(pbmc$seurat_clusters)
)

# Repeating clustering with different numbers of PCs
for (n_pc in pc_values) {
  
  # Creating a temporary Seurat object
  pbmc_test <- pbmc
  
  # Constructing the nearest-neighbor graph
  pbmc_test <- FindNeighbors(
    pbmc_test,
    reduction = "pca",
    dims = 1:n_pc,
    verbose = FALSE
  )
  
  # Performing clustering at a fixed resolution
  pbmc_test <- FindClusters(
    pbmc_test,
    resolution = 0.5,
    algorithm = 1,
    random.seed = 0,
    verbose = FALSE
  )
  
  # Storing the new cluster assignments
  pc_assignments[[paste0("PC_", n_pc)]] <-
    as.character(
      Idents(pbmc_test)[pc_assignments$cell_id]
    )
}

# Displaying the cluster assignments
head(pc_assignments)

# Checking the dimensions
dim(pc_assignments)

# Comparing original and new cluster assignments

table(
  Original = pc_assignments$original_cluster,
  PC_8 = pc_assignments$PC_8
)

table(
  Original = pc_assignments$original_cluster,
  PC_10 = pc_assignments$PC_10
)

table(
  Original = pc_assignments$original_cluster,
  PC_15 = pc_assignments$PC_15
)

# Saving the elbow plot
ggsave(
  filename = "Tcell_Heterogeneity/results/PCA_ElbowPlot.png",
  plot = p_elbow,
  width = 8,
  height = 5,
  dpi = 300,
  bg = "white"
)

# Saving cluster assignments
write.csv(
  pc_assignments,
  "Tcell_Heterogeneity/results/PCA_sensitivity_assignments.csv",
  row.names = FALSE
)



# 9) Clustering resolution sensitivity analysis
# Defining resolution values
resolution_values <- c(0.3, 0.5, 0.7)

# Preserving original cluster assignments
resolution_assignments <- data.frame(
  cell_id = Cells(pbmc),
  original_cluster = as.character(pbmc$seurat_clusters)
)

# Creating the nearest-neighbor graph using 10 PCs
pbmc_res <- FindNeighbors(
  pbmc,
  reduction = "pca",
  dims = 1:10,
  verbose = FALSE
)

# Repeating clustering with different resolutions
for (res in resolution_values) {
  
  # Performing clustering
  pbmc_test <- FindClusters(
    pbmc_res,
    resolution = res,
    algorithm = 1,
    random.seed = 0,
    verbose = FALSE
  )
  
  # Storing cluster assignments
  resolution_assignments[[paste0("res_", res)]] <-
    as.character(
      Idents(pbmc_test)[resolution_assignments$cell_id]
    )
}

# Examining the results
head(resolution_assignments)

# Checking the dimensions
dim(resolution_assignments)

# Comparing original and new cluster assignments
table(
  Original = resolution_assignments$original_cluster,
  Resolution_0.3 = resolution_assignments[["res_0.3"]]
)

table(
  Original = resolution_assignments$original_cluster,
  Resolution_0.5 = resolution_assignments[["res_0.5"]]
)

table(
  Original = resolution_assignments$original_cluster,
  Resolution_0.7 = resolution_assignments[["res_0.7"]]
)

# Saving resolution sensitivity results
write.csv(
  resolution_assignments,
  "Tcell_Heterogeneity/results/Resolution_sensitivity_assignments.csv",
  row.names = FALSE
)



# 10) Evaluation of cluster stability
# Checking consistent cell ordering
stopifnot(
  identical(
    pc_assignments$cell_id,
    resolution_assignments$cell_id
  )
)

# Defining clustering settings
comparison_settings <- list(
  "PC8_res0.5" = pc_assignments$PC_8,
  "PC10_res0.5" = pc_assignments$PC_10,
  "PC15_res0.5" = pc_assignments$PC_15,
  "PC10_res0.3" = resolution_assignments[["res_0.3"]],
  "PC10_res0.7" = resolution_assignments[["res_0.7"]]
)

# Creating an empty results table
stability_summary <- data.frame()

# Calculating the best-matching Jaccard similarity
for (setting in names(comparison_settings)) {
  
  cluster_table <- table(
    pc_assignments$original_cluster,
    comparison_settings[[setting]]
  )
  
  for (target in c("0", "2")) {
    
    # Number of shared cells
    intersection <- cluster_table[target, ]
    
    # Total number of unique cells
    union <- sum(intersection) +
      colSums(cluster_table) -
      intersection
    
    # Calculating Jaccard similarity
    jaccard <- intersection / union
    
    # Identifying the best-matching cluster
    best_match <- which.max(jaccard)
    
    # Storing results
    stability_summary <- rbind(
      stability_summary,
      data.frame(
        setting = setting,
        original_cluster = target,
        best_matching_cluster = names(jaccard)[best_match],
        jaccard = round(max(jaccard), 3)
      )
    )
  }
}

print(stability_summary)

# Saving cluster stability results
write.csv(
  stability_summary,
  "Tcell_Heterogeneity/results/Cluster_stability_summary.csv",
  row.names = FALSE
)




# ----- Part 3: Knowledge-driven Marker Analysis -----

# 11) Selection of specialized T-cell markers
# Defining T-cell marker groups
tcell_markers_extended <- list(
  
  "T-cell identity" = c(
    "CD3D", "CD3E", "CD3G"
  ),
  
  "CD4-associated" = c(
    "CD4", "IL7R"
  ),
  
  "CD8-associated" = c(
    "CD8A", "CD8B"
  ),
  
  "Naive-associated" = c(
    "CCR7", "SELL", "TCF7", "LEF1", "MAL"
  ),
  
  "Memory-associated" = c(
    "LTB", "S100A4", "AQP3", "IL32"
  ),
  
  "Effector memory" = c(
    "GZMK", "CCL5", "KLRB1"
  ),
  
  "Cytotoxicity" = c(
    "NKG7", "GNLY", "PRF1"
  )
)

# Checking the number of selected markers
length(unlist(tcell_markers_extended))

# Identifying missing marker genes
missing_tcell_markers <- setdiff(
  unlist(tcell_markers_extended),
  rownames(pbmc)
)

print(missing_tcell_markers)

# Retaining available marker genes
tcell_markers_available <- lapply(
  tcell_markers_extended,
  function(x) intersect(x, rownames(pbmc))
)

# Removing empty marker groups, if present
tcell_markers_available <- Filter(
  length,
  tcell_markers_available
)

# Displaying available markers
tcell_markers_available

# Checking marker counts per group
lengths(tcell_markers_available)



# 12) Marker expression and visualization
# Setting the original cluster identities
DefaultAssay(pbmc) <- "RNA"
Idents(pbmc) <- "seurat_clusters"

# Generating a specialized T-cell marker DotPlot
p_tcell_markers <- DotPlot(
  pbmc,
  features = tcell_markers_available,
  assay = "RNA",
  dot.scale = 6,
  cols = c("lightgrey", "blue"),
  scale = TRUE
) +
  RotatedAxis() +
  labs(
    title = "T-cell Identity and Differentiation Markers",
    x = "Marker genes",
    y = "Cluster"
  ) +
  theme(
    strip.text = element_text(size = 9),
    plot.title = element_text(
      size = 14,
      face = "bold"
    )
  )

print(p_tcell_markers)

# Saving the specialized marker DotPlot
ggsave(
  filename = "Tcell_Heterogeneity/results/Tcell_specialized_markers.png",
  plot = p_tcell_markers,
  width = 15,
  height = 6,
  dpi = 300,
  bg = "white"
)



# 13) Quantitative comparison of T-cell markers
# Examining the underlying DotPlot data
head(p_tcell_markers$data)

# Checking the dimensions
dim(p_tcell_markers$data)

# Extracting marker expression in clusters 0 and 2
tcell_marker_data <- p_tcell_markers$data |>
  filter(id %in% c("0", "2")) |>
  select(
    feature.groups,
    features.plot,
    id,
    pct.exp,
    avg.exp,
    avg.exp.scaled
  )

# Displaying the extracted data
print(tcell_marker_data)

# Checking the dimensions
dim(tcell_marker_data)

# Creating a direct comparison table
tcell_marker_comparison <- tcell_marker_data |>
  transmute(
    marker_group = feature.groups,
    gene = features.plot,
    cluster = as.character(id),
    pct_exp = pct.exp,
    mean_exp = avg.exp
  ) |>
  pivot_wider(
    names_from = cluster,
    values_from = c(pct_exp, mean_exp),
    names_glue = "{.value}_cluster{cluster}"
  ) |>
  mutate(
    pct_difference =
      pct_exp_cluster2 - pct_exp_cluster0
  )

# Displaying the comparison table
print(
  tcell_marker_comparison,
  n = Inf,
  width = Inf
)

# Checking the dimensions
dim(tcell_marker_comparison)

# Saving the quantitative marker comparison
write.csv(
  tcell_marker_comparison,
  "Tcell_Heterogeneity/results/Tcell_extended_marker_comparison.csv",
  row.names = FALSE
)



# ----- Part 4: Data-driven Differential Expression Analysis -----

# 14) Differential expression between clusters 0 and 2
# Setting the active assay and cluster identities
DefaultAssay(pbmc) <- "RNA"
Idents(pbmc) <- "seurat_clusters"

# Identifying differentially expressed genes
de_results <- FindMarkers(
  pbmc,
  ident.1 = "2",
  ident.2 = "0",
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0,
  only.pos = FALSE
)

# Examining the results
head(de_results)

# Checking the dimensions
dim(de_results)

# Checking available columns
colnames(de_results)

# Converting gene names into a column
de_table <- de_results |>
  tibble::rownames_to_column(var = "gene")

# Selecting candidate differentially expressed genes
de_selected <- de_table |>
  filter(
    p_val_adj < 0.05,
    abs(avg_log2FC) >= 0.25
  ) |>
  mutate(
    enriched_in = ifelse(
      avg_log2FC > 0,
      "Cluster 2",
      "Cluster 0"
    )
  )

# Checking the number of selected genes
nrow(de_selected)

# Counting genes enriched in each cluster
table(de_selected$enriched_in)

# Selecting top markers of cluster 0
top_cluster0 <- de_selected |>
  filter(enriched_in == "Cluster 0") |>
  arrange(avg_log2FC) |>
  slice_head(n = 15)

# Selecting top markers of cluster 2
top_cluster2 <- de_selected |>
  filter(enriched_in == "Cluster 2") |>
  arrange(desc(avg_log2FC)) |>
  slice_head(n = 15)

# Displaying top markers
print(top_cluster0)
print(top_cluster2)

# Saving complete DE results
write.csv(
  de_table,
  "Tcell_Heterogeneity/results/DE_clusters_2_vs_0.csv",
  row.names = FALSE
)

# Saving selected candidate genes
write.csv(
  de_selected,
  "Tcell_Heterogeneity/results/DE_selected_genes.csv",
  row.names = FALSE
)



# 15) Visualization of differential expression results
# Preparing data for the Volcano Plot
de_plot_data <- de_table |>
  mutate(
    direction = case_when(
      p_val_adj < 0.05 & avg_log2FC <= -0.25 ~ "Cluster 0",
      p_val_adj < 0.05 & avg_log2FC >= 0.25 ~ "Cluster 2",
      TRUE ~ "Other"
    ),
    neg_log10_padj = -log10(
      pmax(p_val_adj, .Machine$double.xmin)
    )
  )

# Selecting representative genes for labeling
label_genes <- c(
  "FHIT", "CD8B", "CCR7", "SELL",
  "S100A4", "ANXA1", "FUT7",
  "TIGIT", "TNFRSF4", "CXCR3", "HOPX"
)

# Generating the Volcano Plot
p_volcano <- ggplot(
  de_plot_data,
  aes(
    x = avg_log2FC,
    y = neg_log10_padj,
    color = direction
  )
) +
  geom_point(
    alpha = 0.65,
    size = 1.8
  ) +
  geom_vline(
    xintercept = c(-0.25, 0.25),
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey50"
  ) +
  ggrepel::geom_text_repel(
    data = subset(
      de_plot_data,
      gene %in% label_genes
    ),
    aes(label = gene),
    size = 3.5,
    color = "black",
    max.overlaps = Inf,
    seed = 42
  ) +
  scale_color_manual(
    values = c(
      "Cluster 0" = "#7B61C9",
      "Cluster 2" = "#009E9A",
      "Other" = "grey80"
    )
  ) +
  labs(
    title = "Differential Expression Between Clusters 2 and 0",
    x = "Log2 Fold Change (Cluster 2 vs. Cluster 0)",
    y = "-Log10 Adjusted P-value",
    color = "Enriched in"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Displaying the Volcano Plot
print(p_volcano)

# Saving the Volcano Plot
ggsave(
  filename = "Tcell_Heterogeneity/results/DE_VolcanoPlot.png",
  plot = p_volcano,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)



# 16) Comparison of knowledge-driven and data-driven findings
# Combining marker expression and DE results
marker_de_comparison <- tcell_marker_comparison |>
  mutate(gene = as.character(gene)) |>
  left_join(
    de_table |>
      select(gene, avg_log2FC, p_val_adj),
    by = "gene"
  ) |>
  mutate(
    DE_status = case_when(
      is.na(p_val_adj) ~ "Not tested",
      p_val_adj < 0.05 & avg_log2FC <= -0.25 ~ "Cluster 0",
      p_val_adj < 0.05 & avg_log2FC >= 0.25 ~ "Cluster 2",
      TRUE ~ "Not selected"
    )
  )

# Selecting relevant columns
marker_de_comparison <- marker_de_comparison |>
  select(
    marker_group,
    gene,
    pct_exp_cluster0,
    pct_exp_cluster2,
    avg_log2FC,
    p_val_adj,
    DE_status
  )

# Displaying the comparison
print(
  marker_de_comparison,
  n = Inf,
  width = Inf
)

# Summarizing results by marker group
table(
  marker_de_comparison$marker_group,
  marker_de_comparison$DE_status
)

# Saving the comparison results
write.csv(
  marker_de_comparison,
  "Tcell_Heterogeneity/results/Marker_DE_comparison.csv",
  row.names = FALSE
)



# ----- Part 5: Gene Signature Analysis -----

# 17) Calculating T-cell differentiation signature scores
# Defining differentiation-associated gene signatures
tcell_signatures <- list(
  "Naive" = c(
    "CCR7", "SELL", "TCF7", "LEF1", "MAL"
  ),
  
  "Memory" = c(
    "LTB", "S100A4", "AQP3", "IL32"
  )
)

# Checking marker availability
setdiff(
  unlist(tcell_signatures),
  rownames(pbmc)
)

# Calculating signature scores
pbmc_scores <- AddModuleScore(
  object = pbmc,
  features = tcell_signatures,
  assay = "RNA",
  name = "Tcell_signature",
  seed = 42
)

# Assigning descriptive score names
pbmc_scores$Naive_score <- pbmc_scores$Tcell_signature1
pbmc_scores$Memory_score <- pbmc_scores$Tcell_signature2

# Examining the calculated scores
head(
  pbmc_scores[[]][, c(
    "seurat_clusters",
    "Naive_score",
    "Memory_score"
  )]
)

# Extracting signature scores for clusters 0 and 2
tcell_scores <- pbmc_scores[[]] |>
  tibble::rownames_to_column(var = "cell_id") |>
  filter(seurat_clusters %in% c("0", "2")) |>
  select(
    cell_id,
    seurat_clusters,
    Naive_score,
    Memory_score
  )

# Examining the extracted data
head(tcell_scores)

# Checking the dimensions
dim(tcell_scores)

# Checking for missing values
colSums(is.na(tcell_scores))

# Calculating descriptive statistics
signature_summary <- tcell_scores |>
  group_by(seurat_clusters) |>
  summarise(
    n_cells = n(),
    mean_naive = mean(Naive_score),
    median_naive = median(Naive_score),
    mean_memory = mean(Memory_score),
    median_memory = median(Memory_score),
    .groups = "drop"
  )

# Displaying the summary
print(signature_summary)



# 18) Visualization of signature scores
# Converting signature scores to long format
signature_long <- tcell_scores |>
  pivot_longer(
    cols = c(Naive_score, Memory_score),
    names_to = "signature",
    values_to = "score"
  ) |>
  mutate(
    signature = factor(
      signature,
      levels = c("Naive_score", "Memory_score"),
      labels = c("Naive signature", "Memory signature")
    )
  )

# Generating violin and box plots
p_signature_violin <- ggplot(
  signature_long,
  aes(
    x = seurat_clusters,
    y = score,
    fill = seurat_clusters
  )
) +
  geom_violin(
    trim = TRUE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    outlier.shape = NA
  ) +
  facet_wrap(
    ~ signature,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = cluster_colors
  ) +
  labs(
    title = "T-cell Differentiation Signature Scores",
    x = "Cluster",
    y = "Module score"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(face = "bold")
  )

print(p_signature_violin)

# Visualizing cell-level signature relationships
p_signature_scatter <- ggplot(
  tcell_scores,
  aes(
    x = Naive_score,
    y = Memory_score,
    color = seurat_clusters
  )
) +
  geom_point(
    alpha = 0.5,
    size = 1.8
  ) +
  scale_color_manual(
    values = cluster_colors
  ) +
  labs(
    title = "Cell-level Naive and Memory Signature Scores",
    x = "Naive signature score",
    y = "Memory signature score",
    color = "Cluster"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

print(p_signature_scatter)

# Saving signature scores
write.csv(
  tcell_scores,
  "Tcell_Heterogeneity/results/Tcell_signature_scores.csv",
  row.names = FALSE
)

# Saving descriptive statistics
write.csv(
  signature_summary,
  "Tcell_Heterogeneity/results/Signature_summary.csv",
  row.names = FALSE
)

# Saving the violin plot
ggsave(
  filename = "Tcell_Heterogeneity/results/Signature_violin.png",
  plot = p_signature_violin,
  width = 9,
  height = 5,
  dpi = 300,
  bg = "white"
)

# Saving the scatter plot
ggsave(
  filename = "Tcell_Heterogeneity/results/Signature_scatter.png",
  plot = p_signature_scatter,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)



# ----- Part 6: External Validation -----

# 19) Retrieving the external validation dataset
# Loading required packages
library(DuoClustering2018)
library(SingleCellExperiment)

# Retrieving the dataset
sce_validation <- sce_full_Zhengmix8eq()

# Examining the dataset
sce_validation

# Checking dimensions
dim(sce_validation)

# Examining cell metadata
head(colData(sce_validation))

# Checking metadata column names
colnames(colData(sce_validation))



# 20) Inspection of cell labels and gene identifiers
# Checking available cell types
table(sce_validation$phenoid)

# Examining gene identifiers
head(
  rowData(sce_validation)[, c("id", "symbol")]
)

# Extracting gene symbols
gene_symbols <- as.character(
  rowData(sce_validation)$symbol
)

# Checking missing or empty gene symbols
sum(is.na(gene_symbols) | gene_symbols == "")

# Checking duplicated gene symbols
sum(duplicated(gene_symbols))

# Defining markers for external validation
validation_markers <- unique(
  unlist(tcell_signatures)
)

# Checking marker availability
setdiff(
  validation_markers,
  gene_symbols
)

# Checking the number of matches for each marker
marker_mapping <- data.frame(
  gene = validation_markers,
  n_matches = sapply(
    validation_markers,
    function(gene) {
      sum(gene_symbols == gene, na.rm = TRUE)
    }
  )
)

print(marker_mapping)

# Examining existing QC flags
table(sce_validation$libsize.drop)
table(sce_validation$feature.drop)



# 21) Preparing the external validation dataset
# Extracting the raw count matrix
validation_counts <- SummarizedExperiment::assay(
  sce_validation,
  "counts"
)

# Checking the dimensions
dim(validation_counts)

# Assigning unique gene symbols
rownames(validation_counts) <- make.unique(gene_symbols)

# Checking duplicated feature names
sum(duplicated(rownames(validation_counts)))

# Preparing cell metadata
validation_metadata <- data.frame(
  reference_celltype = sce_validation$phenoid,
  row.names = colnames(sce_validation)
)

# Creating the Seurat object
pbmc_validation <- CreateSeuratObject(
  counts = validation_counts,
  meta.data = validation_metadata,
  project = "Zhengmix8eq",
  min.cells = 0,
  min.features = 0
)

# Displaying the Seurat object
pbmc_validation

# Examining metadata
head(pbmc_validation[[]])

# Checking reference cell type labels
table(pbmc_validation$reference_celltype)

# Checking marker availability
setdiff(
  validation_markers,
  rownames(pbmc_validation)
)



# 22) Quality control assessment
# Checking mitochondrial gene availability
sum(grepl("^MT-", rownames(pbmc_validation)))

# Calculating mitochondrial percentage
pbmc_validation[["percent.mt"]] <- PercentageFeatureSet(
  pbmc_validation,
  pattern = "^MT-"
)

# Extracting QC metadata
validation_qc <- pbmc_validation[[]] |>
  filter(
    reference_celltype %in% c("naive.t", "memory.t")
  )

# Calculating descriptive QC statistics
validation_qc_summary <- validation_qc |>
  group_by(reference_celltype) |>
  summarise(
    n_cells = n(),
    median_UMI = median(nCount_RNA),
    median_genes = median(nFeature_RNA),
    median_mt = median(percent.mt),
    .groups = "drop"
  )

# Displaying QC statistics
print(validation_qc_summary)



# 23) External validation of marker expression
# Normalizing the external dataset
pbmc_validation <- NormalizeData(
  pbmc_validation,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Setting reference cell type identities
DefaultAssay(pbmc_validation) <- "RNA"
Idents(pbmc_validation) <- "reference_celltype"

# Generating a marker DotPlot
p_validation_markers <- DotPlot(
  pbmc_validation,
  features = tcell_signatures,
  idents = c("naive.t", "memory.t"),
  assay = "RNA",
  dot.scale = 7,
  cols = c("lightgrey", "blue"),
  scale = FALSE
) +
  RotatedAxis() +
  labs(
    title = "T-cell Differentiation Markers in Zhengmix8eq",
    x = "Marker genes",
    y = "Reference cell type"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Displaying the DotPlot
print(p_validation_markers)

# Extracting marker expression results
validation_marker_data <- p_validation_markers$data |>
  transmute(
    marker_group = feature.groups,
    gene = features.plot,
    celltype = as.character(id),
    pct_exp = pct.exp,
    mean_exp = avg.exp
  )

# Creating a direct comparison table
validation_marker_comparison <- validation_marker_data |>
  pivot_wider(
    names_from = celltype,
    values_from = c(pct_exp, mean_exp),
    names_glue = "{.value}_{celltype}"
  ) |>
  mutate(
    pct_difference = pct_exp_memory.t - pct_exp_naive.t
  )

# Displaying the results
print(
  validation_marker_comparison,
  n = Inf,
  width = Inf
)

# Saving marker comparison results
write.csv(
  validation_marker_comparison,
  "Tcell_Heterogeneity/results/External_marker_comparison.csv",
  row.names = FALSE
)

# Saving the DotPlot
ggsave(
  filename = "Tcell_Heterogeneity/results/External_marker_DotPlot.png",
  plot = p_validation_markers,
  width = 10,
  height = 4,
  dpi = 300,
  bg = "white"
)



# 24) External validation of gene signature scores
# Calculating signature scores
pbmc_validation <- AddModuleScore(
  object = pbmc_validation,
  features = tcell_signatures,
  assay = "RNA",
  name = "Tcell_signature",
  seed = 42
)

# Assigning descriptive score names
pbmc_validation$Naive_score <-
  pbmc_validation$Tcell_signature1

pbmc_validation$Memory_score <-
  pbmc_validation$Tcell_signature2

# Extracting scores for reference populations
validation_scores <- pbmc_validation[[]] |>
  tibble::rownames_to_column(var = "cell_id") |>
  filter(
    reference_celltype %in% c("naive.t", "memory.t")
  ) |>
  select(
    cell_id,
    reference_celltype,
    Naive_score,
    Memory_score
  )

# Checking dimensions and missing values
dim(validation_scores)
colSums(is.na(validation_scores))

# Calculating descriptive statistics
validation_signature_summary <- validation_scores |>
  group_by(reference_celltype) |>
  summarise(
    n_cells = n(),
    mean_naive = mean(Naive_score),
    median_naive = median(Naive_score),
    mean_memory = mean(Memory_score),
    median_memory = median(Memory_score),
    .groups = "drop"
  )

# Displaying the summary
print(validation_signature_summary)

# Converting signature scores to long format
validation_signature_long <- validation_scores |>
  pivot_longer(
    cols = c(Naive_score, Memory_score),
    names_to = "signature",
    values_to = "score"
  ) |>
  mutate(
    signature = factor(
      signature,
      levels = c("Naive_score", "Memory_score"),
      labels = c("Naive signature", "Memory signature")
    )
  )

# Generating violin and box plots
p_validation_signature <- ggplot(
  validation_signature_long,
  aes(
    x = reference_celltype,
    y = score,
    fill = reference_celltype
  )
) +
  geom_violin(
    trim = TRUE,
    alpha = 0.6
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    outlier.shape = NA
  ) +
  facet_wrap(
    ~ signature,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "naive.t" = "#7B61C9",
      "memory.t" = "#009E9A"
    )
  ) +
  scale_x_discrete(
    limits = c("naive.t", "memory.t"),
    labels = c(
      "naive.t" = "Naive T",
      "memory.t" = "Memory T"
    )
  ) +
  labs(
    title = "T-cell Signature Scores in Zhengmix8eq",
    x = "Reference cell type",
    y = "Module score"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(face = "bold")
  )

print(p_validation_signature)

# Saving cell-level signature scores
write.csv(
  validation_scores,
  "Tcell_Heterogeneity/results/External_signature_scores.csv",
  row.names = FALSE
)

# Saving signature summary
write.csv(
  validation_signature_summary,
  "Tcell_Heterogeneity/results/External_signature_summary.csv",
  row.names = FALSE
)

# Saving the signature plot
ggsave(
  filename = "Tcell_Heterogeneity/results/External_signature_violin.png",
  plot = p_validation_signature,
  width = 9,
  height = 5,
  dpi = 300,
  bg = "white"
)



# 25) Cross-dataset consistency assessment
# Extracting PBMC3K marker results
pbmc_marker_summary <- tcell_marker_comparison |>
  filter(gene %in% validation_markers) |>
  transmute(
    gene = as.character(gene),
    pbmc_pct_difference = pct_difference,
    pbmc_mean_difference =
      mean_exp_cluster2 - mean_exp_cluster0
  )

# Extracting external dataset marker results
external_marker_summary <- validation_marker_comparison |>
  transmute(
    gene = as.character(gene),
    marker_group,
    external_pct_difference = pct_difference,
    external_mean_difference =
      mean_exp_memory.t - mean_exp_naive.t
  )

# Combining results from both datasets
cross_dataset_comparison <- inner_join(
  pbmc_marker_summary,
  external_marker_summary,
  by = "gene"
) |>
  mutate(
    pct_direction_agreement =
      sign(pbmc_pct_difference) ==
      sign(external_pct_difference),
    
    mean_direction_agreement =
      sign(pbmc_mean_difference) ==
      sign(external_mean_difference)
  )

# Checking dimensions
dim(cross_dataset_comparison)

# Displaying the comparison
print(
  cross_dataset_comparison,
  n = Inf,
  width = Inf
)

# Summarizing directional agreement
table(cross_dataset_comparison$pct_direction_agreement)
table(cross_dataset_comparison$mean_direction_agreement)

# Saving comparison results
write.csv(
  cross_dataset_comparison,
  "Tcell_Heterogeneity/results/Cross_dataset_marker_comparison.csv",
  row.names = FALSE
)

# Preparing data for cross-dataset visualization
cross_dataset_long <- cross_dataset_comparison |>
  select(
    gene,
    pbmc_pct_difference,
    external_pct_difference
  ) |>
  pivot_longer(
    cols = c(
      pbmc_pct_difference,
      external_pct_difference
    ),
    names_to = "dataset",
    values_to = "pct_difference"
  ) |>
  mutate(
    dataset = recode(
      dataset,
      "pbmc_pct_difference" = "PBMC3K",
      "external_pct_difference" = "Zhengmix8eq"
    ),
    gene = factor(
      gene,
      levels = rev(validation_markers)
    )
  )

# Generating a cross-dataset comparison plot
p_cross_dataset <- ggplot(
  cross_dataset_long,
  aes(
    x = gene,
    y = pct_difference,
    fill = dataset
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_hline(
    yintercept = 0,
    color = "black"
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "PBMC3K" = "#7B61C9",
      "Zhengmix8eq" = "#E6A23C"
    )
  ) +
  labs(
    title = "Cross-dataset Consistency of T-cell Markers",
    subtitle = "Memory-like versus naive-like populations",
    x = "Marker gene",
    y = "Difference in detection (percentage points)",
    fill = "Dataset"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p_cross_dataset)

# Saving the final comparison plot
ggsave(
  filename = "Tcell_Heterogeneity/results/Cross_dataset_marker_comparison.png",
  plot = p_cross_dataset,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)



# Reporting software and package versions
sessionInfo()

writeLines(
  capture.output(sessionInfo()),
  "Tcell_Heterogeneity/results/sessionInfo.txt"
)

