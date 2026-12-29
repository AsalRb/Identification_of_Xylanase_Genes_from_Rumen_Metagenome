
# ----- PBMC3K Preprocessing and Annotation -----
# ----- Asal Rabiee -----

# ----- Part 1: PBMC 3K Preprocessing and Clustering -----
# 1) Preparing data
# Set the working directory to the project root.
# All file paths are relative to this directory.
getwd()

# Loading required packages
library(Seurat)
library(ggplot2)

# Reading the dataset
data_dir <- "filtered_gene_bc_matrices/hg19"
pbmc.data <- Read10X(data.dir = data_dir)

# Creating Seurat object
pbmc <- CreateSeuratObject(
  counts = pbmc.data,
  project = "pbmc3k",
  min.cells = 3,
  min.features = 200
)

pbmc



# 2) Quality Control
# Calculating mitochondrial percentage
pbmc[["percent.mt"]] <- PercentageFeatureSet(
  pbmc,
  pattern = "^MT-"
)

# Examining the first five cells
head(pbmc[[]], 5)

# Visualizing QC metrics
VlnPlot(
  pbmc,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3
)



# 3) Filtering low-quality cells
# Number of cells before filtering
ncol(pbmc)

# Applying QC filters
pbmc <- subset(
  pbmc,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 2500 &
    percent.mt < 5
)

# Number of cells after filtering
ncol(pbmc)

# Displaying filtered Seurat object
pbmc



# 4) Normalization
pbmc <- NormalizeData(
  pbmc,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

pbmc



# 5) Identifying highly variable features
pbmc <- FindVariableFeatures(
  pbmc,
  selection.method = "vst",
  nfeatures = 2000
)

# Checking the number of variable features
length(VariableFeatures(pbmc))

# Displaying the top 10 variable genes
head(VariableFeatures(pbmc), 10)

# Visualizing variable features
VariableFeaturePlot(pbmc)



# 6) Scaling the data
all.genes <- rownames(pbmc)

pbmc <- ScaleData(
  pbmc,
  features = all.genes
)

pbmc



# 7) Principal Component Analysis (PCA)
pbmc <- RunPCA(
  pbmc,
  features = VariableFeatures(object = pbmc)
)

# Displaying PCA results
print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)

# Visualizing PCA
DimPlot(
  pbmc,
  reduction = "pca"
)

# Determining the number of PCs
ElbowPlot(pbmc)



# 8) Clustering
# Constructing the nearest-neighbor graph
pbmc <- FindNeighbors(
  pbmc,
  dims = 1:10
)

# Identifying cell clusters
pbmc <- FindClusters(
  pbmc,
  resolution = 0.5
)

# Displaying the number of cells in each cluster
table(Idents(pbmc))

# Displaying the number of identified clusters
length(levels(Idents(pbmc)))



# 9) UMAP visualization
set.seed(42)

pbmc <- RunUMAP(
  pbmc,
  dims = 1:10
)

# Visualizing identified clusters
DimPlot(
  pbmc,
  reduction = "umap",
  label = TRUE
)



# 10) Saving analysis results
dir.create(
  "results",
  showWarnings = FALSE
)

saveRDS(
  pbmc,
  file = "results/pbmc3k_analysis.rds"
)

# Saving UMAP plot
p_umap <- DimPlot(
  pbmc,
  reduction = "umap",
  label = TRUE
)

ggsave(
  filename = "results/UMAP_clusters.png",
  plot = p_umap,
  width = 8,
  height = 6,
  dpi = 300
)









# ----- Part 2: Marker-based Cell Type Annotation -----

# Loading required packages (if starting a new R session)
# library(Seurat)
# library(ggplot2)

# Loading the previously saved Seurat object (if needed)
# Ensure the working directory is the project root before loading.
# pbmc <- readRDS(
#   "results/pbmc3k_analysis.rds"
# )

# Setting the active assay and cluster identities
DefaultAssay(pbmc) <- "RNA"
Idents(pbmc) <- "seurat_clusters"

# Initial DotPlot
# Defining marker genes for the initial DotPlot
features <- c(
  "LYZ",
  "CCL5",
  "IL32",
  "PTPRCAP",
  "FCGR3A",
  "PF4"
)

# Checking whether the selected genes exist
setdiff(features, rownames(pbmc))

# Generating the DotPlot
DotPlot(pbmc, features = features) +
  RotatedAxis()


# 11) Selecting known marker genes
# Defining known marker genes for PBMC cell types
markers <- list(
  "T cells" = c("CD3D", "CD3E", "TRAC"),
  
  "Naive-like T cells" = c("CCR7", "SELL", "TCF7"),
  
  "Memory-like T cells" = c("IL7R", "LTB"),
  
  "CD8 T cells" = c("CD8A", "CD8B"),
  
  "B cells" = c("MS4A1", "CD79A", "CD79B"),
  
  "NK cells" = c("NKG7", "GNLY", "KLRD1"),
  
  "CD14+ Monocytes" = c(
    "CD14", "LYZ", "S100A8", "S100A9"
  ),
  
  "FCGR3A+ Monocytes" = c(
    "FCGR3A", "MS4A7", "LST1"
  ),
  
  "Dendritic cells" = c(
    "FCER1A", "CD1C", "CST3"
  ),
  
  "Platelets" = c("PPBP", "PF4")
)

# Checking the number of selected marker genes
length(unlist(markers))

# Checking whether all marker genes exist
setdiff(unlist(markers), rownames(pbmc))

# Checking for alternative TRAC gene names
grep("TRAC", rownames(pbmc), value = TRUE)



# 12) Filtering available marker genes
# Retaining only marker genes present in the dataset
markers_present <- lapply(
  markers,
  function(x) intersect(x, rownames(pbmc))
)

# Checking the filtered marker list
markers_present

# Checking the number of retained marker genes
length(unlist(markers_present))



# 13) Generating the final marker DotPlot
# Shortening marker group names for better readability
names(markers_present) <- c(
  "T cells",
  "Naive-like T",
  "Memory-like T",
  "CD8 T",
  "B cells",
  "NK cells",
  "CD14+ Mono",
  "FCGR3A+ Mono",
  "DCs",
  "Platelets"
)

# Generating the marker-based DotPlot
p_dotplot <- DotPlot(
  pbmc,
  features = markers_present,
  assay = "RNA",
  dot.scale = 6,
  cols = c("lightgrey", "blue"),
  scale = TRUE
) +
  RotatedAxis() +
  labs(
    title = "Marker Gene Expression in PBMC 3K Clusters",
    x = "Marker genes",
    y = "Cluster"
  ) +
  guides(
    colour = guide_colourbar(
      title = "Scaled Average\nExpression"
    )
  ) +
  theme(
    strip.text = element_text(size = 9),
    plot.title = element_text(
      size = 16,
      face = "bold"
    )
  )

# Displaying the DotPlot
print(p_dotplot)

# Saving the marker DotPlot
ggsave(
  filename = "results/Marker_DotPlot.png",
  plot = p_dotplot,
  width = 16,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)



# 14) Assessing annotation uncertainty through quantitative comparison of T-cell markers
# Examining the underlying DotPlot data
head(p_dotplot$data)

# Checking the dimensions of the DotPlot data
dim(p_dotplot$data)

# Checking the available columns
colnames(p_dotplot$data)

# Selecting markers for T-cell subtype comparison
tcell_markers <- c(
  "CD3D", "CD3E",
  "CCR7", "SELL", "TCF7",
  "IL7R", "LTB"
)

# Extracting marker expression in clusters 0 and 2
tcell_comparison <- subset(
  p_dotplot$data,
  id %in% c("0", "2") &
    features.plot %in% tcell_markers
)

# Sorting the results by gene and cluster
tcell_comparison <- tcell_comparison[
  order(
    tcell_comparison$features.plot,
    tcell_comparison$id
  ),
]

# Displaying the sorted results
tcell_comparison

# Checking the dimensions
dim(tcell_comparison)

# Saving the T-cell marker comparison results
write.csv(
  tcell_comparison,
  file = "results/Tcell_marker_comparison.csv",
  row.names = FALSE
)



# 15) Proposing cell type labels
# Defining proposed cell type labels for each cluster
celltype_labels <- c(
  "0" = "Naive-like T cells",
  "1" = "CD14+ Monocytes",
  "2" = "Memory-like T cells",
  "3" = "B cells",
  "4" = "CD8+ T cells",
  "5" = "FCGR3A+ Monocytes",
  "6" = "NK cells",
  "7" = "Dendritic cells",
  "8" = "Platelets"
)

# Displaying the proposed labels
celltype_labels

# Assigning proposed cell type labels to individual cells
pbmc$proposed_celltype <- unname(
  celltype_labels[as.character(pbmc$seurat_clusters)]
)

# Examining the updated metadata
head(pbmc[[]])

# Checking for missing cell type labels
sum(is.na(pbmc$proposed_celltype))

# Checking the number of cells per proposed cell type
table(pbmc$proposed_celltype)

# Comparing original clusters with proposed cell type labels
table(
  pbmc$seurat_clusters,
  pbmc$proposed_celltype
)

# Checking whether original cluster identities are preserved
table(Idents(pbmc))



# 16) Visualizing the proposed cell type annotations
# Generating a UMAP plot with proposed cell type labels
p_annotated_umap <- DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "proposed_celltype",
  label = TRUE,
  repel = TRUE,
  label.size = 3.2
) +
  labs(
    title = "Proposed Cell Type Annotations of PBMC 3K"
  ) +
  theme(
    plot.title = element_text(
      size = 16,
      face = "bold"
    )
  )

# Displaying the annotated UMAP
print(p_annotated_umap)



# 17) Saving annotation results
# Saving the annotated Seurat object
saveRDS(
  pbmc,
  file = "results/pbmc3k_annotated.rds"
)

# Saving the annotated UMAP
ggsave(
  filename = "results/Annotated_UMAP.png",
  plot = p_annotated_umap,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Saving the cluster-to-celltype mapping
cluster_annotation_table <- data.frame(
  cluster = names(celltype_labels),
  proposed_celltype = unname(celltype_labels)
)

cluster_annotation_table

write.csv(
  cluster_annotation_table,
  file = "results/Cluster_annotation_table.csv",
  row.names = FALSE
)

# Saving the number of cells per proposed cell type
celltype_counts <- as.data.frame(
  table(pbmc$proposed_celltype)
)

colnames(celltype_counts) <- c(
  "proposed_celltype",
  "cell_count"
)

celltype_counts

write.csv(
  celltype_counts,
  file = "results/Celltype_counts.csv",
  row.names = FALSE
)



# 18) Reporting software and package versions
sessionInfo()

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)

