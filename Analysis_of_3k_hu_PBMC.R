library(dplyr)
library(Seurat)
library(patchwork)

#switched from filtered feature to raw feature due to %mt=0
# Downloaded and extracted raw data and used double \\ to signify path
lymph.data <- Read10X(data.dir = "C:\\Users\\Tessa.Goerish\\OneDrive - Bio-Techne Corporation\\Desktop\\BMS690\\part 2\\final\\Targeted_NGSC3_DI_HodgkinsLymphoma_Immunology_filtered_feature_bc_matrix\\raw_feature_bc_matrix")
# Initialize the Seurat object with the raw (non-normalized data).
lymph <- CreateSeuratObject(counts = lymph.data, project = "lymph3k", min.cells = 3, min.features = 200)
lymph

# Lets examine a few genes in the first thirty cells
lymph.data[c("CD3D", "TCL1A", "MS4A1"), 1:30]

# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
lymph[["percent.mt"]] <- PercentageFeatureSet(lymph, pattern = "^MT-")

#first iteration showed all zeros for percent.mt 
# Show QC metrics for the first 5 cells
head(lymph@meta.data, 5)

# Visualize QC metrics as a violin plot
VlnPlot(lymph, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.

plot1 <- FeatureScatter(lymph, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(lymph, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

lymph <- subset(lymph, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

lymph <- NormalizeData(lymph, normalization.method = "LogNormalize", scale.factor = 10000)

lymph <- NormalizeData(lymph)

lymph <- FindVariableFeatures(lymph, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(lymph), 10)
top10
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(lymph)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2

# Scaling the data, shifts expression to mean of 0
all.genes <- rownames(lymph)
lymph <- ScaleData(lymph, features = all.genes)


# list of genes with correlation or anti-correlation
lymph <- RunPCA(lymph, features = VariableFeatures(object = lymph))
# Examine and visualize PCA results a few different ways
print(lymph[["pca"]], dims = 1:5, nfeatures = 5)

# plots to visualize the PCA data
VizDimLoadings(lymph, dims = 1:2, reduction = "pca")
DimPlot(lymph, reduction = "pca") + NoLegend()
DimHeatmap(lymph, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(lymph, dims = 1:15, cells = 500, balanced = TRUE)

# determining dimensionality of the dataset
ElbowPlot(lymph)

# Cell Clustering
lymph <- FindNeighbors(lymph, dims = 1:10)
lymph <- FindClusters(lymph, resolution = 0.5)
# Look at cluster IDs of the first 5 cells
head(Idents(lymph), 5)

# UMAP
lymph <- RunUMAP(lymph, dims = 1:10)
# note that you can set `label = TRUE` or use the LabelClusters function to help label

# individual clusters
DimPlot(lymph, reduction = "umap", label = TRUE)

# find unique genes expressed in each cluster
lymph.markers <- FindAllMarkers(lymph, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
all.markers <- lymph.markers %>%
  group_by(cluster)
write.csv(all.markers, file = "all_markers.csv", row.names = FALSE)

top10 <- lymph.markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)
write.csv(top10, file = "all_clusters_top10_markers.csv", row.names = FALSE)


head(lymph.markers)


# filtering top10 expressed genes
top10 <- lymph.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
# viewing genes based on cluster
top10 %>% filter(cluster == 0)
top10 %>% filter(cluster == 1)
top10 %>% filter(cluster == 2)
top10 %>% filter(cluster == 3)
top10 %>% filter(cluster == 4)
top10 %>% filter(cluster == 5)
top10 %>% filter(cluster == 6)
top10 %>% filter(cluster == 7)
top10 %>% filter(cluster == 8)
top10 %>% filter(cluster == 9)
top10 %>% filter(cluster == 10)
top10 %>% filter(cluster == 11)

top10 <- lymph.markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)
write.csv(top10, file = "all_clusters_top10_markers.csv", row.names = FALSE)

# tSNE
lymph <- RunTSNE(lymph, dims = 1:10)
DimPlot(lymph, reduction = "tsne", label = TRUE)

library(SingleR)
library(celldex)
library(ggplot2)


# Monaco annotated the most cell types, make sure to use label.fine if you care more about detailed cell labeling!!!
hu_ref <- celldex::MonacoImmuneData()
results <- SingleR(test = as.SingleCellExperiment(lymph), ref = hu_ref, labels = hu_ref$label.fine)
results
lymph$SingleR_labels <- results$labels
# Get current cluster IDs
Idents(lymph) <- "seurat_clusters"

# Map most common SingleR label in each cluster
cluster_labels <- data.frame(cluster = Idents(lymph),
                             SingleR = lymph$SingleR_labels) %>%
  group_by(cluster) %>%
  summarize(top_label = names(sort(table(SingleR), decreasing = TRUE))[1])

# Rename the clusters
new_cluster_ids <- cluster_labels$top_label
names(new_cluster_ids) <- cluster_labels$cluster
lymph <- RenameIdents(lymph, new_cluster_ids)

# replot UMAP with Cell annotation
DimPlot(lymph, reduction = "umap", label = TRUE, pt.size = 0.5) +
  ggtitle("UMAP with Monaco")

install.packages("viridisLite", type = "binary")

saveRDS(lymph, "Lymph")

#making UMAP plot interactive with iSEE (Seurat + GUI)
library(iSEE)
library(SingleCellExperiment)

sce <- as.SingleCellExperiment(lymph)

iSEE(sce)

