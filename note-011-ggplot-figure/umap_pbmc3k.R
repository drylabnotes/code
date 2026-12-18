# UMAP of PBMC 3k with direct labels (R >= 4.1)
# Needs: ggplot2, ggrepel, Seurat 5 (uses uwot for UMAP)
# Data: PBMC 3k, 10x Genomics, public. See the README for the download and checksum.
# Usage: Rscript umap_pbmc3k.R filtered_gene_bc_matrices/hg19
library(ggplot2)
library(ggrepel)
library(Seurat)

path <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(path)) path <- "filtered_gene_bc_matrices/hg19"

# Standard preprocessing
so <- CreateSeuratObject(Read10X(path), min.cells = 3, min.features = 200)
so[["pct.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
so <- subset(so, nFeature_RNA > 200 & nFeature_RNA < 2500 & pct.mt < 5)
so <- NormalizeData(so, verbose = FALSE)
so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, verbose = FALSE)
so <- FindNeighbors(so, dims = 1:10, verbose = FALSE)
so <- FindClusters(so, resolution = 0.5, verbose = FALSE)

# Record the seed and the parameters: UMAP is stochastic
set.seed(1)
so <- RunUMAP(so, dims = 1:10, n.neighbors = 30, verbose = FALSE)

# Check the cluster names against marker genes before you trust the labels below.
# Expected: CD3E (T), CD14/LYZ (CD14 mono), FCGR3A (FCGR3A mono), MS4A1 (B),
#           CD8A (CD8 T), NKG7 (NK), FCER1A (DC), PPBP (platelet)
markers <- c("CD3E", "CD8A", "NKG7", "MS4A1", "CD14", "FCGR3A", "FCER1A", "PPBP")
print(round(AverageExpression(so, features = markers, layer = "data")$RNA, 1))

# Cluster ids 0 to 8 -> cell types (from the marker genes above; seed 1, resolution 0.5)
lab <- c("CD4 T", "CD14 mono", "CD4 T", "B", "CD8 T", "FCGR3A mono", "NK", "DC", "platelet")
names(lab) <- levels(so)
so$type <- unname(lab[as.character(Idents(so))])

ud <- data.frame(Embeddings(so, "umap"))
names(ud) <- c("UMAP1", "UMAP2")
ud$type <- so$type
cen <- aggregate(cbind(UMAP1, UMAP2) ~ type, ud, median)   # one label per group

pal <- unname(palette.colors(palette = "Okabe-Ito")[c(2, 3, 4, 6, 7, 8, 9, 5)])
p <- ggplot(ud, aes(UMAP1, UMAP2, color = type)) +
  geom_point(size = 0.6) +
  geom_text_repel(data = cen, aes(label = type), color = "black",
                  seed = 1, size = 4.5, box.padding = 0.6) +
  scale_color_manual(values = setNames(pal, sort(unique(ud$type)))) +
  guides(color = "none") +
  theme_classic(base_size = 14)

ggsave("umap_pbmc3k.png", p, width = 6.5, height = 5.4, dpi = 200)
