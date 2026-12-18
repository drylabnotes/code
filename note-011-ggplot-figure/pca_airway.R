# PCA of RNA-seq samples with variance explained on the axes (R >= 4.1)
# Needs: ggplot2, ggrepel, DESeq2, airway (Bioconductor)
#   install.packages(c("ggplot2", "ggrepel")); BiocManager::install(c("DESeq2", "airway"))
# Data: airway (Himes et al. 2014, PLoS One 9(6):e99625; GEO GSE52778), 8 samples.
library(ggplot2)
library(ggrepel)
library(DESeq2)
library(airway)

data(airway)
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) > 10, ]

# Variance-stabilized counts, 500 most variable genes
v   <- assay(vst(dds, blind = TRUE))
top <- order(apply(v, 1, var), decreasing = TRUE)[1:500]

# PCA: samples are rows, so transpose. scale. = TRUE gives every gene equal weight.
pc  <- prcomp(t(v[top, ]), scale. = TRUE)
pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)

sc <- data.frame(pc$x[, 1:2],
                 cell = airway$cell,
                 dex  = ifelse(airway$dex == "trt", "dexamethasone", "untreated"))

p <- ggplot(sc, aes(PC1, PC2, color = dex, shape = cell)) +
  geom_point(size = 4) +
  geom_text_repel(data = subset(sc, cell == "N080611"),   # label only what needs a name
                  aes(label = cell), seed = 1, show.legend = FALSE) +
  scale_color_manual(values = c(untreated = "#0072B2", dexamethasone = "#D55E00")) +
  labs(x = sprintf("PC1 (%.0f%%)", pct[1]),               # variance explained per axis
       y = sprintf("PC2 (%.0f%%)", pct[2]),
       color = NULL, shape = NULL) +
  theme_classic(base_size = 14)

ggsave("pca_airway.png", p, width = 6.5, height = 5, dpi = 200)
