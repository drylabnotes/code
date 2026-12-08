# Volcano plot from a DESeq2-style results table (R >= 4.1)
# Needs: ggplot2, ggrepel, dplyr
library(ggplot2)
library(ggrepel)
library(dplyr)

# 1) Your data: a data frame with gene, log2FoldChange, padj.
#    With DESeq2: res <- as.data.frame(results(dds)) |> tibble::rownames_to_column("gene")
#    Demo data (simulated) so the script runs as is:
set.seed(1)
n    <- 5000
lfc  <- c(rnorm(n - 400, 0, 0.4), rnorm(400, 0, 2))
res  <- data.frame(gene = paste0("gene", seq_len(n)), log2FoldChange = lfc)
res$padj <- p.adjust(2 * pnorm(-abs(lfc / runif(n, 0.3, 0.8))), "BH")

# 2) Thresholds
padj_cut <- 0.05
lfc_cut  <- 1

# 3) Classify genes (NA padj = filtered by DESeq2, so drop it)
res <- res |>
  filter(!is.na(padj)) |>
  mutate(
    padj  = pmax(padj, 1e-300),  # avoid -log10(0) = Inf
    group = case_when(
      padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
      padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
      TRUE                                         ~ "NS"
    )
  )
top <- res |> filter(group != "NS") |> slice_min(padj, n = 10, with_ties = FALSE)

# 4) Plot
p <- ggplot(res, aes(log2FoldChange, -log10(padj), color = group)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  geom_text_repel(data = top, aes(label = gene), color = "black",
                  size = 3, max.overlaps = Inf) +
  scale_color_manual(values = c(Down = "#ec1c24", NS = "grey70", Up = "#1b75bb")) +
  labs(x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL) +
  theme_minimal()

ggsave("volcano_R.png", p, width = 6, height = 5, dpi = 300)
print(table(res$group))
