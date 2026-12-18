# From a default ggplot to a submission-ready figure (R >= 4.1)
# Needs: ggplot2
# Runs as is on simulated data and writes fig1.png (170 x 70 mm, 300 dpi).
library(ggplot2)

# 1) Your data: a data frame with gene, group and expr (log2 scale).
#    Demo data (simulated): 3 genes, 12 control and 12 treated samples each.
set.seed(42)
n     <- 12
genes <- c("GENE_A", "GENE_B", "GENE_C")
shift <- c(1.4, 0.1, -1.1)   # treated minus control, per gene
df <- do.call(rbind, lapply(seq_along(genes), function(i) data.frame(
  gene  = genes[i],
  group = rep(c("control", "treated"), each = n),
  expr  = c(rnorm(n, 5 + i, 0.6), rnorm(n, 5 + i + shift[i], 0.7)))))

# 2) The default plot (one gene): hides the spread, default colors, bare label
a <- subset(df, gene == "GENE_A")
p_default <- ggplot(a, aes(group, expr, color = group)) + geom_point(size = 3)

# 3) Color-safe palette: blue and orange from Okabe-Ito (Wong 2011, Nat Methods 8:441)
cols <- c(control = "#0072B2", treated = "#D55E00")

# 4) The final figure: every sample visible, one panel per gene
p_final <- ggplot(df, aes(group, expr, color = group, fill = group)) +
  geom_boxplot(alpha = 0.25, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.12, size = 2) +
  scale_color_manual(values = cols) +
  scale_fill_manual(values = cols) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +  # each panel has its own y axis
  labs(x = NULL, y = "log2 expression (a.u.)") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")                    # the x axis already says it

# 5) Save with an explicit size (check your journal's guidelines)
ggsave("fig1_default.png", p_default, width = 4, height = 3, dpi = 150)
ggsave("fig1.png", p_final, width = 170, height = 70, units = "mm", dpi = 300)
