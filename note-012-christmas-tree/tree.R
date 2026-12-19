# A Christmas tree on the golden angle (R >= 4.1)
# Needs: ggplot2
# Runs as is: all points are simulated. Writes tree.png.
library(ggplot2)
set.seed(25)

# 1) Golden angle: each point sits 137.5 degrees (2.39996 rad) from the last one,
#    the same rule many plants use to place leaves and seeds.
n <- 6000; i <- 1:n; t <- i / n   # t runs from 0 (base) to 1 (tip)
a <- i * 2.39996

# 2) A cone that narrows to the tip. The sin() term scallops the edge:
#    sin(24 * pi * t) makes 12 waves. Change 24 for more or fewer.
r <- 1.5 * (1 - t)^0.9 * (1 + 0.12 * sin(24 * pi * t))
d <- data.frame(x = r * cos(a), y = 4 * t, z = r * sin(a))   # z = depth

# 3) 140 of the points become ornaments, red or gold
orn <- d[sample(n, 140), ]
orn$k <- sample(c("red", "gold"), 140, TRUE)

# 4) Plot: back points first (sorted by depth), shaded by depth,
#    ornaments only on the visible side (z > 0), snow in the background
snow <- data.frame(x = runif(300, -2.2, 2.2), y = runif(300, -0.2, 4.6))
p <- ggplot(d[order(d$z), ], aes(x, y)) +
  geom_point(data = snow, size = 0.5, color = "white", alpha = 0.5) +
  geom_point(aes(color = z), size = 1.1) +
  geom_point(data = orn[orn$z > 0, ], aes(fill = k),
             shape = 21, size = 3.8, color = "#091C1D") +
  annotate("point", 0, 4.12, shape = 8, size = 10, color = "#FFD166", stroke = 2) +
  scale_color_gradient(low = "#0B5A3C", high = "#3FD79A") +
  scale_fill_manual(values = c(red = "#FF5A5F", gold = "#FFD166")) +
  coord_equal() + theme_void() + theme(legend.position = "none")

ggsave("tree.png", p, width = 6, height = 6.5, dpi = 200, bg = "#091C1D")
