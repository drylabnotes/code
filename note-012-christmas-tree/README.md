# A Christmas tree in R, on the golden angle (NOTE #012)

One R script that draws the tree from the post. It runs as is and needs only ggplot2. All points are simulated.

```
Rscript tree.R
```

It writes `tree.png`. Tested with R 4.6.1 and ggplot2 4.0.3.

## How it works

- **Golden angle.** Point `i` is placed at angle `i * 2.39996` radians (137.5 degrees). Many plants place new leaves and seeds at about this angle, which gives the spiral patterns you see in pine cones and sunflowers.
- **Cone.** The radius shrinks from base to tip. The `sin(24 * pi * t)` term adds 12 scallops to the edge.
- **Depth.** `z = r * sin(a)` is the depth. Points are drawn from back to front and shaded by `z`, so the cone looks three-dimensional.
- **Ornaments.** 140 random points become red or gold balls. Only those on the visible side (`z > 0`) are drawn.
- **Snow.** 300 random white points.

## Change it

- `set.seed(25)`: another seed gives another tree.
- `24` in `sin(24 * pi * t)`: more or fewer scallops.
- `sample(n, 140)` and `c("red", "gold")`: the number and colors of the ornaments.
