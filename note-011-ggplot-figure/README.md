# From default ggplot to a submission-ready figure (NOTE #011)

Three R scripts behind the carousel. `figure.R` runs as is on simulated data. The other two use public data.

| File | Makes | Needs |
|---|---|---|
| `figure.R` | Default plot and the final 3-panel figure (170 x 70 mm, 300 dpi) | R >= 4.1, ggplot2 |
| `pca_airway.R` | PCA with variance explained on the axes and one repelled label | ggplot2, ggrepel, DESeq2, airway |
| `umap_pbmc3k.R` | UMAP with direct labels, seed and parameters recorded | ggplot2, ggrepel, Seurat 5 |

## Run

```r
install.packages(c("ggplot2", "ggrepel"))
# PCA only:
BiocManager::install(c("DESeq2", "airway"))
```

```
Rscript figure.R
Rscript pca_airway.R
Rscript umap_pbmc3k.R filtered_gene_bc_matrices/hg19
```

## Data

- `figure.R`: simulated (3 genes, 12 control and 12 treated samples each).
- `pca_airway.R`: the Bioconductor `airway` package, 8 RNA-seq samples (Himes et al. 2014, PLoS One 9(6):e99625; GEO GSE52778). Four cell lines, with and without dexamethasone.
- `umap_pbmc3k.R`: PBMC 3k from 10x Genomics (public). Download `pbmc3k_filtered_gene_bc_matrices.tar.gz` from the 10x Genomics datasets page, check the checksum, then extract it:
  - file: 7,621,991 bytes
  - sha256: `847d6ebd6a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`
  - URL: https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz

## Notes

- The Okabe-Ito blue and orange (`#0072B2`, `#D55E00`) stay distinguishable with red-green color blindness (Wong 2011, Nat Methods 8:441).
- `facet_wrap(scales = "free_y")` gives each panel its own y axis. Be careful when comparing sizes across panels.
- `prcomp(scale. = TRUE)` gives every gene equal weight. The default is `FALSE`.
- UMAP keeps neighbors. Do not read the gaps between clusters or their size, and record the seed and parameters.
- The cluster names in `umap_pbmc3k.R` match this run (seed 1, resolution 0.5). The script prints marker-gene averages per cluster so you can check them. Other Seurat versions can number clusters differently.
- Journal figure sizes vary. Check your journal's guidelines before you reuse 170 x 70 mm.

Tested with R 4.6.1, ggplot2 4.0.3, ggrepel 0.9.8 and Seurat 5.
