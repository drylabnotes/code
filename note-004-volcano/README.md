# Volcano plot (NOTE #004)

Volcano plot from a DESeq2-style results table, in R and Python. Both scripts run as is on simulated demo data and draw the same plot.

| File | Language | Needs |
|---|---|---|
| `volcano.R` | R >= 4.1 | ggplot2, ggrepel, dplyr |
| `volcano.py` | Python 3.9+ | numpy, pandas, matplotlib, scipy >= 1.11 |

## Use your own data

You need a table with three columns: `gene`, `log2FoldChange` and `padj`.

- R with DESeq2: `res <- as.data.frame(results(dds)) |> tibble::rownames_to_column("gene")`
- Python: `res = pd.read_csv("results.csv")`

Replace the "Demo data" block (step 1) with that line. Everything after it stays the same.

## What the script does

- Drops genes with `NA` padj (DESeq2 filtered them out).
- Clips padj at 1e-300 so `-log10(padj)` never becomes infinite.
- Calls a gene **Up** or **Down** when padj < 0.05 and |log2 fold change| >= 1. Change `padj_cut` and `lfc_cut` to use other thresholds.
- Labels the 10 (R) or 8 (Python) most significant genes. Only the colors match between the two scripts; the demo data differ slightly because R and Python draw different random numbers.

## Read the plot

- Positive log2 fold change means higher in the first group of your contrast. Check the contrast you gave to `results()`.
- The dashed lines are the thresholds, not a measure of importance. A gene can pass both and still be a weak effect on few reads.

Demo data are simulated. Tested with R 4.6.1 and Python 3.13 (numpy 2.4, pandas 2.3, matplotlib 3.10, scipy 1.16).
