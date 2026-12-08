# Volcano plot from a DESeq2-style results table
# Needs: numpy, pandas, matplotlib, scipy
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.stats import false_discovery_control  # scipy >= 1.11

# 1) Your data: a DataFrame with gene, log2FoldChange, padj.
#    From a DESeq2 CSV: res = pd.read_csv("results.csv")
#    Demo data (simulated) so the script runs as is:
rng = np.random.default_rng(1)
n = 5000
lfc = np.concatenate([rng.normal(0, 0.4, n - 400), rng.normal(0, 2, 400)])
p = 2 * norm.sf(np.abs(lfc / rng.uniform(0.3, 0.8, n)))
res = pd.DataFrame({"gene": [f"gene{i}" for i in range(1, n + 1)],
                    "log2FoldChange": lfc,
                    "padj": false_discovery_control(p, method="bh")})

# 2) Thresholds
padj_cut, lfc_cut = 0.05, 1

# 3) Classify genes (NaN padj = filtered by DESeq2, so drop it)
res = res.dropna(subset=["padj"]).copy()
res["padj"] = res["padj"].clip(lower=1e-300)   # avoid -log10(0) = inf
res["group"] = "NS"
res.loc[(res.padj < padj_cut) & (res.log2FoldChange >= lfc_cut), "group"] = "Up"
res.loc[(res.padj < padj_cut) & (res.log2FoldChange <= -lfc_cut), "group"] = "Down"
top = res[res.group != "NS"].nsmallest(8, "padj")

# 4) Plot
colors = {"Down": "#ec1c24", "NS": "#B3B3B3", "Up": "#1b75bb"}
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(res.log2FoldChange, -np.log10(res.padj), s=4, alpha=0.6,
           c=res.group.map(colors))
for x in (-lfc_cut, lfc_cut):
    ax.axvline(x, ls="--", c="black", lw=0.8)
ax.axhline(-np.log10(padj_cut), ls="--", c="black", lw=0.8)
for _, r in top.iterrows():
    ax.annotate(r.gene, (r.log2FoldChange, -np.log10(r.padj)), fontsize=7,
                xytext=(4, 4), textcoords="offset points")
ax.set_xlabel("log2 fold change")
ax.set_ylabel("-log10 adjusted p-value")
fig.tight_layout()
fig.savefig("volcano_py.png", dpi=300)
print(res.group.value_counts())
