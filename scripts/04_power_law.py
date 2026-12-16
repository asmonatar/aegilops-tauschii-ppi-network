from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

edges = pd.read_csv("data/processed/XJ098_string_015.tsv", sep="\t")
# Deduplicate undirected edges and compute node degrees
pairs = set(
    tuple(sorted([a, b])) for a, b in zip(edges["#node1"], edges["node2"])
)
deg = Counter(u for pair in pairs for u in pair)

# Calculate degree distribution P(k)
freq = Counter(deg.values())
k = np.array(sorted(freq.keys()), dtype=float)
pk = np.array([freq[x] for x in k], dtype=float)

# log(P(k)) = -gamma * log(k) + c
slope, intercept = np.polyfit(np.log10(k), np.log10(pk), 1)
r2 = np.corrcoef(np.log10(k), np.log10(pk))[0, 1] ** 2
print(f"Power-law fit: gamma = {-slope:.3f}, R^2 = {r2:.3f}")

plt.figure(figsize=(6, 4))
plt.scatter(k, pk, color="steelblue", label="Observed degree")
plt.plot(
    k,
    10 ** (intercept + slope * np.log10(k)),
    color="crimson",
    linestyle="--",
    label=f"Fit: γ={-slope:.2f}, R²={r2:.2f}",
)
plt.xscale("log")
plt.yscale("log")
plt.xlabel("Node degree (k)")
plt.ylabel("Number of nodes P(k)")
plt.title("Node Degree Distribution (XJ098)")
plt.legend()
plt.tight_layout()
Path("results/figures").mkdir(parents=True, exist_ok=True)
plt.savefig("results/figures/xj098_degree_dist.png", dpi=300)