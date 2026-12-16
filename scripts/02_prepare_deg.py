from pathlib import Path
import pandas as pd

RAW_DIR = Path("data/raw")
PROC_DIR = Path("data/processed")
PROC_DIR.mkdir(parents=True, exist_ok=True)

for genotype in ["XJ098", "XJ002"]:
  df = pd.read_csv(RAW_DIR / f"{genotype}.csv")

  # Strip transcript suffixes from gene IDs and cast log2FC to float
  df["gene_id"] = df["ID"].str.split("|").str[0]
  df["log2FC"] = (
      df["log2FoldChange"].astype(str).str.replace(",", ".").astype(float)
  )

 #  Up/Down DEG
  up = (df["log2FC"] > 0).sum()
  down = (df["log2FC"] < 0).sum()
  print(f"{genotype}: Total={len(df)} | Up={up} | Down={down}")

  out = df[["gene_id", "log2FC"]]
  out.to_csv(PROC_DIR / f"{genotype}_clean.csv", index=False)
  out["gene_id"].to_csv(
      PROC_DIR / f"{genotype}_genes.txt", index=False, header=False
  )