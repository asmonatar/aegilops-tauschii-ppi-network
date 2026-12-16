import time
from pathlib import Path
import pandas as pd
import requests

PROC_DIR = Path("data/processed")
API = "https://rest.uniprot.org/idmapping"


def map_ids_to_uniprot(gene_ids):
  resp = requests.post(
      f"{API}/run",
      data={"from": "Ensembl_Genomes", "to": "UniProtKB", "ids": ",".join(gene_ids)},
  )
  resp.raise_for_status()
  job_id = resp.json()["jobId"]

  while True:
    status = requests.get(f"{API}/status/{job_id}").json()
    if "results" in status or "failedIds" in status:
      break
    time.sleep(2)

  res = requests.get(f"{API}/uniprotkb/results/stream/{job_id}?format=tsv&fields=accession")
  res.raise_for_status()

  mapping = {}
  for line in res.text.strip().split("\n")[1:]:
    src, uniprot_id = line.split("\t")
    if src not in mapping:
      mapping[src] = uniprot_id
  return mapping


for genotype in ["XJ098", "XJ002"]:
  df = pd.read_csv(PROC_DIR / f"{genotype}_clean.csv")
  unique_genes = df["gene_id"].unique().tolist()

  print(f"Converting {len(unique_genes)} IDs for {genotype}...")
  id_map = map_ids_to_uniprot(unique_genes)

  df["uniprot_id"] = df["gene_id"].map(id_map)
  mapped_df = df.dropna(subset=["uniprot_id"])

  print(f"{genotype}: mapped {mapped_df['gene_id'].nunique()} / {len(unique_genes)}")

  mapped_df.to_csv(PROC_DIR / f"{genotype}_uniprot.csv", index=False)
  mapped_df["uniprot_id"].drop_duplicates().to_csv(
      PROC_DIR / f"{genotype}_uniprot_ids.txt", index=False, header=False
  )
