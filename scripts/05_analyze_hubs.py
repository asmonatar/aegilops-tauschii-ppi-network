from pathlib import Path
import pandas as pd

PROC_DIR = Path("data/processed")
TAB_DIR = Path("results/tables")
METHODS = ["Degree", "MCC", "MNC", "EPC"]

TARGETS_098 = {
    "AET5Gv20004000", "AET2Gv20933700", "AET2Gv21006300",
    "AET4Gv20585100", "AET4Gv20646600", "AET6Gv20374400", "AET6Gv20877700"
}
MINUS_002 = {"AET1Gv20886600", "AET4Gv20697500", "AET2Gv20046200"}

for geno in ["XJ098", "XJ002"]:
    annot = pd.read_csv(PROC_DIR / f"{geno}_uniprot.csv").drop_duplicates("uniprot_id")
    id_map = dict(zip(annot["uniprot_id"], annot["gene_id"]))
    fc_map = dict(zip(annot["uniprot_id"], annot["log2FC"]))

    top_genes = {}
    print(f"\n================ {geno} ================")
    for m in METHODS:
        df = pd.read_csv(TAB_DIR / f"{geno}_{m}.csv")
        df["gene_id"] = df["shared name"].map(id_map)
        df["log2FC"] = df["shared name"].map(fc_map).round(2)
        top_genes[m] = set(df["gene_id"].dropna())
        print(f"\n--- {m} ---")
        print(df[["shared name", "gene_id", "log2FC"]].to_string(index=False))

    consensus = set.intersection(*top_genes.values())
     print(f"\nConsensus hubs (across all 4 methods): {consensus}")
    if geno == "XJ098":
        print(f"Matched target candidates: {consensus & TARGETS_098}")
    else:
        print(f"Matched minus-hubs: {consensus & MINUS_002}")
