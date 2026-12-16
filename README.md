# Protein-Protein Interaction Network Reconstruction and Topological Analysis in *Aegilops tauschii*

This repository contains a reproducible bioinformatics pipeline and network analysis workflow for investigating protein-protein interactions (PPI) among differentially expressed genes (DEGs) in two contrasting *Aegilops tauschii* genotypes: stress-tolerant **XJ098** and stress-sensitive **XJ002** (based on transcriptomic datasets from *Falaknaz et al., 2026*).

---

## Repository Structure

```text
aegilops-tauschii-ppi-network/
├── data/
│   ├── raw/                  # Original DEG spreadsheets (mmc1.xlsx, XJ098.csv, XJ002.csv)
│   └── processed/            # Cleaned DEG tables, UniProt mappings, and STRING TSV networks
├── scripts/
│   ├── 01_excel_to_csv.py    # Sheet extraction from raw Excel tables
│   ├── 02_prepare_deg.py     # Transcript suffix removal, decimal formatting, and DEG counting
│   ├── 03_map_uniprot.py     # Automated ID conversion (Ensembl Genomes to UniProtKB) via REST API
│   ├── 04_power_law.py       # Log-log degree distribution fitting and power-law visualization
│   └── 05_summarize_hubs.py  # Consensus hub extraction across Degree, MCC, MNC, and EPC metrics
├── results/
│   ├── figures/              # High-resolution Cytoscape network exports and degree distribution plots
│   ├── tables/               # Exported cytoHubba top-10 rankings and CytoCluster module lists
│   └── sessions/             # Saved Cytoscape session file (.cys)
├── requirements.txt
└── README.md
```

---

## 1. Data Preprocessing and STRING Network Reconstruction

Raw differential expression records for *A. tauschii* genotypes **XJ098** and **XJ002** were extracted from the supplementary dataset (`mmc1.xlsx`). Baseline DEG counts were recorded prior to isoform deduplication:
* **XJ098 (stress-tolerant):** 307 total records, comprising 246 upregulated ($\log_2\text{FC} > 0$) and 61 downregulated ($\log_2\text{FC} < 0$) transcripts (290 unique genes).
* **XJ002 (stress-sensitive):** 348 total records, comprising 267 upregulated and 81 downregulated transcripts (322 unique genes).

Transcript isoform suffixes (substrings following `|`) were stripped to obtain clean *Aet v4.0* gene identifiers (`AET...`), and decimal commas were standardized to dots. Because STRING v12.0 indexes *Aegilops tauschii subsp. strangulata* (TaxID `200361`) via UniProt accessions, all unique gene identifiers were mapped to **UniProtKB** via the UniProt ID Mapping REST API with 100% conversion efficiency (290/290 for XJ098 and 322/322 for XJ002).

PPI networks were generated in STRING v12.0 using a minimum interaction confidence score of `0.150` (low confidence) and `0` first-shell additional interactors:
* **XJ098 mapping coverage:** 161 out of 290 query proteins were resolved in STRING v12.0 (129 proteins lacked annotations in the current database release).
* **XJ002 mapping coverage:** 173 out of 322 query proteins were resolved in STRING v12.0.

---

## 2. Network Visualization and Topological Analysis (XJ098)

The interaction table for **XJ098** was imported into **Cytoscape** using `#node1` as the source node, `node2` as the target node, and `combined_score` as a continuous edge attribute, followed by a *Prefuse Force Directed Layout*. Expression values (`log2FC`) were mapped onto node fill colors using a continuous diverging gradient (blue for downregulation, white for baseline, red for upregulation).

![PPI Network of XJ098](results/figures/xj098_network.png)

Topological parameters were computed using **NetworkAnalyzer** (treating the graph as undirected). Out of 161 mapped proteins, 10 lacked interactions at the `0.150` threshold with zero external interactors, yielding a connected network of **151 nodes** across 2 connected components:

| Topological Metric | Reconstructed Network (`XJ098`) | Reference Study (`XJ098`) |
| :--- | :---: | :---: |
| **Number of nodes** | **151** | 326 |
| **Number of edges** | **1429** | 4862 |
| **Avg. number of neighbors** | **19.168** | 29.83 |
| **Clustering coefficient** | **0.370** | 0.355 |
| **Network heterogeneity** | **0.677** | 0.735 |
| **Network diameter / radius** | **4 / 3** | — |
| **Characteristic path length** | **2.171** | — |
| **Network density / centralization** | **0.130 / 0.300** | — |

### Interpretation of Topological Properties
* **Comparison with Reference Literature:** The lower node and edge counts relative to the reference publication (151 vs. 326 nodes) reflect incomplete proteome coverage of the *Aet v4.0* assembly in STRING v12.0 and the strict exclusion of external first-shell interactors, whereas the reference study likely incorporated orthology-based inference from related cereals. Nevertheless, key structural invariants—specifically the **clustering coefficient** (`0.370` vs. `0.355`) and **network heterogeneity** (`0.677` vs. `0.735`)—closely match published values, confirming the modular organization of the stress-response network.
* **Power-Law Evaluation:** Fitting the node degree distribution $P(k) \sim k^{-\gamma}$ in log-log space yielded an exponent $\gamma = 0.345$ with $R^2 = 0.247$. The low coefficient of determination and shallow slope indicate deviation from an ideal scale-free topology, driven by the permissive confidence threshold (`0.150`), moderate subnetwork size, and densely interconnected local cliques.

![Node Degree Distribution of XJ098](results/figures/xj098_degree_dist.png)

---

## 3. Hub Gene Identification and Candidate Validation (XJ098)

Key regulatory hubs in the **XJ098** network were identified in **cytoHubba** by ranking the top 10 nodes across four topological algorithms: **Degree**, **MCC** (Maximal Clique Centrality), **MNC** (Maximum Neighborhood Component), and **EPC** (Edge Percolated Component).

![Top-10 Hubs in XJ098 by MCC](results/figures/xj098_hubs_mcc.png)

### Consensus Hubs in XJ098 (Present in Top-10 Across All Four Algorithms)
1. **`AET5Gv20004000`** (`A0A453JE17`, $\log_2\text{FC} = -4.69$) — Expansin-like CBD domain-containing protein.
2. **`AET3Gv20596500`** (`A0A453F786`, $\log_2\text{FC} = +4.72$) — FAS1 domain-containing protein.
3. **`AET5Gv20200500`** (`A0A453JV17`, $\log_2\text{FC} = -4.17$) — Uncharacterized zinc-finger-like regulatory protein.
4. **`AET3Gv20799900`** (`A0A453FW23`, $\log_2\text{FC} = +8.05$) — C2H2-type domain-containing transcription factor.

* **Target Candidate Verification:** Among the seven literature-derived candidate genes evaluated (`AET5Gv20004000`, `AET2Gv20933700`, `AET2Gv21006300`, `AET4Gv20585100`, `AET4Gv20646600`, `AET6Gv20374400`, `AET6Gv20877700`), **`AET5Gv20004000`** consistently ranked within the top 10 across all four centrality metrics. The remaining candidates either fell outside the top-10 connectivity core at the `0.150` threshold or lacked database entries in STRING v12.0.

---

## 4. Comparative Genotype Analysis (XJ098 vs. XJ002)

Applying the identical reconstruction and **cytoHubba** ranking workflow to the stress-sensitive genotype **XJ002** identified **5 consensus hubs** shared across Degree, MCC, MNC, and EPC: `AET5Gv20004000`, `AET3Gv20596500`, `AET2Gv20060200`, `AET5Gv21092400`, and `AET2Gv20939100`.

![Top-10 Hubs in XJ002 by MCC](results/figures/xj002_hubs_mcc.png)

| Hub Category | Gene ID (`UniProt`) | Expression Pattern ($\log_2\text{FC}$) & Biological Role |
| :--- | :--- | :--- |
| **Shared Core Hubs** | `AET5Gv20004000` (`A0A453JE17`)<br>`AET3Gv20596500` (`A0A453F786`) | **Regulatory Inversion:** `AET5Gv20004000` is strongly repressed in tolerant `XJ098` (`-4.69`) but hyper-induced in sensitive `XJ002` (`+9.53`). Conversely, `AET3Gv20596500` is upregulated in `XJ098` (`+4.72`) and downregulated in `XJ002` (`-4.15`). |
| **XJ098-Specific Hubs** | `AET5Gv20200500` (`A0A453JV17`)<br>`AET3Gv20799900` (`A0A453FW23`) | Drive coordinated transcriptional reprogramming and adaptive cellular protection in the tolerant genotype. |
| **XJ002-Specific Hubs** | `AET2Gv20060200` (`A0A453ABD7`)<br>`AET5Gv21092400` (`A0A453M8H6`)<br>`AET2Gv20939100` (`A0A453CRF2`) | Reflect uncompensated stress signaling and cell-wall destabilization in the sensitive genotype (`+6.04`, `+3.84`, and `-3.60`, respectively). |

* **Negative Control ("Minus-Hub") Validation:** None of the three negative control genes (`AET1Gv20886600`, `AET4Gv20697500`, `AET2Gv20046200`) appeared in the top-10 rankings of any algorithm in `XJ002`, confirming their peripheral topological status.

---

## 5. Module Clustering, Functional Annotation, and Network Robustness

### Module Detection (CytoCluster)
Clustering of the **XJ098** network using the **IPCA** algorithm in **CytoCluster** identified **48 overlapping protein complexes**, led by Cluster 1 (33 nodes, 355 edges), Cluster 2 (26 nodes, 282 edges), and Cluster 3 (25 nodes). All four consensus hubs of XJ098 co-localize within both Cluster 1 and Cluster 2, forming a tightly integrated regulatory core.

### Functional Annotation of the Primary Module (Cluster 1)
Domain and pathway annotation via **STRING Enrichment** revealed four coordinated functional groups within the 33-protein primary complex:
* **Stress-Responsive Transcription Factors:** Heat shock transcription factors (`A0A453JC27`, `A0A453H433`), C2H2 zinc-finger proteins (`A0A453FW23`), jasmonate-signaling Tify/JAZ regulators (`A0A453IXF8`), and VQ motif-containing proteins (`A0A453M0G6`).
* **Signal Transduction:** Serine/threonine protein kinases (`A0A453DBQ3`, `A0A453GYK2`, `A0A452ZQY9`) and a PPM-type protein phosphatase (`A0A453KLY0`).
* **Cell Wall Remodeling & Water Transport:** Expansin-like protein (`A0A453JE17`), xyloglucan endotransglucosylase/hydrolase (`A0A453CTK2`), glycosyl hydrolase family 17 (`A0A452YZF1`), FAS1 domain protein (`A0A453F786`), and an MIP aquaporin (`A0A452YLH5`).

## Usage

### 1. Data Preprocessing & ID Mapping (Python)
Install dependencies and run the preprocessing scripts to extract DEG tables, clean gene IDs, map them to UniProtKB, and evaluate the degree distribution:
```bash
pip install -r requirements.txt
python scripts/01_excel_to_csv.py
python scripts/02_prepare_deg.py
python scripts/03_map_uniprot.py
python scripts/04_power_law.py
```

### 2. Network Construction & Interactive Analysis (STRING & Cytoscape)
* **STRING v12.0:** Upload `data/processed/*_uniprot_ids.txt` (*Aegilops tauschii subsp. strangulata*, TaxID `200361`, confidence score $\ge 0.150$, `0` additional interactors) and export the short tabular network (`.tsv`).
* **Cytoscape (v3.10+):** Import the `.tsv` networks and attach `data/processed/*_uniprot.csv` to map `log2FC` values. Run **NetworkAnalyzer** for global topology, **cytoHubba** (`Degree`, `MCC`, `MNC`, `EPC`) for hub ranking, and **CytoCluster** (`IPCA`) + **stringApp** for module detection and functional enrichment.
* *(Optional)* Open the pre-computed workspace directly from `results/sessions/*.cys`.

### 3. Consensus Hub Summarization (Python)
After exporting the top-10 hub tables from **cytoHubba** into `results/tables/`, run the summary script to cross-reference algorithms and map UniProt accessions back to *Aet v4.0* gene IDs:
```bash
python scripts/05_summarize_hubs.py
```

