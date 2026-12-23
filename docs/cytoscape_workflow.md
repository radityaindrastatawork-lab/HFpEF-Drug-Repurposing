# Cytoscape Workflow: PPI Network Construction

This document describes the manual steps performed in Cytoscape between
**Step 1** (DEG extraction) and **Step 2** (centrality analysis).

## Prerequisites

- [Cytoscape](https://cytoscape.org/) >= 3.9
- Cytoscape plugins: **stringApp**, **CytoNCA**

## Steps

### 1. Import DEG list into STRING

1. Open Cytoscape
2. Go to **File > Import > Network from Public Databases**
3. Select **STRING: protein query**
4. Paste the gene list from `hfpef_deg_union.txt`
5. Set organism to **Homo sapiens**
6. Set confidence score cutoff (e.g., 0.4 for medium confidence)
7. Click **Import**

### 2. Compute centrality metrics with CytoNCA

1. Go to **Apps > CytoNCA**
2. Select the network
3. Compute the following centrality measures:
   - **Degree Centrality (DC)**
   - **Betweenness Centrality (BC)**
   - **Eigenvector Centrality (EC)**
4. Export the results as `centrality_full.csv`

### 3. Export the network

1. **File > Export > Network to File** — save as `.csv` or `.tsv`
2. Place `centrality_full.csv` in your working directory
3. Proceed to `02_centrality_analysis.R`

## Expected output

The exported `centrality_full.csv` should contain columns including:
- `name` — STRING protein identifier (ENSP)
- `Degree` — degree centrality
- `Betweenness` — betweenness centrality
- `Eigenvector` — eigenvector centrality
- `display.name` — gene symbol
