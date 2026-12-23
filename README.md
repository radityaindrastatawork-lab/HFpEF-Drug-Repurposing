# HFpEF-DrugRepurposing

A network pharmacology pipeline for identifying drug repurposing candidates for **Heart Failure with Preserved Ejection Fraction (HFpEF)**.

This pipeline integrates single-nucleus RNA-seq differential expression data with protein-protein interaction networks, signaling pathway analysis, and drug-target databases to systematically identify existing drugs that may be repurposed for HFpEF treatment.

## Pipeline overview

<p align="center">
  <img src="docs/pipeline_overview.png" width="700">
</p>

```
snRNA-seq DEGs ──► PPI Network ──► Hub Identification ──► SIGNOR Pathway ──► Drug Candidates
   (Step 1)      (Cytoscape)       (Steps 2-3)          Analysis (Step 4)    (Steps 6-8)
                                        │
                                   HPA Annotation
                                     (Step 3)
                                        │
                               Enrichment Analysis
                                     (Step 5)
```

## Software prerequisites

### R packages (required)

| Package | Purpose |
|---------|---------|
| `dplyr` | Data manipulation |
| `tidyr` | Data reshaping |
| `readxl` | Reading Excel files |
| `igraph` | Network analysis and shortest paths |
| `gprofiler2` | Functional enrichment (g:GOSt) |
| `httr` | HTTP requests to Open Targets API |
| `jsonlite` | JSON parsing |
| `purrr` | Functional programming utilities |

Install all R dependencies:

```r
install.packages(c("dplyr", "tidyr", "readxl", "igraph",
                   "gprofiler2", "httr", "jsonlite", "purrr"))
```

### External tools (required for PPI network construction)

| Tool | Version | Purpose |
|------|---------|---------|
| [Cytoscape](https://cytoscape.org/) | >= 3.9 | PPI network visualization |
| [CytoNCA](http://apps.cytoscape.org/apps/cytonca) | (Cytoscape plugin) | Centrality metrics computation |
| [STRING app](https://apps.cytoscape.org/apps/stringApp) | (Cytoscape plugin) | Protein interaction data |

### External databases

| Database | URL | Files needed |
|----------|-----|-------------|
| Human Protein Atlas | https://www.proteinatlas.org/about/download | `proteinatlas.tsv` |
| SIGNOR 3.0 | https://signor.uniroma2.it/downloads.php | Full interactome TSV |
| Open Targets Platform | https://platform.opentargets.org/ | Queried via API (no download) |

## Setup

### 1. Clone the repository

```bash
git clone https://github.com/<your-username>/HFpEF-DrugRepurposing.git
cd HFpEF-DrugRepurposing
```

### 2. Prepare the working directory

Create a project folder and place the required data files:

```bash
mkdir -p ~/Desktop/HFpEFDrugRepurposing
```

Download and place the following files in your working directory:

```
HFpEFDrugRepurposing/
├── circres-2025-327433-s02.xlsx    # Supplementary data (snRNA-seq DEGs)
├── proteinatlas.tsv                # HPA tissue expression data
└── all_data_11_08_26.tsv           # SIGNOR directed signaling network
```

### 3. Set script permissions

```bash
chmod +x scripts/*.R
```

## Usage

Each script in the `scripts/` directory corresponds to one step in the pipeline. Run them sequentially, passing the working directory as an argument:

```bash
Rscript scripts/01_deg_extraction.R ~/Desktop/HFpEFDrugRepurposing
```

### Pipeline steps

| Step | Script | Description |
|------|--------|-------------|
| 1 | `01_deg_extraction.R` | Extract significant DEGs from snRNA-seq data (padj < 0.001, \|logFC\| >= 1) |
| 2 | `02_centrality_analysis.R` | Identify hub proteins using degree, betweenness, and eigenvector centrality |
| 3 | `03_hpa_annotation.R` | Annotate hubs with Human Protein Atlas cardiac expression data |
| 4 | `04_signor_distances.R` | Compute shortest-path distances to 7 disease phenotypes via SIGNOR |
| 5 | `05_enrichment_analysis.R` | Functional enrichment analysis (GO:BP, KEGG, Reactome, HPA, HP) |
| 6 | `06_drug_annotation.R` | Classify drug candidates into MoA tiers using Open Targets |
| 7 | `07_directionality_verification.R` | Verify drug-target action directionality via Open Targets API |
| 8 | `08_master_tables.R` | Generate consolidated master tables |

> **Note:** Between Steps 1 and 2, you must build the PPI network in Cytoscape using the STRING database and export centrality metrics with CytoNCA. See [`docs/cytoscape_workflow.md`](docs/cytoscape_workflow.md) for detailed instructions.

## Example: full pipeline run

```bash
WD=~/Desktop/HFpEFDrugRepurposing

# Step 1: Extract DEGs
Rscript scripts/01_deg_extraction.R $WD

# Step 2: Centrality analysis (after Cytoscape/CytoNCA export)
Rscript scripts/02_centrality_analysis.R $WD

# Step 3: HPA annotation
Rscript scripts/03_hpa_annotation.R $WD

# Step 4: SIGNOR pathway distances
Rscript scripts/04_signor_distances.R $WD

# Step 5: Functional enrichment
Rscript scripts/05_enrichment_analysis.R $WD

# Step 6: Drug annotation
Rscript scripts/06_drug_annotation.R $WD

# Step 7: Directionality verification
Rscript scripts/07_directionality_verification.R $WD

# Step 8: Master tables
Rscript scripts/08_master_tables.R $WD
```

## Output structure

```
HFpEFDrugRepurposing/
├── hfpef_sig_deg_by_celltype.csv        # DEGs per cell type (Step 1)
├── hfpef_deg_union.txt                  # Union DEG list, n=2145 (Step 1)
├── centrality_full.csv                  # CytoNCA raw centralities (Cytoscape)
├── centrality_shortlist.csv             # Hub proteins ranked (Step 2)
├── centrality_shortlist_hpa.csv         # Hubs + HPA annotation (Step 3)
├── hub_ids.txt                          # Hub ENSP identifiers (Step 3)
├── signor_all_distances.csv             # All shortest-path distances (Step 4)
├── signor_shortlist.csv                 # Proteins reaching >=5 phenotypes (Step 4)
├── signor_phenotype_bonferroni.csv      # Pairwise phenotype statistics (Step 4)
├── signor_phenotype_summary.csv         # Per-phenotype distance summary (Step 4)
├── ggost_enrichment.csv                 # Functional enrichment results (Step 5)
├── drugs_master_summary.csv             # Drug candidates by MoA tier (Step 6)
├── drugs_opentargets_verified.csv       # Directionality-verified drugs (Step 7)
├── MASTER_protein_table.csv             # *** Consolidated protein table (Step 8) ***
├── MASTER_drug_table.csv                # *** Tiered drug candidates (Step 8) ***
└── MASTER_target_summary.csv            # *** Headline target summary (Step 8) ***
```

### Key output files

- **`MASTER_protein_table.csv`** — All hub proteins with centrality metrics, SIGNOR phenotype distances, HPA annotation, and drug target status
- **`MASTER_drug_table.csv`** — Drug candidates classified by mechanism of action tier (Cardiometabolic direct > Antithrombotic > Hormonal > Oncology/Neuro > Other)
- **`MASTER_target_summary.csv`** — Summary of druggable targets ranked by number of candidate drugs

## Disease phenotypes

The SIGNOR pathway analysis evaluates proximity of hub proteins to 7 HFpEF-relevant phenotypes:

| Phenotype | SIGNOR nodes |
|-----------|-------------|
| Proliferation | Proliferation |
| Cell death | Apoptosis, Cell_death |
| Differentiation | Differentiation |
| Glycolysis | Glycolysis |
| Inflammation | Inflammation |
| Angiogenesis | Angiogenesis |
| DNA repair | DNA_repair |

## Drug classification tiers

| Tier | Priority | Examples of MoA keywords |
|------|----------|--------------------------|
| Cardiometabolic direct | Highest | Calcium channel, angiotensin, SGLT, PPAR, endothelin |
| Antithrombotic | High | Platelet, coagulation, thrombin |
| Hormonal (low priority) | Low | Glucocorticoid, estrogen, androgen |
| Oncology/Neuro (low priority) | Low | Kinase inhibitor, JAK, EGFR |
| Other | Variable | Remaining compounds |

## Methods summary

1. **DEG extraction** — Significant differentially expressed genes (padj < 0.001, |logFC| >= 1) are extracted from HFpEF vs. control snRNA-seq data across cardiac cell types, excluding pseudo-bulk.

2. **PPI network & hub identification** — DEGs are mapped onto a STRING protein-protein interaction network in Cytoscape. CytoNCA computes degree, betweenness, and eigenvector centrality; the top 100 proteins per metric are combined into a hub shortlist.

3. **Tissue expression filtering** — Hub proteins are annotated with Human Protein Atlas data to flag those with heart-elevated expression (tissue enriched, group enriched, or tissue enhanced).

4. **Phenotype proximity** — The SIGNOR directed signaling network is used to compute weighted shortest-path distances from each hub to 7 disease-relevant phenotype nodes. Proteins reaching >= 5 phenotypes are retained.

5. **Functional enrichment** — The full DEG set is analyzed with g:Profiler (GO:BP, KEGG, Reactome, HPA, HP) at FDR < 0.001.

6. **Drug candidate identification** — Open Targets Platform is queried for drugs targeting the hub proteins, filtered for cardiovascular relevance, and classified by mechanism of action.

7. **Directionality verification** — Drug-target action types (agonist, antagonist, inhibitor, etc.) are verified against Open Targets mechanistic data.

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

## Citation

If you use this pipeline in your research, please cite:

```
[Your paper citation here]
```

## Contact

- **Author:** [Your Name]
- **Email:** [your.email@institution.edu]
- **Institution:** [Your Institution]
