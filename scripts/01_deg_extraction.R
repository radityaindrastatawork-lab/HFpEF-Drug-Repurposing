#!/usr/bin/env Rscript
# ==============================================================================
# 01_deg_extraction.R
# Extract differentially expressed genes (DEGs) from snRNA-seq data
# ==============================================================================
# Input:  circres-2025-327433-s02.xlsx (Supplementary Table 8)
# Output: hfpef_sig_deg_by_celltype.csv, hfpef_deg_union.txt
# ==============================================================================

library(dplyr)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 01_deg_extraction.R <working_directory>\n")
  cat("Example: Rscript 01_deg_extraction.R ~/Desktop/HFpEFDrugRepurposing\n")
  quit(status = 1)
}

setwd(args[1])

# Load ST8, skip title rows
deg <- read_excel("circres-2025-327433-s02.xlsx",
                  sheet = "ST8.HFpEFvsCtrl DEG",
                  skip = 3)

# Clean column names
colnames(deg) <- c("gene", "ensembl", "cell_type",
                   "n_nuc_HFpEF", "n_nuc_Ctrl",
                   "pct_HFpEF", "pct_Ctrl",
                   "avg_HFpEF", "avg_Ctrl",
                   "bg_prob",
                   "n_samp_HFpEF", "n_samp_Ctrl",
                   "logFC_CB", "t_CB", "P_CB", "padj_CB",
                   "logFC_CR", "t_CR", "P_CR", "padj_CR")

# Exclude pseudo-bulk
deg <- deg %>% filter(cell_type != "Pseudo-bulk")

# Apply strict filter: CellBender, padj < 0.001, |logFC| >= 1
sig_deg <- deg %>%
  filter(!is.na(padj_CB), padj_CB < 0.001, abs(logFC_CB) >= 1)

cat("Significant DEGs per cell type:\n")
print(table(sig_deg$cell_type))
cat("\nUnique genes across all cell types:", n_distinct(sig_deg$gene), "\n")

# Save per-cell-type table
write.csv(sig_deg, "hfpef_sig_deg_by_celltype.csv", row.names = FALSE)

# Union gene list for network input
union_genes <- unique(sig_deg$gene)
writeLines(union_genes, "hfpef_deg_union.txt")
cat("Union DEG list saved to hfpef_deg_union.txt (n =", length(union_genes), ")\n")
