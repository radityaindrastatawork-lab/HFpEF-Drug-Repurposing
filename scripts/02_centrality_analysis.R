#!/usr/bin/env Rscript
# ==============================================================================
# 02_centrality_analysis.R
# Identify hub proteins from PPI network centrality metrics
# ==============================================================================
# Input:  centrality_full.csv (exported from CytoNCA in Cytoscape)
# Output: centrality_shortlist.csv (top-ranked hub proteins)
# ==============================================================================

library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 02_centrality_analysis.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

df <- read.csv("centrality_full.csv", stringsAsFactors = FALSE)
print(colnames(df))

# Rename columns to match CytoNCA output
df <- df %>% rename(
  gene = name,
  DC   = Degree,
  BC   = Betweenness,
  EC   = Eigenvector
)

# Top 100 by each centrality metric
top_DC <- df %>% arrange(desc(DC)) %>% slice(1:100) %>% pull(gene)
top_BC <- df %>% arrange(desc(BC)) %>% slice(1:100) %>% pull(gene)
top_EC <- df %>% arrange(desc(EC)) %>% slice(1:100) %>% pull(gene)

union_top <- unique(c(top_DC, top_BC, top_EC))
cat("Union size:", length(union_top), "\n")

core <- Reduce(intersect, list(top_DC, top_BC, top_EC))
cat("Core (all 3):", length(core), "\n")

# Build shortlist with membership flags
shortlist <- data.frame(gene = union_top) %>%
  mutate(
    in_DC = gene %in% top_DC,
    in_BC = gene %in% top_BC,
    in_EC = gene %in% top_EC,
    n_lists = in_DC + in_BC + in_EC
  ) %>%
  left_join(df %>% select(gene, DC, BC, EC), by = "gene") %>%
  arrange(desc(n_lists), desc(DC))

# Merge annotation columns
annotation_cols <- df %>%
  select(gene, any_of(c("display.name", "query.term",
                        "stringdb..canonical.name", "stringdb..description",
                        "canonical.name", "shared.name")))
shortlist <- shortlist %>% left_join(annotation_cols, by = "gene")

write.csv(shortlist, "centrality_shortlist.csv", row.names = FALSE)
cat("Saved centrality_shortlist.csv\n")
