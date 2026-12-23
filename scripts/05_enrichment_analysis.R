#!/usr/bin/env Rscript
# ==============================================================================
# 05_enrichment_analysis.R
# Functional enrichment analysis using g:Profiler (g:GOSt)
# ==============================================================================
# Input:  hfpef_deg_union.txt
# Output: ggost_enrichment.csv
# ==============================================================================

library(gprofiler2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 05_enrichment_analysis.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

# Load DEG union list
deg_genes <- readLines("hfpef_deg_union.txt")
cat("DEG input:", length(deg_genes), "genes\n")

# Run g:GOSt with FDR < 0.001
gostres <- gost(query = deg_genes,
                organism = "hsapiens",
                ordered_query = FALSE,
                significant = TRUE,
                user_threshold = 0.001,
                correction_method = "fdr",
                sources = c("GO:BP", "KEGG", "REAC", "HPA", "HP"))

res <- gostres$result
cat("Significant terms:", nrow(res), "\n\n")
cat("Terms per source:\n")
print(table(res$source))

# Top terms per source
for (src in c("GO:BP", "KEGG", "REAC", "HPA", "HP")) {
  cat("\n=== TOP 10", src, "===\n")
  res %>% filter(source == src) %>%
    arrange(p_value) %>% head(10) %>%
    select(term_name, p_value, intersection_size) %>%
    as.data.frame() %>% print()
}

# Save full results
res_out <- res %>%
  select(source, term_id, term_name, p_value,
         intersection_size, term_size) %>%
  arrange(source, p_value)
write.csv(res_out, "ggost_enrichment.csv", row.names = FALSE)
cat("\nSaved ggost_enrichment.csv\n")
