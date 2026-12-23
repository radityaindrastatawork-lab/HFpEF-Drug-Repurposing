#!/usr/bin/env Rscript
# ==============================================================================
# 03_hpa_annotation.R
# Annotate hub proteins with Human Protein Atlas tissue expression data
# ==============================================================================
# Input:  centrality_shortlist.csv, proteinatlas.tsv
# Output: centrality_shortlist_hpa.csv, hub_ids.txt
# ==============================================================================

library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 03_hpa_annotation.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

# Load HPA data
hpa <- read.delim("proteinatlas.tsv", stringsAsFactors = FALSE,
                  quote = "", fill = TRUE)

# Strip surrounding quotes
hpa[] <- lapply(hpa, function(col) {
  if (is.character(col)) gsub('^"|"$', '', col) else col
})

# Heart-elevated genes
hpa_heart <- hpa %>%
  filter(X.RNA.tissue.specificity. %in% c("Tissue enriched",
                                          "Group enriched",
                                          "Tissue enhanced"),
         grepl("[Hh]eart", X.RNA.tissue.specific.nTPM.))

cat("HPA heart-elevated genes:", nrow(hpa_heart), "\n")

# Load shortlist and annotate
shortlist <- read.csv("centrality_shortlist.csv", stringsAsFactors = FALSE)

shortlist <- shortlist %>%
  mutate(
    HPA_heart_elevated    = display.name %in% hpa_heart$Gene,
    HPA_tissue_specificity = hpa$X.RNA.tissue.specificity.[match(display.name, hpa$Gene)],
    HPA_tissue_expression  = hpa$X.RNA.tissue.specific.nTPM.[match(display.name, hpa$Gene)]
  )

n_heart <- sum(shortlist$HPA_heart_elevated)
cat("Of", nrow(shortlist), "hubs, HPA heart-elevated:", n_heart,
    " (", round(100 * n_heart / nrow(shortlist), 1), "%)\n", sep = "")

cat("\nHeart-elevated hubs:\n")
print(shortlist %>% filter(HPA_heart_elevated) %>%
        select(display.name, n_lists, DC, BC, EC, HPA_tissue_expression))

write.csv(shortlist, "centrality_shortlist_hpa.csv", row.names = FALSE)
cat("\nSaved centrality_shortlist_hpa.csv\n")

# Export hub IDs for downstream tools
writeLines(shortlist$gene, "hub_ids.txt")
cat("Wrote", nrow(shortlist), "IDs to hub_ids.txt\n")
