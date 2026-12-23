#!/usr/bin/env Rscript
# ==============================================================================
# 04_signor_distances.R
# Compute shortest-path distances from hub proteins to disease phenotypes
# using the SIGNOR directed signaling network
# ==============================================================================
# Input:  centrality_shortlist_hpa.csv, all_data_11_08_26.tsv (SIGNOR)
# Output: signor_all_distances.csv, signor_shortlist.csv,
#         signor_phenotype_bonferroni.csv, signor_phenotype_summary.csv
# ==============================================================================

library(dplyr)
library(tidyr)
library(igraph)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 04_signor_distances.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

# ---- 1. Load SIGNOR interactome ----
signor <- read.delim("all_data_11_08_26.tsv", stringsAsFactors = FALSE,
                     quote = "", fill = TRUE)
cat("SIGNOR interactions:", nrow(signor), "\n")

# ---- 2. Build weighted directed graph (d = 1 - SCORE) ----
edges <- signor %>%
  filter(!is.na(SCORE), !is.na(ENTITYA), !is.na(ENTITYB),
         ENTITYA != "", ENTITYB != "", ENTITYA != ENTITYB) %>%
  mutate(distance = 1 - SCORE) %>%
  filter(distance >= 0, distance <= 1) %>%
  select(from = ENTITYA, to = ENTITYB, weight = distance)

g <- graph_from_data_frame(edges, directed = TRUE)
cat("Graph:", vcount(g), "nodes,", ecount(g), "edges\n")

# ---- 3. Load hubs ----
shortlist <- read.csv("centrality_shortlist_hpa.csv", stringsAsFactors = FALSE)
proteins <- unique(shortlist$display.name)
proteins <- proteins[!is.na(proteins) & proteins != ""]

in_signor <- proteins[proteins %in% V(g)$name]
not_in_signor <- proteins[!proteins %in% V(g)$name]
cat("Hubs in SIGNOR:", length(in_signor), "/", length(proteins),
    " (", round(100 * length(in_signor) / length(proteins), 1), "%)\n", sep = "")
write.csv(data.frame(gene = not_in_signor),
          "hubs_not_in_signor.csv", row.names = FALSE)

# ---- 4. Define phenotype groups ----
phenotype_groups <- list(
  Proliferation   = "Proliferation",
  Cell_death      = c("Apoptosis", "Cell_death"),
  Differentiation = "Differentiation",
  Glycolysis      = "Glycolysis",
  Inflammation    = "Inflammation",
  Angiogenesis    = "Angiogenesis",
  DNA_repair      = "DNA_repair"
)

# ---- 5. Compute shortest-path distances ----
results <- data.frame(gene = in_signor, stringsAsFactors = FALSE)
for (phen_name in names(phenotype_groups)) {
  phen_nodes <- phenotype_groups[[phen_name]]
  phen_nodes <- phen_nodes[phen_nodes %in% V(g)$name]
  dmat <- distances(g, v = in_signor, to = phen_nodes,
                    mode = "out", weights = E(g)$weight)
  min_d <- apply(dmat, 1, function(row) {
    row[!is.finite(row)] <- NA
    if (all(is.na(row))) NA_real_ else min(row, na.rm = TRUE)
  })
  results[[phen_name]] <- min_d
}

phen_cols <- names(phenotype_groups)
results$n_reached <- rowSums(!is.na(results[, phen_cols]))
results$mean_distance <- apply(results[, phen_cols], 1, function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) NA_real_ else mean(x)
})

# Merge centrality + HPA info
results <- results %>%
  left_join(shortlist %>% select(display.name, n_lists, DC, BC, EC,
                                 HPA_heart_elevated),
            by = c("gene" = "display.name"))

# ---- 6. Filter proteins reaching >= 5 phenotypes ----
final <- results %>%
  filter(n_reached >= 5) %>%
  arrange(desc(n_reached), mean_distance)

cat("\n=== RESULTS ===\n")
cat("Reaching >=5 phenotypes:", nrow(final), "\n")
cat("  7/7:", sum(final$n_reached == 7),
    " | 6/7:", sum(final$n_reached == 6),
    " | 5/7:", sum(final$n_reached == 5), "\n")

write.csv(results, "signor_all_distances.csv", row.names = FALSE)
write.csv(final,   "signor_shortlist.csv",     row.names = FALSE)

# ---- 7. Statistical tests ----
long_dist <- results %>%
  select(gene, all_of(phen_cols)) %>%
  pivot_longer(cols = all_of(phen_cols),
               names_to = "phenotype", values_to = "distance") %>%
  filter(!is.na(distance))

kw <- kruskal.test(distance ~ phenotype, data = long_dist)
cat("\nKruskal-Wallis:\n")
print(kw)

pw <- pairwise.wilcox.test(long_dist$distance, long_dist$phenotype,
                           p.adjust.method = "bonferroni")
cat("\nPairwise Wilcoxon, Bonferroni-corrected:\n")
print(pw)

write.csv(as.data.frame(pw$p.value), "signor_phenotype_bonferroni.csv")

phen_summary <- long_dist %>%
  group_by(phenotype) %>%
  summarise(mean = mean(distance), sd = sd(distance),
            median = median(distance), n = n()) %>%
  arrange(mean)
write.csv(phen_summary, "signor_phenotype_summary.csv", row.names = FALSE)
