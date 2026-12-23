#!/usr/bin/env Rscript
# ==============================================================================
# 08_master_tables.R
# Generate consolidated master tables for the analysis
# ==============================================================================
# Input:  centrality_shortlist_hpa.csv, signor_all_distances.csv,
#         opentargets_strict_cvd.csv, drugs_master_summary.csv
# Output: MASTER_protein_table.csv, MASTER_drug_table.csv,
#         MASTER_target_summary.csv
# ==============================================================================

library(dplyr)
library(tidyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 08_master_tables.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

# ============================================================
# MASTER TABLE 1 - Protein-level (all hubs)
# ============================================================

hubs     <- read.csv("centrality_shortlist_hpa.csv", stringsAsFactors = FALSE)
sig_dist <- read.csv("signor_all_distances.csv",     stringsAsFactors = FALSE)
ot_drugs <- read.csv("opentargets_strict_cvd.csv",   stringsAsFactors = FALSE)

drug_by_gene <- ot_drugs %>%
  group_by(gene) %>%
  summarise(n_drugs = n_distinct(drug_name),
            drugs = paste(unique(drug_name), collapse = "; "),
            .groups = "drop")

master_protein <- hubs %>%
  select(gene_ensp = gene, gene = display.name,
         n_lists, DC, BC, EC,
         HPA_heart_elevated, HPA_tissue_expression) %>%
  left_join(sig_dist %>% select(gene, Proliferation, Cell_death,
                                Differentiation, Glycolysis, Inflammation,
                                Angiogenesis, DNA_repair,
                                n_reached, mean_distance),
            by = "gene") %>%
  left_join(drug_by_gene, by = "gene") %>%
  mutate(n_drugs       = ifelse(is.na(n_drugs), 0, n_drugs),
         has_drug      = n_drugs > 0,
         in_signor     = !is.na(n_reached),
         reaches_5plus = !is.na(n_reached) & n_reached >= 5) %>%
  arrange(desc(has_drug), desc(reaches_5plus), desc(DC))

write.csv(master_protein, "MASTER_protein_table.csv", row.names = FALSE)

cat("=== MASTER PROTEIN TABLE ===\n")
cat("Total hubs:", nrow(master_protein), "\n")
cat("In SIGNOR:", sum(master_protein$in_signor), "\n")
cat("Reach >=5 phenotypes:", sum(master_protein$reaches_5plus, na.rm = TRUE), "\n")
cat("HPA heart-elevated:", sum(master_protein$HPA_heart_elevated), "\n")
cat("With CVD drug hits:", sum(master_protein$has_drug), "\n\n")

# ============================================================
# MASTER TABLE 2 - Drug-level (tiered candidates)
# ============================================================

drug_master <- read.csv("drugs_master_summary.csv", stringsAsFactors = FALSE)

tier_order <- c("Cardiometabolic_direct", "Antithrombotic",
                "Hormonal_lowpriority", "Oncology_neuro_lowpriority", "Other")
drug_master <- drug_master %>%
  mutate(moa_class = factor(moa_class, levels = tier_order)) %>%
  arrange(moa_class, targets, drug_name)

write.csv(drug_master, "MASTER_drug_table.csv", row.names = FALSE)

cat("=== MASTER DRUG TABLE ===\n")
print(drug_master %>% count(moa_class, name = "n_drugs"))

# ============================================================
# MASTER TABLE 3 - Target-level summary
# ============================================================

target_master <- ot_drugs %>%
  group_by(gene) %>%
  summarise(n_drugs = n_distinct(drug_name), .groups = "drop") %>%
  left_join(master_protein %>%
              select(gene, DC, BC, EC, n_reached, mean_distance,
                     HPA_heart_elevated),
            by = "gene") %>%
  arrange(desc(n_drugs))

write.csv(target_master, "MASTER_target_summary.csv", row.names = FALSE)

cat("\n=== TARGET SUMMARY (drug-bearing targets) ===\n")
print(as.data.frame(target_master))

cat("\n=== PIPELINE COMPLETE ===\n")
