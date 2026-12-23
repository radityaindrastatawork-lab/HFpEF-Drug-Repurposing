#!/usr/bin/env Rscript
# ==============================================================================
# 06_drug_annotation.R
# Annotate drug candidates with Open Targets MoA and classify into tiers
# ==============================================================================
# Input:  opentargets_strict_cvd.csv, opentargets_all_drugs.csv
# Output: drugs_master_summary.csv
# ==============================================================================

library(dplyr)
library(tidyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 06_drug_annotation.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

# Load drug data (from Open Targets query — see docs/opentargets_query.md)
ot_drugs <- read.csv("opentargets_strict_cvd.csv", stringsAsFactors = FALSE)

# Build drug summary with MoA classification tiers
drug_summary <- ot_drugs %>%
  group_by(drug_name) %>%
  summarise(
    targets    = paste(unique(gene), collapse = "; "),
    broad_moa  = paste(unique(broad_moa), collapse = "; "),
    broad_phase = max(broad_phase, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(moa_class = case_when(
    grepl("calcium channel|adrenergic|angiotensin|renin|diuretic|vasodilat|nitric oxide|PPAR|SGLT|GLP|natriuretic|phosphodiesterase|Rho|endothelin|mineralocorticoid|potassium channel",
          broad_moa, ignore.case = TRUE) ~ "Cardiometabolic_direct",
    grepl("glucocorticoid|estrogen|progest|androgen|corticosteroid",
          broad_moa, ignore.case = TRUE) ~ "Hormonal_lowpriority",
    grepl("kinase inhibitor|topoisomerase|tubulin|proteasome|HDAC|antitumor|chemotherap|MDM|JAK|EGFR|glutamate",
          broad_moa, ignore.case = TRUE) ~ "Oncology_neuro_lowpriority",
    grepl("platelet|coagul|thrombin",
          broad_moa, ignore.case = TRUE) ~ "Antithrombotic",
    TRUE ~ "Other"
  ))

cat("=== DRUG SUMMARY BY MoA CLASS ===\n")
print(drug_summary %>% count(moa_class, sort = TRUE))

cat("\n=== CARDIOMETABOLIC-DIRECT (highest priority) ===\n")
print(drug_summary %>% filter(moa_class == "Cardiometabolic_direct") %>%
        select(drug_name, targets, broad_moa, broad_phase) %>%
        as.data.frame())

write.csv(drug_summary, "drugs_master_summary.csv", row.names = FALSE)
cat("\nSaved drugs_master_summary.csv\n")
