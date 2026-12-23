#!/usr/bin/env Rscript
# ==============================================================================
# 07_directionality_verification.R
# Verify drug-target directionality using Open Targets MoA API
# ==============================================================================
# Input:  drugs_directionality.csv, opentargets_all_drugs.csv
# Output: drugs_opentargets_verified.csv
# ==============================================================================

library(httr)
library(jsonlite)
library(dplyr)
library(purrr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage: Rscript 07_directionality_verification.R <working_directory>\n")
  quit(status = 1)
}

setwd(args[1])

ot_url <- "https://api.platform.opentargets.org/api/v4/graphql"

moa_query <- '
query drugMoA($chemblId: String!) {
  drug(chemblId: $chemblId) {
    mechanismsOfAction {
      rows {
        actionType
        mechanismOfAction
        targets { approvedSymbol }
      }
    }
  }
}'

drugs <- read.csv("drugs_directionality.csv", stringsAsFactors = FALSE)
all_ot <- read.csv("opentargets_all_drugs.csv", stringsAsFactors = FALSE)
drugs <- drugs %>%
  left_join(all_ot %>% select(drug_name, drug_id) %>% distinct(),
            by = "drug_name")

safe <- function(x) if (is.null(x) || length(x) == 0) NA_character_ else as.character(x)

rows_out <- list()
for (i in seq_len(nrow(drugs))) {
  d <- drugs[i, ]
  cat(sprintf("[%d/%d] %s / %s ... ", i, nrow(drugs), d$drug_name, d$gene))
  if (is.na(d$drug_id)) { cat("no ID\n"); next }

  r <- POST(ot_url,
            body = toJSON(list(query = moa_query,
                               variables = list(chemblId = d$drug_id)),
                          auto_unbox = TRUE),
            content_type_json())
  if (status_code(r) != 200) { cat("api fail\n"); next }

  mech <- content(r, as = "parsed")$data$drug$mechanismsOfAction$rows
  found <- FALSE
  for (m in mech) {
    for (t in m$targets) {
      if (!is.null(t$approvedSymbol) && t$approvedSymbol == d$gene) {
        rows_out[[length(rows_out) + 1]] <- data.frame(
          drug_name        = d$drug_name,
          gene             = d$gene,
          pipeline_action  = d$drug_action,
          OT_actionType    = safe(m$actionType),
          OT_moa           = safe(m$mechanismOfAction),
          stringsAsFactors = FALSE)
        found <- TRUE
      }
    }
  }
  cat(if (found) "ok\n" else "no match for target\n")
  Sys.sleep(0.1)
}

verified <- bind_rows(rows_out) %>%
  mutate(
    verified_direction = case_when(
      grepl("ANTAGONIST|INHIBITOR|BLOCKER|NEGATIVE", OT_actionType, ignore.case = TRUE) ~ "INHIBITS",
      grepl("AGONIST|ACTIVATOR|OPENER|POSITIVE",    OT_actionType, ignore.case = TRUE) ~ "ACTIVATES",
      TRUE ~ "unclear"),
    matches = pipeline_action == verified_direction
  )

cat("\n=== VERIFIED ===\n")
print(as.data.frame(verified %>% select(drug_name, gene, pipeline_action,
                                        OT_actionType, verified_direction, matches)))

write.csv(verified, "drugs_opentargets_verified.csv", row.names = FALSE)
cat("\nSaved drugs_opentargets_verified.csv\n")
