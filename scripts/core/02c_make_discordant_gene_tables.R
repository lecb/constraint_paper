
#!/usr/bin/env Rscript

# ============================================================
# MODULE 02: TABLE 1 AND SUPPLEMENTARY TABLE S1
#
# Constraint metrics from the authoritative
# Ensembl-only discordant gene selection.
#
# Variant-level QC columns will be added after
# validation of the variant-level analyses.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")

dir.create(
  TABLE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Load authoritative selection
# ------------------------------------------------------------

primary <- readRDS(
  file.path(
    CACHE_DIR,
    "selection_primary_ensembl.rds"
  )
)

selected <- primary$selected

stopifnot(
  nrow(selected) == 32,
  !anyDuplicated(selected$gene),
  all(selected$loeuf < 0.2),
  all(selected$ci_width <= primary$ci_cutoff),
  all(selected$oe_lof >= primary$oe_cutoff)
)

# ------------------------------------------------------------
# 2. Complete supplementary table
# ------------------------------------------------------------

supp_table1 <- selected %>%
  arrange(desc(oe_lof), gene) %>%
  mutate(rank = row_number()) %>%
  transmute(
    Rank = rank,
    Gene = gene,
    Ensembl_gene_ID = gene_id,
    Driving_transcript = transcript,
    MANE_Select = mane_select,
    Canonical = canonical,
    CDS_length = cds_length,
    LOEUF = loeuf,
    LoF_oe = oe_lof,
    CI_lower = oe_lof_lower,
    CI_upper = oe_lof_upper,
    CI_width = ci_width,
    Observed_pLoF = plof_obs,
    Observed_synonymous = syn_obs,
    Constraint_flags = constraint_flags
  )

# ------------------------------------------------------------
# 3. Main Table 1: top 15 discordant genes
# ------------------------------------------------------------

table1 <- supp_table1 %>%
  slice_head(n = 15) %>%
  transmute(
    Rank,
    Gene,
    `Ensembl transcript` = Driving_transcript,
    LOEUF = sprintf("%.3f", LOEUF),
    `LoF o/e` = sprintf("%.3f", LoF_oe),
    `90% CI` = sprintf(
      "%.3f–%.3f",
      CI_lower,
      CI_upper
    ),
    `MANE Select` = if_else(
      MANE_Select, "Yes", "No"
    ),
    `Observed pLoF variants` = Observed_pLoF
  )

# ------------------------------------------------------------
# 4. Validation
# ------------------------------------------------------------

stopifnot(
  nrow(supp_table1) == 32,
  nrow(table1) == 15,
  !anyDuplicated(supp_table1$Gene),
  setequal(supp_table1$Gene, selected$gene),
  all(diff(supp_table1$LoF_oe) <= 0)
)

# ------------------------------------------------------------
# 5. Export tables
# ------------------------------------------------------------

write_csv(
  table1,
  file.path(
    TABLE_DIR,
    "Table_01_discordant_genes.csv"
  )
)

write_csv(
  supp_table1,
  file.path(
    TABLE_DIR,
    "Table_S01_discordant_genes_all.csv"
  )
)

# ------------------------------------------------------------
# 6. Report validation
# ------------------------------------------------------------

cat("\nTABLE 1: TOP 15 DISCORDANT GENES\n")

print(
  table1,
  n = Inf,
  width = Inf
)

cat("\nSUPPLEMENTARY TABLE S1 SUMMARY\n")

supp_table1 %>%
  summarise(
    n_genes = n(),
    n_mane_select = sum(MANE_Select),
    n_canonical = sum(Canonical),
    min_loeuf = min(LOEUF),
    max_loeuf = max(LOEUF),
    min_oe = min(LoF_oe),
    max_oe = max(LoF_oe),
    min_ci_width = min(CI_width),
    max_ci_width = max(CI_width)
  ) %>%
  print(width = Inf)

cat("\nTABLE VALIDATION PASSED\n")
cat("Outputs saved to:", TABLE_DIR, "\n")
