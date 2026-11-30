
#!/usr/bin/env Rscript

# ============================================================
# MODULE 01: CONSTRAINT DATA PREPARATION
#
# Primary annotation source: Ensembl
# Constraint resource: gnomAD v4.1
#
# Original combined-annotation data retained for sensitivity
# analyses.
#
# All constraint metrics and variant counts are retained
# from the same transcript record.
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# ------------------------------------------------------------
# 1. Input and output paths
# ------------------------------------------------------------

CONSTRAINT_TSV <- "gnomad.v4.1.constraint_metrics.tsv"

OUTDIR <- "gnomad_lof_discordance_out/revised"

CACHEDIR <- file.path(OUTDIR, "cache")
QCDIR <- file.path(OUTDIR, "qc")

dir.create(
  CACHEDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  QCDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(CONSTRAINT_TSV))

# ------------------------------------------------------------
# 2. Load source constraint resource
# ------------------------------------------------------------

raw <- read_tsv(
  CONSTRAINT_TSV,
  show_col_types = FALSE,
  progress = FALSE
)

required_columns <- c(
  "gene",
  "gene_id",
  "transcript",
  "canonical",
  "mane_select",
  "cds_length",
  "constraint_flags",
  "lof.oe",
  "lof.oe_ci.lower",
  "lof.oe_ci.upper",
  "syn.obs",
  "lof.obs"
)

missing_columns <- setdiff(
  required_columns,
  names(raw)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 3. Standardise transcript-level constraint data
# ------------------------------------------------------------

is_true <- function(x) {
  !is.na(x) &
    tolower(as.character(x)) %in% c("true", "1")
}

constraint_all <- raw %>%
  transmute(
    gene,
    gene_id,
    transcript,
    
    annotation_source = case_when(
      grepl("^ENST", transcript) ~ "Ensembl",
      grepl("^NM_", transcript) ~ "RefSeq NM",
      grepl("^XM_", transcript) ~ "RefSeq XM",
      TRUE ~ "Other"
    ),
    
    canonical = is_true(canonical),
    mane_select = is_true(mane_select),
    
    cds_length = as.numeric(cds_length),
    constraint_flags,
    
    oe_lof = as.numeric(lof.oe),
    oe_lof_lower = as.numeric(lof.oe_ci.lower),
    oe_lof_upper = as.numeric(lof.oe_ci.upper),
    
    loeuf = as.numeric(lof.oe_ci.upper),
    
    syn_obs = as.numeric(syn.obs),
    plof_obs = as.numeric(lof.obs)
  ) %>%
  filter(
    !is.na(gene),
    gene != "",
    !is.na(transcript),
    transcript != "",
    is.finite(oe_lof),
    is.finite(oe_lof_lower),
    is.finite(oe_lof_upper)
  ) %>%
  mutate(
    ci_width = oe_lof_upper - oe_lof_lower,
    
    point_outside_ci =
      oe_lof < oe_lof_lower |
      oe_lof > oe_lof_upper
  ) %>%
  filter(ci_width >= 0)

stopifnot(
  nrow(constraint_all) > 0,
  !anyDuplicated(constraint_all$transcript),
  all(
    constraint_all$loeuf ==
      constraint_all$oe_lof_upper
  )
)

# ------------------------------------------------------------
# 4. Define primary Ensembl transcript resource
# ------------------------------------------------------------

constraint_ensembl <- constraint_all %>%
  filter(annotation_source == "Ensembl")

stopifnot(
  nrow(constraint_ensembl) > 0,
  all(
    grepl(
      "^ENST",
      constraint_ensembl$transcript
    )
  ),
  all(!is.na(constraint_ensembl$cds_length))
)

# ------------------------------------------------------------
# 5. Select one representative transcript per gene
#
# Preference:
#   1. MANE Select
#   2. Canonical
#   3. Highest LoF o/e
#
# Transcript identifier resolves any remaining ties.
# ------------------------------------------------------------

gene_features_ensembl <- constraint_ensembl %>%
  arrange(
    gene,
    desc(mane_select),
    desc(canonical),
    desc(oe_lof),
    transcript
  ) %>%
  group_by(gene) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  mutate(
    selection_type = case_when(
      mane_select ~ "MANE Select",
      canonical ~ "Canonical",
      TRUE ~ "Highest o/e fallback"
    ),
    
    # Legacy alias for downstream script compatibility.
    # Includes essential splice-site pLoF variants.
    trunc_obs = plof_obs
  )

stopifnot(
  !anyDuplicated(gene_features_ensembl$gene),
  all(!is.na(gene_features_ensembl$cds_length))
)

# ------------------------------------------------------------
# 6. Quality-control summaries
# ------------------------------------------------------------

qc_source <- tibble(
  source_file = CONSTRAINT_TSV,
  source_md5 = unname(
    tools::md5sum(CONSTRAINT_TSV)
  ),
  raw_records = nrow(raw),
  raw_genes = n_distinct(raw$gene),
  valid_records = nrow(constraint_all),
  valid_genes = n_distinct(constraint_all$gene),
  ensembl_records = nrow(constraint_ensembl),
  ensembl_genes = n_distinct(
    constraint_ensembl$gene
  ),
  representative_genes = nrow(
    gene_features_ensembl
  )
)

qc_annotation <- constraint_all %>%
  group_by(annotation_source) %>%
  summarise(
    n_transcripts = n(),
    n_genes = n_distinct(gene),
    missing_cds = sum(is.na(cds_length)),
    outside_ci = sum(point_outside_ci),
    .groups = "drop"
  )

qc_representatives <- gene_features_ensembl %>%
  count(selection_type) %>%
  mutate(
    percentage = 100 * n / sum(n)
  )

qc_missing <- gene_features_ensembl %>%
  summarise(
    n_genes = n(),
    missing_cds = sum(is.na(cds_length)),
    missing_syn = sum(is.na(syn_obs)),
    missing_plof = sum(is.na(plof_obs)),
    missing_loeuf = sum(is.na(loeuf)),
    outside_ci = sum(point_outside_ci)
  )

# ------------------------------------------------------------
# 7. Save authoritative constraint resources
# ------------------------------------------------------------

saveRDS(
  constraint_all,
  file.path(
    CACHEDIR,
    "constraint_transcripts_all.rds"
  )
)

saveRDS(
  constraint_ensembl,
  file.path(
    CACHEDIR,
    "constraint_transcripts_ensembl.rds"
  )
)

saveRDS(
  gene_features_ensembl,
  file.path(
    CACHEDIR,
    "gene_features_ensembl.rds"
  )
)

write_csv(
  qc_source,
  file.path(QCDIR, "01_source_summary.csv")
)

write_csv(
  qc_annotation,
  file.path(QCDIR, "01_annotation_summary.csv")
)

write_csv(
  qc_representatives,
  file.path(QCDIR, "01_representative_summary.csv")
)

write_csv(
  qc_missing,
  file.path(QCDIR, "01_missing_data_summary.csv")
)

# ------------------------------------------------------------
# 8. Print validation outputs
# ------------------------------------------------------------

cat("\nSOURCE SUMMARY\n")
print(qc_source, width = Inf)

cat("\nANNOTATION SUMMARY\n")
print(qc_annotation, width = Inf)

cat("\nREPRESENTATIVE TRANSCRIPTS\n")
print(qc_representatives, width = Inf)

cat("\nMISSING DATA SUMMARY\n")
print(qc_missing, width = Inf)

cat("\nMODULE 01: COMPLETED\n")
cat("Outputs saved to:", OUTDIR, "\n")
