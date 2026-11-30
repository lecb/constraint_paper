
#!/usr/bin/env Rscript

# ============================================================
# MODULE 02: SELECTION OF ULTRA-CONSTRAINED AND DISCORDANT GENES
#
# Primary analysis:
#   Ensembl transcript records only
#
# Sensitivity analysis:
#   Combined Ensembl and RefSeq transcript records
#
# Selection is performed at transcript level before
# collapsing qualifying transcripts to unique genes.
#
# Requires:
#   01a_prepare_constraint_data.R
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ------------------------------------------------------------
# 1. Input and output paths
# ------------------------------------------------------------

OUTDIR <- "gnomad_lof_discordance_out/revised"

CACHEDIR <- file.path(OUTDIR, "cache")
QCDIR <- file.path(OUTDIR, "qc")
TABDIR <- file.path(OUTDIR, "tables")

dir.create(TABDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QCDIR, recursive = TRUE, showWarnings = FALSE)

constraint_ensembl <- readRDS(
  file.path(
    CACHEDIR,
    "constraint_transcripts_ensembl.rds"
  )
)

constraint_all <- readRDS(
  file.path(
    CACHEDIR,
    "constraint_transcripts_all.rds"
  )
)

gene_features <- readRDS(
  file.path(
    CACHEDIR,
    "gene_features_ensembl.rds"
  )
)

# ------------------------------------------------------------
# 2. Prespecified selection thresholds
# ------------------------------------------------------------

LOEUF_CUTOFF <- 0.2
CI_PERCENTILE <- 0.75
OE_PERCENTILE <- 0.95

# ------------------------------------------------------------
# 3. Reusable transcript-first selection function
# ------------------------------------------------------------

select_discordant <- function(dat) {
  
  # Initial ultra-constrained transcript universe
  
  initial <- dat %>%
    filter(loeuf < LOEUF_CUTOFF)
  
  stopifnot(nrow(initial) > 0)
  
  # Precision filtering
  
  ci_cutoff <- quantile(
    initial$ci_width,
    probs = CI_PERCENTILE,
    type = 7,
    names = FALSE
  )
  
  retained <- initial %>%
    filter(ci_width <= ci_cutoff)
  
  stopifnot(nrow(retained) > 0)
  
  # Identify upper-tail LoF o/e transcripts
  
  oe_cutoff <- quantile(
    retained$oe_lof,
    probs = OE_PERCENTILE,
    type = 7,
    names = FALSE
  )
  
  qualifying <- retained %>%
    filter(oe_lof >= oe_cutoff)
  
  # Retain one discordance-driving transcript per gene
  # Transcript identifier resolves remaining ties.
  
  selected <- qualifying %>%
    arrange(
      gene,
      desc(oe_lof),
      transcript
    ) %>%
    group_by(gene) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    arrange(desc(oe_lof), gene)
  
  # Define authoritative gene membership
  
  membership <- retained %>%
    group_by(gene) %>%
    summarise(
      n_precision_tx = n_distinct(transcript),
      .groups = "drop"
    ) %>%
    left_join(
      initial %>%
        group_by(gene) %>%
        summarise(
          n_ultraconstrained_tx =
            n_distinct(transcript),
          .groups = "drop"
        ),
      by = "gene"
    ) %>%
    mutate(
      is_discordant = gene %in% selected$gene,
      
      group = if_else(
        is_discordant,
        "Discordant",
        "Background"
      )
    ) %>%
    arrange(desc(is_discordant), gene)
  
  # Internal validation
  
  stopifnot(
    !anyDuplicated(membership$gene),
    !anyDuplicated(selected$gene),
    all(selected$gene %in% membership$gene),
    all(selected$loeuf < LOEUF_CUTOFF),
    all(selected$ci_width <= ci_cutoff),
    all(selected$oe_lof >= oe_cutoff),
    sum(membership$is_discordant) == nrow(selected)
  )
  
  list(
    initial = initial,
    retained = retained,
    qualifying = qualifying,
    selected = selected,
    membership = membership,
    ci_cutoff = ci_cutoff,
    oe_cutoff = oe_cutoff
  )
}

# ------------------------------------------------------------
# 4. Primary and sensitivity selections
# ------------------------------------------------------------

primary <- select_discordant(constraint_ensembl)

combined <- select_discordant(constraint_all)

# ------------------------------------------------------------
# 5. Summarise both selection strategies
# ------------------------------------------------------------

summarise_selection <- function(x, label) {
  
  tibble(
    analysis = label,
    
    loeuf_cutoff = LOEUF_CUTOFF,
    ci_percentile = CI_PERCENTILE,
    oe_percentile = OE_PERCENTILE,
    
    initial_transcripts = nrow(x$initial),
    initial_genes = n_distinct(x$initial$gene),
    
    ci_width_cutoff = x$ci_cutoff,
    
    retained_transcripts = nrow(x$retained),
    retained_genes = n_distinct(x$retained$gene),
    
    oe_cutoff = x$oe_cutoff,
    
    qualifying_transcripts = nrow(x$qualifying),
    
    discordant_genes = sum(
      x$membership$is_discordant
    ),
    
    background_genes = sum(
      !x$membership$is_discordant
    )
  )
}

qc_selection <- bind_rows(
  summarise_selection(
    primary,
    "Primary: Ensembl only"
  ),
  
  summarise_selection(
    combined,
    "Sensitivity: combined annotations"
  )
)

# ------------------------------------------------------------
# 6. Reproduce previously audited primary denominators
# ------------------------------------------------------------

stopifnot(
  nrow(primary$initial) == 2122,
  n_distinct(primary$initial$gene) == 510,
  
  nrow(primary$retained) == 1591,
  nrow(primary$membership) == 360,
  
  nrow(primary$qualifying) == 80,
  nrow(primary$selected) == 32,
  
  sum(!primary$membership$is_discordant) == 328,
  
  !any(primary$initial$point_outside_ci)
)

# Reproduce combined-annotation denominators

stopifnot(
  n_distinct(combined$initial$gene) == 544,
  nrow(combined$membership) == 376,
  nrow(combined$selected) == 35
)

# Verify exact historical discordant gene membership

historical_file <- "cache/discordant_35.rds"

if (file.exists(historical_file)) {
  
  historical <- readRDS(historical_file)
  
  stopifnot(
    setequal(
      combined$selected$gene,
      historical$Gene[historical$is_discordant]
    )
  )
}

# ------------------------------------------------------------
# 7. Validate representative transcript availability
# ------------------------------------------------------------

primary_features <- primary$membership %>%
  left_join(
    gene_features,
    by = "gene"
  )

stopifnot(
  nrow(primary_features) == 360,
  !anyDuplicated(primary_features$gene),
  all(!is.na(primary_features$transcript)),
  all(!is.na(primary_features$cds_length))
)

qc_representatives <- primary_features %>%
  group_by(group, selection_type) %>%
  summarise(
    n_genes = n(),
    .groups = "drop"
  )

qc_availability <- primary_features %>%
  group_by(group) %>%
  summarise(
    n_genes = n(),
    
    missing_syn = sum(
      !is.finite(syn_obs)
    ),
    
    missing_plof = sum(
      !is.finite(plof_obs)
    ),
    
    missing_cds = sum(
      !is.finite(cds_length)
    ),
    
    representative_loeuf_ge_02 = sum(
      loeuf >= LOEUF_CUTOFF
    ),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 8. Compare annotation-source strategies
# ------------------------------------------------------------

annotation_overlap <- full_join(
  combined$membership %>%
    select(
      gene,
      combined_group = group
    ),
  
  primary$membership %>%
    select(
      gene,
      ensembl_group = group
    ),
  
  by = "gene"
) %>%
  mutate(
    combined_group = coalesce(
      combined_group,
      "Not eligible"
    ),
    
    ensembl_group = coalesce(
      ensembl_group,
      "Not eligible"
    )
  ) %>%
  arrange(gene)

qc_overlap <- annotation_overlap %>%
  count(
    combined_group,
    ensembl_group
  )

# ------------------------------------------------------------
# 9. Save authoritative primary analytical resources
# ------------------------------------------------------------

saveRDS(
  primary,
  file.path(
    CACHEDIR,
    "selection_primary_ensembl.rds"
  )
)

saveRDS(
  primary$membership,
  file.path(
    CACHEDIR,
    "primary_gene_membership.rds"
  )
)

saveRDS(
  primary_features,
  file.path(
    CACHEDIR,
    "primary_gene_features.rds"
  )
)

saveRDS(
  primary$selected,
  file.path(
    CACHEDIR,
    "discordant_driving_transcripts.rds"
  )
)

# ------------------------------------------------------------
# 10. Save annotation-source sensitivity resources
# ------------------------------------------------------------

saveRDS(
  combined,
  file.path(
    CACHEDIR,
    "selection_combined_annotations.rds"
  )
)

# ------------------------------------------------------------
# 11. Export selection data and quality-control tables
# ------------------------------------------------------------

write_csv(
  primary$membership,
  file.path(
    TABDIR,
    "primary_gene_membership.csv"
  )
)

write_csv(
  primary$selected,
  file.path(
    TABDIR,
    "discordant_driving_transcripts.csv"
  )
)

write_csv(
  qc_selection,
  file.path(
    QCDIR,
    "02_selection_summary.csv"
  )
)

write_csv(
  qc_representatives,
  file.path(
    QCDIR,
    "02_representative_transcripts.csv"
  )
)

write_csv(
  qc_availability,
  file.path(
    QCDIR,
    "02_data_availability.csv"
  )
)

write_csv(
  annotation_overlap,
  file.path(
    QCDIR,
    "02_annotation_source_overlap.csv"
  )
)

# ------------------------------------------------------------
# 12. Print validation results
# ------------------------------------------------------------

cat("\nSELECTION SUMMARY\n")
print(qc_selection, width = Inf)

cat("\nREPRESENTATIVE TRANSCRIPTS\n")
print(qc_representatives, width = Inf)

cat("\nPRIMARY DATA AVAILABILITY\n")
print(qc_availability, width = Inf)

cat("\nANNOTATION SOURCE OVERLAP\n")
print(qc_overlap, n = Inf)

cat("\nDISCORDANT GENES\n")
print(
  primary$selected %>%
    select(
      gene,
      transcript,
      loeuf,
      oe_lof,
      ci_width
    ),
  n = Inf,
  width = Inf
)

cat("\nEXACT SELECTION THRESHOLDS\n")

cat(
  "CI width threshold:",
  format(primary$ci_cutoff, digits = 15),
  "\n"
)

cat(
  "LoF o/e threshold:",
  format(primary$oe_cutoff, digits = 15),
  "\n"
)

cat("\nMODULE 02: SELECTION VALIDATION PASSED\n")

cat("Outputs saved to:", OUTDIR, "\n")
