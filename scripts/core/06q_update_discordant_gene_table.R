
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06q: COMPLETE MAIN TABLE 1
#
# Preserve discordance-driving transcript metrics.
# Append representative-transcript variant characteristics.
#
# IMPORTANT:
# Driving and representative transcripts may differ.
# Do not overwrite driving-transcript constraint counts.
#
# No new statistical analyses.
# No changes to frozen analytical populations.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

TABLE1_PATH <- file.path(
  TABLE_DIR,
  "Table_01_discordant_genes.csv"
)

BACKUP_PATH <- file.path(
  TABLE_DIR,
  "Table_01_discordant_genes_pre06q.csv"
)

DRIVING_PATH <- file.path(
  CACHE_DIR,
  "discordant_driving_transcripts.rds"
)

CHARACTERISATION_PATH <- file.path(
  CACHE_DIR,
  "06_primary_variant_characterisation.rds"
)

FINAL_PATH <- file.path(
  CACHE_DIR,
  "06_constraint_aligned_variants_final.rds"
)

stopifnot(
  all(file.exists(c(
    TABLE1_PATH,
    DRIVING_PATH,
    CHARACTERISATION_PATH,
    FINAL_PATH
  )))
)

input_paths <- c(
  DRIVING_PATH,
  CHARACTERISATION_PATH,
  FINAL_PATH
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

# ------------------------------------------------------------
# 2. Load validated analytical resources
# ------------------------------------------------------------

driving <- readRDS(DRIVING_PATH)

x <- readRDS(CHARACTERISATION_PATH)

final <- readRDS(FINAL_PATH)

stopifnot(
  
  isTRUE(
    x$validation_summary$
      baseline_characterisation_complete
  ),
  
  isTRUE(
    final$validation_summary$
      full_constraint_reconciliation_signed_off
  ),
  
  nrow(driving) == 32L,
  
  !anyDuplicated(driving$gene),
  
  nrow(x$gene_summary) == 360L,
  
  !anyDuplicated(x$gene_summary$gene),
  
  nrow(final$primary_plof) == 4394L
)

# ------------------------------------------------------------
# 3. Load original Table 1
#
# Retain original table on subsequent runs.
# ------------------------------------------------------------

EXPECTED_COLUMNS <- c(
  
  "Rank",
  
  "Gene",
  
  "Ensembl transcript",
  
  "LOEUF",
  
  "LoF o/e",
  
  "90% CI",
  
  "MANE Select",
  
  "Observed pLoF variants"
)

if (file.exists(BACKUP_PATH)) {
  
  original <- readr::read_csv(
    
    BACKUP_PATH,
    
    show_col_types = FALSE
  )
  
} else {
  
  original <- readr::read_csv(
    
    TABLE1_PATH,
    
    show_col_types = FALSE
  )
}

stopifnot(
  
  identical(
    names(original),
    EXPECTED_COLUMNS
  ),
  
  nrow(original) == 15L,
  
  !anyDuplicated(original$Gene),
  
  all(original$Rank == seq_len(15L)),
  
  !anyNA(original),
  
  all(original$Gene %in% driving$gene)
)

cat("\nCHECK 1: ORIGINAL TABLE 1 SCHEMA VERIFIED\n")

# ------------------------------------------------------------
# 4. Validate original driving-transcript metrics
# ------------------------------------------------------------

driving_reference <- driving %>%
  
  dplyr::transmute(
    
    Gene = gene,
    
    validated_driving_transcript =
      transcript,
    
    validated_driving_plof =
      plof_obs,
    
    validated_driving_loeuf =
      loeuf,
    
    validated_driving_oe =
      oe_lof
  )

driving_check <- original %>%
  
  dplyr::left_join(
    
    driving_reference,
    
    by = "Gene"
  )

stopifnot(
  
  nrow(driving_check) == 15L,
  
  !anyNA(driving_check),
  
  all(
    
    driving_check$`Ensembl transcript` ==
      
      driving_check$validated_driving_transcript
  ),
  
  all(
    
    driving_check$`Observed pLoF variants` ==
      
      driving_check$validated_driving_plof
  ),
  
  all(
    
    abs(
      
      driving_check$LOEUF -
        
        driving_check$validated_driving_loeuf
      
    ) <= 0.000501
  ),
  
  all(
    
    abs(
      
      driving_check$`LoF o/e` -
        
        driving_check$validated_driving_oe
      
    ) <= 0.000501
  )
)

cat("\nCHECK 2: ORIGINAL DRIVING TRANSCRIPT METRICS VERIFIED\n")

# ------------------------------------------------------------
# 5. Prepare representative-transcript characteristics
# ------------------------------------------------------------

representative <- x$gene_summary %>%
  
  dplyr::filter(
    
    group == "Discordant"
  ) %>%
  
  dplyr::transmute(
    
    Gene = gene,
    
    representative_transcript =
      transcript,
    
    representative_plof =
      n_plof,
    
    representative_synonymous =
      frozen_synonymous,
    
    stop_gained =
      n_stop_gained,
    
    splice_acceptor =
      n_splice_acceptor,
    
    splice_donor =
      n_splice_donor,
    
    essential_splice =
      n_essential_splice,
    
    singletons =
      n_singletons,
    
    flagged =
      n_flagged,
    
    singleton_percent =
      100 * proportion_singleton,
    
    flagged_percent =
      100 * proportion_flagged,
    
    cumulative_AC,
    
    median_AF,
    
    maximum_AF,
    
    n_homozygous_variants
  )

stopifnot(
  
  nrow(representative) == 32L,
  
  !anyDuplicated(representative$Gene),
  
  sum(representative$representative_plof) ==
    1052L,
  
  sum(representative$representative_synonymous) ==
    36320,
  
  sum(representative$stop_gained) ==
    709L,
  
  sum(representative$essential_splice) ==
    343L,
  
  sum(representative$singletons) ==
    838L,
  
  sum(representative$flagged) ==
    72L,
  
  all(
    
    representative$stop_gained +
      
      representative$essential_splice ==
      
      representative$representative_plof
  ),
  
  all(
    
    representative$splice_acceptor +
      
      representative$splice_donor ==
      
      representative$essential_splice
  ),
  
  all(representative$n_homozygous_variants == 0L)
)

# ------------------------------------------------------------
# 6. Verify against authoritative variant-level data
# ------------------------------------------------------------

independent_counts <- final$primary_plof %>%
  
  dplyr::filter(
    group == "Discordant"
  ) %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    requested_transcript
  ) %>%
  
  dplyr::summarise(
    
    independently_counted_plof =
      dplyr::n(),
    
    independently_counted_stop =
      sum(has_stop_gained),
    
    independently_counted_splice =
      
      sum(
        
        has_splice_acceptor |
          
          has_splice_donor
      ),
    
    independently_counted_singletons =
      sum(AC == 1),
    
    independently_counted_flags =
      sum(loftee_flagged),
    
    .groups = "drop"
  )

representative_check <- representative %>%
  
  dplyr::left_join(
    
    independent_counts,
    
    by = c(
      
      "Gene" = "requested_gene",
      
      "representative_transcript" =
        "requested_transcript"
    )
  )

stopifnot(
  
  nrow(representative_check) == 32L,
  
  !anyNA(representative_check),
  
  all(
    
    representative_check$representative_plof ==
      
      representative_check$independently_counted_plof
  ),
  
  all(
    
    representative_check$stop_gained ==
      
      representative_check$independently_counted_stop
  ),
  
  all(
    
    representative_check$essential_splice ==
      
      representative_check$independently_counted_splice
  ),
  
  all(
    
    representative_check$singletons ==
      
      representative_check$independently_counted_singletons
  ),
  
  all(
    
    representative_check$flagged ==
      
      representative_check$independently_counted_flags
  )
)

cat("\nCHECK 3: REPRESENTATIVE VARIANT COUNTS VERIFIED\n")

# ------------------------------------------------------------
# 7. Combine identification and characterisation metrics
# ------------------------------------------------------------

combined <- original %>%
  
  dplyr::rename(
    
    `Driving transcript` =
      `Ensembl transcript`,
    
    `Driving LOEUF` =
      LOEUF,
    
    `Driving LoF o/e` =
      `LoF o/e`,
    
    `Driving 90% CI` =
      `90% CI`,
    
    `Driving MANE Select` =
      `MANE Select`,
    
    `Driving observed pLoF` =
      `Observed pLoF variants`
  ) %>%
  
  dplyr::left_join(
    
    representative,
    
    by = "Gene"
  ) %>%
  
  dplyr::mutate(
    
    same_transcript =
      
      `Driving transcript` ==
      representative_transcript
  )

stopifnot(
  
  nrow(combined) == 15L,
  
  !anyNA(combined),
  
  identical(
    combined$Gene,
    original$Gene
  ),
  
  identical(
    combined$Rank,
    original$Rank
  ),
  
  all(
    
    combined$`Driving observed pLoF`[
      combined$same_transcript
    ] ==
      
      combined$representative_plof[
        combined$same_transcript
      ]
  )
)

# ------------------------------------------------------------
# 8. Construct table-ready columns
#
# Retain unrounded numerical values in QC data.
# Round percentages only in manuscript-facing CSV.
# ------------------------------------------------------------

table1 <- combined %>%
  
  dplyr::transmute(
    
    Rank,
    
    Gene,
    
    `Driving transcript`,
    
    `Driving LOEUF`,
    
    `Driving LoF o/e`,
    
    `Driving 90% CI`,
    
    `Driving MANE Select`,
    
    `Driving observed pLoF`,
    
    `Representative transcript` =
      representative_transcript,
    
    `Representative observed pLoF` =
      representative_plof,
    
    `Stop gained` =
      stop_gained,
    
    `Essential splice` =
      essential_splice,
    
    `Singletons` =
      singletons,
    
    `Singletons (%)` =
      round(singleton_percent, 1),
    
    `LOFTEE flagged` =
      flagged,
    
    `LOFTEE flagged (%)` =
      round(flagged_percent, 1)
  )

stopifnot(
  
  nrow(table1) == 15L,
  
  ncol(table1) == 16L,
  
  !anyNA(table1),
  
  identical(
    table1$Gene,
    original$Gene
  ),
  
  identical(
    table1$Rank,
    original$Rank
  )
)

# ------------------------------------------------------------
# 9. Confirm preservation of all original Table 1 fields
# ------------------------------------------------------------

restored_original <- table1 %>%
  
  dplyr::transmute(
    
    Rank,
    
    Gene,
    
    `Ensembl transcript` =
      `Driving transcript`,
    
    LOEUF =
      `Driving LOEUF`,
    
    `LoF o/e` =
      `Driving LoF o/e`,
    
    `90% CI` =
      `Driving 90% CI`,
    
    `MANE Select` =
      `Driving MANE Select`,
    
    `Observed pLoF variants` =
      `Driving observed pLoF`
  )

# Verify column names and order.

stopifnot(
  identical(
    names(restored_original),
    names(original)
  ),
  
  nrow(restored_original) == nrow(original)
)

# Compare individual column values independently
# of readr-specific table metadata.

original_field_qc <- tibble::tibble(
  
  column = names(original),
  
  values_identical = vapply(
    
    names(original),
    
    function(nm) {
      
      identical(
        restored_original[[nm]],
        original[[nm]]
      )
    },
    
    logical(1),
    
    USE.NAMES = FALSE
  )
)

print(original_field_qc, n = Inf)

stopifnot(
  all(original_field_qc$values_identical)
)

cat("\nCHECK 4: ALL ORIGINAL TABLE METRICS PRESERVED\n")

# ------------------------------------------------------------
# 10. Transcript distinction QC
# ------------------------------------------------------------

transcript_qc <- combined %>%
  
  dplyr::transmute(
    
    Rank,
    
    Gene,
    
    driving_transcript =
      `Driving transcript`,
    
    representative_transcript,
    
    same_transcript,
    
    driving_plof =
      `Driving observed pLoF`,
    
    representative_plof,
    
    count_difference =
      
      representative_plof -
      
      driving_plof
  )

cat("\nCHECK 5: DRIVING AND REPRESENTATIVE TRANSCRIPTS\n")

print(
  
  transcript_qc,
  
  n = Inf,
  
  width = Inf
)

cat(
  
  "\nSame transcript:",
  
  sum(transcript_qc$same_transcript),
  
  "/ 15\n"
)

cat(
  
  "Different transcript:",
  
  sum(!transcript_qc$same_transcript),
  
  "/ 15\n"
)

cat("\nCHECK 6: COMPLETED MAIN TABLE 1\n")

print(
  
  table1,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Preserve original table
# ------------------------------------------------------------

if (!file.exists(BACKUP_PATH)) {
  
  copied <- file.copy(
    
    TABLE1_PATH,
    
    BACKUP_PATH,
    
    overwrite = FALSE
  )
  
  stopifnot(copied)
}

backup_md5 <- unname(
  tools::md5sum(BACKUP_PATH)
)

backup <- readr::read_csv(
  
  BACKUP_PATH,
  
  show_col_types = FALSE
)

stopifnot(
  
  identical(
    names(backup),
    names(original)
  ),
  
  nrow(backup) == nrow(original),
  
  all(
    
    vapply(
      
      names(original),
      
      function(nm) {
        
        identical(
          backup[[nm]],
          original[[nm]]
        )
      },
      
      logical(1)
    )
  )
)

# ------------------------------------------------------------
# 12. Write updated manuscript-facing table
# ------------------------------------------------------------

temporary_table <- tempfile(
  
  pattern = "Table_01_",
  
  tmpdir = TABLE_DIR,
  
  fileext = ".csv"
)

readr::write_csv(
  
  table1,
  
  temporary_table
)

stopifnot(
  
  file.exists(temporary_table),
  
  file.rename(
    
    temporary_table,
    
    TABLE1_PATH
  )
)

# ------------------------------------------------------------
# 13. Validate saved table
# ------------------------------------------------------------

saved_table <- readr::read_csv(
  
  TABLE1_PATH,
  
  show_col_types = FALSE
)

stopifnot(
  
  identical(
    names(saved_table),
    names(table1)
  ),
  
  nrow(saved_table) == 15L,
  
  identical(
    saved_table$Gene,
    table1$Gene
  ),
  
  isTRUE(
    
    all.equal(
      
      saved_table,
      
      table1,
      
      check.attributes = FALSE
    )
  )
)

# ------------------------------------------------------------
# 14. Save full-precision QC and validation outputs
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_table_genes =
    nrow(table1),
  
  n_original_columns =
    ncol(original),
  
  n_final_columns =
    ncol(table1),
  
  n_same_transcript =
    
    sum(
      transcript_qc$same_transcript
    ),
  
  n_different_transcript =
    
    sum(
      !transcript_qc$same_transcript
    ),
  
  original_identification_metrics_preserved =
    TRUE,
  
  representative_variant_counts_verified =
    TRUE,
  
  transcript_populations_explicitly_labelled =
    TRUE,
  
  original_table_backup_preserved =
    TRUE,
  
  table1_update_complete =
    TRUE
)

readr::write_csv(
  
  transcript_qc,
  
  file.path(
    
    QC_DIR,
    
    "06q_table1_transcript_identity.csv"
  )
)

readr::write_csv(
  
  combined,
  
  file.path(
    
    QC_DIR,
    
    "06q_table1_full_precision.csv"
  )
)

readr::write_csv(
  
  validation_summary,
  
  file.path(
    
    QC_DIR,
    
    "06q_table1_validation.csv"
  )
)

# ------------------------------------------------------------
# 15. Final assertions
# ------------------------------------------------------------

stopifnot(
  
  identical(
    
    unname(tools::md5sum(input_paths)),
    
    input_md5
  ),
  
  identical(
    
    unname(tools::md5sum(BACKUP_PATH)),
    
    backup_md5
  ),
  
  validation_summary$n_table_genes == 15L,
  
  validation_summary$n_same_transcript +
    
    validation_summary$n_different_transcript == 15L,
  
  validation_summary$table1_update_complete
)

cat("\nCHECK 7: TABLE 1 VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

cat("\n============================================\n")
cat("MAIN TABLE 1 UPDATE COMPLETE\n")
cat("============================================\n")

cat(
  
  "\nUpdated Table 1:",
  
  TABLE1_PATH,
  
  "\n"
)

cat(
  
  "Original Table 1 preserved:",
  
  BACKUP_PATH,
  
  "\n"
)

cat(
  
  "Original identification metrics unchanged: TRUE\n"
)

cat(
  
  "Analytical input caches unchanged: TRUE\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
