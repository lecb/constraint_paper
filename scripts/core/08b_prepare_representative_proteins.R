
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08b: REPRESENTATIVE PROTEIN REFERENCE
#
# Establish protein identities for all 360 primary genes.
#
# Sources:
#   Frozen GENCODE v39 transcript architecture
#   Archived gnomAD v4.1 candidate annotations
#   Validated Module 07 stop-gained positions
#
# No gene-symbol fallback.
# No selection of alternative protein isoforms.
# No external annotation requests.
# No hypothesis testing.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(stringr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

ARCH_PATH <- file.path(
  CACHE_DIR,
  "06_gencode_v39_transcript_annotation.rds"
)

RAW_PATH <- file.path(
  CACHE_DIR,
  "06_archived_full_population_candidates.rds"
)

POSITION_PATH <- file.path(
  CACHE_DIR,
  "07_primary_truncation_positions.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_representative_proteins.rds"
)

input_paths <- c(
  ARCH_PATH,
  RAW_PATH,
  POSITION_PATH
)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative resources
# ------------------------------------------------------------

arch <- readRDS(ARCH_PATH)

raw <- readRDS(RAW_PATH)

position <- readRDS(POSITION_PATH)

architecture <- arch$architecture

variants <- raw$variants

primary_positions <- position$validated_variants

stopifnot(
  
  nrow(architecture) == 360L,
  
  nrow(variants) == 305960L,
  
  nrow(primary_positions) == 2912L,
  
  !anyDuplicated(architecture$gene),
  
  all(
    c(
      "gene",
      "gene_id",
      "transcript",
      "archived_transcript_id",
      "group",
      "cds_length",
      "CDS_bases",
      "stop_codon_bases"
    ) %in% names(architecture)
  ),
  
  all(
    c(
      "requested_gene",
      "requested_transcript",
      "group",
      "variant_id",
      "Feature",
      "ENSP",
      "HGVSp"
    ) %in% names(variants)
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Frozen representative-transcript reference
# ------------------------------------------------------------

strip_version <- function(x) {
  
  sub(
    "\\.[0-9]+$",
    "",
    as.character(x)
  )
}

targets <- architecture %>%
  
  dplyr::transmute(
    
    gene,
    
    gene_id,
    
    transcript,
    
    archived_transcript_id,
    
    group,
    
    cds_length,
    
    archived_CDS_bases =
      CDS_bases,
    
    native_stop_codon_bases =
      stop_codon_bases,
    
    protein_length_aa =
      cds_length / 3
  )

stopifnot(
  
  nrow(targets) == 360L,
  
  !anyDuplicated(targets$gene),
  
  !anyDuplicated(targets$transcript),
  
  all(
    targets$cds_length ==
      targets$archived_CDS_bases
  ),
  
  all(
    targets$cds_length %% 3 == 0
  ),
  
  all(
    targets$native_stop_codon_bases == 3L
  ),
  
  all(
    targets$protein_length_aa > 0
  ),
  
  all(
    strip_version(
      targets$archived_transcript_id
    ) == targets$transcript
  ),
  
  sum(targets$group == "Discordant") == 32L,
  
  sum(targets$group == "Background") == 328L
)

cat("\nCHECK 2: FROZEN TRANSCRIPT REFERENCE\n")

print(
  
  targets %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_transcripts =
        dplyr::n_distinct(transcript),
      
      median_protein_length =
        stats::median(protein_length_aa),
      
      minimum_protein_length =
        min(protein_length_aa),
      
      maximum_protein_length =
        max(protein_length_aa),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 4. Recover protein identifiers from archived annotations
#
# Use all archived candidate rows solely as an
# annotation identity resource.
#
# These rows are not treated as eligible biological
# variant observations for the domain analysis.
# ------------------------------------------------------------

annotation_identity <- variants %>%
  
  dplyr::transmute(
    
    gene =
      as.character(requested_gene),
    
    transcript =
      as.character(requested_transcript),
    
    group =
      as.character(group),
    
    variant_id,
    
    VEP_transcript =
      as.character(Feature),
    
    VEP_protein =
      as.character(ENSP),
    
    HGVSp =
      as.character(HGVSp)
  ) %>%
  
  dplyr::mutate(
    
    VEP_transcript_stable =
      strip_version(VEP_transcript),
    
    VEP_protein_stable =
      strip_version(VEP_protein),
    
    VEP_protein_valid =
      
      !is.na(VEP_protein_stable) &
      
      grepl(
        "^ENSP[0-9]+$",
        VEP_protein_stable
      ),
    
    HGVSp_protein_id =
      stringr::str_match(
        
        HGVSp,
        
        "^(ENSP[0-9]+(?:\\.[0-9]+)?):p\\."
      )[, 2],
    
    HGVSp_protein_stable =
      strip_version(HGVSp_protein_id),
    
    HGVSp_protein_available =
      !is.na(HGVSp_protein_stable),
    
    HGVSp_protein_version =
      ifelse(
        
        !is.na(HGVSp_protein_id) &
          
          grepl(
            "\\.[0-9]+$",
            HGVSp_protein_id
          ),
        
        HGVSp_protein_id,
        
        NA_character_
      ),
    
    VEP_protein_version =
      ifelse(
        
        VEP_protein_valid &
          
          grepl(
            "\\.[0-9]+$",
            VEP_protein
          ),
        
        VEP_protein,
        
        NA_character_
      ),
    
    protein_identity_disagreement =
      
      VEP_protein_valid &
      
      HGVSp_protein_available &
      
      VEP_protein_stable !=
      HGVSp_protein_stable
  )

stopifnot(
  
  nrow(annotation_identity) == 305960L,
  
  all(
    annotation_identity$gene %in%
      targets$gene
  ),
  
  all(
    annotation_identity$VEP_transcript_stable ==
      annotation_identity$transcript
  ),
  
  !anyDuplicated(
    
    annotation_identity[
      c("gene", "variant_id")
    ]
  )
)

# Verify each annotation is attached to the
# frozen representative transcript and group.

annotation_identity <- annotation_identity %>%
  
  dplyr::left_join(
    
    targets %>%
      
      dplyr::transmute(
        
        gene,
        
        frozen_transcript =
          transcript,
        
        frozen_group =
          group
      ),
    
    by = "gene"
  )

stopifnot(
  
  nrow(annotation_identity) == 305960L,
  
  !anyNA(
    annotation_identity$frozen_transcript
  ),
  
  all(
    annotation_identity$transcript ==
      annotation_identity$frozen_transcript
  ),
  
  all(
    annotation_identity$group ==
      annotation_identity$frozen_group
  )
)

identity_conflicts <- annotation_identity %>%
  
  dplyr::filter(
    protein_identity_disagreement
  )

cat("\nCHECK 3: ARCHIVED ANNOTATION IDENTITY\n")

annotation_qc <- annotation_identity %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_annotation_rows =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_valid_VEP_protein =
      sum(VEP_protein_valid),
    
    n_HGVSp_protein_available =
      sum(HGVSp_protein_available),
    
    n_versioned_HGVSp_protein =
      sum(!is.na(HGVSp_protein_version)),
    
    n_protein_identity_disagreements =
      sum(protein_identity_disagreement),
    
    .groups = "drop"
  )

print(
  annotation_qc,
  width = Inf
)

# ------------------------------------------------------------
# 5. Summarise distinct protein identities per transcript
#
# Do not select a protein arbitrarily if multiple
# distinct identities or versions are present.
# ------------------------------------------------------------

unique_nonmissing <- function(z) {
  
  sort(
    
    unique(
      
      z[
        !is.na(z) &
          z != ""
      ]
    )
  )
}

single_value <- function(z) {
  
  values <- unique_nonmissing(z)
  
  if (length(values) == 1L) {
    
    return(values[[1]])
  }
  
  NA_character_
}

collapse_values <- function(z) {
  
  values <- unique_nonmissing(z)
  
  if (length(values) == 0L) {
    
    return(NA_character_)
  }
  
  paste(
    values,
    collapse = ";"
  )
}

protein_evidence <- annotation_identity %>%
  
  dplyr::group_by(
    gene,
    transcript,
    group
  ) %>%
  
  dplyr::summarise(
    
    n_annotation_rows =
      dplyr::n(),
    
    n_valid_VEP_rows =
      sum(VEP_protein_valid),
    
    n_HGVSp_protein_rows =
      sum(HGVSp_protein_available),
    
    n_identity_disagreements =
      sum(protein_identity_disagreement),
    
    n_stable_protein_ids =
      length(
        
        unique_nonmissing(
          
          c(
            
            VEP_protein_stable[
              VEP_protein_valid
            ],
            
            HGVSp_protein_stable
          )
        )
      ),
    
    protein_id =
      single_value(
        
        c(
          
          VEP_protein_stable[
            VEP_protein_valid
          ],
          
          HGVSp_protein_stable
        )
      ),
    
    all_protein_ids =
      collapse_values(
        
        c(
          
          VEP_protein_stable[
            VEP_protein_valid
          ],
          
          HGVSp_protein_stable
        )
      ),
    
    n_versioned_protein_ids =
      length(
        
        unique_nonmissing(
          
          c(
            VEP_protein_version,
            HGVSp_protein_version
          )
        )
      ),
    
    versioned_protein_id =
      single_value(
        
        c(
          VEP_protein_version,
          HGVSp_protein_version
        )
      ),
    
    all_versioned_protein_ids =
      collapse_values(
        
        c(
          VEP_protein_version,
          HGVSp_protein_version
        )
      ),
    
    .groups = "drop"
  )

stopifnot(
  !anyDuplicated(protein_evidence$gene)
)

protein_reference <- targets %>%
  
  dplyr::left_join(
    
    protein_evidence,
    
    by = c(
      "gene",
      "transcript",
      "group"
    )
  ) %>%
  
  dplyr::mutate(
    
    n_annotation_rows =
      dplyr::coalesce(
        n_annotation_rows,
        0L
      ),
    
    n_stable_protein_ids =
      dplyr::coalesce(
        n_stable_protein_ids,
        0L
      ),
    
    n_versioned_protein_ids =
      dplyr::coalesce(
        n_versioned_protein_ids,
        0L
      ),
    
    n_identity_disagreements =
      dplyr::coalesce(
        n_identity_disagreements,
        0L
      ),
    
    protein_status = dplyr::case_when(
      
      n_identity_disagreements > 0L ~
        
        "Conflicting VEP and HGVS protein identities",
      
      n_stable_protein_ids == 0L ~
        
        "Missing protein identifier",
      
      n_stable_protein_ids > 1L ~
        
        "Multiple stable protein identifiers",
      
      n_versioned_protein_ids > 1L ~
        
        "Multiple protein identifier versions",
      
      n_versioned_protein_ids == 1L &
        
        strip_version(versioned_protein_id) !=
        protein_id ~
        
        "Protein version identity disagreement",
      
      n_versioned_protein_ids == 0L ~
        
        "Unique stable identifier only",
      
      TRUE ~
        
        "Unique versioned protein identifier"
    )
  )

stopifnot(
  
  nrow(protein_reference) == 360L,
  
  !anyDuplicated(protein_reference$gene),
  
  !anyNA(protein_reference$protein_status)
)

cat("\nCHECK 4: REPRESENTATIVE PROTEIN COMPLETENESS\n")

protein_status_qc <- protein_reference %>%
  
  dplyr::count(
    
    group,
    
    protein_status,
    
    name = "n_genes"
  )

print(
  protein_status_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Independently reconcile established Module 07
#    protein mappings
# ------------------------------------------------------------

primary_protein_map <- primary_positions %>%
  
  dplyr::transmute(
    
    gene =
      requested_gene,
    
    transcript =
      requested_transcript,
    
    group,
    
    primary_protein_id =
      ENSP_stable,
    
    primary_protein_length =
      protein_length_aa
  ) %>%
  
  dplyr::distinct()

stopifnot(
  
  nrow(primary_protein_map) == 324L,
  
  !anyDuplicated(primary_protein_map$gene),
  
  !anyNA(
    primary_protein_map$primary_protein_id
  ),
  
  sum(
    primary_protein_map$group ==
      "Discordant"
  ) == 32L,
  
  sum(
    primary_protein_map$group ==
      "Background"
  ) == 292L
)

primary_reconciliation <- primary_protein_map %>%
  
  dplyr::left_join(
    
    protein_reference %>%
      
      dplyr::select(
        
        gene,
        
        transcript,
        
        group,
        
        protein_id,
        
        versioned_protein_id,
        
        protein_length_aa,
        
        protein_status
      ),
    
    by = c(
      "gene",
      "transcript",
      "group"
    )
  ) %>%
  
  dplyr::mutate(
    
    protein_identity_matches =
      
      !is.na(protein_id) &
      
      primary_protein_id ==
      protein_id,
    
    protein_length_matches =
      
      !is.na(protein_length_aa) &
      
      primary_protein_length ==
      protein_length_aa,
    
    both_match =
      
      protein_identity_matches &
      
      protein_length_matches
  )

stopifnot(
  
  nrow(primary_reconciliation) == 324L,
  
  all(
    primary_reconciliation$
      protein_length_matches
  )
)

primary_reconciliation_qc <-
  
  primary_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_primary_genes =
      dplyr::n(),
    
    n_matching_protein_ids =
      sum(protein_identity_matches),
    
    n_matching_protein_lengths =
      sum(protein_length_matches),
    
    n_both_matching =
      sum(both_match),
    
    .groups = "drop"
  )

cat("\nCHECK 5: MODULE 07 PROTEIN RECONCILIATION\n")

print(
  primary_reconciliation_qc,
  width = Inf
)

# ------------------------------------------------------------
# 7. Evaluate the 36 newly mapped genes
# ------------------------------------------------------------

additional_proteins <- protein_reference %>%
  
  dplyr::filter(
    
    !gene %in%
      primary_protein_map$gene
  )

stopifnot(
  
  nrow(additional_proteins) == 36L,
  
  all(
    additional_proteins$group ==
      "Background"
  )
)

cat("\nCHECK 6: PROTEINS WITHOUT PRIMARY STOP-GAINED SNVs\n")

print(
  
  additional_proteins %>%
    
    dplyr::select(
      
      gene,
      
      archived_transcript_id,
      
      protein_id,
      
      versioned_protein_id,
      
      protein_length_aa,
      
      protein_status
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Check protein identifiers are unique across genes
# ------------------------------------------------------------

duplicate_proteins <- protein_reference %>%
  
  dplyr::filter(
    !is.na(protein_id)
  ) %>%
  
  dplyr::group_by(
    protein_id
  ) %>%
  
  dplyr::filter(
    dplyr::n_distinct(gene) > 1L
  ) %>%
  
  dplyr::ungroup()

problematic_proteins <- protein_reference %>%
  
  dplyr::filter(
    
    !protein_status %in%
      
      c(
        
        "Unique stable identifier only",
        
        "Unique versioned protein identifier"
      )
  )

cat("\nCHECK 7: PROTEIN IDENTIFIER CONFLICTS\n")

cat(
  "\nConflicting variant annotation rows:",
  nrow(identity_conflicts),
  "\n"
)

cat(
  "Genes with problematic protein identifiers:",
  nrow(problematic_proteins),
  "\n"
)

cat(
  "Rows with protein IDs shared across genes:",
  nrow(duplicate_proteins),
  "\n"
)

print(
  
  problematic_proteins %>%
    
    dplyr::select(
      
      gene,
      
      transcript,
      
      all_protein_ids,
      
      all_versioned_protein_ids,
      
      protein_status
    ),
  
  n = Inf,
  
  width = Inf
)

print(
  
  duplicate_proteins %>%
    
    dplyr::select(
      
      gene,
      
      transcript,
      
      protein_id,
      
      versioned_protein_id
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Final completeness summary
#
# Unique stable protein IDs are distinguished from
# versioned protein IDs.
#
# Sequence identity with a future domain resource
# has NOT yet been established.
# ------------------------------------------------------------

protein_reference <- protein_reference %>%
  
  dplyr::mutate(
    
    primary_position_evaluable =
      
      gene %in%
      primary_protein_map$gene,
    
    stable_identity_resolved =
      
      protein_status %in%
      
      c(
        
        "Unique stable identifier only",
        
        "Unique versioned protein identifier"
      ),
    
    versioned_identity_resolved =
      
      protein_status ==
      "Unique versioned protein identifier"
  )

final_group_summary <- protein_reference %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_original_genes =
      dplyr::n(),
    
    n_stable_id_resolved =
      sum(stable_identity_resolved),
    
    n_versioned_id_resolved =
      sum(versioned_identity_resolved),
    
    n_stable_id_only =
      sum(
        
        stable_identity_resolved &
          
          !versioned_identity_resolved
      ),
    
    n_problematic =
      sum(!stable_identity_resolved),
    
    n_primary_position_evaluable =
      sum(primary_position_evaluable),
    
    median_protein_length =
      stats::median(protein_length_aa),
    
    .groups = "drop"
  )

cat("\nCHECK 8: FINAL PROTEIN REFERENCE SUMMARY\n")

print(
  final_group_summary,
  width = Inf
)

# ------------------------------------------------------------
# 10. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08b_archived_annotation_identity_qc.csv" =
    annotation_qc,
  
  "08b_protein_reference.csv" =
    protein_reference,
  
  "08b_protein_status_qc.csv" =
    protein_status_qc,
  
  "08b_primary_protein_reconciliation.csv" =
    primary_reconciliation,
  
  "08b_primary_protein_reconciliation_summary.csv" =
    primary_reconciliation_qc,
  
  "08b_additional_36_proteins.csv" =
    additional_proteins,
  
  "08b_annotation_identity_conflicts.csv" =
    identity_conflicts,
  
  "08b_problematic_proteins.csv" =
    problematic_proteins,
  
  "08b_duplicate_protein_ids.csv" =
    duplicate_proteins,
  
  "08b_protein_reference_group_summary.csv" =
    final_group_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(
      QC_DIR,
      nm
    )
  )
}

# ------------------------------------------------------------
# 11. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(protein_reference),
  
  n_primary_position_evaluable_genes =
    nrow(primary_protein_map),
  
  n_additional_genes =
    nrow(additional_proteins),
  
  n_stable_id_resolved =
    sum(
      protein_reference$
        stable_identity_resolved
    ),
  
  n_versioned_id_resolved =
    sum(
      protein_reference$
        versioned_identity_resolved
    ),
  
  n_problematic_proteins =
    nrow(problematic_proteins),
  
  n_annotation_identity_conflicts =
    nrow(identity_conflicts),
  
  n_duplicate_protein_rows =
    nrow(duplicate_proteins),
  
  n_primary_identity_matches =
    sum(
      
      primary_reconciliation$
        protein_identity_matches
    ),
  
  n_primary_length_matches =
    sum(
      
      primary_reconciliation$
        protein_length_matches
    ),
  
  n_primary_both_matching =
    sum(
      primary_reconciliation$both_match
    ),
  
  domain_annotations_retrieved =
    FALSE,
  
  external_sequence_identity_verified =
    FALSE,
  
  gene_symbol_fallback_used =
    FALSE,
  
  new_hypothesis_tests_performed =
    FALSE,
  
  original_inputs_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(input_paths)
      ),
      
      input_md5
    )
)

validation_summary$
  protein_reference_preparation_complete <-
  
  validation_summary$n_original_genes == 360L &
  
  validation_summary$n_primary_both_matching == 324L &
  
  validation_summary$n_stable_id_resolved == 360L &
  
  validation_summary$n_problematic_proteins == 0L &
  
  validation_summary$n_annotation_identity_conflicts == 0L &
  
  validation_summary$n_duplicate_protein_rows == 0L &
  
  validation_summary$original_inputs_unchanged

readr::write_csv(
  
  validation_summary,
  
  file.path(
    QC_DIR,
    "08b_validation_summary.csv"
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 12. Require complete stable protein mapping before
#     generating the definitive reference cache
#
# Missing protein versions are documented separately
# and will require validation against the domain source.
# ------------------------------------------------------------

if (
  
  !isTRUE(
    
    validation_summary$
    protein_reference_preparation_complete
  )
  
) {
  
  stop(
    
    "Protein reference requires review. ",
    
    "Inspect CHECKS 3-9 and exported QC records."
  )
}

# ------------------------------------------------------------
# 13. Save reproducible protein reference cache
# ------------------------------------------------------------

result <- list(
  
  annotation_release =
    "GENCODE v39 / Ensembl release 105",
  
  source_description = paste(
    
    "Representative transcript architecture",
    
    "and archived gnomAD v4.1 VEP annotations."
  ),
  
  analytical_population =
    
    "All 360 original primary analytical genes",
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  targets =
    targets,
  
  protein_reference =
    protein_reference,
  
  protein_evidence =
    protein_evidence,
  
  annotation_qc =
    annotation_qc,
  
  protein_status_qc =
    protein_status_qc,
  
  identity_conflicts =
    identity_conflicts,
  
  primary_reconciliation =
    primary_reconciliation,
  
  primary_reconciliation_qc =
    primary_reconciliation_qc,
  
  additional_proteins =
    additional_proteins,
  
  problematic_proteins =
    problematic_proteins,
  
  duplicate_proteins =
    duplicate_proteins,
  
  final_group_summary =
    final_group_summary,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08b_protein_reference_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  result,
  temporary_cache
)

stopifnot(
  
  file.exists(temporary_cache),
  
  file.rename(
    temporary_cache,
    OUTPUT_PATH
  ),
  
  file.exists(OUTPUT_PATH),
  
  identical(
    
    unname(
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

cat("\n============================================\n")

cat("REPRESENTATIVE PROTEIN REFERENCE COMPLETE\n")

cat("============================================\n")

cat("\nOriginal analytical genes: 360\n")

cat("Primary protein mappings reconciled: 324\n")

cat("Additional representative proteins: 36\n")

cat(
  
  "Stable protein identifiers resolved:",
  
  validation_summary$n_stable_id_resolved,
  
  "\n"
)

cat(
  
  "Versioned protein identifiers resolved:",
  
  validation_summary$n_versioned_id_resolved,
  
  "\n"
)

cat("Gene-symbol fallback used: FALSE\n")

cat("External sequence identity verified: FALSE\n")

cat("Domain annotations retrieved: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
