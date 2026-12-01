
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06o: FINAL CONSTRAINT RECONCILIATION
#
# Freeze the validated constraint-aligned variant population.
#
# Require exact gene-level agreement with frozen gnomAD
# v4.1 pLoF and synonymous constraint counts.
#
# Corrected version:
#   Calculate zero-pLoF gene counts before aggregating
#   reconstructed_plof within group-level summarise().
#
# No new filtering, threshold adjustment or remote retrieval.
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
QC_DIR <- file.path(BASE_DIR, "qc")

COVERAGE_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_full_population_coverage.rds"
)

CANDIDATE_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_full_population_candidates.rds"
)

FROZEN_CACHE <- file.path(
  CACHE_DIR,
  "primary_gene_features.rds"
)

OUTPUT_CACHE <- file.path(
  CACHE_DIR,
  "06_constraint_aligned_variants_final.rds"
)

stopifnot(
  all(file.exists(c(
    COVERAGE_CACHE,
    CANDIDATE_CACHE,
    FROZEN_CACHE
  )))
)

input_paths <- c(
  COVERAGE_CACHE,
  CANDIDATE_CACHE,
  FROZEN_CACHE
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

# ------------------------------------------------------------
# 2. Load validated analytical populations
# ------------------------------------------------------------

x <- readRDS(COVERAGE_CACHE)

frozen <- readRDS(FROZEN_CACHE)

primary_plof <- x$primary_plof

primary_synonymous <- x$primary_synonymous

targets <- x$targets

stopifnot(
  
  isTRUE(
    x$validation_summary$
      coverage_annotation_complete
  ),
  
  isTRUE(
    x$validation_summary$
      primary_eligibility_applied
  ),
  
  isTRUE(
    x$validation_summary$
      all_coverage_available
  ),
  
  identical(
    x$original_candidate_cache_md5,
    unname(tools::md5sum(CANDIDATE_CACHE))
  ),
  
  x$depth_threshold == 30,
  
  x$AF_threshold == 0.001,
  
  nrow(frozen) == 360L,
  
  !anyDuplicated(frozen$gene),
  
  nrow(targets) == 360L,
  
  nrow(primary_plof) == 4394L,
  
  nrow(primary_synonymous) == 213775L,
  
  nrow(x$mixed_synonymous) == 4365L,
  
  nrow(x$missing_coverage) == 0L
)

cat("\nCHECK 1: FINAL INPUT VALIDATION PASSED\n")

# ------------------------------------------------------------
# 3. Verify frozen transcript identity and group membership
# ------------------------------------------------------------

frozen_reference <- frozen %>%
  
  dplyr::transmute(
    
    gene,
    
    group,
    
    transcript,
    
    frozen_plof = plof_obs,
    
    frozen_synonymous = syn_obs,
    
    cds_length
  ) %>%
  
  dplyr::arrange(gene)

observed_targets <- targets %>%
  
  dplyr::transmute(
    
    gene,
    
    group,
    
    transcript,
    
    frozen_plof = plof_obs,
    
    frozen_synonymous = syn_obs,
    
    cds_length
  ) %>%
  
  dplyr::arrange(gene)

stopifnot(
  
  identical(
    frozen_reference$gene,
    observed_targets$gene
  ),
  
  identical(
    frozen_reference$group,
    observed_targets$group
  ),
  
  identical(
    frozen_reference$transcript,
    observed_targets$transcript
  ),
  
  all(
    frozen_reference$frozen_plof ==
      observed_targets$frozen_plof
  ),
  
  all(
    frozen_reference$frozen_synonymous ==
      observed_targets$frozen_synonymous
  ),
  
  all(
    frozen_reference$cds_length ==
      observed_targets$cds_length
  ),
  
  sum(frozen_reference$group == "Discordant") ==
    32L,
  
  sum(frozen_reference$group == "Background") ==
    328L
)

cat("\nCHECK 2: FROZEN TARGET IDENTITY PASSED\n")

# ------------------------------------------------------------
# 4. Independently validate both variant populations
# ------------------------------------------------------------

validate_population <- function(v, class_label) {
  
  target_index <- match(
    v$requested_gene,
    frozen_reference$gene
  )
  
  stopifnot(
    
    !anyNA(target_index),
    
    !anyDuplicated(
      v[c("requested_gene", "variant_id")]
    ),
    
    all(
      v$requested_transcript ==
        frozen_reference$transcript[target_index]
    ),
    
    all(
      sub("\\.[0-9]+$", "", v$Feature) ==
        v$requested_transcript
    ),
    
    all(
      v$group ==
        frozen_reference$group[target_index]
    ),
    
    all(v$variant_class == class_label),
    
    all(v$filter == "PASS"),
    
    all(is.finite(v$AC)),
    
    all(v$AC > 0),
    
    all(is.finite(v$AN)),
    
    all(v$AN >= v$AC),
    
    all(is.finite(v$AF)),
    
    all(v$AF > 0),
    
    all(v$AF <= 0.001),
    
    all(nchar(v$ref) == 1L),
    
    all(nchar(v$alt) == 1L),
    
    all(v$ref %in% c("A", "C", "G", "T")),
    
    all(v$alt %in% c("A", "C", "G", "T")),
    
    all(v$ref != v$alt),
    
    all(v$coverage_available),
    
    all(is.finite(v$median_depth)),
    
    all(v$median_depth >= 30),
    
    all(v$depth_pass)
  )
  
  if (class_label == "HC pLoF") {
    
    stopifnot(
      
      all(v$LoF == "HC"),
      
      all(v$is_plof_consequence),
      
      all(
        
        grepl(
          "(^|&)(stop_gained|splice_acceptor_variant|splice_donor_variant)(&|$)",
          v$Consequence
        )
      ),
      
      all(v$primary_plof_eligible)
    )
    
  } else if (class_label == "Synonymous") {
    
    stopifnot(
      
      all(
        v$Consequence == "synonymous_variant"
      ),
      
      all(v$synonymous_eligible)
    )
  }
  
  invisible(TRUE)
}

validate_population(
  primary_plof,
  "HC pLoF"
)

validate_population(
  primary_synonymous,
  "Synonymous"
)

# Check that the two primary populations are disjoint.

KEYS <- c(
  "requested_gene",
  "variant_id"
)

overlap <- dplyr::inner_join(
  
  primary_plof %>%
    dplyr::select(dplyr::all_of(KEYS)),
  
  primary_synonymous %>%
    dplyr::select(dplyr::all_of(KEYS)),
  
  by = KEYS
)

stopifnot(
  nrow(overlap) == 0L
)

cat("\nCHECK 3: PRIMARY VARIANT ELIGIBILITY PASSED\n")

# ------------------------------------------------------------
# 5. Independently reconstruct counts from final variant rows
#
# Do not rely on previously calculated reconciliation tables.
# Preserve genes with zero pLoF observations.
# ------------------------------------------------------------

plof_counts <- primary_plof %>%
  
  dplyr::count(
    
    requested_gene,
    
    name = "reconstructed_plof"
  )

synonymous_counts <- primary_synonymous %>%
  
  dplyr::count(
    
    requested_gene,
    
    name = "reconstructed_synonymous"
  )

gene_reconciliation <- frozen_reference %>%
  
  dplyr::left_join(
    
    plof_counts,
    
    by = c(
      "gene" = "requested_gene"
    )
  ) %>%
  
  dplyr::left_join(
    
    synonymous_counts,
    
    by = c(
      "gene" = "requested_gene"
    )
  ) %>%
  
  dplyr::mutate(
    
    reconstructed_plof =
      
      dplyr::coalesce(
        reconstructed_plof,
        0L
      ),
    
    reconstructed_synonymous =
      
      dplyr::coalesce(
        reconstructed_synonymous,
        0L
      ),
    
    plof_difference =
      
      reconstructed_plof -
      frozen_plof,
    
    synonymous_difference =
      
      reconstructed_synonymous -
      frozen_synonymous,
    
    plof_exact_match =
      plof_difference == 0,
    
    synonymous_exact_match =
      synonymous_difference == 0,
    
    both_counts_exact =
      
      plof_exact_match &
      synonymous_exact_match
  )

stopifnot(
  
  nrow(gene_reconciliation) == 360L,
  
  !anyNA(gene_reconciliation),
  
  all(gene_reconciliation$plof_exact_match),
  
  all(gene_reconciliation$synonymous_exact_match),
  
  all(gene_reconciliation$both_counts_exact),
  
  sum(gene_reconciliation$reconstructed_plof) ==
    4394L,
  
  sum(gene_reconciliation$reconstructed_synonymous) ==
    213775L,
  
  sum(gene_reconciliation$reconstructed_plof == 0) ==
    19L,
  
  all(
    
    gene_reconciliation$group[
      gene_reconciliation$reconstructed_plof == 0
    ] == "Background"
  )
)

# Compare independent recount to the 06n output.

previous <- x$gene_reconciliation %>%
  dplyr::arrange(gene)

stopifnot(
  
  identical(
    gene_reconciliation$gene,
    previous$gene
  ),
  
  all(
    
    gene_reconciliation$reconstructed_plof ==
      previous$reconstructed_plof
  ),
  
  all(
    
    gene_reconciliation$reconstructed_synonymous ==
      previous$reconstructed_synonymous
  )
)

# ------------------------------------------------------------
# 6. Group-level reconciliation
#
# IMPORTANT:
# Calculate zero_plof_genes BEFORE reconstructed_plof
# is overwritten by its group-level sum.
#
# dplyr::summarise() evaluates expressions sequentially.
# ------------------------------------------------------------

group_reconciliation <- gene_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    zero_plof_genes =
      sum(reconstructed_plof == 0),
    
    frozen_plof =
      sum(frozen_plof),
    
    reconstructed_plof =
      sum(reconstructed_plof),
    
    plof_exact_genes =
      sum(plof_exact_match),
    
    frozen_synonymous =
      sum(frozen_synonymous),
    
    reconstructed_synonymous =
      sum(reconstructed_synonymous),
    
    synonymous_exact_genes =
      sum(synonymous_exact_match),
    
    both_counts_exact_genes =
      sum(both_counts_exact),
    
    .groups = "drop"
  ) %>%
  
  dplyr::select(
    
    group,
    
    n_genes,
    
    frozen_plof,
    
    reconstructed_plof,
    
    plof_exact_genes,
    
    frozen_synonymous,
    
    reconstructed_synonymous,
    
    synonymous_exact_genes,
    
    both_counts_exact_genes,
    
    zero_plof_genes
  )

# Explicit validation of corrected zero-count reporting.

stopifnot(
  
  nrow(group_reconciliation) == 2L,
  
  sum(group_reconciliation$n_genes) == 360L,
  
  sum(group_reconciliation$zero_plof_genes) == 19L,
  
  group_reconciliation$zero_plof_genes[
    group_reconciliation$group == "Background"
  ] == 19L,
  
  group_reconciliation$zero_plof_genes[
    group_reconciliation$group == "Discordant"
  ] == 0L,
  
  sum(group_reconciliation$zero_plof_genes) ==
    
    sum(gene_reconciliation$reconstructed_plof == 0)
)

cat("\nCHECK 4: INDEPENDENT FINAL RECONCILIATION\n")

print(
  group_reconciliation,
  width = Inf
)

# ------------------------------------------------------------
# 7. Final variant eligibility flow
# ------------------------------------------------------------

population_flow <- tibble::tibble(
  
  variant_class = c(
    "HC pLoF",
    "Synonymous"
  ),
  
  provisional_SNVs = c(
    5398L,
    231161L
  ),
  
  missing_coverage = c(
    0L,
    0L
  ),
  
  below_30x = c(
    1004L,
    13021L
  ),
  
  mixed_consequence_excluded = c(
    0L,
    4365L
  ),
  
  final_primary_variants = c(
    nrow(primary_plof),
    nrow(primary_synonymous)
  )
)

# Independently verify flow against 06n records.

observed_flow <- x$annotated_candidates %>%
  
  dplyr::group_by(variant_class) %>%
  
  dplyr::summarise(
    
    provisional_SNVs =
      dplyr::n(),
    
    missing_coverage =
      sum(!coverage_available),
    
    below_30x =
      
      sum(
        coverage_available &
          !depth_pass
      ),
    
    mixed_consequence_excluded =
      
      sum(
        
        variant_class == "Synonymous" &
          
          depth_pass &
          
          !synonymous_only
      ),
    
    final_primary_variants =
      
      sum(
        primary_plof_eligible |
          synonymous_eligible
      ),
    
    .groups = "drop"
  )

population_flow <- population_flow %>%
  dplyr::arrange(variant_class)

observed_flow <- observed_flow %>%
  dplyr::arrange(variant_class)

stopifnot(
  
  identical(
    population_flow$variant_class,
    observed_flow$variant_class
  ),
  
  all(
    as.matrix(population_flow[, -1]) ==
      as.matrix(observed_flow[, -1])
  ),
  
  all(
    
    population_flow$provisional_SNVs ==
      
      population_flow$missing_coverage +
      
      population_flow$below_30x +
      
      population_flow$mixed_consequence_excluded +
      
      population_flow$final_primary_variants
  )
)

cat("\nCHECK 5: COMPLETE ELIGIBILITY FLOW\n")

print(
  population_flow,
  width = Inf
)

# ------------------------------------------------------------
# 8. Verify synonymous consequence equivalence
# ------------------------------------------------------------

syn_first <- x$synonymous_first_population %>%
  
  dplyr::select(
    dplyr::all_of(KEYS)
  ) %>%
  
  dplyr::arrange(
    requested_gene,
    variant_id
  )

syn_only <- primary_synonymous %>%
  
  dplyr::select(
    dplyr::all_of(KEYS)
  ) %>%
  
  dplyr::arrange(
    requested_gene,
    variant_id
  )

stopifnot(
  
  identical(
    syn_first,
    syn_only
  ),
  
  all(
    
    x$mixed_synonymous$Consequence ==
      "splice_region_variant&synonymous_variant"
  )
)

cat("\nCHECK 6: SYNONYMOUS DEFINITION EQUIVALENCE\n")

cat(
  "Synonymous-first and synonymous-only identities match:",
  nrow(syn_only),
  "\n"
)

# ------------------------------------------------------------
# 9. Construct authoritative combined variant population
#
# Preserve consequence flags available in primary_plof.
# Non-applicable columns in synonymous records remain NA.
# ------------------------------------------------------------

constraint_aligned <- dplyr::bind_rows(
  
  primary_plof,
  
  primary_synonymous
)

stopifnot(
  
  nrow(constraint_aligned) == 218169L,
  
  !anyDuplicated(
    constraint_aligned[KEYS]
  )
)

# ------------------------------------------------------------
# 10. Final analytical validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    nrow(gene_reconciliation),
  
  n_discordant =
    sum(frozen_reference$group == "Discordant"),
  
  n_background =
    sum(frozen_reference$group == "Background"),
  
  n_primary_plof =
    nrow(primary_plof),
  
  n_primary_synonymous =
    nrow(primary_synonymous),
  
  n_total_primary_variants =
    nrow(constraint_aligned),
  
  n_plof_exact_matches =
    sum(gene_reconciliation$plof_exact_match),
  
  n_synonymous_exact_matches =
    sum(gene_reconciliation$synonymous_exact_match),
  
  n_both_exact_matches =
    sum(gene_reconciliation$both_counts_exact),
  
  n_gene_count_comparisons =
    2L * nrow(gene_reconciliation),
  
  n_exact_gene_count_comparisons =
    
    sum(gene_reconciliation$plof_exact_match) +
    
    sum(gene_reconciliation$synonymous_exact_match),
  
  n_zero_plof_genes =
    sum(gene_reconciliation$reconstructed_plof == 0),
  
  n_genes_with_plof =
    sum(gene_reconciliation$reconstructed_plof > 0),
  
  n_zero_plof_discordant =
    
    sum(
      
      gene_reconciliation$group == "Discordant" &
        
        gene_reconciliation$reconstructed_plof == 0
    ),
  
  n_zero_plof_background =
    
    sum(
      
      gene_reconciliation$group == "Background" &
        
        gene_reconciliation$reconstructed_plof == 0
    ),
  
  n_missing_coverage =
    nrow(x$missing_coverage),
  
  n_duplicate_primary_keys =
    
    sum(
      duplicated(constraint_aligned[KEYS])
    ),
  
  synonymous_definitions_identical =
    identical(syn_first, syn_only),
  
  all_frozen_transcripts_verified =
    TRUE,
  
  all_primary_eligibility_verified =
    TRUE,
  
  zero_plof_gene_counts_verified =
    TRUE,
  
  exact_internal_gnomad_allele_identity_verified =
    FALSE,
  
  full_constraint_reconciliation_signed_off =
    TRUE
)

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 11. Save permanent QC outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_final_gene_constraint_reconciliation.csv" =
    gene_reconciliation,
  
  "06_final_group_constraint_reconciliation.csv" =
    group_reconciliation,
  
  "06_final_variant_eligibility_flow.csv" =
    population_flow,
  
  "06_final_constraint_validation_summary.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

input_provenance <- tibble::tibble(
  
  input_file = input_paths,
  
  md5 = input_md5
)

readr::write_csv(
  
  input_provenance,
  
  file.path(
    QC_DIR,
    "06_final_analytical_input_provenance.csv"
  )
)

# ------------------------------------------------------------
# 12. Freeze the authoritative analytical cache
# ------------------------------------------------------------

result <- list(
  
  release = "4.1",
  
  dataset = "exomes",
  
  reference = "GRCh38",
  
  annotation_release =
    "GENCODE v39 / Ensembl 105",
  
  analytical_population =
    "Constraint-aligned representative-transcript SNVs",
  
  eligibility_definition =
    x$eligibility_definition,
  
  coverage_provenance =
    x$coverage_provenance,
  
  input_provenance =
    input_provenance,
  
  original_candidate_cache =
    CANDIDATE_CACHE,
  
  original_coverage_cache =
    COVERAGE_CACHE,
  
  frozen_gene_features_cache =
    FROZEN_CACHE,
  
  gene_features =
    frozen,
  
  targets =
    targets,
  
  primary_plof =
    primary_plof,
  
  primary_synonymous =
    primary_synonymous,
  
  constraint_aligned =
    constraint_aligned,
  
  gene_reconciliation =
    gene_reconciliation,
  
  group_reconciliation =
    group_reconciliation,
  
  population_flow =
    population_flow,
  
  validation_summary =
    validation_summary,
  
  interpretation = list(
    
    exact_gene_level_count_reconciliation =
      TRUE,
    
    exact_internal_gnomad_allele_identity_verified =
      FALSE,
    
    additional_indel_population =
      "Available in original candidate cache; not constraint-aligned",
    
    loftee_flags_retained =
      TRUE,
    
    segmental_duplications_retained =
      TRUE,
    
    low_complexity_regions_retained =
      TRUE
  )
)

# ------------------------------------------------------------
# 13. Verify existing biological data are unchanged
#
# If a previous 06o cache exists, confirm that the
# corrected version has identical variant populations
# and individual gene reconciliation records.
#
# Only group-level reporting and validation metadata
# are expected to change.
# ------------------------------------------------------------

if (file.exists(OUTPUT_CACHE)) {
  
  previous_final <- readRDS(OUTPUT_CACHE)
  
  stopifnot(
    
    identical(
      previous_final$primary_plof,
      result$primary_plof
    ),
    
    identical(
      previous_final$primary_synonymous,
      result$primary_synonymous
    ),
    
    identical(
      previous_final$constraint_aligned,
      result$constraint_aligned
    ),
    
    identical(
      previous_final$gene_reconciliation,
      result$gene_reconciliation
    ),
    
    identical(
      previous_final$population_flow,
      result$population_flow
    )
  )
  
  cat("\nCHECK 8: REPORTING CORRECTION VALIDATION\n")
  
  cat("Primary pLoF records unchanged: TRUE\n")
  
  cat("Primary synonymous records unchanged: TRUE\n")
  
  cat("Combined variant population unchanged: TRUE\n")
  
  cat("Gene-level reconciliation unchanged: TRUE\n")
  
  cat("Eligibility flow unchanged: TRUE\n")
  
  cat("Only summary reporting and validation metadata updated.\n")
  
  rm(previous_final)
  
  invisible(gc())
}

# ------------------------------------------------------------
# 14. Save authoritative cache
#
# Write temporary file first to avoid leaving an
# incomplete analytical cache.
# ------------------------------------------------------------

temporary_cache <- tempfile(
  
  pattern = "06o_final_",
  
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
    OUTPUT_CACHE
  )
)

# ------------------------------------------------------------
# 15. Final assertions
# ------------------------------------------------------------

stopifnot(
  
  file.exists(OUTPUT_CACHE),
  
  all(
    file.exists(
      file.path(QC_DIR, names(outputs))
    )
  ),
  
  identical(
    
    unname(tools::md5sum(input_paths)),
    
    input_md5
  ),
  
  validation_summary$n_genes == 360L,
  
  validation_summary$n_primary_plof == 4394L,
  
  validation_summary$n_primary_synonymous ==
    213775L,
  
  validation_summary$n_exact_gene_count_comparisons ==
    720L,
  
  validation_summary$n_duplicate_primary_keys ==
    0L,
  
  validation_summary$n_zero_plof_genes ==
    19L,
  
  validation_summary$n_genes_with_plof ==
    341L,
  
  validation_summary$n_zero_plof_background ==
    19L,
  
  validation_summary$n_zero_plof_discordant ==
    0L,
  
  validation_summary$zero_plof_gene_counts_verified,
  
  validation_summary$
    full_constraint_reconciliation_signed_off
)

cat("\n============================================\n")
cat("FINAL CONSTRAINT RECONCILIATION COMPLETE\n")
cat("============================================\n")

cat(
  "\nGenes:", nrow(gene_reconciliation), "\n"
)

cat(
  "Primary HC pLoF SNVs:", nrow(primary_plof), "\n"
)

cat(
  "Primary synonymous SNVs:",
  nrow(primary_synonymous), "\n"
)

cat(
  "Total primary variants:",
  nrow(constraint_aligned), "\n"
)

cat(
  "Exact gene-level count comparisons: 720 / 720\n"
)

cat(
  "Zero-pLoF genes:",
  validation_summary$n_zero_plof_genes,
  "\n"
)

cat(
  "Zero-pLoF background genes:",
  validation_summary$n_zero_plof_background,
  "\n"
)

cat(
  "Zero-pLoF discordant genes:",
  validation_summary$n_zero_plof_discordant,
  "\n"
)

cat(
  "Genes with at least one primary pLoF variant:",
  validation_summary$n_genes_with_plof,
  "\n"
)

cat(
  "Original input caches unchanged: TRUE\n"
)

cat(
  "Full constraint reconciliation signed off: TRUE\n"
)

cat(
  "Authoritative output cache:",
  OUTPUT_CACHE,
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
