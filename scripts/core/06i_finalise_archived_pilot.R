
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06i: FINAL ARCHIVED PILOT RECONCILIATION
#
# Consolidate the archived three-gene extraction,
# historical coverage annotation and synonymous
# consequence prioritisation.
#
# Exact aggregate reconciliation does not establish
# independent allele-level identity.
#
# No network requests.
# No changes to earlier analytical caches.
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

PILOT_PATH <- file.path(
  CACHE_DIR,
  "06_archived_three_gene_pilot.rds"
)

COVERAGE_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_pilot_coverage.rds"
)

COVERAGE_PATH <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_coverage",
  "gnomad.v4.exomes.median_coverage.bw"
)

EXPECTED_COVERAGE_MD5 <-
  "6320d9d2fedc5c3e0a8e4aae34e60561"

DEPTH_THRESHOLD <- 30

AF_THRESHOLD <- 0.001

stopifnot(
  file.exists(PILOT_PATH),
  file.exists(COVERAGE_CACHE),
  file.exists(COVERAGE_PATH),
  
  identical(
    unname(tools::md5sum(COVERAGE_PATH)),
    EXPECTED_COVERAGE_MD5
  )
)

# ------------------------------------------------------------
# 2. Load validated pilot inputs
# ------------------------------------------------------------

pilot <- readRDS(PILOT_PATH)

coverage <- readRDS(COVERAGE_CACHE)

v <- coverage$variants

targets <- pilot$targets

stopifnot(
  
  identical(pilot$release, "4.1"),
  
  identical(pilot$reference, "GRCh38"),
  
  nrow(pilot$variants) == 5106L,
  
  nrow(v) == 3868L,
  
  nrow(targets) == 3L,
  
  coverage$depth_threshold == DEPTH_THRESHOLD,
  
  all(!is.na(v$median_depth)),
  
  !anyDuplicated(
    v[c("requested_gene", "variant_id")]
  )
)

# ------------------------------------------------------------
# 3. Define pilot eligibility
#
# All input variants already satisfy:
#
# - PASS
# - Positive AC
# - SNV
# - AF <= 0.001
#
# Preserve original consequence terms.
# ------------------------------------------------------------

stopifnot(
  
  all(v$sequencing_pass),
  
  all(v$positive_AC),
  
  all(v$is_SNV),
  
  all(v$AF <= AF_THRESHOLD)
)

v <- v %>%
  
  dplyr::mutate(
    
    depth_eligible =
      median_depth >= DEPTH_THRESHOLD,
    
    first_consequence =
      sub("&.*$", "", Consequence),
    
    synonymous_only =
      Consequence == "synonymous_variant",
    
    synonymous_first =
      first_consequence == "synonymous_variant",
    
    primary_plof_eligible =
      
      depth_eligible &
      
      is_plof_consequence &
      
      is_HC,
    
    synonymous_eligible =
      
      depth_eligible &
      
      variant_class == "Synonymous" &
      
      synonymous_only
  )

# ------------------------------------------------------------
# 4. Validate synonymous consequence prioritisation
#
# The only mixed synonymous consequence observed in
# this pilot is splice_region_variant&synonymous_variant.
#
# All other mixed formats must be reviewed before
# extrapolating this rule to the full population.
# ------------------------------------------------------------

mixed_syn <- v %>%
  
  dplyr::filter(
    
    depth_eligible,
    
    variant_class == "Synonymous",
    
    !synonymous_only
  )

stopifnot(
  
  nrow(mixed_syn) == 80L,
  
  all(
    
    mixed_syn$Consequence ==
      
      "splice_region_variant&synonymous_variant"
  ),
  
  all(
    
    v$synonymous_only[
      v$variant_class == "Synonymous"
    ] ==
      
      v$synonymous_first[
        v$variant_class == "Synonymous"
      ]
  ),
  
  !any(
    
    v$primary_plof_eligible &
      
      v$synonymous_eligible
  )
)

cat("\nCHECK 1: MIXED SYNONYMOUS CONSEQUENCES\n")

print(
  
  mixed_syn %>%
    
    dplyr::count(
      
      requested_gene,
      
      Consequence
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 5. Define final pilot populations
# ------------------------------------------------------------

primary_plof <- v %>%
  
  dplyr::filter(
    
    primary_plof_eligible
  )

primary_synonymous <- v %>%
  
  dplyr::filter(
    
    synonymous_eligible
  )

constraint_aligned <- v %>%
  
  dplyr::filter(
    
    primary_plof_eligible |
      
      synonymous_eligible
  )

stopifnot(
  
  nrow(primary_plof) == 112L,
  
  nrow(primary_synonymous) == 3406L,
  
  nrow(constraint_aligned) == 3518L
)

# ------------------------------------------------------------
# 6. Complete reconciliation against frozen counts
# ------------------------------------------------------------

frozen_counts <- dplyr::bind_rows(
  
  targets %>%
    
    dplyr::transmute(
      
      requested_gene = gene,
      
      variant_class = "HC pLoF",
      
      frozen_count = plof_obs
    ),
  
  targets %>%
    
    dplyr::transmute(
      
      requested_gene = gene,
      
      variant_class = "Synonymous",
      
      frozen_count = syn_obs
    )
)

reconciliation <- v %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    variant_class
  ) %>%
  
  dplyr::summarise(
    
    n_before_depth =
      dplyr::n(),
    
    n_below_depth =
      sum(!depth_eligible),
    
    n_after_depth =
      sum(depth_eligible),
    
    n_consequence_excluded =
      
      sum(
        
        depth_eligible &
          
          !primary_plof_eligible &
          
          !synonymous_eligible
      ),
    
    n_final =
      
      sum(
        
        primary_plof_eligible |
          
          synonymous_eligible
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::left_join(
    
    frozen_counts,
    
    by = c(
      
      "requested_gene",
      
      "variant_class"
    )
  ) %>%
  
  dplyr::mutate(
    
    final_difference =
      
      n_final - frozen_count,
    
    exact_count_match =
      
      final_difference == 0
  )

stopifnot(
  
  nrow(reconciliation) == 6L,
  
  all(reconciliation$exact_count_match),
  
  all(
    
    reconciliation$n_before_depth ==
      
      reconciliation$n_below_depth +
      
      reconciliation$n_after_depth
  ),
  
  all(
    
    reconciliation$n_after_depth ==
      
      reconciliation$n_consequence_excluded +
      
      reconciliation$n_final
  )
)

cat("\nCHECK 2: FINAL CONSTRAINT RECONCILIATION\n")

print(
  
  reconciliation,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Primary pLoF quality characteristics
#
# No further exclusions are introduced.
# ------------------------------------------------------------

plof_qc <- primary_plof %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    group,
    
    requested_transcript
  ) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_unique_variants =
      dplyr::n_distinct(variant_id),
    
    n_singletons =
      sum(AC == 1),
    
    total_AC =
      sum(AC),
    
    n_flagged_HC =
      sum(loftee_flagged),
    
    n_segdup =
      sum(segdup),
    
    n_lcr =
      sum(lcr),
    
    n_stop_gained = sum(
      
      vapply(
        
        strsplit(
          Consequence,
          "&",
          fixed = TRUE
        ),
        
        function(x)
          "stop_gained" %in% x,
        
        logical(1)
      )
    ),
    
    n_essential_splice = sum(
      
      vapply(
        
        strsplit(
          Consequence,
          "&",
          fixed = TRUE
        ),
        
        function(x)
          
          any(
            
            x %in% c(
              
              "splice_acceptor_variant",
              
              "splice_donor_variant"
            )
          ),
        
        logical(1)
      )
    ),
    
    min_depth =
      min(median_depth),
    
    median_depth_value =
      median(median_depth),
    
    .groups = "drop"
  )

cat("\nCHECK 3: PRIMARY PLOF CHARACTERISTICS\n")

print(
  
  plof_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Preserve exclusion reasons
#
# Maintain all candidate variants for subsequent
# methodological and technical sensitivity analyses.
# ------------------------------------------------------------

v <- v %>%
  
  dplyr::mutate(
    
    primary_status = dplyr::case_when(
      
      !depth_eligible ~
        
        "Excluded: median depth below 30",
      
      primary_plof_eligible ~
        
        "Included: HC pLoF SNV",
      
      synonymous_eligible ~
        
        "Included: synonymous SNV",
      
      variant_class == "Synonymous" &
        
        !synonymous_only ~
        
        "Excluded: mixed splice-region/synonymous",
      
      TRUE ~
        
        "Unclassified"
    )
  )

stopifnot(
  
  !any(v$primary_status == "Unclassified")
)

exclusion_qc <- v %>%
  
  dplyr::count(
    
    requested_gene,
    
    variant_class,
    
    primary_status
  )

cat("\nCHECK 4: FINAL ELIGIBILITY INVENTORY\n")

print(
  
  exclusion_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Record methodological decisions
# ------------------------------------------------------------

eligibility_definition <- list(
  
  release = "4.1",
  
  dataset = "exomes",
  
  reference_genome = "GRCh38",
  
  transcript_strategy =
    "Frozen representative Ensembl transcript",
  
  variant_type = "SNV",
  
  sequencing_filter = "PASS",
  
  allele_count_rule = "AC > 0",
  
  allele_frequency_threshold =
    AF_THRESHOLD,
  
  allele_frequency_definition =
    "Global exome AF",
  
  allele_frequency_operator =
    "<=",
  
  median_depth_threshold =
    DEPTH_THRESHOLD,
  
  coverage_md5 =
    EXPECTED_COVERAGE_MD5,
  
  coverage_resource =
    coverage$coverage_provenance,
  
  loftee_classification = "HC",
  
  plof_consequences = c(
    
    "stop_gained",
    
    "frameshift_variant",
    
    "splice_acceptor_variant",
    
    "splice_donor_variant"
  ),
  
  retain_HC_flags = TRUE,
  
  retain_segdup = TRUE,
  
  retain_lcr = TRUE,
  
  pilot_synonymous_rule =
    "Unmixed synonymous_variant",
  
  full_population_consequence_hierarchy_verified =
    FALSE,
  
  exact_aggregate_reconciliation =
    TRUE,
  
  exact_allele_level_identity_verified =
    FALSE,
  
  exact_internal_coverage_resource_verified =
    FALSE,
  
  extended_indel_coverage_definition =
    "Not yet finalised"
)

# ------------------------------------------------------------
# 10. Overall validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    nrow(targets),
  
  n_archived_candidate_records =
    nrow(pilot$variants),
  
  n_provisional_constraint_SNvs =
    nrow(v),
  
  n_missing_depth =
    sum(is.na(v$median_depth)),
  
  n_depth_excluded =
    sum(!v$depth_eligible),
  
  n_consequence_excluded =
    nrow(mixed_syn),
  
  n_primary_plof =
    nrow(primary_plof),
  
  n_primary_synonymous =
    nrow(primary_synonymous),
  
  n_final_constraint_aligned =
    nrow(constraint_aligned),
  
  n_count_comparisons =
    nrow(reconciliation),
  
  n_exact_count_matches =
    sum(reconciliation$exact_count_match),
  
  n_count_mismatches =
    sum(!reconciliation$exact_count_match)
)

cat("\nCHECK 5: OVERALL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Preserve final pilot outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_archived_pilot_final_reconciliation.csv" =
    reconciliation,
  
  "06_archived_pilot_final_plof_qc.csv" =
    plof_qc,
  
  "06_archived_pilot_final_exclusions.csv" =
    exclusion_qc,
  
  "06_archived_pilot_final_validation_summary.csv" =
    validation_summary,
  
  "06_archived_pilot_final_primary_plof.csv" =
    primary_plof
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_pilot_final.rds"
)

saveRDS(
  
  list(
    
    eligibility_definition =
      eligibility_definition,
    
    targets =
      targets,
    
    annotated_candidates =
      v,
    
    primary_plof =
      primary_plof,
    
    primary_synonymous =
      primary_synonymous,
    
    constraint_aligned =
      constraint_aligned,
    
    mixed_synonymous =
      mixed_syn,
    
    reconciliation =
      reconciliation,
    
    plof_qc =
      plof_qc,
    
    exclusion_qc =
      exclusion_qc,
    
    validation_summary =
      validation_summary,
    
    original_candidate_cache =
      PILOT_PATH,
    
    original_coverage_cache =
      COVERAGE_CACHE
  ),
  
  output_cache
)

stopifnot(
  
  file.exists(output_cache),
  
  all(
    
    file.exists(
      
      file.path(
        QC_DIR,
        names(outputs)
      )
    )
  )
)

cat("\n============================================\n")
cat("ARCHIVED PILOT FINAL VALIDATION COMPLETE\n")
cat("============================================\n")

cat("\nPrimary pLoF SNVs:", nrow(primary_plof), "\n")

cat(
  "Primary synonymous SNVs:",
  nrow(primary_synonymous),
  "\n"
)

cat(
  "Exact count comparisons:",
  sum(reconciliation$exact_count_match),
  "/",
  nrow(reconciliation),
  "\n",
  sep = ""
)

cat("\nFinal pilot cache:", output_cache, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
