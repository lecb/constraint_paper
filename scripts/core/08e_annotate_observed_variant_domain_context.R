
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08e: OBSERVED VARIANT-DOMAIN CONTEXT
#
# Primary population:
#   2912 validated constraint-aligned stop-gained SNVs
#
# Primary domain definition:
#   Archived Ensembl 105 InterPro coordinates
#   InterPro 86.0 Domain-type classification
#
# Primary boundaries:
#   Unique start/end coordinates of consolidated
#   same-accession intervals
#
# Objectives:
#   1. Annotate every primary stop-gained variant.
#   2. Independently verify variant-domain metrics.
#   3. Construct gene-level descriptive summaries.
#   4. Preserve all 360 original representative genes.
#   5. Establish exact analytical denominators.
#
# No hypothesis tests.
# No architecture-adjusted permutation tests.
# No mutation-opportunity modelling.
# No modification of upstream analytical caches.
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

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

POSITION_PATH <- file.path(
  CACHE_DIR,
  "07_primary_truncation_positions.rds"
)

SEQUENCE_PATH <- file.path(
  CACHE_DIR,
  "08_verified_protein_sequences.rds"
)

ACQUISITION_QC_PATH <- file.path(
  CACHE_DIR,
  "08_interpro_batch_completeness_qc.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_observed_variant_domain_context.rds"
)

input_paths <- c(
  ARCHITECTURE_PATH,
  POSITION_PATH,
  SEQUENCE_PATH,
  ACQUISITION_QC_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative analytical inputs
# ------------------------------------------------------------

architecture <- readRDS(
  ARCHITECTURE_PATH
)

positions <- readRDS(
  POSITION_PATH
)

sequences <- readRDS(
  SEQUENCE_PATH
)

acquisition_qc <- readRDS(
  ACQUISITION_QC_PATH
)

stopifnot(
  
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  
  isTRUE(
    sequences$validation_summary$
      protein_sequence_verification_complete
  ),
  
  isTRUE(
    acquisition_qc$validation_summary$
      targeted_batch_completeness_verified
  ),
  
  identical(
    architecture$classification_release,
    "InterPro 86.0"
  )
)

primary_variants <- positions$validated_variants

gene_architecture <- architecture$gene_architecture

residue_architecture <- architecture$residue_architecture

boundary_reference <- architecture$boundary_reference

original_domains <- architecture$original_domain_intervals

consolidated_domains <- architecture$consolidated_domains

union_domains <- architecture$union_domains

stopifnot(
  
  nrow(primary_variants) == 2912L,
  
  nrow(gene_architecture) == 360L,
  
  length(residue_architecture) == 360L,
  
  length(boundary_reference) == 360L,
  
  nrow(original_domains) == 3498L,
  
  nrow(consolidated_domains) == 1868L,
  
  nrow(union_domains) == 1239L,
  
  sum(
    gene_architecture$has_domain_annotation
  ) == 330L,
  
  sum(
    gene_architecture$
      position_and_domain_evaluable
  ) == 301L,
  
  sum(
    gene_architecture$protein_length_aa
  ) == 473238L,
  
  !anyDuplicated(
    gene_architecture$gene
  ),
  
  !anyDuplicated(
    primary_variants[
      c(
        "requested_gene",
        "variant_id"
      )
    ]
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Establish variant identity and protein mapping
# ------------------------------------------------------------

variant_reference <- primary_variants %>%
  
  dplyr::transmute(
    
    variant_row =
      dplyr::row_number(),
    
    gene =
      requested_gene,
    
    transcript =
      requested_transcript,
    
    group =
      as.character(group),
    
    variant_id,
    
    protein_id =
      ENSP_stable,
    
    aa_position =
      as.integer(aa_position),
    
    variant_protein_length =
      protein_length_aa,
    
    rel_pos
  )

protein_mapping <- architecture$protein_reference %>%
  
  dplyr::transmute(
    
    gene,
    
    transcript,
    
    group =
      as.character(group),
    
    protein_id,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    sequence_verified
  )

stopifnot(
  
  !anyDuplicated(protein_mapping$gene),
  
  all(protein_mapping$sequence_verified)
)

variant_reference <- variant_reference %>%
  
  dplyr::left_join(
    
    protein_mapping,
    
    by = c(
      "gene",
      "transcript",
      "group",
      "protein_id"
    )
  ) %>%
  
  dplyr::left_join(
    
    gene_architecture %>%
      
      dplyr::select(
        
        gene,
        
        has_domain_annotation,
        
        position_and_domain_evaluable,
        
        n_domain_covered_residues,
        
        domain_coverage_fraction,
        
        n_consolidated_boundaries,
        
        last_domain_end,
        
        uniform_residue_median_boundary_distance
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    protein_identity_valid =
      
      !is.na(versioned_protein_id) &
      
      sequence_verified &
      
      variant_protein_length ==
      protein_length_aa,
    
    position_in_bounds =
      
      aa_position >= 1L &
      
      aa_position <= protein_length_aa,
    
    relative_position_matches =
      
      abs(
        
        rel_pos -
          
          aa_position / protein_length_aa
        
      ) < 1e-12
  )

stopifnot(
  
  nrow(variant_reference) == 2912L,
  
  all(variant_reference$protein_identity_valid),
  
  all(variant_reference$position_in_bounds),
  
  all(variant_reference$relative_position_matches),
  
  !anyNA(
    variant_reference$has_domain_annotation
  ),
  
  sum(
    variant_reference$has_domain_annotation
  ) == 2780L
)

identity_qc <- variant_reference %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_protein_identity_valid =
      sum(protein_identity_valid),
    
    n_positions_in_bounds =
      sum(position_in_bounds),
    
    n_relative_positions_matching =
      sum(relative_position_matches),
    
    n_domain_evaluable =
      sum(has_domain_annotation),
    
    .groups = "drop"
  )

cat("\nCHECK 2: VARIANT-PROTEIN RECONCILIATION\n")

print(
  identity_qc,
  width = Inf
)

# ------------------------------------------------------------
# 4. Retrieve residue-level architecture
#
# For proteins without domain-type annotations:
#   Domain-dependent metrics are NA.
#
# Preserve a separate annotation-overlap indicator
# describing the literal annotation mask.
#
# FALSE in this literal mask does not demonstrate
# absence of biological domains.
# ------------------------------------------------------------

annotate_one_gene <- function(gene_name) {
  
  v <- variant_reference[
    variant_reference$gene == gene_name,
    ,
    drop = FALSE
  ]
  
  r <- residue_architecture[[gene_name]]
  
  stopifnot(
    
    !is.null(r),
    
    nrow(r) ==
      unique(v$protein_length_aa),
    
    identical(
      
      r$aa_position,
      
      seq_len(nrow(r))
    )
  )
  
  selected <- r[
    v$aa_position,
    ,
    drop = FALSE
  ]
  
  stopifnot(
    
    identical(
      
      as.integer(selected$aa_position),
      
      as.integer(v$aa_position)
    )
  )
  
  has_domains <- unique(
    v$has_domain_annotation
  )
  
  stopifnot(
    length(has_domains) == 1L
  )
  
  dplyr::bind_cols(
    
    v,
    
    tibble::tibble(
      
      literal_annotation_overlap =
        selected$within_annotated_domain,
      
      within_annotated_domain =
        
        if (has_domains) {
          
          selected$within_annotated_domain
          
        } else {
          
          rep(NA, nrow(v))
        },
      
      original_annotation_depth =
        
        if (has_domains) {
          
          selected$original_annotation_depth
          
        } else {
          
          rep(NA_integer_, nrow(v))
        },
      
      consolidated_annotation_depth =
        
        if (has_domains) {
          
          selected$consolidated_annotation_depth
          
        } else {
          
          rep(NA_integer_, nrow(v))
        },
      
      distance_original_boundary_aa =
        selected$distance_original_boundary_aa,
      
      distance_consolidated_boundary_aa =
        selected$distance_consolidated_boundary_aa,
      
      distance_union_boundary_aa =
        selected$distance_union_boundary_aa,
      
      after_last_domain =
        selected$after_last_domain,
      
      downstream_covered_residues =
        
        if (has_domains) {
          
          selected$downstream_covered_residues
          
        } else {
          
          rep(NA_integer_, nrow(v))
        },
      
      fraction_domain_coverage_downstream =
        selected$fraction_domain_coverage_downstream
    )
  )
}

variant_domain <- dplyr::bind_rows(
  
  lapply(
    
    unique(variant_reference$gene),
    
    annotate_one_gene
  )
) %>%
  
  dplyr::arrange(variant_row) %>%
  
  dplyr::mutate(
    
    relative_boundary_distance =
      
      distance_consolidated_boundary_aa /
      protein_length_aa,
    
    fraction_domain_coverage_retained =
      
      1 -
      fraction_domain_coverage_downstream,
    
    at_consolidated_boundary =
      
      distance_consolidated_boundary_aa == 0L,
    
    predicted_retained_aa =
      aa_position - 1L,
    
    predicted_untranslated_aa =
      protein_length_aa - aa_position + 1L,
    
    annotation_status =
      
      dplyr::if_else(
        
        has_domain_annotation,
        
        "Domain context evaluable",
        
        "No domain-type annotations returned"
      )
  )

stopifnot(
  
  nrow(variant_domain) == 2912L,
  
  identical(
    
    variant_domain$variant_row,
    
    seq_len(2912L)
  ),
  
  identical(
    
    variant_domain$variant_id,
    
    primary_variants$variant_id
  )
)

# ------------------------------------------------------------
# 5. Validate missingness and metric ranges
# ------------------------------------------------------------

domain_metrics <- c(
  
  "within_annotated_domain",
  
  "original_annotation_depth",
  
  "consolidated_annotation_depth",
  
  "distance_original_boundary_aa",
  
  "distance_consolidated_boundary_aa",
  
  "distance_union_boundary_aa",
  
  "relative_boundary_distance",
  
  "after_last_domain",
  
  "downstream_covered_residues",
  
  "fraction_domain_coverage_downstream",
  
  "fraction_domain_coverage_retained",
  
  "at_consolidated_boundary"
)

evaluable <- variant_domain %>%
  
  dplyr::filter(
    has_domain_annotation
  )

not_evaluable <- variant_domain %>%
  
  dplyr::filter(
    !has_domain_annotation
  )

stopifnot(
  
  nrow(evaluable) == 2780L,
  
  nrow(not_evaluable) == 132L,
  
  all(
    
    stats::complete.cases(
      evaluable[domain_metrics]
    )
  ),
  
  all(
    
    is.na(
      not_evaluable[domain_metrics]
    )
  ),
  
  all(
    !not_evaluable$literal_annotation_overlap
  ),
  
  all(
    evaluable$distance_original_boundary_aa >= 0
  ),
  
  all(
    
    evaluable$distance_original_boundary_aa <=
      
      evaluable$distance_consolidated_boundary_aa
  ),
  
  all(
    
    evaluable$distance_consolidated_boundary_aa <=
      
      evaluable$distance_union_boundary_aa
  ),
  
  all(
    
    evaluable$relative_boundary_distance >= 0 &
      
      evaluable$relative_boundary_distance <= 1
  ),
  
  all(
    
    evaluable$fraction_domain_coverage_downstream >= 0 &
      
      evaluable$fraction_domain_coverage_downstream <= 1
  ),
  
  all(
    
    evaluable$downstream_covered_residues <=
      
      evaluable$n_domain_covered_residues
  ),
  
  all(
    
    evaluable$downstream_covered_residues <=
      
      evaluable$predicted_untranslated_aa
  ),
  
  all(
    
    abs(
      
      evaluable$fraction_domain_coverage_downstream +
        
        evaluable$fraction_domain_coverage_retained -
        
        1
      
    ) < 1e-12
  )
)

missingness_qc <- tibble::tibble(
  
  metric =
    domain_metrics,
  
  n_evaluable_nonmissing =
    
    vapply(
      
      evaluable[domain_metrics],
      
      function(x) sum(!is.na(x)),
      
      integer(1)
    ),
  
  n_nonevaluable_missing =
    
    vapply(
      
      not_evaluable[domain_metrics],
      
      function(x) sum(is.na(x)),
      
      integer(1)
    )
)

cat("\nCHECK 3: DOMAIN METRIC MISSINGNESS\n")

print(
  missingness_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Independent verification against interval coordinates
#
# Recalculate:
#   Domain overlap
#   Original boundary distance
#   Consolidated boundary distance
#   Union boundary distance
#   After-last-domain status
#   Downstream domain-covered residues
#
# Downstream coverage is independently calculated
# from the lengths of non-overlapping union intervals.
# ------------------------------------------------------------

original_by_gene <- split(
  
  original_domains,
  
  original_domains$gene
)

consolidated_by_gene <- split(
  
  consolidated_domains,
  
  consolidated_domains$gene
)

union_by_gene <- split(
  
  union_domains,
  
  union_domains$gene
)

verify_one_variant <- function(i) {
  
  v <- evaluable[i, ]
  
  g <- v$gene[[1]]
  
  p <- v$aa_position[[1]]
  
  original <- original_by_gene[[g]]
  
  consolidated <- consolidated_by_gene[[g]]
  
  union_d <- union_by_gene[[g]]
  
  stopifnot(
    
    NROW(original) > 0L,
    
    NROW(consolidated) > 0L,
    
    NROW(union_d) > 0L
  )
  
  expected_overlap <- any(
    
    p >= original$domain_start &
      
      p <= original$domain_end
  )
  
  expected_original_distance <- min(
    
    abs(
      
      p - c(
        
        original$domain_start,
        
        original$domain_end
      )
    )
  )
  
  expected_consolidated_distance <- min(
    
    abs(
      
      p - c(
        
        consolidated$domain_start,
        
        consolidated$domain_end
      )
    )
  )
  
  expected_union_distance <- min(
    
    abs(
      
      p - c(
        
        union_d$region_start,
        
        union_d$region_end
      )
    )
  )
  
  expected_after_last <- p >
    
    max(
      union_d$region_end
    )
  
  expected_downstream <- sum(
    
    pmax(
      
      0L,
      
      union_d$region_end -
        
        pmax(
          
          union_d$region_start,
          
          p
          
        ) + 1L
    )
  )
  
  expected_total_coverage <- sum(
    
    union_d$region_end -
      
      union_d$region_start + 1L
  )
  
  expected_fraction <-
    
    expected_downstream /
    
    expected_total_coverage
  
  tibble::tibble(
    
    variant_row =
      v$variant_row,
    
    gene =
      g,
    
    variant_id =
      v$variant_id,
    
    group =
      v$group,
    
    overlap_matches =
      
      expected_overlap ==
      
      v$within_annotated_domain,
    
    original_distance_matches =
      
      expected_original_distance ==
      
      v$distance_original_boundary_aa,
    
    consolidated_distance_matches =
      
      expected_consolidated_distance ==
      
      v$distance_consolidated_boundary_aa,
    
    union_distance_matches =
      
      expected_union_distance ==
      
      v$distance_union_boundary_aa,
    
    after_last_matches =
      
      expected_after_last ==
      
      v$after_last_domain,
    
    downstream_count_matches =
      
      expected_downstream ==
      
      v$downstream_covered_residues,
    
    total_coverage_matches =
      
      expected_total_coverage ==
      
      v$n_domain_covered_residues,
    
    downstream_fraction_matches =
      
      abs(
        
        expected_fraction -
          
          v$fraction_domain_coverage_downstream
        
      ) < 1e-12
  )
}

independent_qc <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(nrow(evaluable)),
    
    verify_one_variant
  )
)

verification_columns <- c(
  
  "overlap_matches",
  
  "original_distance_matches",
  
  "consolidated_distance_matches",
  
  "union_distance_matches",
  
  "after_last_matches",
  
  "downstream_count_matches",
  
  "total_coverage_matches",
  
  "downstream_fraction_matches"
)

independent_qc$all_metrics_match <- apply(
  
  independent_qc[verification_columns],
  
  1,
  
  function(x) all(x)
)

verification_problems <- independent_qc %>%
  
  dplyr::filter(
    
    is.na(all_metrics_match) |
      
      !all_metrics_match
  )

independent_qc_summary <- independent_qc %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    dplyr::across(
      
      dplyr::all_of(verification_columns),
      
      ~ sum(.x, na.rm = TRUE),
      
      .names = "n_{.col}"
    ),
    
    n_all_metrics_match =
      sum(all_metrics_match, na.rm = TRUE),
    
    .groups = "drop"
  )

cat("\nCHECK 4: INDEPENDENT INTERVAL-BASED VERIFICATION\n")

print(
  
  independent_qc_summary,
  
  width = Inf
)

readr::write_csv(
  
  verification_problems,
  
  file.path(
    
    QC_DIR,
    
    "08e_independent_verification_problems.csv"
  )
)

stopifnot(
  
  nrow(independent_qc) == 2780L,
  
  nrow(verification_problems) == 0L,
  
  all(independent_qc$all_metrics_match)
)

# ------------------------------------------------------------
# 7. Validate biologically consistent metric relationships
# ------------------------------------------------------------

stopifnot(
  
  all(
    
    evaluable$within_annotated_domain ==
      
      (evaluable$consolidated_annotation_depth > 0L)
  ),
  
  all(
    
    evaluable$after_last_domain ==
      
      (evaluable$aa_position >
         evaluable$last_domain_end)
  ),
  
  all(
    
    evaluable$after_last_domain ==
      
      (evaluable$downstream_covered_residues == 0L)
  ),
  
  all(
    
    !evaluable$within_annotated_domain[
      evaluable$after_last_domain
    ]
  ),
  
  all(
    
    evaluable$within_annotated_domain[
      evaluable$at_consolidated_boundary
    ]
  ),
  
  all(
    
    evaluable$downstream_covered_residues[
      evaluable$within_annotated_domain
    ] >= 1L
  ),
  
  all(
    
    evaluable$predicted_retained_aa +
      
      evaluable$predicted_untranslated_aa ==
      
      evaluable$protein_length_aa
  )
)

cat("\nCHECK 5: METRIC CONSISTENCY\n")

cat("Domain overlap/depth agreement: PASS\n")

cat("After-last-domain status: PASS\n")

cat("Downstream coverage consistency: PASS\n")

cat("Boundary residue inclusion: PASS\n")

cat("Predicted retained sequence length: PASS\n")

# ------------------------------------------------------------
# 8. Variant-level denominator reconciliation
# ------------------------------------------------------------

denominator_qc <- variant_domain %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_original_variants =
      dplyr::n(),
    
    n_original_genes =
      dplyr::n_distinct(gene),
    
    n_domain_evaluable_variants =
      
      sum(has_domain_annotation),
    
    n_nonevaluable_variants =
      
      sum(!has_domain_annotation),
    
    n_domain_evaluable_genes =
      
      dplyr::n_distinct(
        
        gene[has_domain_annotation]
      ),
    
    n_nonevaluable_genes =
      
      dplyr::n_distinct(
        
        gene[!has_domain_annotation]
      ),
    
    .groups = "drop"
  )

stopifnot(
  
  denominator_qc$n_domain_evaluable_variants[
    denominator_qc$group == "Discordant"
  ] == 688L,
  
  denominator_qc$n_domain_evaluable_variants[
    denominator_qc$group == "Background"
  ] == 2092L,
  
  denominator_qc$n_domain_evaluable_genes[
    denominator_qc$group == "Discordant"
  ] == 31L,
  
  denominator_qc$n_domain_evaluable_genes[
    denominator_qc$group == "Background"
  ] == 270L
)

cat("\nCHECK 6: FINAL VARIANT-DOMAIN DENOMINATORS\n")

print(
  denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 9. Pooled descriptive variant summaries
#
# These are variant-weighted descriptions.
# They must not be interpreted as independent
# gene-level statistical comparisons.
# ------------------------------------------------------------

pooled_summary <- evaluable %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_within_domain =
      sum(within_annotated_domain),
    
    proportion_within_domain =
      mean(within_annotated_domain),
    
    median_boundary_distance_aa =
      
      stats::median(
        distance_consolidated_boundary_aa
      ),
    
    median_relative_boundary_distance =
      
      stats::median(
        relative_boundary_distance
      ),
    
    n_at_boundary =
      sum(at_consolidated_boundary),
    
    n_after_last_domain =
      sum(after_last_domain),
    
    proportion_after_last_domain =
      mean(after_last_domain),
    
    median_downstream_domain_fraction =
      
      stats::median(
        fraction_domain_coverage_downstream
      ),
    
    median_original_boundary_distance_aa =
      
      stats::median(
        distance_original_boundary_aa
      ),
    
    median_union_boundary_distance_aa =
      
      stats::median(
        distance_union_boundary_aa
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 7: POOLED VARIANT DESCRIPTIONS\n")

print(
  pooled_summary,
  width = Inf
)

# ------------------------------------------------------------
# 10. Construct gene-level observed summaries
#
# Every gene contributes one summary value per metric.
#
# Genes with one evaluable variant are retained for
# descriptive median and proportion calculations.
#
# Sampling variability from unequal variant counts
# will be addressed in subsequent analyses.
# ------------------------------------------------------------

observed_gene_summary <- evaluable %>%
  
  dplyr::group_by(
    gene,
    group
  ) %>%
  
  dplyr::summarise(
    
    n_domain_evaluable_variants =
      dplyr::n(),
    
    n_distinct_variant_positions =
      
      dplyr::n_distinct(aa_position),
    
    n_within_domain =
      sum(within_annotated_domain),
    
    proportion_within_domain =
      mean(within_annotated_domain),
    
    median_boundary_distance_aa =
      
      stats::median(
        distance_consolidated_boundary_aa
      ),
    
    mean_boundary_distance_aa =
      
      mean(
        distance_consolidated_boundary_aa
      ),
    
    median_relative_boundary_distance =
      
      stats::median(
        relative_boundary_distance
      ),
    
    proportion_at_boundary =
      mean(at_consolidated_boundary),
    
    n_after_last_domain =
      sum(after_last_domain),
    
    proportion_after_last_domain =
      mean(after_last_domain),
    
    median_downstream_domain_fraction =
      
      stats::median(
        fraction_domain_coverage_downstream
      ),
    
    mean_downstream_domain_fraction =
      
      mean(
        fraction_domain_coverage_downstream
      ),
    
    median_downstream_covered_residues =
      
      stats::median(
        downstream_covered_residues
      ),
    
    median_original_boundary_distance_aa =
      
      stats::median(
        distance_original_boundary_aa
      ),
    
    median_union_boundary_distance_aa =
      
      stats::median(
        distance_union_boundary_aa
      ),
    
    median_relative_variant_position =
      
      stats::median(rel_pos),
    
    .groups = "drop"
  )

stopifnot(
  
  nrow(observed_gene_summary) == 301L,
  
  !anyDuplicated(
    observed_gene_summary$gene
  ),
  
  sum(
    
    observed_gene_summary$
      n_domain_evaluable_variants
    
  ) == 2780L
)

# ------------------------------------------------------------
# 11. Preserve all 360 primary representative genes
#
# Distinguish:
#   No primary stop-gained variants
#   Stop-gained variants but no domain annotations
#   Both variants and domain annotations available
#
# Undefined proportions and distances remain NA.
# ------------------------------------------------------------

gene_summary <- gene_architecture %>%
  
  dplyr::left_join(
    
    observed_gene_summary,
    
    by = c(
      "gene",
      "group"
    )
  ) %>%
  
  dplyr::mutate(
    
    n_domain_evaluable_variants =
      
      dplyr::coalesce(
        
        n_domain_evaluable_variants,
        
        0L
      ),
    
    observed_domain_evaluable =
      
      n_domain_evaluable_variants > 0L,
    
    observed_domain_status =
      
      dplyr::case_when(
        
        n_primary_stop_gained == 0L ~
          
          "No primary stop-gained variants",
        
        !has_domain_annotation ~
          
          "No domain-type annotations returned",
        
        TRUE ~
          
          "Observed domain context evaluable"
      )
  )

stopifnot(
  
  nrow(gene_summary) == 360L,
  
  !anyDuplicated(gene_summary$gene),
  
  sum(
    gene_summary$observed_domain_evaluable
  ) == 301L,
  
  all(
    
    gene_summary$observed_domain_evaluable ==
      
      gene_summary$position_and_domain_evaluable
  ),
  
  sum(
    
    gene_summary$n_domain_evaluable_variants
    
  ) == 2780L,
  
  all(
    
    gene_summary$n_domain_evaluable_variants <=
      
      gene_summary$n_primary_stop_gained
  ),
  
  all(
    
    gene_summary$n_domain_evaluable_variants[
      gene_summary$observed_domain_evaluable
    ] ==
      
      gene_summary$n_primary_stop_gained[
        gene_summary$observed_domain_evaluable
      ]
  )
)

gene_status_qc <- gene_summary %>%
  
  dplyr::count(
    
    group,
    
    observed_domain_status,
    
    name = "n_genes"
  )

cat("\nCHECK 8: GENE-LEVEL ANALYTICAL STATUS\n")

print(
  
  gene_status_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 12. Equally gene-weighted descriptive summaries
#
# No P-values.
# No group-level hypothesis tests.
# ------------------------------------------------------------

metric_spec <- tibble::tibble(
  
  metric = c(
    
    "proportion_within_domain",
    
    "median_boundary_distance_aa",
    
    "median_relative_boundary_distance",
    
    "proportion_after_last_domain",
    
    "median_downstream_domain_fraction",
    
    "median_original_boundary_distance_aa",
    
    "median_union_boundary_distance_aa",
    
    "median_relative_variant_position"
  ),
  
  label = c(
    
    "Proportion within annotated domains",
    
    "Median consolidated boundary distance (aa)",
    
    "Median relative boundary distance",
    
    "Proportion after last annotated domain",
    
    "Median downstream domain coverage fraction",
    
    "Median original boundary distance (aa)",
    
    "Median union boundary distance (aa)",
    
    "Median relative variant position"
  )
)

summarise_metric <- function(metric_name, metric_label) {
  
  gene_summary %>%
    
    dplyr::filter(
      observed_domain_evaluable
    ) %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        
        sum(
          !is.na(.data[[metric_name]])
        ),
      
      median =
        
        stats::median(
          
          .data[[metric_name]],
          
          na.rm = TRUE
        ),
      
      q1 =
        
        as.numeric(
          
          stats::quantile(
            
            .data[[metric_name]],
            
            probs = 0.25,
            
            type = 7,
            
            na.rm = TRUE
          )
        ),
      
      q3 =
        
        as.numeric(
          
          stats::quantile(
            
            .data[[metric_name]],
            
            probs = 0.75,
            
            type = 7,
            
            na.rm = TRUE
          )
        ),
      
      .groups = "drop"
    ) %>%
    
    dplyr::mutate(
      
      metric = metric_name,
      
      label = metric_label,
      
      .before = 1
    )
}

gene_level_descriptive <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(nrow(metric_spec)),
    
    function(i) {
      
      summarise_metric(
        
        metric_spec$metric[[i]],
        
        metric_spec$label[[i]]
      )
    }
  )
)

stopifnot(
  
  nrow(gene_level_descriptive) == 16L,
  
  all(
    
    gene_level_descriptive$n_genes[
      gene_level_descriptive$group == "Discordant"
    ] == 31L
  ),
  
  all(
    
    gene_level_descriptive$n_genes[
      gene_level_descriptive$group == "Background"
    ] == 270L
  )
)

cat("\nCHECK 9: EQUALLY GENE-WEIGHTED DESCRIPTIONS\n")

print(
  
  gene_level_descriptive,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Gene-level variant-count inventory
#
# Important for interpreting uncertainty in
# gene-level medians and proportions.
# ------------------------------------------------------------

variant_count_qc <- gene_summary %>%
  
  dplyr::filter(
    observed_domain_evaluable
  ) %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_variants =
      
      sum(
        n_domain_evaluable_variants
      ),
    
    minimum_variants =
      
      min(
        n_domain_evaluable_variants
      ),
    
    median_variants =
      
      stats::median(
        n_domain_evaluable_variants
      ),
    
    maximum_variants =
      
      max(
        n_domain_evaluable_variants
      ),
    
    n_genes_with_one_variant =
      
      sum(
        n_domain_evaluable_variants == 1L
      ),
    
    n_genes_with_at_least_five_variants =
      
      sum(
        n_domain_evaluable_variants >= 5L
      ),
    
    n_genes_with_at_least_ten_variants =
      
      sum(
        n_domain_evaluable_variants >= 10L
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 10: GENE-LEVEL VARIANT COUNTS\n")

print(
  variant_count_qc,
  width = Inf
)

# ------------------------------------------------------------
# 14. Preserve non-evaluable variants and genes
# ------------------------------------------------------------

variants_without_domains <- variant_domain %>%
  
  dplyr::filter(
    !has_domain_annotation
  )

genes_without_observed_context <- gene_summary %>%
  
  dplyr::filter(
    !observed_domain_evaluable
  )

stopifnot(
  
  nrow(variants_without_domains) == 132L,
  
  nrow(genes_without_observed_context) == 59L,
  
  dplyr::n_distinct(
    variants_without_domains$gene
  ) == 23L,
  
  identical(
    
    unique(
      
      variants_without_domains$gene[
        variants_without_domains$group ==
          "Discordant"
      ]
    ),
    
    "UNC79"
  )
)

# ------------------------------------------------------------
# 15. Reintegrate domain context with original variants
#
# Preserve all original variant fields.
# Add new fields without overwriting upstream
# annotation or position fields.
# ------------------------------------------------------------

domain_fields <- c(
  
  "versioned_protein_id",
  
  "has_domain_annotation",
  
  "position_and_domain_evaluable",
  
  "n_domain_covered_residues",
  
  "domain_coverage_fraction",
  
  "n_consolidated_boundaries",
  
  "last_domain_end",
  
  "uniform_residue_median_boundary_distance",
  
  "literal_annotation_overlap",
  
  domain_metrics,
  
  "annotation_status"
)

domain_fields <- unique(domain_fields)

stopifnot(
  
  all(
    domain_fields %in% names(variant_domain)
  )
)

new_fields <- variant_domain[
  domain_fields
]

# Prefix any field that already exists upstream,
# ensuring that no original field is replaced.

overlapping_names <- intersect(
  
  names(primary_variants),
  
  names(new_fields)
)

if (length(overlapping_names) > 0L) {
  
  names(new_fields)[
    
    names(new_fields) %in%
      overlapping_names
    
  ] <- paste0(
    
    "domain_context_",
    
    names(new_fields)[
      
      names(new_fields) %in%
        overlapping_names
    ]
  )
}

stopifnot(
  
  length(
    
    intersect(
      
      names(primary_variants),
      
      names(new_fields)
    )
    
  ) == 0L,
  
  !anyDuplicated(names(new_fields))
)

annotated_variants <- dplyr::bind_cols(
  
  primary_variants,
  
  new_fields
)

stopifnot(
  
  nrow(annotated_variants) == 2912L,
  
  identical(
    
    annotated_variants[
      names(primary_variants)
    ],
    
    primary_variants
  )
)

# ------------------------------------------------------------
# 16. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(gene_summary),
  
  n_original_variants =
    nrow(primary_variants),
  
  n_variants_preserved =
    nrow(annotated_variants),
  
  n_protein_identity_matches =
    
    sum(
      variant_reference$protein_identity_valid
    ),
  
  n_domain_evaluable_variants =
    nrow(evaluable),
  
  n_nonevaluable_variants =
    nrow(not_evaluable),
  
  n_domain_evaluable_genes =
    
    sum(
      gene_summary$observed_domain_evaluable
    ),
  
  n_nonevaluable_genes =
    
    sum(
      !gene_summary$observed_domain_evaluable
    ),
  
  n_independently_verified_variants =
    
    sum(
      independent_qc$all_metrics_match
    ),
  
  n_independent_verification_problems =
    nrow(verification_problems),
  
  n_genes_with_no_primary_stop_gained =
    
    sum(
      gene_summary$n_primary_stop_gained == 0L
    ),
  
  n_position_evaluable_genes_without_domains =
    
    sum(
      
      gene_summary$primary_position_evaluable &
        
        !gene_summary$has_domain_annotation
    ),
  
  original_variant_columns_preserved =
    
    identical(
      
      annotated_variants[
        names(primary_variants)
      ],
      
      primary_variants
    ),
  
  nonevaluable_metrics_missing =
    
    all(
      is.na(not_evaluable[domain_metrics])
    ),
  
  architecture_adjusted_tests_performed =
    FALSE,
  
  mutation_opportunity_model_constructed =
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
  observed_variant_domain_annotation_complete <-
  
  validation_summary$n_original_genes == 360L &
  
  validation_summary$n_original_variants == 2912L &
  
  validation_summary$n_variants_preserved == 2912L &
  
  validation_summary$n_protein_identity_matches == 2912L &
  
  validation_summary$n_domain_evaluable_variants == 2780L &
  
  validation_summary$n_nonevaluable_variants == 132L &
  
  validation_summary$n_domain_evaluable_genes == 301L &
  
  validation_summary$n_independently_verified_variants ==
  2780L &
  
  validation_summary$n_independent_verification_problems ==
  0L &
  
  validation_summary$
  n_genes_with_no_primary_stop_gained == 36L &
  
  validation_summary$
  n_position_evaluable_genes_without_domains == 23L &
  
  validation_summary$
  original_variant_columns_preserved &
  
  validation_summary$
  nonevaluable_metrics_missing &
  
  validation_summary$
  original_inputs_unchanged

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 17. Export QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08e_variant_protein_identity_qc.csv" =
    identity_qc,
  
  "08e_domain_metric_missingness.csv" =
    missingness_qc,
  
  "08e_independent_interval_verification.csv" =
    independent_qc,
  
  "08e_independent_verification_summary.csv" =
    independent_qc_summary,
  
  "08e_independent_verification_problems.csv" =
    verification_problems,
  
  "08e_variant_domain_denominators.csv" =
    denominator_qc,
  
  "08e_observed_variant_domain_context.csv" =
    variant_domain,
  
  "08e_pooled_variant_summary.csv" =
    pooled_summary,
  
  "08e_gene_domain_summary.csv" =
    gene_summary,
  
  "08e_gene_status_qc.csv" =
    gene_status_qc,
  
  "08e_gene_level_descriptive_summary.csv" =
    gene_level_descriptive,
  
  "08e_gene_variant_count_qc.csv" =
    variant_count_qc,
  
  "08e_variants_without_domain_annotations.csv" =
    variants_without_domains,
  
  "08e_genes_without_observed_domain_context.csv" =
    genes_without_observed_context,
  
  "08e_validation_summary.csv" =
    validation_summary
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

if (
  
  !isTRUE(
    
    validation_summary$
    observed_variant_domain_annotation_complete
  )
  
) {
  
  stop(
    
    "Observed variant-domain annotation requires review.\n",
    
    "Inspect CHECKS 2-11 and exported QC records.\n",
    
    "Original analytical inputs remain unchanged."
  )
}

# ------------------------------------------------------------
# 18. Save authoritative observed domain context
# ------------------------------------------------------------

result <- list(
  
  analytical_population = paste(
    
    "All 2912 validated constraint-aligned",
    
    "stop-gained SNVs across 324 representative genes;",
    
    "2780 variants across 301 genes have",
    
    "eligible domain annotations."
  ),
  
  coordinate_release =
    architecture$coordinate_release,
  
  classification_release =
    architecture$classification_release,
  
  primary_domain_definition =
    architecture$primary_domain_definition,
  
  primary_boundary_definition =
    architecture$primary_boundary_definition,
  
  boundary_distance_definition =
    architecture$boundary_distance_definition,
  
  downstream_coverage_definition =
    architecture$downstream_coverage_definition,
  
  interpretation = paste(
    
    "Observed descriptive variant-domain metrics only.",
    
    "No inference of domain avoidance, enrichment,",
    
    "functional tolerance or architecture-adjusted",
    
    "group differences has been made."
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  variants =
    annotated_variants,
  
  variant_domain_context =
    variant_domain,
  
  evaluable_variants =
    evaluable,
  
  variants_without_domains =
    variants_without_domains,
  
  gene_summary =
    gene_summary,
  
  genes_without_observed_context =
    genes_without_observed_context,
  
  identity_qc =
    identity_qc,
  
  missingness_qc =
    missingness_qc,
  
  independent_qc =
    independent_qc,
  
  independent_qc_summary =
    independent_qc_summary,
  
  verification_problems =
    verification_problems,
  
  denominator_qc =
    denominator_qc,
  
  pooled_summary =
    pooled_summary,
  
  gene_status_qc =
    gene_status_qc,
  
  metric_spec =
    metric_spec,
  
  gene_level_descriptive =
    gene_level_descriptive,
  
  variant_count_qc =
    variant_count_qc,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08e_observed_domain_context_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  
  result,
  
  temporary_cache
)

stopifnot(
  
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

# ------------------------------------------------------------
# 19. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("OBSERVED VARIANT-DOMAIN ANNOTATION COMPLETE\n")

cat("============================================\n")

cat("\nOriginal representative genes: 360\n")

cat("Original primary stop-gained variants: 2912\n")

cat("Variants preserved: 2912\n")

cat("Domain-evaluable variants: 2780\n")

cat("Domain-evaluable genes: 301\n")

cat("Discordant evaluable variants: 688\n")

cat("Background evaluable variants: 2092\n")

cat("Variants without domain annotations: 132\n")

cat("Independently verified variant contexts: 2780\n")

cat("Independent verification discrepancies: 0\n")

cat("Original variant fields preserved: TRUE\n")

cat("Architecture-adjusted tests performed: FALSE\n")

cat("Mutation-opportunity model constructed: FALSE\n")

cat("New hypothesis tests performed: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
